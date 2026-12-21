// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! Loudness per ITU-R BS.1770: K-weighting, gating blocks and integrated,
//! momentary and short-term loudness in LUFS.

use crate::{Result, SafetyError, all_finite, each, frames, require, whole_frames};

/// The absolute gate of BS.1770: blocks at or below −70 LKFS are ignored.
pub const ABSOLUTE_GATE_LKFS: f64 = -70.0;

/// The relative gate of BS.1770: blocks at or below 10 LU under the loudness of
/// the blocks that pass the absolute gate are ignored.
pub const RELATIVE_GATE_LU: f64 = -10.0;

/// The BS.1770 channel weight of the left and right surround channels (+1.5 dB);
/// left, right and centre have weight 1, and the LFE channel is left out (weight 0).
pub const SURROUND_WEIGHT: f64 = 1.41;

/// The lowest sample rate the K-weighting accepts: above twice the shelf's
/// 1681.97 Hz, so that the shelf lies below the Nyquist frequency.
pub const K_WEIGHTING_MIN_SR: u32 = 3364;

/// `−0.691 + 10 · log₁₀ p`: the loudness of a weighted mean square `p`
/// (−∞ for 0). The offset makes a 997 Hz sine read the same in LKFS as its RMS
/// level in each of two channels.
const OFFSET_LU: f64 = -0.691;

/// Hops of 100 ms: a 400 ms block (75 % overlap) is 4 hops, a 3 s window 30.
const HOPS_PER_SECOND: u64 = 10;
const BLOCK_HOPS: usize = 4;
const SHORT_TERM_HOPS: usize = 30;

/// A second-order section `H(z) = (b₀ + b₁z⁻¹ + b₂z⁻²) / (1 + a₁z⁻¹ + a₂z⁻²)`,
/// stored as `[b₀, b₁, b₂, a₁, a₂]`.
type Biquad = [f64; 5];

/// The analogue prototype of one K-weighting stage, in the frequency `s / ω₀`
/// normalised to its corner `f0`:
/// `H(s) = (vh·s² + (vb/q)·s + vl) / (s² + s/q + 1)`.
struct Prototype {
    f0: f64,
    q: f64,
    vl: f64,
    vb: f64,
    vh: f64,
}

/// The two stages of BS.1770's K-weighting as analogue prototypes. They are
/// the published 48 kHz coefficients mapped back through the bilinear
/// transform (vectors/generate.py derives them in 50-digit arithmetic), so
/// [`k_weighting`]`(48000)` returns those coefficients again: a high shelf of
/// +4.0 dB above about 1.7 kHz (the acoustic effect of the head), then a
/// high-pass at about 38 Hz (the revised low-frequency B-weighting curve).
const SHELF: Prototype = Prototype {
    f0: 1681.9744509555328,
    q: 0.7071752369554196,
    vl: 1.0,
    vb: 1.2587209302325617,
    vh: 1.5848647011308554,
};
const HIGH_PASS: Prototype = Prototype {
    f0: 38.13547087602444,
    q: 0.5003270373238773,
    vl: 0.0,
    vb: 0.0,
    vh: 1.0049948987146884,
};

impl Prototype {
    /// The bilinear transform at `sr`, prewarped so that `f0` maps exactly:
    /// `s ↦ (1/K)·(1 − z⁻¹)/(1 + z⁻¹)` with `K = tan(π·f0/sr)`.
    fn biquad(&self, sr: f64) -> Biquad {
        let k = (std::f64::consts::PI * self.f0 / sr).tan();
        let (kq, k2) = (k / self.q, k * k);
        let d = 1.0 + kq + k2;
        [
            (self.vh + self.vb * kq + self.vl * k2) / d,
            2.0 * (self.vl * k2 - self.vh) / d,
            (self.vh - self.vb * kq + self.vl * k2) / d,
            2.0 * (k2 - 1.0) / d,
            (1.0 - kq + k2) / d,
        ]
    }
}

fn loudness_rate(sr: u32) -> Result<f64> {
    require(
        sr >= K_WEIGHTING_MIN_SR,
        "sr",
        f64::from(sr),
        "at least K_WEIGHTING_MIN_SR (3364) samples per second",
    )
    .map(|()| f64::from(sr))
}

/// The K-weighting filter of ITU-R BS.1770 at sample rate `sr`: the high shelf
/// and the high-pass, each as `[b₀, b₁, b₂, a₁, a₂]` with `a₀ = 1`. At 48 kHz
/// these are the standard's published coefficients (to within 10⁻¹⁵); at other
/// rates they are the same analogue filters, discretised by the prewarped
/// bilinear transform. `sr` must be at least [`K_WEIGHTING_MIN_SR`].
pub fn k_weighting(sr: u32) -> Result<[[f64; 5]; 2]> {
    let fs = loudness_rate(sr)?;
    Ok([SHELF.biquad(fs), HIGH_PASS.biquad(fs)])
}

/// The memory of one second-order section (transposed direct form II).
#[derive(Debug, Clone, Copy, Default)]
struct Memory {
    s1: f64,
    s2: f64,
}

impl Memory {
    /// One sample through the section.
    #[inline]
    fn step(&mut self, &[b0, b1, b2, a1, a2]: &Biquad, x: f64) -> f64 {
        let out = b0 * x + self.s1;
        self.s1 = b1 * x - a1 * out + self.s2;
        self.s2 = b2 * x - a2 * out;
        out
    }
}

/// One channel's memory of both K-weighting stages.
type Weighting = [Memory; 2];

/// One sample of one channel through the shelf and then the high-pass: the
/// one K-weighting step, shared by [`k_weight`] and [`LoudnessMeter`].
#[inline]
fn k_step(stages: &[Biquad; 2], memory: &mut Weighting, x: f64) -> f64 {
    let shelved = memory[0].step(&stages[0], x);
    memory[1].step(&stages[1], shelved)
}

/// `x` (interleaved, `channels` channels) through the [`k_weighting`] filter,
/// each channel separately, starting from rest. An output sample too large for
/// an `f64` (input near the largest `f64`) is an error.
pub fn k_weight(x: &[f64], channels: usize, sr: u32) -> Result<Vec<f64>> {
    frames("x", x, channels)?;
    all_finite("x", x)?;
    let stages = k_weighting(sr)?;
    let mut memory = vec![Weighting::default(); channels];
    let mut y = x.to_vec();
    for frame in y.chunks_exact_mut(channels) {
        for (v, m) in frame.iter_mut().zip(&mut memory) {
            *v = k_step(&stages, m, *v);
        }
    }
    let fit = "small enough to fit in an f64 in every element";
    each("result", &y, f64::is_finite, fit).map(|()| y)
}

/// The requirement on a signal whose loudness is asked for.
const ENERGY: &str = "small enough that its K-weighted energy, weighted by channel, fits in an f64";

/// A mean square that must fit in an `f64`.
fn energy(p: f64) -> Result<f64> {
    require(p.is_finite(), "x", p, ENERGY).map(|()| p)
}

/// The channel weights of a loudness measurement: at least one, each finite
/// and at least 0. Returns the number of channels.
fn channel_count(weights: &[f64]) -> Result<usize> {
    require(
        !weights.is_empty(),
        "weights",
        0.0,
        "at least one channel weight",
    )?;
    each(
        "weights",
        weights,
        |w| w.is_finite() && w >= 0.0,
        "finite and at least 0 for every channel",
    )?;
    Ok(weights.len())
}

fn lufs(power: f64) -> f64 {
    OFFSET_LU + 10.0 * power.log10()
}

fn mean(xs: impl ExactSizeIterator<Item = f64>) -> f64 {
    let n = xs.len() as f64;
    xs.sum::<f64>() / n
}

/// A BS.1770 loudness meter that takes its signal piece by piece.
///
/// It keeps the K-weighting memory of every channel and the K-weighted energy
/// of every complete 100 ms hop (one `f64` per channel and hop: 160 bytes for a
/// second of stereo), never the signal itself, so a whole track can be measured
/// while it is read. The pieces may have any lengths: the readings depend only
/// on the samples, not on how they were cut, and they equal
/// [`integrated_loudness`], [`momentary_loudness`] and [`short_term_loudness`]
/// of the whole signal bit for bit, because those three functions are this
/// meter fed once.
///
/// ```
/// use audio_safety_math::{LoudnessMeter, integrated_loudness};
///
/// let sr = 48_000;
/// let stereo: Vec<f32> = (0..2 * sr)
///     .flat_map(|i| {
///         let v = 0.1 * (i as f32 * 0.13).sin();
///         [v, v]
///     })
///     .collect();
/// let mut meter = LoudnessMeter::new(&[1.0, 1.0], sr)?;
/// for piece in stereo.chunks(2 * 128) {
///     meter.push(piece)?; // f32 or f64 samples, whole frames
/// }
/// let whole: Vec<f64> = stereo.iter().map(|&v| f64::from(v)).collect();
/// assert_eq!(meter.integrated()?, integrated_loudness(&whole, &[1.0, 1.0], sr)?);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug, Clone)]
pub struct LoudnessMeter {
    weights: Vec<f64>,
    sr: u64,
    stages: [Biquad; 2],
    memory: Vec<Weighting>,
    /// The sum of squares of each channel over the hop that is being filled.
    filling: Vec<f64>,
    /// `energy[k·channels + c]`: the sum of squares of channel `c` over frames
    /// `bound(k) .. bound(k + 1)`, for every hop whose last frame has come.
    energy: Vec<f64>,
    frames: u64,
    /// The frame count at which the hop being filled is complete.
    hop_end: u64,
}

impl LoudnessMeter {
    /// A meter for `weights.len()` interleaved channels at `sr` samples per
    /// second, every channel at rest. `weights[c]` is the BS.1770 weight of
    /// channel `c`, as in [`integrated_loudness`]; `sr` must be at least
    /// [`K_WEIGHTING_MIN_SR`].
    pub fn new(weights: &[f64], sr: u32) -> Result<Self> {
        let channels = channel_count(weights)?;
        let stages = k_weighting(sr)?;
        let mut meter = Self {
            weights: weights.to_vec(),
            sr: u64::from(sr),
            stages,
            memory: vec![Weighting::default(); channels],
            filling: vec![0.0; channels],
            energy: Vec::new(),
            frames: 0,
            hop_end: 0,
        };
        meter.hop_end = meter.bound(1);
        Ok(meter)
    }

    /// The first frame of hop `k`: `⌊k·sr/10⌋`.
    fn bound(&self, k: usize) -> u64 {
        k as u64 * self.sr / HOPS_PER_SECOND
    }

    /// Makes room for a signal of `frames` frames in all, so that [`push`]
    /// requests no memory on the way.
    ///
    /// [`push`]: LoudnessMeter::push
    pub fn reserve(&mut self, frames: u64) {
        let hops = usize::try_from(frames / (self.sr / HOPS_PER_SECOND) + 1).unwrap_or(usize::MAX);
        let room = hops.saturating_mul(self.weights.len());
        self.energy.reserve(room.saturating_sub(self.energy.len()));
    }

    /// The next piece of the signal: whole interleaved frames of `f32` or
    /// `f64` samples. A piece that is not a whole number of frames long, or
    /// that holds a NaN or an infinite sample, is an error and leaves the
    /// meter as it was.
    pub fn push<T: Copy + Into<f64>>(&mut self, x: &[T]) -> Result<()> {
        whole_frames("x", x.len(), self.weights.len())?;
        if let Some(bad) = x.iter().map(|&v| v.into()).find(|v: &f64| !v.is_finite()) {
            return require(false, "x", bad, "finite in every element");
        }
        self.feed(x);
        Ok(())
    }

    /// Whole frames of finite samples through the K-weighting into the hops.
    fn feed<T: Copy + Into<f64>>(&mut self, x: &[T]) {
        for frame in x.chunks_exact(self.weights.len()) {
            let channels = self.memory.iter_mut().zip(&mut self.filling);
            for (&v, (memory, sum)) in frame.iter().zip(channels) {
                let y = k_step(&self.stages, memory, v.into());
                *sum += y * y;
            }
            self.frames += 1;
            if self.frames == self.hop_end {
                self.energy.extend_from_slice(&self.filling);
                self.filling.fill(0.0);
                self.hop_end = self.bound(self.energy.len() / self.weights.len() + 1);
            }
        }
    }

    /// The number of frames taken so far.
    pub fn frames(&self) -> u64 {
        self.frames
    }

    /// The channel-weighted mean square `Σ_c G_c · z_c` of every window of
    /// `hops` consecutive hops, one window per hop. A hop counts once
    /// `⌊10·frames/sr⌋` has reached it. Channels of weight 0 take no part; a
    /// mean square too large for an `f64` is an error.
    fn window_powers(&self, hops: usize) -> Result<Vec<f64>> {
        let channels = self.weights.len();
        let complete = (self.frames * HOPS_PER_SECOND / self.sr) as usize;
        let count = complete.saturating_sub(hops - 1);
        let powers: Vec<f64> = (0..count)
            .map(|j| {
                let len = (self.bound(j + hops) - self.bound(j)) as f64;
                let rows = &self.energy[j * channels..(j + hops) * channels];
                let weighted: f64 = self
                    .weights
                    .iter()
                    .enumerate()
                    .filter(|&(_, &g)| g > 0.0)
                    .map(|(c, g)| g * rows.iter().skip(c).step_by(channels).sum::<f64>())
                    .sum();
                weighted / len
            })
            .collect();
        each("x", &powers, f64::is_finite, ENERGY).map(|()| powers)
    }

    /// The gated integrated loudness, in LUFS, of everything taken so far: see
    /// [`integrated_loudness`], which also lists the errors.
    pub fn integrated(&self) -> Result<f64> {
        let blocks = self.window_powers(BLOCK_HOPS)?;
        require(
            !blocks.is_empty(),
            "x",
            (self.frames * self.weights.len() as u64) as f64,
            "at least 400 ms long (one gating block)",
        )?;
        let level: Vec<f64> = blocks.iter().map(|&p| lufs(p)).collect();
        let above = |gate: f64| {
            let kept = blocks.iter().zip(&level).filter(move |&(_, &l)| l > gate);
            kept.map(|(&p, _)| p).collect::<Vec<f64>>()
        };
        let absolute = above(ABSOLUTE_GATE_LKFS);
        if absolute.is_empty() {
            return Err(SafetyError {
                name: "x",
                value: level.iter().copied().fold(f64::NEG_INFINITY, f64::max),
                requirement: "louder than the absolute gate (-70 LKFS) in at least one 400 ms block",
            });
        }
        let relative = lufs(energy(mean(absolute.into_iter()))?) + RELATIVE_GATE_LU;
        let gated = above(relative.max(ABSOLUTE_GATE_LKFS));
        Ok(lufs(energy(mean(gated.into_iter()))?))
    }

    /// The momentary loudness, in LUFS, of everything taken so far: see
    /// [`momentary_loudness`].
    pub fn momentary(&self) -> Result<Vec<f64>> {
        self.windows(BLOCK_HOPS)
    }

    /// The short-term loudness, in LUFS, of everything taken so far: see
    /// [`short_term_loudness`].
    pub fn short_term(&self) -> Result<Vec<f64>> {
        self.windows(SHORT_TERM_HOPS)
    }

    fn windows(&self, hops: usize) -> Result<Vec<f64>> {
        Ok(self.window_powers(hops)?.into_iter().map(lufs).collect())
    }
}

/// A meter that has taken the whole of `x`: the one-shot functions below are
/// this, so there is one loudness computation.
fn measured(x: &[f64], weights: &[f64], sr: u32) -> Result<LoudnessMeter> {
    let n = frames("x", x, channel_count(weights)?)?;
    all_finite("x", x)?;
    let mut meter = LoudnessMeter::new(weights, sr)?;
    meter.reserve(n as u64);
    meter.feed(x);
    Ok(meter)
}

/// The gated integrated loudness of ITU-R BS.1770 in LUFS. `x` holds
/// `weights.len()` interleaved channels and `weights[c]` is the weight of
/// channel `c` (1 for left, right and centre, [`SURROUND_WEIGHT`] for the
/// surround channels, 0 for LFE). Each channel is K-weighted; the mean squares
/// `z` over blocks of 400 ms, one every 100 ms (75 % overlap), give block
/// loudnesses `l = −0.691 + 10·log₁₀ Σ G_c·z_c`; the blocks above
/// [`ABSOLUTE_GATE_LKFS`] give a relative gate [`RELATIVE_GATE_LU`] below
/// their own loudness, and the result is the loudness of the mean power of the
/// blocks above both gates. A signal shorter than 400 ms, one whose blocks all
/// fall below the absolute gate (silence, say), or one whose K-weighted energy
/// overflows an `f64` (samples of about 10¹⁵² or more) is an error.
/// [`LoudnessMeter`] measures the same from a signal that comes in pieces.
pub fn integrated_loudness(x: &[f64], weights: &[f64], sr: u32) -> Result<f64> {
    measured(x, weights, sr)?.integrated()
}

/// Momentary loudness in LUFS: the loudness of every 400 ms window, one every
/// 100 ms (the first covers 0–0.4 s), ungated; a silent window is −∞, and so is
/// one whose squares all underflow to 0 (samples below about 10⁻¹⁶²). Channels and
/// weights are as in [`integrated_loudness`], and so is the error for energy
/// that overflows; a signal shorter than 400 ms gives no values.
pub fn momentary_loudness(x: &[f64], weights: &[f64], sr: u32) -> Result<Vec<f64>> {
    measured(x, weights, sr)?.momentary()
}

/// Short-term loudness in LUFS: the loudness of every 3 s window, one every
/// 100 ms, ungated; otherwise as [`momentary_loudness`].
pub fn short_term_loudness(x: &[f64], weights: &[f64], sr: u32) -> Result<Vec<f64>> {
    measured(x, weights, sr)?.short_term()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// ITU-R BS.1770, tables 1 and 2: the 48 kHz coefficients `[b₀, b₁, b₂, a₁, a₂]`.
    const PUBLISHED: [[f64; 5]; 2] = [
        [
            1.53512485958697,
            -2.69169618940638,
            1.19839281085285,
            -1.69065929318241,
            0.73248077421585,
        ],
        [1.0, -2.0, 1.0, -1.99004745483398, 0.99007225036621],
    ];

    #[test]
    fn k_weighting_at_48_khz_is_the_published_filter() {
        let got = k_weighting(48_000).unwrap();
        for (g, p) in got.iter().flatten().zip(PUBLISHED.iter().flatten()) {
            assert!((g - p).abs() < 1e-14, "{g} vs {p}");
        }
    }

    #[test]
    fn k_weighting_keeps_dc_out_and_the_shelf_gain() {
        for sr in [K_WEIGHTING_MIN_SR, 8000, 44_100, 48_000, 96_000, 192_000] {
            let [shelf, hp] = k_weighting(sr).unwrap();
            let at = |[b0, b1, b2, a1, a2]: Biquad, z: f64| {
                (b0 + b1 * z + b2 * z * z) / (1.0 + a1 * z + a2 * z * z)
            };
            assert!(
                (at(shelf, 1.0) - 1.0).abs() < 1e-12,
                "shelf DC gain at {sr}"
            );
            assert!(at(hp, 1.0).abs() < 1e-15, "high-pass DC gain at {sr}");
            // Just above the minimum rate the shelf's corner is at the Nyquist
            // frequency, and the gain there loses digits to cancellation.
            let tol = if sr < 8000 { 1e-6 } else { 1e-12 };
            assert!(
                (at(shelf, -1.0) - SHELF.vh).abs() < tol,
                "shelf Nyquist gain at {sr}: {}",
                at(shelf, -1.0) - SHELF.vh
            );
        }
        assert!(k_weighting(K_WEIGHTING_MIN_SR - 1).is_err());
    }

    #[test]
    fn short_and_silent_signals() {
        let sr = 8000;
        assert!(integrated_loudness(&[0.5; 3199], &[1.0], sr).is_err()); // under 400 ms
        assert!(integrated_loudness(&[0.0; 8000], &[1.0], sr).is_err());
        let m = momentary_loudness(&[0.0; 4000], &[1.0], sr).unwrap();
        assert_eq!(m, [f64::NEG_INFINITY, f64::NEG_INFINITY]);
        assert!(
            short_term_loudness(&[0.5; 8000], &[1.0], sr)
                .unwrap()
                .is_empty()
        );
        assert!(integrated_loudness(&[0.5; 8000], &[], sr).is_err());
        assert!(integrated_loudness(&[0.5; 8000], &[-1.0], sr).is_err());
        assert!(integrated_loudness(&[0.5; 8001], &[1.0, 1.0], sr).is_err());
        assert!(k_weight(&[f64::NAN], 1, sr).is_err());
    }

    /// Finite input whose filtered output or energy overflows is an error, never NaN or ∞.
    #[test]
    fn overflowing_energy_is_an_error() {
        let huge = [1e200; 1600];
        assert_eq!(
            integrated_loudness(&huge, &[1.0], 4000).unwrap_err().name(),
            "x"
        );
        assert!(momentary_loudness(&huge, &[1.0], 4000).is_err());
        let tone: Vec<f64> = (0..3200)
            .map(|i| 0.3 * (0.7 * f64::from(i)).sin())
            .collect();
        assert!(integrated_loudness(&tone, &[1e308, 1e308], 4000).is_err());
        let edge: Vec<f64> = [1e308, -1e308].repeat(4);
        assert_eq!(k_weight(&edge, 1, 48_000).unwrap_err().name(), "result");
        // A channel of weight 0 takes no part, however loud it is.
        let lfe: Vec<f64> = tone.iter().flat_map(|&v| [v, 1e200]).collect();
        let mono = integrated_loudness(&tone, &[1.0], 4000).unwrap();
        assert_eq!(integrated_loudness(&lfe, &[1.0, 0.0], 4000).unwrap(), mono);
    }
}
