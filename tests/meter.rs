// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! `safety:LOUDNESS-METER-STREAM`: a `LoudnessMeter` fed in pieces of any
//! lengths reads bit for bit what the one-shot functions read of the whole
//! signal, on every loudness vector and on the EBU Tech 3341 test signals.

mod support;

use audio_safety_math::{
    LoudnessMeter, integrated_loudness, momentary_loudness, short_term_loudness,
};
use serde_json::Value;
use signal_core::SplitMix64;
use support::{ebu_cases, floats, signal};

/// The bits of every reading, or the error's text: what must be equal.
fn bits(values: Result<Vec<f64>, audio_safety_math::SafetyError>) -> Result<Vec<u64>, String> {
    values
        .map(|v| v.iter().map(|x| x.to_bits()).collect())
        .map_err(|e| e.to_string())
}

/// The three readings of the whole signal, by the one-shot functions.
fn whole(x: &[f64], weights: &[f64], sr: u32) -> [Result<Vec<u64>, String>; 3] {
    [
        bits(integrated_loudness(x, weights, sr).map(|l| vec![l])),
        bits(momentary_loudness(x, weights, sr)),
        bits(short_term_loudness(x, weights, sr)),
    ]
}

/// The three readings of a meter.
fn readings(meter: &LoudnessMeter) -> [Result<Vec<u64>, String>; 3] {
    [
        bits(meter.integrated().map(|l| vec![l])),
        bits(meter.momentary()),
        bits(meter.short_term()),
    ]
}

/// `x` pushed in pieces of 1 to `longest` frames, the lengths drawn from `rng`.
fn in_pieces(
    x: &[f64],
    weights: &[f64],
    sr: u32,
    rng: &mut SplitMix64,
    longest: usize,
) -> LoudnessMeter {
    let channels = weights.len();
    let mut meter = LoudnessMeter::new(weights, sr).unwrap();
    let mut rest = x;
    while !rest.is_empty() {
        let frames = 1 + (rng.uniform(0.0, longest as f64) as usize).min(longest - 1);
        let (piece, after) = rest.split_at((frames * channels).min(rest.len()));
        meter.push(piece).unwrap();
        rest = after;
    }
    assert_eq!(meter.frames(), (x.len() / channels) as u64);
    meter
}

/// Every signal the loudness claims use: `(name, samples, weights, sr)`.
fn signals() -> Vec<(String, Vec<f64>, Vec<f64>, u32)> {
    let doc: Value = serde_json::from_str(include_str!("../vectors/loudness.json")).unwrap();
    let mut all: Vec<_> = doc["cases"]
        .as_array()
        .unwrap()
        .iter()
        .map(|case| {
            let a = &case["args"];
            let sr = u32::try_from(a[2].as_u64().unwrap()).unwrap();
            let name = format!("loudness.json, {}", case["note"].as_str().unwrap());
            (name, floats(&a[0]), floats(&a[1]), sr)
        })
        .collect();
    let (sr, hz, cases) = ebu_cases();
    for case in &cases {
        let weights = floats(&case["weights"]);
        let x = signal(sr, hz, weights.len(), case["segments"].as_array().unwrap());
        let name = format!("EBU Tech 3341 case {}, {}", case["case"], case["measure"]);
        all.push((name, x, weights, sr));
    }
    all
}

#[test]
fn any_pieces_read_what_the_whole_signal_reads() {
    let mut rng = SplitMix64::new(3341);
    let all = signals();
    assert!(all.len() >= 15, "{} signals", all.len());
    for (name, x, weights, sr) in &all {
        let expected = whole(x, weights, *sr);
        assert!(expected[1].is_ok(), "{name}");
        // One frame at a time for the short vectors; then audio-thread blocks,
        // a second or so, and the whole signal as a single piece.
        let sizes: &[usize] = if x.len() < 100_000 {
            &[1, 7, 128, 4800, usize::MAX / 8]
        } else {
            &[128, 5000, 60_000, usize::MAX / 8]
        };
        for &longest in sizes {
            let meter = in_pieces(x, weights, *sr, &mut rng, longest);
            assert_eq!(readings(&meter), expected, "{name}, pieces up to {longest}");
        }
    }
    println!(
        "{} signals, each in pieces of four or five size ranges: every reading bit for bit",
        all.len()
    );
}

/// At a rate that is not a multiple of 10 a hop's last frame and the frame at
/// which the hop counts differ by one; the meter agrees at every length.
#[test]
fn every_length_agrees_at_awkward_rates() {
    let mut rng = SplitMix64::new(11);
    for sr in [3364_u32, 11_025, 22_051] {
        let hop = sr as usize / 10;
        let x: Vec<f64> = (0..9 * hop + 40)
            .flat_map(|_| [rng.uniform(-0.5, 0.5), rng.uniform(-0.1, 0.1)])
            .collect();
        let weights = [1.0, 1.0];
        let mut meter = LoudnessMeter::new(&weights, sr).unwrap();
        let mut checked = 0;
        for (i, frame) in x.chunks_exact(2).enumerate() {
            meter.push(frame).unwrap();
            // Around every hop boundary, and at the end.
            let near = (i + 3) % hop < 6 || i + 1 == x.len() / 2;
            if near {
                assert_eq!(
                    readings(&meter),
                    whole(&x[..2 * (i + 1)], &weights, sr),
                    "{sr} Hz, {} frames",
                    i + 1
                );
                checked += 1;
            }
        }
        assert!(checked >= 50, "{checked} lengths at {sr} Hz");
    }
}

/// `f32` pieces read what the same samples read as `f64`.
#[test]
fn f32_pieces_read_the_same_as_f64() {
    let mut rng = SplitMix64::new(5);
    let sr = 44_100;
    let x: Vec<f32> = (0..3 * sr)
        .flat_map(|_| [rng.uniform(-0.4, 0.4) as f32, rng.uniform(-0.4, 0.4) as f32])
        .collect();
    let wide: Vec<f64> = x.iter().map(|&v| f64::from(v)).collect();
    let mut meter = LoudnessMeter::new(&[1.0, 1.0], sr).unwrap();
    meter.reserve(u64::from(3 * sr));
    x.chunks(2 * 128)
        .for_each(|piece| meter.push(piece).unwrap());
    assert_eq!(readings(&meter), whole(&wide, &[1.0, 1.0], sr));
}

/// A refused piece leaves the meter as it was; the rules are the one-shot ones.
#[test]
fn a_refused_piece_changes_nothing() {
    let sr = 8000;
    assert_eq!(LoudnessMeter::new(&[], sr).unwrap_err().name(), "weights");
    assert_eq!(
        LoudnessMeter::new(&[-1.0], sr).unwrap_err().name(),
        "weights"
    );
    assert_eq!(LoudnessMeter::new(&[1.0], 3363).unwrap_err().name(), "sr");
    let tone: Vec<f64> = (0..8000)
        .map(|i| 0.3 * (0.7 * f64::from(i)).sin())
        .collect();
    let stereo: Vec<f64> = tone.iter().flat_map(|&v| [v, v]).collect();
    let mut meter = LoudnessMeter::new(&[1.0, 1.0], sr).unwrap();
    assert_eq!(meter.integrated().unwrap_err().name(), "x"); // nothing yet: under 400 ms
    assert!(meter.momentary().unwrap().is_empty());
    meter.push(&stereo[..8000]).unwrap();
    let before = readings(&meter);
    assert_eq!(meter.push(&stereo[..3]).unwrap_err().name(), "x");
    assert_eq!(meter.push(&[0.1, f64::NAN]).unwrap_err().name(), "x");
    assert_eq!(meter.push(&[f32::INFINITY, 0.0]).unwrap_err().name(), "x");
    assert_eq!((meter.frames(), readings(&meter)), (4000, before));
    meter.push(&stereo[8000..]).unwrap();
    assert_eq!(readings(&meter), whole(&stereo, &[1.0, 1.0], sr));
    // Silence is still an error for the one level, and −∞ window by window.
    let mut silent = LoudnessMeter::new(&[1.0], sr).unwrap();
    silent.push(&[0.0_f32; 4000]).unwrap();
    assert!(silent.integrated().is_err());
    assert_eq!(silent.momentary().unwrap(), [f64::NEG_INFINITY; 2]);
}
