// SPDX-License-Identifier: Apache-2.0
// SPDX-FileCopyrightText: 2026 Chethan Dandebala Venkatarama

//! The EBU Tech 3341 test signals of `tests/ebu3341.json`, built once for the
//! tests that measure them.

use audio_safety_math::db_to_amplitude;
use serde_json::Value;

/// The sample rate, the sine's frequency and the cases of `tests/ebu3341.json`.
pub fn ebu_cases() -> (u32, f64, Vec<Value>) {
    let doc: Value = serde_json::from_str(include_str!("../ebu3341.json")).unwrap();
    let sr = u32::try_from(doc["sr"].as_u64().unwrap()).unwrap();
    let hz = doc["hz"].as_f64().unwrap();
    (sr, hz, doc["cases"].as_array().unwrap().clone())
}

pub fn floats(v: &Value) -> Vec<f64> {
    v.as_array()
        .expect("an array")
        .iter()
        .map(|x| x.as_f64().expect("a number"))
        .collect()
}

/// The case's 1 kHz sine, interleaved, each segment at its level in dBFS
/// (one level for every channel, or one per channel).
pub fn signal(sr: u32, hz: f64, channels: usize, segments: &[Value]) -> Vec<f64> {
    let parts: Vec<(usize, Vec<f64>)> = segments
        .iter()
        .map(|s| {
            let n = (s[0].as_f64().unwrap() * f64::from(sr)).round() as usize;
            let level = &s[1];
            let dbfs = if level.is_array() {
                floats(level)
            } else {
                vec![level.as_f64().unwrap(); channels]
            };
            (
                n,
                dbfs.iter().map(|&d| db_to_amplitude(d).unwrap()).collect(),
            )
        })
        .collect();
    let total: usize = parts.iter().map(|(n, _)| n).sum();
    let tone = signal_core::osc(hz, total as f64 / f64::from(sr), sr, 0.0).unwrap();
    assert_eq!(tone.len(), total);
    let gains = parts.iter().flat_map(|(n, g)| std::iter::repeat_n(g, *n));
    tone.iter()
        .zip(gains)
        .flat_map(|(&v, g)| g.iter().map(move |a| a * v))
        .collect()
}
