//! A run's playback frames, `flow_motion.json` (companion `motion_frames_v1`): the chosen cell
//! fields of many steps at screen precision, in the cell order of the run's field files.
//!
//! Each field of a frame is base64 text of little-endian 16-bit integers, a value being the
//! integer over 32767 times the frame's scale for that field. The file comes from a run, so
//! every size is checked before anything is decoded.
use serde_json::Value;

use crate::{Error, Result};

/// The most frames read from a series.
pub const MAX_FRAMES: usize = 400;
/// The most cells a series may describe (the field files' own limit).
pub const MAX_CELLS: usize = 32_768;

fn bad(message: impl Into<String>) -> Error {
    Error::Invalid(message.into())
}

/// A part that turns through the grid during the run.
#[derive(Clone, Debug, PartialEq)]
pub struct Turning {
    pub name: String,
    pub rpm: f64,
    pub parts: Vec<String>,
}

/// One kept step.
#[derive(Clone, Debug, PartialEq)]
pub struct Frame {
    pub step: u64,
    pub time_s: f64,
    scales: Vec<f64>,
    data: Vec<String>,
}

/// The series of a run.
#[derive(Clone, Debug, PartialEq)]
pub struct Series {
    pub cells: usize,
    /// Field names and their components, in the frames' order.
    pub fields: Vec<(String, usize)>,
    pub turning: Vec<Turning>,
    pub frames: Vec<Frame>,
}

impl Series {
    pub fn parse(text: &str) -> Result<Series> {
        let doc: Value = serde_json::from_str(text).map_err(|e| bad(format!("playback frames: {e}")))?;
        if doc["schema"].as_str() != Some("cfd-solvers-rs/flow-motion/1") || doc["encoding"].as_str() != Some("int16_le_base64_scaled") {
            return Err(bad("playback frames: unknown schema or encoding"));
        }
        let cells = doc["cells"].as_u64().filter(|c| (1..=MAX_CELLS as u64).contains(c)).ok_or_else(|| bad("playback frames: cell count"))? as usize;
        let fields: Vec<(String, usize)> = doc["fields"]
            .as_array()
            .filter(|f| (1..=8).contains(&f.len()))
            .ok_or_else(|| bad("playback frames: fields"))?
            .iter()
            .map(|f| match (f["name"].as_str(), f["components"].as_u64()) {
                (Some(name), Some(components @ 1..=9)) if name.len() <= 80 => Ok((name.to_owned(), components as usize)),
                _ => Err(bad("playback frames: a field needs a name and 1 to 9 components")),
            })
            .collect::<Result<_>>()?;
        let turning = doc["turning"]
            .as_array()
            .into_iter()
            .flatten()
            .take(16)
            .filter_map(|t| {
                Some(Turning {
                    name: t["name"].as_str()?.to_owned(),
                    rpm: t["rpm"].as_f64().filter(|r| r.is_finite())?,
                    parts: t["parts"].as_array()?.iter().filter_map(|p| p.as_str().map(str::to_owned)).take(256).collect(),
                })
            })
            .collect();
        let rows = doc["frames"].as_array().filter(|f| f.len() <= MAX_FRAMES).ok_or_else(|| bad("playback frames: too many frames"))?;
        let mut frames = Vec::with_capacity(rows.len());
        let mut last = f64::NEG_INFINITY;
        for row in rows {
            let time_s = row["time_s"].as_f64().filter(|t| t.is_finite() && *t > last).ok_or_else(|| bad("playback frames: times must rise"))?;
            last = time_s;
            let scales: Vec<f64> =
                row["scales"].as_array().into_iter().flatten().filter_map(|v| v.as_f64().filter(|s| s.is_finite() && *s >= 0.0)).collect();
            let data: Vec<String> = row["data"].as_array().into_iter().flatten().filter_map(|v| v.as_str().map(str::to_owned)).collect();
            if scales.len() != fields.len() || data.len() != fields.len() {
                return Err(bad("playback frames: a frame needs a scale and data for every field"));
            }
            for ((_, components), text) in fields.iter().zip(&data) {
                if text.len() != (cells * components * 2).div_ceil(3) * 4 {
                    return Err(bad("playback frames: a field's data is not its cells' size"));
                }
            }
            frames.push(Frame { step: row["step"].as_u64().unwrap_or(0), time_s, scales, data });
        }
        Ok(Series { cells, fields, turning, frames })
    }

    /// The values of `field` in frame `frame`, components of a cell together; none for a field
    /// or frame the series does not have, or data that does not decode.
    pub fn values(&self, frame: usize, field: &str) -> Option<Vec<f64>> {
        let k = self.fields.iter().position(|(name, _)| name == field)?;
        let frame = self.frames.get(frame)?;
        let bytes = decode(frame.data.get(k)?)?;
        let scale = frame.scales.get(k)? / 32767.0;
        let count = self.cells * self.fields[k].1;
        if bytes.len() < count * 2 {
            return None;
        }
        Some(bytes.as_chunks::<2>().0.iter().take(count).map(|b| f64::from(i16::from_le_bytes(*b)) * scale).collect())
    }
}

fn decode(text: &str) -> Option<Vec<u8>> {
    let value = |c: u8| -> Option<u32> {
        Some(match c {
            b'A'..=b'Z' => c - b'A',
            b'a'..=b'z' => c - b'a' + 26,
            b'0'..=b'9' => c - b'0' + 52,
            b'+' => 62,
            b'/' => 63,
            _ => return None,
        } as u32)
    };
    let text = text.as_bytes();
    if !text.len().is_multiple_of(4) {
        return None;
    }
    let mut out = Vec::with_capacity(text.len() / 4 * 3);
    for chunk in text.as_chunks::<4>().0 {
        let pad = chunk.iter().rev().take_while(|c| **c == b'=').count();
        if pad > 2 {
            return None;
        }
        let mut n = 0u32;
        for (k, c) in chunk.iter().enumerate() {
            n |= if k < 4 - pad { value(*c)? } else { 0 } << (18 - 6 * k);
        }
        out.extend_from_slice(&n.to_be_bytes()[1..4 - pad]);
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn series(values: &[i16], scale: f64) -> String {
        let bytes: Vec<u8> = values.iter().flat_map(|v| v.to_le_bytes()).collect();
        let alphabet = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
        let mut text = String::new();
        for chunk in bytes.chunks(3) {
            let b = [chunk[0], *chunk.get(1).unwrap_or(&0), *chunk.get(2).unwrap_or(&0)];
            let n = (u32::from(b[0]) << 16) | (u32::from(b[1]) << 8) | u32::from(b[2]);
            for k in 0..4 {
                text.push(if k <= chunk.len() { char::from(alphabet[((n >> (18 - 6 * k)) & 63) as usize]) } else { '=' });
            }
        }
        serde_json::json!({"schema": "cfd-solvers-rs/flow-motion/1", "encoding": "int16_le_base64_scaled", "cells": values.len(),
            "fields": [{"name": "speed", "components": 1}], "turning": [{"name": "rotor", "rpm": 60.0, "parts": ["blade"]}],
            "frames": [{"step": 4, "time_s": 0.5, "scales": [scale], "data": [text]}]})
        .to_string()
    }

    #[test]
    fn a_series_decodes_to_its_scaled_values() {
        let s = Series::parse(&series(&[32767, -32767, 0, 16384, 7], 2.0)).unwrap();
        assert_eq!(s.turning[0].parts, ["blade"]);
        let v = s.values(0, "speed").unwrap();
        assert_eq!(v.len(), 5);
        assert!((v[0] - 2.0).abs() < 1e-12 && (v[1] + 2.0).abs() < 1e-12 && v[2] == 0.0);
        assert!((v[3] - 16384.0 / 32767.0 * 2.0).abs() < 1e-12);
        assert!(s.values(1, "speed").is_none() && s.values(0, "nothing").is_none());
    }

    #[test]
    fn hostile_series_are_refused_without_a_panic() {
        let good = series(&[1, 2, 3], 1.0);
        for broken in [
            good.replace("flow-motion/1", "flow-motion/9"),
            good.replace("\"cells\":3", "\"cells\":4"),
            good.replace("\"cells\":3", "\"cells\":99999999"),
            good.replace("\"time_s\":0.5", "\"time_s\":null"),
            good.replace("\"scales\":[1.0]", "\"scales\":[]"),
            "{".into(),
            "[]".into(),
        ] {
            assert!(Series::parse(&broken).is_err(), "{broken}");
        }
        // Data of the right length but not base64 parses, and decodes to nothing.
        let mangled =
            Series::parse(&good.replace(&good[good.find("\"data\":[\"").unwrap() + 9..good.find("\"data\":[\"").unwrap() + 13], "!!!!")).unwrap();
        assert!(mangled.values(0, "speed").is_none());
    }
}
