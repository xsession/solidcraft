//! A compact series of flow frames for playback (`motion_frames_v1`): `flow_motion.json`.
//!
//! A field file carries the grid with every frame, and at full precision a frame of a few tens
//! of thousands of cells is several megabytes: a run keeps one or two. Playback needs many
//! frames of a few fields at screen precision. Each frame here stores the chosen cell fields
//! only, every value as a signed 16-bit integer of the frame's own scale (its largest
//! magnitude), base64 encoded. The cells are in the order of the run's field files, whose
//! last frame gives the grid.
use crate::{Result, io::DataArray, require};
use serde::{Deserialize, Serialize};

/// The most frames a series keeps.
pub const MAX_MOTION_FRAMES: usize = 400;

/// Which steps go into the series and with which fields.
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct MotionFrames {
    /// The first step kept (after the flow has developed).
    pub from_step: usize,
    /// Keep every this many steps from there.
    pub every_steps: usize,
    /// Cell fields to keep, by the names of the field files.
    #[serde(default = "default_fields")]
    pub fields: Vec<String>,
}

fn default_fields() -> Vec<String> {
    vec!["velocity_m_per_s".into(), "vorticity_per_s".into()]
}

impl MotionFrames {
    pub fn validate(&self) -> Result<()> {
        require(self.every_steps > 0, "motion frames need every_steps above 0")?;
        require(!self.fields.is_empty() && self.fields.len() <= 8, "motion frames keep 1 to 8 fields")?;
        Ok(())
    }

    pub fn due(&self, step: usize) -> bool {
        step >= self.from_step && (step - self.from_step) % self.every_steps == 0
    }
}

const ALPHABET: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

fn base64(bytes: &[u8]) -> String {
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for chunk in bytes.chunks(3) {
        let b = [chunk[0], chunk.get(1).copied().unwrap_or(0), chunk.get(2).copied().unwrap_or(0)];
        let n = (u32::from(b[0]) << 16) | (u32::from(b[1]) << 8) | u32::from(b[2]);
        for k in 0..4 {
            if k <= chunk.len() {
                out.push(char::from(ALPHABET[((n >> (18 - 6 * k)) & 63) as usize]));
            } else {
                out.push('=');
            }
        }
    }
    out
}

/// The frames gathered during a run.
pub(super) struct MotionSeries {
    spec: MotionFrames,
    components: Vec<Option<usize>>,
    frames: Vec<serde_json::Value>,
    cells: usize,
}

impl MotionSeries {
    pub(super) fn new(spec: &MotionFrames) -> Result<Self> {
        spec.validate()?;
        Ok(Self { spec: spec.clone(), components: vec![None; spec.fields.len()], frames: vec![], cells: 0 })
    }

    /// Keeps the step's frame if it is due.
    pub(super) fn offer(&mut self, step: usize, time: f64, data: &[DataArray]) -> Result<()> {
        if !self.spec.due(step) || self.frames.len() >= MAX_MOTION_FRAMES {
            return Ok(());
        }
        let mut scales = vec![];
        let mut encoded = vec![];
        for (k, name) in self.spec.fields.iter().enumerate() {
            let array = data
                .iter()
                .find(|a| &a.name == name)
                .ok_or_else(|| crate::SolverError::InvalidInput(format!("motion frames: the run writes no field {name}")))?;
            require(array.components > 0, "motion field components")?;
            let cells = array.values.len() / array.components;
            require(self.cells == 0 || self.cells == cells, "motion fields differ in cell count")?;
            self.cells = cells;
            self.components[k] = Some(array.components);
            let scale = array.values.iter().fold(0.0f64, |m, v| if v.is_finite() { m.max(v.abs()) } else { m });
            let mut bytes = Vec::with_capacity(array.values.len() * 2);
            for v in &array.values {
                let q = if scale > 0.0 && v.is_finite() { (v / scale * 32767.0).round().clamp(-32767.0, 32767.0) as i16 } else { 0 };
                bytes.extend_from_slice(&q.to_le_bytes());
            }
            scales.push(scale);
            encoded.push(base64(&bytes));
        }
        self.frames.push(serde_json::json!({"step": step, "time_s": time, "scales": scales, "data": encoded}));
        Ok(())
    }

    pub(super) fn write(&self, out: &std::path::Path, m: &mut super::RunManifest, turning: Vec<serde_json::Value>) -> Result<()> {
        let fields: Vec<serde_json::Value> = self
            .spec
            .fields
            .iter()
            .zip(&self.components)
            .map(|(name, components)| serde_json::json!({"name": name, "components": components.unwrap_or(0)}))
            .collect();
        let doc = serde_json::json!({
            "schema": "cfd-solvers-rs/flow-motion/1",
            "cells": self.cells,
            "encoding": "int16_le_base64_scaled",
            "fields": fields,
            "turning": turning,
            "frames": self.frames,
        });
        let file = "flow_motion.json";
        std::fs::write(out.join(file), serde_json::to_vec(&doc)?)?;
        m.files.push(file.into());
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn base64_pads_as_the_standard_says() {
        assert_eq!(base64(b"M"), "TQ==");
        assert_eq!(base64(b"Ma"), "TWE=");
        assert_eq!(base64(b"Man"), "TWFu");
        assert_eq!(base64(b""), "");
    }
}
