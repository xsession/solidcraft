//! Strength of small mechanisms: flat parts of any outline, springs, wound strips, stepped
//! shafts and flanks in contact.
use super::{
    domains::{csv, json, metric},
    write_field, RunManifest,
};
use crate::{
    core::Vec3,
    fem::{mesh_part, FlatPart, PartForce, PartSupport, Refinement, Region, ThickRing},
    io::{Cell, CellType, DataArray, VtuMesh},
    mechanics::{LineContact, PlaneSpring, SteppedShaft, StripBending},
    require, Result,
};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::path::Path;

fn poisson() -> f64 {
    0.3
}

/// A place whose largest stress is reported under its name.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Probe {
    pub name: String,
    pub region: Region,
}

/// A flat part cut from a sheet: outline, holes, supports, forces in its plane and across it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct FlatPartCase {
    pub outline_m: Vec<[f64; 2]>,
    #[serde(default)]
    pub holes_m: Vec<Vec<[f64; 2]>>,
    pub thickness_m: f64,
    /// Rings of another thickness, such as the rim of a wheel.
    #[serde(default)]
    pub rings: Vec<ThickRing>,
    pub youngs_modulus_pa: f64,
    #[serde(default = "poisson")]
    pub poisson_ratio: f64,
    #[serde(default)]
    pub density_kg_m3: f64,
    /// The largest edge of a triangle.
    pub size_m: f64,
    #[serde(default)]
    pub refine: Vec<Refinement>,
    pub supports: Vec<PartSupport>,
    #[serde(default)]
    pub forces: Vec<PartForce>,
    /// The inertia force on each kilogram.
    #[serde(default)]
    pub acceleration_m_s2: [f64; 3],
    #[serde(default)]
    pub spin_rad_s: f64,
    #[serde(default)]
    pub spin_centre_m: [f64; 2],
    #[serde(default)]
    pub probes: Vec<Probe>,
}

impl FlatPartCase {
    pub(crate) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        require(self.probes.len() <= 100 && self.supports.len() <= 100 && self.forces.len() <= 1000 && self.holes_m.len() <= 1000 && self.refine.len() <= 1000, "too many probes, supports, forces, holes or refinements")?;
        let mesh = mesh_part(&self.outline_m, &self.holes_m, self.size_m, &self.refine)?;
        let made = FlatPart {
            mesh: &mesh,
            thickness_m: self.thickness_m,
            rings: &self.rings,
            youngs_modulus_pa: self.youngs_modulus_pa,
            poisson_ratio: self.poisson_ratio,
            density_kg_m3: self.density_kg_m3,
            supports: &self.supports,
            forces: &self.forces,
            acceleration_m_s2: self.acceleration_m_s2,
            spin_rad_s: self.spin_rad_s,
            spin_centre_m: self.spin_centre_m,
        }
        .solve()?;
        let peak = |region: Option<&Region>, v: &[f64]| {
            mesh.points.iter().zip(v).filter(|(p, _)| region.is_none_or(|r| r.holds(**p))).fold(None, |m: Option<(f64, [f64; 2])>, (p, s)| if m.is_none_or(|q| *s > q.0) { Some((*s, *p)) } else { m })
        };
        let mut probes = serde_json::Map::new();
        for p in &self.probes {
            let (Some(mises), Some(pull)) = (peak(Some(&p.region), &made.von_mises_pa), peak(Some(&p.region), &made.tension_pa)) else {
                return Err(crate::SolverError::InvalidInput(format!("no corner of a triangle lies in the probe {:?}", p.name)));
            };
            probes.insert(p.name.clone(), json!({"von_mises_pa": mises.0, "at_m": mises.1, "tension_pa": pull.0}));
        }
        let long: Vec<f64> = made.displacement_m.iter().map(|d| (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()).collect();
        let most = peak(None, &made.von_mises_pa).unwrap_or_default();
        json(
            out,
            m,
            "flat_part.json",
            &json!({"points_m": mesh.points, "triangles": mesh.triangles, "displacement_m": made.displacement_m, "von_mises_pa": made.von_mises_pa, "tension_pa": made.tension_pa,
                "max_von_mises_pa": most.0, "max_at_m": most.1, "probes": probes, "reaction_n": made.reaction_n}),
        )?;
        let grid = VtuMesh {
            points: mesh.points.iter().map(|p| Vec3::new(p[0], p[1], 0.0)).collect(),
            cells: mesh.triangles.iter().map(|t| Cell { cell_type: CellType::Triangle, nodes: t.to_vec() }).collect(),
        };
        let moved = made.displacement_m.iter().map(|d| Vec3::new(d[0], d[1], d[2])).collect();
        write_field(out, m, "flat_part.vtu", &grid, vec![DataArray::vector("displacement_m", moved), DataArray::scalar("von_mises_Pa", made.von_mises_pa), DataArray::scalar("tension_Pa", made.tension_pa)], vec![])?;
        metric(m, "max_von_mises_Pa", most.0);
        metric(m, "max_displacement_m", long.iter().copied().fold(0.0, f64::max));
        metric(m, "triangles", mesh.triangles.len() as f64);
        metric(m, "unknowns", made.unknowns as f64);
        for (k, name) in ["x", "y", "z"].iter().enumerate() {
            metric(m, &format!("reaction_{name}_N"), made.reaction_n[k]);
        }
        m.linear_solver_converged = Some(true);
        Ok(())
    }
}

/// A flat spring whose inner end sits on a hub, turned to a list of angles.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PlaneSpringCase {
    pub spring: PlaneSpring,
    pub angles_rad: Vec<f64>,
}

impl PlaneSpringCase {
    pub(crate) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        let states = self.spring.turn(&self.angles_rad)?;
        let col = |f: &dyn Fn(&crate::mechanics::SpringState) -> f64| states.iter().map(f).collect::<Vec<f64>>();
        csv(out, m, "spring.csv", &[
            ("angle_rad", &col(&|s| s.angle_rad)), ("torque_Nm", &col(&|s| s.torque_nm)), ("side_x_N", &col(&|s| s.side_force_n[0])),
            ("side_y_N", &col(&|s| s.side_force_n[1])), ("max_stress_Pa", &col(&|s| s.max_stress_pa)),
        ])?;
        let lines: Vec<_> = states.iter().map(|s| json!({"line_m": s.line_m, "stress_pa": s.stress_pa})).collect();
        json(out, m, "spring.json", &json!({"states": states, "lines": lines}))?;
        metric(m, "max_stress_Pa", states.iter().map(|s| s.max_stress_pa).fold(0.0, f64::max));
        metric(m, "max_side_force_N", states.iter().map(|s| s.side_force_n[0].hypot(s.side_force_n[1])).fold(0.0, f64::max));
        m.linear_solver_converged = Some(true);
        Ok(())
    }
}

/// A strip bent through a history of curvatures, beyond its yield strength.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct StripBendingCase {
    pub strip: StripBending,
}

impl StripBendingCase {
    pub(crate) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        let states = self.strip.run()?;
        json(out, m, "strip.json", &json!({"states": states}))?;
        metric(m, "max_stress_Pa", states.iter().map(|s| s.max_stress_pa).fold(0.0, f64::max));
        if let Some(last) = states.last() {
            metric(m, "rest_curvature_per_m", last.rest_curvature_per_m);
        }
        Ok(())
    }
}

/// A round shaft of several diameters in two bearings.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SteppedShaftCase {
    pub shaft: SteppedShaft,
}

impl SteppedShaftCase {
    pub(crate) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        let made = self.shaft.run()?;
        json(out, m, "shaft.json", &made)?;
        metric(m, "max_von_mises_Pa", made.stations.iter().map(|s| s.von_mises_pa).fold(0.0, f64::max));
        metric(m, "max_deflection_m", made.stations.iter().map(|s| s.deflection_m[0].hypot(s.deflection_m[1])).fold(0.0, f64::max));
        for (k, f) in made.bearing_force_n.iter().enumerate() {
            metric(m, &format!("bearing_{}_N", k + 1), f[0].hypot(f[1]));
        }
        m.linear_solver_converged = Some(true);
        Ok(())
    }
}

/// Two rounded flanks pressed together along a line.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LineContactCase {
    pub contact: LineContact,
}

impl LineContactCase {
    pub(crate) fn run(&self, out: &Path, m: &mut RunManifest) -> Result<()> {
        let made = self.contact.run()?;
        json(out, m, "contact.json", &made)?;
        metric(m, "peak_pressure_Pa", made.peak_pressure_pa);
        metric(m, "half_width_m", made.half_width_m);
        metric(m, "max_shear_Pa", made.max_shear_pa);
        Ok(())
    }
}
