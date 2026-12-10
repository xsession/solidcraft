//! Turning parts for `collocated_flow3d` (`turning_parts_v1`): a rotating region whose parts
//! move through the grid, step by step, instead of standing still in a turning frame.
//!
//! The parts' cells stay in the fluid mesh. At each step the parts are turned to their angle at
//! the step's end, Ω·t: a surface body by turning its triangles and finding the cell centres
//! inside the turned surface (the same winding-number test that makes a still body), a porous
//! block by turning each cell centre back by the angle and testing it against the block's box.
//! A cell inside a turned body is held at the body's velocity Ω×r by a strong implicit drag (a
//! penalty, so the cell is all but closed to the flow); a cell inside a turned porous block
//! takes the block's Darcy–Forchheimer drag on the air's velocity relative to the block.
//!
//! The flow is then the real transient one: blades shed wakes into the still air around them
//! and the vortices travel on, which a frozen rotor (MRF) cannot show. The price is a
//! staircase body that steps from cell to cell as it turns; keep the turn per step at the
//! outer radius below about half a cell. Conjugate heat transfer is not supported yet: a
//! moving solid would carry its heat with it.
//!
//! A lumped part (a plate thinner than a cell, which closes the grid faces it crosses rather
//! than holding cells) cannot step through the grid: it stays where it is and its walls move at
//! Ω×r, exact for a part that is round about the axis (a rotor's disc) and the frozen rotor's
//! treatment for any other.
use super::{CollocatedFlowCase, bodies::SurfaceBody, porous::PorousBlock, rotating::RotatingRegion};
use crate::{Result, core::Vec3, fvm::PolyMesh, require};
use std::collections::BTreeSet;

/// The implicit drag that holds a body's cells at the body's velocity, times 1/Δt.
const PENALTY: f64 = 400.0;

/// One turning region with its parts.
struct Turning {
    region: RotatingRegion,
    bodies: Vec<SurfaceBody>,
    porous: Vec<PorousBlock>,
    /// Lumped parts: still, their walls moving.
    walls: Vec<String>,
    /// The block's mesh cells: every cell the parts may sweep through.
    cells: Vec<usize>,
}

/// One region's parts: those that move through the grid, and the lumped ones whose walls move.
pub(super) struct Parts {
    region: RotatingRegion,
    bodies: Vec<SurfaceBody>,
    porous: Vec<PorousBlock>,
    walls: Vec<String>,
}

impl Parts {
    /// The region, the bodies and porous blocks that move through the grid, and the lumped
    /// bodies' names.
    pub(super) fn into_parts(self) -> (RotatingRegion, Vec<SurfaceBody>, Vec<PorousBlock>, Vec<String>) {
        (self.region, self.bodies, self.porous, self.walls)
    }
}

/// The turning regions of a case, split off the parts that stand still.
pub(super) struct TurningParts {
    turning: Vec<Turning>,
    /// Porous boxes in metres, per region and block: [min, max].
    boxes: Vec<Vec<[Vec3; 2]>>,
    viscosity: f64,
    dt: f64,
}

/// `p` turned by `angle` (radians, right-handed) about the unit axis `n` through `origin`.
fn turn(p: Vec3, origin: Vec3, n: Vec3, angle: f64) -> Vec3 {
    let d = p - origin;
    let (sin, cos) = angle.sin_cos();
    origin + d * cos + n.cross(d) * sin + n * (n.dot(d) * (1.0 - cos))
}

impl TurningParts {
    /// The case with its turning parts taken out (they are not solids of the mesh), and the
    /// parts; none when no region turns its parts.
    pub(super) fn split(case: &CollocatedFlowCase) -> Result<Option<(CollocatedFlowCase, Vec<Parts>)>> {
        let regions: Vec<&RotatingRegion> = case.rotating_regions.iter().filter(|r| !r.motion.is_frame()).collect();
        if regions.is_empty() {
            return Ok(None);
        }
        require(case.thermal.is_none(), "turning parts are not supported with conjugate heat transfer yet; turn them in a rotating frame for heat")?;
        require(!case.cut_cells, "turning parts are not supported with cut cells yet")?;
        require(case.mesh.xy_shear == 0.0, "turning parts need a grid without xy_shear")?;
        let mut taken = BTreeSet::new();
        let mut parts = vec![];
        for r in &regions {
            require(!r.parts.is_empty(), format!("rotating region {} turns its parts but names none", r.name))?;
            let mut bodies = vec![];
            let mut porous = vec![];
            let mut walls = vec![];
            for name in &r.parts {
                require(taken.insert(name.as_str()), format!("{name} turns in two rotating regions"))?;
                if let Some(body) = case.bodies.iter().find(|b| &b.name == name) {
                    if body.lumped {
                        walls.push(name.clone());
                        continue;
                    }
                    require(
                        !case.face_conditions.iter().any(|c| &c.body == name),
                        format!("{name} turns, so it cannot have conditions on its faces"),
                    )?;
                    bodies.push(body.clone());
                } else if let Some(block) = case.porous_blocks.iter().find(|b| &b.name == name) {
                    require(block.power_w.is_none(), format!("porous block {name} turns, so it cannot give heat"))?;
                    porous.push(block.clone());
                } else {
                    return Err(crate::SolverError::InvalidInput(format!(
                        "rotating region {} turns {name}, which is no surface body or porous block (grid obstacles cannot turn)",
                        r.name
                    )));
                }
            }
            parts.push(Parts { region: (*r).clone(), bodies, porous, walls });
        }
        let mut still = case.clone();
        let moving: BTreeSet<&str> =
            parts.iter().flat_map(|p| p.bodies.iter().map(|b| b.name.as_str()).chain(p.porous.iter().map(|b| b.name.as_str()))).collect();
        still.bodies.retain(|b| !moving.contains(b.name.as_str()));
        still.porous_blocks.retain(|b| !moving.contains(b.name.as_str()));
        Ok(Some((still, parts)))
    }

    pub(super) fn new(case: &CollocatedFlowCase, mesh: &PolyMesh, parts: Vec<Parts>) -> Result<Self> {
        let mut turning = vec![];
        let mut boxes = vec![];
        let nodes: [Vec<f64>; 3] = std::array::from_fn(|a| case.mesh.nodes(a));
        for Parts { region, bodies, porous, walls } in parts {
            let cells = mesh
                .cells()
                .iter()
                .enumerate()
                .filter(|(_, cell)| {
                    super::porous::background_index(case, cell.center)
                        .is_some_and(|index| (0..3).all(|a| (region.min[a]..region.max[a]).contains(&index[a])))
                })
                .map(|(c, _)| c)
                .collect();
            let mut region_boxes = vec![];
            for block in &porous {
                let corner = |at: [usize; 3]| -> Result<Vec3> {
                    let value = |a: usize| {
                        nodes[a]
                            .get(at[a])
                            .copied()
                            .ok_or_else(|| crate::SolverError::InvalidInput(format!("porous block {} lies outside the grid", block.name)))
                    };
                    Ok(Vec3::new(value(0)?, value(1)?, value(2)?))
                };
                region_boxes.push([corner(block.min)?, corner(block.max)?]);
            }
            boxes.push(region_boxes);
            turning.push(Turning { region, bodies, porous, walls, cells });
        }
        Ok(Self { turning, boxes, viscosity: case.config.kinematic_viscosity, dt: case.config.dt })
    }

    /// Moves the walls of the lumped parts at Ω×r: fills `profiles` for their faces.
    pub(super) fn spin_walls(&self, mesh: &PolyMesh, profiles: &mut crate::fvm::FaceProfiles) -> Result<()> {
        if self.turning.iter().all(|t| t.walls.is_empty()) {
            return Ok(());
        }
        if profiles.velocity.is_empty() {
            profiles.velocity = vec![None; mesh.face_count()];
        }
        for t in &self.turning {
            for name in &t.walls {
                let patch = mesh.patch_index(name)?;
                for (fi, face) in mesh.faces().iter().enumerate() {
                    if face.patch == Some(patch) {
                        require(profiles.velocity.get(fi).copied().flatten().is_none(), format!("{name} is both transferred and turning"))?;
                        if let Some(slot) = profiles.velocity.get_mut(fi) {
                            *slot = Some(t.region.frame_velocity(face.center));
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// The drag (1/s) and the velocity it pulls toward, per mesh cell, with the parts at their
    /// angle at `time`, for the air's `velocity`. Cells no part covers get none.
    pub(super) fn drag(&self, case: &CollocatedFlowCase, mesh: &PolyMesh, time: f64, velocity: &[Vec3]) -> Result<(Vec<f64>, Vec<Vec3>)> {
        let n = mesh.cell_count();
        require(velocity.len() == n, "velocity size")?;
        let mut beta = vec![0.0; n];
        let mut target = vec![Vec3::ZERO; n];
        let [nx, ny, _] = case.mesh.dimensions;
        for (t, boxes) in self.turning.iter().zip(&self.boxes) {
            let r = &t.region;
            let axis = r.axis * (1.0 / r.axis.norm());
            let angle = r.rpm * std::f64::consts::TAU / 60.0 * time;
            let mut inside: Vec<bool> = vec![];
            for body in &t.bodies {
                let mut turned = body.clone();
                for v in &mut turned.vertices {
                    let p = turn(Vec3::new(v[0], v[1], v[2]), r.axis_point, axis, angle);
                    *v = [p.x, p.y, p.z];
                }
                let flags = turned.voxelize(&case.mesh)?;
                if inside.is_empty() {
                    inside = flags;
                } else {
                    inside.iter_mut().zip(flags).for_each(|(a, b)| *a |= b);
                }
            }
            for &c in &t.cells {
                let centre = mesh.cells()[c].center;
                let moving = r.frame_velocity(centre);
                let solid = !inside.is_empty()
                    && super::porous::background_index(case, centre)
                        .is_some_and(|[i, j, k]| inside.get((k * ny + j) * nx + i).copied().unwrap_or(false));
                if solid {
                    beta[c] = PENALTY / self.dt;
                    target[c] = moving;
                    continue;
                }
                if t.porous.is_empty() {
                    continue;
                }
                let back = turn(centre, r.axis_point, axis, -angle);
                for (block, [low, high]) in t.porous.iter().zip(boxes) {
                    let within = (0..3).all(|a| (low.component(a)..high.component(a)).contains(&back.component(a)));
                    if within {
                        let slip = (velocity[c] - moving).norm();
                        beta[c] = self.viscosity * block.viscous_resistance_per_m2 + 0.5 * block.inertial_resistance_per_m * slip;
                        target[c] = moving;
                        break;
                    }
                }
            }
        }
        Ok((beta, target))
    }

    /// Report rows: per region, its parts, its speed and the turns made by `time`.
    pub(super) fn report(&self, time: f64) -> Vec<serde_json::Value> {
        self.turning
            .iter()
            .map(|t| {
                let r = &t.region;
                serde_json::json!({"name": r.name, "model": "turning_parts", "rpm": r.rpm, "parts": r.parts,
                    "axis_point_m": [r.axis_point.x, r.axis_point.y, r.axis_point.z], "axis": [r.axis.x, r.axis.y, r.axis.z],
                    "cells": t.cells.len(), "turns": r.rpm / 60.0 * time})
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_quarter_turn_about_z_takes_x_to_y() {
        let p = turn(Vec3::new(2.0, 0.0, 5.0), Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0), std::f64::consts::FRAC_PI_2);
        assert!((p - Vec3::new(1.0, 1.0, 5.0)).norm() < 1e-12, "{p:?}");
    }
}
