//! A laptop blower from its numbers: impeller, scroll, covers, inlets, outlet and fins, the
//! changes that may make it quieter, and the plates that block its openings in a test.
//!
//! Everything is made of [`Prism`]s, flat shapes with a thickness along the axis (z), so one
//! description gives the solver's closed surfaces, a drawing in the view and the sketches and
//! extrusions of a SolidCraft design ([`cad_script`]). Lengths are millimetres, angles degrees,
//! the axis is x = y = 0, the lower cover's outer face z = 0, and the impeller turns
//! counter-clockwise seen from +z. The outlet looks toward +y.
//!
//! The numbers of [`BlowerDesign::default`] are those of a blower of the common 5.6 mm class put
//! together from published dimensions; it is not any maker's fan.
use cad_geom::det::DetMath as _;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

use crate::{Error, Result};

const FULL: f64 = 360.0;

/// The numbers of a blower. Lengths in mm, angles in degrees.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct BlowerDesign {
    pub impeller_diameter: f64,
    pub hub_diameter: f64,
    pub blades: usize,
    pub blade_thickness: f64,
    /// Blade angles from the direction of turning, at the hub and at the edge.
    pub inlet_angle: f64,
    pub outlet_angle: f64,
    /// How far blades stand off even spacing, as a share of the pitch, and in how many waves.
    pub spacing_change: f64,
    pub spacing_waves: usize,
    /// Notches in the blades' outer edge.
    pub notch_depth: f64,
    pub notches: usize,
    /// Raised ribs along the outer part of the blades' suction side; the channels lie between.
    pub channel_depth: f64,
    /// How many channels, and from which share of the blade's length outward.
    pub channels: usize,
    pub channel_start: f64,
    /// How far a blade's upper edge runs ahead of its lower one, degrees: its wake then meets the
    /// tongue bit by bit.
    pub blade_skew: f64,
    pub housing_height: f64,
    pub cover_thickness: f64,
    /// Air between blades and covers.
    pub cover_gap: f64,
    pub wall_thickness: f64,
    /// Air between the blades and the tongue, and the tongue's radius.
    pub tongue_gap: f64,
    pub tongue_radius: f64,
    pub tongue_angle: f64,
    /// How far the tongue stands back at the upper cover, degrees; upright at 0.
    pub tongue_slant: f64,
    /// Air between the blades and the wall: where the scroll's spiral starts and where it ends.
    /// A tongue with a gap of its own joins the spiral within an eighth of a turn, so that it
    /// does not make the housing larger.
    pub scroll_start_gap: f64,
    pub scroll_gap: f64,
    /// Dents in the scroll's wall, or grooves that run along it with the air.
    pub dent_depth: f64,
    pub wall_texture: WallTexture,
    pub dent_pitch: f64,
    /// Where the outlet ends, from the axis.
    pub outlet_y: f64,
    pub fin_length: f64,
    /// Width of the post between the outlet and a second one beside the tongue, which blows out
    /// to the side through fins of its own; 0 for no second outlet.
    pub corner_post: f64,
    pub inlet_diameter: f64,
    /// A step in the inlet's edge: the outer half of the cover opens this much wider.
    pub inlet_step: f64,
    pub lower_inlet_diameter: f64,
    pub motor_plate_diameter: f64,
    pub struts: usize,
}

impl Default for BlowerDesign {
    fn default() -> Self {
        Self {
            impeller_diameter: 48.0,
            hub_diameter: 22.0,
            blades: 29,
            blade_thickness: 0.6,
            inlet_angle: 40.0,
            outlet_angle: 90.0,
            spacing_change: 0.0,
            spacing_waves: 3,
            notch_depth: 0.0,
            notches: 3,
            channel_depth: 0.0,
            channels: 3,
            channel_start: 0.45,
            blade_skew: 0.0,
            housing_height: 5.6,
            cover_thickness: 0.5,
            cover_gap: 0.5,
            wall_thickness: 1.0,
            tongue_gap: 1.25,
            tongue_radius: 0.5,
            tongue_angle: 125.0,
            tongue_slant: 0.0,
            scroll_start_gap: 1.25,
            scroll_gap: 9.0,
            dent_depth: 0.0,
            wall_texture: WallTexture::Dents,
            dent_pitch: 1.5,
            outlet_y: 36.0,
            fin_length: 6.0,
            corner_post: 0.0,
            inlet_diameter: 30.0,
            inlet_step: 0.0,
            lower_inlet_diameter: 30.0,
            motor_plate_diameter: 22.0,
            struts: 3,
        }
    }
}

/// What `dent_depth` cuts into the scroll's wall.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum WallTexture {
    /// Staggered dents.
    #[default]
    Dents,
    /// Grooves along the wall, one above the other.
    Grooves,
}

/// Slices that a slanted tongue or a skewed blade is made of, at least.
const SLICES: usize = 8;

/// Where the plate over an opening leaves air.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum BlockPattern {
    /// One plate in the middle.
    #[default]
    Centred,
    /// One plate from one side.
    Asymmetric,
    /// Several strips spread over the opening.
    Distributed,
}

impl BlockPattern {
    pub const ALL: [Self; 3] = [Self::Centred, Self::Asymmetric, Self::Distributed];

    pub fn name(self) -> &'static str {
        match self {
            Self::Centred => "centred",
            Self::Asymmetric => "asymmetric",
            Self::Distributed => "distributed",
        }
    }
}

/// How much of the openings' area is covered, each on its own.
#[derive(Clone, Copy, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub struct Blockage {
    /// Percent of the area of both inlets, 0 to 95.
    pub inlet: f64,
    /// Percent of the outlet's area, 0 to 95.
    pub outlet: f64,
    pub pattern: BlockPattern,
}

/// Which part a prism belongs to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Part {
    Impeller,
    Housing,
    Plate,
}

/// The space between two lines of equally many points, from `z.0` to `z.1`: a ring when closed,
/// else a strip. Going along the lines, `right` lies to the right of `left`.
#[derive(Clone, Debug, PartialEq)]
pub struct Prism {
    pub name: String,
    pub part: Part,
    pub left: Vec<[f64; 2]>,
    pub right: Vec<[f64; 2]>,
    pub closed: bool,
    /// Its lines are smooth curves, not corner to corner.
    pub smooth: bool,
    pub z: (f64, f64),
}

/// A closed triangle surface, wound counter-clockwise seen from outside.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Surface {
    pub name: String,
    pub vertices: Vec<[f64; 3]>,
    pub triangles: Vec<[u32; 3]>,
}

fn polar(r: f64, degrees: f64) -> [f64; 2] {
    let a = degrees.to_radians();
    [r * a.det_cos(), r * a.det_sin()]
}

fn arc(r: f64, from: f64, to: f64, steps: usize) -> Vec<[f64; 2]> {
    (0..=steps).map(|i| polar(r, from + (to - from) * i as f64 / steps as f64)).collect()
}

/// A whole turn in `n` points, without the first again.
fn circle(centre: [f64; 2], r: f64, n: usize) -> Vec<[f64; 2]> {
    (0..n).map(|i| polar(r, FULL * i as f64 / n as f64)).map(|p| [p[0] + centre[0], p[1] + centre[1]]).collect()
}

fn area(points: &[[f64; 2]]) -> f64 {
    0.5 * points.iter().zip(points.iter().cycle().skip(1)).map(|(a, b)| a[0] * b[1] - b[0] * a[1]).sum::<f64>()
}

impl Prism {
    fn ring(name: impl Into<String>, part: Part, inner: Vec<[f64; 2]>, outer: Vec<[f64; 2]>, z: (f64, f64)) -> Self {
        // Counter-clockwise the inside lies to the left.
        Self { name: name.into(), part, left: inner, right: outer, closed: true, smooth: false, z }
    }

    /// A full disc: a ring about a speck, which the outline then leaves out.
    fn disc(name: impl Into<String>, part: Part, centre: [f64; 2], r: f64, z: (f64, f64)) -> Self {
        Self { name: name.into(), part, left: vec![centre; 2], right: circle(centre, r, 72), closed: true, smooth: false, z }
    }

    /// The outlines in the plane, counter-clockwise: the outer one, then a hole.
    pub fn outlines(&self) -> Vec<Vec<[f64; 2]>> {
        if self.is_disc() {
            return vec![self.right.clone()];
        }
        if self.closed {
            return vec![self.right.clone(), self.left.clone()];
        }
        vec![self.right.iter().copied().chain(self.left.iter().rev().copied()).collect()]
    }

    fn is_disc(&self) -> bool {
        self.closed && self.left.len() == 2
    }

    pub fn volume(&self) -> f64 {
        let loops = self.outlines();
        (area(&loops[0]).abs() - loops.get(1).map_or(0.0, |l| area(l).abs())) * (self.z.1 - self.z.0)
    }

    /// The middle of its volume, in the plane.
    fn moment(&self) -> [f64; 2] {
        let mut out = [0.0; 2];
        for (i, l) in self.outlines().iter().enumerate() {
            let sign = if i == 0 { 1.0 } else { -1.0 } * area(l).signum();
            for (a, b) in l.iter().zip(l.iter().cycle().skip(1)) {
                let cross = a[0] * b[1] - b[0] * a[1];
                for (o, (x, y)) in out.iter_mut().zip([(a[0], b[0]), (a[1], b[1])]) {
                    *o += sign * cross * (x + y) / 6.0;
                }
            }
        }
        out.map(|v| v * (self.z.1 - self.z.0))
    }

    /// Add its surface to `to`.
    fn mesh(&self, to: &mut Surface) {
        let first = to.vertices.len() as u32;
        let (z0, z1) = self.z;
        if self.is_disc() {
            let n = self.right.len() as u32;
            let c = self.left[0];
            to.vertices.extend(self.right.iter().flat_map(|p| [[p[0], p[1], z0], [p[0], p[1], z1]]));
            to.vertices.extend([[c[0], c[1], z0], [c[0], c[1], z1]]);
            let at = |i: u32, top: u32| first + 2 * (i % n) + top;
            let (low, high) = (first + 2 * n, first + 2 * n + 1);
            for i in 0..n {
                to.triangles.extend([
                    [at(i, 0), at(i + 1, 0), at(i + 1, 1)],
                    [at(i, 0), at(i + 1, 1), at(i, 1)],
                    [low, at(i + 1, 0), at(i, 0)],
                    [high, at(i, 1), at(i + 1, 1)],
                ]);
            }
            return;
        }
        let n = self.left.len() as u32;
        for (l, r) in self.left.iter().zip(&self.right) {
            to.vertices.extend([[l[0], l[1], z0], [l[0], l[1], z1], [r[0], r[1], z0], [r[0], r[1], z1]]);
        }
        // Corner 0 left low, 1 left high, 2 right low, 3 right high.
        let at = |i: u32, corner: u32| first + 4 * (i % n) + corner;
        let mut face = |a: u32, b: u32, c: u32, d: u32| to.triangles.extend([[a, b, c], [a, c, d]]);
        for i in 0..if self.closed { n } else { n - 1 } {
            let j = i + 1;
            face(at(i, 2), at(j, 2), at(j, 3), at(i, 3));
            face(at(j, 0), at(i, 0), at(i, 1), at(j, 1));
            face(at(i, 1), at(i, 3), at(j, 3), at(j, 1));
            face(at(i, 2), at(i, 0), at(j, 0), at(j, 2));
        }
        if !self.closed {
            face(at(0, 0), at(0, 2), at(0, 3), at(0, 1));
            face(at(n - 1, 2), at(n - 1, 0), at(n - 1, 1), at(n - 1, 3));
        }
    }
}

/// Prisms as surfaces: those that share a name in one.
pub fn surfaces(prisms: &[Prism]) -> Vec<Surface> {
    let mut out: Vec<Surface> = Vec::new();
    for prism in prisms {
        let index = out.iter().position(|s| s.name == prism.name).unwrap_or_else(|| {
            out.push(Surface { name: prism.name.clone(), ..Default::default() });
            out.len() - 1
        });
        prism.mesh(&mut out[index]);
    }
    out
}

/// The surfaces as one binary STL file (mm).
pub fn stl(prisms: &[Prism]) -> Vec<u8> {
    let all = surfaces(prisms);
    let count: usize = all.iter().map(|s| s.triangles.len()).sum();
    let mut out = vec![0u8; 80];
    out[..19].copy_from_slice(b"SolidCraft blower  ");
    out.extend((count as u32).to_le_bytes());
    for s in &all {
        for t in &s.triangles {
            let [a, b, c] = t.map(|i| s.vertices[i as usize]);
            let (u, v) = ([0, 1, 2].map(|k| b[k] - a[k]), [0, 1, 2].map(|k| c[k] - a[k]));
            let n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
            let size = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt().max(1e-30);
            for value in n.map(|v| v / size).into_iter().chain(a).chain(b).chain(c) {
                out.extend((value as f32).to_le_bytes());
            }
            out.extend([0, 0]);
        }
    }
    out
}

impl BlowerDesign {
    pub fn radius(&self) -> f64 {
        0.5 * self.impeller_diameter
    }

    /// The blades' lower and upper edges.
    pub fn blade_z(&self) -> (f64, f64) {
        let low = self.cover_thickness + self.cover_gap;
        (low, self.housing_height - low)
    }

    /// Refuse numbers that make no fan, saying which.
    pub fn check(&self) -> Result<()> {
        let need = |ok: bool, what: String| if ok { Ok(()) } else { Err(Error::Invalid(what)) };
        let all = [
            self.impeller_diameter,
            self.hub_diameter,
            self.blade_thickness,
            self.inlet_angle,
            self.outlet_angle,
            self.spacing_change,
            self.notch_depth,
            self.channel_depth,
            self.channel_start,
            self.blade_skew,
            self.tongue_slant,
            self.housing_height,
            self.cover_thickness,
            self.cover_gap,
            self.wall_thickness,
            self.tongue_gap,
            self.tongue_radius,
            self.tongue_angle,
            self.scroll_start_gap,
            self.scroll_gap,
            self.dent_depth,
            self.dent_pitch,
            self.outlet_y,
            self.fin_length,
            self.corner_post,
            self.inlet_diameter,
            self.inlet_step,
            self.lower_inlet_diameter,
            self.motor_plate_diameter,
        ];
        need(all.iter().all(|v| v.is_finite() && *v >= 0.0), "every number of the blower must be 0 or more".into())?;
        need((10.0..=300.0).contains(&self.impeller_diameter), "the impeller's diameter must be 10 to 300 mm".into())?;
        need(
            self.hub_diameter >= 2.0 && self.hub_diameter < 0.8 * self.impeller_diameter,
            "the hub must be at least 2 mm and under 80 % of the impeller".into(),
        )?;
        need((3..=99).contains(&self.blades), "a blower has 3 to 99 blades".into())?;
        let pitch = std::f64::consts::PI * self.hub_diameter / self.blades as f64;
        need(
            self.blade_thickness >= 0.1 && self.blade_thickness < 0.7 * pitch,
            format!("the blades leave no air between them at the hub: {:.2} mm apart, so at most {:.2} mm thick", pitch, 0.7 * pitch),
        )?;
        need(
            (15.0..=165.0).contains(&self.inlet_angle) && (15.0..=165.0).contains(&self.outlet_angle),
            "blade angles must be 15 to 165 degrees".into(),
        )?;
        need(
            self.spacing_change <= 0.3 && (1..=12).contains(&self.spacing_waves),
            "blade spacing may change by at most 30 % of the pitch, in 1 to 12 waves".into(),
        )?;
        let (low, high) = self.blade_z();
        need(
            self.cover_thickness >= 0.2 && self.cover_gap >= 0.1 && high - low >= 1.0,
            "covers of 0.2 mm, gaps of 0.1 mm and blades of 1 mm height are the least".into(),
        )?;
        need(self.notch_depth <= 0.2 * self.radius() && self.notches <= 8, "notches may take a fifth of the radius, at most 8".into())?;
        need(
            (1..=8).contains(&self.channels) && self.channel_start <= 0.8,
            "the blades take 1 to 8 channels that begin within 80 % of their length".into(),
        )?;
        need(self.blade_skew <= 20.0, "the blades may be skewed by 20 degrees at most".into())?;
        need(self.channel_depth <= self.blade_thickness, "the ribs may stand out by a blade's thickness at most".into())?;
        need(
            self.tongue_gap >= 0.3 && self.tongue_gap < self.scroll_gap && self.scroll_start_gap >= 0.3 && self.scroll_start_gap < self.scroll_gap,
            "the gaps at the tongue and at the scroll's start must be at least 0.3 mm and less than at its end".into(),
        )?;
        need(
            (0.3..=5.0).contains(&self.tongue_radius) && (95.0..=175.0).contains(&self.tongue_angle),
            "the tongue's radius must be 0.3 to 5 mm, its angle 95 to 175 degrees".into(),
        )?;
        let slanted = self.leaning(1.0);
        need(
            self.tongue_slant == 0.0
                || (self.tongue_slant <= 30.0
                    && slanted.tongue_angle >= if self.corner_post > 0.0 { 135.0 } else { 95.0 }
                    && slanted.scroll_start_gap >= 0.3),
            "the tongue may stand back by 30 degrees at most, and no further than to 95 degrees (135 beside a second outlet)".into(),
        )?;
        need(
            self.wall_thickness >= 0.3 && self.dent_depth < self.wall_thickness - 0.2 && self.dent_pitch >= 0.4,
            "the wall needs 0.3 mm, 0.2 mm of it behind the dents".into(),
        )?;
        need(
            self.outlet_y >= self.radius() + self.fin_length + 2.0,
            format!("the outlet must end at least {:.1} mm from the axis to clear impeller and fins", self.radius() + self.fin_length + 2.0),
        )?;
        let top = self.tongue_centre()[1] + self.tongue_radius;
        need(self.outlet_y > top + 1.0, "the outlet must end beyond the tongue".into())?;
        let (low, high) = self.side_outlet_y();
        need(
            self.corner_post == 0.0 || (self.corner_post >= 0.5 && self.tongue_angle >= 135.0 && high - low >= 3.0),
            "a second outlet needs a post of 0.5 mm, a tongue at 135 degrees or more and 3 mm between them".into(),
        )?;
        let (left, right) = self.outlet_x();
        need(right - left >= 3.0, "the outlet must be 3 mm wide or more".into())?;
        need(
            self.inlet_diameter > self.hub_diameter && self.inlet_diameter + 2.0 * self.inlet_step < self.impeller_diameter + 2.0 * self.tongue_gap,
            "the inlet must be wider than the hub and narrower than the impeller".into(),
        )?;
        need(
            self.lower_inlet_diameter == 0.0
                || (self.lower_inlet_diameter > self.motor_plate_diameter && self.lower_inlet_diameter < self.impeller_diameter),
            "the lower inlet must be wider than the motor's plate and narrower than the impeller (0 for none)".into(),
        )?;
        need(self.motor_plate_diameter >= 2.0 && self.struts <= 12, "the motor's plate needs 2 mm, and at most 12 struts".into())
    }

    /// Where each blade starts, degrees.
    pub fn blade_angles(&self) -> Vec<f64> {
        let pitch = FULL / self.blades as f64;
        (0..self.blades)
            .map(|i| {
                let even = i as f64 * pitch;
                even + self.spacing_change * pitch * (even * self.spacing_waves as f64).to_radians().det_sin()
            })
            .collect()
    }

    /// A blade's middle line from the hub to `reach`: radius and angle behind its start.
    fn camber(&self, reach: f64) -> Vec<(f64, f64)> {
        const STEPS: usize = 24;
        let (from, to) = (0.5 * self.hub_diameter - 0.3, self.radius());
        let angle = |r: f64| (self.inlet_angle + (self.outlet_angle - self.inlet_angle) * ((r - from) / (to - from)).clamp(0.0, 1.0)).to_radians();
        let slope = |r: f64| -angle(r).det_cos() / angle(r).det_sin() / r;
        let step = (reach - from) / STEPS as f64;
        let mut turned = 0.0;
        let mut out = vec![(from, 0.0)];
        for i in 0..STEPS {
            let r = from + i as f64 * step;
            turned += step * slope(r + 0.5 * step);
            out.push((r + step, turned.to_degrees()));
        }
        out
    }

    /// The design as it is at a share of the height: a slanted tongue stands further back there, and
    /// the spiral stays where it was.
    fn leaning(&self, share: f64) -> Self {
        let mut d = self.clone();
        if self.tongue_slant > 0.0 {
            d.tongue_angle -= self.tongue_slant * share;
            d.keep_spiral(self);
        }
        d
    }

    /// After the tongue moved along the wheel, start the spiral where that of `before` would be.
    fn keep_spiral(&mut self, before: &Self) {
        let share = (before.tongue_angle - self.tongue_angle) / (FULL - self.tongue_angle);
        self.scroll_start_gap = (before.scroll_start_gap - before.scroll_gap * share) / (1.0 - share);
    }

    fn blade(&self, start: f64, reach: f64, rib: f64) -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
        let line = self.camber(reach);
        let points: Vec<[f64; 2]> = line.iter().map(|(r, a)| polar(*r, start + a)).collect();
        let half = 0.5 * self.blade_thickness;
        let mut left = Vec::new();
        let mut right = Vec::new();
        for (i, p) in points.iter().enumerate() {
            let (a, b) = (points[i.saturating_sub(1)], points[(i + 1).min(points.len() - 1)]);
            let d = [b[0] - a[0], b[1] - a[1]];
            let size = (d[0] * d[0] + d[1] * d[1]).sqrt();
            let n = [-d[1] / size, d[0] / size];
            // Going outward the left is ahead (pressure side), the right behind (suction side).
            let share = i as f64 / (points.len() - 1) as f64;
            let back = half + rib * ((share - self.channel_start) / 0.15).clamp(0.0, 1.0);
            left.push([p[0] + half * n[0], p[1] + half * n[1]]);
            right.push([p[0] - back * n[0], p[1] - back * n[1]]);
        }
        (left, right)
    }

    /// Hub and blades. Blades of one height in one name.
    pub fn impeller(&self) -> Vec<Prism> {
        let (low, high) = self.blade_z();
        let height = high - low;
        let mut out = vec![Prism::disc("Hub", Part::Impeller, [0.0; 2], 0.5 * self.hub_diameter, (low, high))];
        // Notches and ribs alternate along the height, starting and ending with plain blade.
        let (notched, ribbed) = (self.notch_depth > 0.0 && self.notches > 0, self.channel_depth > 0.0);
        let count = match (notched, ribbed) {
            (false, false) => {
                if self.blade_skew > 0.0 {
                    SLICES
                } else {
                    1
                }
            }
            (true, _) => 2 * self.notches + 1,
            (false, true) => 2 * self.channels + 1,
        };
        for k in 0..count {
            let z = (low + height * k as f64 / count as f64, low + height * (k + 1) as f64 / count as f64);
            let odd = k % 2 == 1;
            let reach = self.radius() - if notched && odd { self.notch_depth } else { 0.0 };
            let rib = if ribbed && !odd { self.channel_depth } else { 0.0 };
            let name = if count == 1 { "Blades".to_owned() } else { format!("Blades, layer {}", k + 1) };
            let ahead = self.blade_skew * ((k as f64 + 0.5) / count as f64 - 0.5);
            for start in self.blade_angles() {
                let start = start + ahead;
                let (left, right) = self.blade(start, reach, rib);
                out.push(Prism { name: name.clone(), part: Part::Impeller, left, right, closed: false, smooth: true, z });
            }
        }
        out
    }

    fn scroll_radius(&self, angle: f64) -> f64 {
        let share = (angle - self.tongue_angle) / (FULL - self.tongue_angle);
        let near = (1.0 - (angle - self.tongue_angle) / 45.0).clamp(0.0, 1.0);
        let joined = near * near * (3.0 - 2.0 * near);
        self.radius() + self.scroll_start_gap + (self.scroll_gap - self.scroll_start_gap) * share + (self.tongue_gap - self.scroll_start_gap) * joined
    }

    fn tongue_centre(&self) -> [f64; 2] {
        polar(self.radius() + self.tongue_gap + self.tongue_radius, self.tongue_angle)
    }

    /// The outlet's sides, x.
    pub fn outlet_x(&self) -> (f64, f64) {
        (self.duct_x() + self.corner_post, self.radius() + self.scroll_gap)
    }

    /// Where the wall beside the tongue stands, or the second outlet opens.
    fn duct_x(&self) -> f64 {
        self.tongue_centre()[0] + self.tongue_radius
    }

    /// Where the fins of a second outlet end.
    pub fn side_end_x(&self) -> f64 {
        self.duct_x() - self.fin_length
    }

    /// The second outlet's sides, y: from the tongue's wall to the post.
    pub fn side_outlet_y(&self) -> (f64, f64) {
        let out = self.wall_ray(self.side_end_x());
        (out[1].max(self.wall_ray(self.duct_x())[1]) + self.wall_thickness, self.outlet_y - self.fin_length - self.corner_post)
    }

    /// The point at `x` of the line from the axis along which the tongue's wall runs outward.
    fn wall_ray(&self, x: f64) -> [f64; 2] {
        let a = (self.tongue_angle - 0.5).to_radians();
        [x, x * a.det_sin() / a.det_cos()]
    }

    /// The housing's outline seen from above, counter-clockwise from the tongue.
    fn outline(&self) -> Vec<[f64; 2]> {
        let (left, right) = self.outlet_x();
        let w = self.wall_thickness;
        let mut out: Vec<[f64; 2]> = Vec::new();
        for i in 0..=94 {
            let angle = self.tongue_angle + (FULL - self.tongue_angle) * i as f64 / 94.0;
            // Beside the tongue the cover reaches over all of it.
            let tongue = if i < 4 { self.radius() + self.tongue_gap + 2.0 * self.tongue_radius - w } else { 0.0 };
            let r = self.scroll_radius(angle).max(tongue);
            out.push(polar(r + w, angle));
        }
        out.push([right + w, 0.5 * self.outlet_y]);
        out.push([right + w, self.outlet_y]);
        out.push([0.0, self.outlet_y]);
        if self.corner_post > 0.0 {
            let end = self.side_end_x();
            out.push([end, self.outlet_y]);
            out.push(self.wall_ray(end));
        } else {
            out.push([left - w, self.outlet_y]);
        }
        out
    }

    /// A cover with a round hole: strips from the hole to the outline, point to point.
    fn cover(&self, name: &str, hole: f64, z: (f64, f64)) -> Prism {
        let outline = self.outline();
        let hole = outline.iter().map(|p| {
            let r = (p[0] * p[0] + p[1] * p[1]).sqrt();
            [p[0] * hole / r, p[1] * hole / r]
        });
        Prism::ring(name, Part::Housing, hole.collect(), outline.clone(), z)
    }

    /// Covers, motor plate, struts, scroll, tongue and outlet walls.
    pub fn housing(&self) -> Vec<Prism> {
        let (c, h) = (self.cover_thickness, self.housing_height);
        let mut out = Vec::new();
        let hole = 0.5 * self.inlet_diameter;
        if self.inlet_step > 0.0 {
            out.push(self.cover("Upper cover", hole, (h - c, h - 0.5 * c)));
            out.push(self.cover("Upper cover, step", hole + self.inlet_step, (h - 0.5 * c, h)));
        } else {
            out.push(self.cover("Upper cover", hole, (h - c, h)));
        }
        let plate = 0.5 * self.motor_plate_diameter;
        if self.lower_inlet_diameter > 0.0 {
            let lower = 0.5 * self.lower_inlet_diameter;
            out.push(self.cover("Lower cover", lower, (0.0, c)));
            out.push(Prism::disc("Motor plate", Part::Housing, [0.0; 2], plate, (0.0, c)));
            for k in 0..self.struts {
                let a = 30.0 + FULL * k as f64 / self.struts as f64;
                let (along, across) = (polar(1.0, a), polar(1.0, a + 90.0));
                let side = |s: f64| [plate - 0.5, lower + 0.5].map(|r| [r * along[0] + s * across[0], r * along[1] + s * across[1]]).to_vec();
                out.push(Prism {
                    name: "Struts".into(),
                    part: Part::Housing,
                    left: side(1.0),
                    right: side(-1.0),
                    closed: false,
                    smooth: false,
                    z: (0.0, c),
                });
            }
        } else {
            out.push(self.cover("Lower cover", 0.05, (0.0, c)));
        }
        // The walls reach a little into the covers, so that nothing leaks between them.
        let (low, high) = (0.5 * c, h - 0.5 * c);
        let dents = self.dent_depth > 0.0;
        let least = if self.tongue_slant > 0.0 { SLICES } else { 1 };
        let rows = if dents { ((h - 2.0 * c) / (0.5 * self.dent_pitch)).round().max(3.0) as usize } else { 1 }.max(least);
        for row in 0..rows {
            let this = self.leaning((row as f64 + 0.5) / rows as f64);
            let z = (low + (high - low) * row as f64 / rows as f64, low + (high - low) * (row + 1) as f64 / rows as f64);
            let mut inner = Vec::new();
            let mut outer = Vec::new();
            let mut add = |angle: f64, deeper: f64| {
                let r = this.scroll_radius(angle);
                inner.push(polar(r + deeper, angle));
                // A hair inside the covers' edge: two outlines that nearly coincide make a CAD
                // kernel's joins fail.
                outer.push(polar(r + self.wall_thickness - 0.02, angle));
            };
            let turn = FULL - this.tongue_angle;
            let cut = dents && row % 2 == 1;
            if cut && self.wall_texture == WallTexture::Dents {
                // Dents half a pitch long, every other row shifted by half a pitch.
                let count = (turn.to_radians() * self.scroll_radius(0.5 * (FULL + self.tongue_angle)) / self.dent_pitch).round().max(1.0);
                let step = turn / count;
                let shift = if row % 4 == 3 { 0.25 } else { 0.0 };
                for i in 0..count as usize {
                    let at = |share: f64| this.tongue_angle + (i as f64 + share + shift) * step;
                    add(at(0.01), 0.0);
                    add(at(0.13), self.dent_depth);
                    add(at(0.5), self.dent_depth);
                    add(at(0.62), 0.0);
                }
                add(FULL, 0.0);
            } else {
                for i in 0..=120 {
                    add(this.tongue_angle + turn * f64::from(i) / 120.0, if cut { self.dent_depth } else { 0.0 });
                }
            }
            let name = if rows == 1 { "Scroll wall".to_owned() } else { format!("Scroll wall, layer {}", row + 1) };
            out.push(Prism { name, part: Part::Housing, left: inner, right: outer, closed: false, smooth: !cut, z });
        }
        let (_, right) = self.outlet_x();
        let w = self.wall_thickness;
        let wall = |name: String, x: (f64, f64), from: f64, z: (f64, f64)| Prism {
            name,
            part: Part::Housing,
            left: vec![[x.0, from], [x.0, self.outlet_y]],
            right: vec![[x.1, from], [x.1, self.outlet_y]],
            closed: false,
            smooth: false,
            z,
        };
        for slice in 0..least {
            let this = self.leaning((slice as f64 + 0.5) / least as f64);
            let z = (low + (high - low) * slice as f64 / least as f64, low + (high - low) * (slice + 1) as f64 / least as f64);
            let named = |name: &str| if least == 1 { name.to_owned() } else { format!("{name}, layer {}", slice + 1) };
            let tongue = this.tongue_centre();
            out.push(Prism::disc(named("Tongue"), Part::Housing, tongue, self.tongue_radius, z));
            if self.corner_post > 0.0 {
                // The tongue's wall runs outward to the fins' end.
                let (from, to) = (this.wall_ray(this.duct_x() - 0.5 * self.tongue_radius), this.wall_ray(self.side_end_x()));
                let side = |up: f64| vec![[from[0], from[1] + up], [to[0], to[1] + up]];
                out.push(Prism {
                    name: named("Tongue wall"),
                    part: Part::Housing,
                    left: side(0.02),
                    right: side(w),
                    closed: false,
                    smooth: false,
                    z,
                });
            } else {
                let left = this.outlet_x().0;
                out.push(wall(named("Outlet wall, tongue side"), (left - w.min(2.0 * self.tongue_radius), left), tongue[1], z));
            }
        }
        if self.corner_post > 0.0 {
            out.push(wall(
                "Post between the outlets".into(),
                (self.side_end_x() + 0.02, self.outlet_x().0),
                self.outlet_y - self.fin_length - self.corner_post,
                (low, high),
            ));
        }
        out.push(wall("Outlet wall, scroll side".into(), (right, right + w), -0.01, (low, high)));
        out
    }

    /// Plates that cover the given shares of the openings.
    pub fn plates(&self, blockage: &Blockage) -> Result<Vec<Prism>> {
        for (what, share) in [("inlet", blockage.inlet), ("outlet", blockage.outlet)] {
            if !(0.0..=95.0).contains(&share) {
                return Err(Error::Invalid(format!("the {what} can be blocked by 0 to 95 %, not {share} %")));
            }
        }
        const PLATE: f64 = 0.5;
        const SECTORS: usize = 8;
        let mut out = Vec::new();
        let share = blockage.inlet / 100.0;
        if share > 0.0 {
            let h = self.housing_height;
            let mut openings = vec![("Upper inlet plate", 0.0, 0.5 * self.inlet_diameter + self.inlet_step, (h, h + PLATE))];
            if self.lower_inlet_diameter > 0.0 {
                openings.push(("Lower inlet plate", 0.5 * self.motor_plate_diameter, 0.5 * self.lower_inlet_diameter, (-PLATE, 0.0)));
            }
            for (name, inside, outside, z) in openings {
                match blockage.pattern {
                    BlockPattern::Centred => {
                        let r = (inside * inside + share * (outside * outside - inside * inside)).sqrt();
                        out.push(if inside > 0.0 {
                            Prism::ring(name, Part::Plate, circle([0.0; 2], inside, 72), circle([0.0; 2], r, 72), z)
                        } else {
                            Prism::disc(name, Part::Plate, [0.0; 2], r, z)
                        });
                    }
                    // Seen from the axis: the side away from the outlet, or eight sectors.
                    pattern => {
                        let count = if pattern == BlockPattern::Asymmetric { 1 } else { SECTORS };
                        let span = FULL * share / count as f64;
                        for k in 0..count {
                            let middle = 270.0 + FULL * k as f64 / count as f64;
                            let steps = (span / 4.0).ceil().max(2.0) as usize;
                            let (from, to) = (middle - 0.5 * span, middle + 0.5 * span);
                            let inner = arc(inside.max(0.05), from, to, steps);
                            out.push(Prism {
                                name: name.into(),
                                part: Part::Plate,
                                left: inner,
                                right: arc(outside, from, to, steps),
                                closed: false,
                                smooth: true,
                                z,
                            });
                        }
                    }
                }
            }
        }
        let share = blockage.outlet / 100.0;
        if share > 0.0 {
            // Along the opening from `left` to `right`.
            let strips = |left: f64, right: f64| -> Vec<(f64, f64)> {
                let wide = right - left;
                match blockage.pattern {
                    BlockPattern::Centred => vec![(left + 0.5 * wide * (1.0 - share), right - 0.5 * wide * (1.0 - share))],
                    BlockPattern::Asymmetric => vec![(right - share * wide, right)],
                    BlockPattern::Distributed => (0..SECTORS)
                        .map(|k| {
                            let cell = wide / SECTORS as f64;
                            let middle = left + (k as f64 + 0.5) * cell;
                            (middle - 0.5 * share * cell, middle + 0.5 * share * cell)
                        })
                        .collect(),
                }
            };
            let y = self.outlet_y;
            let (left, right) = self.outlet_x();
            for (a, b) in strips(left, right) {
                out.push(Prism {
                    name: "Outlet plate".into(),
                    part: Part::Plate,
                    left: vec![[a, y], [a, y + PLATE]],
                    right: vec![[b, y], [b, y + PLATE]],
                    closed: false,
                    smooth: false,
                    z: (0.0, self.housing_height),
                });
            }
            if self.corner_post > 0.0 {
                let (low, high) = self.side_outlet_y();
                let x = self.side_end_x();
                for (a, b) in strips(low, high) {
                    out.push(Prism {
                        name: "Side outlet plate".into(),
                        part: Part::Plate,
                        left: vec![[x - PLATE, b], [x, b]],
                        right: vec![[x - PLATE, a], [x, a]],
                        closed: false,
                        smooth: false,
                        z: (0.0, self.housing_height),
                    });
                }
            }
        }
        Ok(out)
    }

    /// The open areas of the inlets together and of the outlets together, unblocked, mm².
    pub fn open_areas(&self) -> (f64, f64) {
        let disc = |d: f64| 0.25 * std::f64::consts::PI * d * d;
        let mut inlet = disc(self.inlet_diameter);
        if self.lower_inlet_diameter > 0.0 {
            let across = 0.5 * (self.lower_inlet_diameter - self.motor_plate_diameter);
            inlet += disc(self.lower_inlet_diameter) - disc(self.motor_plate_diameter) - 2.0 * across * self.struts as f64;
        }
        let (left, right) = self.outlet_x();
        let (low, high) = self.side_outlet_y();
        let side = if self.corner_post > 0.0 { high - low } else { 0.0 };
        (inlet, (right - left + side) * (self.housing_height - 2.0 * self.cover_thickness))
    }

    /// The outer size: along x, along y and high.
    pub fn outer_size(&self) -> [f64; 3] {
        let (lo, hi) = bounds(&self.housing());
        [0, 1, 2].map(|a| hi[a] - lo[a])
    }

    /// What the impeller would shake with if its material were even, g·mm at `density` g/cm³,
    /// its mass (g) and its moment of inertia (g·mm²).
    pub fn balance(&self, density: f64) -> (f64, f64, f64) {
        let mut moment = [0.0; 2];
        let (mut volume, mut inertia) = (0.0, 0.0);
        for prism in self.impeller() {
            let m = prism.moment();
            moment = [moment[0] + m[0], moment[1] + m[1]];
            let v = prism.volume();
            volume += v;
            inertia += v * if prism.is_disc() {
                self.hub_diameter * self.hub_diameter / 8.0
            } else {
                // A blade as a rod along the radius.
                let (a, b) = (0.5 * self.hub_diameter, self.radius());
                (a * a + a * b + b * b) / 3.0
            };
        }
        let k = density * 1e-3;
        ((moment[0] * moment[0] + moment[1] * moment[1]).sqrt() * k, volume * k, inertia * k)
    }

    /// Tension at a blade's root from its own pull, and bending from the air's push, MPa: how far
    /// the impeller is from breaking.
    pub fn blade_stress(&self, rpm: f64, density: f64, pressure_pa: f64) -> f64 {
        let omega = rpm / 60.0 * std::f64::consts::TAU;
        let (a, b) = (0.5e-3 * self.hub_diameter, 1e-3 * self.radius());
        let pull = density * 1e3 * omega * omega * (b * b - a * a) / 2.0;
        let t = 1e-3 * self.blade_thickness;
        // Root moment of a cantilever under an even push, over the section's modulus.
        let bending = pressure_pa * (b - a).det_powi(2) / 2.0 * 6.0 / (t * t);
        (pull + bending) * 1e-6
    }
}

/// The box round the prisms.
pub fn bounds(prisms: &[Prism]) -> ([f64; 3], [f64; 3]) {
    let mut lo = [f64::MAX; 3];
    let mut hi = [f64::MIN; 3];
    for p in prisms {
        for v in p.left.iter().chain(&p.right) {
            for (a, x) in v.iter().enumerate() {
                lo[a] = lo[a].min(*x);
                hi[a] = hi[a].max(*x);
            }
        }
        lo[2] = lo[2].min(p.z.0);
        hi[2] = hi[2].max(p.z.1);
    }
    (lo, hi)
}

/// The commands that draw one outline of a prism: a circle where it is one, splines along the
/// sides of a strip, else straight lines.
fn draw(p: &Prism, out: &mut Vec<Value>) {
    let mut add = |command: &str, params: Value| out.push(json!({"command": command, "params": params}));
    let round = |l: &[[f64; 2]], c: [f64; 2]| {
        let r = l.first().map_or(0.0, |a| ((a[0] - c[0]).det_powi(2) + (a[1] - c[1]).det_powi(2)).sqrt());
        l.iter().all(|a| (((a[0] - c[0]).det_powi(2) + (a[1] - c[1]).det_powi(2)).sqrt() - r).abs() < 1e-9).then_some(r)
    };
    let polyline = |l: &[[f64; 2]]| {
        let mut points = l.to_vec();
        points.dedup_by(|a, b| (a[0] - b[0]).abs() + (a[1] - b[1]).abs() < 1e-6);
        points.push(points[0]);
        json!({"points": points})
    };
    if p.is_disc() {
        add("sketch.circle.center", json!({"center": p.left[0], "radius": round(&p.right, p.left[0])}));
    } else if p.closed {
        for l in p.outlines() {
            match round(&l, [0.0; 2]) {
                Some(r) => add("sketch.circle.center", json!({"center": [0.0, 0.0], "radius": r})),
                None => add("sketch.line", polyline(&l)),
            }
        }
    } else if p.smooth && p.left.len() > 4 {
        // Seven points say a side as well as all of them.
        let few = |l: &[[f64; 2]]| (0..7).map(|i| l[i * (l.len() - 1) / 6]).collect::<Vec<_>>();
        let (left, right) = (few(&p.left), few(&p.right));
        add("sketch.spline.fit_point", json!({"points": left}));
        add("sketch.line", json!({"points": [left[6], right[6]]}));
        add("sketch.spline.fit_point", json!({"points": right}));
        add("sketch.line", json!({"points": [right[0], left[0]]}));
    } else {
        for l in p.outlines() {
            add("sketch.line", polyline(&l));
        }
    }
}

/// The commands that draw a blower as a SolidCraft design: its impeller and its housing, each one
/// body, and the plates over its openings.
pub fn design_script(design: &BlowerDesign, blockage: &Blockage) -> Result<Vec<Value>> {
    design.check()?;
    // Whole blades first; the notches are then turned out of them.
    let whole = BlowerDesign { notch_depth: 0.0, ..design.clone() };
    let mut prisms = whole.impeller();
    prisms.extend(design.housing());
    prisms.extend(design.plates(blockage)?);
    let mut out = cad_script(&prisms);
    if design.notch_depth > 0.0 && design.notches > 0 {
        let (low, high) = design.blade_z();
        let height = (high - low) / (2 * design.notches + 1) as f64;
        for k in 0..design.notches {
            let z = low + height * (2 * k + 1) as f64;
            let ring = Prism::ring(
                "Notch",
                Part::Impeller,
                circle([0.0; 2], design.radius() - design.notch_depth, 72),
                circle([0.0; 2], design.radius() + 1.0, 72),
                (z, z + height),
            );
            out.push(
                json!({"command": "sketch.create", "params": {"plane": "XY", "name": format!("Notch {}", k + 1), "offset": format!("{z:.4} mm")}}),
            );
            draw(&ring, &mut out);
            out.push(json!({"command": "sketch.finish", "params": {}}));
            out.push(json!({"command": "solid.extrude", "params": {"distance": format!("{height:.4} mm"), "name": format!("Notch {}", k + 1), "operation": "cut", "targets": ["Impeller"]}}));
        }
    }
    Ok(out)
}

/// The commands that draw the prisms as a SolidCraft design: each a sketch and an extrusion, and
/// what belongs to one part joined to it.
fn cad_script(prisms: &[Prism]) -> Vec<Value> {
    let mut out = Vec::new();
    for (part, label) in [(Part::Impeller, "Impeller"), (Part::Housing, "Housing"), (Part::Plate, "Test plates")] {
        let mut pieces: Vec<String> = Vec::new();
        for p in prisms.iter().filter(|p| p.part == part) {
            let count = pieces.len();
            let name = if count == 0 { label.to_owned() } else { format!("{label} {} {count}", p.name) };
            out.push(json!({"command": "sketch.create", "params": {"plane": "XY", "name": format!("{label}: {} {count}", p.name), "offset": format!("{:.4} mm", p.z.0)}}));
            draw(p, &mut out);
            out.push(json!({"command": "sketch.finish", "params": {}}));
            out.push(json!({"command": "solid.extrude", "params": {"distance": format!("{:.4} mm", p.z.1 - p.z.0), "name": p.name, "body_name": name, "operation": "new"}}));
            pieces.push(name);
        }
        // Plates over different openings stay apart.
        if part != Part::Plate && pieces.len() > 1 {
            out.push(json!({"command": "solid.combine", "params": {"target": pieces[0], "tools": pieces[1..], "operation": "join", "name": label}}));
        }
    }
    out
}

/// One change to a blower, by itself.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Variant {
    pub id: String,
    pub name: String,
    /// What it comes from and what speaks for it on a small blower.
    #[serde(default)]
    pub basis: String,
    pub design: BlowerDesign,
}

/// Beside a second outlet a tongue further out would make the housing wider than `base`'s: it moves
/// along the wheel instead, as far as it must, and the spiral stays where it was.
pub fn keep_width(base: &BlowerDesign, d: &mut BlowerDesign) {
    if base.corner_post > 0.0 {
        while d.side_end_x() < base.side_end_x() && d.tongue_angle > 136.0 {
            d.tongue_angle -= 1.0;
        }
        d.keep_spiral(base);
    }
}

/// The design, each quietening change on it alone, and all that keep to its outer size together.
pub fn variants(base: &BlowerDesign) -> Vec<Variant> {
    let with = |id: &str, name: &str, basis: &str, change: &dyn Fn(&mut BlowerDesign)| {
        let mut design = base.clone();
        change(&mut design);
        Variant { id: id.into(), name: name.into(), basis: basis.into(), design }
    };
    let keep = |d: &mut BlowerDesign| keep_width(base, d);
    vec![
        with("baseline", "Original", "The fan as it is.", &|_| {}),
        with("tongue_gap", "Wider tongue gap", "Measured on larger centrifugal fans: a cutoff further from the blades is quieter.", &|d| {
            d.tongue_gap *= 2.5;
            keep(d);
        }),
        with(
            "tongue_radius",
            "Rounder tongue",
            "Named among the known remedies for centrifugal fans; no figure for a small blower was found.",
            &|d| {
                d.tongue_radius *= 3.0;
                keep(d);
            },
        ),
        with("spacing", "Uneven blade spacing", "Measured on other fans: a lower blade tone, nearly the same overall level.", &|d| {
            d.spacing_change = 0.18
        }),
        with(
            "notches",
            "Notched blade edges",
            "After Noctua's vortex-control notches; 1 to 3 dB(A) measured with serrated edges on much larger fans.",
            &|d| d.notch_depth = 1.5,
        ),
        with("channels", "Ribbed suction side", "After Noctua's flow acceleration channels, which are for axial fans; untested on blowers.", &|d| {
            d.channel_depth = 0.3
        }),
        with("dents", "Dented scroll wall", "After Noctua's inner surface microstructures, which are for axial fans; untested on blowers.", &|d| {
            d.dent_depth = 0.4
        }),
        with(
            "grooves",
            "Grooved scroll wall",
            "Up to 1.5 dB less on an air conditioner's fan with a grooved volute, after a review; untested on small blowers.",
            &|d| {
                d.dent_depth = 0.4;
                d.wall_texture = WallTexture::Grooves;
            },
        ),
        with(
            "tongue_slant",
            "Slanted tongue",
            "A slanted cutoff is among the known remedies for centrifugal fans; no figure for a small blower was found.",
            &|d| d.tongue_slant = 10.0,
        ),
        with(
            "blade_skew",
            "Skewed blades",
            "The same idea as a slanted tongue, in the blades: each wake meets the tongue bit by bit. Assumed for a blower.",
            &|d| d.blade_skew = 360.0 / d.blades as f64,
        ),
        with("inlet_step", "Stepped inlet", "After Noctua's stepped inlet, which is for axial fans; untested on blowers.", &|d| d.inlet_step = 1.0),
        with(
            "cover_gap",
            "Smaller cover gap",
            "Blade-tip clearance: strong on axial fans; for a blower the gap to the covers takes its place.",
            &|d| d.cover_gap *= 0.6,
        ),
        with("combined", "Combined", "Wider and rounder tongue, uneven spacing, notches, smaller cover gap.", &|d| {
            d.tongue_gap *= 2.5;
            d.tongue_radius *= 3.0;
            d.spacing_change = 0.18;
            d.notch_depth = 1.5;
            d.cover_gap *= 0.6;
            keep(d);
        }),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    /// Every directed edge once, its reverse once, and the volume the prisms say.
    fn closed(s: &Surface) -> f64 {
        let mut edges: BTreeMap<(u32, u32), i32> = BTreeMap::new();
        let mut volume = 0.0;
        for t in &s.triangles {
            for k in 0..3 {
                *edges.entry((t[k], t[(k + 1) % 3])).or_default() += 1;
            }
            let [a, b, c] = t.map(|i| s.vertices[i as usize]);
            volume += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6.0;
        }
        assert!(edges.iter().all(|((a, b), n)| *n == 1 && edges.get(&(*b, *a)) == Some(&1)), "{} is not closed", s.name);
        volume
    }

    fn two_outlets() -> BlowerDesign {
        serde_json::from_str(include_str!("../examples/legion_y530_left.json")).unwrap()
    }

    #[test]
    fn a_second_outlet_opens_beside_the_tongue() {
        let d = two_outlets();
        d.check().unwrap();
        let (low, high) = d.side_outlet_y();
        assert!(high - low > 20.0, "{low} {high}");
        let one = BlowerDesign { corner_post: 0.0, ..d.clone() };
        assert!(d.open_areas().1 > 1.2 * one.open_areas().1);
        assert!(BlowerDesign { corner_post: 40.0, ..d.clone() }.check().is_err());
        let names: Vec<String> = d.plates(&Blockage { outlet: 50.0, ..Default::default() }).unwrap().into_iter().map(|p| p.name).collect();
        assert_eq!(names, ["Outlet plate", "Side outlet plate"]);
    }

    #[test]
    fn every_variant_is_closed_solids_of_the_same_outer_size() {
        for base in [BlowerDesign::default(), two_outlets()] {
            let size = base.outer_size();
            for v in variants(&base) {
                v.design.check().unwrap();
                let mut prisms = v.design.impeller();
                prisms.extend(v.design.housing());
                prisms.extend(v.design.plates(&Blockage { inlet: 50.0, outlet: 25.0, pattern: BlockPattern::Distributed }).unwrap());
                for s in surfaces(&prisms) {
                    let expected: f64 = prisms.iter().filter(|p| p.name == s.name).map(Prism::volume).sum();
                    let volume = closed(&s);
                    assert!(volume > 0.0 && (volume / expected - 1.0).abs() < 1e-6, "{} {}: {volume} {expected}", v.id, s.name);
                }
                let own = v.design.outer_size();
                assert!((0..3).all(|a| own[a] < size[a] + 1e-3), "{}: {own:?} against {size:?}", v.id);
                // An impeller that does not turn through its housing.
                let reach = v
                    .design
                    .impeller()
                    .iter()
                    .flat_map(|p| p.left.iter().chain(&p.right).copied().collect::<Vec<_>>())
                    .map(|p| p[0].det_hypot(p[1]))
                    .fold(0.0, f64::max);
                assert!(reach < v.design.radius() + 0.05 + 0.5 * v.design.blade_thickness, "{}: reaches {reach}", v.id);
                assert_eq!(stl(&prisms).len() % 50, 84 % 50);
            }
        }
    }

    #[test]
    fn a_slanted_tongue_and_skewed_blades_lean_over_the_height() {
        for base in [BlowerDesign::default(), two_outlets()] {
            let d = BlowerDesign { tongue_slant: 8.0, blade_skew: 6.0, ..base.clone() };
            d.check().unwrap();
            let centres: Vec<f64> =
                d.housing().iter().filter(|p| p.name.starts_with("Tongue, layer")).map(|p| p.left[0][1].det_atan2(p.left[0][0]).to_degrees()).collect();
            assert_eq!(centres.len(), SLICES);
            assert!(centres.windows(2).all(|w| w[1] < w[0]) && (centres[0] - centres[7] - 7.0).abs() < 1e-9, "{centres:?}");
            // The spiral a quarter of a turn on is the same at every height.
            let far = |share: f64| d.leaning(share).scroll_radius(300.0);
            assert!((far(0.0) - far(1.0)).abs() < 1e-9);
            assert!((d.impeller()[1].volume() * SLICES as f64 / base.impeller()[1].volume() - 1.0).abs() < 1e-6);
            assert!(BlowerDesign { tongue_slant: 60.0, ..base }.check().is_err());
        }
    }

    #[test]
    fn plates_cover_the_share_asked_for() {
        let d = BlowerDesign::default();
        for pattern in BlockPattern::ALL {
            for share in [25.0, 50.0, 75.0] {
                let plates = d.plates(&Blockage { inlet: share, outlet: share, pattern }).unwrap();
                let of = |name: &str, thick: f64| plates.iter().filter(|p| p.name == name).map(|p| p.volume() / thick).sum::<f64>();
                let upper = std::f64::consts::PI * 15.0 * 15.0;
                assert!((of("Upper inlet plate", 0.5) / upper - share / 100.0).abs() < 0.005, "{pattern:?} {share}");
                let (left, right) = d.outlet_x();
                assert!((of("Outlet plate", 5.6) / (0.5 * (right - left)) - share / 100.0).abs() < 1e-9);
            }
        }
        assert!(d.plates(&Blockage { inlet: 100.0, ..Default::default() }).is_err());
    }

    /// Uneven spacing in three waves leaves the impeller balanced; in one wave it does not.
    #[test]
    fn uneven_blades_stay_balanced() {
        let mut d = BlowerDesign { spacing_change: 0.18, ..Default::default() };
        let (shake, mass, _) = d.balance(1.4);
        assert!(shake < 1e-3 * mass, "{shake} g·mm of {mass} g");
        d.spacing_waves = 1;
        assert!(d.balance(1.4).0 > 20.0 * shake);
    }

    #[test]
    fn numbers_that_make_no_fan_are_refused() {
        for bad in [
            BlowerDesign { blades: 90, ..Default::default() },
            BlowerDesign { tongue_gap: 10.0, ..Default::default() },
            BlowerDesign { outlet_y: 25.0, ..Default::default() },
            BlowerDesign { inlet_diameter: 20.0, ..Default::default() },
            BlowerDesign { cover_gap: f64::NAN, ..Default::default() },
        ] {
            assert!(bad.check().is_err(), "{bad:?}");
        }
    }
}
