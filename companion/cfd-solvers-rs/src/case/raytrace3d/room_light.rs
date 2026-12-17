//! Room light leaking into an enclosure (`optics_room_light_v1`): how much of the light that fills
//! the room reaches a detector through air intakes, between fan blades and through foam covers.
//!
//! The room is taken to be evenly bright in every direction, so any surface in the open receives
//! `illuminance_lux` whichever way it faces. A leak is a tiny part of that, and following light
//! inward from the room would waste nearly every ray. So rays run backward, from the detector
//! out: light paths work the same in both directions, and the detector's illuminance over the
//! room's is the mean weight with which rays sent from it, spread as the cosine law spreads
//! arriving light, get out into the room.
//!
//! Rays are aimed: from the detector, from each matt surface and from each scattering in foam,
//! half of them go toward the named openings and half as the surface would send them, each
//! weighted by its chance under both (a balanced mixture, which leaves the mean unchanged). Faint
//! rays are ended by lot rather than at a cutoff, so leaks far below a millionth are still counted
//! right. The report gives the standard error of each figure.
//!
//! Bodies that spin (a fan's rotor) are met at an angle drawn at random for each ray: the mean
//! over a turn, which is what a detector slower than the blades sees.
use super::*;

/// The most rays sent back from all detectors together.
pub const MAX_ROOM_RAYS: usize = 50_000_000;
pub const MAX_OPENINGS: usize = 64;
pub const MAX_SPINNING: usize = 16;
/// Rays whose weight falls below this are ended by lot.
const FAINT: f64 = 1e-4;
/// Of the rays leaving a surface, the part aimed at the openings.
const AIMED: f64 = 0.5;
/// Planck's constant times the speed of light, J m.
const HC: f64 = 1.986_445_857e-25;

fn efficacy() -> f64 {
    300.0
}
fn wavelength() -> f64 {
    550.0
}
fn room_rays() -> usize {
    1_000_000
}

/// Where light can get in: a rectangle over the opening. It guides rays and names the way in; it
/// blocks nothing.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Opening {
    pub name: String,
    pub center_m: V,
    pub normal: V,
    /// The rectangle's height direction (made perpendicular to the normal).
    pub up: V,
    pub width_m: f64,
    pub height_m: f64,
}

/// A body that turns fast about an axis, such as a fan's rotor.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Spinning {
    pub body: String,
    /// A point on the axis.
    pub center_m: V,
    pub axis: V,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RoomLight {
    /// The illuminance of any surface in the open room (an office 500 lux, a surgery 1000).
    pub illuminance_lux: f64,
    /// lm per W of the room's light (about 300 for white light counted over the visible).
    #[serde(default = "efficacy")]
    pub luminous_efficacy_lm_per_w: f64,
    /// The light's mean wavelength, for counting photons.
    #[serde(default = "wavelength")]
    pub wavelength_nm: f64,
    /// Rays sent back from each detector plane.
    #[serde(default = "room_rays")]
    pub rays: usize,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub openings: Vec<Opening>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub spinning: Vec<Spinning>,
}

impl RoomLight {
    pub(super) fn check(&self, bodies: &[SurfaceBody], detectors: usize) -> Result<()> {
        require(
            self.illuminance_lux.is_finite() && self.illuminance_lux > 0.0 && self.illuminance_lux <= 1e6,
            "room_light: the illuminance is above 0 and at most 1e6 lux",
        )?;
        require(
            self.luminous_efficacy_lm_per_w.is_finite() && self.luminous_efficacy_lm_per_w > 0.0 && self.luminous_efficacy_lm_per_w <= 683.0,
            "room_light: the efficacy is above 0 and at most 683 lm/W",
        )?;
        require(
            self.wavelength_nm.is_finite() && (200.0..=2000.0).contains(&self.wavelength_nm),
            "room_light: the wavelength is from 200 to 2000 nm",
        )?;
        require(detectors > 0, "room_light needs a detector plane: the surface the light must not reach")?;
        require(
            self.rays >= 1 && self.rays.saturating_mul(detectors) <= MAX_ROOM_RAYS,
            format!("room_light: 1 to {MAX_ROOM_RAYS} rays over all detectors"),
        )?;
        require(self.openings.len() <= MAX_OPENINGS, format!("room_light: at most {MAX_OPENINGS} openings"))?;
        require(self.spinning.len() <= MAX_SPINNING, format!("room_light: at most {MAX_SPINNING} spinning bodies"))?;
        let mut names = std::collections::BTreeSet::new();
        for o in &self.openings {
            require(names.insert(o.name.as_str()), format!("room_light: two openings are named {}", o.name))?;
            require(finite(&o.center_m) && unit(o.normal).is_some(), format!("{}: a finite centre and a normal", o.name))?;
            require(unit(cross(o.up, o.normal)).is_some(), format!("{}: up must not be along the normal", o.name))?;
            require(o.width_m.is_finite() && o.width_m > 0.0 && o.height_m.is_finite() && o.height_m > 0.0, format!("{}: a size above 0 m", o.name))?;
        }
        let mut turning = std::collections::BTreeSet::new();
        for s in &self.spinning {
            require(bodies.iter().any(|b| b.name == s.body), format!("room_light: the spinning body {} is not a body", s.body))?;
            require(turning.insert(s.body.as_str()), format!("room_light: {} spins twice", s.body))?;
            require(finite(&s.center_m) && unit(s.axis).is_some(), format!("{}: a finite point on its axis and a direction", s.body))?;
        }
        Ok(())
    }
}

/// A rectangle ready for aiming and crossing.
struct Window {
    center: V,
    normal: V,
    across: V,
    up: V,
    width: f64,
    height: f64,
}

impl Window {
    fn new(o: &Opening) -> Self {
        let normal = unit(o.normal).unwrap_or([0.0, 0.0, 1.0]);
        let up = unit(sub(o.up, mul(normal, dot(o.up, normal)))).unwrap_or(basis(normal).1);
        Window { center: o.center_m, normal, across: cross(up, normal), up, width: o.width_m, height: o.height_m }
    }
    fn point(&self, x: f64, y: f64) -> V {
        add(self.center, add(mul(self.across, (x - 0.5) * self.width), mul(self.up, (y - 0.5) * self.height)))
    }
    /// How far along the ray it crosses the rectangle.
    fn crossing(&self, origin: V, dir: V) -> Option<f64> {
        let t = plane_cross(self.center, self.normal, origin, dir, f64::INFINITY)?;
        let local = sub(add(origin, mul(dir, t)), self.center);
        (dot(local, self.across).abs() <= 0.5 * self.width && dot(local, self.up).abs() <= 0.5 * self.height).then_some(t)
    }
    /// The density per steradian of directions aimed at a random point of the rectangle.
    fn density(&self, origin: V, dir: V) -> f64 {
        self.crossing(origin, dir).map_or(0.0, |t| t * t / (dot(dir, self.normal).abs().max(1e-12) * self.width * self.height))
    }
    /// Whether any of it lies on the side of a surface at `at` that `facing` points to.
    fn ahead(&self, at: V, facing: V) -> bool {
        [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)].iter().any(|&(x, y)| dot(sub(self.point(x, y), at), facing) > 0.0)
    }
}

/// A spinning body with its own hierarchy of boxes, met in its own turned frame.
struct Rotor {
    scene: Scene,
    center: V,
    axis: V,
}

fn turn(v: V, axis: V, cos: f64, sin: f64) -> V {
    add(mul(v, cos), add(mul(cross(axis, v), sin), mul(axis, dot(axis, v) * (1.0 - cos))))
}

struct Met {
    t: f64,
    body: usize,
    normal: V,
}

/// What one detector's rays found.
#[derive(Clone)]
struct Leak {
    /// Per detector cell: the summed weight of the rays that got out, and of its square.
    out: Vec<f64>,
    sent: Vec<u64>,
    square: f64,
    /// By the opening nearest the room that they left by; last, those that met none.
    by_opening: Vec<f64>,
    /// By foam or clear body they passed through.
    through: Vec<f64>,
    /// Those that met no surface and did not scatter: a clear line of sight to the room.
    direct: f64,
    lost: f64,
    /// Rays that first met an opaque body from its inside.
    buried: Vec<u64>,
    paths: Vec<Path3>,
}

impl Leak {
    fn new(cells: usize, openings: usize, bodies: usize) -> Self {
        Leak {
            out: vec![0.0; cells],
            sent: vec![0; cells],
            square: 0.0,
            by_opening: vec![0.0; openings + 1],
            through: vec![0.0; bodies],
            direct: 0.0,
            lost: 0.0,
            buried: vec![0; bodies],
            paths: Vec::new(),
        }
    }
    fn merge(&mut self, o: Leak) {
        let sum = |a: &mut Vec<f64>, b: &[f64]| a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
        sum(&mut self.out, &o.out);
        sum(&mut self.by_opening, &o.by_opening);
        sum(&mut self.through, &o.through);
        self.sent.iter_mut().zip(&o.sent).for_each(|(a, b)| *a += b);
        self.buried.iter_mut().zip(&o.buried).for_each(|(a, b)| *a += b);
        self.square += o.square;
        self.direct += o.direct;
        self.lost += o.lost;
        self.paths.extend(o.paths);
    }
}

struct Walk<'a> {
    scene: &'a Scene,
    rotors: &'a [Rotor],
    surfaces: &'a [OpticalSurface],
    windows: &'a [Window],
    offset: f64,
    max_bounces: usize,
    wavelength_nm: f64,
}

impl Walk<'_> {
    /// The nearest surface, with each rotor turned by its angle (cosine and sine).
    fn hit(&self, origin: V, dir: V, angles: &[(f64, f64)]) -> Option<Met> {
        let met = |h: Hit, scene: &Scene| Met { t: h.t, body: scene.triangles[h.triangle].body, normal: scene.triangles[h.triangle].normal };
        let mut best = self.scene.hit(origin, dir, self.offset).map(|h| met(h, self.scene));
        for (rotor, &(cos, sin)) in self.rotors.iter().zip(angles) {
            let from = add(rotor.center, turn(sub(origin, rotor.center), rotor.axis, cos, -sin));
            let along = turn(dir, rotor.axis, cos, -sin);
            if let Some(h) = rotor.scene.hit(from, along, self.offset) {
                if best.as_ref().map_or(true, |b| h.t < b.t) {
                    let mut m = met(h, &rotor.scene);
                    m.normal = turn(m.normal, rotor.axis, cos, sin);
                    best = Some(m);
                }
            }
        }
        best
    }

    /// A direction from `at`, either drawn by `natural` or aimed at an opening, and the factor
    /// that keeps the mean right. `density` is the natural density per steradian; `facing` limits
    /// the openings to those in front of a surface.
    fn aim(&self, at: V, facing: Option<V>, random: &mut Random, natural: impl Fn(&mut Random) -> V, density: impl Fn(V) -> f64) -> (V, f64) {
        let usable = |w: &&Window| facing.map_or(true, |f| w.ahead(at, f));
        let count = self.windows.iter().filter(usable).count();
        if count == 0 {
            return (natural(random), 1.0);
        }
        let dir = if random.next() < AIMED {
            let pick = ((random.next() * count as f64) as usize).min(count - 1);
            let (x, y) = (random.next(), random.next());
            self.windows.iter().filter(usable).nth(pick).and_then(|w| unit(sub(w.point(x, y), at))).unwrap_or_else(|| natural(random))
        } else {
            natural(random)
        };
        let own = density(dir);
        let aimed = self.windows.iter().filter(usable).map(|w| w.density(at, dir)).sum::<f64>() / count as f64;
        let mixed = (1.0 - AIMED) * own + AIMED * aimed;
        (dir, if mixed > 0.0 { own / mixed } else { 0.0 })
    }

    fn lambert(&self, at: V, facing: V, random: &mut Random) -> (V, f64) {
        self.aim(at, Some(facing), random, |r| cos_power(facing, 1.0, r), |d| dot(d, facing).max(0.0) / PI)
    }

    /// Send one ray back from `origin` on a detector facing `normal`.
    fn ray(
        &self,
        origin: V,
        normal: V,
        cell: usize,
        start: Option<usize>,
        random: &mut Random,
        leak: &mut Leak,
        mut points: Option<&mut Vec<V>>,
    ) -> bool {
        let angles: Vec<(f64, f64)> = self
            .rotors
            .iter()
            .map(|_| {
                let (sin, cos) = (2.0 * PI * random.next()).sin_cos();
                (cos, sin)
            })
            .collect();
        let mut origin = origin;
        let (mut dir, mut w) = self.lambert(origin, normal, random);
        let mut medium = start;
        let mut opening = self.windows.len();
        let mut passed = [usize::MAX; 8];
        let mut passes = 0;
        let (mut bounces, mut meetings, mut scatterings) = (0usize, 0usize, 0usize);
        if let Some(p) = points.as_deref_mut() {
            p.push(origin);
        }
        loop {
            if w <= 0.0 {
                return false;
            }
            if w < FAINT {
                if random.next() * FAINT >= w {
                    return false;
                }
                w = FAINT;
            }
            if meetings > self.max_bounces || scatterings > MAX_SCATTERINGS {
                leak.lost += w;
                return false;
            }
            let hit = self.hit(origin, dir, &angles);
            let mut limit = hit.as_ref().map_or(f64::INFINITY, |h| h.t);
            let mut scattered = None;
            if let Some(b) = medium {
                if let OpticalSurface::Foam { scattering_per_m, anisotropy, .. } = self.surfaces[b] {
                    let free = free_path(scattering_per_m, random);
                    if free < limit {
                        limit = free;
                        scattered = Some(anisotropy);
                    }
                }
                if limit.is_finite() {
                    w *= (-self.surfaces[b].absorption() * limit).exp();
                }
                if !passed[..passes].contains(&b) && passes < passed.len() {
                    passed[passes] = b;
                    passes += 1;
                }
            }
            // The last opening on the way is the one nearest the room.
            let crossed = self
                .windows
                .iter()
                .enumerate()
                .filter_map(|(k, window)| window.crossing(origin, dir).filter(|t| *t <= limit).map(|t| (t, k)))
                .fold(None, |last: Option<(f64, usize)>, c| if last.map_or(true, |l| c.0 > l.0) { Some(c) } else { last });
            if let Some((_, k)) = crossed {
                opening = k;
            }
            if let Some(g) = scattered {
                scatterings += 1;
                origin = add(origin, mul(dir, limit));
                let before = dir;
                let (next, factor) =
                    self.aim(origin, None, random, |r| henyey_greenstein(before, g, r), |d| henyey_greenstein_density(dot(before, d), g));
                dir = next;
                w *= factor;
                if let Some(p) = points.as_deref_mut() {
                    p.push(origin);
                }
                continue;
            }
            let Some(hit) = hit else {
                leak.out[cell] += w;
                leak.square += w * w;
                leak.by_opening[opening] += w;
                for b in &passed[..passes] {
                    leak.through[*b] += w;
                }
                if bounces == 0 && scatterings == 0 {
                    leak.direct += w;
                }
                if let Some(p) = points.as_deref_mut() {
                    p.push(add(origin, mul(dir, self.scene.scale.max(0.01) * 0.5)));
                }
                return true;
            };
            let at = add(origin, mul(dir, hit.t));
            if let Some(p) = points.as_deref_mut() {
                p.push(at);
            }
            let entering = dot(dir, hit.normal) < 0.0;
            let facing = if entering { hit.normal } else { mul(hit.normal, -1.0) };
            if matches!(&self.surfaces[hit.body], OpticalSurface::Grating(g) if g.transmits && !entering) {
                // Light passes a grating film's back face as it came.
                origin = add(at, mul(facing, -self.offset));
                meetings += 1;
                continue;
            }
            let opaque = !matches!(self.surfaces[hit.body], OpticalSurface::Refract { .. } | OpticalSurface::Foam { .. });
            if opaque && !entering {
                // Opaque bodies have no inside: the ray started in one, or slipped through an edge.
                if meetings == 0 {
                    leak.buried[hit.body] += 1;
                }
                return false;
            }
            meetings += 1;
            match &self.surfaces[hit.body] {
                OpticalSurface::Absorb => return false,
                OpticalSurface::Mirror { reflectance } => {
                    bounces += 1;
                    w *= reflectance;
                    dir = sub(dir, mul(facing, 2.0 * dot(dir, facing)));
                    origin = add(at, mul(facing, self.offset));
                }
                OpticalSurface::Diffuse { reflectance } => {
                    bounces += 1;
                    origin = add(at, mul(facing, self.offset));
                    let (next, factor) = self.lambert(origin, facing, random);
                    dir = next;
                    w *= reflectance * factor;
                }
                OpticalSurface::Foam { .. } => {
                    origin = add(at, mul(facing, -self.offset));
                    medium = if entering { Some(hit.body) } else { None };
                }
                OpticalSurface::Grating(g) => {
                    w *= g.reflectance;
                    let Some(out) = g.turn(dir, facing, at, self.wavelength_nm, random) else { return false };
                    bounces += 1;
                    dir = out;
                    origin = add(at, mul(facing, if g.transmits { -self.offset } else { self.offset }));
                }
                surface @ OpticalSurface::Refract { .. } => {
                    let index = refractive(surface, self.wavelength_nm);
                    let (n1, n2) = match (entering, medium) {
                        (true, Some(m)) => (refractive(&self.surfaces[m], self.wavelength_nm), index),
                        (true, None) => (1.0, index),
                        (false, _) => (index, 1.0),
                    };
                    let cos_i = -dot(dir, facing);
                    let (reflect, cos_t) = fresnel(cos_i.clamp(0.0, 1.0), n1, n2);
                    match cos_t {
                        Some(cos_t) if random.next() >= reflect => {
                            let eta = n1 / n2;
                            dir = unit(add(mul(dir, eta), mul(facing, eta * cos_i - cos_t))).unwrap_or(dir);
                            origin = add(at, mul(facing, -self.offset));
                            medium = if entering { Some(hit.body) } else { None };
                        }
                        _ => {
                            bounces += 1;
                            dir = sub(dir, mul(facing, 2.0 * dot(dir, facing)));
                            origin = add(at, mul(facing, self.offset));
                        }
                    }
                }
            }
        }
    }
}

/// The room light's part of the report, its maps in the form of the detectors' and its paths.
pub(super) struct RoomLightResult {
    pub report: serde_json::Value,
    pub maps: Vec<serde_json::Value>,
    pub paths: Vec<Path3>,
    pub notes: Vec<String>,
}

pub(super) fn run(case: &OpticsRaytrace3dCase, room: &RoomLight, surfaces: &[OpticalSurface], planes: &[Plane]) -> Result<RoomLightResult> {
    let spins = |name: &str| room.spinning.iter().any(|s| s.body == name);
    let still: Vec<(usize, &SurfaceBody)> = case.bodies.iter().enumerate().filter(|(_, b)| !spins(&b.name)).collect();
    let scale = Scene::new(&case.bodies.iter().enumerate().collect::<Vec<_>>())?.scale;
    let mut scene = Scene::new(&still)?;
    scene.scale = scale;
    let mut rotors = Vec::new();
    for s in &room.spinning {
        let own: Vec<(usize, &SurfaceBody)> = case.bodies.iter().enumerate().filter(|(_, b)| b.name == s.body).collect();
        rotors.push(Rotor { scene: Scene::new(&own)?, center: s.center_m, axis: unit(s.axis).unwrap_or([0.0, 0.0, 1.0]) });
    }
    let windows: Vec<Window> = room.openings.iter().map(Window::new).collect();
    let walk = Walk {
        scene: &scene,
        rotors: &rotors,
        surfaces,
        windows: &windows,
        offset: 1e-7 * scale,
        max_bounces: case.max_bounces,
        wavelength_nm: room.wavelength_nm,
    };
    let mut result = RoomLightResult { report: json!(null), maps: Vec::new(), paths: Vec::new(), notes: Vec::new() };
    let mut reports = Vec::new();
    for (d, (detector, plane)) in case.detectors.iter().zip(planes).enumerate() {
        let cells = plane.cells[0] * plane.cells[1];
        let start = still
            .iter()
            .filter(|(b, _)| matches!(surfaces[*b], OpticalSurface::Refract { .. } | OpticalSurface::Foam { .. }))
            .find(|(_, body)| inside(body, plane.center))
            .map(|(b, _)| *b);
        // Every cell gets the same number of rays, to one.
        let rays = room.rays.max(cells);
        let record = case.path_rays.div_ceil(case.detectors.len().max(1));
        let chunk = |first: usize| -> Leak {
            let mut leak = Leak::new(cells, windows.len(), surfaces.len());
            let mut random = Random::new(case.seed ^ 0x5EED_1164, d as u64, (first / CHUNK) as u64);
            for n in first..(first + CHUNK).min(rays) {
                let cell = n % cells;
                leak.sent[cell] += 1;
                let (i, j) = (cell % plane.cells[0], cell / plane.cells[0]);
                let x = ((i as f64 + random.next()) / plane.cells[0] as f64 - 0.5) * plane.width;
                let y = ((j as f64 + random.next()) / plane.cells[1] as f64 - 0.5) * plane.height;
                let side = if plane.two_sided && random.next() < 0.5 { -1.0 } else { 1.0 };
                let normal = mul(plane.normal, side);
                let origin = add(add(plane.center, mul(normal, walk.offset)), add(mul(plane.across, x), mul(plane.up, y)));
                let mut points = (leak.paths.len() < record.min(MAX_PATHS)).then(Vec::new);
                let out = walk.ray(origin, normal, cell, start, &mut random, &mut leak, points.as_mut());
                if let Some(mut points) = points.filter(|_| out) {
                    // Shown the way the light runs, from the room in.
                    points.reverse();
                    leak.paths.push(Path3 { source: "room light".into(), points, end: "detector".into(), body: Some(detector.name.clone()) });
                }
            }
            leak
        };
        let firsts: Vec<usize> = (0..rays.div_ceil(CHUNK)).map(|c| c * CHUNK).collect();
        let mut leak = Leak::new(cells, windows.len(), surfaces.len());
        for batch in firsts.chunks(64) {
            #[cfg(feature = "parallel")]
            let parts: Vec<Leak> = {
                use rayon::prelude::*;
                batch.par_iter().map(|&first| chunk(first)).collect()
            };
            #[cfg(not(feature = "parallel"))]
            let parts: Vec<Leak> = batch.iter().map(|&first| chunk(first)).collect();
            for part in parts {
                leak.merge(part);
            }
            leak.paths.truncate(record);
        }
        result.paths.append(&mut leak.paths);

        // A two-sided plane adds both sides' illuminance; its rays are shared between them.
        let sides = if plane.two_sided { 2.0 } else { 1.0 };
        let n = rays as f64;
        let total: f64 = leak.out.iter().sum();
        let fraction = sides * total / n;
        let spread = (leak.square - total * total / n).max(0.0).sqrt();
        let error = if total > 0.0 { Some(spread / total) } else { None };
        let part = |w: f64| if total > 0.0 { w / total } else { 0.0 };
        let lux: Vec<f64> = leak.out.iter().zip(&leak.sent).map(|(w, s)| sides * w / (*s).max(1) as f64 * room.illuminance_lux).collect();
        let watts: Vec<f64> = lux.iter().map(|l| l / room.luminous_efficacy_lm_per_w).collect();
        let mean_lux = fraction * room.illuminance_lux;
        let mean_w = mean_lux / room.luminous_efficacy_lm_per_w;
        let mut openings: BTreeMap<String, f64> = room.openings.iter().zip(&leak.by_opening).map(|(o, w)| (o.name.clone(), part(*w))).collect();
        if let Some(rest) = leak.by_opening.last().filter(|w| **w > 0.0) {
            openings.insert("elsewhere".into(), part(*rest));
        }
        let through: BTreeMap<String, f64> =
            case.bodies.iter().zip(&leak.through).filter(|(_, w)| **w > 0.0).map(|(b, w)| (b.name.clone(), part(*w))).collect();
        reports.push(json!({
            "name": detector.name,
            "mean_lux": mean_lux,
            "peak_lux": lux.iter().cloned().fold(0.0, f64::max),
            "mean_w_per_m2": mean_w,
            "photons_per_mm2_s": mean_w * room.wavelength_nm * 1e-9 / HC * 1e-6,
            "fraction_of_room": fraction,
            // No ray got out: with 95% confidence the leak is below this (three rays' worth).
            "fraction_below": if total > 0.0 { json!(null) } else { json!(3.0 * sides / n) },
            "relative_standard_error": error,
            "by_opening": openings,
            "through": through,
            "line_of_sight_share": part(leak.direct),
            "unfinished_fraction": leak.lost / n,
        }));
        result.maps.push(json!({
            "name": format!("{} (room light)", detector.name),
            "center_m": plane.center,
            "across": plane.across,
            "up": plane.up,
            "width_m": plane.width,
            "height_m": plane.height,
            "cells": detector.cells,
            "irradiance_w_per_m2": watts,
            "illuminance_lux": lux,
        }));
        for (b, count) in leak.buried.iter().enumerate().filter(|(_, c)| **c as f64 > 0.01 * n) {
            result.notes.push(format!(
                "{}: {:.0}% of the detector plane looks out from inside {}; move the plane to its surface",
                detector.name,
                100.0 * *count as f64 / n,
                case.bodies[b].name
            ));
        }
        match error {
            None => result.notes.push(format!("{}: no ray found a way out to the room; more rays would find a smaller leak", detector.name)),
            Some(e) if e > 0.1 => result.notes.push(format!(
                "{}: the leak is known to {:.0}% only; use more rays, or name every opening so that rays are aimed at it",
                detector.name,
                100.0 * e
            )),
            _ => {}
        }
        if leak.lost > 0.02 * total.max(1.0 / n) {
            result
                .notes
                .push(format!("{}: some light was still on its way at the bounce limit and is not counted: raise max_bounces", detector.name));
        }
    }
    result.report = json!({
        "illuminance_lux": room.illuminance_lux,
        "wavelength_nm": room.wavelength_nm,
        "luminous_efficacy_lm_per_w": room.luminous_efficacy_lm_per_w,
        "rays_per_detector": room.rays,
        "detectors": reports,
    });
    Ok(result)
}
