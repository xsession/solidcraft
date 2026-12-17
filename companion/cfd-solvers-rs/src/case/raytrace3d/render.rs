//! Pictures of the scene as a camera sees it (`optics_colour_v1`).
//!
//! By photon mapping: light from the sources is followed first and every place it meets a diffuse
//! surface is kept; then rays go from the camera back through mirrors, lenses, foam and gratings
//! to the first diffuse surface, whose brightness is the kept light around that place. So light
//! bent by lenses and spread into colours by gratings and prisms is in the picture. Sources show
//! as glowing discs; the room's light is the background and shines on diffuse surfaces too.
//!
//! Light with a wavelength gets the colour the eye sees (CIE 1931 to sRGB), light without one is
//! white. With no visible light at all (infrared) the picture is grey, as an infrared camera's.
//! Each picture's brightness is set by its own bright parts unless a white level is given.
use super::{
    add, cos_exponent, cos_power, cross, dot, finite, free_path, fresnel, henyey_greenstein, mul, refractive, spectrum, sub, unit, LightSource,
    OpticalSurface, OpticsRaytrace3dCase, Random, Scene, MAX_SCATTERINGS, V,
};
use crate::{require, Result};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::{collections::HashMap, f64::consts::PI, path::Path};

pub const MAX_CAMERAS: usize = 4;
pub const MAX_PIXELS: usize = 2_000_000;
pub const MAX_SAMPLES: usize = 1_024;
pub const MAX_PHOTON_RAYS: usize = 4_000_000;
/// The most kept photons (each 32 bytes).
const MAX_PHOTONS: usize = 12_000_000;
/// The wavelengths a camera ray is given once a prism or grating has split it, nm.
const VISIBLE: [f64; 2] = [390.0, 710.0];
/// Half the width of the band of light such a ray gathers, nm.
const BAND: f64 = 12.0;
/// The luminance of 1 W of light without a wavelength, over 683 lm: a white LED's 250 lm/W.
const WHITE: f64 = 250.0 / 683.0;

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Camera {
    pub name: String,
    pub eye_m: V,
    /// What it looks at.
    pub target_m: V,
    #[serde(default = "up")]
    pub up: V,
    /// The picture's full angle from bottom to top, degrees.
    #[serde(default = "angle")]
    pub angle_deg: f64,
    #[serde(default = "size")]
    pub pixels: [usize; 2],
    /// Rays for each pixel.
    #[serde(default = "samples")]
    pub samples: usize,
    /// Rays sent from all sources to light the scene.
    #[serde(default = "photons")]
    pub light_rays: usize,
    /// How far around a place its light is gathered, m: larger is smoother and blurs shadows.
    /// Absent: a hundredth of the scene.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gather_m: Option<f64>,
    /// The luminance that is white, cd/m^2 (W/(m^2 sr) without visible light). Absent: the
    /// picture's own bright parts.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub white_level: Option<f64>,
    /// Light added to show the shapes of dark bodies, over white.
    #[serde(default = "fill")]
    pub fill_light: f64,
}

fn up() -> V {
    [0.0, 0.0, 1.0]
}
fn angle() -> f64 {
    40.0
}
fn size() -> [usize; 2] {
    [640, 480]
}
fn samples() -> usize {
    16
}
fn photons() -> usize {
    400_000
}
fn fill() -> f64 {
    0.08
}

impl Camera {
    pub(super) fn check(&self) -> Result<()> {
        let n = &self.name;
        require(finite(&self.eye_m) && finite(&self.target_m) && finite(&self.up), format!("{n}: finite numbers"))?;
        let look = sub(self.target_m, self.eye_m);
        require(
            unit(look).is_some() && unit(cross(look, self.up)).is_some(),
            format!("{n}: a place to look at, and an up that is not along the view"),
        )?;
        require(self.angle_deg.is_finite() && (0.1..=170.0).contains(&self.angle_deg), format!("{n}: an angle of 0.1 to 170 degrees"))?;
        let [w, h] = self.pixels;
        require(w >= 1 && h >= 1 && w.saturating_mul(h) <= MAX_PIXELS, format!("{n}: 1 to {MAX_PIXELS} pixels"))?;
        require((1..=MAX_SAMPLES).contains(&self.samples), format!("{n}: 1 to {MAX_SAMPLES} rays for each pixel"))?;
        require((1..=MAX_PHOTON_RAYS).contains(&self.light_rays), format!("{n}: 1 to {MAX_PHOTON_RAYS} light rays"))?;
        let above = |v: Option<f64>| v.map_or(true, |v| v.is_finite() && v > 0.0);
        require(above(self.gather_m) && above(self.white_level), format!("{n}: a gathering distance and a white level above 0"))?;
        require(self.fill_light.is_finite() && (0.0..=1.0).contains(&self.fill_light), format!("{n}: the fill light is 0 to 1"))
    }
}

/// Light that met a diffuse surface.
struct Photon {
    at: [f32; 3],
    watts: f32,
    /// 0 without a wavelength.
    nm: f32,
    body: u32,
    facing: [f32; 2],
}

/// The kept light, by cubes of the gathering distance.
struct Lit {
    photons: Vec<Photon>,
    cells: HashMap<[i32; 3], (u32, u32)>,
    reach: f64,
}

fn cell(at: V, reach: f64) -> [i32; 3] {
    at.map(|c| (c / reach).floor().clamp(-2e9, 2e9) as i32)
}

impl Lit {
    fn new(mut photons: Vec<Photon>, reach: f64) -> Self {
        let place = |p: &Photon| cell(p.at.map(f64::from), reach);
        photons.sort_by_cached_key(place);
        let mut cells = HashMap::new();
        let mut start = 0;
        while let Some(first) = photons.get(start) {
            let key = place(first);
            let count = photons[start..].partition_point(|p| place(p) == key);
            cells.insert(key, (start as u32, (start + count) as u32));
            start += count;
        }
        Lit { photons, cells, reach }
    }

    /// The colour of the light per square metre on `body` around `at`, for a ray of one
    /// wavelength or of all.
    fn around(&self, at: V, normal: V, body: usize, only: Option<f64>, look: &Look) -> V {
        let mut sum = [0.0; 3];
        let here = cell(at, self.reach);
        for shift in 0..27 {
            let key = [here[0] + shift % 3 - 1, here[1] + shift / 3 % 3 - 1, here[2] + shift / 9 - 1];
            let Some((start, end)) = self.cells.get(&key) else { continue };
            for p in &self.photons[*start as usize..*end as usize] {
                let away = sub(p.at.map(f64::from), at);
                let facing = [f64::from(p.facing[0]), f64::from(p.facing[1])];
                if p.body as usize == body && dot(away, away) <= self.reach * self.reach && facing[0] * normal[0] + facing[1] * normal[1] > -0.3 {
                    sum = add(sum, mul(look.colour(f64::from(p.nm), only), f64::from(p.watts)));
                }
            }
        }
        mul(sum, 1.0 / (PI * self.reach * self.reach))
    }
}

/// How watts become colour.
struct Look {
    /// No visible light at all: grey by power.
    grey: bool,
}

impl Look {
    /// XYZ of 1 W at `nm` (0: white), over 683 lm/W; for a ray of one wavelength `only`, so that
    /// its mean over the visible wavelengths is the whole.
    fn colour(&self, nm: f64, only: Option<f64>) -> V {
        if self.grey {
            return [0.9505, 1.0, 1.089];
        }
        let span = VISIBLE[1] - VISIBLE[0];
        match (nm > 0.0, only) {
            (true, None) => spectrum::cie(nm),
            (true, Some(ray)) => mul(spectrum::cie(nm), (1.0 - (nm - ray).abs() / BAND).max(0.0) * span / BAND),
            (false, None) => [0.9505 * WHITE, WHITE, 1.089 * WHITE],
            // An even spectrum over the visible: cie's y has an area of 106.9 nm.
            (false, Some(ray)) => mul(spectrum::cie(ray), WHITE * span / 106.9),
        }
    }

    fn source(&self, s: &LightSource, only: Option<f64>) -> V {
        let total: f64 = s.spectrum.iter().map(|p| p[1]).sum();
        if total > 0.0 {
            return s.spectrum.iter().fold([0.0; 3], |sum, [nm, p]| add(sum, mul(self.colour(*nm, only), p / total)));
        }
        self.colour(s.wavelength_nm.unwrap_or(0.0), only)
    }
}

/// What clear and shiny surfaces do to a ray; nothing at a surface that ends it.
struct Turn {
    dir: V,
    through: bool,
    /// The light kept.
    part: f64,
    /// The way depends on the colour.
    splits: bool,
}

struct View<'a> {
    case: &'a OpticsRaytrace3dCase,
    scene: &'a Scene,
    surfaces: &'a [OpticalSurface],
    /// The size each source shows with.
    discs: Vec<f64>,
    look: Look,
    offset: f64,
    /// The room's light from every side, W/(m^2 sr) of white.
    room: f64,
}

impl View<'_> {
    fn turn(&self, body: usize, dir: V, facing: V, at: V, entering: bool, medium: Option<usize>, nm: f64, random: &mut Random) -> Option<Turn> {
        let mirror = sub(dir, mul(facing, 2.0 * dot(dir, facing)));
        match &self.surfaces[body] {
            OpticalSurface::Absorb | OpticalSurface::Diffuse { .. } => None,
            OpticalSurface::Mirror { reflectance } => Some(Turn { dir: mirror, through: false, part: *reflectance, splits: false }),
            OpticalSurface::Grating(g) => {
                if g.transmits && !entering {
                    return Some(Turn { dir, through: true, part: 1.0, splits: false });
                }
                let dir = g.turn(dir, facing, at, nm, random)?;
                Some(Turn { dir, through: g.transmits, part: g.reflectance, splits: true })
            }
            OpticalSurface::Foam { .. } => Some(Turn { dir, through: true, part: 1.0, splits: false }),
            surface @ OpticalSurface::Refract { abbe_number, .. } => {
                let index = refractive(surface, nm);
                let (n1, n2) = match (entering, medium) {
                    (true, Some(m)) => (refractive(&self.surfaces[m], nm), index),
                    (true, None) => (1.0, index),
                    (false, _) => (index, 1.0),
                };
                let cos_i = -dot(dir, facing);
                let (reflect, cos_t) = fresnel(cos_i.clamp(0.0, 1.0), n1, n2);
                let splits = abbe_number.is_some();
                match cos_t {
                    Some(cos_t) if random.next() >= reflect => {
                        let eta = n1 / n2;
                        let dir = unit(add(mul(dir, eta), mul(facing, eta * cos_i - cos_t))).unwrap_or(dir);
                        Some(Turn { dir, through: true, part: 1.0, splits })
                    }
                    _ => Some(Turn { dir: mirror, through: false, part: 1.0, splits: false }),
                }
            }
        }
    }

    /// Follows `count` light rays of a source; keeps where they meet diffuse surfaces.
    fn light(&self, source: usize, start: Option<usize>, chunk: usize, count: usize, watts: f64) -> Vec<Photon> {
        let s = &self.case.sources[source];
        let mut random = Random::new(self.case.seed ^ 0x9E37, 1_000 + source as u64, chunk as u64);
        let axis = unit(s.direction).unwrap_or([0.0, 0.0, 1.0]);
        let (da, db) = super::basis(axis);
        let m = cos_exponent(s.half_angle_deg);
        let coloured = s.has_colour();
        let mut out = Vec::new();
        for _ in 0..count {
            let (r, a) = (s.radius_m * random.next().sqrt(), 2.0 * PI * random.next());
            let mut origin = add(s.position_m, add(mul(da, r * a.cos()), mul(db, r * a.sin())));
            let mut dir = cos_power(axis, m, &mut random);
            let nm = s.wavelength(&mut random);
            let (mut w, mut medium) = (watts, start);
            let (mut bounces, mut scatterings) = (0, 0);
            while w > 1e-3 * watts && bounces <= self.case.max_bounces && scatterings <= MAX_SCATTERINGS {
                let Some((hit, limit, scattered)) = self.next(origin, dir, medium, &mut random) else { break };
                if let Some(b) = medium {
                    w *= (-self.surfaces[b].absorption() * limit).exp();
                }
                let at = add(origin, mul(dir, limit));
                if let Some(g) = scattered {
                    (origin, dir, scatterings) = (at, henyey_greenstein(dir, g, &mut random), scatterings + 1);
                    continue;
                }
                let triangle = &self.scene.triangles[hit];
                let entering = dot(dir, triangle.normal) < 0.0;
                let facing = if entering { triangle.normal } else { mul(triangle.normal, -1.0) };
                bounces += 1;
                if let OpticalSurface::Diffuse { reflectance } = &self.surfaces[triangle.body] {
                    let nm = if coloured { nm as f32 } else { 0.0 };
                    let facing32 = [facing[0] as f32, facing[1] as f32];
                    out.push(Photon { at: at.map(|c| c as f32), watts: w as f32, nm, body: triangle.body as u32, facing: facing32 });
                    w *= reflectance;
                    dir = cos_power(facing, 1.0, &mut random);
                    origin = add(at, mul(facing, self.offset));
                    continue;
                }
                let Some(turn) = self.turn(triangle.body, dir, facing, at, entering, medium, nm, &mut random) else { break };
                w *= turn.part;
                dir = turn.dir;
                origin = add(at, mul(facing, if turn.through { -self.offset } else { self.offset }));
                if turn.through {
                    medium = (entering && !matches!(self.surfaces[triangle.body], OpticalSurface::Grating(_))).then_some(triangle.body);
                }
            }
        }
        out
    }

    /// The next triangle the ray meets, how far it goes, and the turn's mean cosine where foam
    /// scatters it before. Nothing when it leaves the scene.
    fn next(&self, origin: V, dir: V, medium: Option<usize>, random: &mut Random) -> Option<(usize, f64, Option<f64>)> {
        let hit = self.scene.hit(origin, dir, self.offset);
        let mut limit = hit.as_ref().map_or(f64::INFINITY, |h| h.t);
        let mut scattered = None;
        if let Some(OpticalSurface::Foam { scattering_per_m, anisotropy, .. }) = medium.map(|b| &self.surfaces[b]) {
            let free = free_path(*scattering_per_m, random);
            if free < limit {
                (limit, scattered) = (free, Some(*anisotropy));
            }
        }
        match (hit, scattered) {
            (Some(h), s) => Some((h.triangle, limit, s)),
            (None, Some(g)) => Some((0, limit, Some(g))),
            (None, None) => None,
        }
    }

    /// The radiance along a camera ray (XYZ over 683), and how light a shape it meets is drawn.
    fn sees(&self, lit: &Lit, eye: V, towards: V, start: Option<usize>, nm: f64, random: &mut Random) -> (V, f64) {
        let (mut origin, mut dir, mut medium) = (eye, towards, start);
        let (mut part, mut only) = (1.0, None);
        let mut seen = [0.0; 3];
        let mut shade = None;
        let mut gathered = false;
        let (mut bounces, mut scatterings) = (0, 0);
        while part > 1e-4 && bounces <= self.case.max_bounces && scatterings <= MAX_SCATTERINGS {
            let next = self.next(origin, dir, medium, random);
            let limit = next.map_or(f64::INFINITY, |n| n.1);
            let absorption = medium.map_or(0.0, |b| self.surfaces[b].absorption());
            if !gathered {
                for (s, radius) in self.case.sources.iter().zip(&self.discs) {
                    let axis = unit(s.direction).unwrap_or([0.0, 0.0, 1.0]);
                    let cos = -dot(dir, axis);
                    let Some(t) = (cos > 0.0).then(|| super::plane_cross(s.position_m, axis, origin, dir, limit)).flatten() else { continue };
                    let away = sub(add(origin, mul(dir, t)), s.position_m);
                    if dot(away, away) > radius * radius {
                        continue;
                    }
                    let m = cos_exponent(s.half_angle_deg);
                    let radiance = s.power_w * (m + 1.0) / (2.0 * PI) * cos.powf(m) / (PI * radius * radius * cos);
                    seen = add(seen, mul(self.look.source(s, only), radiance * part * (-absorption * t).exp()));
                }
            }
            let Some((hit, _, scattered)) = next else {
                seen = add(seen, mul(self.look.colour(0.0, only), self.room * part));
                break;
            };
            part *= (-absorption * limit).exp();
            let at = add(origin, mul(dir, limit));
            if let Some(g) = scattered {
                shade.get_or_insert(0.5 * part);
                (origin, dir, scatterings) = (at, henyey_greenstein(dir, g, random), scatterings + 1);
                continue;
            }
            let triangle = &self.scene.triangles[hit];
            let entering = dot(dir, triangle.normal) < 0.0;
            let facing = if entering { triangle.normal } else { mul(triangle.normal, -1.0) };
            let form = 0.3 + 0.7 * dot(dir, facing).abs();
            bounces += 1;
            match &self.surfaces[triangle.body] {
                OpticalSurface::Absorb => {
                    shade.get_or_insert(0.35 * form * part);
                    break;
                }
                OpticalSurface::Diffuse { reflectance } => {
                    if !gathered {
                        shade.get_or_insert((0.2 + 0.8 * reflectance) * form * part);
                        let light = lit.around(at, facing, triangle.body, only, &self.look);
                        seen = add(seen, mul(light, reflectance / PI * part));
                        gathered = true;
                    }
                    if self.room <= 0.0 {
                        break;
                    }
                    part *= reflectance;
                    dir = cos_power(facing, 1.0, random);
                    origin = add(at, mul(facing, self.offset));
                    continue;
                }
                _ => {}
            }
            let Some(turn) = self.turn(triangle.body, dir, facing, at, entering, medium, nm, random) else { break };
            if turn.splits {
                only = Some(nm);
            }
            part *= turn.part;
            dir = turn.dir;
            origin = add(at, mul(facing, if turn.through { -self.offset } else { self.offset }));
            if turn.through {
                medium = (entering && !matches!(self.surfaces[triangle.body], OpticalSurface::Grating(_))).then_some(triangle.body);
            }
        }
        (seen, shade.unwrap_or(0.0))
    }
}

/// Runs `job` for 0 to `count`, in parallel where built so, and gives the results in order.
fn each<T: Send>(count: usize, job: impl Fn(usize) -> T + Send + Sync) -> Vec<T> {
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        (0..count).into_par_iter().map(job).collect()
    }
    #[cfg(not(feature = "parallel"))]
    {
        (0..count).map(job).collect()
    }
}

/// Draws every camera's picture: writes `render_<n>.png` and gives what `optics_render.json` holds.
/// The manifest does not list the PNG files: what it lists is text, and the JSON names them.
pub(super) fn run(
    case: &OpticsRaytrace3dCase,
    scene: &Scene,
    surfaces: &[OpticalSurface],
    starts: &[Option<usize>],
    inside: impl Fn(V) -> Option<usize>,
    out: &Path,
) -> Result<(Vec<Value>, Vec<String>)> {
    const CHUNK: usize = 4096;
    let (mut pictures, mut notes) = (Vec::new(), Vec::new());
    let visible = |s: &LightSource| {
        let seen = |nm: f64| (380.0..=780.0).contains(&nm);
        !s.has_colour() || s.wavelength_nm.is_some_and(seen) || s.spectrum.iter().any(|[nm, p]| *p > 0.0 && seen(*nm))
    };
    let grey = case.room_light.is_none() && !case.sources.iter().any(visible);
    if grey {
        notes.push("the pictures show infrared or ultraviolet light in grey, as a camera for it would".into());
    }
    let view = View {
        case,
        scene,
        surfaces,
        discs: case.sources.iter().map(|s| s.radius_m.max(0.004 * scene.scale)).collect(),
        look: Look { grey },
        offset: 1e-7 * scene.scale,
        room: case.room_light.as_ref().map_or(0.0, |r| r.illuminance_lux / PI / 683.0 / WHITE),
    };
    let emitted: f64 = case.sources.iter().map(|s| s.power_w).sum();
    for (index, camera) in case.cameras.iter().enumerate() {
        let jobs: Vec<(usize, usize, usize, f64)> = case
            .sources
            .iter()
            .enumerate()
            .flat_map(|(s, source)| {
                let rays = ((camera.light_rays as f64 * source.power_w / emitted).ceil() as usize).max(1);
                (0..rays.div_ceil(CHUNK)).map(move |c| (s, c, CHUNK.min(rays - c * CHUNK), source.power_w / rays as f64))
            })
            .collect();
        let mut photons = Vec::new();
        for batch in jobs.chunks(64) {
            for found in each(batch.len(), |j| {
                let (s, c, count, watts) = batch[j];
                view.light(s, starts[s], c, count, watts)
            }) {
                photons.extend(found);
            }
            require(photons.len() <= MAX_PHOTONS, format!("{}: too much light to keep: use fewer light rays", camera.name))?;
        }
        let kept = photons.len();
        let lit = Lit::new(photons, camera.gather_m.unwrap_or(0.01 * scene.scale));
        let [width, height] = camera.pixels;
        let forward = unit(sub(camera.target_m, camera.eye_m)).unwrap_or([0.0, 0.0, -1.0]);
        let right = unit(cross(forward, camera.up)).unwrap_or([1.0, 0.0, 0.0]);
        let above = cross(right, forward);
        let tall = (0.5 * camera.angle_deg.to_radians()).tan();
        let start = inside(camera.eye_m);
        let rows = each(height, |j| {
            let mut random = Random::new(case.seed, 2_000_000 + index as u64, j as u64);
            (0..width)
                .map(|i| {
                    let (mut seen, mut shade) = ([0.0; 3], 0.0);
                    for k in 0..camera.samples {
                        let x = (2.0 * (i as f64 + random.next()) / width as f64 - 1.0) * tall * width as f64 / height as f64;
                        let y = (1.0 - 2.0 * (j as f64 + random.next()) / height as f64) * tall;
                        let dir = unit(add(forward, add(mul(right, x), mul(above, y)))).unwrap_or(forward);
                        // Evenly over the visible wavelengths, for rays a prism or grating splits.
                        let nm = VISIBLE[0] + (k as f64 + random.next()) / camera.samples as f64 * (VISIBLE[1] - VISIBLE[0]);
                        let (s, f) = view.sees(&lit, camera.eye_m, dir, start, nm, &mut random);
                        (seen, shade) = (add(seen, s), shade + f);
                    }
                    (mul(seen, 1.0 / camera.samples as f64), shade / camera.samples as f64)
                })
                .collect::<Vec<_>>()
        });
        let pixels: Vec<(V, f64)> = rows.into_iter().flatten().collect();
        let mut bright: Vec<f64> = pixels.iter().map(|(c, _)| c[1]).filter(|y| *y > 0.0).collect();
        bright.sort_by(f64::total_cmp);
        let own = bright.get(bright.len().saturating_sub(1 + bright.len() / 50)).copied().unwrap_or(1.0);
        let scale = if grey { 1.0 } else { 683.0 };
        let white = camera.white_level.map_or(own, |w| w / scale);
        let filled = |shade: f64| mul([0.9505, 1.0, 1.089], camera.fill_light * shade);
        let rgb: Vec<u8> = pixels.iter().flat_map(|(c, shade)| spectrum::srgb(add(mul(*c, 1.0 / white), filled(*shade)))).collect();
        let file = format!("render_{}.png", index + 1);
        std::fs::write(out.join(&file), png(width, height, &rgb))?;
        pictures.push(json!({
            "name": camera.name,
            "file": file,
            "width": width,
            "height": height,
            "white_level": white * scale,
            "white_unit": if grey { "W/(m2 sr)" } else { "cd/m2" },
            "photons": kept,
            "rgb_base64": base64(&rgb),
        }));
    }
    Ok((pictures, notes))
}

fn base64(bytes: &[u8]) -> String {
    const DIGITS: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for group in bytes.chunks(3) {
        let n = group.iter().fold(0u32, |n, b| n << 8 | u32::from(*b)) << (8 * (3 - group.len()));
        for k in 0..4 {
            out.push(if k <= group.len() { DIGITS[(n >> (18 - 6 * k) & 63) as usize] as char } else { '=' });
        }
    }
    out
}

/// A PNG file of 8-bit RGB, its data stored without compression.
fn png(width: usize, height: usize, rgb: &[u8]) -> Vec<u8> {
    let crc = |bytes: &[&[u8]]| {
        !bytes
            .iter()
            .flat_map(|b| b.iter())
            .fold(!0u32, |crc, b| (0..8).fold(crc ^ u32::from(*b), |c, _| if c & 1 == 1 { c >> 1 ^ 0xEDB8_8320 } else { c >> 1 }))
    };
    let mut out = b"\x89PNG\r\n\x1a\n".to_vec();
    let mut chunk = |kind: &[u8; 4], data: &[u8]| {
        out.extend((data.len() as u32).to_be_bytes());
        out.extend(kind);
        out.extend(data);
        out.extend(crc(&[kind, data]).to_be_bytes());
    };
    let mut head = Vec::new();
    head.extend((width as u32).to_be_bytes());
    head.extend((height as u32).to_be_bytes());
    head.extend([8, 2, 0, 0, 0]);
    chunk(b"IHDR", &head);
    let lines: Vec<u8> = rgb.chunks((3 * width).max(1)).flat_map(|line| std::iter::once(0).chain(line.iter().copied())).collect();
    let mut data = vec![0x78, 0x01];
    let count = lines.len().div_ceil(65_535);
    for (i, block) in lines.chunks(65_535).enumerate() {
        data.push(u8::from(i + 1 == count));
        data.extend((block.len() as u16).to_le_bytes());
        data.extend((!(block.len() as u16)).to_le_bytes());
        data.extend(block);
    }
    let (a, b) = lines.iter().fold((1u32, 0u32), |(a, b), v| {
        let a = (a + u32::from(*v)) % 65_521;
        (a, (b + a) % 65_521)
    });
    data.extend((b << 16 | a).to_be_bytes());
    chunk(b"IDAT", &data);
    chunk(b"IEND", &[]);
    out
}
