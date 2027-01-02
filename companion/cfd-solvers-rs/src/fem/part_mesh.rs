//! Triangles for a flat part: an outline with holes, fine where asked. Delaunay refinement
//! (Ruppert's algorithm): the boundary's pieces are split until each is an edge of the
//! triangulation with no point in its circle, then slim and large triangles get a point at
//! their circumcentre. The corners lie on an integer grid (2^-24 of the part's size), so the
//! two predicates that decide everything are exact and the mesher cannot get lost by rounding.
use crate::{require, Result};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// A circle in which the triangles are not larger than `size_m`; they grow slowly around it.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Refinement {
    pub at_m: [f64; 2],
    pub radius_m: f64,
    pub size_m: f64,
}

#[derive(Clone, Debug, Default)]
pub struct PartMesh {
    pub points: Vec<[f64; 2]>,
    /// Corners, counterclockwise.
    pub triangles: Vec<[usize; 3]>,
    /// Edges on the outline and the holes, the part on their left.
    pub boundary: Vec<[usize; 2]>,
}

const NONE: usize = usize::MAX;
const GRID: f64 = (1u64 << 24) as f64;
const GROWTH: f64 = 0.3;
const MOST_POINTS: usize = 60_000;
type Spot = [i64; 2];

#[derive(Clone, Copy)]
struct Tri {
    v: [usize; 3],
    /// The neighbour across from each corner.
    n: [usize; 3],
    alive: bool,
}

fn orient(a: Spot, b: Spot, c: Spot) -> i128 {
    i128::from(b[0] - a[0]) * i128::from(c[1] - a[1]) - i128::from(b[1] - a[1]) * i128::from(c[0] - a[0])
}

/// Above 0: `d` lies within the circle of the counterclockwise triangle `a`, `b`, `c`.
fn in_circle(a: Spot, b: Spot, c: Spot, d: Spot) -> i128 {
    let row = |p: Spot| {
        let (x, y) = (i128::from(p[0] - d[0]), i128::from(p[1] - d[1]));
        (x, y, x * x + y * y)
    };
    let ((ax, ay, a2), (bx, by, b2), (cx, cy, c2)) = (row(a), row(b), row(c));
    ax * (by * c2 - b2 * cy) - ay * (bx * c2 - b2 * cx) + a2 * (bx * cy - by * cx)
}

fn length(a: Spot, b: Spot) -> f64 {
    ((a[0] - b[0]) as f64).hypot((a[1] - b[1]) as f64)
}

/// `p` lies within the circle that has the piece `a`-`b` as its diameter.
fn encroaches(a: Spot, b: Spot, p: Spot) -> bool {
    i128::from(a[0] - p[0]) * i128::from(b[0] - p[0]) + i128::from(a[1] - p[1]) * i128::from(b[1] - p[1]) < 0
}

struct Mesher<'a> {
    p: Vec<Spot>,
    t: Vec<Tri>,
    /// One living triangle at each point.
    at: Vec<usize>,
    pieces: HashMap<(usize, usize), ()>,
    todo: Vec<(usize, usize)>,
    fresh: Vec<usize>,
    last: usize,
    unit: f64,
    origin: [f64; 2],
    size: f64,
    refine: &'a [Refinement],
}

struct Cavity {
    dead: Vec<usize>,
    /// (from, to, the triangle beyond)
    rim: Vec<(usize, usize, usize)>,
}

fn key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

impl Mesher<'_> {
    fn metres(&self, p: Spot) -> [f64; 2] {
        [self.origin[0] + p[0] as f64 * self.unit, self.origin[1] + p[1] as f64 * self.unit]
    }

    /// The size asked for at a place, in grid units.
    fn wanted(&self, p: Spot) -> f64 {
        let q = self.metres(p);
        let mut size = self.size;
        for r in self.refine {
            let away = ((q[0] - r.at_m[0]).hypot(q[1] - r.at_m[1]) - r.radius_m).max(0.0);
            size = size.min(r.size_m + GROWTH * away);
        }
        size / self.unit
    }

    fn locate(&mut self, p: Spot) -> Option<usize> {
        let mut now = self.last;
        if now >= self.t.len() || !self.t[now].alive {
            now = self.t.iter().rposition(|t| t.alive)?;
        }
        for turn in 0..self.t.len() + 16 {
            let t = self.t[now];
            let mut next = None;
            for k in 0..3 {
                let k = (k + turn) % 3;
                if orient(self.p[t.v[(k + 1) % 3]], self.p[t.v[(k + 2) % 3]], p) < 0 {
                    next = Some(t.n[k]);
                    break;
                }
            }
            match next {
                None => return Some(now),
                Some(NONE) => return None,
                Some(other) => now = other,
            }
        }
        None
    }

    fn cavity(&mut self, p: Spot) -> Option<Cavity> {
        let first = self.locate(p)?;
        if self.t[first].v.iter().any(|&v| self.p[v] == p) {
            return None;
        }
        let (mut dead, mut rim, mut k) = (vec![first], vec![], 0);
        while k < dead.len() {
            let t = self.t[dead[k]];
            for side in 0..3 {
                let other = t.n[side];
                if other != NONE {
                    if dead.contains(&other) {
                        continue;
                    }
                    let o = self.t[other].v;
                    if in_circle(self.p[o[0]], self.p[o[1]], self.p[o[2]], p) > 0 {
                        dead.push(other);
                        continue;
                    }
                }
                rim.push((t.v[(side + 1) % 3], t.v[(side + 2) % 3], other));
            }
            k += 1;
        }
        // A triangle that was met before it was known to go has left its edge in the rim.
        rim.retain(|q| q.2 == NONE || !dead.contains(&q.2));
        Some(Cavity { dead, rim })
    }

    fn insert(&mut self, p: Spot, c: &Cavity) -> usize {
        let new = self.p.len();
        self.p.push(p);
        self.at.push(NONE);
        for &d in &c.dead {
            let t = self.t[d];
            self.t[d].alive = false;
            for k in 0..3 {
                let e = key(t.v[k], t.v[(k + 1) % 3]);
                if self.pieces.contains_key(&e) {
                    self.todo.push(e);
                }
            }
        }
        let begin = self.t.len();
        let mut starts = HashMap::with_capacity(c.rim.len());
        for (k, &(a, b, beyond)) in c.rim.iter().enumerate() {
            let me = begin + k;
            self.t.push(Tri { v: [a, b, new], n: [NONE, NONE, beyond], alive: true });
            if beyond != NONE {
                let o = &mut self.t[beyond];
                for s in 0..3 {
                    if key(o.v[(s + 1) % 3], o.v[(s + 2) % 3]) == key(a, b) {
                        o.n[s] = me;
                    }
                }
            }
            starts.insert(a, me);
            self.at[a] = me;
            self.fresh.push(me);
        }
        for me in begin..self.t.len() {
            let b = self.t[me].v[1];
            if let Some(&next) = starts.get(&b) {
                self.t[me].n[0] = next;
                self.t[next].n[1] = me;
            }
        }
        self.at[new] = begin;
        self.last = begin;
        new
    }

    /// The points across from the edge `a`-`b`, or nothing if it is no edge.
    fn across(&self, a: usize, b: usize) -> Option<[usize; 2]> {
        let first = self.at[a];
        let (mut now, mut found) = (first, [NONE; 2]);
        let (mut seen, mut steps) = (false, 0);
        loop {
            let t = self.t.get(now)?;
            let k = t.v.iter().position(|&v| v == a)?;
            let (right, left) = (t.v[(k + 1) % 3], t.v[(k + 2) % 3]);
            if right == b {
                found[0] = left;
                seen = true;
            }
            if left == b {
                found[1] = right;
                seen = true;
            }
            now = t.n[(k + 1) % 3];
            steps += 1;
            if now == first || now == NONE || steps > self.t.len() {
                return seen.then_some(found);
            }
        }
    }

    fn split(&mut self, e: (usize, usize)) -> bool {
        let (a, b) = (self.p[e.0], self.p[e.1]);
        let middle = [(a[0] + b[0]).div_euclid(2), (a[1] + b[1]).div_euclid(2)];
        if middle == a || middle == b {
            return false;
        }
        let Some(c) = self.cavity(middle) else { return false };
        self.pieces.remove(&e);
        let m = self.insert(middle, &c);
        for end in [e.0, e.1] {
            self.pieces.insert(key(end, m), ());
            self.todo.push(key(end, m));
        }
        true
    }

    /// Splits the boundary's pieces until each is an edge with an empty circle.
    fn conform(&mut self) -> Result<()> {
        while let Some(e) = self.todo.pop() {
            if !self.pieces.contains_key(&e) {
                continue;
            }
            require(self.p.len() < MOST_POINTS, "the part needs too many triangles: ask for larger ones")?;
            let (a, b) = (self.p[e.0], self.p[e.1]);
            match self.across(e.0, e.1) {
                None => {
                    require(self.split(e), "two lines of the part's outline cross or touch")?;
                }
                Some(tips) => {
                    let floor = 0.2 * self.wanted(a);
                    if length(a, b) > floor && tips.iter().any(|&v| v != NONE && v > 2 && encroaches(a, b, self.p[v])) {
                        self.split(e);
                    }
                }
            }
        }
        Ok(())
    }
}

fn inside(rings: &[Vec<Spot>], x: f64, y: f64) -> bool {
    let mut odd = false;
    for ring in rings {
        for (k, a) in ring.iter().enumerate() {
            let b = ring[(k + 1) % ring.len()];
            let (ax, ay, bx, by) = (a[0] as f64, a[1] as f64, b[0] as f64, b[1] as f64);
            if (ay > y) != (by > y) && x < (bx - ax) * (y - ay) / (by - ay) + ax {
                odd = !odd;
            }
        }
    }
    odd
}

/// Meshes `outline` without `holes`. `size` is the largest edge wanted.
pub fn mesh_part(outline: &[[f64; 2]], holes: &[Vec<[f64; 2]>], size: f64, refine: &[Refinement]) -> Result<PartMesh> {
    let all: Vec<&[[f64; 2]]> = std::iter::once(outline).chain(holes.iter().map(Vec::as_slice)).collect();
    require(all.iter().all(|r| r.len() >= 3), "an outline needs three points at least")?;
    require(all.iter().map(|r| r.len()).sum::<usize>() <= 20_000, "the outline has more than 20000 points")?;
    require(all.iter().flat_map(|r| r.iter().flatten()).all(|v| v.is_finite()), "nonfinite outline")?;
    require(size.is_finite() && size > 0.0, "the size of the triangles must be positive")?;
    require(
        refine.iter().all(|r| r.at_m.iter().all(|v| v.is_finite()) && r.radius_m >= 0.0 && r.radius_m.is_finite() && r.size_m.is_finite() && r.size_m > 0.0),
        "invalid refinement",
    )?;
    let (mut low, mut high) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
    for p in outline {
        for k in 0..2 {
            low[k] = low[k].min(p[k]);
            high[k] = high[k].max(p[k]);
        }
    }
    let span = (high[0] - low[0]).max(high[1] - low[1]);
    require(span > 0.0 && size > 1e-5 * span, "the triangles are too small for this part")?;
    let unit = span / GRID;
    let mut m = Mesher { p: vec![], t: vec![], at: vec![], pieces: HashMap::new(), todo: vec![], fresh: vec![], last: 0, unit, origin: low, size, refine };
    let far = 4 * (1i64 << 24);
    m.p = vec![[-far, -far], [2 * far, -far], [-far, 2 * far]];
    m.at = vec![0; 3];
    m.t.push(Tri { v: [0, 1, 2], n: [NONE; 3], alive: true });
    let mut rings: Vec<Vec<Spot>> = vec![];
    for ring in &all {
        let mut spots: Vec<Spot> = vec![];
        for p in *ring {
            let (x, y) = ((p[0] - low[0]) / unit, (p[1] - low[1]) / unit);
            require((-1.0..=GRID + 1.0).contains(&x) && (-1.0..=GRID + 1.0).contains(&y), "a hole lies outside the outline")?;
            let s = [x.round() as i64, y.round() as i64];
            if spots.last() != Some(&s) {
                spots.push(s);
            }
        }
        while spots.len() > 1 && spots.first() == spots.last() {
            spots.pop();
        }
        require(spots.len() >= 3, "an outline has no area")?;
        let mut ids = vec![];
        for (k, &a) in spots.iter().enumerate() {
            let b = spots[(k + 1) % spots.len()];
            // Pieces as long as the size wanted where they lie.
            let (long, mut cuts) = (length(a, b), vec![0.0]);
            let spot = |t: f64| [a[0] + ((b[0] - a[0]) as f64 * t).round() as i64, a[1] + ((b[1] - a[1]) as f64 * t).round() as i64];
            while let Some(&t) = cuts.last() {
                let here = m.wanted(spot(t)) / long;
                let next = t + here.min(m.wanted(spot((t + here).min(1.0))) / long);
                if next >= 1.0 {
                    cuts.push(next);
                    break;
                }
                cuts.push(next);
                require(cuts.len() < MOST_POINTS, "the part needs too many triangles: ask for larger ones")?;
            }
            let end = cuts.pop().unwrap_or(1.0);
            // The last piece would be a stub: stretch or squeeze all of them to fit.
            let whole = match cuts.last() {
                Some(&t) if cuts.len() > 1 && (1.0 - t) < 0.5 * (end - t) => {
                    cuts.pop();
                    t
                }
                _ => end,
            };
            for t in cuts {
                let s = spot(t / whole);
                let c = m.cavity(s);
                let c = c.ok_or_else(|| crate::SolverError::InvalidInput("a point of the outline is there twice".into()))?;
                ids.push(m.insert(s, &c));
                require(m.p.len() < MOST_POINTS, "the part needs too many triangles: ask for larger ones")?;
            }
        }
        for (k, &a) in ids.iter().enumerate() {
            m.pieces.insert(key(a, ids[(k + 1) % ids.len()]), ());
        }
        rings.push(spots);
    }
    m.todo = m.pieces.keys().copied().collect();
    m.todo.sort_unstable();
    m.conform()?;
    let mut queue: Vec<usize> = (0..m.t.len()).collect();
    m.fresh.clear();
    while let Some(k) = queue.pop() {
        let t = m.t[k];
        if !t.alive || t.v.iter().any(|&v| v < 3) {
            continue;
        }
        let [a, b, c] = t.v.map(|v| m.p[v]);
        let (ab, bc, ca) = (length(a, b), length(b, c), length(c, a));
        let twice = orient(a, b, c) as f64;
        let (least, most, round) = (ab.min(bc).min(ca), ab.max(bc).max(ca), ab * bc * ca / (2.0 * twice));
        let middle = [(a[0] + b[0] + c[0]) / 3, (a[1] + b[1] + c[1]) / 3];
        let wanted = m.wanted(middle);
        let slim = round > 1.35 * least && least > 0.05 * wanted;
        if !(slim || most > 1.45 * wanted) || !inside(&rings, (a[0] + b[0] + c[0]) as f64 / 3.0, (a[1] + b[1] + c[1]) as f64 / 3.0) {
            continue;
        }
        let (bx, by, cx, cy) = ((b[0] - a[0]) as f64, (b[1] - a[1]) as f64, (c[0] - a[0]) as f64, (c[1] - a[1]) as f64);
        let (b2, c2) = (bx * bx + by * by, cx * cx + cy * cy);
        let centre = [a[0] + ((cy * b2 - by * c2) / (2.0 * twice)).round() as i64, a[1] + ((bx * c2 - cx * b2) / (2.0 * twice)).round() as i64];
        if centre.iter().any(|v| v.abs() > far / 2) {
            continue;
        }
        m.last = k;
        let Some(cavity) = m.cavity(centre) else { continue };
        let mut hit: Vec<(usize, usize)> = vec![];
        for &d in &cavity.dead {
            let v = m.t[d].v;
            for s in 0..3 {
                let e = key(v[s], v[(s + 1) % 3]);
                if m.pieces.contains_key(&e) && !hit.contains(&e) && (encroaches(m.p[e.0], m.p[e.1], centre) || orient(m.p[e.0], m.p[e.1], centre) == 0) {
                    hit.push(e);
                }
            }
        }
        if hit.is_empty() {
            // A centre beyond the boundary would have met a piece on its way, unless that is too short to split.
            if inside(&rings, centre[0] as f64, centre[1] as f64) {
                m.insert(centre, &cavity);
            }
        } else {
            let mut done = false;
            for e in hit {
                let long = length(m.p[e.0], m.p[e.1]);
                if m.pieces.contains_key(&e) && long > 0.05 * m.wanted(m.p[e.0]) && (slim || long > 0.5 * wanted) {
                    done |= m.split(e);
                }
            }
            if done {
                queue.push(k);
            }
        }
        m.conform()?;
        queue.append(&mut m.fresh);
        require(m.p.len() < MOST_POINTS, "the part needs too many triangles: ask for larger ones")?;
    }
    let mut made = PartMesh::default();
    let mut name = vec![NONE; m.p.len()];
    let mut edges: HashMap<(usize, usize), [usize; 2]> = HashMap::new();
    for t in m.t.iter().filter(|t| t.alive && t.v.iter().all(|&v| v > 2)) {
        let q = t.v.map(|v| m.p[v]);
        let sum = |k: usize| (q[0][k] + q[1][k] + q[2][k]) as f64 / 3.0;
        if !inside(&rings, sum(0), sum(1)) {
            continue;
        }
        let v = t.v.map(|v| {
            if name[v] == NONE {
                name[v] = made.points.len();
                made.points.push(m.metres(m.p[v]));
            }
            name[v]
        });
        for k in 0..3 {
            let (a, b) = (v[k], v[(k + 1) % 3]);
            if edges.remove(&key(a, b)).is_none() {
                edges.insert(key(a, b), [a, b]);
            }
        }
        made.triangles.push(v);
    }
    require(!made.triangles.is_empty(), "the outline has no area")?;
    made.boundary = edges.into_values().collect();
    made.boundary.sort_unstable();
    Ok(made)
}
