// Lattice Boltzmann flow, D3Q19, on the graphics card (`gpu_lattice_flow_v1`).
//
// One thread per lattice cell. Each step pulls the populations streaming into the cell from its
// neighbours (halfway bounce-back off solids, moving where a solid's surface turns with a rotating
// region; a region's parts that turn through the lattice fill the cells they pass, see `turning_part`;
// mirrored off slip sides), adds the body forces (Guo's forcing: fans, porous resistance, the
// case's acceleration), relaxes toward equilibrium with a Smagorinsky eddy viscosity from the
// non-equilibrium stress (Hou et al. 1996), keeping only the stress part of what is off
// equilibrium (regularised, Latt and Chopard 2006), and writes the result to the other copy.
// Populations are stored less their weight (f - w), which keeps single precision accurate where
// the density is near 1. Inlet and outlet cells hold their fixed velocity or density, and take the
// rest from the cell one step inward.

struct Params {
    nx: u32,
    ny: u32,
    nz: u32,
    // Cells a copy has room for: the stride between its directions.
    n: u32,
    // Threads per row of the 2-D dispatch (workgroups along x times 64).
    row: u32,
    fans: u32,
    porous: u32,
    regions: u32,
    tau: f32,
    // 18 × Cs², the Smagorinsky term of the relaxation time.
    smag: f32,
    pressure_density: f32,
    probes: u32,
    // The case's acceleration (lattice units).
    gravity: vec4<f32>,
    // Per side (-x, +x, -y, +y, -z, +z): 0 wall, 1 slip, 2 open (its edge cells are boundary cells).
    sides_a: vec4<u32>,
    sides_b: vec4<u32>,
    // The case's grid (cells along x, y, z) whose cells each carry an acceleration of their
    // own (buoyancy); w is 1 when they do, 2 when the grid's cells are uneven too.
    grid: vec4<u32>,
    // Cells are numbered over the whole lattice, of which this card may hold only a slab of
    // layers along z: x is the first cell it holds; the dispatch runs the z cells from y on.
    slab: vec4<u32>,
}

// One internal fan: its push along `axis` (lattice acceleration) and, with a speed, its turn.
struct Fan {
    axis: vec4<f32>,      // xyz unit direction it blows, w push (lattice acceleration)
    centre: vec4<f32>,    // xyz block centre (lattice cells), w axial speed over block length
    shape: vec4<f32>,     // x Δp/ρ (lattice), y ω (per step, signed by the right-hand rule
                          // about the direction; 0 without a speed), z floor radius
}

struct Porous {
    // x viscous: ν D dt, y inertial: C dx (lattice).
    k: vec4<f32>,
}

struct Region {
    point: vec4<f32>,     // a point of the axis (lattice cells); w the angle its parts have turned
    axis: vec4<f32>,      // xyz unit axis, w ω (per step, signed)
    radii: vec4<f32>,     // x inner, y outer (lattice cells); z 1 when radii apply;
                          // w 1 when the region's parts turn through the lattice
}

// A box of cells whose axial velocity (kind 0) or density (kind 1) is summed.
struct Probe {
    lo: vec4<u32>,
    hi: vec4<u32>,        // w kind
    dir: vec4<f32>,
}

@group(0) @binding(0) var<uniform> p: Params;
@group(0) @binding(1) var<storage, read> info: array<u32>;
@group(0) @binding(2) var<storage, read> src0: array<f32>;
@group(0) @binding(3) var<storage, read> src1: array<f32>;
@group(0) @binding(4) var<storage, read> src2: array<f32>;
@group(0) @binding(5) var<storage, read> src3: array<f32>;
@group(0) @binding(6) var<storage, read_write> dst0: array<f32>;
@group(0) @binding(7) var<storage, read_write> dst1: array<f32>;
@group(0) @binding(8) var<storage, read_write> dst2: array<f32>;
@group(0) @binding(9) var<storage, read_write> dst3: array<f32>;
@group(0) @binding(10) var<storage, read> fans: array<Fan>;
@group(0) @binding(11) var<storage, read> porous: array<Porous>;
@group(0) @binding(12) var<storage, read> regions: array<Region>;
// Inlet velocities (lattice), by inlet index, in the first 8 entries; after them, with
// `p.grid.w`, the acceleration (lattice) of each cell of the case's grid.
@group(0) @binding(13) var<storage, read> inlets: array<vec4<f32>>;
@group(0) @binding(14) var<storage, read_write> moments: array<vec4<f32>>;
@group(0) @binding(15) var<storage, read> probes: array<Probe>;
@group(0) @binding(16) var<storage, read_write> sums: array<vec4<f32>>;

const SOLID: u32 = 1u;
const VELOCITY: u32 = 2u;
const PRESSURE: u32 = 3u;

const CX = array<i32, 19>(0, 1, -1, 0, 0, 0, 0, 1, -1, 1, -1, 0, 0, 1, -1, 1, -1, 0, 0);
const CY = array<i32, 19>(0, 0, 0, 1, -1, 0, 0, 1, -1, 0, 0, 1, -1, -1, 1, 0, 0, 1, -1);
const CZ = array<i32, 19>(0, 0, 0, 0, 0, 1, -1, 0, 0, 1, -1, 1, -1, 0, 0, -1, 1, -1, 1);
const W = array<f32, 19>(
    1.0 / 3.0,
    1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0, 1.0 / 18.0,
    1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0,
    1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0, 1.0 / 36.0,
);

fn opposite(q: u32) -> u32 {
    if (q == 0u) {
        return 0u;
    }
    if ((q & 1u) == 1u) {
        return q + 1u;
    }
    return q - 1u;
}

// Five directions per buffer: direction q of cell n.
fn load(q: u32, n: u32) -> f32 {
    let i = (q % 5u) * p.n + n - p.slab.x;
    switch (q / 5u) {
        case 0u: { return src0[i]; }
        case 1u: { return src1[i]; }
        case 2u: { return src2[i]; }
        default: { return src3[i]; }
    }
}

fn store(q: u32, n: u32, v: f32) {
    let i = (q % 5u) * p.n + n - p.slab.x;
    switch (q / 5u) {
        case 0u: { dst0[i] = v; }
        case 1u: { dst1[i] = v; }
        case 2u: { dst2[i] = v; }
        default: { dst3[i] = v; }
    }
}

fn side_kind(s: u32) -> u32 {
    if (s < 4u) {
        return p.sides_a[s];
    }
    return p.sides_b[s - 4u];
}

fn cell_index(x: i32, y: i32, z: i32) -> u32 {
    return (u32(z) * p.ny + u32(y)) * p.nx + u32(x);
}

fn kind_of(n: u32) -> u32 {
    return info[n] & 7u;
}

// The velocity of a solid cell's surface: turning with its region, else at rest.
fn wall_velocity(n: u32, x: i32, y: i32, z: i32) -> vec3<f32> {
    let r = (info[n] >> 16u) & 3u;
    if (r == 0u) {
        return vec3<f32>(0.0);
    }
    let region = regions[r - 1u];
    let d = vec3<f32>(f32(x) + 0.5, f32(y) + 0.5, f32(z) + 0.5) - region.point.xyz;
    let a = region.axis.xyz;
    let radial = d - a * dot(d, a);
    if (region.radii.z > 0.5) {
        let rr = length(radial);
        if (rr < region.radii.x || rr > region.radii.y) {
            return vec3<f32>(0.0);
        }
    }
    return cross(a * region.axis.w, radial);
}

// The cell of the case's grid along one axis that lattice cell `i` of `n` lies in, the grid
// having `d` cells there: the grid's node plane c is at lattice plane (c n + d / 2) / d.
// A grid of uneven cells (`p.grid.w` 2) lists each lattice index's cell after the
// accelerations, x then y then z: `before` is where the axis starts in that list.
fn grid_index(i: u32, n: u32, d: u32, before: u32) -> u32 {
    if (p.grid.w == 2u) {
        return min(u32(inlets[8u + p.grid.x * p.grid.y * p.grid.z + before + i].x), d - 1u);
    }
    return min(((i + 1u) * d - d / 2u - 1u) / n, d - 1u);
}

// The acceleration of the grid cell that the lattice cell at `at` lies in.
fn grid_acceleration(at: vec3<i32>) -> vec3<f32> {
    let cx = grid_index(u32(at.x), p.nx, p.grid.x, 0u);
    let cy = grid_index(u32(at.y), p.ny, p.grid.y, p.nx);
    let cz = grid_index(u32(at.z), p.nz, p.grid.z, p.nx + p.ny);
    return inlets[8u + (cz * p.grid.y + cy) * p.grid.x + cx].xyz;
}

// What a turning region's parts make of a cell at this step: the share of it a body fills, the
// porous block over it (0 for none), and the parts' velocity there.
struct Part {
    filled: f32,
    block: u32,
    velocity: vec3<f32>,
}

// The parts are marked where they stand at angle 0 (bits 26–29 of those cells' words). The cell's
// centre, turned back by the angle the region has turned, falls among eight such cells: a body
// fills the cell by their marks, weighted by nearness, so its surface moves smoothly through the
// lattice; the porous block is that of the nearest.
fn turning_part(word: u32, at: vec3<i32>) -> Part {
    var part = Part(0.0, 0u, vec3<f32>(0.0));
    let r = (word >> 16u) & 3u;
    if (r == 0u) {
        return part;
    }
    let region = regions[r - 1u];
    if (region.radii.w < 0.5) {
        return part;
    }
    let a = region.axis.xyz;
    let d = vec3<f32>(f32(at.x) + 0.5, f32(at.y) + 0.5, f32(at.z) + 0.5) - region.point.xyz;
    let across = cross(a, d);
    part.velocity = across * region.axis.w;
    let turned = region.point.w;
    let back = d * cos(turned) - across * sin(turned) + a * (dot(a, d) * (1.0 - cos(turned)));
    let g = region.point.xyz + back - vec3<f32>(0.5);
    let base = floor(g);
    let t = g - base;
    let size = vec3<i32>(i32(p.nx), i32(p.ny), i32(p.nz));
    var nearest = 0.0;
    for (var k = 0u; k < 8u; k++) {
        let o = vec3<i32>(i32(k & 1u), i32((k >> 1u) & 1u), i32((k >> 2u) & 1u));
        let c = vec3<i32>(base) + o;
        if (any(c < vec3<i32>(0)) || any(c >= size)) {
            continue;
        }
        let w = mix(vec3<f32>(1.0) - t, t, vec3<f32>(o));
        let share = w.x * w.y * w.z;
        let rest = info[cell_index(c.x, c.y, c.z)];
        let mine = ((rest >> 26u) & 3u) == r;
        if (mine && (rest & (1u << 28u)) != 0u) {
            part.filled += share;
        }
        if (share > nearest) {
            nearest = share;
            part.block = 0u;
            if (mine && (rest & (1u << 29u)) != 0u) {
                part.block = (rest >> 8u) & 31u;
            }
        }
    }
    return part;
}

fn equilibrium(q: u32, rho: f32, u: vec3<f32>) -> f32 {
    let c = vec3<f32>(f32(CX[q]), f32(CY[q]), f32(CZ[q]));
    let cu = dot(c, u);
    // Less its weight, as stored.
    return W[q] * (rho - 1.0) + W[q] * rho * (3.0 * cu + 4.5 * cu * cu - 1.5 * dot(u, u));
}

fn coordinates(n: u32) -> vec3<i32> {
    let x = n % p.nx;
    let y = (n / p.nx) % p.ny;
    let z = n / (p.nx * p.ny);
    return vec3<i32>(i32(x), i32(y), i32(z));
}

// The populations streaming into cell n at (x, y, z).
fn gather(n: u32, at: vec3<i32>, f: ptr<function, array<f32, 19>>) {
    let size = vec3<i32>(i32(p.nx), i32(p.ny), i32(p.nz));
    (*f)[0] = load(0u, n);
    for (var q = 1u; q < 19u; q++) {
        let c = vec3<i32>(CX[q], CY[q], CZ[q]);
        let s = at - c;
        // The side the source lies beyond, if any (the first along x, y, z).
        var side = 6u;
        if (s.x < 0) { side = 0u; } else if (s.x >= size.x) { side = 1u; }
        else if (s.y < 0) { side = 2u; } else if (s.y >= size.y) { side = 3u; }
        else if (s.z < 0) { side = 4u; } else if (s.z >= size.z) { side = 5u; }
        if (side < 6u) {
            let kind = side_kind(side);
            if (kind == 1u) {
                // Slip: the population mirrored off the side, from the cell beside along it.
                let axis = side / 2u;
                var m = c;
                var t = s;
                if (axis == 0u) { m.x = -c.x; t.x = at.x; }
                else if (axis == 1u) { m.y = -c.y; t.y = at.y; }
                else { m.z = -c.z; t.z = at.z; }
                var mirrored = 0u;
                for (var k = 1u; k < 19u; k++) {
                    if (CX[k] == m.x && CY[k] == m.y && CZ[k] == m.z) { mirrored = k; }
                }
                let inside = all(t >= vec3<i32>(0)) && all(t < size);
                if (inside) {
                    let tn = cell_index(t.x, t.y, t.z);
                    if (kind_of(tn) != SOLID) {
                        (*f)[q] = load(mirrored, tn);
                        continue;
                    }
                }
            }
            (*f)[q] = load(opposite(q), n);
            continue;
        }
        let sn = cell_index(s.x, s.y, s.z);
        if (kind_of(sn) == SOLID) {
            var uw = wall_velocity(sn, s.x, s.y, s.z);
            // The solid stands where it is: its surface moves along itself only. What of its
            // velocity points through a face of this cell that is a wall would push air in at
            // one side of the solid and take it out at the other, and in a narrow gap that
            // never ends. Across a corner alone the wall is taken at rest.
            if (any(uw != vec3<f32>(0.0))) {
                var along = uw;
                var faces = 0u;
                if (c.x != 0 && kind_of(cell_index(at.x - c.x, at.y, at.z)) == SOLID) {
                    along.x = 0.0;
                    faces += 1u;
                }
                if (c.y != 0 && kind_of(cell_index(at.x, at.y - c.y, at.z)) == SOLID) {
                    along.y = 0.0;
                    faces += 1u;
                }
                if (c.z != 0 && kind_of(cell_index(at.x, at.y, at.z - c.z)) == SOLID) {
                    along.z = 0.0;
                    faces += 1u;
                }
                uw = select(vec3<f32>(0.0), along, faces > 0u);
            }
            let cf = vec3<f32>(f32(c.x), f32(c.y), f32(c.z));
            (*f)[q] = load(opposite(q), n) + 6.0 * W[q] * dot(cf, uw);
        } else {
            (*f)[q] = load(q, sn);
        }
    }
}

@compute @workgroup_size(64)
fn step(@builtin(global_invocation_id) id: vec3<u32>) {
    let i = id.x + id.y * p.row;
    if (i >= p.slab.z) {
        return;
    }
    let n = p.slab.y + i;
    let word = info[n];
    let kind = word & 7u;
    if (kind == SOLID) {
        return;
    }
    let at = coordinates(n);
    var f: array<f32, 19>;
    gather(n, at, &f);
    var rho = 1.0;
    var m = vec3<f32>(0.0);
    for (var q = 0u; q < 19u; q++) {
        rho += f[q];
        m += vec3<f32>(f32(CX[q]), f32(CY[q]), f32(CZ[q])) * f[q];
    }
    if (kind == VELOCITY || kind == PRESSURE) {
        // The cell one step inward from the open side this cell lies on: what the boundary
        // cannot know (an inlet's density, an opening's velocity, and the part of the
        // populations off equilibrium) is taken from it (Guo, Zheng and Shi 2002).
        var inward = at;
        let size = vec3<i32>(i32(p.nx), i32(p.ny), i32(p.nz));
        if ((word & (1u << 30u)) != 0u) {
            // On a body's face: the air cell the face looks at (its direction rides in the
            // fan's bits), from this cell of the body.
            let q = (word >> 3u) & 7u;
            let t = at + vec3<i32>(CX[q], CY[q], CZ[q]);
            if (all(t >= vec3<i32>(0)) && all(t < size)) {
                inward = t;
            }
        }
        else if (at.x == 0 && p.sides_a[0] == 2u) { inward.x = 1; }
        else if (at.x == i32(p.nx) - 1 && p.sides_a[1] == 2u) { inward.x = at.x - 1; }
        else if (at.y == 0 && p.sides_a[2] == 2u) { inward.y = 1; }
        else if (at.y == i32(p.ny) - 1 && p.sides_a[3] == 2u) { inward.y = at.y - 1; }
        else if (at.z == 0 && p.sides_b[0] == 2u) { inward.z = 1; }
        else if (at.z == i32(p.nz) - 1 && p.sides_b[1] == 2u) { inward.z = at.z - 1; }
        var donor = n;
        if (all(inward >= vec3<i32>(0)) && all(inward < size)) {
            let candidate = cell_index(inward.x, inward.y, inward.z);
            if (kind_of(candidate) != SOLID) {
                donor = candidate;
            }
        }
        var g: array<f32, 19>;
        var rho_in = 1.0;
        var m_in = vec3<f32>(0.0);
        for (var q = 0u; q < 19u; q++) {
            g[q] = load(q, donor);
            rho_in += g[q];
            m_in += vec3<f32>(f32(CX[q]), f32(CY[q]), f32(CZ[q])) * g[q];
        }
        let u_in = m_in / rho_in;
        var rho_b = rho_in;
        var u_b = u_in;
        if (kind == VELOCITY) {
            u_b = inlets[(word >> 13u) & 7u].xyz;
        } else {
            // An opening holds the outside's pressure for air leaving. Air coming in was at
            // rest outside, so it arrives at that pressure less its own dynamic pressure
            // (Bernoulli): the faster it enters, the less it is pushed, and no jet feeds itself.
            rho_b = p.pressure_density;
            let entering = max(dot(u_in, vec3<f32>(inward - at)), 0.0);
            rho_b -= 1.5 * rho_b * entering * entering;
        }
        for (var q = 0u; q < 19u; q++) {
            store(q, n, equilibrium(q, rho_b, u_b) + g[q] - equilibrium(q, rho_in, u_in));
        }
        return;
    }
    // Body force per unit volume (lattice): the case's acceleration and the fans' push.
    var force = p.gravity.xyz * rho;
    if (p.grid.w != 0u) {
        force += grid_acceleration(at) * rho;
    }
    var u = (m + 0.5 * force) / rho;
    let fan = (word >> 3u) & 31u;
    if (fan > 0u) {
        let a = fans[fan - 1u];
        var push = a.axis.xyz * a.axis.w;
        if (a.shape.y != 0.0) {
            // Euler's turn, Δp = ρ ω r c, at most the blade speed: tangential to the fan's
            // axis, the way it spins, for the air crossing it.
            let d = vec3<f32>(f32(at.x) + 0.5, f32(at.y) + 0.5, f32(at.z) + 0.5) - a.centre.xyz;
            let radial = d - a.axis.xyz * dot(d, a.axis.xyz);
            let r = length(radial);
            if (r > 0.0) {
                let w = abs(a.shape.y);
                let rr = max(r, a.shape.z);
                let c = min(a.shape.x / (w * rr), w * rr);
                push += cross(a.axis.xyz * sign(a.shape.y), radial / r) * (a.centre.w * c);
            }
        }
        force += push * rho;
        u = (m + 0.5 * force) / rho;
    }
    let part = turning_part(word, at);
    var block = (word >> 8u) & 31u;
    // What the block moves at: a block that turns is where it has turned to, not where it is marked.
    var carried = vec3<f32>(0.0);
    if ((word & (1u << 29u)) != 0u) {
        block = 0u;
    }
    if (part.block > 0u) {
        block = part.block;
        carried = part.velocity;
    }
    if (block > 0u) {
        // Darcy and Forchheimer resistance to the air's velocity past the block, taken implicitly
        // so a dense block stays stable.
        let k = porous[block - 1u].k;
        let drag = k.x + k.y * length(u - carried);
        let past = (u - carried) / (1.0 + 0.5 * drag);
        u = carried + past;
        force -= rho * drag * past;
    }
    // The stress the populations carry off equilibrium (with the half force step taken out, as
    // Guo's forcing asks).
    var pxx = 0.0; var pyy = 0.0; var pzz = 0.0; var pxy = 0.0; var pxz = 0.0; var pyz = 0.0;
    var feq: array<f32, 19>;
    for (var q = 0u; q < 19u; q++) {
        feq[q] = equilibrium(q, rho, u);
        let d = f[q] - feq[q];
        let cx = f32(CX[q]); let cy = f32(CY[q]); let cz = f32(CZ[q]);
        pxx += cx * cx * d; pyy += cy * cy * d; pzz += cz * cz * d;
        pxy += cx * cy * d; pxz += cx * cz * d; pyz += cy * cz * d;
    }
    pxx += u.x * force.x; pyy += u.y * force.y; pzz += u.z * force.z;
    pxy += 0.5 * (u.x * force.y + u.y * force.x);
    pxz += 0.5 * (u.x * force.z + u.z * force.x);
    pyz += 0.5 * (u.y * force.z + u.z * force.y);
    // Eddy viscosity from that stress.
    let stress = sqrt(pxx * pxx + pyy * pyy + pzz * pzz + 2.0 * (pxy * pxy + pxz * pxz + pyz * pyz));
    let tau = 0.5 * (p.tau + sqrt(p.tau * p.tau + p.smag * stress / rho));
    let omega = 1.0 / tau;
    let keep = 1.0 - 0.5 * omega;
    // Regularised collision (Latt and Chopard 2006): only the stress part of what is off
    // equilibrium is kept and relaxed; the rest, which carries no flow and feeds instability
    // where the relaxation time nears one half, is dropped.
    let trace = (pxx + pyy + pzz) / 3.0;
    // The share of the cell bodies fill (cut cells), weighted as the relaxation asks.
    let filled = f32((word >> 18u) & 255u) / 255.0;
    let turned = filled * (tau - 0.5) / ((1.0 - filled) + (tau - 0.5));
    for (var q = 0u; q < 19u; q++) {
        let c = vec3<f32>(f32(CX[q]), f32(CY[q]), f32(CZ[q]));
        let off = 4.5 * W[q] * (c.x * c.x * pxx + c.y * c.y * pyy + c.z * c.z * pzz
            + 2.0 * (c.x * c.y * pxy + c.x * c.z * pxz + c.y * c.z * pyz) - trace);
        let source = W[q] * dot(3.0 * (c - u) + 9.0 * dot(c, u) * c, force);
        var out = feq[q] + (1.0 - omega) * off + keep * source;
        if (turned > 0.0) {
            // A cell a body partly fills (Noble and Torczynski 1998): that share of each
            // population is turned back as off a wall at rest.
            let o = opposite(q);
            out = (1.0 - turned) * out + turned * (f[o] - feq[o] + equilibrium(q, rho, vec3<f32>(0.0)));
        }
        if (part.filled > 0.0) {
            // The share of the cell a turning body covers moves as the body does: that share of
            // the populations is the equilibrium at the body's velocity, which carries nothing
            // off equilibrium on into the body.
            out = mix(out, equilibrium(q, rho, part.velocity), min(part.filled, 1.0));
        }
        store(q, n, out);
    }
}

// Each cell's density and velocity (lattice) from the populations in the source copy.
@compute @workgroup_size(64)
fn measure(@builtin(global_invocation_id) id: vec3<u32>) {
    let i = id.x + id.y * p.row;
    if (i >= p.slab.z) {
        return;
    }
    let n = p.slab.y + i;
    if (kind_of(n) == SOLID) {
        moments[n - p.slab.x] = vec4<f32>(1.0, 0.0, 0.0, 0.0);
        return;
    }
    var rho = 1.0;
    var m = vec3<f32>(0.0);
    for (var q = 0u; q < 19u; q++) {
        let v = load(q, n);
        rho += v;
        m += vec3<f32>(f32(CX[q]), f32(CY[q]), f32(CZ[q])) * v;
    }
    moments[n - p.slab.x] = vec4<f32>(rho, m / rho);
}

var<workgroup> partial: array<vec4<f32>, 256>;

// One workgroup per probe: the sum over its fluid cells of the axial velocity (kind 0) or the
// density (kind 1), and the count of cells summed.
@compute @workgroup_size(256)
fn probe(@builtin(workgroup_id) group: vec3<u32>, @builtin(local_invocation_index) local: u32) {
    let b = probes[group.x];
    let size = b.hi.xyz - b.lo.xyz;
    let count = size.x * size.y * size.z;
    var acc = vec4<f32>(0.0);
    for (var i = local; i < count; i += 256u) {
        let x = b.lo.x + i % size.x;
        let y = b.lo.y + (i / size.x) % size.y;
        let z = b.lo.z + i / (size.x * size.y);
        let n = (z * p.ny + y) * p.nx + x;
        if (kind_of(n) == SOLID) {
            continue;
        }
        var rho = 1.0;
        var m = vec3<f32>(0.0);
        for (var q = 0u; q < 19u; q++) {
            let v = load(q, n);
            rho += v;
            m += vec3<f32>(f32(CX[q]), f32(CY[q]), f32(CZ[q])) * v;
        }
        if (b.hi.w == 0u) {
            acc += vec4<f32>(dot(m / rho, b.dir.xyz), 0.0, 0.0, 1.0);
        } else {
            acc += vec4<f32>(rho, 0.0, 0.0, 1.0);
        }
    }
    partial[local] = acc;
    workgroupBarrier();
    for (var stride = 128u; stride > 0u; stride = stride / 2u) {
        if (local < stride) {
            partial[local] += partial[local + stride];
        }
        workgroupBarrier();
    }
    if (local == 0u) {
        sums[group.x] = partial[0];
    }
}

// The starting state: equilibrium at the given velocity in every fluid cell, written to the
// destination copy.
@compute @workgroup_size(64)
fn start(@builtin(global_invocation_id) id: vec3<u32>) {
    let i = id.x + id.y * p.row;
    if (i >= p.slab.z) {
        return;
    }
    let n = p.slab.y + i;
    // The starting velocity rides in the last inlet slot.
    let u = inlets[7].xyz;
    for (var q = 0u; q < 19u; q++) {
        store(q, n, equilibrium(q, 1.0, u));
    }
}
