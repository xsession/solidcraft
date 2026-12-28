// Air driven by a turning rotor, and the sound it makes, on the graphics card
// (`gpu_fan_aeroacoustic_v1`): D3Q19 lattice Boltzmann at the true speed of sound.
//
// The collision is that of `lattice.wgsl` (regularised, Smagorinsky eddy viscosity); this kernel
// is a separate one because it steps a hundred times more often: `aero.rs` writes out the loops
// over the directions (the lines that begin with an at sign), a batch of steps goes to the card at once, and what
// is recorded in time stays on the card until the batch is done.
//
// The rotor turns about an axis along z. How deep each cell lies in it at angle 0 is held
// in `rest`; a cell looks itself up there, turned back. From that follows the share of it that is
// filled, and that share of its populations takes the equilibrium at the blade's velocity.

struct Params {
    nx: u32,
    ny: u32,
    nz: u32,
    n: u32,
    row: u32,
    count: u32,
    tau: f32,
    smag: f32,
    // The axis (lattice cells) and the turn per step (radians).
    axis_x: f32,
    axis_y: f32,
    omega: f32,
    // The pull of a half-filled cell per step, next to that of the flow; 0: the bare share.
    grip: f32,
    // The box of `rest` (lattice cells): low corner and size.
    rest_lo: vec4<u32>,
    rest_size: vec4<u32>,
    probes: u32,
    torque_scale: f32,
    sponge: f32,
    rotor_row: u32,
}

// What changes from step to step.
struct Now {
    cosine: f32,
    sine: f32,
    slot: u32,
    // How much of its speed the rotor has reached.
    speed: f32,
}

struct Probe {
    lo: vec4<u32>,        // w: the axis whose velocity is summed
    size: vec4<u32>,
}

@group(0) @binding(0) var<uniform> p: Params;
@group(0) @binding(1) var<uniform> now: Now;
// Bits 0-1 the kind, 2 beside a solid, 3 in the rotor's box, 4-7 the resistance, 8-15 the
// sponge, 16-21 (edge cells) the step inward along x, y, z plus one.
@group(0) @binding(2) var<storage, read> cells: array<u32>;
@group(0) @binding(3) var<storage, read> src0: array<f32>;
@group(0) @binding(4) var<storage, read> src1: array<f32>;
@group(0) @binding(5) var<storage, read> src2: array<f32>;
@group(0) @binding(6) var<storage, read> src3: array<f32>;
@group(0) @binding(7) var<storage, read_write> dst0: array<f32>;
@group(0) @binding(8) var<storage, read_write> dst1: array<f32>;
@group(0) @binding(9) var<storage, read_write> dst2: array<f32>;
@group(0) @binding(10) var<storage, read_write> dst3: array<f32>;
@group(0) @binding(11) var<storage, read> rest: array<u32>;
@group(0) @binding(12) var<storage, read_write> sums: array<vec4<f32>>;
@group(0) @binding(13) var<storage, read_write> squares: array<vec4<f32>>;
@group(0) @binding(14) var<storage, read> probes: array<Probe>;
@group(0) @binding(15) var<storage, read_write> record: array<vec2<f32>>;
@group(0) @binding(16) var<storage, read_write> turned: array<atomic<i32>>;
// Resistances: x inertial (lattice).
@group(0) @binding(17) var<storage, read> resistance: array<vec4<f32>>;

const SOLID: u32 = 1u;
const EDGE: u32 = 2u;

struct Air {
    r: f32,               // density less one
    m: vec3<f32>,
}

fn rest_share(x: i32, y: i32, z: u32) -> f32 {
    if (x < 0 || y < 0 || x >= i32(p.rest_size.x) || y >= i32(p.rest_size.y)) {
        return 0.0;
    }
    let i = (z * p.rest_size.y + u32(y)) * p.rest_size.x + u32(x);
    return f32((rest[i / 4u] >> (8u * (i % 4u))) & 255u) / 255.0;
}

// The share of the cell the rotor fills now (w) and the blade's velocity there.
fn rotor(n: u32) -> vec4<f32> {
    let x = n % p.nx;
    let y = (n / p.nx) % p.ny;
    let z = n / (p.nx * p.ny);
    if (z < p.rest_lo.z || z >= p.rest_lo.z + p.rest_size.z) {
        return vec4<f32>(0.0);
    }
    let dx = f32(x) + 0.5 - p.axis_x;
    let dy = f32(y) + 0.5 - p.axis_y;
    let gx = p.axis_x + now.cosine * dx + now.sine * dy - 0.5 - f32(p.rest_lo.x);
    let gy = p.axis_y - now.sine * dx + now.cosine * dy - 0.5 - f32(p.rest_lo.y);
    let bx = floor(gx);
    let by = floor(gy);
    let tx = gx - bx;
    let ty = gy - by;
    let ix = i32(bx);
    let iy = i32(by);
    let iz = z - p.rest_lo.z;
    let low = mix(rest_share(ix, iy, iz), rest_share(ix + 1, iy, iz), tx);
    let high = mix(rest_share(ix, iy + 1, iz), rest_share(ix + 1, iy + 1, iz), tx);
    let w = p.omega * now.speed;
    // Distances turn and blend without smearing a blade; filled shares do not.
    var share = clamp(4.0 * mix(low, high, ty) - 1.5, 0.0, 1.0);
    if (p.grip > 0.0) {
        // A cell filled in part draws its air along at a rate per time, not per step: else the
        // blades grow thicker the shorter the steps are.
        share = p.grip * share / (1.0 - share + p.grip * share + 1e-9);
    }
    return vec4<f32>(-w * dy, w * dx, 0.0, share);
}

@compute @workgroup_size(64)
fn step(@builtin(global_invocation_id) id: vec3<u32>) {
    let i = id.x + id.y * p.row;
    if (i >= p.count) {
        return;
    }
    var n = i;
    var word = cells[n];
    let edge = word;
    let kind = word & 3u;
    if (kind == SOLID) {
        return;
    }
    if (kind == EDGE) {
        // An edge cell lets sound out: it follows the cell beside it inward.
        n = u32(i32(n) + (i32((word >> 16u) & 3u) - 1) + (i32((word >> 18u) & 3u) - 1) * i32(p.nx)
            + (i32((word >> 20u) & 3u) - 1) * i32(p.nx * p.ny));
        word = cells[n];
    }
    let sx = 1u;
    let sy = p.nx;
    let sz = p.nx * p.ny;
    let near = (word & 4u) != 0u;
    //@gather
    //@moments
    var rho = 1.0 + r;
    var u = m / rho;
    var force = vec3<f32>(0.0);
    let block = (word >> 4u) & 15u;
    if (block > 0u) {
        // The fins' resistance, taken implicitly so that a dense one stays stable.
        let drag = resistance[block - 1u].x * length(u);
        u = u / (1.0 + 0.5 * drag);
        force = -rho * drag * u;
    }
    let uu = 1.5 * dot(u, u);
    //@equilibrium
    //@stress
    pxx += u.x * force.x;
    pyy += u.y * force.y;
    pzz += u.z * force.z;
    pxy += 0.5 * (u.x * force.y + u.y * force.x);
    pxz += 0.5 * (u.x * force.z + u.z * force.x);
    pyz += 0.5 * (u.y * force.z + u.z * force.y);
    let stress = sqrt(pxx * pxx + pyy * pyy + pzz * pzz + 2.0 * (pxy * pxy + pxz * pxz + pyz * pyz));
    let tau = 0.5 * (p.tau + sqrt(p.tau * p.tau + p.smag * stress / rho)) + p.sponge * f32((word >> 8u) & 255u) / 255.0;
    let omega = 1.0 / tau;
    let keep = 1.0 - 0.5 * omega;
    let rest_of = 1.0 - omega;
    let trace = (pxx + pyy + pzz) / 3.0;
    var part = vec4<f32>(0.0);
    if ((word & 8u) != 0u) {
        part = rotor(n);
    }
    let share = part.w;
    let vv = 1.5 * dot(part.xyz, part.xyz);
    //@collided
    if (kind == EDGE) {
        // A wave running out from the middle of the domain: dφ/dt + c dφ/dr = 0 for every
        // population, with the neighbour's value of this step, so it is never unstable; and for
        // the density c φ/r more, whose steady part so falls to rest as 1/r.
        let away = vec3<f32>(f32(i % p.nx), f32((i / p.nx) % p.ny), f32(i / (p.nx * p.ny))) + 0.5
            - 0.5 * vec3<f32>(f32(p.nx), f32(p.ny), f32(p.nz));
        let inward = vec3<f32>(f32((edge >> 16u) & 3u), f32((edge >> 18u) & 3u), f32((edge >> 20u) & 3u)) - 1.0;
        let radius = length(away);
        let c = 0.57735026919 * radius / max(-dot(away, inward), 0.2 * radius);
        let k = 1.0 / (1.0 + c);
        //@own
        // The last part draws the mean pressure back to the room's, far slower than sound: without
        // it the pressure of the whole domain wanders off over a long run.
        let loss = k * (own.r + c * r) * 0.57735026919 / (radius * (1.0 + c))
            + 0.01 * own.r / f32(min(p.nx, min(p.ny, p.nz)));
        //@edge
        return;
    }
    //@collide
}

fn air(n: u32) -> Air {
    let word = cells[n];
    //@held
    return Air(r, m);
}

// Adds what each cell holds now to its sums, for the mean fields and their fluctuation.
@compute @workgroup_size(64)
fn average(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = id.x + id.y * p.row;
    if (n >= p.count || (cells[n] & 3u) == SOLID) {
        return;
    }
    let a = air(n);
    let v = vec4<f32>(a.m / (1.0 + a.r), a.r);
    sums[n] += v;
    squares[n] += v * v;
}

var<workgroup> partial: array<vec2<f32>, 256>;

fn gathered(local: u32) {
    workgroupBarrier();
    for (var stride = 128u; stride > 0u; stride = stride / 2u) {
        if (local < stride) {
            partial[local] += partial[local + stride];
        }
        workgroupBarrier();
    }
}

// One workgroup per probe: the sums of density less one and of the velocity along its axis.
@compute @workgroup_size(256)
fn probe(@builtin(workgroup_id) group: vec3<u32>, @builtin(local_invocation_index) local: u32) {
    let index = group.x + group.y * 256u;
    var sum = vec2<f32>(0.0);
    if (index < p.probes) {
        let b = probes[index];
        let count = b.size.x * b.size.y * b.size.z;
        if (local < count) {
            let x = b.lo.x + local % b.size.x;
            let y = b.lo.y + (local / b.size.x) % b.size.y;
            let z = b.lo.z + local / (b.size.x * b.size.y);
            let n = (z * p.ny + y) * p.nx + x;
            if ((cells[n] & 3u) != SOLID) {
                let a = air(n);
                sum = vec2<f32>(a.r, a.m[b.lo.w] / (1.0 + a.r));
            }
        }
    }
    partial[local] = sum;
    gathered(local);
    if (local == 0u && index < p.probes) {
        record[now.slot * p.probes + index] = partial[0];
    }
}

// The turning moment about the axis and the push along x that the rotor gives the air in the
// step to come, summed in whole numbers (the card has no atomic floats).
@compute @workgroup_size(256)
fn torque(@builtin(global_invocation_id) id: vec3<u32>, @builtin(local_invocation_index) local: u32) {
    let i = id.x + id.y * p.rotor_row;
    var sum = vec2<f32>(0.0);
    if (i < p.rest_size.x * p.rest_size.y * p.rest_size.z) {
        let x = p.rest_lo.x + i % p.rest_size.x;
        let y = p.rest_lo.y + (i / p.rest_size.x) % p.rest_size.y;
        let z = p.rest_lo.z + i / (p.rest_size.x * p.rest_size.y);
        let n = (z * p.ny + y) * p.nx + x;
        let word = cells[n];
        if ((word & 3u) == 0u && (word & 8u) != 0u) {
            let part = rotor(n);
            if (part.w > 0.0) {
                let sx = 1u;
                let sy = p.nx;
                let sz = p.nx * p.ny;
                let near = (word & 4u) != 0u;
                //@gather
                //@moments
                let push = part.w * ((1.0 + r) * part.xyz - m);
                sum = vec2<f32>((f32(x) + 0.5 - p.axis_x) * push.y - (f32(y) + 0.5 - p.axis_y) * push.x, push.x);
            }
        }
    }
    partial[local] = sum;
    gathered(local);
    if (local == 0u) {
        atomicAdd(&turned[2u * now.slot], i32(round(partial[0].x * p.torque_scale)));
        atomicAdd(&turned[2u * now.slot + 1u], i32(round(partial[0].y * p.torque_scale)));
    }
}

// The start: what `sums` holds (velocity, density less one) at equilibrium, in the destination
// copy; `sums` is cleared.
@compute @workgroup_size(64)
fn start(@builtin(global_invocation_id) id: vec3<u32>) {
    let n = id.x + id.y * p.row;
    if (n >= p.count) {
        return;
    }
    let v = sums[n];
    let r = v.w;
    let rho = 1.0 + r;
    let u = v.xyz;
    let uu = 1.5 * dot(u, u);
    //@equilibrium
    //@begin
    sums[n] = vec4<f32>(0.0);
    squares[n] = vec4<f32>(0.0);
}
