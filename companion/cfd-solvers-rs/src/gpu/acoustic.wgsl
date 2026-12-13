// Sound in two dimensions by the k-space method: the fields' slopes are taken in wave-number
// space, reached by a Fourier transform done here as one pass per stage. Two fields that are
// real go through one complex transform together, one as the real part and one as the
// imaginary part.

struct Params {
    // Cells along x and y; sensors.
    size: vec4<u32>,
    // Sound speed squared; time step over density; time step times density; half the
    // reference sound speed times the time step.
    medium: vec4<f32>,
    // The wave number of one mode along x and along y; one over the cells.
    wave: vec4<f32>,
}

// One stage of a transform along one axis.
struct Stage {
    // The cells a block of the stage spans, and half of that.
    span: u32,
    half: u32,
    // 0 along x, 1 along y.
    axis: u32,
    // How far a reversed index is shifted down, on the first stage (which reads its input in
    // bit-reversed order); 32 on the others.
    shift: u32,
    // -1 forward, 1 back.
    sign: f32,
    pad0: f32,
    pad1: f32,
    pad2: f32,
}

@group(0) @binding(0) var<uniform> p: Params;
@group(0) @binding(1) var<storage, read> src: array<vec2<f32>>;
@group(0) @binding(2) var<storage, read_write> dst: array<vec2<f32>>;
// The velocity along x and y.
@group(0) @binding(3) var<storage, read_write> velocity: array<vec2<f32>>;
// The density's two parts, as the absorbing layer splits it.
@group(0) @binding(4) var<storage, read_write> density: array<vec2<f32>>;
// What a step leaves of a field in each column, then in each row (the absorbing layer).
@group(0) @binding(5) var<storage, read> damping: array<f32>;
// The steps done.
@group(0) @binding(6) var<storage, read_write> clock: array<u32>;
@group(0) @binding(7) var<storage, read> sensor_cells: array<u32>;
@group(0) @binding(8) var<storage, read_write> sensor_series: array<f32>;
@group(1) @binding(0) var<uniform> stage: Stage;

const TAU: f32 = 6.283185307179586;

fn outside(id: vec3<u32>) -> bool {
    return id.x >= p.size.x || id.y >= p.size.y;
}

fn times(a: vec2<f32>, b: vec2<f32>) -> vec2<f32> {
    return vec2<f32>(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x);
}

// A mode's wave number along an axis of `n` cells.
fn signed(i: u32, n: u32) -> f32 {
    if (i <= n / 2u) {
        return f32(i);
    }
    return f32(i) - f32(n);
}

// The cosine and sine of `turn` of a full turn, `turn` from 0 to 1/2, to single precision. A
// card's own may be off by a part in some thousands (Intel's are), which a transform's many
// stages and steps add up.
fn cos_sin(turn: f32) -> vec2<f32> {
    let quarters = 4.0 * turn;
    let nearest = round(quarters);
    let x = (quarters - nearest) * (0.25 * TAU);
    let y = x * x;
    let s = x * (1.0 + y * (-1.0 / 6.0 + y * (1.0 / 120.0 + y * (-1.0 / 5040.0 + y * (1.0 / 362880.0)))));
    let c = 1.0 + y * (-0.5 + y * (1.0 / 24.0 + y * (-1.0 / 720.0 + y * (1.0 / 40320.0 - y / 3628800.0))));
    if (nearest == 1.0) {
        return vec2<f32>(-s, c);
    }
    if (nearest == 2.0) {
        return vec2<f32>(-c, -s);
    }
    return vec2<f32>(c, s);
}

// sin(x) / x, by its series where that is exact to single precision.
fn sinc(x: f32) -> f32 {
    if (x > 1.6) {
        return sin(x) / x;
    }
    let y = x * x;
    return 1.0 + y * (-1.0 / 6.0 + y * (1.0 / 120.0 + y * (-1.0 / 5040.0 + y * (1.0 / 362880.0 + y * (-1.0 / 39916800.0 + y / 6227020800.0)))));
}

// A mode's wave numbers for a slope (none at the highest mode of an axis), each times the
// k-space correction of the time step.
fn slope(id: vec3<u32>) -> vec2<f32> {
    let k = vec2<f32>(signed(id.x, p.size.x) * p.wave.x, signed(id.y, p.size.y) * p.wave.y);
    let x = p.medium.w * length(k);
    var out = k * sinc(x);
    if (id.x == p.size.x / 2u) {
        out.x = 0.0;
    }
    if (id.y == p.size.y / 2u) {
        out.y = 0.0;
    }
    return out;
}

@compute @workgroup_size(8, 8)
fn transform(@builtin(global_invocation_id) id: vec3<u32>) {
    if (outside(id)) {
        return;
    }
    var t = id.x;
    var step = 1u;
    if (stage.axis == 1u) {
        t = id.y;
        step = p.size.x;
    }
    let place = t & (stage.span - 1u);
    let within = place & (stage.half - 1u);
    var low = t - place + within;
    var high = low + stage.half;
    if (stage.shift < 32u) {
        low = reverseBits(low) >> stage.shift;
        high = reverseBits(high) >> stage.shift;
    }
    let row = id.y * p.size.x + id.x - t * step;
    let a = src[row + low * step];
    let b = src[row + high * step];
    let factor = cos_sin(f32(within) / f32(stage.span));
    let turned = times(vec2<f32>(factor.x, stage.sign * factor.y), b);
    if (place < stage.half) {
        dst[row + t * step] = a + turned;
    } else {
        dst[row + t * step] = a - turned;
    }
}

// The pressure, to be transformed.
@compute @workgroup_size(8, 8)
fn pressure(@builtin(global_invocation_id) id: vec3<u32>) {
    if (outside(id)) {
        return;
    }
    let q = id.y * p.size.x + id.x;
    let parts = density[q];
    dst[q] = vec2<f32>(p.medium.x * (parts.x + parts.y), 0.0);
}

// From the pressure's modes those of its slope along x (to come back as the real part) and
// along y (as the imaginary part).
@compute @workgroup_size(8, 8)
fn pressure_slopes(@builtin(global_invocation_id) id: vec3<u32>) {
    if (outside(id)) {
        return;
    }
    let q = id.y * p.size.x + id.x;
    let k = slope(id);
    let v = src[q];
    dst[q] = vec2<f32>(-k.x * v.y - k.y * v.x, k.x * v.x - k.y * v.y);
}

// The velocity's step from the pressure's slopes, and the new velocity to be transformed.
@compute @workgroup_size(8, 8)
fn velocity_step(@builtin(global_invocation_id) id: vec3<u32>) {
    if (outside(id)) {
        return;
    }
    let q = id.y * p.size.x + id.x;
    let kept = vec2<f32>(damping[id.x], damping[p.size.x + id.y]);
    let v = (velocity[q] - p.medium.y * p.wave.z * src[q]) * kept;
    velocity[q] = v;
    dst[q] = v;
}

// From the modes of the velocity (x as the real part, y as the imaginary) those of its x
// part's slope along x (to come back real) and its y part's slope along y (imaginary).
@compute @workgroup_size(8, 8)
fn velocity_slopes(@builtin(global_invocation_id) id: vec3<u32>) {
    if (outside(id)) {
        return;
    }
    let q = id.y * p.size.x + id.x;
    let mirror = ((p.size.y - id.y) % p.size.y) * p.size.x + (p.size.x - id.x) % p.size.x;
    let here = src[q];
    let there = src[mirror] * vec2<f32>(1.0, -1.0);
    let along_x = 0.5 * (here + there);
    let apart = here - there;
    let along_y = 0.5 * vec2<f32>(apart.y, -apart.x);
    let k = slope(id);
    dst[q] = k.x * vec2<f32>(-along_x.y, along_x.x) - k.y * along_y;
}

// The density's step from the velocity's slopes.
@compute @workgroup_size(8, 8)
fn density_step(@builtin(global_invocation_id) id: vec3<u32>) {
    if (outside(id)) {
        return;
    }
    let q = id.y * p.size.x + id.x;
    let kept = vec2<f32>(damping[id.x], damping[p.size.x + id.y]);
    density[q] = (density[q] - p.medium.z * p.wave.z * src[q]) * kept;
}

// Each sensor's pressure after the step, and the step counted.
@compute @workgroup_size(1)
fn tick() {
    for (var s = 0u; s < p.size.z; s += 1u) {
        let parts = density[sensor_cells[s]];
        sensor_series[clock[0] * p.size.z + s] = p.medium.x * (parts.x + parts.y);
    }
    clock[0] += 1u;
}
