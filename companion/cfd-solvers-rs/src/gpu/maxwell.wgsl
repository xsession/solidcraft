// Electromagnetic waves on a box of cells (Yee's scheme), one cell per invocation. The fields
// are updated in place: a cell's magnetic field from the electric field of it and its upper
// neighbours, then its electric field from the magnetic field of it and its lower neighbours.

struct Params {
    // Cells along x, y and z; 1 when the walls are magnetic (else electric).
    size: vec4<u32>,
    // Probes; the driven cell (NONE without one).
    marks: vec4<u32>,
    // Time step over (permeability times spacing), per axis.
    curl_h: vec4<f32>,
    // Time step over permittivity, per field component.
    curl_e: vec4<f32>,
    // One over the spacing, per axis.
    inverse: vec4<f32>,
    // What a squared field weighs in the energy: relative permittivity per component, and the
    // permeability over the permittivity of free space.
    weight: vec4<f32>,
}

const NONE: u32 = 0xffffffffu;

@group(0) @binding(0) var<uniform> p: Params;
@group(0) @binding(1) var<storage, read_write> e: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read_write> h: array<vec4<f32>>;
// What the driven cell's Ez gains before each step.
@group(0) @binding(3) var<storage, read> drive: array<f32>;
// The steps done.
@group(0) @binding(4) var<storage, read_write> clock: array<u32>;
@group(0) @binding(5) var<storage, read> probe_cells: array<u32>;
@group(0) @binding(6) var<storage, read_write> probe_series: array<f32>;
@group(0) @binding(7) var<storage, read_write> rows: array<f32>;
@group(0) @binding(8) var<storage, read_write> planes: array<f32>;
@group(0) @binding(9) var<storage, read_write> energy: array<f32>;
// The energy of each work group of the electric field's step.
@group(0) @binding(10) var<storage, read_write> blocks: array<f32>;

fn at(i: u32, j: u32, k: u32) -> u32 {
    return (k * p.size.y + j) * p.size.x + i;
}

fn edge(i: u32, j: u32, k: u32) -> bool {
    return i == 0u || i + 1u == p.size.x || j == 0u || j + 1u == p.size.y || k == 0u || k + 1u == p.size.z;
}

// The electric field of a cell as this step starts: with the drive's gain where it acts.
fn electric(n: u32) -> vec3<f32> {
    var v = e[n].xyz;
    if (n == p.marks.y) {
        v.z += drive[clock[0]];
    }
    return v;
}

@compute @workgroup_size(4, 4, 4)
fn magnetic(@builtin(global_invocation_id) id: vec3<u32>) {
    if (id.x >= p.size.x || id.y >= p.size.y || id.z >= p.size.z) {
        return;
    }
    let n = at(id.x, id.y, id.z);
    var v = h[n].xyz;
    // Magnetic walls end each step with no magnetic field in them.
    if (p.size.w == 1u && edge(id.x, id.y, id.z)) {
        v = vec3<f32>(0.0);
    }
    let x = id.x + 1u < p.size.x;
    let y = id.y + 1u < p.size.y;
    let z = id.z + 1u < p.size.z;
    let here = electric(n);
    var ahead_x = here;
    var ahead_y = here;
    var ahead_z = here;
    if (x) {
        ahead_x = electric(n + 1u);
    }
    if (y) {
        ahead_y = electric(n + p.size.x);
    }
    if (z) {
        ahead_z = electric(n + p.size.x * p.size.y);
    }
    if (y && z) {
        v.x -= p.curl_h.y * (ahead_y.z - here.z) - p.curl_h.z * (ahead_z.y - here.y);
    }
    if (z && x) {
        v.y -= p.curl_h.z * (ahead_z.x - here.x) - p.curl_h.x * (ahead_x.z - here.z);
    }
    if (x && y) {
        v.z -= p.curl_h.x * (ahead_x.y - here.y) - p.curl_h.y * (ahead_y.x - here.x);
    }
    h[n] = vec4<f32>(v, 0.0);
}

// The energy of each of a work group's cells, for the group's sum.
var<workgroup> share: array<f32, 64>;

// The work groups along x and y.
fn blocks_along() -> vec2<u32> {
    return vec2<u32>((p.size.x + 3u) / 4u, (p.size.y + 3u) / 4u);
}

// The electric field's step, and with it the energy of the work group's 4 x 4 x 4 cells after
// the step, without the constants every cell shares.
@compute @workgroup_size(4, 4, 4)
fn electric_step(
    @builtin(global_invocation_id) id: vec3<u32>,
    @builtin(local_invocation_index) local: u32,
    @builtin(workgroup_id) block: vec3<u32>,
) {
    var mine = 0.0;
    if (id.x < p.size.x && id.y < p.size.y && id.z < p.size.z) {
        let n = at(id.x, id.y, id.z);
        var v = electric(n);
        let here = h[n].xyz;
        let walled = edge(id.x, id.y, id.z);
        if (walled) {
            if (p.size.w == 0u) {
                v = vec3<f32>(0.0);
            }
        } else {
            let back_x = h[n - 1u].xyz;
            let back_y = h[n - p.size.x].xyz;
            let back_z = h[n - p.size.x * p.size.y].xyz;
            v.x += p.curl_e.x * ((here.z - back_y.z) * p.inverse.y - (here.y - back_z.y) * p.inverse.z);
            v.y += p.curl_e.y * ((here.x - back_z.x) * p.inverse.z - (here.z - back_x.z) * p.inverse.x);
            v.z += p.curl_e.z * ((here.y - back_x.y) * p.inverse.x - (here.x - back_y.x) * p.inverse.y);
        }
        e[n] = vec4<f32>(v, 0.0);
        mine = dot(p.weight.xyz, v * v);
        // Magnetic walls end the step with no magnetic field in them.
        if (p.size.w == 0u || !walled) {
            mine += p.weight.w * dot(here, here);
        }
    }
    share[local] = mine;
    workgroupBarrier();
    if (local == 0u) {
        var sum = 0.0;
        for (var i = 0u; i < 64u; i += 1u) {
            sum += share[i];
        }
        let along = blocks_along();
        blocks[(block.z * along.y + block.y) * along.x + block.x] = sum;
    }
}

// Each probe's Ez after the step.
@compute @workgroup_size(1)
fn record(@builtin(global_invocation_id) id: vec3<u32>) {
    if (id.x >= p.marks.x) {
        return;
    }
    probe_series[clock[0] * p.marks.x + id.x] = e[probe_cells[id.x]].z;
}

// The energy of one row of work groups along x.
@compute @workgroup_size(8, 8, 1)
fn energy_rows(@builtin(global_invocation_id) id: vec3<u32>) {
    let along = blocks_along();
    if (id.x >= along.y || id.y >= (p.size.z + 3u) / 4u) {
        return;
    }
    var sum = 0.0;
    for (var i = 0u; i < along.x; i += 1u) {
        sum += blocks[(id.y * along.y + id.x) * along.x + i];
    }
    rows[id.y * along.y + id.x] = sum;
}

@compute @workgroup_size(16)
fn energy_planes(@builtin(global_invocation_id) id: vec3<u32>) {
    let along = blocks_along();
    if (id.x >= (p.size.z + 3u) / 4u) {
        return;
    }
    var sum = 0.0;
    for (var j = 0u; j < along.y; j += 1u) {
        sum += rows[id.x * along.y + j];
    }
    planes[id.x] = sum;
}

// The step's energy, and the step counted.
@compute @workgroup_size(1)
fn energy_total() {
    var sum = 0.0;
    for (var k = 0u; k < (p.size.z + 3u) / 4u; k += 1u) {
        sum += planes[k];
    }
    energy[clock[0]] = sum;
    clock[0] += 1u;
}
