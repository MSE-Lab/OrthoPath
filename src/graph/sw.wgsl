// Fully register-resident 8-wide tiled Smith-Waterman (Gotoh affine gap) in pure standard WGSL.
// - Explicit scalar registers (h0..h7, e0..e7, q0..q7): zero dynamic array indexing, zero stack spill.
// - Block-local coalesced scratch border keeps active working set resident in GPU L2 cache.

const WG: u32 = 64u;
const SATURATED: i32 = 32767;

struct Params {
    num_tasks: u32,
    mat_size: u32,
    gap_open: i32,
    gap_extend: i32,
    scratch_len: u32,
    _pad0: u32,
    _pad1: u32,
    _pad2: u32,
}

struct Task {
    off_q: u32,
    len_q: u32,
    off_t: u32,
    len_t: u32,
    flags: u32, // bit 0 = reverse, bit 1 = swapped
    _pad: u32,
}

struct Hit {
    score: i32,
    end_q: u32,
    end_t: u32,
    _pad: u32,
}

@group(0) @binding(0) var<uniform> params: Params;
@group(0) @binding(1) var<storage, read> mat_global: array<i32>;
@group(0) @binding(2) var<storage, read> seqs: array<u32>;
@group(0) @binding(3) var<storage, read> tasks: array<Task>;
@group(0) @binding(4) var<storage, read_write> hits: array<Hit>;
@group(0) @binding(5) var<storage, read_write> scratch: array<u32>;

var<workgroup> smat: array<i32, 576>;

fn get_res(byte_pos: u32) -> u32 {
    let word = seqs[byte_pos >> 2u];
    return (word >> ((byte_pos & 3u) * 8u)) & 0xFFu;
}

fn load_q(task_off: u32, len_q: u32, idx: u32, reverse: bool) -> u32 {
    if (idx >= len_q) {
        return 0u;
    }
    let pos = select(task_off + idx, task_off + len_q - 1u - idx, reverse);
    return get_res(pos);
}

@compute @workgroup_size(64)
fn sw_score(
    @builtin(global_invocation_id) gid: vec3<u32>,
    @builtin(local_invocation_id) lid_v: vec3<u32>,
    @builtin(workgroup_id) wg_id: vec3<u32>,
) {
    let mat_size = params.mat_size;
    let mat_len = mat_size * mat_size;
    for (var k = lid_v.x; k < mat_len; k += WG) {
        smat[k] = mat_global[k];
    }
    workgroupBarrier();

    let tid = gid.x;
    if (tid >= params.num_tasks) {
        return;
    }

    let task = tasks[tid];
    let len_q = task.len_q;
    let len_t = task.len_t;
    let scratch_len = params.scratch_len;
    if (len_q == 0u || len_t == 0u || len_t > scratch_len) {
        hits[tid] = Hit(0, 0u, 0u, 0u);
        return;
    }

    let reverse = (task.flags & 1u) != 0u;
    let swapped = (task.flags & 2u) != 0u;
    let open = params.gap_open;
    let ext = params.gap_extend;
    let scratch_base = wg_id.x * scratch_len * WG + lid_v.x;

    var best_s: i32 = 0;
    var best_i: u32 = 0u;
    var best_j: u32 = 0u;

    for (var i0 = 0u; i0 < len_q; i0 += 8u) {
        let tw = min(8u, len_q - i0);
        let has_next = (i0 + 8u) < len_q;

        // 8 query residues held in scalar registers.
        let q0 = load_q(task.off_q, len_q, i0 + 0u, reverse);
        let q1 = load_q(task.off_q, len_q, i0 + 1u, reverse);
        let q2 = load_q(task.off_q, len_q, i0 + 2u, reverse);
        let q3 = load_q(task.off_q, len_q, i0 + 3u, reverse);
        let q4 = load_q(task.off_q, len_q, i0 + 4u, reverse);
        let q5 = load_q(task.off_q, len_q, i0 + 5u, reverse);
        let q6 = load_q(task.off_q, len_q, i0 + 6u, reverse);
        let q7 = load_q(task.off_q, len_q, i0 + 7u, reverse);

        // 8 H and 8 E values held strictly in scalar hardware registers (zero stack spill).
        var h0: i32 = 0; var h1: i32 = 0; var h2: i32 = 0; var h3: i32 = 0;
        var h4: i32 = 0; var h5: i32 = 0; var h6: i32 = 0; var h7: i32 = 0;
        var e0: i32 = 0; var e1: i32 = 0; var e2: i32 = 0; var e3: i32 = 0;
        var e4: i32 = 0; var e5: i32 = 0; var e6: i32 = 0; var e7: i32 = 0;

        var prev_edge_h: i32 = 0;

        for (var j = 0u; j < len_t; j += 1u) {
            let t_pos = select(task.off_t + j, task.off_t + len_t - 1u - j, reverse);
            let rb = get_res(t_pos) * mat_size;

            var hd = prev_edge_h;
            var hu: i32 = 0;
            var fv: i32 = 0;
            if (i0 > 0u) {
                let packed = scratch[scratch_base + j * WG];
                hu = i32(packed & 0xFFFFu);
                fv = i32(packed >> 16u);
            }
            prev_edge_h = hu;

            var hl: i32;
            hl = h0; e0 = max(0, max(hl - open, e0 - ext)); fv = max(0, max(hu - open, fv - ext));
            hu = max(0, max(hd + smat[rb + q0], max(e0, fv))); h0 = hu; hd = hl;
            if (hu > best_s) { best_s = hu; best_i = i0 + 1u; best_j = j + 1u; }
            if (tw > 1u) {
                hl = h1; e1 = max(0, max(hl - open, e1 - ext)); fv = max(0, max(hu - open, fv - ext));
                hu = max(0, max(hd + smat[rb + q1], max(e1, fv))); h1 = hu; hd = hl;
                if (hu > best_s) { best_s = hu; best_i = i0 + 2u; best_j = j + 1u; }
            }
            if (tw > 2u) {
                hl = h2; e2 = max(0, max(hl - open, e2 - ext)); fv = max(0, max(hu - open, fv - ext));
                hu = max(0, max(hd + smat[rb + q2], max(e2, fv))); h2 = hu; hd = hl;
                if (hu > best_s) { best_s = hu; best_i = i0 + 3u; best_j = j + 1u; }
            }
            if (tw > 3u) {
                hl = h3; e3 = max(0, max(hl - open, e3 - ext)); fv = max(0, max(hu - open, fv - ext));
                hu = max(0, max(hd + smat[rb + q3], max(e3, fv))); h3 = hu; hd = hl;
                if (hu > best_s) { best_s = hu; best_i = i0 + 4u; best_j = j + 1u; }
            }
            if (tw > 4u) {
                hl = h4; e4 = max(0, max(hl - open, e4 - ext)); fv = max(0, max(hu - open, fv - ext));
                hu = max(0, max(hd + smat[rb + q4], max(e4, fv))); h4 = hu; hd = hl;
                if (hu > best_s) { best_s = hu; best_i = i0 + 5u; best_j = j + 1u; }
            }
            if (tw > 5u) {
                hl = h5; e5 = max(0, max(hl - open, e5 - ext)); fv = max(0, max(hu - open, fv - ext));
                hu = max(0, max(hd + smat[rb + q5], max(e5, fv))); h5 = hu; hd = hl;
                if (hu > best_s) { best_s = hu; best_i = i0 + 6u; best_j = j + 1u; }
            }
            if (tw > 6u) {
                hl = h6; e6 = max(0, max(hl - open, e6 - ext)); fv = max(0, max(hu - open, fv - ext));
                hu = max(0, max(hd + smat[rb + q6], max(e6, fv))); h6 = hu; hd = hl;
                if (hu > best_s) { best_s = hu; best_i = i0 + 7u; best_j = j + 1u; }
            }
            if (tw > 7u) {
                hl = h7; e7 = max(0, max(hl - open, e7 - ext)); fv = max(0, max(hu - open, fv - ext));
                hu = max(0, max(hd + smat[rb + q7], max(e7, fv))); h7 = hu;
                if (hu > best_s) { best_s = hu; best_i = i0 + 8u; best_j = j + 1u; }
            }

            if (has_next) {
                scratch[scratch_base + j * WG] = u32(hu) | (u32(fv) << 16u);
            }
        }
        if (best_s >= SATURATED) {
            break;
        }
    }

    if (best_s >= SATURATED) {
        hits[tid] = Hit(-1, 0u, 0u, 0u);
    } else if (swapped) {
        hits[tid] = Hit(best_s, best_j, best_i, 0u);
    } else {
        hits[tid] = Hit(best_s, best_i, best_j, 0u);
    }
}
