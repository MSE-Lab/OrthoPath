// Native CUDA 8-wide scalar-register tiled Smith-Waterman (Gotoh affine gap).
// Self-contained (no external headers) for instant NVRTC compilation on any NVIDIA GPU (T4/L4/4090/A100/H100).

extern "C" __global__ void sw_score(
    const unsigned int num_tasks,
    const unsigned int mat_size,
    const int gap_open,
    const int gap_extend,
    const unsigned int scratch_len,
    const int* __restrict__ mat_global,
    const unsigned int* __restrict__ seqs,
    const unsigned int* __restrict__ tasks, // 6 u32 per task: off_q, len_q, off_t, len_t, flags, pad
    int* __restrict__ hits,                 // 4 i32 per hit:  score, end_q, end_t, pad
    unsigned int* __restrict__ scratch      // block-local coalesced border: ((blockIdx.x * scratch_len + j) * blockDim.x + threadIdx.x)
) {
    __shared__ int smat[576];
    const unsigned int mat_len = mat_size * mat_size;
    for (unsigned int k = threadIdx.x; k < mat_len; k += blockDim.x) {
        smat[k] = mat_global[k];
    }
    __syncthreads();

    const unsigned int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= num_tasks) return;

    const unsigned int base = tid * 6u;
    const unsigned int off_q = tasks[base + 0u];
    const unsigned int len_q = tasks[base + 1u];
    const unsigned int off_t = tasks[base + 2u];
    const unsigned int len_t = tasks[base + 3u];
    const unsigned int flags = tasks[base + 4u];

    if (len_q == 0u || len_t == 0u || len_t > scratch_len) {
        hits[tid * 4u + 0u] = 0;
        hits[tid * 4u + 1u] = 0;
        hits[tid * 4u + 2u] = 0;
        hits[tid * 4u + 3u] = 0;
        return;
    }

    const bool reverse = (flags & 1u) != 0u;
    const bool swapped = (flags & 2u) != 0u;
    const unsigned int scratch_base = blockIdx.x * scratch_len * blockDim.x + threadIdx.x;

    auto get_res = [&](unsigned int pos) -> unsigned int {
        return (seqs[pos >> 2u] >> ((pos & 3u) * 8u)) & 0xFFu;
    };
    auto load_q = [&](unsigned int idx) -> unsigned int {
        if (idx >= len_q) return 0u;
        unsigned int pos = reverse ? (off_q + len_q - 1u - idx) : (off_q + idx);
        return get_res(pos);
    };

    int best_s = 0;
    unsigned int best_i = 0u;
    unsigned int best_j = 0u;

    #define SW_STEP(hk, ek, qk, ci) do { \
        hl = hk; \
        ek = max(0, max(hl - gap_open, ek - gap_extend)); \
        fv = max(0, max(hu - gap_open, fv - gap_extend)); \
        hu = max(0, max(hd + smat[rb + qk], max(ek, fv))); \
        hk = hu; hd = hl; \
        if (hu > best_s) { best_s = hu; best_i = i0 + (ci); best_j = j + 1u; } \
    } while (0)

    for (unsigned int i0 = 0u; i0 < len_q; i0 += 8u) {
        const unsigned int tw = (len_q - i0 < 8u) ? (len_q - i0) : 8u;
        const bool has_next = (i0 + 8u) < len_q;

        const unsigned int q0 = load_q(i0 + 0u);
        const unsigned int q1 = load_q(i0 + 1u);
        const unsigned int q2 = load_q(i0 + 2u);
        const unsigned int q3 = load_q(i0 + 3u);
        const unsigned int q4 = load_q(i0 + 4u);
        const unsigned int q5 = load_q(i0 + 5u);
        const unsigned int q6 = load_q(i0 + 6u);
        const unsigned int q7 = load_q(i0 + 7u);

        int h0 = 0, h1 = 0, h2 = 0, h3 = 0, h4 = 0, h5 = 0, h6 = 0, h7 = 0;
        int e0 = 0, e1 = 0, e2 = 0, e3 = 0, e4 = 0, e5 = 0, e6 = 0, e7 = 0;
        int prev_edge_h = 0;

        for (unsigned int j = 0u; j < len_t; ++j) {
            const unsigned int t_pos = reverse ? (off_t + len_t - 1u - j) : (off_t + j);
            const unsigned int rb = get_res(t_pos) * mat_size;

            int hd = prev_edge_h;
            int hu = 0;
            int fv = 0;
            if (i0 > 0u) {
                unsigned int packed = scratch[scratch_base + j * blockDim.x];
                hu = (int)(packed & 0xFFFFu);
                fv = (int)(packed >> 16u);
            }
            prev_edge_h = hu;

            int hl;
            SW_STEP(h0, e0, q0, 1u);
            if (tw > 1u) SW_STEP(h1, e1, q1, 2u);
            if (tw > 2u) SW_STEP(h2, e2, q2, 3u);
            if (tw > 3u) SW_STEP(h3, e3, q3, 4u);
            if (tw > 4u) SW_STEP(h4, e4, q4, 5u);
            if (tw > 5u) SW_STEP(h5, e5, q5, 6u);
            if (tw > 6u) SW_STEP(h6, e6, q6, 7u);
            if (tw > 7u) SW_STEP(h7, e7, q7, 8u);

            if (has_next) {
                scratch[scratch_base + j * blockDim.x] =
                    ((unsigned int)hu) | (((unsigned int)fv) << 16u);
            }
        }
        if (best_s >= 32767) break;
    }
    #undef SW_STEP

    if (best_s >= 32767) {
        hits[tid * 4u + 0u] = -1;
        hits[tid * 4u + 1u] = 0;
        hits[tid * 4u + 2u] = 0;
    } else if (swapped) {
        hits[tid * 4u + 0u] = best_s;
        hits[tid * 4u + 1u] = (int)best_j;
        hits[tid * 4u + 2u] = (int)best_i;
    } else {
        hits[tid * 4u + 0u] = best_s;
        hits[tid * 4u + 1u] = (int)best_i;
        hits[tid * 4u + 2u] = (int)best_j;
    }
    hits[tid * 4u + 3u] = 0;
}
