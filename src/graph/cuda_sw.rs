//! Zero-config Linux NVIDIA CUDA backend (dynamically loads `libcuda.so` + `libnvrtc.so` at runtime).
//! Automatically targets the host GPU's native compute capability and reuses pre-allocated device buffers.

use std::sync::{Arc, Mutex};

use cudarc::driver::{
    CudaContext, CudaFunction, CudaSlice, CudaStream, LaunchConfig, PushKernelArg,
};
use cudarc::nvrtc::CompileOptions;

use crate::graph::gpu_sw::{
    SwHit, SwRequest, load_parasail_blosum62, next_chunk_len, pack_proteomes,
};
use crate::types::ProteomeSet;

pub(crate) const CUDA_BATCH_SIZE: usize = 65_536;
const BLOCK_SIZE: u32 = 128;
/// 256 MiB scratch pool: holds full 65,536-task batches up to len_t=1024 and scales batch size
/// smoothly up to MAX_GPU_LEN (8192) with block-local L2-friendly indexing.
const CUDA_SCRATCH_WORDS: usize = CUDA_BATCH_SIZE * 1024;
/// Cap per-dispatch DP cells (~64B) so full 65,536-task batches stay intact up to ~1000x1000 aa
/// while splitting multi-thousand-aa batches into responsive sub-second launches.
const CUDA_MAX_CHUNK_CELLS: u64 = 64_000_000_000;

struct ReusableBuffers {
    d_tasks: CudaSlice<u32>,
    d_hits: CudaSlice<i32>,
}

pub(crate) struct CudaSwContext {
    adapter_name: String,
    _ctx: Arc<CudaContext>,
    stream: Arc<CudaStream>,
    func: CudaFunction,
    d_mat: CudaSlice<i32>,
    d_seqs: CudaSlice<u32>,
    d_scratch: CudaSlice<u32>,
    bufs: Mutex<ReusableBuffers>,
    mat_size: u32,
    seq_offsets: Vec<u32>,
}

impl CudaSwContext {
    /// Dynamically probe `libcuda.so` and compile `sw.cu` for the device's native compute capability.
    /// Returns `None` cleanly on machines without an NVIDIA driver or NVRTC.
    pub(crate) fn try_new(proteomes: &ProteomeSet) -> Option<Self> {
        let (mat_size, mapper, matrix) = load_parasail_blosum62()?;
        let (seq_offsets, packed_seqs) = pack_proteomes(proteomes, &mapper)?;

        let ctx = CudaContext::new(0).ok()?;
        let name = ctx.name().unwrap_or_else(|_| "NVIDIA GPU".into());
        let opts = match ctx.compute_capability() {
            Ok((maj, min)) => CompileOptions {
                arch: Some(Box::leak(format!("compute_{maj}{min}").into_boxed_str())),
                ..Default::default()
            },
            Err(_) => CompileOptions::default(),
        };
        let ptx = cudarc::nvrtc::compile_ptx_with_opts(include_str!("sw.cu"), opts)
            .or_else(|_| cudarc::nvrtc::compile_ptx(include_str!("sw.cu")))
            .ok()?;
        let module = ctx.load_module(ptx).ok()?;
        let func = module.load_function("sw_score").ok()?;

        let stream = ctx.default_stream();
        let d_mat = stream.clone_htod(&matrix).ok()?;
        let d_seqs = stream.clone_htod(&packed_seqs).ok()?;
        let d_scratch = stream.alloc_zeros::<u32>(CUDA_SCRATCH_WORDS).ok()?;
        let d_tasks = stream.alloc_zeros::<u32>(CUDA_BATCH_SIZE * 6).ok()?;
        let d_hits = stream.alloc_zeros::<i32>(CUDA_BATCH_SIZE * 4).ok()?;

        Some(Self {
            adapter_name: format!("{name} (CUDA)"),
            _ctx: ctx,
            stream,
            func,
            d_mat,
            d_seqs,
            d_scratch,
            bufs: Mutex::new(ReusableBuffers { d_tasks, d_hits }),
            mat_size,
            seq_offsets,
        })
    }

    pub(crate) fn adapter_name(&self) -> &str {
        &self.adapter_name
    }

    pub(crate) fn score_batch(
        &self,
        reqs: &[SwRequest],
        gap_open: i32,
        gap_extend: i32,
        progress: Option<&indicatif::ProgressBar>,
    ) -> Vec<SwHit> {
        if reqs.is_empty() {
            return Vec::new();
        }
        // Requests arrive bucketed by max_len from the caller; sorting by (min_len, max_len)
        // gives 2D warp coherence (uniform outer strip count AND tight inner len_t).
        let mut order: Vec<usize> = (0..reqs.len()).collect();
        order.sort_unstable_by_key(|&idx| {
            let r = reqs[idx];
            (r.len_u.min(r.len_v), r.len_u.max(r.len_v))
        });

        let mut out = vec![
            SwHit {
                score: 0,
                end_u: 0,
                end_v: 0,
            };
            reqs.len()
        ];

        let mut bufs_guard = self.bufs.lock().unwrap();
        let bufs = &mut *bufs_guard;
        let mut task_words = Vec::<u32>::with_capacity(CUDA_BATCH_SIZE.min(reqs.len()) * 6);
        let mut host_hits = vec![0i32; CUDA_BATCH_SIZE.min(reqs.len()) * 4];

        let mut start = 0usize;
        while start < order.len() {
            let (count, max_t) = next_chunk_len(
                reqs,
                &order[start..],
                CUDA_BATCH_SIZE,
                BLOCK_SIZE as usize,
                CUDA_SCRATCH_WORDS,
                CUDA_MAX_CHUNK_CELLS,
            );
            let chunk = &order[start..start + count];
            start += count;

            task_words.clear();
            for &idx in chunk {
                let r = reqs[idx];
                let off_u = self.seq_offsets[r.u as usize];
                let off_v = self.seq_offsets[r.v as usize];
                let swapped = r.len_u > r.len_v;
                let (off_q, len_q, off_t, len_t) = if swapped {
                    (off_v, r.len_v, off_u, r.len_u)
                } else {
                    (off_u, r.len_u, off_v, r.len_v)
                };
                let flags = u32::from(r.reverse) | (u32::from(swapped) << 1);
                task_words.extend_from_slice(&[off_q, len_q, off_t, len_t, flags, 0]);
            }

            let n = chunk.len() as u32;
            let scratch_len = max_t as u32;
            self.stream
                .memcpy_htod(
                    &task_words,
                    &mut bufs.d_tasks.slice_mut(0..task_words.len()),
                )
                .expect("CUDA task upload failed");
            let mut hit_view = bufs.d_hits.slice_mut(0..chunk.len() * 4);

            let cfg = LaunchConfig {
                grid_dim: (n.div_ceil(BLOCK_SIZE), 1, 1),
                block_dim: (BLOCK_SIZE, 1, 1),
                shared_mem_bytes: 0,
            };
            let mut builder = self.stream.launch_builder(&self.func);
            builder.arg(&n);
            builder.arg(&self.mat_size);
            builder.arg(&gap_open);
            builder.arg(&gap_extend);
            builder.arg(&scratch_len);
            builder.arg(&self.d_mat);
            builder.arg(&self.d_seqs);
            builder.arg(&bufs.d_tasks);
            builder.arg(&mut hit_view);
            builder.arg(&self.d_scratch);
            // SAFETY: `next_chunk_len` guarantees `grid_dim.0 * scratch_len * BLOCK_SIZE <= CUDA_SCRATCH_WORDS`.
            unsafe {
                builder.launch(cfg).expect("CUDA kernel launch failed");
            }
            self.stream
                .memcpy_dtoh(&hit_view, &mut host_hits[..chunk.len() * 4])
                .expect("CUDA hit readback failed");

            for (k, &idx) in chunk.iter().enumerate() {
                let b = k * 4;
                out[idx] = SwHit {
                    score: host_hits[b],
                    end_u: host_hits[b + 1].max(0) as usize,
                    end_v: host_hits[b + 2].max(0) as usize,
                };
            }
            if let Some(pb) = progress {
                let done: u64 = chunk.iter().map(|&idx| reqs[idx].weight).sum();
                if done > 0 {
                    pb.inc(done);
                }
            }
        }
        out
    }
}
