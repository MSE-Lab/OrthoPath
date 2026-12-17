//! Optional cross-platform GPU Smith-Waterman backend powered by `wgpu`.
//!
//! Uploads the encoded proteome sequences once, sorts candidate pairs by length to eliminate
//! warp divergence, and evaluates both forward and reverse Gotoh SW passes on the GPU.

use bytemuck::{Pod, Zeroable};
use libparasail_sys::parasail_matrix_lookup;

use crate::types::ProteomeSet;

/// Maximum sequence length handled on the GPU; longer pairs fall back to CPU Parasail.
pub(crate) const MAX_GPU_LEN: usize = 8192;
pub(crate) const BATCH_SIZE: usize = 16_384;
const WORKGROUP_SIZE: u32 = 64;
/// 64 MiB scratch pool: full 16,384-task batches up to len_t=1024, scaling smoothly up to MAX_GPU_LEN.
const WGPU_SCRATCH_WORDS: usize = BATCH_SIZE * 1024;
/// Cap per-dispatch DP cells (~4B) so long-sequence batches report progress every few hundred ms
/// while keeping full 16,384-task dispatches for typical short/medium proteins.
const WGPU_MAX_CHUNK_CELLS: u64 = 4_000_000_000;

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct GpuParams {
    num_tasks: u32,
    mat_size: u32,
    gap_open: i32,
    gap_extend: i32,
    scratch_len: u32,
    _pad: [u32; 3],
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct GpuTask {
    off_q: u32,
    len_q: u32,
    off_t: u32,
    len_t: u32,
    flags: u32,
    _pad: u32,
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct GpuHit {
    score: i32,
    end_q: u32,
    end_t: u32,
    _pad: u32,
}

/// One forward or reverse Smith-Waterman request referencing proteins in the uploaded `ProteomeSet`.
#[derive(Clone, Copy)]
pub(crate) struct SwRequest {
    pub u: u32,
    pub v: u32,
    pub len_u: u32,
    pub len_v: u32,
    pub weight: u64,
    pub reverse: bool,
}

/// GPU-computed score and 1-based exclusive endpoints (`score < 0` signals 16-bit saturation).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct SwHit {
    pub score: i32,
    pub end_u: usize,
    pub end_v: usize,
}

pub(crate) enum GpuSwContext {
    #[cfg(target_os = "linux")]
    Cuda(Box<crate::graph::cuda_sw::CudaSwContext>),
    Wgpu(Box<WgpuSwContext>),
}

impl GpuSwContext {
    /// Auto-select the best real GPU backend:
    /// 1. On Linux: native NVIDIA CUDA via dynamic `libcuda.so` + NVRTC (zero config on Colab/HPC).
    /// 2. All platforms: `wgpu` (Apple Metal, Windows DX12/Vulkan, Linux AMD/Intel/NVIDIA Vulkan).
    ///
    /// Returns `None` if no real hardware GPU is available (CPU software emulators are rejected).
    pub(crate) fn try_new(proteomes: &ProteomeSet) -> Option<Self> {
        #[cfg(target_os = "linux")]
        if let Some(cuda) = crate::graph::cuda_sw::CudaSwContext::try_new(proteomes) {
            return Some(Self::Cuda(Box::new(cuda)));
        }
        WgpuSwContext::try_new(proteomes).map(|w| Self::Wgpu(Box::new(w)))
    }

    pub(crate) fn adapter_name(&self) -> &str {
        match self {
            #[cfg(target_os = "linux")]
            Self::Cuda(c) => c.adapter_name(),
            Self::Wgpu(w) => w.adapter_name(),
        }
    }

    pub(crate) fn preferred_batch_size(&self) -> usize {
        match self {
            #[cfg(target_os = "linux")]
            Self::Cuda(_) => crate::graph::cuda_sw::CUDA_BATCH_SIZE,
            Self::Wgpu(_) => BATCH_SIZE,
        }
    }

    pub(crate) fn score_batch(
        &self,
        reqs: &[SwRequest],
        gap_open: i32,
        gap_extend: i32,
        progress: Option<&indicatif::ProgressBar>,
    ) -> Vec<SwHit> {
        match self {
            #[cfg(target_os = "linux")]
            Self::Cuda(c) => c.score_batch(reqs, gap_open, gap_extend, progress),
            Self::Wgpu(w) => w.score_batch(reqs, gap_open, gap_extend, progress),
        }
    }
}

pub(crate) struct WgpuSwContext {
    adapter_name: String,
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    bind_group_layout: wgpu::BindGroupLayout,
    mat_buf: wgpu::Buffer,
    seq_buf: wgpu::Buffer,
    scratch_buf: wgpu::Buffer,
    mat_size: u32,
    seq_offsets: Vec<u32>,
}

impl WgpuSwContext {
    /// Initialize `wgpu` and upload the Parasail BLOSUM62 matrix and encoded proteome sequences once.
    /// Returns `None` if no compatible GPU adapter is available or the proteome exceeds 4 GiB.
    pub(crate) fn try_new(proteomes: &ProteomeSet) -> Option<Self> {
        let (mat_size, mapper, matrix) = load_parasail_blosum62()?;
        let (seq_offsets, packed_seqs) = pack_proteomes(proteomes, &mapper)?;

        let instance = wgpu::Instance::new(&wgpu::InstanceDescriptor::default());
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            compatible_surface: None,
            force_fallback_adapter: false,
        }))?;
        let info = adapter.get_info();
        if info.device_type == wgpu::DeviceType::Cpu {
            return None;
        }
        let adapter_name = format!("{} ({:?})", info.name, info.backend);

        let scratch_bytes = (WGPU_SCRATCH_WORDS * 4) as u64;
        let max_buf = (packed_seqs.len() * 4).max(scratch_bytes as usize) as u64;
        let mut limits = wgpu::Limits::default();
        let adapter_limits = adapter.limits();
        limits.max_storage_buffer_binding_size = adapter_limits
            .max_storage_buffer_binding_size
            .min(max_buf.max(128 * 1024 * 1024) as u32);
        limits.max_buffer_size = adapter_limits
            .max_buffer_size
            .min(max_buf.max(256 * 1024 * 1024));
        if (packed_seqs.len() * 4) as u64 > limits.max_storage_buffer_binding_size as u64
            || scratch_bytes > limits.max_storage_buffer_binding_size as u64
        {
            return None;
        }

        let (device, queue) = pollster::block_on(adapter.request_device(
            &wgpu::DeviceDescriptor {
                label: Some("orthopath-gpu-sw"),
                required_features: wgpu::Features::empty(),
                required_limits: limits,
                memory_hints: wgpu::MemoryHints::Performance,
            },
            None,
        ))
        .ok()?;

        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("sw.wgsl"),
            source: wgpu::ShaderSource::Wgsl(include_str!("sw.wgsl").into()),
        });
        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("sw_score"),
            layout: None,
            module: &shader,
            entry_point: Some("sw_score"),
            compilation_options: Default::default(),
            cache: None,
        });
        let bind_group_layout = pipeline.get_bind_group_layout(0);

        use wgpu::util::DeviceExt;
        let mat_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("blosum62"),
            contents: bytemuck::cast_slice(&matrix),
            usage: wgpu::BufferUsages::STORAGE,
        });
        let seq_buf = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("proteome_seqs"),
            contents: bytemuck::cast_slice(&packed_seqs),
            usage: wgpu::BufferUsages::STORAGE,
        });
        let scratch_buf = device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("sw_scratch"),
            size: scratch_bytes,
            usage: wgpu::BufferUsages::STORAGE,
            mapped_at_creation: false,
        });

        Some(Self {
            adapter_name,
            device,
            queue,
            pipeline,
            bind_group_layout,
            mat_buf,
            seq_buf,
            scratch_buf,
            mat_size,
            seq_offsets,
        })
    }

    pub(crate) fn adapter_name(&self) -> &str {
        &self.adapter_name
    }

    /// Score a slice of SW requests in length-sorted GPU batches.
    /// Every request must satisfy `max(len_u, len_v) <= MAX_GPU_LEN`.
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

        let mut tasks = Vec::with_capacity(BATCH_SIZE.min(reqs.len()));
        let mut start = 0usize;
        while start < order.len() {
            let (count, max_t) = next_chunk_len(
                reqs,
                &order[start..],
                BATCH_SIZE,
                WORKGROUP_SIZE as usize,
                WGPU_SCRATCH_WORDS,
                WGPU_MAX_CHUNK_CELLS,
            );
            let chunk = &order[start..start + count];
            start += count;

            tasks.clear();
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
                tasks.push(GpuTask {
                    off_q,
                    len_q,
                    off_t,
                    len_t,
                    flags,
                    _pad: 0,
                });
            }

            let hits = self.dispatch_chunk(&tasks, gap_open, gap_extend, max_t as u32);
            for (&idx, h) in chunk.iter().zip(&hits) {
                out[idx] = SwHit {
                    score: h.score,
                    end_u: h.end_q as usize,
                    end_v: h.end_t as usize,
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

    fn dispatch_chunk(
        &self,
        tasks: &[GpuTask],
        gap_open: i32,
        gap_extend: i32,
        scratch_len: u32,
    ) -> Vec<GpuHit> {
        use wgpu::util::DeviceExt;
        let params = GpuParams {
            num_tasks: tasks.len() as u32,
            mat_size: self.mat_size,
            gap_open,
            gap_extend,
            scratch_len,
            _pad: [0; 3],
        };
        let params_buf = self
            .device
            .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("sw_params"),
                contents: bytemuck::bytes_of(&params),
                usage: wgpu::BufferUsages::UNIFORM,
            });
        let task_buf = self
            .device
            .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("sw_tasks"),
                contents: bytemuck::cast_slice(tasks),
                usage: wgpu::BufferUsages::STORAGE,
            });
        let hit_bytes = (tasks.len() * std::mem::size_of::<GpuHit>()) as u64;
        let hit_buf = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("sw_hits"),
            size: hit_bytes,
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            mapped_at_creation: false,
        });
        let read_buf = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("sw_readback"),
            size: hit_bytes,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });

        let bind_group = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("sw_bg"),
            layout: &self.bind_group_layout,
            entries: &[
                wgpu::BindGroupEntry {
                    binding: 0,
                    resource: params_buf.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 1,
                    resource: self.mat_buf.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 2,
                    resource: self.seq_buf.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 3,
                    resource: task_buf.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 4,
                    resource: hit_buf.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 5,
                    resource: self.scratch_buf.as_entire_binding(),
                },
            ],
        });

        let mut encoder = self
            .device
            .create_command_encoder(&wgpu::CommandEncoderDescriptor {
                label: Some("sw_enc"),
            });
        {
            let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
                label: Some("sw_pass"),
                timestamp_writes: None,
            });
            pass.set_pipeline(&self.pipeline);
            pass.set_bind_group(0, &bind_group, &[]);
            let groups = (tasks.len() as u32).div_ceil(WORKGROUP_SIZE);
            pass.dispatch_workgroups(groups, 1, 1);
        }
        encoder.copy_buffer_to_buffer(&hit_buf, 0, &read_buf, 0, hit_bytes);
        self.queue.submit(Some(encoder.finish()));

        let slice = read_buf.slice(..);
        let (tx, rx) = std::sync::mpsc::channel();
        slice.map_async(wgpu::MapMode::Read, move |res| {
            let _ = tx.send(res);
        });
        self.device.poll(wgpu::Maintain::Wait);
        rx.recv()
            .ok()
            .and_then(|r| r.ok())
            .expect("GPU readback failed");

        let mapped = slice.get_mapped_range();
        let hits: Vec<GpuHit> = bytemuck::cast_slice(&mapped).to_vec();
        drop(mapped);
        read_buf.unmap();
        hits
    }
}

/// Choose the largest prefix of `order` whose block-local scratch footprint
/// (`blocks * max_len_t * wg_size`) fits within `scratch_words` and whose total DP cell count
/// stays within `max_cells` (always admitting at least one request).
pub(crate) fn next_chunk_len(
    reqs: &[SwRequest],
    order: &[usize],
    max_batch: usize,
    wg_size: usize,
    scratch_words: usize,
    max_cells: u64,
) -> (usize, usize) {
    let limit = order.len().min(max_batch);
    let mut count = 0usize;
    let mut max_t = 1usize;
    let mut cells = 0u64;
    while count < limit {
        let r = reqs[order[count]];
        let cand_t = max_t.max(r.len_u.max(r.len_v) as usize);
        let cand_n = count + 1;
        let blocks = cand_n.div_ceil(wg_size);
        let cand_cells = cells.saturating_add(u64::from(r.len_u) * u64::from(r.len_v));
        if blocks * cand_t * wg_size > scratch_words || (count > 0 && cand_cells > max_cells) {
            break;
        }
        max_t = cand_t;
        count = cand_n;
        cells = cand_cells;
    }
    debug_assert!(count > 0, "single request exceeded GPU scratch capacity");
    (count, max_t)
}

/// Extract Parasail's exact built-in BLOSUM62 matrix and 256-entry ASCII mapper so GPU scores
/// match Parasail bit-for-bit across all standard and ambiguous amino acid letters.
pub(crate) fn load_parasail_blosum62() -> Option<(u32, [u8; 256], Vec<i32>)> {
    unsafe {
        let ptr = parasail_matrix_lookup(c"blosum62".as_ptr());
        if ptr.is_null() {
            return None;
        }
        let m = &*ptr;
        let size = usize::try_from(m.size).ok()?;
        if size == 0 || size > 25 {
            return None;
        }
        let mut mapper = [0u8; 256];
        let src_map = std::slice::from_raw_parts(m.mapper, 256);
        for (dst, &src) in mapper.iter_mut().zip(src_map) {
            *dst = (src as usize).min(size - 1) as u8;
        }
        let mat = std::slice::from_raw_parts(m.matrix, size * size).to_vec();
        Some((size as u32, mapper, mat))
    }
}

/// Encode all proteome sequences using Parasail's mapper and pack 4 bytes per `u32`.
pub(crate) fn pack_proteomes(
    proteomes: &ProteomeSet,
    mapper: &[u8; 256],
) -> Option<(Vec<u32>, Vec<u32>)> {
    let n = proteomes.num_proteins();
    let total_bytes: usize = (0..n).map(|i| proteomes.seq(i as u32).len()).sum();
    u32::try_from(total_bytes).ok()?;

    let mut offsets = Vec::with_capacity(n);
    let mut bytes = Vec::with_capacity(total_bytes.div_ceil(4) * 4);
    for i in 0..n {
        offsets.push(bytes.len() as u32);
        for &b in proteomes.seq(i as u32) {
            bytes.push(mapper[b as usize]);
        }
    }
    while !bytes.len().is_multiple_of(4) {
        bytes.push(0);
    }
    let (chunks, _) = bytes.as_chunks::<4>();
    let words: Vec<u32> = chunks.iter().map(|&c| u32::from_le_bytes(c)).collect();
    Some((offsets, words))
}
