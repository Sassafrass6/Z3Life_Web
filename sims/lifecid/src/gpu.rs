//! GPU engine (wgpu compute; Vulkan / DX12 / Metal). A batch holds R replicas of the
//! same lattice size and model kind, each with its own parameters and random key, stepped
//! together in one dispatch per step. Per-step counts (unstable cells and populations) are
//! reduced on the GPU and read back once per block of steps.
//!
//! Kinds: `Binary` (Life-like B/S rules, step.wgsl, 1 plane, counts [unstable, alive]) and
//! `Rps2` (rps.wgsl, 4 planes A/B/C/FRESH_C, counts [unstable, A, B, C]).

use bytemuck::{Pod, Zeroable};
use std::sync::mpsc;
use wgpu::util::DeviceExt;

pub const MAX_BLOCK: u32 = 1024;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Binary,
    Rps2,
}

impl Kind {
    pub fn planes(&self) -> usize {
        match self {
            Kind::Binary => 1,
            Kind::Rps2 => 4,
        }
    }
    fn ncounts(&self) -> usize {
        match self {
            Kind::Binary => 2,
            Kind::Rps2 => 4,
        }
    }
}

/// Per-replica parameters (8 words). Binary: birth, survive, p, flags, key0, key1.
/// Rps2: wa, wb, p, flags, key0, key1 (see rps.wgsl).
#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable, Default)]
pub struct RepGpu {
    pub a: u32,
    pub b: u32,
    pub p: u32,
    pub flags: u32,
    pub key0: u32,
    pub key1: u32,
    pub pad0: u32,
    pub pad1: u32,
}

#[repr(C)]
#[derive(Clone, Copy, Pod, Zeroable)]
struct GlobalGpu {
    l: u32,
    w: u32,
    r: u32,
    words_per_rep: u32,
    nwg_x: u32,
    pad: [u32; 3],
}

pub struct Gpu {
    pub device: wgpu::Device,
    pub queue: wgpu::Queue,
    pub name: String,
    pipe_bin: wgpu::ComputePipeline,
    pipe_rps: wgpu::ComputePipeline,
    layout: wgpu::BindGroupLayout,
    align: u64,
}

impl Gpu {
    pub fn new() -> Result<Gpu, String> {
        let instance = wgpu::Instance::default();
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            ..Default::default()
        }))
        .map_err(|e| format!("no GPU adapter: {e}"))?;
        let info = adapter.get_info();
        let limits = adapter.limits();
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            label: Some("lifecid"),
            required_limits: limits.clone(),
            ..Default::default()
        }))
        .map_err(|e| format!("request_device: {e}"))?;
        let entry = |b: u32, ty: wgpu::BindingType| wgpu::BindGroupLayoutEntry {
            binding: b,
            visibility: wgpu::ShaderStages::COMPUTE,
            ty,
            count: None,
        };
        let storage = |ro: bool| wgpu::BindingType::Buffer {
            ty: wgpu::BufferBindingType::Storage { read_only: ro },
            has_dynamic_offset: false,
            min_binding_size: None,
        };
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("step"),
            entries: &[
                entry(0, storage(true)),
                entry(1, storage(false)),
                entry(2, storage(true)),
                entry(3, storage(false)),
                entry(
                    4,
                    wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Uniform,
                        has_dynamic_offset: true,
                        min_binding_size: wgpu::BufferSize::new(16),
                    },
                ),
                entry(
                    5,
                    wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Uniform,
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                ),
            ],
        });
        let pl = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("step"),
            bind_group_layouts: &[Some(&layout)],
            ..Default::default()
        });
        let mk = |src: &str, label: &str| {
            let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
                label: Some(label),
                source: wgpu::ShaderSource::Wgsl(src.into()),
            });
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some(label),
                layout: Some(&pl),
                module: &module,
                entry_point: Some("main"),
                compilation_options: Default::default(),
                cache: None,
            })
        };
        let pipe_bin = mk(include_str!("step.wgsl"), "binary");
        let pipe_rps = mk(include_str!("rps.wgsl"), "rps2");
        let align = limits.min_uniform_buffer_offset_alignment.max(16) as u64;
        Ok(Gpu {
            device,
            queue,
            name: format!("{} ({:?})", info.name, info.backend),
            pipe_bin,
            pipe_rps,
            layout,
            align,
        })
    }

    pub fn max_buffer_bytes(&self) -> u64 {
        let l = self.device.limits();
        (l.max_storage_buffer_binding_size as u64).min(l.max_buffer_size)
    }
}

pub struct GpuBatch<'a> {
    gpu: &'a Gpu,
    pub kind: Kind,
    pub l: usize,
    pub r: usize,
    wpr: usize, // u32 words per replica and plane
    reps: Vec<RepGpu>,
    rep_buf: wgpu::Buffer,
    state: [wgpu::Buffer; 2],
    counts: wgpu::Buffer,
    counts_read: wgpu::Buffer,
    params: wgpu::Buffer,
    bind: [wgpu::BindGroup; 2],
    cur: usize,
    pub t: u32,
    nwg: (u32, u32),
    dirty_reps: bool,
}

fn read_buffer(gpu: &Gpu, buf: &wgpu::Buffer, bytes: u64) -> Vec<u32> {
    let slice = buf.slice(0..bytes);
    let (tx, rx) = mpsc::channel();
    slice.map_async(wgpu::MapMode::Read, move |r| {
        let _ = tx.send(r);
    });
    gpu.device.poll(wgpu::PollType::wait_indefinitely()).expect("poll");
    rx.recv().unwrap().expect("map");
    let v = bytemuck::cast_slice::<u8, u32>(&slice.get_mapped_range().expect("mapped range")).to_vec();
    buf.unmap();
    v
}

impl<'a> GpuBatch<'a> {
    pub fn words_per_rep_ok(l: usize) -> bool {
        l % 32 == 0 && (l * l / 32) % 256 == 0
    }

    /// `words`: concatenated initial states (each l*l/32 * planes u32, planes interleaved per word).
    pub fn new(gpu: &'a Gpu, l: usize, kind: Kind, reps: Vec<RepGpu>, words: Vec<u32>) -> GpuBatch<'a> {
        assert!(Self::words_per_rep_ok(l), "GPU engine needs L multiple of 128");
        let r = reps.len();
        let wpr = l * l / 32;
        assert_eq!(words.len(), r * wpr * kind.planes());
        let dev = &gpu.device;
        let usage = wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST;
        let s0 = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("state0"),
            contents: bytemuck::cast_slice(&words),
            usage,
        });
        let s1 = dev.create_buffer(&wgpu::BufferDescriptor {
            label: Some("state1"),
            size: (words.len() * 4) as u64,
            usage,
            mapped_at_creation: false,
        });
        let rep_buf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("reps"),
            contents: bytemuck::cast_slice(&reps),
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_DST,
        });
        let counts_bytes = (MAX_BLOCK as usize * r * kind.ncounts() * 4) as u64;
        let counts = dev.create_buffer(&wgpu::BufferDescriptor {
            label: Some("counts"),
            size: counts_bytes,
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let counts_read = dev.create_buffer(&wgpu::BufferDescriptor {
            label: Some("counts_read"),
            size: counts_bytes,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let params = dev.create_buffer(&wgpu::BufferDescriptor {
            label: Some("params"),
            size: MAX_BLOCK as u64 * gpu.align,
            usage: wgpu::BufferUsages::UNIFORM | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let total_wg = ((r * wpr) / 256) as u32;
        let nwg_x = total_wg.min(32768);
        let nwg_y = total_wg.div_ceil(nwg_x);
        let global = GlobalGpu { l: l as u32, w: (l / 32) as u32, r: r as u32, words_per_rep: wpr as u32, nwg_x, pad: [0; 3] };
        let gbuf = dev.create_buffer_init(&wgpu::util::BufferInitDescriptor {
            label: Some("global"),
            contents: bytemuck::bytes_of(&global),
            usage: wgpu::BufferUsages::UNIFORM,
        });
        let mk = |a: &wgpu::Buffer, b: &wgpu::Buffer| {
            dev.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("step"),
                layout: &gpu.layout,
                entries: &[
                    wgpu::BindGroupEntry { binding: 0, resource: a.as_entire_binding() },
                    wgpu::BindGroupEntry { binding: 1, resource: b.as_entire_binding() },
                    wgpu::BindGroupEntry { binding: 2, resource: rep_buf.as_entire_binding() },
                    wgpu::BindGroupEntry { binding: 3, resource: counts.as_entire_binding() },
                    wgpu::BindGroupEntry {
                        binding: 4,
                        resource: wgpu::BindingResource::Buffer(wgpu::BufferBinding {
                            buffer: &params,
                            offset: 0,
                            size: wgpu::BufferSize::new(16),
                        }),
                    },
                    wgpu::BindGroupEntry { binding: 5, resource: gbuf.as_entire_binding() },
                ],
            })
        };
        let bind = [mk(&s0, &s1), mk(&s1, &s0)];
        GpuBatch {
            gpu,
            kind,
            l,
            r,
            wpr,
            reps,
            rep_buf,
            state: [s0, s1],
            counts,
            counts_read,
            params,
            bind,
            cur: 0,
            t: 0,
            nwg: (nwg_x, nwg_y),
            dirty_reps: false,
        }
    }

    /// v2: change replica i's birth-weight thresholds from the next step on.
    pub fn set_rps2_weights(&mut self, i: usize, wa: (u32, bool), wb: (u32, bool)) {
        let r = &mut self.reps[i];
        r.a = wa.0;
        r.b = wb.0;
        r.flags = (r.flags & !(4 | 8)) | (wa.1 as u32) << 2 | (wb.1 as u32) << 3;
        self.dirty_reps = true;
    }

    /// Stop updating replica `i` (it keeps its state; its unstable count reads 0).
    pub fn set_done(&mut self, i: usize) {
        if self.reps[i].flags & 2 == 0 {
            self.reps[i].flags |= 2;
            self.dirty_reps = true;
        }
    }

    /// Advance all replicas by k steps. Returns counts[j][i] of replica i in the state
    /// before step j of the block (x^{t+j}): [unstable, alive, 0, 0] or [unstable, A, B, C].
    pub fn step_block(&mut self, k: u32) -> Vec<Vec<[u64; 4]>> {
        assert!(k >= 1 && k <= MAX_BLOCK);
        let gpu = self.gpu;
        let nc = self.kind.ncounts();
        if self.dirty_reps {
            gpu.queue.write_buffer(&self.rep_buf, 0, bytemuck::cast_slice(&self.reps));
            self.dirty_reps = false;
        }
        let mut p = vec![0u8; (k as u64 * gpu.align) as usize];
        for j in 0..k {
            let o = (j as u64 * gpu.align) as usize;
            p[o..o + 4].copy_from_slice(&(self.t + j).to_le_bytes());
            p[o + 4..o + 8].copy_from_slice(&j.to_le_bytes());
        }
        gpu.queue.write_buffer(&self.params, 0, &p);
        let cbytes = (k as usize * self.r * nc * 4) as u64;
        // Split the block into short submissions: Windows resets the GPU (TDR, nvlddmkm event
        // 153) when one submission runs for seconds. ~2e9 cell-updates is ~0.1 s on an RTX 3060.
        let cells = (self.r * self.l * self.l) as u64 * if self.kind == Kind::Rps2 { 3 } else { 1 };
        let chunk = ((2_000_000_000u64 / cells.max(1)) as u32).clamp(1, k);
        let mut j0 = 0u32;
        while j0 < k {
            let j1 = (j0 + chunk).min(k);
            let mut enc = gpu.device.create_command_encoder(&Default::default());
            if j0 == 0 {
                enc.clear_buffer(&self.counts, 0, Some(cbytes));
            }
            {
                let mut pass = enc.begin_compute_pass(&Default::default());
                pass.set_pipeline(match self.kind {
                    Kind::Binary => &gpu.pipe_bin,
                    Kind::Rps2 => &gpu.pipe_rps,
                });
                for j in j0..j1 {
                    pass.set_bind_group(0, &self.bind[self.cur], &[(j as u64 * gpu.align) as u32]);
                    pass.dispatch_workgroups(self.nwg.0, self.nwg.1, 1);
                    self.cur ^= 1;
                }
            }
            if j1 == k {
                enc.copy_buffer_to_buffer(&self.counts, 0, &self.counts_read, 0, Some(cbytes));
            }
            gpu.queue.submit([enc.finish()]);
            if j1 < k {
                // keep the queue shallow so a single long-running packet never builds up
                gpu.device.poll(wgpu::PollType::wait_indefinitely()).expect("poll");
            }
            j0 = j1;
        }
        let raw = read_buffer(gpu, &self.counts_read, cbytes);
        self.t += k;
        (0..k as usize)
            .map(|j| {
                (0..self.r)
                    .map(|i| {
                        let o = (j * self.r + i) * nc;
                        let mut c = [0u64; 4];
                        for q in 0..nc {
                            c[q] = raw[o + q] as u64;
                        }
                        c
                    })
                    .collect()
            })
            .collect()
    }

    /// Raw u32 words of replica i's current state.
    pub fn read(&self, i: usize) -> Vec<u32> {
        let gpu = self.gpu;
        let bytes = (self.wpr * self.kind.planes() * 4) as u64;
        let staging = gpu.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("snap"),
            size: bytes,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let mut enc = gpu.device.create_command_encoder(&Default::default());
        enc.copy_buffer_to_buffer(&self.state[self.cur], i as u64 * bytes, &staging, 0, Some(bytes));
        gpu.queue.submit([enc.finish()]);
        read_buffer(gpu, &staging, bytes)
    }
}
