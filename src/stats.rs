use serde::Serialize;

#[derive(Debug, Clone, Default, Serialize)]
pub struct RunStats {
    pub num_species: usize,
    pub num_proteins: usize,
    pub num_aligned_edges: usize,
    pub num_components: usize,
    pub num_paths: usize,
    pub num_orthogroups: usize,
    pub num_pairs: usize,
    pub load_secs: f64,
    pub graph_secs: f64,
    pub solve_secs: f64,
    pub write_secs: f64,
    pub total_secs: f64,
    pub peak_rss_mb: f64,
}

/// Best-effort process peak resident set size in MiB (64-bit macOS & Linux).
pub fn peak_rss_mb() -> f64 {
    #[cfg(all(unix, target_pointer_width = "64"))]
    {
        #[repr(C)]
        struct RUsage {
            ru_utime: [i64; 2],
            ru_stime: [i64; 2],
            ru_maxrss: i64,
            _rest: [i64; 13],
        }
        unsafe extern "C" {
            fn getrusage(who: i32, usage: *mut RUsage) -> i32;
        }
        let mut usage = std::mem::MaybeUninit::<RUsage>::zeroed();
        // SAFETY: `RUSAGE_SELF == 0` on Linux and macOS, and `RUsage` matches the 64-bit POSIX
        // `struct rusage` layout (`struct timeval` = 2×i64 followed by 14×c_long).
        let rc = unsafe { getrusage(0, usage.as_mut_ptr()) };
        if rc == 0 {
            let maxrss = unsafe { usage.assume_init().ru_maxrss } as f64;
            #[cfg(target_os = "macos")]
            {
                return maxrss / (1024.0 * 1024.0);
            }
            #[cfg(not(target_os = "macos"))]
            {
                return maxrss / 1024.0;
            }
        }
    }
    0.0
}
