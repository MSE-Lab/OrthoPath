pub mod align;
#[cfg(all(feature = "gpu", target_os = "linux"))]
pub(crate) mod cuda_sw;
#[cfg(feature = "gpu")]
pub(crate) mod gpu_sw;
pub mod kmer;
pub mod normalize;

use crate::types::{ComponentGraph, SpeciesDistanceMatrix};

pub(crate) struct Graph {
    pub components: Vec<ComponentGraph>,
    pub distances: SpeciesDistanceMatrix,
    pub num_edges: usize,
}
