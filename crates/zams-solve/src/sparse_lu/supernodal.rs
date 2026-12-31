//! Supernodal LU using the caller's persistent worker pool.
pub use supernodal::{nested_dissection_order, SupernodalOrder, SupernodalStats};
use zams_lin::sparse_lu::supernodal;
pub type SupernodalLu = supernodal::SupernodalLu<Workers>;

#[doc(hidden)]
#[derive(Debug)]
pub struct Workers;

impl supernodal::ChunkExecutor for Workers {
    fn parallel_chunks(
        values: &mut [f64],
        size: usize,
        workers: usize,
        op: impl Fn(usize, &mut [f64]) + Sync,
    ) -> crate::Result<()> {
        crate::linear::parallel_chunks(values, size, workers, op)
    }
}
