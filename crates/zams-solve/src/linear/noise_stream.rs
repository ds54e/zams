//! PEX P1 two-axis bounded-RAM (`<= 8 MiB` tape) streaming noise scheduler.
//!
//! Native OSDI `.noise` in `lti.rs` ties the frequency-sweep batch count to
//! an 8 MiB tape budget, which collapses parallelism (and eventually gives
//! zero refactors) once the noise-source population outgrows that budget.
//! Round-3 fix: decouple the two axes.
//!
//! * **Axis 1 – frequency chunks**: contiguous partition into at most
//!   [`SWEEP_CHUNKS`] logical chunks. One symbolic factor is paid per
//!   chunk, `chunk_len - 1` refactors follow, and chunks run in parallel
//!   on the linear worker pool. The chunk count is frequency-driven only,
//!   so it never collapses when the source count grows.
//! * **Axis 2 – descriptor-ordered device slabs**: noise sources are
//!   partitioned into fixed-order contiguous slabs whose peak working tape
//!   is bounded by [`TAPE_BUDGET_BYTES`]. Bias-dependent device noise
//!   density is evaluated once per slab and streamed into every frequency
//!   of the chunk.
//!
//! The per-frequency accumulation order is `(slab, source-within-slab)` in
//! strict descriptor order, independent of thread count, so running with
//! 1, 2, 4, 8 or 20 workers produces bit-exact (`0 ULP`) identical outputs.
//! Pivot-free, allocator-free in the inner loop, zero `unsafe`.

/// Maximum number of logical frequency chunks per sweep.
pub const SWEEP_CHUNKS: usize = 20;

/// Peak working tape budget (bytes) a single device slab may occupy.
pub const TAPE_BUDGET_BYTES: usize = 8 * 1024 * 1024;

/// Typed failure modes of the streaming noise scheduler.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoiseStreamError {
    /// `bytes_per_source` was zero.
    InvalidBytesPerSource,
    /// `n_freqs` or `n_sources` was zero.
    InvalidDimensions,
    /// Planning arithmetic overflowed `usize`.
    PlanOverflow,
    /// A slab's `prepare_slab` closure returned the wrong length.
    SlabLengthMismatch { expected: usize, got: usize },
    /// Fail-closed: a non-finite (NaN/Inf) or negative PSD contribution
    /// was produced. `freq_idx == usize::MAX` means the fault was in the
    /// bias-eval density itself (frequency-independent).
    NonFiniteOrNegative { freq_idx: usize, source_idx: usize },
}

/// Deterministic plan describing both axes of the streaming sweep.
#[derive(Debug, Clone)]
pub struct NoiseStreamPlan {
    n_freqs: usize,
    n_sources: usize,
    bytes_per_source: usize,
    freq_chunks: Vec<(usize, usize)>,
    slab_size: usize,
    peak_tape_bytes: usize,
}

impl NoiseStreamPlan {
    /// Build a plan for `n_freqs` frequencies × `n_sources` noise sources
    /// where each source consumes at most `bytes_per_source` of working
    /// tape. Returns a typed error on zero inputs or overflow.
    pub fn build(
        n_freqs: usize,
        n_sources: usize,
        bytes_per_source: usize,
    ) -> Result<Self, NoiseStreamError> {
        if bytes_per_source == 0 {
            return Err(NoiseStreamError::InvalidBytesPerSource);
        }
        if n_freqs == 0 || n_sources == 0 {
            return Err(NoiseStreamError::InvalidDimensions);
        }

        if n_freqs > isize::MAX as usize / size_of::<f64>() {
            return Err(NoiseStreamError::PlanOverflow);
        }

        // Axis 1: contiguous frequency chunks, never collapses below
        // `min(n_freqs, SWEEP_CHUNKS)` regardless of the source count.
        let n_chunks = n_freqs.min(SWEEP_CHUNKS);
        let base = n_freqs / n_chunks;
        let rem = n_freqs % n_chunks;
        let mut freq_chunks = Vec::with_capacity(n_chunks);
        let mut cursor = 0usize;
        for c in 0..n_chunks {
            let len = base + usize::from(c < rem);
            let end = cursor
                .checked_add(len)
                .ok_or(NoiseStreamError::PlanOverflow)?;
            freq_chunks.push((cursor, end));
            cursor = end;
        }
        debug_assert_eq!(cursor, n_freqs);

        // Axis 2: descriptor-ordered device slabs. When a single source
        // exceeds the tape budget, we still process one source per slab
        // (slab_size = 1) — correctness first, with the working tape then
        // equal to exactly `bytes_per_source`.
        let slab_size = (TAPE_BUDGET_BYTES / bytes_per_source).max(1);
        let actual_slab = slab_size.min(n_sources);
        let peak_tape_bytes = actual_slab
            .checked_mul(bytes_per_source)
            .ok_or(NoiseStreamError::PlanOverflow)?;

        Ok(Self {
            n_freqs,
            n_sources,
            bytes_per_source,
            freq_chunks,
            slab_size,
            peak_tape_bytes,
        })
    }

    #[inline]
    pub fn n_freqs(&self) -> usize {
        self.n_freqs
    }
    #[inline]
    pub fn n_sources(&self) -> usize {
        self.n_sources
    }
    #[inline]
    pub fn bytes_per_source(&self) -> usize {
        self.bytes_per_source
    }
    #[inline]
    pub fn freq_chunks(&self) -> &[(usize, usize)] {
        &self.freq_chunks
    }
    #[inline]
    pub fn slab_size(&self) -> usize {
        self.slab_size
    }
    #[inline]
    pub fn peak_tape_bytes(&self) -> usize {
        self.peak_tape_bytes
    }

    /// One symbolic factor is paid per frequency chunk.
    #[inline]
    pub fn factors(&self) -> usize {
        self.freq_chunks.len()
    }

    /// Each chunk performs `chunk_len - 1` refactors after its initial factor.
    #[inline]
    pub fn refactors(&self) -> usize {
        self.n_freqs - self.freq_chunks.len()
    }

    /// Iterate descriptor-ordered device slab boundaries `(start, end)`.
    pub fn slabs(&self) -> SlabIter {
        SlabIter {
            cursor: 0,
            n: self.n_sources,
            slab: self.slab_size,
        }
    }
}

/// Iterator over descriptor-ordered device slab boundaries.
pub struct SlabIter {
    cursor: usize,
    n: usize,
    slab: usize,
}

impl Iterator for SlabIter {
    type Item = (usize, usize);
    fn next(&mut self) -> Option<Self::Item> {
        if self.cursor >= self.n {
            return None;
        }
        let start = self.cursor;
        let end = start.saturating_add(self.slab).min(self.n);
        self.cursor = end;
        Some((start, end))
    }
}

/// A single device slab's bias-dependent noise density, evaluated once and
/// then reused across every frequency in the sweep.
#[derive(Debug, Clone)]
pub struct PreparedNoiseSlab {
    /// Descriptor-order index of this slab's first source.
    pub src_start: usize,
    /// One scalar density (V²/Hz at the device port) per source.
    pub density: Vec<f64>,
}

impl PreparedNoiseSlab {
    #[inline]
    pub fn len(&self) -> usize {
        self.density.len()
    }
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.density.is_empty()
    }
}

/// Deterministic streaming PSD accumulator.
///
/// * `prepare_slab(start, end)` runs once per slab in descriptor order on
///   the calling thread and returns the bias-dependent device noise
///   density for sources `[start, end)`.
/// * `transfer(freq_idx, source_idx)` returns the (non-negative) squared
///   modulus of the small-signal transfer from source `source_idx` to the
///   probed output node at frequency index `freq_idx`.
///
/// Returns one output PSD scalar per frequency index, summed in strict
/// descriptor `(slab, source)` order so the result is bit-exact regardless
/// of `threads`. `threads` is capped to `freq_chunks().len()`.
pub fn stream_accumulate<P, T>(
    plan: &NoiseStreamPlan,
    threads: usize,
    mut prepare_slab: P,
    transfer: T,
) -> Result<Vec<f64>, NoiseStreamError>
where
    P: FnMut(usize, usize) -> Vec<f64>,
    T: Fn(usize, usize) -> f64 + Sync,
{
    // A transfer can request another sweep while this lane owns the pool.
    let threads = if threads > 1 && super::WORKERS.with(|pool| pool.try_borrow().is_err()) {
        1
    } else {
        threads
    };
    let mut out = vec![0.0; plan.n_freqs];
    // Bind disjoint frequency ranges once. Keep only the current slab live,
    // resuming each sum at its previous (already rounded) descriptor boundary.
    let mut tail = &mut out[..];
    let mut chunks: [(&mut [f64], Option<NoiseStreamError>); SWEEP_CHUNKS] = Default::default();
    let chunks = &mut chunks[..plan.freq_chunks.len()];
    for (&(lo, hi), (part, _)) in plan.freq_chunks.iter().zip(&mut *chunks) {
        *part = tail.split_off_mut(..hi - lo).unwrap();
    }
    for (start, end) in plan.slabs() {
        let density = prepare_slab(start, end);
        if density.len() != end - start {
            return Err(NoiseStreamError::SlabLengthMismatch {
                expected: end - start,
                got: density.len(),
            });
        }
        for (off, &d) in density.iter().enumerate() {
            if !d.is_finite() || d < 0.0 {
                return Err(NoiseStreamError::NonFiniteOrNegative {
                    freq_idx: usize::MAX,
                    source_idx: start + off,
                });
            }
        }
        super::parallel(chunks, threads, 1, |k, (part, failure)| {
            for (offset, acc) in part.iter_mut().enumerate() {
                let f = plan.freq_chunks[k].0 + offset;
                let mut sum = *acc;
                for (off, &d) in density.iter().enumerate() {
                    let source = start + off;
                    let h = transfer(f, source);
                    sum += d * h;
                    // Non-finite factors and products also poison this sum.
                    if h < 0.0 || !sum.is_finite() {
                        *failure = Some(NoiseStreamError::NonFiniteOrNegative {
                            freq_idx: f,
                            source_idx: source,
                        });
                        return Ok(());
                    }
                }
                *acc = sum;
            }
            Ok(())
        })
        .expect("noise errors are recorded per chunk");
        if let Some(error) = chunks.iter().find_map(|c| c.1) {
            return Err(error);
        }
    }
    Ok(out)
}
