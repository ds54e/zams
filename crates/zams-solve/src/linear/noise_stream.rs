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
//!   via [`std::thread::scope`]. The chunk count is frequency-driven only,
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

use std::thread;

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
    // Phase 1: sequentially realise every slab in descriptor order. Bias
    // evaluation is the expensive once-per-slab step; keeping it on the
    // caller thread removes any ambiguity about evaluation order.
    let mut slabs: Vec<PreparedNoiseSlab> = Vec::new();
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
        slabs.push(PreparedNoiseSlab {
            src_start: start,
            density,
        });
    }

    // Phase 2: parallel accumulation over frequency chunks. Each frequency
    // belongs to exactly one chunk, and the per-frequency inner loop is a
    // fixed `(slab, source)` descriptor-order sum, so the number of worker
    // threads does not perturb a single bit of the output.
    let nchunks = plan.freq_chunks.len();
    let workers = threads.max(1).min(nchunks);
    let chunks = plan.freq_chunks.clone();
    let slabs_ref: &[PreparedNoiseSlab] = &slabs;
    let transfer_ref = &transfer;

    let mut out = vec![0.0f64; plan.n_freqs];

    let gathered: Result<Vec<Vec<(usize, f64)>>, NoiseStreamError> = thread::scope(|s| {
        let mut handles = Vec::with_capacity(workers);
        for t in 0..workers {
            let my_chunks: Vec<(usize, usize)> = chunks
                .iter()
                .enumerate()
                .filter(|&(i, _)| i % workers == t)
                .map(|(_, &c)| c)
                .collect();
            handles.push(
                s.spawn(move || -> Result<Vec<(usize, f64)>, NoiseStreamError> {
                    let mut local: Vec<(usize, f64)> = Vec::new();
                    for (fstart, fend) in my_chunks {
                        for f in fstart..fend {
                            let mut sum = 0.0f64;
                            for slab in slabs_ref {
                                for (off, &d) in slab.density.iter().enumerate() {
                                    let s_idx = slab.src_start + off;
                                    let h = transfer_ref(f, s_idx);
                                    if !h.is_finite() || h < 0.0 {
                                        return Err(NoiseStreamError::NonFiniteOrNegative {
                                            freq_idx: f,
                                            source_idx: s_idx,
                                        });
                                    }
                                    let term = d * h;
                                    if !term.is_finite() || term < 0.0 {
                                        return Err(NoiseStreamError::NonFiniteOrNegative {
                                            freq_idx: f,
                                            source_idx: s_idx,
                                        });
                                    }
                                    sum += term;
                                }
                            }
                            local.push((f, sum));
                        }
                    }
                    Ok(local)
                }),
            );
        }
        let mut all = Vec::with_capacity(workers);
        for h in handles {
            match h.join() {
                Ok(Ok(v)) => all.push(v),
                Ok(Err(e)) => return Err(e),
                Err(_) => panic!("noise_stream worker panicked"),
            }
        }
        Ok(all)
    });

    for v in gathered? {
        for (f, val) in v {
            out[f] = val;
        }
    }
    Ok(out)
}
