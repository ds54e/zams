//! Complex small-signal envelopes about a real two-phase orbit. For signed
//! lattice indices h,l the block is G[h-l] + j 2π f_h C[h-l], plus the wave
//! stamp W(f_h) when h = l. The shared conversion solver factors those
//! diagonal blocks and applies each retained mixing coefficient to its pairs.
use super::super::pac::{Conversion, ConversionLayout, FourierBin, PreparedConversion};
use super::{sample_grid, Circuit, QpHarmonicBalance, QpLattice, Stamps, Torus, Z};
use crate::{error, Node, Result, XfTable};
use std::{collections::BTreeMap, f64::consts::TAU};

impl QpHarmonicBalance {
    /// Full lattice in lexicographic (k1, k2) order, with (0, 0) in the middle.
    /// This is the block order for both QPAC and QPXF.
    pub fn signed_indices(&self) -> impl Iterator<Item = (i32, i32)> + '_ {
        // Public orbit fields can be edited. Omit unrepresentable pairs
        // here. The conversion entry points reject malformed lattices.
        let valid = self
            .indices
            .iter()
            .copied()
            .filter(|&(a, b)| a != i32::MIN && b != i32::MIN);
        self.indices
            .iter()
            .skip(1)
            .rev()
            .filter_map(|&(a, b)| Some((a.checked_neg()?, b.checked_neg()?)))
            .chain(valid)
    }

    pub(in super::super) fn conversion_grid(&self, dim: usize) -> Result<Torus> {
        // Generated boxes end at (+K1,+K2), diamonds at (+K,0).
        let lattice = match self.indices.last() {
            Some(&(k, 0)) if k > 0 => QpLattice::Diamond { order: k as usize },
            Some(&(a, b)) if a > 0 && b > 0 => QpLattice::Box {
                k1_max: a as usize,
                k2_max: b as usize,
            },
            _ => return Err(error("invalid QP conversion lattice")),
        };
        let [f1, f2] = self.frequencies_hz;
        let size = lattice.grid_size(super::limits::MAX_SAMPLES)?;
        let grid = Torus::from_size(f1, f2, lattice, size)?;
        if grid.indices != self.indices
            || grid.size != self.fft_size
            || self.harmonics.len() != self.indices.len()
            || self
                .harmonics
                .iter()
                .any(|block| block.len() != dim || block.iter().any(|z| !z.is_finite()))
            || self.harmonics[0].iter().any(|z| z.im != 0.)
        {
            return Err(error("invalid QP conversion orbit"));
        }
        Ok(grid)
    }
}

impl Circuit {
    /// Drive the center block at `f_in` Hz with a complex additive MNA current
    /// or branch-equation RHS. Block (a,b) has frequency f_in + a*f1 + b*f2.
    /// Blocks follow [QpHarmonicBalance::signed_indices] and are independent
    /// complex responses. The probe grid must be disjoint from its conjugate.
    /// Both conversion analyses check conductance and charge at every retained
    /// index difference on two independently phased sampling grids.
    pub fn hb_qpac(&self, orbit: &QpHarmonicBalance, f_in: f64, rhs: &[Z]) -> Result<Vec<Vec<Z>>> {
        self.reject_bjt_ptf("HB QPAC")?;
        if rhs.len() != self.core.init.len() || rhs.iter().any(|z| !z.is_finite()) {
            return Err(error("invalid HB QPAC drive"));
        }
        self.hb_qp_conversion(orbit, f_in, 0)?.pac(self, rhs)
    }

    /// Transfer to V(output.0) - V(output.1) at the center frequency `f_out`
    /// in Hz. One Hermitian solve gives the gains from every signed input
    /// block in [QpHarmonicBalance::signed_indices] order. Source order and
    /// unit excitations follow [Circuit::xf_sweep].
    pub fn hb_qpxf(
        &self,
        orbit: &QpHarmonicBalance,
        f_out: f64,
        output: (Node, Node),
    ) -> Result<XfTable> {
        let xf_sources = self.core.named_sources.len() + self.core.rf_ports.len();
        let system = self.hb_qp_conversion(orbit, f_out, xf_sources)?;
        let selector = self.output_selector(output)?;
        let (sources, drives) = self.xf_drives();
        Ok(XfTable {
            sources,
            points: system.pxf(&selector, &drives)?,
        })
    }

    pub(in super::super) fn hb_qp_conversion(
        &self,
        orbit: &QpHarmonicBalance,
        center: f64,
        xf_sources: usize,
    ) -> Result<Conversion> {
        let plan = self.prepare_qp_conversion(orbit, Some(center), xf_sources)?;
        // Validate supplied spectra and their sampled Jacobians first, then
        // certify the receiving circuit before solving for any response.
        super::super::stability::driven_qp(self, orbit)?;
        let [f1, f2] = orbit.frequencies_hz;
        plan.factor(
            self,
            orbit
                .signed_indices()
                .map(|(a, b)| center + f64::from(a).mul_add(f1, f64::from(b) * f2)),
        )
    }

    /// Check the retained lattice before reporting a PAC or PXF sweep.
    /// Use the same center-independent Parseval test as QP noise. The
    /// low-level conversion APIs also allow deliberately truncated grids.
    pub fn check_qp_conversion_energy(&self, orbit: &QpHarmonicBalance) -> Result<()> {
        self.prepare_qp_conversion(orbit, None, 0)
            .map(|_| ())
            .map_err(|e| {
                if super::super::HbInputDiagnostic::from_error(&e)
                    == Some(super::super::HbInputDiagnostic::NoiseTruncation)
                {
                    error("QP PAC/PXF conversion energy outside retained lattice exceeds 1%, increase harmonic order")
                } else {
                    e
                }
            })
    }

    // Conjugate overlap is legal for a noise covariance. PAC and PXF
    // retain the disjoint deterministic probe requirement.
    pub(in super::super) fn prepare_qp_conversion(
        &self,
        orbit: &QpHarmonicBalance,
        probe: Option<f64>,
        xf_sources: usize,
    ) -> Result<PreparedConversion> {
        if let Some(control) = self.hb_transient_control {
            return Err(error(format!(
                "QP HB conversion does not support {control}"
            )));
        }
        if probe.is_some_and(|center| !center.is_finite()) {
            return Err(error("non-finite QP conversion center frequency"));
        }
        let coarse = orbit.conversion_grid(self.core.init.len())?;
        self.check_qp_band(&coarse, orbit.frequencies_hz)?;
        let worker_limit =
            super::limits::check_conversion(self, coarse.size, coarse.indices.len(), xf_sources)?;
        let fine = coarse.verification_grid(false);
        let keys: Vec<_> = orbit.signed_indices().collect();
        let [f1, f2] = orbit.frequencies_hz;
        let offset_hz = |(a, b): (i32, i32)| f64::from(a).mul_add(f1, f64::from(b) * f2);
        if let Some(center) = probe {
            let frequencies: Vec<_> = keys.iter().map(|&key| center + offset_hz(key)).collect();
            if frequencies.iter().any(|f| !(TAU * f).is_finite()) {
                return Err(error("QP conversion sideband frequency overflow"));
            }

            // Equal absolute frequencies also catch a rounded collision with a conjugate.
            let mut sorted: Vec<_> = frequencies.iter().map(|f| f.abs()).collect();
            sorted.sort_unstable_by(f64::total_cmp);
            if sorted[0] == 0. || sorted.windows(2).any(|pair| pair[0] == pair[1]) {
                return Err(error(
                    "overlapping QP conversion sideband frequencies after adding the center",
                ));
            }
        }
        // Build L-L from actual pairs. A diamond omits differences that
        // would be inside its bounding rectangle. Lexicographic order picks
        // one of each +/- difference regardless of physical frequency.
        let mut differences = BTreeMap::<_, Vec<_>>::new();
        for (hi, &(a, b)) in keys.iter().enumerate() {
            for (lo, &(u, v)) in keys[..hi].iter().enumerate() {
                differences
                    .entry((a - u, b - v))
                    .or_default()
                    .push((lo, hi));
            }
        }
        let mut bins = Vec::with_capacity(differences.len() + 1);
        for (a, b) in std::iter::once((0, 0)).chain(differences.keys().copied()) {
            let beat = offset_hz((a, b));
            let scale = (f64::from(a) * f1)
                .abs()
                .max((f64::from(b) * f2).abs())
                .max(f1)
                .max(f2);
            if probe.is_some_and(|center| {
                (2. * center.abs() - beat.abs()).abs() <= 64. * f64::EPSILON * scale
            }) {
                return Err(error(format!(
                    "overlapping QP conversion probe grids at difference ({a},{b})"
                )));
            }
            bins.push(FourierBin {
                fine: fine.slot(a, b),
                coarse: coarse.slot(a, b),
                derotate: coarse.rotation((a, b)).conj(),
            });
        }

        let orders = coarse.indices.iter().fold([0, 0], |[a, b], &(i, j)| {
            [a.max(i as usize), b.max(j.unsigned_abs() as usize)]
        });
        self.hb_drives(orbit.frequencies_hz, orders)?;
        let mut local = self.worker_clone()?;
        if !local.osdi_periodic_memoryless() {
            return Err(error("QP conversion requires memoryless OSDI instances"));
        }
        let open = local.separate_open_resistors()?;
        local.hb_instantaneous();
        let bias = orbit.harmonics[0].iter().map(|z| z.re).collect::<Vec<_>>();
        local.hb_check_osdi_time(f1.min(f2), |i| bias[i])?;
        let tangent = local.transient_jacobians(0., &bias)?;
        let pattern = super::super::CscPattern::from_matrix(&tangent.0)?.pattern;
        let workers = local.into_phase_workers(worker_limit)?;
        let sample = |grid: &Torus, harmonics: &[Vec<Z>]| -> Result<Stamps> {
            let states = grid.synthesize(harmonics);
            let batches = sample_grid(
                &workers,
                &states,
                Stamps::new(&tangent),
                |worker, x, batch| {
                    let (g, c) = worker.transient_jacobians(0., x)?;
                    batch.push(&g, &c)
                },
            )?;
            let mut batches = batches.into_iter();
            let mut samples = batches.next().unwrap();
            for batch in batches {
                samples.append(batch);
            }
            Ok(samples)
        };
        let mut shifted = orbit.harmonics.clone();
        for (&key, block) in coarse.indices.iter().zip(&mut shifted).skip(1) {
            let rotation = coarse.rotation(key);
            for z in block {
                *z = *z * rotation;
            }
        }
        let samples = sample(&fine, &orbit.harmonics)?;
        if probe.is_none() {
            // The verification torus has 2*N+1 points per axis (N > 4K).
            // A quiet input can have zero HB residual but a large conversion
            // derivative outside the retained diamond. Compare each stamp's
            // independent time mean square with its retained Parseval sum.
            let n = fine.size.iter().product();
            let mut g = vec![Z::default(); n];
            let mut c = g.clone();
            for row in 0..tangent.0.dim() {
                // Use the same frozen union pattern as the conversion solve.
                for &(col, _) in tangent.0.row(row) {
                    samples.gather(row, col, &mut g, &mut c);
                    for trace in [&mut g, &mut c] {
                        if trace[0].is_finite() && trace.iter().all(|z| *z == trace[0]) {
                            continue;
                        }
                        let total = trace.iter().map(|z| z.norm2()).sum::<f64>() / n as f64;
                        if total == 0. {
                            continue;
                        }
                        fine.transform(trace, false);
                        let kept = keys
                            .iter()
                            .map(|&(a, b)| trace[fine.slot(a, b)].norm2())
                            .sum::<f64>();
                        if !total.is_finite() || !kept.is_finite() || kept < 0.99 * total {
                            return Err(super::super::HbInputDiagnostic::NoiseTruncation.error(
                                "QP noise conversion energy outside retained lattice exceeds 1%, increase harmonic order"));
                        }
                    }
                }
            }
        }
        let check = sample(&coarse, &shifted)?;
        let layout = ConversionLayout {
            knees: super::super::tangent::ChargeKnees::new(self, &orbit.harmonics),
            bins,
            pairs: differences.into_values().collect(),
        };
        let n = fine.size.iter().product();
        let mut plan = PreparedConversion::from_slots(
            pattern,
            [n, coarse.size.iter().product()],
            layout,
            super::super::pac::GridTransform::single(),
            |row, col, g, c| {
                samples.gather(row, col, &mut g[..n], &mut c[..n]);
                check.gather(row, col, &mut g[n..], &mut c[n..]);
            },
            |f, c| {
                fine.transform(f, false);
                coarse.transform(c, false);
            },
        )
        .map_err(|err| err.into_error())?;
        plan.set_open_resistors(open);
        Ok(plan)
    }
}
