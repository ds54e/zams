use super::{
    worst_residual, Circuit, HbInputDiagnostic as Diagnostic, QpHarmonicBalance, QpLattice,
    QpOptions, Torus, Z,
};
use crate::iip3_adjoint::{check_residual, Metrics, QpIip3Report};
use crate::{Node, Result, Source, GROUND};
use std::sync::{Arc, Weak};

/// Immutable solution of the original lattice, checked against independent
/// order and sampling refinements. Only an IM3 certification carries products.
#[derive(Debug)]
pub struct CertifiedQp {
    core: Weak<crate::circuit::Core>,
    channels: Weak<[crate::passive::Channel]>,
    orbit: QpHarmonicBalance,
    im3: Option<[f64; 2]>,
    im3_drift_db: [f64; 2],
    residual_inf: f64,
}

impl CertifiedQp {
    pub fn orbit(&self) -> &QpHarmonicBalance {
        &self.orbit
    }

    /// Differential Fourier magnitudes at (2,-1) and (-1,2), in axis order.
    pub fn im3(&self) -> Result<[f64; 2]> {
        self.im3
            .ok_or_else(|| Diagnostic::UnresolvedIm3.error("no resolved IM3 certificate"))
    }

    /// Check a caller's copy, including signs of zero and the defect report.
    pub fn validate(&self, circuit: &Circuit, orbit: &QpHarmonicBalance) -> Result<()> {
        let saved = &self.orbit;
        if !self.core.ptr_eq(&Arc::downgrade(&circuit.core))
            || !self.channels.ptr_eq(&Arc::downgrade(&circuit.channels))
            || saved.frequencies_hz.map(f64::to_bits) != orbit.frequencies_hz.map(f64::to_bits)
            || saved.fft_size != orbit.fft_size
            || saved.indices != orbit.indices
            || saved.truncation_defect.to_bits() != orbit.truncation_defect.to_bits()
            || saved.harmonics.len() != orbit.harmonics.len()
            || !saved.harmonics.iter().zip(&orbit.harmonics).all(|(a, b)| {
                a.len() == b.len()
                    && a.iter().zip(b).all(|(u, v)| {
                        u.re.to_bits() == v.re.to_bits() && u.im.to_bits() == v.im.to_bits()
                    })
            })
        {
            return Err(Diagnostic::InvalidCertificate
                .error("QP certificate does not match circuit and orbit bits"));
        }
        Ok(())
    }
}

fn magnitude(orbit: &QpHarmonicBalance, (p, n): (Node, Node), (a, b): (i32, i32)) -> Option<f64> {
    let at = |node| {
        if node == GROUND {
            Some(Z::default())
        } else {
            orbit.coefficient(a, b, node)
        }
    };
    Some((at(p)? - at(n)?).abs())
}

fn products(orbit: &QpHarmonicBalance, probe: (Node, Node)) -> Result<[f64; 2]> {
    let [a, b, x, y] =
        [(1, 0), (0, 1), (2, -1), (-1, 2)].map(|k| magnitude(orbit, probe, k).unwrap_or_default());
    let floor = a.max(b) * 1e-12;
    if [a, b, x, y].iter().any(|v| !v.is_finite() || *v <= floor) {
        return Err(Diagnostic::UnresolvedIm3
            .error("no resolved QPHB fundamental and IM3 pair on both sides"));
    }
    Ok([x, y])
}

/// Remove the leading finite-drive error in a dBm intercept. The independent
/// variable is available input power in mW, so the ratio is 10^(ΔdBm/10).
pub fn qp_zero_drive_iip3(pins_dbm: [f64; 2], intercepts_dbm: [f64; 2]) -> Result<f64> {
    let [p, q] = pins_dbm;
    let [a, b] = intercepts_dbm;
    let delta = ((q - p) * std::f64::consts::LN_10 / 10.).exp_m1();
    let value = a + (a - b) / delta;
    if !value.is_finite() || !p.is_finite() || !q.is_finite() || q <= p {
        return Err(Diagnostic::UnresolvedIm3.error("expected two increasing resolved IM3 powers"));
    }
    Ok(value)
}

impl Circuit {
    // At an unloaded input, KCL determines the source current by subtracting
    // nearly equal G*V terms. Series voltage sources carry that roundoff
    // through the whole chain. Ground must not join unrelated supplies.
    fn qp_refinement_tolerances(&self, orbit: &QpHarmonicBalance) -> Vec<f64> {
        let dim = orbit.harmonics[0].len();
        let mut group = crate::circuit::circuit_components::Components::new(dim);
        for (law, _) in self.startup_voltage_sources() {
            let (_, _, p, n, _) = self.core.linear_branches[law.voltage_term];
            for pin in [p, n] {
                let row = self.residual_row(pin);
                if row != GROUND {
                    group.join(law.row.0, row.0);
                }
            }
        }
        let mut peak = vec![0_f64; dim];
        for h in &orbit.harmonics[1..] {
            for (p, z) in peak.iter_mut().zip(h) {
                *p = p.max(z.abs());
            }
        }
        let mut currents = vec![0_f64; dim];
        for i in 0..dim {
            if !self.source_branch(i) {
                let scale = &mut currents[group.root(i)];
                for &(j, g) in self.core.g.row(i) {
                    *scale = scale.max(g.abs() * peak[j]);
                }
            }
        }
        // The relative tolerance uses only this row's AC signal. Bias
        // and cancellation in the local KCL contribute roundoff only.
        let mut scales: Vec<_> = orbit.harmonics[0].iter().map(|z| z.abs()).collect();
        for (law, _) in self.startup_voltage_sources() {
            let i = law.row.0;
            scales[i] = scales[i].max(currents[group.root(i)]);
        }
        for (scale, ac) in scales.iter_mut().zip(peak) {
            *scale = 1e-6 * ac + 128. * f64::EPSILON * *scale;
        }
        scales
    }

    /// Certify an orbit for conversion noise, including the zero-second-tone
    /// limit where there can be no IM3 claim.
    pub fn certify_qp(&self, f1: f64, f2: f64, lattice: QpLattice) -> Result<CertifiedQp> {
        self.refine_qp([f1, f2], lattice, None, 1)
    }

    /// Require both IM3 products to be resolved and stable to 0.1 dB.
    pub fn certify_qp_im3(
        &self,
        f1: f64,
        f2: f64,
        lattice: QpLattice,
        probe: impl Into<(Node, Node)>,
    ) -> Result<CertifiedQp> {
        self.refine_qp([f1, f2], lattice, Some(probe.into()), 1)
    }

    fn refine_qp(
        &self,
        hz: [f64; 2],
        lattice: QpLattice,
        probe: Option<(Node, Node)>,
        grid_workers: usize,
    ) -> Result<CertifiedQp> {
        let [f1, f2] = hz;
        if let Some(control) = self.hb_transient_control {
            return Err(crate::error(format!("QP HB does not support {control}")));
        }
        let options = QpOptions {
            max_samples: super::limits::MAX_SAMPLES,
            ..Default::default()
        };
        let size = lattice.grid_size(options.max_samples)?;
        let higher = match lattice {
            QpLattice::Diamond { order } => QpLattice::Diamond { order: order + 2 },
            QpLattice::Box { k1_max, k2_max } => QpLattice::Box {
                k1_max: k1_max + 2,
                k2_max: k2_max + 2,
            },
        };
        let expanded = higher.grid_size(options.max_samples)?;
        let twice = size.map(|n| 2 * n);
        // Preflight even the high-order Touchstone bins and collision
        // checks before DC. Do not let a change in K mask aliasing at N.
        let mut plans = Vec::new();
        for (shape, dims) in [
            (lattice, size),
            (higher, expanded),
            (lattice, twice),
            (higher, twice),
        ] {
            if plans.len() == 3 && expanded == twice {
                break;
            }
            let (_, workers) = options.check_size(self, shape, dims, true)?;
            let mut grid = Torus::from_size(f1, f2, shape, dims)?;
            self.check_qp_band(&grid, hz)?;
            grid.refined = true;
            plans.push((shape, grid, workers));
        }
        // IMD3 distributes whole grids. Each solve creates its own biased
        // worker. Fall back to streaming if concurrent grids could exceed
        // the shared memory budget. Consume errors in verification order.
        let lanes = grid_workers.clamp(1, plans.len());
        let per_lane = QpOptions {
            max_bytes: options.max_bytes / lanes,
            ..options
        };
        let mut completed = Vec::new();
        if lanes > 1
            && plans
                .iter()
                .all(|(shape, grid, _)| per_lane.check_size(self, *shape, grid.size, true).is_ok())
        {
            completed = crate::BranchPool::map_sweep(
                plans.len(),
                lanes,
                || Ok(()),
                |_, i| {
                    let (shape, grid, workers) = &plans[i];
                    Ok(self.solve_on_grid(hz, *shape, grid.clone(), *workers))
                },
            )?;
            plans.clear();
        }
        let mut solves = completed.into_iter().chain(
            plans
                .into_iter()
                .map(|(shape, grid, workers)| self.solve_on_grid(hz, shape, grid, workers)),
        );
        let (orbit, mut residual_inf) = solves.next().unwrap()?;
        let mut im3_drift_db = [0_f64; 2];
        // Only the original lattice supplies the reported products. The
        // other solves measure truncation error. Noise has its own strict gate.
        if probe.is_some() {
            super::super::stability::driven_qp(self, &orbit)?;
        }
        let im3 = probe.map(|p| products(&orbit, p)).transpose()?;
        let tolerances = std::cell::LazyCell::new(|| self.qp_refinement_tolerances(&orbit));
        for other in solves {
            let (other, residual) = other?;
            residual_inf = worst_residual(residual_inf, residual);
            if let (Some(probe), Some(base)) = (probe, im3) {
                for (i, (a, b)) in base.into_iter().zip(products(&other, probe)?).enumerate() {
                    let drift = 20. * (a.log10() - b.log10()).abs();
                    im3_drift_db[i] = im3_drift_db[i].max(drift);
                    if drift > 0.1 {
                        return Err(Diagnostic::Im3Drift.error(format!(
                            "QP IM3 side {} drift {drift} dB exceeds 0.1 dB",
                            i + 1
                        )));
                    }
                }
            } else {
                for (j, &tolerance) in tolerances.iter().enumerate() {
                    for (&(a, b), block) in orbit.indices.iter().zip(&orbit.harmonics) {
                        let error = (block[j] - other.coefficient(a, b, Node(j)).unwrap()).abs();
                        if error > tolerance {
                            return Err(Diagnostic::InvalidCertificate
                                .error(format!("QP orbit unresolved at ({a},{b}) row {j}")));
                        }
                    }
                }
            }
        }
        Ok(CertifiedQp {
            core: Arc::downgrade(&self.core),
            channels: Arc::downgrade(&self.channels),
            orbit,
            im3,
            im3_drift_db,
            residual_inf,
        })
    }

    /// Two equal open-circuit SIN voltage peaks drive the assembled circuit.
    /// The reference impedances in ohms only define power readouts. Keep the
    /// complete network and both DC offsets when muting the higher tone.
    /// The circuit's worker budget is split across independent grids.
    pub fn hb_imd3(
        &self,
        mut hz: [f64; 2],
        mut lattice: QpLattice,
        probe: (Node, Node),
        source_ohm: f64,
        load_ohm: f64,
    ) -> Result<QpIip3Report> {
        if hz[0] > hz[1] {
            hz.swap(0, 1);
            if let QpLattice::Box { k1_max, k2_max } = &mut lattice {
                std::mem::swap(k1_max, k2_max);
            }
        }
        let [lo, hi] = hz;
        if !lo.is_finite() || !hi.is_finite() || lo <= 0. || lo == hi || hi >= 2. * lo {
            return Err(Diagnostic::InvalidFrequency
                .error("IMD3 requires distinct positive tones with a positive lower product"));
        }
        if match lattice {
            QpLattice::Diamond { order } => order < 3,
            QpLattice::Box { k1_max, k2_max } => k1_max.min(k2_max) < 2,
        } {
            return Err(Diagnostic::InvalidHarmonics
                .error("IMD3 requires diamond order >= 3 or both box limits >= 2"));
        }
        if [source_ohm, load_ohm]
            .iter()
            .any(|r| !r.is_finite() || *r <= 0.)
        {
            return Err(crate::error(
                "IMD3 requires positive finite reference impedances",
            ));
        }
        if probe.0 == probe.1
            || [probe.0, probe.1]
                .iter()
                .any(|&node| node != GROUND && self.core.current_rows.get(node.0) != Some(&false))
        {
            return Err(crate::error(
                "IMD3 requires a differential or single-ended voltage",
            ));
        }

        let grid_workers = self.workspace.lock().unwrap().workers;
        let driven = self.worker_clone()?;
        driven.set_osdi_workers(1);
        let (open_peak, quiet) = driven.imd3_drive(hz)?;
        let cert = driven.refine_qp(hz, lattice, Some(probe), grid_workers)?;
        let residual_inf = check_residual(cert.residual_inf)?;
        let [x, y] = cert.im3()?;
        let [first, second, difference] = [(1, 0), (0, 1), (1, -1)]
            .map(|key| magnitude(&cert.orbit, probe, key).unwrap_or_default());
        // Thevenin available input power is Vopen²/(8 Rs). Each normalized
        // AC coefficient is half the peak across the output reference.
        let metrics = Metrics::from_peaks(
            [first, second, x, y].map(|v| 2. * v),
            residual_inf,
            0.5 * open_peak,
            source_ohm,
            load_ohm,
        )?;
        // Muting a tone changes the orbit. Require the single-tone solver's
        // own Floquet check even though driven_qp accepted the full drive.
        let unblocked = quiet.harmonic_balance(lo, lattice.orders()[0].max(3))?;
        let at = |node: Node| {
            if node == GROUND {
                Z::default()
            } else {
                unblocked.harmonics[1][node.0]
            }
        };
        let reference = (at(probe.0) - at(probe.1)).abs();
        let floor = 1e-12 * first.max(second);
        if !reference.is_finite() || reference <= floor {
            return Err(Diagnostic::UnresolvedIm3.error("unresolved unblocked IMD3 carrier"));
        }
        let dbc = |v: f64| 20. * (v.log10() - first.log10());
        Ok(QpIip3Report {
            orbit: cert.orbit,
            unblocked,
            metrics,
            residual_inf,
            im3_drift_db: cert.im3_drift_db,
            im2_diff_dbc: (difference > floor).then(|| dbc(difference)),
            blocker_gain_db: -dbc(reference),
        })
    }

    fn imd3_drive(&self, hz: [f64; 2]) -> Result<(f64, Circuit)> {
        let invalid_drive = || {
            Diagnostic::ToneCount.error(
                "IMD3 requires one active SIN voltage source per tone with equal peak amplitudes",
            )
        };
        let mut peaks = [0.; 2];
        let mut quiet = self.worker_clone()?;
        for (index, (p, n, source)) in self.core.sources.iter().enumerate() {
            let w = match source {
                Source::Dc(_) => continue,
                Source::Analytic(w) => w,
                _ => return Err(invalid_drive()),
            };
            let (axis, bias, amplitude) = w.hb_tone(&hz).map_err(|_| invalid_drive())?;
            if amplitude == Z::default() {
                continue;
            }
            if *n != GROUND || *p == GROUND || !self.source_branch(p.0) || peaks[axis] != 0. {
                return Err(invalid_drive());
            }
            peaks[axis] = 2. * amplitude.abs();
            if axis == 1 {
                quiet.edit_sources()[index].2 = Source::Dc(bias);
            }
        }
        let [a, b] = peaks;
        if a == 0. || b == 0. || (a - b).abs() > 64. * f64::EPSILON * a.max(b) {
            return Err(invalid_drive());
        }

        Ok((a, quiet))
    }
}

#[test]
fn non_finite_residual_survives_bins_and_refinements() {
    let finite = [1e-14, 3e-14, 2e-14].into_iter().fold(0., worst_residual);
    assert_eq!(check_residual(finite).unwrap(), 3e-14);
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let grid = [finite, bad, finite].into_iter().fold(0., worst_residual);
        assert!(grid.is_nan());
        for grids in [[grid, finite], [finite, grid]] {
            let worst = grids.into_iter().fold(0., worst_residual);
            assert!(worst.is_nan());
            assert!(check_residual(worst).is_err());
        }
    }
}

#[test]
fn imd3_workers_reject_transient_controls_with_both_and_one_tone() -> Result<()> {
    let hz = [1e6, 1.01e6];
    let mut builder = crate::CircuitBuilder::new();
    let [lo, input] = ["lo", "in"].map(|name| builder.node(name));
    for ((p, n), f) in [(lo, GROUND), (input, lo)].into_iter().zip(hz) {
        let wave = crate::AnalyticWaveform::parse("sin", &[0., 0.01, f], 1e-9, 1.)?;
        builder.voltage(p, n, Source::Analytic(wave));
    }
    builder.resistor(input, GROUND, 50.);
    let mut circuit = builder.build()?;
    circuit.hb_transient_control = Some("transient noise");
    let err = circuit
        .hb_imd3(
            hz,
            QpLattice::Diamond { order: 3 },
            (input, GROUND),
            50.,
            50.,
        )
        .unwrap_err();
    assert!(
        err.to_string()
            .contains("QP HB does not support transient noise"),
        "{err}"
    );

    // The full-drive rejection above stops before the blocker solve.
    let driven = circuit.worker_clone()?;
    let (_, quiet) = driven.imd3_drive(hz)?;
    let err = quiet.harmonic_balance(hz[0], 3).unwrap_err();
    assert!(
        err.to_string()
            .contains("harmonic balance does not support transient noise"),
        "{err}"
    );
    Ok(())
}
