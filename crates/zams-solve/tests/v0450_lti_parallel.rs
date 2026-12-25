//! Run the paired timing case with `--release --test v0450_lti_parallel -- --ignored --nocapture`.
//! Timings include the DC operating point, linearization and returned data.
//! Circuit construction and bitwise comparisons are outside the timed region.

use std::time::{Duration, Instant};
use zams_solve::{
    linear::Backend, AcDispatchKind, AcPoint, AcScale, AcSweep, Circuit, CircuitBuilder,
    Complex64 as Z, Mos1, MosType, Node, PortPoint, Result, Source, StabilityPoint, GROUND,
};

// Resistive feedback around a multi-finger CMOS amplifier. Each finger has
// separate gate and drain routes with distributed ground and mutual C.
fn amplifier(nodes: usize, taps: bool) -> Result<(Circuit, Node)> {
    let mut b = CircuitBuilder::new();
    let [vdd, input, output, feedback] = ["vdd", "in", "out", "fb"].map(|s| b.node(s));
    b.voltage(vdd, GROUND, Source::Dc(1.2));
    b.rf_port(input, GROUND, 50., 0.6)?;
    b.rf_port(output, GROUND, 50., 0.6)?;
    b.named_current("drive", GROUND, input, Source::Dc(0.), Z::new(1e-3, -2e-4))?;
    b.named_voltage("probe", output, feedback, Source::Dc(0.), Z::default())?;
    b.resistor(feedback, input, 320.);
    let sections = (nodes - 4) / 2;
    let fingers = 32;
    for finger in 0..fingers {
        let (mut gate, mut drain) = (input, output);
        for k in finger * sections / fingers..(finger + 1) * sections / fingers {
            let (g, d) = (b.private_node(), b.private_node());
            let scale = 1. + (k % 11) as f64 / 20.;
            b.resistor(gate, g, 0.85 * scale);
            b.resistor(drain, d, 0.42 * scale);
            b.capacitor(g, GROUND, 0.8e-15 * scale);
            b.capacitor(d, GROUND, 1.2e-15 * scale);
            b.capacitor(g, d, 0.23e-15 * scale);
            (gate, drain) = (g, d);
        }
        if taps && finger == 0 {
            // Expose an internal gate route and a differential gate/drain
            // readout with distinct reference impedances.
            b.rf_port(gate, GROUND, 37., 0.6)?;
            b.rf_port(drain, gate, 75., 0.)?;
        }
        for (kind, source, width, kp) in [
            (MosType::Nmos, GROUND, 3e-6, 180e-6),
            (MosType::Pmos, vdd, 6e-6, 90e-6),
        ] {
            b.mos1(Mos1 {
                w: width,
                l: 0.18e-6,
                vth: 0.34,
                kp,
                lambda: 0.04,
                cox: 5e-3,
                cgso: 1.5e-10,
                cgdo: 1.5e-10,
                cj: width * 0.4e-9,
                ..Mos1::level1(kind, [drain, gate, source, source])
            });
        }
    }
    Ok((b.build()?, output))
}

fn bits(z: Z) -> [u64; 2] {
    assert!(z.is_finite());
    [z.re.to_bits(), z.im.to_bits()]
}

fn ac_bits(p: AcPoint) -> Vec<u64> {
    std::iter::once(p.frequency_hz.to_bits())
        .chain(p.x.into_iter().flat_map(bits))
        .collect()
}

fn stb_bits(p: StabilityPoint) -> Vec<u64> {
    let [re, im] = bits(p.return_ratio);
    vec![p.frequency_hz.to_bits(), re, im]
}

fn port_bits(p: PortPoint) -> Vec<u64> {
    let mut words = vec![p.frequency_hz.to_bits()];
    let ports = p.s.len();
    for matrix in [Some(p.s), p.y, p.z, Some(p.c_b), p.c_y] {
        let matrix = matrix.expect("nonsingular port basis");
        assert_eq!(matrix.len(), ports);
        for row in matrix {
            assert_eq!(row.len(), ports);
            words.extend(row.into_iter().flat_map(bits));
        }
    }
    words
}

#[derive(Clone, Copy, Debug)]
enum Analysis {
    Ac,
    Stb,
    Sp,
    Noise,
}

const ANALYSES: [Analysis; 4] = [Analysis::Ac, Analysis::Stb, Analysis::Sp, Analysis::Noise];

fn sweep(
    (c, out): &(Circuit, Node),
    analysis: Analysis,
    hz: &[f64],
    workers: usize,
) -> Result<(Duration, Vec<Vec<u64>>)> {
    let backend = &Backend::Auto;
    let start = Instant::now();
    let (elapsed, rows): (_, Vec<_>) = match analysis {
        Analysis::Ac => {
            let points = c.map_ac_frequencies(hz, None, workers, backend, |p| p)?;
            (start.elapsed(), points.into_iter().map(ac_bits).collect())
        }
        Analysis::Stb => {
            let points = c.stb_sweep_with_workers(hz, "probe", workers, backend)?;
            (start.elapsed(), points.into_iter().map(stb_bits).collect())
        }
        Analysis::Sp => {
            let points = c.port_sweep_with_workers(hz, workers, backend)?;
            (start.elapsed(), points.into_iter().map(port_bits).collect())
        }
        Analysis::Noise => {
            let points =
                c.noise_sweep_with_workers(hz, (*out, GROUND), "drive", workers, backend)?;
            let elapsed = start.elapsed();
            let rows = points
                .into_iter()
                .map(|p| {
                    assert!(p.output_psd > 0. && p.input_psd > 0.);
                    vec![
                        p.frequency_hz.to_bits(),
                        p.output_psd.to_bits(),
                        p.input_psd.to_bits(),
                    ]
                })
                .collect();
            (elapsed, rows)
        }
    };
    assert_eq!(rows.len(), hz.len());
    for (row, f) in rows.iter().zip(hz) {
        assert_eq!(row[0], f.to_bits());
    }
    Ok((elapsed, rows))
}

fn grid(count: usize) -> Vec<f64> {
    (0..count)
        .map(|i| 1e3 * 10_f64.powf(7. * i as f64 / (count - 1) as f64))
        .collect()
}

fn compare(expected: &[u64], actual: &[u64], analysis: Analysis, workers: usize, i: usize) {
    assert_eq!(expected.len(), actual.len());
    for (j, (a, b)) in expected.iter().zip(actual).enumerate() {
        assert_eq!(a, b, "{analysis:?} {workers}T frequency {i}, word {j}");
    }
}

#[test]
fn pex_amplifier_sweeps_match_single_points_bitwise() -> Result<()> {
    let dut = amplifier(2_000, false)?;
    let c = &dut.0;
    assert_eq!(c.ac_dispatch_kind(&Backend::Auto)?, AcDispatchKind::Lu);
    // More than 20 points exercises both fresh pivot searches and refactors.
    let mut hz = grid(27);
    hz.swap(2, 15);
    hz[21] = hz[5];
    for analysis in ANALYSES {
        let (_, expected) = sweep(&dut, analysis, &hz, 1)?;
        for workers in [4, 8] {
            let (_, actual) = sweep(&dut, analysis, &hz, workers)?;
            for (i, row) in actual.iter().enumerate() {
                compare(&expected[i], row, analysis, workers, i);
            }
        }
        for (i, &f) in hz.iter().enumerate() {
            let (_, single) = sweep(&dut, analysis, &[f], 1)?;
            compare(&expected[i], &single[0], analysis, 1, i);
        }
    }

    let state = c.feedback_bias()?.x;
    let grid = AcSweep {
        scale: AcScale::Dec,
        points: 4,
        start: 1e3,
        stop: 1e10,
    };
    let hz = grid.frequencies()?;
    let frozen = |workers| -> Result<_> {
        let at = (1e-6, state.as_slice());
        let ac = c.map_ac_frequencies_at_state(&hz, at, workers, &Backend::Auto, ac_bits)?;
        let stb = c.stb_sweep_at_state(&hz, "probe", at, workers)?;
        Ok((
            ac,
            stb.points.into_iter().map(stb_bits).collect::<Vec<_>>(),
            stb.phase_deg
                .into_iter()
                .map(f64::to_bits)
                .collect::<Vec<_>>(),
            [
                stb.unity_gain_hz,
                stb.phase_margin_deg,
                stb.phase_crossing_hz,
                stb.gain_margin_db,
            ]
            .map(|value| value.map(f64::to_bits)),
            stb.rhp_poles,
            stb.stable,
        ))
    };
    let expected = frozen(1)?;
    let wrapper = c.ac_sweep_at_state(&grid, 1e-6, &state, &Backend::Auto)?;
    assert_eq!(wrapper.len(), hz.len());
    for (i, p) in wrapper.into_iter().enumerate() {
        compare(&expected.0[i], &ac_bits(p), Analysis::Ac, 20, i);
    }
    for workers in [4, 8] {
        assert_eq!(expected, frozen(workers)?);
    }
    Ok(())
}

#[test]
fn four_port_pex_sweeps_match_single_points_bitwise() -> Result<()> {
    let dut = amplifier(512, true)?;
    let mut hz = grid(41);
    hz.swap(2, 20);
    hz[31] = hz[5];
    let (_, expected) = sweep(&dut, Analysis::Sp, &hz, 1)?;
    for (i, &f) in hz.iter().enumerate() {
        assert_eq!(expected[i].len(), 1 + 5 * 4 * 4 * 2);
        let (_, single) = sweep(&dut, Analysis::Sp, &[f], 1)?;
        compare(&expected[i], &single[0], Analysis::Sp, 1, i);
    }
    for workers in [4, 8] {
        let (_, actual) = sweep(&dut, Analysis::Sp, &hz, workers)?;
        for (i, row) in actual.iter().enumerate() {
            compare(&expected[i], row, Analysis::Sp, workers, i);
        }
    }
    Ok(())
}

#[test]
#[ignore = "5,000 voltage nodes × 400 frequencies, release timing only"]
fn benchmark_pex_amplifier() -> Result<()> {
    benchmark(false, &ANALYSES)?;
    benchmark(true, &[Analysis::Sp])
}

fn benchmark(taps: bool, analyses: &[Analysis]) -> Result<()> {
    let dut = amplifier(5_000, taps)?;
    let hz = grid(400);
    let ports = if taps { 4 } else { 2 };
    for &analysis in analyses {
        let (serial, expected) = sweep(&dut, analysis, &hz, 1)?;
        let (parallel, actual) = sweep(&dut, analysis, &hz, 8)?;
        for (i, row) in actual.iter().enumerate() {
            compare(&expected[i], row, analysis, 8, i);
        }
        if matches!(analysis, Analysis::Sp) {
            assert_eq!(expected[0].len(), 1 + 5 * ports * ports * 2);
            let (_, middle) = sweep(&dut, analysis, &hz, 4)?;
            for (i, row) in middle.iter().enumerate() {
                compare(&expected[i], row, analysis, 4, i);
            }
            eprint!("{ports}-port ");
        }
        let hash = expected
            .iter()
            .flatten()
            .fold(zams_solve::FNV_OFFSET, |h, word| {
                zams_solve::fnv1a(h, &word.to_le_bytes())
            });
        eprintln!(
            "{analysis:?} 1T={serial:?} 8T={parallel:?} {:.3}x bits={hash:016x}",
            serial.as_secs_f64() / parallel.as_secs_f64()
        );
    }
    Ok(())
}
