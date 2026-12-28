use std::{f64::consts::TAU, hint::black_box, time::Instant};
use zams_solve::{
    linear::Backend, parse_netlist, CircuitBuilder, Complex64 as Z, Result, SensOutput, Source,
    XfSource, GROUND,
};

fn close(actual: Z, expected: Z) {
    assert!(
        (actual - expected).abs() <= 1e-12 + 1e-8 * expected.abs(),
        "{actual:?} vs {expected:?}"
    );
}

#[test]
fn inverting_rc_and_transimpedance_match_forward_ac_and_tf() -> Result<()> {
    let circuit = parse_netlist(
        "Vref ref 0 DC 0.1 AC 5 90\nVin in ref DC 0.2 AC 3 17\n\
         E1 amp ref in ref -2\nR1 amp out 2k\nC1 out ref 1u\nIload out amp DC 1m",
    )?;
    let readout = SensOutput::Voltage("out".into(), "ref".into());
    let (p, n) = readout.resolve(&circuit)?;
    let backend = Backend::Sparse;
    // More than 20 points, in caller order, including DC and repeated frequencies.
    let grid: Vec<_> = (0..61).map(|i| f64::from((i * 23) % 47) * 11.).collect();
    let xf = circuit.xf_sweep_with_workers(&grid, (p, n), 1, &backend)?;
    let parallel = circuit.xf_sweep(&grid, (p, n), &backend)?;
    assert_eq!(
        xf.sources,
        [
            XfSource::Current("iload".into()),
            XfSource::Voltage("vin".into()),
            XfSource::Voltage("vref".into())
        ]
    );
    assert_eq!(xf.sources, parallel.sources);
    assert_eq!(xf.points.len(), grid.len());
    assert_eq!(parallel.points.len(), grid.len());
    for (j, (name, gain_dc)) in [("iload", -2000.), ("vin", -2.), ("vref", 0.)]
        .into_iter()
        .enumerate()
    {
        let tf = circuit.dc_transfer_function(&readout, name, &backend)?;
        close(xf.points[0].gains[j], Z::new(tf.gain, 0.));
        let ac = circuit.map_ac_frequencies(&grid, Some(name), 1, &backend, |point| {
            point.x[p.0] - point.x[n.0]
        })?;
        for (i, &hz) in grid.iter().enumerate() {
            let point = &xf.points[i];
            assert_eq!(point.gains.len(), xf.sources.len());
            assert_eq!(point.frequency_hz, hz);
            assert_eq!(parallel.points[i].frequency_hz, hz);
            let gain = point.gains[j];
            close(gain, ac[i]);
            close(gain, Z::new(gain_dc, 0.) / Z::new(1., TAU * hz * 2e-3));
            let replay = parallel.points[i].gains[j];
            assert_eq!(gain.re.to_bits(), replay.re.to_bits());
            assert_eq!(gain.im.to_bits(), replay.im.to_bits());
        }
    }
    Ok(())
}

#[test]
fn rf_ports_use_unit_open_circuit_voltage_and_keep_their_loads() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    b.resistor(n, GROUND, 11.);
    b.capacitor(p, n, 1e-6);
    b.rf_port(p, n, 50., 2.)?;
    b.rf_port(n, p, 75., -1.)?;
    // This arbitrarily named source also checks that labels cannot collide with RF indices.
    b.named_current("port0", n, p, Source::Dc(0.), Z::new(-3., 4.))?;
    let circuit = b.build()?;
    let grid = [1e5, 0., 1e3];
    let ac = circuit.map_ac_frequencies(&grid, Some("port0"), 1, &Backend::Auto, |pt| {
        pt.x[p.0] - pt.x[n.0]
    })?;
    let xf = circuit.xf_sweep(&grid, (p, n), &Backend::Auto)?;
    assert_eq!(
        xf.sources,
        [
            XfSource::Current("port0".into()),
            XfSource::RfPort(0),
            XfSource::RfPort(1)
        ]
    );
    for (point, reference) in xf.points.iter().zip(ac) {
        close(point.gains[0], reference);
        close(point.gains[1], reference * (1. / 50.));
        close(point.gains[2], reference * (-1. / 75.));
    }
    Ok(())
}

#[test]
fn all_source_speedup() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let mut output = GROUND;
    let mut names = Vec::new();
    for i in 0..32 {
        let node = b.node(&format!("n{i}"));
        b.resistor(node, output, 80.);
        b.capacitor(node, GROUND, 1e-9);
        let name = format!("i{i}");
        b.named_current(&name, GROUND, node, Source::Dc(0.), Z::default())?;
        names.push(name);
        output = node;
    }
    let circuit = b.build()?;
    let grid: Vec<_> = (0..256).map(|i| f64::from(i) * 1e3).collect();
    let xf = || circuit.xf_sweep_with_workers(&grid, (output, GROUND), 1, &Backend::Auto);
    let ac = |name: &str| {
        circuit.map_ac_frequencies(&grid, Some(name), 1, &Backend::Auto, |pt| pt.x[output.0])
    };
    black_box(xf()?);
    black_box(ac(&names[0])?);
    let mut ratios = Vec::new();
    for _ in 0..5 {
        let start = Instant::now();
        black_box(xf()?);
        let adjoint = start.elapsed();
        let start = Instant::now();
        for name in &names {
            black_box(ac(name)?);
        }
        ratios.push(start.elapsed().as_secs_f64() / adjoint.as_secs_f64());
    }
    ratios.sort_by(f64::total_cmp);
    eprintln!(
        "32 sources, 256 frequencies, one worker: median {:.1}x",
        ratios[2]
    );
    if std::env::var_os("CI").is_none() {
        eprintln!("[TIMING_ENFORCED] all_source_speedup");
        assert!(ratios[2] >= 10., "{ratios:?}");
    } else {
        eprintln!("[TIMING_CI_REPORT] all_source_speedup");
    }
    Ok(())
}
