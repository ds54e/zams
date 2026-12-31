#[allow(unused_imports)]
use crate::osdi_dir;
use zams_solve::{
    parse_spice_str, AnalyticWaveform, CircuitBuilder, Complex64 as Z, Source, XfSource, GROUND,
};

#[test]
fn zero_bias_diode_mixer_noise_figure() -> zams_solve::Result<()> {
    // #479: passive mixer with a 1 GHz LO and a +1 reference sideband.
    const KB: f64 = 1.380649e-23;
    let mut b = CircuitBuilder::new();
    let [rf, lo, n1, out] = ["rf", "lo", "n1", "out"].map(|name| b.node(name));
    // Measure DUT noise with silent terminations. The sideband sum below
    // supplies the 290 K source reference, and NF excludes load noise.
    b.rf_port_at(rf, GROUND, 50., 0., 0.)?;
    let drive = AnalyticWaveform::parse("sin", &[0., 0.05, 1e9], 2e-12, 5e-9)?;
    b.voltage(lo, GROUND, Source::Analytic(drive));
    b.resistor(lo, n1, 50.);
    b.resistor(rf, n1, 50.);
    b.diode(n1, out, 1e-14, KB * 300.15 / 1.602176634e-19);
    b.rf_port_at(out, GROUND, 50., 0., 0.)?;
    let c = b.build()?;
    let run = |workers| -> zams_solve::Result<_> {
        c.set_osdi_workers(workers);
        let hb = c.harmonic_balance(1e9, 31)?;
        let probe = (out, GROUND);
        let xf = c.hb_noise_transfers(&hb, 1e7, probe)?;
        let input = xf
            .sources
            .iter()
            .position(|s| *s == XfSource::RfPort(0))
            .unwrap();
        let source: Vec<_> = xf
            .points
            .iter()
            .map(|p| 4. * KB * 290. * 50. * p.gains[input].abs().powi(2))
            .collect();
        let noise = c.hb_pnoise_devices(&hb, 1e7, [probe; 2])?;
        let total = noise.output_psd[0][0].re + source.iter().sum::<f64>();
        let half = noise.half_band_psd[0][0].re + source[16..=46].iter().sum::<f64>();
        let ssb = 10. * (total / source[32]).log10();
        let dsb = 10. * (total / (source[32] + source[30])).log10();
        // With negligible junction loading, Vd = (2/3) Vlo. For a = peak(Vd)/Vt,
        // the shot PSD sees 50 ohms and the RF gain is (50/3) Is I₁(a)/Vt.
        for psd in [total, half] {
            assert!(
                (psd / 7.868_714_539_605_601e-30 - 1.).abs() < 1e-8,
                "{psd:e}"
            );
        }
        assert!((ssb - 115.813_567_14).abs() < 1e-6, "{ssb}");
        assert!((dsb - (ssb - 10. * 2_f64.log10())).abs() < 1e-8, "{dsb}");
        Ok([total, half, ssb, dsb].map(f64::to_bits))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn psp103_vs_ngspice47_central_difference_dft() -> Result<(), Box<dyn std::error::Error>> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        eprintln!("PSP103 PXF test skipped because the model bundle is unavailable");
        return Ok(());
    }
    let mut deck = parse_spice_str(include_str!("../support/hb-pxf/psp103.sp"), Some(&root))?;
    deck.libraries.push(root.join("osdi/psp103.osdi"));
    let circuit = unsafe { deck.build_circuit()? };
    let output = (circuit.node("out").unwrap(), GROUND);
    let f0 = 16e6;
    let fout = 20e6;
    let k = 31;
    let solve = |workers| {
        circuit.set_osdi_workers(workers);
        let hb = circuit.harmonic_balance(f0, k)?;
        circuit.hb_pxf(&hb, fout, output)
    };
    let serial = solve(1)?;
    let parallel = solve(20)?;
    assert_eq!(serial.sources, parallel.sources);
    assert_eq!(serial.points.len(), 2 * k + 1);
    assert_eq!(parallel.points.len(), serial.points.len());
    for (a, b) in serial.points.iter().zip(parallel.points) {
        assert_eq!(a.frequency_hz.to_bits(), b.frequency_hz.to_bits());
        assert_eq!(a.gains.len(), serial.sources.len());
        assert_eq!(b.gains.len(), a.gains.len());
        for (x, y) in a.gains.iter().zip(b.gains) {
            assert_eq!(x.re.to_bits(), y.re.to_bits());
            assert_eq!(x.im.to_bits(), y.im.to_bits());
        }
    }
    let probe = serial
        .sources
        .iter()
        .position(|s| s == &XfSource::Voltage("vprobe".into()))
        .unwrap();
    let refs = include_str!("../support/hb-pxf/ngspice47.tsv");
    assert_eq!(refs.lines().count(), 6);
    for (l, line) in (-2..=2).zip(refs.lines().skip(1)) {
        let mut row = line.split_whitespace();
        assert_eq!(row.next().unwrap().parse::<i32>()?, l);
        let reference = Z::new(row.next().unwrap().parse()?, row.next().unwrap().parse()?);
        let point = &serial.points[(k as i32 + l) as usize];
        assert_eq!(point.frequency_hz, fout + f64::from(l) * f0);
        let ratio = point.gains[probe] / reference;
        let mag = (ratio.abs() - 1.).abs();
        let deg = ratio.im.atan2(ratio.re).to_degrees().abs();
        eprintln!(
            "PSP103 l={l}: magnitude error {:.5}%, phase error {deg:.5}°",
            100. * mag
        );
        assert!(mag <= 0.01 && deg <= 1.);
    }
    Ok(())
}
