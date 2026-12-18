#[allow(unused_imports)]
use crate::osdi_dir;
use zams_solve::{parse_spice_str, Complex64 as Z, XfSource, GROUND};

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
