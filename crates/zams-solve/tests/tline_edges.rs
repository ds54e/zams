#![forbid(unsafe_code)]

use zams_solve::{linear::Backend, parse_netlist, Complex64, Result};

#[test]
fn reverse_drive_with_mismatched_load_at_quarter_wave_intervals() -> Result<()> {
    let circuit =
        parse_netlist("V1 src 0 AC 1\nRs src near 50\nT1 far 0 near 0 Z0=50 TD=1n\nRl far 0 100")?;
    let near = circuit.node("near").unwrap().0;
    let far = circuit.node("far").unwrap().0;
    let frequencies: Vec<_> = (0..=40).map(|k| f64::from(k) * 250e6).collect();
    let sweep = |workers| {
        circuit.map_ac_frequencies(&frequencies, None, workers, &Backend::Auto, |p| {
            (p.frequency_hz, p.x)
        })
    };
    let serial = sweep(1)?;
    let parallel = sweep(20)?;
    assert_eq!(serial.len(), frequencies.len());
    assert_eq!(parallel.len(), serial.len());
    for (k, ((hz, x), (other_hz, y))) in serial.iter().zip(&parallel).enumerate() {
        assert_eq!(*hz, frequencies[k]);
        assert_eq!(hz.to_bits(), other_hz.to_bits());
        let bits = |v: &Complex64| (v.re.to_bits(), v.im.to_bits());
        assert!(x.iter().map(bits).eq(y.iter().map(bits)), "at {hz} Hz");

        // The matched source launches 1/2 V and absorbs the return. The
        // load reflects 1/3 of the incident wave with a round-trip phase of k*pi.
        let (re, im) = [(1., 0.), (0., -1.), (-1., 0.), (0., 1.)][k % 4];
        let load = Complex64::new(re, im) * (2. / 3.);
        let drive = Complex64::new(if k % 2 == 0 { 2. / 3. } else { 1. / 3. }, 0.);
        assert!((x[far] - load).abs() < 1e-12, "at {hz} Hz");
        assert!((x[near] - drive).abs() < 1e-12, "at {hz} Hz");
    }
    Ok(())
}
