#![forbid(unsafe_code)]

use zams_solve::{passive::RlgcLine, Complex64, Result};

#[test]
fn dc_separates_inductively_coupled_series_and_shunt_losses() -> Result<()> {
    // At DC the mutual inductance drops out. One conductor has 50 ohms
    // in series, the other has a 50 ohm shunt, so their reflections have
    // opposite signs and both transmissions are 2/3.
    let line = RlgcLine {
        length: 2.,
        r: vec![25., 0., 0., 0.],
        l: vec![250e-9, 50e-9, 50e-9, 250e-9],
        g: vec![0., 0., 0., 0.01],
        c: vec![100e-12, 0., 0., 100e-12],
        rs: None,
        gd: None,
    };
    let s = line.scattering(0., 50.)?;
    assert_eq!(s.len(), 16);
    for (i, row) in s.as_chunks::<4>().0.iter().enumerate() {
        for (j, &value) in row.iter().enumerate() {
            if i % 2 != j % 2 {
                assert_eq!(value, Complex64::default());
            } else {
                let expected = if i != j {
                    2.
                } else if i % 2 == 0 {
                    1.
                } else {
                    -1.
                };
                assert!(
                    (value - Complex64::new(expected / 3., 0.)).abs() < 1e-13,
                    "S[{i},{j}] = {value:?}"
                );
            }
        }
    }
    Ok(())
}
