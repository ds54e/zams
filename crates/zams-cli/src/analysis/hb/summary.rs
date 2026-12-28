//! Compact single-tone distortion and two-tone intercept tables.
use super::{hd_dbc, quoted, Flags, Result, Spectrum, Table};
use std::fmt::Write;

pub fn requested(flags: &Flags) -> Result<bool> {
    match flags.get("--report").map(String::as_str) {
        None | Some("full") => Ok(false),
        Some("summary") => Ok(true),
        _ => Err("--report requires full or summary".into()),
    }
}

fn row(table: &mut Table, probe: Option<&str>, values: &[Option<f64>]) -> Result<()> {
    if values.iter().flatten().any(|v| !v.is_finite()) {
        return Err("non-finite RF summary value".into());
    }
    let missing = table.missing();
    let json = table.json;
    table.row_with(|out| {
        if let Some(label) = probe {
            out.push_str(&quoted(label, json));
            out.push(',');
        }
        for (i, value) in values.iter().enumerate() {
            if i > 0 {
                out.push(',');
            }
            match value {
                // Integer JSON parsers can discard the sign of a bare -0.
                Some(v) if *v == 0. && v.is_sign_negative() => out.push_str("-0.0"),
                Some(v) => write!(out, "{v}").unwrap(),
                None => out.push_str(missing),
            }
        }
    });
    Ok(())
}

pub fn distortion(table: &mut Table, spectrum: &Spectrum) -> Result<()> {
    table.columns(
        [
            "probe",
            "fundamental_hz",
            "dc",
            "amplitude",
            "phase_deg",
            "thd_percent",
            "hd2_dbc",
            "hd3_dbc",
        ]
        .map(String::from),
    )?;
    let mut bins = spectrum.harmonics();
    let (_, _, dc, _) = bins.next().unwrap();
    let (_, _, carrier, phase) = bins.next().unwrap();
    // Projection marks THD undefined even for a nonzero roundoff residual
    // at the fundamental. The same carrier cannot serve as a dBc reference.
    let thd = spectrum.thd.is_finite().then_some(spectrum.thd);
    let mut next_hd = || {
        thd?;
        bins.next().and_then(|(_, _, amp, _)| hd_dbc(amp, carrier))
    };
    row(
        table,
        Some(&spectrum.label),
        &[
            Some(spectrum.hz),
            Some(dc),
            Some(carrier),
            Some(phase),
            thd,
            next_hd(),
            next_hd(),
        ],
    )
}

pub fn ip3(
    table: &mut Table,
    tones: [f64; 2],
    side: usize,
    gain: f64,
    (input, output): (f64, f64),
) -> Result<()> {
    table.columns(
        [
            "f1_hz",
            "f2_hz",
            "carrier_hz",
            "im3_hz",
            "gain_db",
            "iip3_dbm",
            "oip3_dbm",
        ]
        .map(String::from),
    )?;
    let carrier = tones[side];
    let im3 = carrier.mul_add(2., -tones[1 - side]).abs();
    row(
        table,
        None,
        &[tones[0], tones[1], carrier, im3, gain, input, output].map(Some),
    )
}

pub(crate) const IMD3_COLUMNS: [&str; 20] = [
    "probe",
    "side",
    "carrier_hz",
    "im3_hz",
    "pin_dbm",
    "fund_v",
    "fund_dbm",
    "im3_v",
    "im3_dbm",
    "gain_db",
    "im3_dbc",
    "iip3_dbm",
    "oip3_dbm",
    "worst_im3_dbc",
    "im2_diff_dbc",
    "blocker_gain_db",
    "residual_inf",
    "truncation_defect",
    "im3_drift_db",
    "converged",
];

pub fn imd3(
    table: &mut Table,
    probe: &str,
    report: &zams_solve::iip3_adjoint::QpIip3Report,
) -> Result<()> {
    let m = report.metrics;
    let tones = report.orbit.frequencies_hz;
    let dbc = [0, 1].map(|i| m.im3_dbm[i] - m.fund_dbm[i]);
    let rows = [0, 1].map(|i| {
        [
            Some(tones[i]),
            Some(tones[i].mul_add(2., -tones[1 - i])),
            Some(m.input_dbm),
            Some(m.fund_v[i]),
            Some(m.fund_dbm[i]),
            Some(m.im3_v[i]),
            Some(m.im3_dbm[i]),
            Some(m.fund_dbm[i] - m.input_dbm),
            Some(dbc[i]),
            Some(m.iip3_dbm[i]),
            Some(m.oip3_dbm[i]),
            Some(dbc[0].max(dbc[1])),
            report.im2_diff_dbc,
            Some(report.blocker_gain_db),
            Some(report.residual_inf),
            Some(report.orbit.truncation_defect),
            Some(report.im3_drift_db[i]),
        ]
    });
    if rows.iter().flatten().flatten().any(|v| !v.is_finite()) {
        return Err("non-finite IMD3 readout".into());
    }
    table.columns(IMD3_COLUMNS.map(String::from))?;
    let probe = quoted(probe, table.json);
    let missing = table.missing();
    for (name, values) in ["lower", "upper"].into_iter().zip(rows) {
        let side = quoted(name, table.json);
        table.row_with(|out| {
            write!(out, "{probe},{side},").unwrap();
            super::super::write_numbers(out, values, missing);
            // The solver only returns a report after all checks pass.
            out.push_str(",true");
        });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::{run_point, threads};
    use std::path::Path;
    use zams_solve::Complex64 as Z;

    #[test]
    fn invalid_upper_imd3_readout_leaves_no_lower_row() -> Result<()> {
        let deck = crate::deck::load_deck(Path::new("examples/rf_imd3.sp"), &Flags::new())?;
        let circuit = deck.circuit()?;
        let mut report = circuit.hb_imd3(
            [1e9, 1.001e9],
            zams_solve::QpLattice::Diamond { order: 5 },
            (circuit.node("out").unwrap(), zams_solve::GROUND),
            50.,
            100.,
        )?;
        report.im3_drift_db[1] = f64::NAN;
        for json in [false, true] {
            let mut table = Table {
                json,
                ..Default::default()
            };
            let err = imd3(&mut table, "v(out)", &report).unwrap_err();
            assert_eq!(err.to_string(), "non-finite IMD3 readout");
            assert!(table.rows.is_empty());
        }
        Ok(())
    }

    #[test]
    fn signed_zero_and_unavailable_distortion_fields() -> Result<()> {
        // The second harmonic is exactly zero and the third is outside the grid.
        let bins = vec![Z::new(-0., 0.), Z::new(1., -0.), Z::default()];
        let spectrum = Spectrum::from_bins("v(p,n)".into(), 100., bins, 1.)?;
        for (json, expected, intercept) in [
            (
                false,
                "\"v(p,n)\",100,-0.0,1,-0.0,0,,\n",
                "10,11,10,9,-0.0,-0.0,0\n",
            ),
            (
                true,
                "[\"v(p,n)\",100,-0.0,1,-0.0,0,null,null]\n",
                "[10,11,10,9,-0.0,-0.0,0]\n",
            ),
        ] {
            let mut table = Table {
                json,
                ..Default::default()
            };
            distortion(&mut table, &spectrum)?;
            assert_eq!(table.rows, expected);
            let mut table = Table {
                json,
                ..Default::default()
            };
            ip3(&mut table, [10., 11.], 0, -0., (-0., 0.))?;
            assert_eq!(table.rows, intercept);
        }
        Ok(())
    }

    #[test]
    fn thd_includes_higher_orders_and_hd_uses_peak_ratios() -> Result<()> {
        let bins = [7., 100., -10., 1., 5.].map(|x| Z::new(x, 0.));
        let spectrum = Spectrum::from_bins("v(out)".into(), 1., bins.to_vec(), 100.)?;
        let mut table = Table::default();
        distortion(&mut table, &spectrum)?;
        assert_eq!(
            table.columns.join(","),
            "probe,fundamental_hz,dc,amplitude,phase_deg,thd_percent,hd2_dbc,hd3_dbc"
        );
        let fields: Vec<_> = table.rows.trim().split(',').collect();
        assert!((fields[5].parse::<f64>()? - 126_f64.sqrt()).abs() < 1e-12);
        assert_eq!(&fields[6..], ["-20", "-40"]);
        Ok(())
    }

    fn report(
        command: &str,
        path: &Path,
        args: &[(&str, &str)],
        json: bool,
        workers: &str,
    ) -> Result<String> {
        let flags = args
            .iter()
            .copied()
            .chain([("--report", "summary"), ("--threads", workers)])
            .map(|(k, v)| (k.to_owned(), v.to_owned()))
            .collect::<Flags>();
        let deck = crate::deck::load_deck(path, &flags)?;
        let mut table = Table {
            json,
            ..Default::default()
        };
        run_point(command, deck, &flags, &mut table, threads(&flags)?)?;
        let mut bytes = Vec::new();
        table.write(&mut bytes)?;
        Ok(String::from_utf8(bytes)?)
    }

    #[test]
    fn hb_summary_is_identical_at_one_and_twenty_threads() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("harmonics.sp");
        std::fs::write(&path, "Distortion\nVin in 0 SIN(0 1 1k)\nBout out 0 V=v(in)+0.12*v(in)^2+0.4*v(in)^3\n.hb 1k 4\n")?;
        for json in [false, true] {
            let run = |n| report("hb", &path, &[("--probe", "v(out)")], json, n);
            let text = run("1")?;
            assert_eq!(text, run("20")?);
            if !json {
                let fields: Vec<_> = text.lines().nth(1).unwrap().split(',').collect();
                for (index, expected) in [
                    (3, 1.3),
                    (5, 100. * 0.06_f64.hypot(0.1) / 1.3),
                    (6, 20. * (0.06_f64 / 1.3).log10()),
                    (7, 20. * (0.10_f64 / 1.3).log10()),
                ] {
                    assert!(
                        (fields[index].parse::<f64>()? - expected).abs() < 1e-8,
                        "{text}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn ip3_summary_orders_reversed_tones_and_is_thread_independent() -> Result<()> {
        let path = Path::new("tests/sp/cubic.sp");
        for engine in ["hb", "qphb"] {
            let args = [
                ("--engine", engine),
                ("--rs", "40"),
                ("--rl", "80"),
                ("--f1", "1.025meg"),
                ("--ip3", "1meg"),
                ("--harmonics", "5"),
                ("--start-dbm", "-36"),
                ("--stop-dbm", "-30"),
                ("--step-db", "6"),
            ];
            for json in [false, true] {
                let run = |n| report("rf", path, &args, json, n);
                let text = run("1")?;
                assert_eq!(text, run("20")?);
                if !json {
                    let mut lines = text.lines();
                    assert_eq!(
                        lines.next(),
                        Some("f1_hz,f2_hz,carrier_hz,im3_hz,gain_db,iip3_dbm,oip3_dbm")
                    );
                    if engine == "qphb" {
                        assert!(lines
                            .next()
                            .unwrap()
                            .starts_with("1025000,1000000,1000000,975000,"));
                    }
                    let line = lines.next().unwrap();
                    assert!(line.starts_with("1025000,1000000,1025000,1050000,"));
                    let fields: Vec<_> = line.split(',').collect();
                    let expected = 10. * (1000_f64 * 4. / (9. * 80.)).log10();
                    assert!((fields[5].parse::<f64>()? - expected).abs() < 0.01);
                    assert!(
                        (fields[6].parse::<f64>()? - expected - 10. * 2_f64.log10()).abs() < 0.01
                    );
                    assert!(lines.next().is_none());
                }
            }
        }
        Ok(())
    }
}
