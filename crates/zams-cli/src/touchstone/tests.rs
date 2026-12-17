use super::*;
use std::fmt::Write as _;
use std::fs;

#[test]
fn all_port_counts_preserve_asymmetric_matrix_order_across_continuations() -> Result<()> {
    for n in 1..=16 {
        let mut text = String::from("! Continuation lines have no frequency column\n# khZ S RI\n1");
        for k in 0..n * n {
            let index = if n == 2 { [0, 2, 1, 3][k] } else { k };
            if k > 0 && k % 4 == 0 {
                text.push_str(" ! wrapped\n");
            }
            write!(&mut text, " {} {}", index, -(index as f64))?;
        }
        let data = parse::read(&text, n)?;
        assert_eq!(data.hz, [1e3]);
        for (k, z) in data.scattering.into_iter().enumerate() {
            assert_eq!(z, Z::new(k as f64, -(k as f64)));
        }
    }
    Ok(())
}

#[test]
fn v1_ignores_later_option_lines_even_within_a_record() -> Result<()> {
    let text = "# kHz S RI R 75\n1 .25\n# GHz Y DB R 50\n-.5\n# ignored\n2 .75 .125";
    let data = parse::read(text, 1)?;
    assert_eq!(data.hz, [1e3, 2e3]);
    assert_eq!(data.references, [75.]);
    assert_eq!(data.scattering, [Z::new(0.25, -0.5), Z::new(0.75, 0.125)]);
    Ok(())
}

#[test]
fn normalized_v1_and_physical_v2_y_z_give_the_same_power_waves() -> Result<()> {
    for (parameter, physical, sign) in [
        ("Z", "50 0 10 15 0 0 300 0", 1.),
        ("Y", "0.08 0 0.004 0.006 0 0 0.03 0", -1.),
    ] {
        let v1 = format!("# MHz {parameter} RI R 25 100\n2 2 0 0 0 .2 .3 3 0");
        let v2 = format!("[Version] 2.0\n# MHz {parameter} RI R 10\n[Number of Ports] 2\n[Two-Port Data Order] 12_21\n[Number of Frequencies] 1\n[Reference] 25 100\n[Network Data]\n2 {physical}\n[End]");
        for text in [v1, v2] {
            let data = parse::read(&text, 2)?;
            assert_eq!(data.references, [25., 100.]);
            let expected = [
                Z::new(1. / 3., 0.),
                Z::new(0.2, 0.3) * (1. / 6.),
                Z::default(),
                Z::new(0.5, 0.),
            ];
            for (z, want) in data.scattering.iter().zip(expected) {
                assert!((*z - want * sign).abs() < 1e-14);
            }
        }
    }
    Ok(())
}

#[test]
fn triangular_ma_data_and_noise_sections_are_separate() -> Result<()> {
    let sample = "[Version] 2.0\n#\n[Number of Ports] 2\n[Two-Port Data Order] 21_12\n[Number of Frequencies] 1\n[Number of Noise Frequencies] 1\n[Matrix Format] Lower\n[Network Data]\n1 0 0 0.5 90 0 0\n[Noise Data]\n1 3 .2 90 50\n[End]";
    let data = parse::read(sample, 2)?;
    assert_eq!(data.hz, [1e9]);
    assert_eq!(data.scattering[1], data.scattering[2]);
    assert!((data.scattering[1] - Z::new(0., 0.5)).abs() < 1e-15);
    Ok(())
}

#[test]
fn packed_v2_records_and_legacy_noise_frequency_boundary() -> Result<()> {
    let packed = "[Version] 2.0\r# Hz S RI\r[Number of Ports] 1\r[Number of Frequencies] 3\r[Network Data]\r0 .1 0 1 .2\r0 2 .3 0\r[End]";
    let data = parse::read(packed, 1)?;
    assert_eq!(data.hz, [0., 1., 2.]);
    assert_eq!(data.scattering[2].re, 0.3);
    let legacy = "# GHz S RI\n1 0 0 .5 0 .1 0 0 0\n1 3 .2 90 50";
    assert_eq!(parse::read(legacy, 2)?.hz, [1e9]);
    Ok(())
}

#[test]
fn malformed_files_are_rejected() {
    let valid = "[Version] 2.0\n# Hz S RI\n[Number of Ports] 1\n[Number of Frequencies] 2\n[Reference] 50\n[Network Data]\n0 0 0\n1 0 0\n[End]";
    for (from, to) in [
        ("2.0", "3.0"),
        ("Ports] 1", "Ports] 2"),
        ("Frequencies] 2", "Frequencies] 9"),
        ("50", "-5"),
        ("50", "50 75"),
        ("1 0 0", "1 0"),
        ("1 0 0", "1 NaN 0"),
        ("1 0 0", "0 0 0"),
        ("1 0 0", "1 0 0 0"),
        ("1 0 0", "1 # 0"),
        ("Hz S", "Hz H"),
        ("[End]", ""),
    ] {
        assert!(
            parse::read(&valid.replace(from, to), 1).is_err(),
            "{from} -> {to}"
        );
    }
    assert!(parse::read("# Hz Z RI\n0 -1 0", 1).is_err());
}

#[test]
fn cache_shares_aliases_and_refits_changed_contents() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("one.s1p");
    let alias = dir.0.join("two.S1P");
    fs::write(&path, "# Hz S RI\n0 .25 0")?;
    fs::copy(&path, &alias)?;
    let cache = Cache::default();
    let mut inputs = BTreeSet::new();
    let mut bind = |file: &Path| {
        cache.bind(
            Instance {
                name: "y1".into(),
                multiplier: 1.,
                file: file.into(),
                pins: vec!["in".into(), "0".into()],
                origin: SourceLine {
                    file: dir.0.join("circuit.sp").into(),
                    line: 2,
                },
            },
            &mut inputs,
        )
    };
    let first = bind(&path)?;
    assert!(Arc::ptr_eq(
        &first.network.model,
        &bind(&alias)?.network.model
    ));
    fs::write(&path, "# Hz S RI\n0 .75 0")?;
    let second = bind(&path)?;
    assert!(!Arc::ptr_eq(&first.network.model, &second.network.model));
    assert_eq!(first.network.model.scattering(0.)[0].re, 0.25);
    assert_eq!(second.network.model.scattering(0.)[0].re, 0.75);
    assert_eq!(inputs.len(), 2);
    Ok(())
}

#[test]
fn noise_frequencies_restart_then_increase_in_both_versions() -> Result<()> {
    let legacy = "# GHz S RI\n10 0 0 .5 0 .1 0 0 0";
    let v2 = "[Version] 2.0\n# GHz S RI\n[Number of Ports] 2\n[Two-Port Data Order] 21_12\n[Number of Frequencies] 1\n[Number of Noise Frequencies] 2\n[Network Data]\n10 0 0 .5 0 .1 0 0 0\n[Noise Data]";
    for (prefix, end) in [(legacy, ""), (v2, "\n[End]")] {
        let sample = |a: &str, b: &str| {
            parse::read(&format!("{prefix}\n{a} 3 .2 90 50\n{b} 3 .2 90 50{end}"), 2)
        };
        assert_eq!(sample("0", "1")?.hz, [1e10]);
        for (a, b) in [("-1", "1"), ("1", "1"), ("2", "1"), ("1", "1e308")] {
            let err = sample(a, b).err().expect("invalid noise sweep");
            assert!(err.to_string().contains("noise frequencies"), "{err}");
        }
    }
    Ok(())
}
