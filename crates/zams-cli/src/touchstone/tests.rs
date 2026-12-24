use super::*;
use std::fmt::Write as _;
use std::fs;

#[test]
fn all_port_counts_preserve_asymmetric_matrix_order_across_continuations() -> Result<()> {
    for n in 1..=TOUCHSTONE_PORTS {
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
        let independent = zams_solve::passive::touchstone64::parse_touchstone(&text, Some(n))?;
        assert_eq!(independent.ports(), n);
        assert_eq!(independent.samples()[0].s, data.scattering);
        for (k, z) in data.scattering.into_iter().enumerate() {
            assert_eq!(z, Z::new(k as f64, -(k as f64)));
        }
    }
    let wide = format!("# Hz S RI\n1{}", " 0 0".repeat(65 * 65));
    for n in [0, TOUCHSTONE_PORTS + 1] {
        let e = parse::read(&wide, n).err().unwrap().to_string();
        assert_eq!(e, "expected .s1p through .s64p");
    }
    Ok(())
}

#[test]
fn canonical_64_port_v2_round_trip_is_bit_exact_and_fit_width_is_reported() -> Result<()> {
    let n = TOUCHSTONE_PORTS;
    let mut text =
        format!("[Version] 2.0\n# GHz S MA R 75\n[Number of Ports] {n}\n[Number of Frequencies] 2\n[Network Data]\n");
    for f in [1, 2] {
        write!(&mut text, "{f}")?;
        for k in 0..n * n {
            let magnitude = if k % (n + 1) == 0 { 0.5 } else { 1e-3 };
            write!(&mut text, " {magnitude} {}", (k * f) % 360)?;
            if k % 4 == 3 {
                text.push('\n');
            }
        }
    }
    text.push_str("[End]\n");
    let data = parse::read(&text, n)?;
    assert_eq!(data.hz, [1e9, 2e9]);
    assert_eq!(data.references, vec![75.; n]);
    let canonical = data.to_string();
    let again = parse::read(&canonical, n)?;
    assert_eq!(again.scattering, data.scattering);
    assert_eq!(again.to_string(), canonical);
    let independent = zams_solve::passive::touchstone64::parse_touchstone(&canonical, Some(n))?;
    let samples = independent.samples();
    let matrices = data.scattering.chunks_exact(n * n);
    assert_eq!(samples.len(), matrices.len());
    for (sample, matrix) in samples.iter().zip(matrices) {
        assert_eq!(sample.s, matrix);
    }

    assert!(check_fit_ports(zams_solve::passive::MAX_PORTS).is_ok());
    let e = check_fit_ports(33).err().unwrap().to_string();
    assert_eq!(
        e,
        r#"nport causal fit supports at most 32 ports, got 33: {"code":"nport_ports","ports":33,"limit":32}"#
    );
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
fn oversized_touchstone_files_are_rejected_before_decoding() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("large.s64p");
    fs::File::create(&path)?.set_len(MAX_TOUCHSTONE_BYTES + 1)?;
    let instance = Instance {
        clip: false,
        name: "y1".into(),
        multiplier: 1.,
        file: path.clone(),
        pins: vec!["0".into(); 128],
        origin: SourceLine {
            file: dir.0.join("circuit.sp").into(),
            line: 2,
        },
    };
    let campaign = crate::cards::CampaignSources::default();
    for sources in [None, Some(&campaign)] {
        let error = Cache::default()
            .load(&instance, &path, sources, false)
            .err()
            .unwrap();
        assert!(error.to_string().contains("exceeds 268435456 bytes"));
    }
    Ok(())
}

#[test]
fn touchstone_campaign_limit_counts_original_bytes_on_cache_hits() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("one.s1p");
    let input = "\u{feff}# Hz S RI\n0 .25 0";
    fs::write(&path, input)?;
    let campaign = crate::cards::CampaignSources::default();
    let size = input.len() as u64;
    let (text, _) = campaign.load_limited(&path, Some(size))?;
    assert_eq!(*text, "# Hz S RI\n0 .25 0");
    let error = campaign.load_limited(&path, Some(size - 1)).unwrap_err();
    assert_eq!(error.kind(), std::io::ErrorKind::InvalidData);
    Ok(())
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
                clip: false,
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
            None,
            false,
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
                .map(|data| data.hz)
        };
        assert_eq!(sample("0", "1")?, [1e10]);
        for (a, b) in [("-1", "1"), ("1", "1"), ("2", "1"), ("1", "1e308")] {
            let err = sample(a, b).expect_err("invalid noise sweep");
            assert!(err.to_string().contains("noise frequencies"), "{err}");
        }
    }
    Ok(())
}

fn assert_bits(actual: Z, expected: Z) {
    assert_eq!(
        (actual.re.to_bits(), actual.im.to_bits()),
        (expected.re.to_bits(), expected.im.to_bits()),
        "{actual:?} != {expected:?}"
    );
}

#[test]
fn polar_axes_zero_and_extreme_magnitudes() -> Result<()> {
    for encoding in [Encoding::Ma, Encoding::Db] {
        for value in [
            Z::new(0., 0.),
            Z::new(-0., 0.),
            Z::new(0., -0.),
            Z::new(-0., -0.),
            Z::new(-1., -0.),
            Z::new(0., 1.),
            Z::new(0., -1.),
            Z::new(f64::MAX, 0.),
            Z::new(f64::from_bits(1), 0.),
        ] {
            let (a, b) = encoding.pair(value);
            let text = format!("# Hz S {}\n1 {a:e} {b:e}", encoding.name());
            assert_bits(parse::read(&text, 1)?.scattering[0], value);
        }
        let (a, b) = encoding.pair(Z::new(0.3, -0.4));
        let z = encoding.decode(a, b)?;
        assert!((z - Z::new(0.3, -0.4)).abs() < 1e-15);
    }
    let data = parse::read("# Hz S MA\n0 2 450\n1 3 270\n2 4 -540\n3 5 -360", 1)?;
    for (actual, expected) in data.scattering.into_iter().zip([
        Z::new(0., 2.),
        Z::new(0., -3.),
        Z::new(-4., -0.),
        Z::new(5., -0.),
    ]) {
        assert_bits(actual, expected);
    }
    Ok(())
}

#[test]
fn mixed_modes_preserve_polarity_cross_terms_and_physical_references() -> Result<()> {
    // Rows/columns are C31, S2, D31. Port 1 has negative differential polarity.
    let text = "! comment [End]\r\n[vErSiOn] 2.1! ignored\r# MHz S RI R 90\n\
        [Number of Ports] 3\n[Number of Frequencies] 2\n\
        [Mixed-Mode Order] ! wrapped\nc3,1\tS2\r! d1,2\r\n# ignored\nd3,1\n\
        [Reference]\n25 ! 70\n75 25\n[Network Data]\n\
        1 1 0 2 0 3 0\n4 0 5 0 6 0 7 0 8 0 9 0 ! 9 9\n\
        2 0 1 0 2 0 3 0 4 0 5 0 6 0 7 0 8 0 9\n[End]! trailing";
    for version in ["2.0", "2.1"] {
        let input = text.replace("2.1", version);
        let data = parse::read(&input, 3)?;
        assert!(data.to_string().starts_with(
            "! comment [End]\n! ignored\n! wrapped\n! d1,2\n! 70\n! 9 9\n! trailing\n[Version]"
        ));
        assert_stable(&data)?;
        assert_eq!(data.hz, [1e6, 2e6]);
        assert_eq!(data.references, [25., 75., 25.]);
        let k = std::f64::consts::FRAC_1_SQRT_2;
        let expected = [0., -6. * k, -6., -2. * k, 5., 10. * k, -2., 10. * k, 10.];
        for (i, v) in expected.into_iter().enumerate() {
            assert_eq!(data.scattering[i], Z::new(v, 0.));
            assert_eq!(data.scattering[i + 9], Z::new(0., v));
        }
    }
    Ok(())
}

#[test]
fn mixed_two_port_order_and_modal_y_z_normalization() -> Result<()> {
    for (order, values) in [("12_21", "1 0 2 0 3 0 4 0"), ("21_12", "1 0 3 0 2 0 4 0")] {
        let text = format!(
            "[Version] 2.1\n# Hz S RI\n[Number of Ports] 2\n\
            [Two-Port Data Order] {order}\n[Number of Frequencies] 1\n\
            [Mixed-Mode Order] D1,2 C1,2\n[Network Data]\n0 {values}\n[End]"
        );
        assert_eq!(
            parse::read(&text, 2)?.scattering,
            [5., 1., 2., 0.].map(|x| Z::new(x, 0.))
        );
    }
    // Each modal impedance equals its reference, except for the differential
    // port (three times its reference, giving a reflection of +1/2).
    for (parameter, values) in [
        ("Z", "25 0 0 0 0 0 75 0 0 0 300 0"),
        (
            "Y",
            "0.04 0 0 0 0 0 0.013333333333333334 0 0 0 0.0033333333333333335 0",
        ),
    ] {
        let text = format!("[Version] 2.1\n# Hz {parameter} RI\n[Number of Ports] 3\n\
            [Reference] 50 75 50\n[Number of Frequencies] 1\n\
            [Mixed-Mode Order] C1,3 S2 D1,3\n[Matrix Format] Upper\n[Network Data]\n0 {values}\n[End]");
        let data = parse::read(&text, 3)?;
        assert_stable(&data)?;
        for (z, want) in data
            .scattering
            .iter()
            .zip([0.25, 0., -0.25, 0., 0., 0., -0.25, 0., 0.25])
        {
            assert!((*z - Z::new(want, 0.)).abs() < 1e-15, "{parameter}: {z:?}");
        }
    }
    Ok(())
}

#[test]
fn malformed_port_maps_and_references_fail_before_data() {
    let text = "[Version] 2.1\n# Hz S RI\n[Number of Ports] 4\n[Number of Frequencies] 1\n\
        [Mixed-Mode Order] D1,2 C1,2 S3 S4\n[Reference] 50 50 75 25\n[Network Data]\n\
        0 1 0 2 0 3 0 4 0 5 0 6 0 7 0 8 0 9 0 10 0 11 0 12 0 13 0 14 0 15 0 16 0\n[End]";
    assert!(parse::read(text, 4).is_ok());
    for map in [
        "",
        "D1,2 C1,2 S3",
        "D1,2 C1,2 S3 S4 S5",
        "D1,2 D1,2 S3 S4",
        "C1,2 C1,2 S3 S4",
        "D1,2 C2,1 S3 S4",
        "D1,2 C1,3 S3 S4",
        "D1,2 C1,2 S2 S4",
        "D1,2 C1,2 D2,3 C2,3",
        "S1 S2 S2 S4",
        "D1,1 C1,1 S3 S4",
        "D0,2 C0,2 S3 S4",
        "S1 S2 S3 S5",
        "D1,,2 C1,2 S3 S4",
        "D1, 2 C1,2 S3",
        "D1,2 C1,2 S3,4 S4",
        "S+1 S2 S3 S4",
        "S1 S2 A3 S4",
        "S1 S2 S3 S999999999999999999999999",
        "S1 S2 S3 中",
        "S1 S2 S3 S4\n[mixed-mode order] S1 S2 S3 S4",
    ] {
        let bad = text.replace("D1,2 C1,2 S3 S4", map);
        let err = parse::read(&bad, 4).err().expect(map);
        assert!(
            err.to_string()
                .to_ascii_lowercase()
                .contains("mixed-mode order"),
            "{map}: {err}"
        );
    }
    for refs in [
        "50 60 75 25",
        "50 50 75",
        "50 50 75 25 25",
        "50 50 0 25",
        "50 50 inf 25",
    ] {
        assert!(
            parse::read(&text.replace("50 50 75 25", refs), 4).is_err(),
            "{refs}"
        );
    }
}

fn assert_stable(data: &Samples<'_>) -> Result<()> {
    let text = data.to_string();
    let reread = parse::read(&text, data.references.len())?;
    assert_eq!(text, reread.to_string());
    assert_eq!(reread.hz.len(), data.hz.len());
    assert_eq!(reread.references.len(), data.references.len());
    assert_eq!(reread.scattering.len(), data.scattering.len());
    for (got, want) in reread
        .hz
        .iter()
        .zip(&data.hz)
        .chain(reread.references.iter().zip(&data.references))
    {
        assert_eq!(got.to_bits(), want.to_bits());
    }
    for (&got, &want) in reread.scattering.iter().zip(&data.scattering) {
        assert_bits(got, want);
    }
    Ok(())
}

#[test]
fn exact_ri_round_trip_all_versions_and_units() -> Result<()> {
    for n in 1..=8 {
        for version in [Version::Legacy, Version::V20, Version::V21] {
            for (unit, scale) in [("hz", 1.), ("KHz", 1e3), ("mHz", 1e6), ("Ghz", 1e9)] {
                let values = (0..2 * n * n)
                    .map(|i| {
                        let re = if i == 0 { -0. } else { 1. / i as f64 };
                        Z::new(re, -f64::from_bits(i as u64))
                    })
                    .collect::<Vec<_>>();
                let data = Samples {
                    source: "",
                    version,
                    references: (1..=n).map(|i| 50. + i as f64 / 7.).collect(),
                    hz: vec![-0., 1.125],
                    scattering: values,
                };
                let text = data
                    .to_string()
                    .replace("HZ", unit)
                    .replace('\n', "! # [End]\r\n");
                let parsed = parse::read(&text, n)?;
                assert!(parsed.version == version);
                assert_eq!(parsed.hz[1], 1.125 * scale);
                assert_eq!(parsed.hz[0].to_bits(), (-0f64).to_bits());
                assert_eq!(parsed.references, data.references);
                for (&a, b) in parsed.scattering.iter().zip(data.scattering) {
                    assert_bits(a, b);
                }
                assert_stable(&parsed)?;
            }
        }
    }
    Ok(())
}

#[test]
fn triangular_and_full_matrices_agree_with_multiple_pairs() -> Result<()> {
    for n in 1..=8 {
        let mut header = format!(
            "[Version] 2.1\n# kHz S RI\n[Number of Ports] {n}\n[Number of Frequencies] 1\n"
        );
        if n == 2 {
            header.push_str("[Two-Port Data Order] 21_12\n");
        }
        let mut order = String::from("[Mixed-Mode Order]");
        // Differential modes first, then any unpaired port, then common
        // modes in reverse order. Adjacent rows need not share a pair.
        for i in 1..=n / 2 {
            write!(order, " D{},{}", n + 1 - i, i)?;
        }
        if n % 2 == 1 {
            write!(order, " S{}", n / 2 + 1)?;
        }
        for i in (1..=n / 2).rev() {
            write!(order, " C{},{}", n + 1 - i, i)?;
        }
        for modes in ["", &order] {
            let mut full = None;
            for layout in ["Full", "Lower", "Upper"] {
                let mut text =
                    format!("{header}{modes}\n[Matrix Format] {layout}\n[Network Data]\n1");
                for i in 0..n {
                    for j in 0..n {
                        if (layout == "Lower" && i < j) || (layout == "Upper" && j < i) {
                            continue;
                        }
                        let v = i.max(j) * n + i.min(j) + 1;
                        write!(text, " {v} -{v}")?;
                    }
                    text.push_str(" ! row\n");
                }
                text.push_str("[End]");
                let data = parse::read(&text, n)?;
                assert_stable(&data)?;
                if let Some(expected) = &full {
                    assert_eq!(&data.scattering, expected, "{n} {modes} {layout}");
                } else {
                    full = Some(data.scattering);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn actual_sp_export_is_byte_stable_through_ri_readback() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let deck = dir.0.join("ports.sp");
    for n in 1..=8 {
        let mut source = String::from("Asymmetric network\n.sp lin 2 1k 2k 0\n");
        for p in 1..=n {
            writeln!(source, "P{p} n{p} 0\nR{p} n{p} 0 {}", 50 * p)?;
        }
        if n > 1 {
            writeln!(source, "Gforward n{n} 0 n1 0 -0.01")?;
        }
        fs::write(&deck, source)?;
        let path = dir.0.join(format!("out.s{n}p"));
        crate::analysis::run(
            "sp",
            vec![
                "--netlist".into(),
                deck.display().to_string(),
                "--touchstone".into(),
                path.display().to_string(),
            ],
        )?;
        let text = fs::read_to_string(path)?;
        let data = parse::read(&text, n)?;
        assert_eq!(data.hz, [1e3, 2e3]);
        if n > 1 {
            assert!(data.scattering[(n - 1) * n].re > 0.);
            assert_eq!(data.scattering[n - 1], Z::default());
        }
        assert_eq!(text, data.to_string());
    }
    Ok(())
}

#[test]
fn reject_malformed_header_boundaries_counts_and_options() {
    let text = "[Version] 2.1\n# Hz S RI R 50\n[Number of Ports] 2\n\
        [Two-Port Data Order] 12_21\n[Number of Frequencies] 1\n[Reference] 50 75\n\
        [Matrix Format] Lower\n[Network Data]\n1 1 0 2 0 3 0\n[End]";
    assert!(parse::read(text, 2).is_ok());
    for (from, to) in [
        ("[Version] 2.1", "[Version]2.1"),
        ("2.1", "1.1"),
        ("2.1", "2.10"),
        ("2.1", "2.1\n[Version] 2.1"),
        ("# Hz S RI R 50", ""),
        ("Hz", "Hz MHz"),
        ("S RI", "S Y RI"),
        ("RI", "MA RI"),
        ("R 50", "R 50 75"),
        ("R 50", "R 50 R 25"),
        ("Ports] 2", "Ports]2"),
        ("Ports] 2", "Ports] 2\n[Number of Ports] 2"),
        ("[Two-Port Data Order] 12_21", ""),
        ("12_21", "12_12"),
        ("12_21", "12_21\n[Two-Port Data Order] 21_12"),
        (
            "Frequencies] 1",
            "Frequencies] 1\n[Number of Noise Frequencies] 0",
        ),
        (
            "Frequencies] 1",
            "Frequencies] 1\n[Number of Noise Frequencies] 1",
        ),
        ("Reference] 50 75", "Reference] 50 75\n[reference] 50 75"),
        ("[Matrix Format] Lower", "[Matrix Format]Lower"),
        ("Lower", "Lower\n[MaTrIx Format] Upper"),
        ("Lower", "Diagonal"),
        ("Lower", "Lower Full"),
        ("[Network Data]", "[Network Data] 1"),
        ("[Network Data]", "[Begin Information]\n[Network Data]"),
        (
            "[Network Data]",
            "[Begin Information]\n[Begin Information]\n[End Information]\n[Network Data]",
        ),
        ("[End]", "[Noise Data]\n[End]"),
        ("[End]", "[End]\n[End]"),
    ] {
        assert!(
            parse::read(&text.replace(from, to), 2).is_err(),
            "{from} -> {to}"
        );
    }
    for options in [
        "R",
        "R 50 75",
        "R 50 75 25 10",
        "R 50 75 25 RI",
        "R -0",
        "R 1e-320",
        "R NaN",
    ] {
        let file = format!("# Hz S {options}\n0 {}", "0 0 ".repeat(9));
        assert!(parse::read(&file, 3).is_err(), "{options}");
    }
    for hz in ["-1", "1e300", "Inf", "NaN"] {
        assert!(parse::read(&format!("# GHz S RI\n{hz} 0 0"), 1).is_err());
    }
}

#[test]
fn mixed_equal_diagonals_avoid_intermediate_overflow() -> Result<()> {
    let text = format!(
        "[Version] 2.1\n# Hz S RI\n[Number of Ports] 2\n\
        [Two-Port Data Order] 21_12\n[Number of Frequencies] 1\n\
        [Mixed-Mode Order] D2,1 C2,1\n[Matrix Format] Lower\n[Network Data]\n\
        0 {0:e} 0 0 0 {0:e} 0\n[End]",
        f64::MAX
    );
    let data = parse::read(&text, 2)?;
    let max = Z::new(f64::MAX, 0.);
    assert_eq!(data.scattering, [max, Z::default(), Z::default(), max]);
    assert_stable(&data)
}
