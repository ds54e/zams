#[cfg(test)]
use super::{
    snapshot::{columns, noise_power, AnalysisKind, Deck, Error},
    FileKind, Plot, RawAnalysis,
};
#[cfg(test)]
use crate::Result;
#[cfg(test)]
use std::{collections::BTreeMap, path::Path};

#[test]
fn embedded_rejects_malformed_sp_rows() {
    use super::Sample::{Complex, Real};
    let plot = |samples| Plot {
        file: Default::default(),
        kind: FileKind::Npy,
        append: false,
        control_case: None,
        title: String::new(),
        analysis: RawAnalysis::Sp(1),
        dc_label: None,
        encoding: super::Encoding::Binary,
        labels: vec!["s_1_1".into()],
        nodes: vec![],
        bias: None,
        values: vec![],
        coordinates: BTreeMap::new(),
        samples,
        data: None,
        custom: None,
    };
    for samples in [
        vec![Real(1.), Complex(2., 3.), Real(4.)],
        vec![Real(1.), Real(2.)],
        vec![Complex(1., 0.), Complex(2., 3.)],
    ] {
        assert!(matches!(columns(vec![plot(samples)]), Err(Error::Solve(_))));
    }
}

#[test]
fn embedded_repeated_frequency_adds_zero_noise_power() {
    assert_eq!(noise_power([1e3, 1e3], 1e-18, 2e-18), 0.);
    assert_eq!(noise_power([1e3, 1e3], 2e-18, 1e-18), 0.);
}

#[test]
fn embedded_rejects_resolved_external_engines() -> Result<()> {
    let source = "MOS\nM1 d g 0 0 nch l=1u w=2u\n.model nch nmos level=54\n.op\n.end";
    let mut deck = zams_solve::parse_spice_str(source, None)?;
    assert!(!crate::pdk::required_engines(&deck).is_empty());
    assert!(matches!(
        Deck::parse(source, None),
        Err(Error::Unsupported(_))
    ));

    // The parser requires a model for M1. Remove it after parsing to check
    // that the instance alone currently selects no engine.
    assert!(deck.models.remove("nch").is_some());
    assert!(crate::pdk::required_engines(&deck).is_empty());
    Ok(())
}

#[test]
fn embedded_rf_refuses_external_inputs_before_loading() -> Result<()> {
    for (kind, cards) in [
        (AnalysisKind::Sp, "P1 a 0\nP2 b 0\n.sp lin 3 1k 3k 0"),
        (
            AnalysisKind::Noise,
            "V1 a 0 ac 1\n.noise v(b) V1 lin 3 1k 3k",
        ),
    ] {
        let deck =
            |extra: &str| format!("RF\n.param ext=0\nRa a b 50\nRb b 0 50\n{extra}\n{cards}\n.end");
        for path in [None, Some(Path::new("rf.sp"))] {
            assert!(matches!(
                Deck::parse(&deck(".lib absent.lib tt"), path),
                Err(Error::Unsupported(_))
            ));
        }
        let model = "M1 b a 0 0 nch l=1u w=2u\n.model nch nmos level=54";
        assert!(matches!(
            Deck::parse(&deck(model), None),
            Err(Error::Unsupported(_))
        ));
        let network = ".if (ext>0)\nYload b 0 nport file=\"absent.s1p\"\n.endif";
        let parsed = Deck::parse(&deck(network), None)?;
        assert!(matches!(
            parsed.run(kind, 1, &BTreeMap::from([("ext".into(), 1.)]), None),
            Err(Error::Unsupported(_))
        ));
        parsed.run(kind, 1, &BTreeMap::new(), None)?;
    }
    Ok(())
}

#[test]
fn embedded_integrates_each_noise_curve_independently() -> Result<()> {
    let deck = Deck::parse(
        "noise\n.param r=1k\nI1 0 out ac 1\nR1 out 0 {r}\n.step param r list 1k 2k\n.noise v(out) I1 lin 3 1k 3k\n.end",
        None,
    )?;
    let columns: BTreeMap<_, _> = deck
        .run(AnalysisKind::Noise, 1, &BTreeMap::new(), None)?
        .into_iter()
        .collect();
    assert_eq!(
        columns["frequency_hz"],
        [1000., 2000., 3000., 1000., 2000., 3000.]
    );
    for (spectrum, integrated) in [
        ("output_psd", "onoise_total"),
        ("input_psd", "inoise_total"),
    ] {
        for start in [0, 3] {
            assert_eq!(columns[integrated][start], 0.);
            let rms = (2000. * columns[spectrum][start]).sqrt();
            assert!(rms > 0.);
            assert_eq!(columns[integrated][start + 2], rms);
        }
    }
    // Unit 1/f noise integrates to ln(f2/f1).
    assert_eq!(noise_power([1., 10.], 1., 0.1), 10f64.ln());
    Ok(())
}
