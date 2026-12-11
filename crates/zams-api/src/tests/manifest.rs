use crate::*;

const OPTIONS: &str = "[ams]\ntick_sec = 1.0e-9\na2d_tick = 'floor'\nloop_limit = 2_000\n";
const ADC: &str = r##"[[boundary]]
name = "a#1" # '#' inside the name survives
hier_path = 'top.adc'
direction = "e2l"
domain = "power\"#1"
partition = 3
coupling = 'pin4'
bit_range = "9:0"
strength = [3, 7]
"##;
const DAC: &str = "[[boundary]]\nname='dac'\nhier_path='top.dac'\ndirection='l2e'\n";

#[test]
fn parses_typed_content_and_defaults() {
    let m = AmsManifest::parse(&format!("{OPTIONS}{ADC}{DAC}")).unwrap();
    assert_eq!(m.tick_sec, Some(1e-9));
    assert_eq!(m.a2d_tick, A2dTick::Floor);
    assert_eq!(m.loop_limit, 2000);
    assert_eq!(
        m.boundaries[0],
        Boundary {
            name: "a#1".into(),
            hier_path: "top.adc".into(),
            direction: Direction::E2l,
            domain: Some("power\"#1".into()),
            partition: 3,
            coupling: Coupling::Pin4,
            bit_range: Some((9, 0)),
            strength: Some((3, 7)),
        }
    );
    let b = &m.boundaries[1];
    assert_eq!(
        (b.partition, b.coupling, b.bit_range, b.strength, &b.domain),
        (0, Coupling::Lumped, None, None, &None)
    );
    let d = AmsManifest::parse("# no boundaries").unwrap();
    assert_eq!(
        (d.tick_sec, d.a2d_tick, d.loop_limit),
        (None, A2dTick::Nearest, 1024)
    );
}

#[test]
fn hash_uses_all_semantic_fields_in_canonical_order() {
    let hash = |s: &str| AmsManifest::parse(s).unwrap().content_hash();
    let original = format!("{OPTIONS}{ADC}{DAC}");
    let reordered = format!("\n{DAC}\n# comment\n{ADC}{OPTIONS}")
        .replace("\"9:0\"", "[9, 0]")
        .replace("1.0e-9", "1E-09")
        .replace("2_000", "2000")
        .replace("[ams]", "[ ams ]")
        .replace("[[boundary]]", "[[ boundary ]]");
    assert_eq!(hash(&original), hash(&reordered));
    for (old, new) in [
        ("1.0e-9", "1e-8"),
        ("2_000", "2"),
        ("floor", "nearest"),
        ("a#1", "a#2"),
        ("top.adc", "top.ad"),
        ("e2l", "real_sense"),
        ("power", "vdd"),
        ("partition = 3", "partition = 2"),
        ("pin4", "sense"),
        ("9:0", "0:9"),
        ("3, 7", "7, 3"),
    ] {
        assert_ne!(hash(&original), hash(&original.replace(old, new)), "{old}");
    }
    assert_eq!(
        hash(DAC),
        hash(&format!("{DAC}coupling='lumped'\npartition=0"))
    );
}

#[test]
fn errors_report_the_offending_line() {
    for (s, line) in [
        ("[[other]]".into(), 1),
        ("name='stray'".into(), 1),
        ("[ams]\nloop_limit = 1\nloop_limit=2".into(), 3),
        ("[ams]\nfoo=1".into(), 2),
        ("[ams]\nmissing equals".into(), 2),
        ("[ams]\na2d_tick='round'".into(), 2),
        ("[ams]\ntick_sec=nan".into(), 2),
        ("[ams]\ntick_sec=-2".into(), 2),
        ("[ams]\n[ams]".into(), 2),
        ("[ams]\nloop_limit=4294967296".into(), 2),
        ("[ams]\ntick_sec=1__0".into(), 2),
        (DAC.replace("name='dac'", "name='unterminated"), 2),
        (DAC.replace("name='dac'", "name='dac' xyz"), 2),
        (DAC.replace("direction='l2e'", ""), 1),
        (DAC.replace("hier_path='top.dac'", ""), 1),
        (DAC.replace("name='dac'", ""), 1),
        (DAC.replace("l2e", "digital"), 4),
        (format!("{DAC}{DAC}"), 5),
        (format!("{DAC}strength=[1,256]"), 5),
        (format!("{DAC}bit_range=[1,2,3]"), 5),
        (format!("{DAC}coupling='invalid'"), 5),
        (format!("{DAC}bits=2"), 5),
    ] {
        let err = AmsManifest::parse(&s).unwrap_err();
        assert!(
            matches!(err, AmsError::Manifest { line: n, .. } if n == line),
            "{s}: {err}"
        );
        assert!(err.to_string().contains(&format!("line {line}:")));
    }
}
