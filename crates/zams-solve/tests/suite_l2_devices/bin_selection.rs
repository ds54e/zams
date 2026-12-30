use std::path::Path;
use zams_solve::{parse_spice_str, Result, SourceLine, SpiceLine, SpiceTemplate};

fn template(cards: &str) -> Result<SpiceTemplate> {
    SpiceTemplate::from_lines(
        cards
            .lines()
            .enumerate()
            .map(|(i, text)| SpiceLine {
                text: text.trim().into(),
                source: Some(SourceLine {
                    file: Path::new("bins.sp").into(),
                    line: i + 1,
                }),
            })
            .collect(),
    )
}

#[test]
fn scoped_families_select_per_instance_and_sweep_point() -> Result<()> {
    let cards = ".step param width list 1u 2u
        .subckt parent p edge=2u
        .subckt leaf q length=1u
        M1 q 0 0 0 MOS L={length} W={width}
        .ends
        Xa p leaf
        Xb p leaf length={edge}
        .model MOS.10 native (LMIN={edge} LMAX=3u WMIN=1u WMAX=3u gain=10)
        .model mos.3 native LMIN=1u LMAX={edge} WMIN=2u WMAX=3u gain=3
        .model mos.1 native LMIN=1u LMAX={edge} WMIN=1u WMAX=2u gain=1 file=\"card.dat\"
        .ends
        Xleft a parent
        Xright b parent
        Ntop a 0 mos L=1u W=1u
        Nexplicit a 0 mos.42
        Nordinary a 0 exact.5
        .model mos.42 native LMIN=1u LMAX=2u WMIN=1u WMAX=2u gain=42
        .model exact.5 native gain=5";
    let repeated = cards.replace(
        ".model MOS.10",
        ".model mos.10 native lmin=1u lmax=3u wmin=1u wmax=3u gain=0\n.model MOS.10",
    );
    let err = template(&repeated)?.point(0).unwrap_err().to_string();
    assert!(err.contains("bins.sp:9: duplicate .model mos.10"), "{err}");
    assert!(err.contains("first defined at bins.sp:8"), "{err}");
    let template = template(cards)?;
    for (point, short) in ["1", "3"].iter().enumerate() {
        for deck in [template.point(point)?, template.point_flat(point)?] {
            let elements = deck.elements();
            let selected: Vec<_> = elements.iter().map(|e| e.args[0].as_str()).collect();
            assert_eq!(
                selected,
                [
                    format!("xleft.mos%2e{short}"),
                    "xleft.mos%2e10".into(),
                    format!("xright.mos%2e{short}"),
                    "xright.mos%2e10".into(),
                    "mos%2e42".into(),
                    "mos%2e42".into(),
                    "exact%2e5".into(),
                ]
            );
            assert_eq!(elements[0].nodes, ["a", "0", "0", "0"]);
            assert_eq!(
                elements[0].args[1..],
                [
                    "l",
                    "0.000001",
                    "w",
                    if point == 0 { "0.000001" } else { "0.000002" }
                ]
            );
            let card = &deck.models["xleft.mos%2e1"];
            // Bin selection consumes the bounds only. Neither operand has
            // a declared type until the native provider is selected.
            assert!(card.numeric.is_empty());
            assert_eq!(
                card.strings,
                [
                    ("gain".into(), "1".into()),
                    ("file".into(), "card.dat".into())
                ]
            );
        }
    }
    Ok(())
}

#[test]
fn exact_names_parent_members_and_outer_edges() -> Result<()> {
    let t = template(
        ".model mos.1 native lmin=0 lmax=1 wmin=0 wmax=2
        .model mos.2 native lmin=1 lmax=2 wmin=0 wmax=2
        .subckt cell d
        .model mos.1 native lmin=0 lmax=1 wmin=0 wmax=3
        M1 d 0 mos l=0.5 w=3
        M2 d 0 mos l=1 w=1
        M3 d 0 mos l=2 w=1
        .ends
        X1 d cell
        Mtop d 0 mos l=2 w=2
        .model plain native
        .model plain.1 native lmin=0 lmax=1 wmin=0 wmax=1
        Mexact d 0 plain",
    )?;
    for deck in [t.point(0)?, t.point_flat(0)?] {
        let elements = deck.elements();
        assert_eq!(
            elements
                .iter()
                .map(|e| e.args[0].as_str())
                .collect::<Vec<_>>(),
            ["x1.mos%2e1", "mos%2e2", "mos%2e2", "mos%2e2", "plain"]
        );
    }
    Ok(())
}

#[test]
fn geometry_errors_report_instance_line_in_either_expansion() -> Result<()> {
    for (geometry, diagnostic) in [
        ("L=2 W=1", "bin overlap"),
        ("L=4.01 W=1", "bin gap"),
        ("L=1 W=2.01", "bin gap"),
        ("W=1", "missing l"),
        ("L=1", "missing w"),
    ] {
        let cards = format!(
            ".model nch.1 native lmin=1 lmax=3 wmin=1 wmax=2
            .model nch.2 native lmin=2 lmax=4 wmin=1 wmax=2
            .subckt cell d
            N1 d 0 nch {geometry}
            .ends
            X1 p cell"
        );
        let t = template(&cards)?;
        for result in [t.point(0), t.point_flat(0)] {
            let err = result.unwrap_err().to_string();
            assert!(
                err.contains("bins.sp:4") && err.contains(diagnostic) && err.contains("nch"),
                "{err}"
            );
        }
    }
    Ok(())
}

#[test]
fn malformed_bin_metadata_reports_model_line() {
    for (attrs, diagnostic) in [
        ("lmin=1 lmax=2 wmin=1", "WMAX"),
        ("lmin=2 lmax=2 wmin=1 wmax=2", "invalid bin bounds"),
        (
            "lmin=1 lmax=2 wmin=1 wmax=unknown",
            "undefined parameter unknown",
        ),
        (
            "lmin=1 lmax=2 wmin=1 wmax=2 LMIN=0",
            ".model example.2: duplicate model parameter lmin",
        ),
    ] {
        let err = parse_spice_str(&format!("title\n.model example.2 native {attrs}"), None)
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("<input>:2") && err.contains(diagnostic),
            "{err}"
        );
    }
}

#[allow(unused_imports)]
use crate::osdi_dir;

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn automatic_bins_stamp_the_same_currents_as_explicit_members() -> Result<()> {
    let library = osdi_dir::osdi_dir().join("oracle/osdi/mos1_smoke.osdi");
    let cards = format!(
        "pre_osdi {}
        .model nch.1 mos1_smoke lmin=0 lmax=1u wmin=0 wmax=5u vto=0.25
        .model nch.2 mos1_smoke lmin=1u lmax=2u wmin=0 wmax=5u vto=0.65
        .subckt cell d g length=0.5u
        M1 d g 0 0 nch w=2u l={{length}}
        .ends
        Xa a g cell
        Xb b g cell length=1u
        Nrefa refa g 0 0 nch.1 w=2u l=0.5u
        Nrefb refb g 0 0 nch.2 w=2u l=1u
        Vg g 0 1
        Va a 0 1
        Vb b 0 1
        Vrefa refa 0 1
        Vrefb refb 0 1",
        library.display()
    );
    let t = template(&cards)?;
    for deck in [t.point(0)?, t.point_flat(0)?] {
        // The library is the repository's MOS oracle fixture.
        let circuit = unsafe { deck.build_circuit()? };
        let x = circuit.dc(0., &zams_solve::linear::Backend::Auto)?;
        let current = |name| x[circuit.branch(name).unwrap().0];
        assert_eq!(current("va"), current("vrefa"));
        assert_eq!(current("vb"), current("vrefb"));
        assert!(current("va") < current("vb") && current("vb") < 0.);
    }
    Ok(())
}

#[test]
fn outer_edges_follow_the_active_length_and_width_ranges() -> Result<()> {
    let t = template(
        ".model nch.1 native lmin=0 lmax=1 wmin=0 wmax=3
        .model nch.2 native lmin=1 lmax=3 wmin=0 wmax=1
        .model nch.3 native lmin=1 lmax=2 wmin=1 wmax=2
        Mshort d 0 nch l=1 w=2.5
        Mwide d 0 nch l=2.5 w=1
        Mshared d 0 nch l=1 w=1
        Mcorner d 0 nch l=2 w=2",
    )?;
    for deck in [t.point(0)?, t.point_flat(0)?] {
        let names: Vec<_> = deck.elements().iter().map(|e| e.args[0].as_str()).collect();
        assert_eq!(names, ["nch%2e1", "nch%2e2", "nch%2e3", "nch%2e3"]);
    }
    Ok(())
}

#[test]
fn gf180_section_aliases_and_scaled_bin_edges() -> Result<()> {
    let src = "GF180 bins
.param fnoicor=1 sw_stat_mismatch=0
.lib 'tests/support/gf180_bins.lib' TYPICAL
.options scale=1u
Xn d g gnd 0 GF180MCU_FD_PR__NFET_03V3 w=2 l=.28 nf=2
Xp d g gnd 0 pfet_03v3 w=2 l=.28 nf=2
Mshort d g 0 0 nfet_06v0 l=.6 w=1
Mlong d g 0 0 nmos_6p0 l=.7 w=1";
    let deck = parse_spice_str(src, None)?;
    let elements = deck.elements();
    assert_eq!(elements[0].name, "xn.m0");
    assert_eq!(elements[0].args[0], "nmos_3p3%2e0");
    assert_eq!(elements[1].nodes, ["d", "g", "0", "0"]);
    assert_eq!(elements[1].args[0], "pmos_3p3%2e0");
    assert_eq!(elements[2].args[0], "nmos_6p0%2e1");
    assert_eq!(elements[3].args[0], "nmos_6p0%2e0");
    assert!(deck.models["nmos_3p3%2e0"]
        .numeric
        .contains(&("vth0".into(), 0.7)));
    for (section, reason) in [
        ("cyclic", "cyclic include"),
        ("missing", "missing .lib section"),
    ] {
        let err = parse_spice_str(&src.replace("TYPICAL", section), None).unwrap_err();
        assert!(err.to_string().contains(reason), "{err}");
    }
    Ok(())
}

#[test]
fn dotted_release_is_preserved_when_rebinding_a_compiled_bsim4_bin() -> Result<()> {
    for release in ["4.5.0", "\"4.5.0\""] {
        let cards = template(&format!(
            ".step param z list -1 1
             .model dut.1 bsim4_ecl level=54 version={release} lmin=0 lmax=2u wmin=0 wmax={{2u+z*1n}} vth0={{0.4+z*0.01}} type=1
             .model dut.2 bsim4_ecl level=54 lmin=0 lmax=2u wmin={{2u+z*1n}} wmax=4u type=1
             M1 d g 0 0 dut l=1u w=2u"
        ))?;
        assert_eq!(cards.point(0)?.elements()[0].args[0], "dut%2e2");
        let deck = cards.point(1)?;
        assert_eq!(deck.elements()[0].args[0], "dut%2e1");
        let card = &deck.models["dut%2e1"];
        assert_eq!(card.strings, [("version".into(), "4.5.0".into())]);
        assert_eq!(
            card.numeric,
            [
                ("level".into(), 54.),
                ("vth0".into(), 0.4 + 0.01),
                ("type".into(), 1.)
            ]
        );
    }
    Ok(())
}

#[test]
fn gf180_explicit_members_respect_exact_names_and_skip_rebinning() -> Result<()> {
    let cards = template(
        ".options scale=1u
         .model nmos_6p0.01 nmos level=54 lmin=.6u lmax=.7u wmin=.3u wmax=1u
         .model nmos_6p0.2 nmos level=54 lmin=.7u lmax=50u wmin=.3u wmax=1u
         .model nfet_06v0.2 nmos level=54
         .subckt row d
         X1 d g s 0 GF180MCU_FD_PR__NFET_06V0.01 l=.7 w=2 nf=2
         M2 d g s 0 nfet_06v0.2 l=.7 w=2 nf=2
         M3 d g s 0 GF180MCU_FD_PR__NFET_06V0 l=.7 w=2 nf=2
         .ends
         Xrow d row",
    )?;
    for deck in [cards.point(0)?, cards.point_flat(0)?] {
        let names: Vec<_> = deck.elements().iter().map(|e| e.args[0].as_str()).collect();
        assert_eq!(names, ["nmos_6p0%2e01", "nfet_06v0%2e2", "nmos_6p0%2e2"]);
    }
    Ok(())
}

#[test]
fn invalid_scaled_mos_geometry_cannot_select_a_zero_lower_edge() -> Result<()> {
    for (level, params, key) in [
        (49, "w=1 l=0", "l"),
        (8, "w=1e-320 l=1", "w"),
        (54, "w=1 l=1 nf=1.5 wnflag=0", "nf"),
        (54, "w=1 l=1 nf=1.5", "nf"),
    ] {
        let cards = template(&format!(
            ".model nch.1 nmos level={level} lmin=0 lmax=2u wmin=0 wmax=2u
             M1 d g 0 0 nch {params}
             .option scale=1u"
        ))?;
        for deck in [cards.point(0), cards.point_flat(0)] {
            let err = deck.unwrap_err().to_string();
            assert!(err.contains("bins.sp:2") && err.contains(key), "{err}");
        }
    }
    Ok(())
}
