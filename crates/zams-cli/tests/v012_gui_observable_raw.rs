//! The Xschem RAW cases use in-memory samples and OSDI metadata.
use std::{fs, path::PathBuf};
use zams_cli::test_support::wave;

#[path = "support/test_dir.rs"]
mod test_dir;

use std::collections::HashSet;
use wave::raw::{
    append_raw_plot_atomic, write_raw_plots_atomic, Encoding, Observable, RawAnalysis, RawPlot,
    Sample::{Complex, Real},
    Sweep,
};
use zams_osdi::{AbiVersion, ModelInfo, OpvarInfo};

struct Fixture(PathBuf);
impl Fixture {
    fn new() -> Self {
        Self(test_dir::create("observable-raw"))
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

#[derive(Debug, PartialEq)]
struct Decoded<'a> {
    title: &'a str,
    analysis: &'a str,
    flags: &'a str,
    variables: Vec<(&'a str, &'a str)>,
    rows: Vec<Vec<u64>>,
}

fn line<'a>(bytes: &mut &'a [u8]) -> &'a str {
    let end = bytes.iter().position(|&b| b == b'\n').unwrap();
    let (text, tail) = bytes.split_at(end);
    *bytes = &tail[1..];
    std::str::from_utf8(text).unwrap()
}

// Consume exactly the declared number of words. A second plot starts immediately
// after the last double, which can itself contain newline or other header bytes.
fn decode(mut bytes: &[u8], ascii: bool) -> Vec<Decoded<'_>> {
    let mut plots = Vec::new();
    while !bytes.is_empty() {
        let mut field = |prefix: &str| line(&mut bytes).strip_prefix(prefix).unwrap().trim_end();
        let title = field("Title: ");
        assert!(!field("Date: ").is_empty());
        assert!(field("Command: ").contains("ngspice"));
        let analysis = field("Plotname: ");
        let flags = field("Flags: ");
        let stride = match flags {
            "real" => 1,
            "complex" => 2,
            _ => panic!("invalid flags {flags}"),
        };
        let width: usize = field("No. Variables: ").parse().unwrap();
        let count: usize = field("No. Points: ").parse().unwrap();
        assert_eq!(line(&mut bytes), "Variables:");
        let mut names = HashSet::new();
        let mut variables = Vec::new();
        for i in 0..width {
            let fields = line(&mut bytes).split_whitespace().collect::<Vec<_>>();
            assert_eq!(fields.len(), 3);
            assert_eq!(fields[0], i.to_string());
            assert_eq!(fields[1], fields[1].to_ascii_lowercase());
            assert!(names.insert(fields[1]), "duplicate {}", fields[1]);
            variables.push((fields[1], fields[2]));
        }
        assert_eq!(line(&mut bytes), if ascii { "Values:" } else { "Binary:" });
        let mut rows = Vec::new();
        for i in 0..count {
            let mut row = Vec::new();
            if ascii {
                for col in 0..width {
                    let (index, value) = line(&mut bytes).split_once('\t').unwrap();
                    if col == 0 {
                        assert_eq!(index, i.to_string());
                    } else {
                        assert!(index.is_empty());
                    }
                    row.extend(
                        value
                            .split(',')
                            .map(|s| s.parse::<f64>().unwrap().to_bits()),
                    );
                    assert_eq!(row.len(), (col + 1) * stride);
                }
                assert_eq!(line(&mut bytes), "");
            } else {
                let (payload, tail) = bytes.split_at(8 * width * stride);
                row.extend(
                    payload
                        .as_chunks::<8>()
                        .0
                        .iter()
                        .copied()
                        .map(u64::from_le_bytes),
                );
                bytes = tail;
            }
            rows.push(row);
        }
        plots.push(Decoded {
            title,
            analysis,
            flags,
            variables,
            rows,
        });
    }
    plots
}

#[test]
fn parameter_types_and_wrappers_are_canonical_and_idempotent() {
    for (unit, params) in [
        ("current", "id ids ide ib ic ie ig is i"),
        ("voltage", "vth vdsat vdss vgs vds vbs vbe vbc vce vgt von"),
        ("conductance", "gm gds gmbs gmb"),
        (
            "capacitance",
            "cgg cgdo cgso cgdol cgsol cgs cgd cdd css cdb csb cgb cbg cbd cbs",
        ),
        ("notype", "ft rout vearly"),
    ] {
        for param in params.split_whitespace() {
            let raw = format!("@m1[{param}]");
            let expected = match unit {
                "current" => format!("i({raw})"),
                "voltage" => format!("v({raw})"),
                _ => raw.clone(),
            };
            let parsed = Observable::parse(&raw.to_uppercase()).unwrap();
            assert_eq!(parsed.canonical_name(), expected);
            assert_eq!(parsed.kind().as_str(), unit);
            assert_eq!(Observable::parse(&expected).unwrap(), parsed);
        }
    }
    for invalid in [
        "",
        "@",
        "@[i]",
        "@m1[]",
        "@m1[gm",
        "@m1[id]x",
        "@m1[id][gm]",
        "@m1[gm]#branch",
        "@m1][gm]",
        "v(@m1[vgs]",
        "i()",
        "#branch",
        "v(i(@m1[id]))",
        "@m1[g m]",
        "@m1[gm]\nVariables:",
        "@m..x1[id]",
        "v(v1#branch",
        "i(v1,v2)",
    ] {
        assert!(Observable::parse(invalid).is_err(), "{invalid:?}");
    }
}

#[test]
fn aliases_and_redundant_wrappers_normalize_before_writing() {
    for (input, canonical) in [
        ("V1#BRANCH", "i(v1)"),
        ("I(V1)", "i(v1)"),
        ("V(OUT,REF)", "v(out,ref)"),
        ("V(@R1[I])", "i(@r1[i])"),
        ("I(@M1[GM])", "@m1[gm]"),
        ("I(@M1[VON])", "v(@m1[von])"),
        ("@M1[custom_opvar]", "@m1[custom_opvar]"),
    ] {
        let parsed = Observable::parse(input).unwrap();
        assert_eq!(parsed.canonical_name(), canonical);
        assert_eq!(parsed, Observable::parse(canonical).unwrap());
    }
}

fn opvars(names: &[&str]) -> Vec<OpvarInfo> {
    names
        .iter()
        .map(|s| OpvarInfo {
            name: (*s).into(),
            units: None,
            description: None,
        })
        .collect()
}

fn model<'a>(name: &'a str, opvars: &'a [OpvarInfo]) -> ModelInfo<'a> {
    ModelInfo {
        name,
        version: AbiVersion::V0_4,
        descriptor_size: 0,
        uses_abstime: false,
        opvars,
        unsupported_extensions: &[],
    }
}

#[test]
fn bsim4_prefers_only_the_seven_native_opvars_and_falls_back_per_parameter() {
    for param in ["id", "vgs", "vds", "vbs", "cgg", "cgso", "cgdo"] {
        let obs = Observable::parse(&format!("@M.XM1.MSKY130_FD_PR__NFET_01V8[{param}]")).unwrap();
        let native = format!("ng_{param}");
        let vars = opvars(&[param, &native]);
        let resolve = |list| obs.resolve_opvar(model("BSIM4_ECL", list));
        if param == "id" {
            assert_eq!(resolve(&vars), Some("id"));
            assert_eq!(resolve(&vars[1..]), None);
        } else {
            assert_eq!(resolve(&vars), Some(native.as_str()));
            assert_eq!(resolve(&vars[1..]), Some(native.as_str()));
        }
        assert_eq!(resolve(&vars[..1]), Some(param));
        assert_eq!(resolve(&[]), None);
        assert_eq!(obs.resolve_opvar(model("PSP103VA", &vars)), Some(param));
        assert!(!obs.canonical_name().contains("ng_"));
    }
    let vars = opvars(&["ng_gm", "GM"]);
    let gm = Observable::parse("@m1[gm]").unwrap();
    assert_eq!(gm.resolve_opvar(model("bsim4_ecl", &vars)), Some("GM"));
    let vars = opvars(&["ID", "NG_ID"]);
    let id = Observable::parse("i(@m1[id])").unwrap();
    assert_eq!(id.resolve_opvar(model("bsim4_ecl", &vars)), Some("ID"));
    let branch = Observable::parse("id#branch").unwrap();
    assert_eq!(branch.resolve_opvar(model("bsim4_ecl", &vars)), None);
}

#[test]
fn psp103_channel_and_terminal_currents_never_alias() {
    let ids = Observable::parse("@N.XM1.NSG13_LV_NMOS[IDS]").unwrap();
    let ide = Observable::parse("I(@n.xm1.nsg13_lv_nmos[ide])").unwrap();
    assert_ne!(ids, ide);
    let vars = opvars(&["ids", "ide"]);
    let both = model("PSP103VA", &vars);
    assert_eq!(ids.resolve_opvar(both), Some("ids"));
    assert_eq!(ide.resolve_opvar(both), Some("ide"));
    assert_eq!(ids.resolve_opvar(model("PSP103VA", &vars[1..])), None);
    assert_eq!(ide.resolve_opvar(model("PSP103VA", &vars[..1])), None);
}

fn bits(row: &[f64]) -> Vec<u64> {
    row.iter().map(|v| v.to_bits()).collect()
}

#[test]
fn op_dc_ac_tran_atomic_and_appendwrite_round_trip() {
    let dir = Fixture::new();
    let path = dir.0.join("plots.raw");
    for encoding in [Encoding::Binary, Encoding::Ascii] {
        let plots = [
            RawPlot {
                title: "Bias",
                analysis: RawAnalysis::Op,
                encoding,
                signals: &[
                    "@M.XM1.MSKY130_FD_PR__NFET_01V8[VTH]",
                    "V(@M1[VDSAT])",
                    "I(@M1[ID])",
                    "@N.XM1.NSG13_LV_NMOS[IDS]",
                    "I(@N.XM1.NSG13_LV_NMOS[IDE])",
                    "@R1[I]",
                    "V1#BRANCH",
                    "@M1[CGG]",
                    "@M1[GM]",
                    "@M1[FT]",
                ],
                rows: &[&[
                    Real(0.47),
                    Real(0.2),
                    Real(1e-4),
                    Real(2e-4),
                    Real(2.1e-4),
                    Real(1e-3),
                    Real(-1e-3),
                    Real(1e-15),
                    Real(0.01),
                    Real(1e9),
                ]],
            },
            RawPlot {
                title: "Nested",
                analysis: RawAnalysis::Dc(Sweep::Voltage, Some(Sweep::Current)),
                encoding,
                signals: &["@M1[VGS]"],
                rows: &[
                    &[Real(0.), Real(1e-6), Real(-0.)],
                    &[Real(1.), Real(1e-6), Real(1.)],
                    &[Real(0.), Real(2e-6), Real(0.)],
                    &[Real(1.), Real(2e-6), Real(1.0000000000000002)],
                ],
            },
            RawPlot {
                title: "Small signal",
                analysis: RawAnalysis::Ac,
                encoding,
                signals: &["V(OUT)", "@m1[GDS]", "@M1[VTH]"],
                rows: &[
                    &[Real(10.), Complex(-1., 0.25), Real(1e-6), Real(0.45)],
                    &[Real(20.), Complex(0.5, -0.125), Real(1e-6), Real(0.45)],
                ],
            },
            RawPlot {
                title: "Pulse",
                analysis: RawAnalysis::Tran,
                encoding,
                signals: &["I(@R1[I])", "I(V1)"],
                rows: &[
                    &[Real(0.), Real(0.), Real(-0.)],
                    &[Real(1e-9), Real(0.25), Real(-0.25)],
                ],
            },
        ];
        write_raw_plots_atomic(&path, &plots).unwrap();
        let all = fs::read(&path).unwrap();
        write_raw_plots_atomic(&path, &plots[..2]).unwrap();
        for plot in &plots[2..] {
            let prior = fs::read(&path).unwrap();
            append_raw_plot_atomic(&path, plot).unwrap();
            assert!(fs::read(&path).unwrap().starts_with(&prior));
        }
        assert_eq!(fs::read(&path).unwrap(), all);
        let actual = decode(&all, encoding == Encoding::Ascii);
        assert_eq!(
            actual,
            [
                Decoded {
                    title: "Bias",
                    analysis: "Operating Point",
                    flags: "real",
                    variables: vec![
                        ("v(@m.xm1.msky130_fd_pr__nfet_01v8[vth])", "voltage"),
                        ("v(@m1[vdsat])", "voltage"),
                        ("i(@m1[id])", "current"),
                        ("i(@n.xm1.nsg13_lv_nmos[ids])", "current"),
                        ("i(@n.xm1.nsg13_lv_nmos[ide])", "current"),
                        ("i(@r1[i])", "current"),
                        ("i(v1)", "current"),
                        ("@m1[cgg]", "capacitance"),
                        ("@m1[gm]", "conductance"),
                        ("@m1[ft]", "notype"),
                    ],
                    rows: vec![bits(&[
                        0.47, 0.2, 1e-4, 2e-4, 2.1e-4, 1e-3, -1e-3, 1e-15, 0.01, 1e9
                    ])],
                },
                Decoded {
                    title: "Nested",
                    analysis: "DC transfer characteristic",
                    flags: "real",
                    variables: vec![
                        ("v(v-sweep)", "voltage"),
                        ("i(i-outer)", "current"),
                        ("v(@m1[vgs])", "voltage")
                    ],
                    rows: vec![
                        bits(&[0., 1e-6, -0.]),
                        bits(&[1., 1e-6, 1.]),
                        bits(&[0., 2e-6, 0.]),
                        bits(&[1., 2e-6, 1.0000000000000002])
                    ],
                },
                Decoded {
                    title: "Small signal",
                    analysis: "AC Analysis",
                    flags: "complex",
                    variables: vec![
                        ("frequency", "frequency"),
                        ("v(out)", "voltage"),
                        ("@m1[gds]", "conductance"),
                        ("v(@m1[vth])", "voltage")
                    ],
                    rows: vec![
                        bits(&[10., 0., -1., 0.25, 1e-6, 0., 0.45, 0.]),
                        bits(&[20., 0., 0.5, -0.125, 1e-6, 0., 0.45, 0.])
                    ],
                },
                Decoded {
                    title: "Pulse",
                    analysis: "Transient Analysis",
                    flags: "real",
                    variables: vec![
                        ("time", "time"),
                        ("i(@r1[i])", "current"),
                        ("i(v1)", "current")
                    ],
                    rows: vec![bits(&[0., 0., -0.]), bits(&[1e-9, 0.25, -0.25])],
                },
            ]
        );
    }
}

#[test]
fn append_creates_single_dc_sweep_and_preserves_binary_bits() {
    let dir = Fixture::new();
    let path = dir.0.join("dc.raw");
    let payload = 0x7ff8_0000_0000_0a01;
    let dc = RawPlot {
        title: "Current sweep",
        analysis: RawAnalysis::Dc(Sweep::Current, None),
        encoding: Encoding::Binary,
        signals: &["@M1[CGSO]"],
        rows: &[&[Real(-0.0), Real(f64::from_bits(payload))]],
    };
    append_raw_plot_atomic(&path, &dc).unwrap();
    let bytes = fs::read(path).unwrap();
    let plots = decode(&bytes, false);
    assert_eq!(plots.len(), 1);
    assert_eq!(
        plots[0].variables,
        [("i(i-sweep)", "current"), ("@m1[cgso]", "capacitance")]
    );
    assert_eq!(plots[0].rows, [vec![(-0.0f64).to_bits(), payload]]);
}

#[test]
fn failed_batch_or_append_keeps_original_and_removes_staging_file() {
    let dir = Fixture::new();
    let path = dir.0.join("safe.raw");
    let valid = || RawPlot {
        title: "Good",
        analysis: RawAnalysis::Op,
        encoding: Encoding::Binary,
        signals: &["V(OUT)", "V1#branch"],
        rows: &[&[Real(1.), Real(-1e-3)]],
    };
    write_raw_plots_atomic(&path, &[valid()]).unwrap();
    let original = fs::read(&path).unwrap();
    assert!(write_raw_plots_atomic(&path, &[]).is_err());
    for bad in [
        RawPlot {
            signals: &["i(V1)", "v1#BRANCH"],
            ..valid()
        },
        RawPlot {
            signals: &["@M1[ID]", "i(@m1[id])"],
            ..valid()
        },
        RawPlot {
            analysis: RawAnalysis::Tran,
            signals: &["V(TIME)"],
            ..valid()
        },
        RawPlot {
            analysis: RawAnalysis::Dc(Sweep::Voltage, None),
            signals: &["v-sweep"],
            ..valid()
        },
        RawPlot {
            title: "bad\nPlotname: injected",
            ..valid()
        },
        RawPlot {
            rows: &[],
            ..valid()
        },
        RawPlot {
            rows: &[&[Real(1.), Real(2.)], &[Real(0.)]],
            ..valid()
        },
        RawPlot {
            rows: &[&[Complex(1., 2.), Real(0.)]],
            ..valid()
        },
    ] {
        assert!(append_raw_plot_atomic(&path, &bad).is_err());
        assert_eq!(fs::read(&path).unwrap(), original);
        assert!(write_raw_plots_atomic(&path, &[valid(), bad]).is_err());
        assert_eq!(fs::read(&path).unwrap(), original);
        assert_eq!(fs::read_dir(&dir.0).unwrap().count(), 1);
    }
    // A competing writer owns the staging file. Its partial data and the
    // previously published file must both survive this append attempt.
    let stage = dir.0.join("safe.raw.zams-raw.tmp");
    fs::write(&stage, b"in progress").unwrap();
    let error = append_raw_plot_atomic(&path, &valid()).unwrap_err();
    assert_eq!(error.kind(), std::io::ErrorKind::AlreadyExists);
    assert_eq!(fs::read(stage).unwrap(), b"in progress");
    assert_eq!(fs::read(path).unwrap(), original);
}
