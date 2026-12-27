//! Physical provenance must leave accepted time points and both waveforms unchanged.
#[path = "support/wave_b.rs"]
mod support;
use std::{fs::File, process::Command};
use support::{json::Json, Case};
use zams_cli::xwf2::Reader;

const DECK: &str = "delay and drop
V1 in 0 pulse(0 1 1n 10p 10p 10n 20n) ac 1
R1 in a 1k
R2 a b 1k
C1 b 0 1f
.tran 2p 2n
.meas tran td trig v(in) val=0.5 rise=1 targ v(b) val=0.5 rise=1
.end";

const SPEF: &str = r#"*SPEF "IEEE 1481-1998"
*DESIGN "delay"
*DIVIDER /
*DELIMITER :
*C_UNIT 1 FF
*R_UNIT 1 OHM
*NAME_MAP
*1 b
*2 a
*3 R2
*PORTS
*1 O *C 12.25 -3.5
*2 I
*D_NET *1 100
*CONN
*P *1 O
*N *1:8 *C -2 31.25
*N *1:9
*CAP
1 *1:9 100
*RES
1 *1 *1:8 800 W=1u L=10u layer=M5
2 *1:8 *1:9 200 W=2u L=3u layer=M4
*END
*D_NET *2 1
*CONN
*P *2 I *C 9 2
*I *3:1 B *C 3.125 -5
*CAP
1 *3:1 1
*RES
1 *2 *3:1 1 W=2u L=1u layer=M3
*END"#;

fn fixture() -> Case {
    let c = Case::new(DECK);
    c.write("xy.spef", SPEF);
    let plain = SPEF
        .lines()
        .map(|s| s.split_once(" *C ").map_or(s, |(left, _)| left))
        .collect::<Vec<_>>()
        .join("\n");
    c.write("plain.spef", &plain);
    let mut rules = String::new();
    for (layer, limit) in [("M3", "1 A/um"), ("M4", "1 A/um"), ("M5", "1 A/m")] {
        rules.push_str(&format!(
            "[{layer}]\navg=\"1 A/um\"\nrms=\"1 A/um\"\npeak=\"{limit}\"\n"
        ));
    }
    c.write("limits.toml", &rules);
    c
}

fn values(field: &Json) -> Vec<f64> {
    field.array().iter().map(Json::number).collect()
}

fn traces(c: &Case, file: &str, wave: &str) -> (u64, [Vec<u64>; 3]) {
    let report = c.run(
        &[
            "sim",
            "d.sp",
            "--parasitics",
            file,
            "--probe",
            "v(b),v(b,b:9)",
            "--wave-grid",
            "accepted",
            "--wave-out",
            wave,
        ],
        0,
    );
    let td = report["runs"].array()[0]["measurements"]["td"].number();
    let mut reader = Reader::open(File::open(c.0.join(wave)).unwrap()).unwrap();
    let rows = reader.run_rows(0).unwrap();
    assert!(rows.end - rows.start > 20);
    let samples = std::array::from_fn(|i| {
        let v = reader.samples(i, rows.clone()).unwrap();
        assert!(v.iter().all(|x| x.is_finite()));
        assert!(v.iter().any(|&x| x > 0.));
        v.into_iter().map(f64::to_bits).collect()
    });
    (td.to_bits(), samples)
}

const PEX: &[&str] = &["why", "pex", "d.sp", "--spec", "td < 50p", "--parasitics"];
const EMIR: &[&str] = &[
    "emir",
    "d.sp",
    "--pad",
    "b",
    "--limits",
    "limits.toml",
    "--spef",
];

#[test]
fn rc_spef_xy_why_pex_emir_and_accepted_waveforms() {
    let c = fixture();
    let run = |cmd: &[&str], file: &str, status| c.run(&[cmd, &[file]].concat(), status);
    let why = run(PEX, "xy.spef", 0);
    let plain = run(PEX, "plain.spef", 0);
    let summary = &why["summary"];
    assert_eq!(summary["verdict"].string(), "EXPLAINED");
    let top = &summary["nets"].array()[0];
    assert_eq!(top["nets"].array()[0].string(), "b");
    assert_eq!(values(&top["xy"]), [12.25, -3.5]);
    assert_eq!(top["layer"].string(), "M5");
    assert_eq!(values(&top["bbox"]), [-2., -3.5, 12.25, 31.25]);
    for key in ["m_sch", "m_full", "m_joint", "residual_ratio"] {
        assert_eq!(
            summary[key].number().to_bits(),
            plain["summary"][key].number().to_bits()
        );
    }
    for net in plain["summary"]["nets"].array() {
        assert!(matches!(net["xy"], Json::Null) && matches!(net["bbox"], Json::Null));
    }

    let em = run(EMIR, "xy.spef", 1);
    let em_plain = run(EMIR, "plain.spef", 1);
    let segments = em["summary"]["segments"].array();
    assert_eq!(segments.len(), 3);
    assert_eq!(segments[0]["status"].string(), "FAIL");
    assert_eq!(segments[0]["layer"].string(), "M5");
    assert_eq!(values(&segments[0]["xy"]), [12.25, -3.5]);
    assert_eq!(em["diagnostics"].array()[0]["object"].string(), "b/1");
    assert_eq!(values(&segments[1]["xy"]), [-2., 31.25]);
    let missing = &segments[1]["nodes"].array()[1];
    assert_eq!(missing["name"].string(), "b:9");
    assert!(matches!(missing["xy"], Json::Null));
    let ends = segments[2]["nodes"].array();
    assert_eq!(values(&ends[0]["xy"]), [9., 2.]);
    assert_eq!(ends[1]["name"].string(), "r2:1");
    assert_eq!(values(&ends[1]["xy"]), [3.125, -5.]);
    for (a, b) in segments.iter().zip(em_plain["summary"]["segments"].array()) {
        for key in ["r_ohm", "i_avg_a", "i_rms_a", "i_peak_a", "v_drop_v"] {
            assert_eq!(
                a[key].number().to_bits(),
                b[key].number().to_bits(),
                "{key}"
            );
        }
        assert!(matches!(b["xy"], Json::Null) && matches!(b["bbox"], Json::Null));
        assert!(b["nodes"]
            .array()
            .iter()
            .all(|n| matches!(n["xy"], Json::Null)));
    }
    let measured = traces(&c, "xy.spef", "xy.zwf");
    assert_eq!(measured.0, summary["m_full"].number().to_bits());
    assert_eq!(measured, traces(&c, "plain.spef", "plain.zwf"));
    for (cmd, status) in [(PEX, 0), (EMIR, 1)] {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&c.0)
            .args(cmd)
            .arg("xy.spef")
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(status));
        let text = String::from_utf8(output.stderr).unwrap();
        assert!(text.contains("xy=(12.25, -3.5) layer=M5"), "{text}");
        support::json::parse(std::str::from_utf8(&output.stdout).unwrap());
    }
}

#[test]
fn rc_spef_xy_why_pex_replays_reduced_route_without_source() {
    let c = fixture();
    for (input, output) in [("xy.spef", "xy.dspf"), ("plain.spef", "plain.dspf")] {
        // The extra dead end is on the ranked net, but contributes to
        // neither the transferred capacitor nor its physical bounds.
        let stub = if input == "xy.spef" { "*C 900 800" } else { "" };
        let layout = std::fs::read_to_string(c.0.join(input))
            .unwrap()
            .replace("*N *1:9", &format!("*N *1:9 *N *1:7 {stub}"))
            .replace("layer=M4", "layer=M4\n3 *1:8 *1:7 40");
        c.write(input, &layout);
        c.run(
            &[
                "pdk",
                "rc",
                "--netlist",
                input,
                "--reduce",
                output,
                "--fmax",
                "1meg",
            ],
            0,
        );
        // The archive, including the eliminated tap, must be self-contained.
        c.write(input, "unavailable");
    }
    let dspf = std::fs::read_to_string(c.0.join("xy.dspf")).unwrap();
    assert!(dspf.contains("*|I (r2:1 r2 1 B 0 3.125 -5)"));
    let report = c.run(&[PEX, &["xy.dspf"]].concat(), 0);
    let bare = c.run(&[PEX, &["plain.dspf"]].concat(), 0);
    let top = &report["summary"]["nets"].array()[0];
    assert_eq!(top["nets"].array()[0].string(), "b");
    assert_eq!(values(&top["xy"]), [12.25, -3.5]);
    assert_eq!(values(&top["bbox"]), [-2., -3.5, 12.25, 31.25]);
    assert_eq!(top["layer"].string(), "M5");
    assert_eq!(
        report["summary"]["m_full"].number().to_bits(),
        bare["summary"]["m_full"].number().to_bits()
    );
    let missing = &bare["summary"]["nets"].array()[0];
    assert!(matches!(missing["xy"], Json::Null));
    assert!(matches!(missing["bbox"], Json::Null));
    let pair = c.run(&[PEX, &["xy.dspf", "--pair", "a,b"]].concat(), 0);
    let paired = &pair["summary"]["nets"].array()[0];
    assert_eq!(values(&paired["bbox"]), [-2., -5., 12.25, 31.25]);
}
