//! Exercise the public RC exporter and feed the files back through the CLI.
//! Run in release mode with --nocapture for informational end-to-end timings.
#[path = "support/cold_cli.rs"]
mod cold_cli;

use cold_cli::Bench;
use std::{
    collections::BTreeMap,
    f64::consts::TAU,
    fmt::Write,
    fs,
    time::{Duration, Instant},
};
use zams_cli::{cosim_config::reader::Json, pdk_install::sha256_file};
use zams_solve::{
    passive::{scattering_sigma_max, touchstone64},
    Complex64 as C,
};

fn fields(text: &str) -> BTreeMap<String, &str> {
    let mut fields = BTreeMap::new();
    let mut parser = Json::new(text, "RC certificate");
    parser
        .object(|key, j| {
            let start = j.rest();
            j.skip_value(32)?;
            let value = start[..start.len() - j.rest().len()].trim();
            assert!(fields.insert(key.into(), value).is_none());
            Ok(())
        })
        .unwrap();
    assert!(parser.rest().is_empty());
    fields
}

fn certificate(text: &str) -> BTreeMap<String, &str> {
    let doc = fields(text);
    assert_eq!(doc["schema"], r#""zams.result/2""#);
    assert_eq!(doc["status"], r#""PASS""#);
    assert_eq!(doc["exit_code"], "0");
    assert_eq!(doc["diagnostics"], "[]");
    assert_eq!(doc["checks"].matches(r#""status":"PASS""#).count(), 3);
    let summary = fields(doc["summary"]);
    assert_eq!(summary["passive"], "true");
    assert_eq!(summary["reciprocal"], "true");
    let bound: f64 = summary["relative_bound"].parse().unwrap();
    assert!(bound > 0. && bound <= summary["rtol"].parse().unwrap());
    assert!(summary["max_sigma"].parse::<f64>().unwrap() <= 1. + 1e-12);
    summary
}

fn rows(csv: &str) -> Vec<Vec<f64>> {
    csv.lines()
        .skip(1)
        .map(|row| {
            row.split(',')
                .map(|s| {
                    let value: f64 = s.parse().unwrap();
                    assert!(value.is_finite(), "{row}");
                    value
                })
                .collect()
        })
        .collect()
}

// Four layers and eight tracks. Every axis carries both conductance and
// coupling capacitance. Neither the extraction nor the contacts are in
// --ports order, and the far terminal also has a purely capacitive tap.
fn mesh(columns: usize) -> String {
    let mut deck = String::from("* 3D interconnect\n");
    for i in 0..32 * columns {
        writeln!(
            deck,
            "Rs{i} a{i} 0 5000\nCs{i} a{i} 0 {}e-18",
            260 + 2 * (i % 37)
        )
        .unwrap();
        for (stride, live, r, c) in [
            (1, i % 4 != 0, 330, 90),
            (4, i % 32 >= 4, 180, 68),
            (32, i >= 32, 110, 52),
        ] {
            if live {
                let j = i - stride;
                writeln!(deck, "R{i}_{j} a{i} a{j} {r}\nC{i}_{j} a{i} a{j} {c}e-18").unwrap();
            }
        }
    }
    deck.push_str(
        "Rt aux a9 66
Ru tap a4 37
Rv far a32 110
Rw near a0 80
Rbus near far 30
Cbus near far 2f
Ct far a35 0.6f
Cu aux 0 1.2f
Cv tap 0 2.4f
",
    );
    deck
}

fn export_mesh(b: &Bench, workers: &str) -> (String, String, String) {
    let subckt = format!("bus{workers}.subckt");
    let snp = format!("bus{workers}.s4p");
    let json = b.ok(&[
        "pdk",
        "rc",
        "--netlist",
        "mesh.sp",
        "--ports",
        "near,far,tap,aux",
        "--fmax",
        "20G",
        "--order",
        "6",
        "--rtol",
        "1e-8",
        "--threads",
        workers,
        "--subckt-out",
        &subckt,
        "--touchstone-out",
        &snp,
        "--json",
        "-o",
        "certificate.json",
    ]);
    assert_eq!(json, b.text("certificate.json"));
    let summary = certificate(&json);
    assert_eq!(summary["ports"], r#"["near","far","tap","aux"]"#);
    assert_eq!(summary["dc_open"], "false");
    assert_eq!(summary["fmax_hz"], "20000000000");
    assert!((1..=24).contains(&summary["order"].parse::<usize>().unwrap()));
    for (field, file) in [("subckt_sha256", &subckt), ("touchstone_sha256", &snp)] {
        assert_eq!(
            summary[field].trim_matches('"'),
            sha256_file(&b.0.join(file)).unwrap()
        );
    }
    (b.text(&subckt), b.text(&snp), json)
}

const INVERTER: &str = "* far end drives a nonlinear CMOS receiver
.model nm nmos level=1 vto=0.4 kp=300u lambda=0.08 cbd=1f
.model pm pmos level=1 vto=-0.4 kp=100u lambda=0.08 cbd=1f
Vdd dd 0 1.8
Vin src 0 SIN(1.2 1.2 5G) AC 1
Rsrc src near 20
Mn out far 0 0 nm w=8u l=0.15u
Mp out far dd dd pm w=24u l=0.15u
Cload out 0 25f
Cgate far 0 10f
.options method=gear reltol=1e-6
.tran 1p 220p 0 1p
.ac lin 61 1k 20G
";

const FULL: &str = ".include mesh.sp";
const MODEL: &str = ".include bus4.subckt\nXbus near far tap aux rc_rom";

// Independently measure every column with one unit voltage excitation and
// the other pins held at zero. Sample one point per decade up to the edge.
fn admittance(b: &Bench, network: &str, data: &touchstone64::Touchstone) -> Vec<[C; 16]> {
    b.deck(&format!(
        "{network}\nV1 near 0 0\nV2 far 0 0\nV3 tap 0 0\nV4 aux 0 0\n.ac dec 1 20 20G"
    ));
    let mut y = vec![[C::default(); 16]; 10];
    for (col, source) in ["v1", "v2", "v3", "v4"].iter().enumerate() {
        let points = rows(&b.ok(&[
            "ac",
            "case.sp",
            "--source",
            source,
            "--probe",
            "i(v1),i(v2),i(v3),i(v4)",
            "--threads",
            "1",
        ]));
        assert_eq!(points.len(), y.len());
        for (k, row) in points.iter().enumerate() {
            assert!((row[0] / data.samples()[1 + 11 * k].freq_hz - 1.).abs() < 1e-13);
            for i in 0..4 {
                y[k][4 * i + col] = C::new(-row[4 * i + 1], -row[4 * i + 2]);
            }
        }
    }
    y
}

fn verify_network(b: &Bench, data: &touchstone64::Touchstone, bound: f64) {
    let full = admittance(b, FULL, data);
    let model = admittance(b, MODEL, data);
    let mut peak = 0_f64;
    for (k, (y, reduced)) in full.iter().zip(model).enumerate() {
        let diff = std::array::from_fn::<_, 16, _>(|i| reduced[i] - y[i]);
        let relative =
            scattering_sigma_max(4, &diff).unwrap() / scattering_sigma_max(4, y).unwrap();
        peak = peak.max(relative);
        // Check (I + Z0 Y) S = I - Z0 Y using the reloaded SPICE pins.
        let s = &data.samples()[1 + 11 * k].s;
        for i in 0..4 {
            for j in 0..4 {
                let mut r = s[i * 4 + j] + reduced[i * 4 + j] * 50. - C::new(f64::from(i == j), 0.);
                for t in 0..4 {
                    r += reduced[i * 4 + t] * 50. * s[t * 4 + j];
                }
                assert!(r.abs() < 1e-11, "S({i},{j}) residual {r:?}");
            }
        }
    }
    eprintln!("peak relative spectral Y error {peak:e}, certified {bound:e}");
    assert!(peak <= bound && bound <= 1e-8);
}

// Include process startup, parsing and complete CSV output for both decks.
// Use the median of three independent release processes, with no profiler.
fn timed(b: &Bench, command: &str, deck: &str) -> (Vec<Vec<f64>>, Duration) {
    let mut elapsed = Vec::new();
    let mut csv = String::new();
    for _ in 0..if cfg!(debug_assertions) { 1 } else { 3 } {
        let start = Instant::now();
        csv = b.ok(&[
            command,
            "--netlist",
            deck,
            "--threads",
            "1",
            "--probe",
            "v(near),v(far),v(tap),v(aux),v(out)",
        ]);
        elapsed.push(start.elapsed());
    }
    elapsed.sort_unstable();
    (rows(&csv), elapsed[elapsed.len() / 2])
}

#[test]
fn three_dimensional_mesh_drives_cmos_through_exported_subcircuit() {
    let b = Bench::new();
    fs::write(b.0.join("mesh.sp"), mesh(32)).unwrap();
    let (subckt, snp, json) = export_mesh(&b, "4");
    let summary = certificate(&json);
    assert_eq!(summary["nodes"], "1028");
    assert_eq!(summary["order"], "12");
    assert!(subckt.starts_with(".subckt rc_rom p1 p2 p3 p4\n"));
    let data = touchstone64::parse_touchstone(&snp, Some(4)).unwrap();
    assert_eq!(data.references(), [50.; 4]);
    assert_eq!(data.samples().len(), 101);
    assert_eq!(data.samples()[0].freq_hz, 0.);
    assert_eq!(data.samples()[100].freq_hz, 20e9);
    assert!(touchstone64::check_reciprocity(&data, 0.).reciprocal);
    let audit = touchstone64::check_passivity(&data, 1e-12);
    assert!(audit.passive);
    assert_eq!(audit.max_sigma, summary["max_sigma"].parse().unwrap());
    verify_network(&b, &data, summary["relative_bound"].parse().unwrap());

    for (file, network) in [("full.sp", FULL), ("rom.sp", MODEL)] {
        fs::write(b.0.join(file), format!("{INVERTER}{network}\n.end\n")).unwrap();
    }
    for (command, count, width, limit) in [("sim", 220, 6, 5e-6), ("ac", 61, 21, 1e-10)] {
        let (reference, full) = timed(&b, command, "full.sp");
        let (actual, reduced) = timed(&b, command, "rom.sp");
        assert_eq!(reference.len(), count);
        assert_eq!(actual.len(), count);
        let mut peak = 0_f64;
        for (a, b) in reference.iter().zip(&actual) {
            assert_eq!(a.len(), width);
            assert_eq!(b.len(), width);
            assert_eq!(a[0], b[0]);
            for i in 0..5 {
                let delta = if command == "sim" {
                    (a[i + 1] - b[i + 1]).abs()
                } else {
                    let k = 1 + 4 * i;
                    (a[k] - b[k]).hypot(a[k + 1] - b[k + 1])
                };
                peak = peak.max(delta);
            }
        }
        let speedup = full.as_secs_f64() / reduced.as_secs_f64();
        eprintln!("{command}: peak error {peak:e} V, {full:?} / {reduced:?} = {speedup:.2}x");
        if command == "sim" {
            assert!(reference.iter().any(|r| r[5] > 1.7 && r[2] < 0.2));
            assert!(reference.iter().any(|r| r[5] < 0.1 && r[2] > 1.2));
        } else {
            assert!(reference[0][19] > 0.1);
        }
        assert!(peak < limit, "{command} peak error {peak:e}");
    }
}

#[test]
fn worker_count_and_output_names_do_not_change_any_bytes() {
    let b = Bench::new();
    fs::write(b.0.join("mesh.sp"), mesh(8)).unwrap();
    let serial = export_mesh(&b, "1");
    for workers in ["4", "8", "20"] {
        let parallel = export_mesh(&b, workers);
        assert_eq!(serial.0, parallel.0);
        assert!(
            serial.1 == parallel.1,
            "Touchstone differs at {workers} workers"
        );
        // Only the two requested artifact paths vary between certificates.
        let expected = serial
            .2
            .replace("bus1.subckt", &format!("bus{workers}.subckt"))
            .replace("bus1.s4p", &format!("bus{workers}.s4p"));
        assert_eq!(expected, parallel.2);
    }
}

#[test]
fn milliohm_straps_preserve_the_lossless_dc_mode_and_stub_response() {
    let b = Bench::new();
    for ohms in [0.05, 0.01, 0.001, 0.0005] {
        fs::write(
            b.0.join("strap.sp"),
            format!("* strap\nR0 a b {ohms}\nR1 a c 58\nC0 c 0 12f\n.end\n"),
        )
        .unwrap();
        let [one, four] = ["1", "4"].map(|workers| {
            let out = b
                .command(&[
                    "pdk",
                    "rc",
                    "--netlist",
                    "strap.sp",
                    "--ports",
                    "a,b",
                    "--subckt-out",
                    "strap.sub",
                    "--touchstone-out",
                    "strap.s2p",
                    "--threads",
                    workers,
                    "--json",
                ])
                .env("RAYON_NUM_THREADS", workers)
                .output()
                .unwrap();
            assert!(out.status.success(), "{out:?}");
            let json = String::from_utf8(out.stdout).unwrap();
            assert_eq!(certificate(&json)["dc_open"], "false");
            (b.text("strap.sub"), b.text("strap.s2p"), json)
        });
        assert_eq!(one, four);
        let data = touchstone64::parse_touchstone(&one.1, Some(2)).unwrap();
        assert_eq!(data.references(), [50., 50.]);
        let unit = C::new(1., 0.);
        let g = 50. / ohms;
        // Expand det(I + Z0 Y) analytically so the g^2 terms cancel exactly.
        for sample in data.samples() {
            let yc = C::new(0., TAU * sample.freq_hz * 12e-15);
            let stub = yc * 50. / (unit + yc * 58.);
            let det = unit * (1. + 2. * g) + stub * (1. + g);
            let through = unit * (2. * g) / det;
            let expected = [
                (unit - stub * (1. + g)) / det,
                through,
                through,
                (unit + stub * (1. - g)) / det,
            ];
            for (&s, target) in sample.s.iter().zip(expected) {
                assert!(
                    (s - target).abs() < 2e-11,
                    "{ohms} ohm: {s:?} vs {target:?}"
                );
            }
        }
    }
}

#[test]
fn spice_ground_aliases_preserve_rc_shunts() {
    let b = Bench::new();
    let export = |r_ground: &str, c_ground: &str| {
        b.deck(&format!(
            "R1 pin mid 20\nR2 mid {r_ground} 80\nC1 {c_ground} mid 10p"
        ));
        let json = b.ok(&[
            "pdk",
            "rc",
            "--netlist",
            "case.sp",
            "--ports",
            "pin",
            "--subckt-out",
            "load.subckt",
            "--touchstone-out",
            "load.s1p",
            "--json",
        ]);
        assert_eq!(certificate(&json)["dc_open"], "false");
        (b.text("load.subckt"), b.text("load.s1p"), json)
    };
    let reference = export("0", "0");
    assert_eq!(export("gnd", "GND"), reference);
    assert_eq!(export("GnD", "0"), reference);
}

#[test]
fn shunt_free_tee_and_mesh_preserve_the_dc_open_exactly() {
    let b = Bench::new();
    let tee = "*|DSPF 1.0\n.subckt tee pin ret\nR1 pin x 330\nR2 x a 180\nR3 x b 110\nC1 b ret 40f\n*|GROUND_NET ret\n.ends\n";
    // A single resistive component, with no resistive path to ground.
    let mut floating = mesh(4)
        .lines()
        .filter(|s| !s.starts_with("Rs"))
        .collect::<Vec<_>>()
        .join("\n");
    floating.push_str("\nRport pin near 110\n");
    // At this fanout ordinary accumulation of 1/330 at the pin drifts
    // outside the exporter's row-sum tolerance.
    let mut star = String::new();
    for i in 0..1024 {
        writeln!(star, "R{i} pin n{i} 330\nC{i} n{i} 0 1f").unwrap();
    }
    for (input, deck, fmax) in [
        ("tee.dspf", tee, "20G"),
        ("mesh.sp", &floating, "1Meg"),
        ("star.sp", &star, "1G"),
    ] {
        fs::write(b.0.join(input), deck).unwrap();
        let json = b.ok(&[
            "pdk",
            "rc",
            "--netlist",
            input,
            "--ports",
            "pin",
            "--fmax",
            fmax,
            "--subckt-out",
            "open.subckt",
            "--touchstone-out",
            "open.s1p",
            "--name",
            "open_net",
            "--z0",
            "75",
            "--json",
        ]);
        assert_eq!(certificate(&json)["dc_open"], "true");
        let subckt = b.text("open.subckt");
        assert!(!subckt.lines().any(|line| line.starts_with("Rp")));
        let data = touchstone64::parse_touchstone(&b.text("open.s1p"), Some(1)).unwrap();
        assert_eq!(data.references(), [75.]);
        assert_eq!(data.samples()[0].s, [C::new(1., 0.)]);
        assert!(data.samples().last().unwrap().s[0].im < 0.);
        if input == "tee.dspf" {
            // The unloaded 180-ohm arm carries zero current. Check all
            // frequencies against the closed form for 440 ohms and 40 fF.
            for sample in data.samples() {
                let one = C::new(1., 0.);
                let y = C::new(0., TAU * sample.freq_hz * 40e-15);
                let y = y / (one + y * 440.);
                let exact = (one - y * 75.) / (one + y * 75.);
                assert!((sample.s[0] - exact).abs() < 1e-13);
            }
        }
        b.deck(".include open.subckt\nXload in open_net\nVbias in 0 0\n.dc Vbias -1 1 1");
        let dc = rows(&b.ok(&["dc", "case.sp", "--probe", "i(vbias)"]));
        assert_eq!(dc, [[-1., 0.], [0., 0.], [1., 0.]]);
    }
}

#[test]
fn invalid_inputs_or_failed_certificates_preserve_both_destinations() {
    let b = Bench::new();
    let base = "R1 p a 64\nR2 a b 64\nR3 b 0 64\nC1 a 0 50f\nC2 b 0 100f\n";
    for file in ["out.subckt", "out.s1p", "out.s2p"] {
        fs::write(b.0.join(file), "original").unwrap();
    }
    let reject = |extra: &str, ports: &str, flags: &[&str], code: i32, reason: &str| {
        let deck = format!("{extra}{base}");
        fs::write(b.0.join("bad.sp"), &deck).unwrap();
        let mut args = vec![
            "pdk",
            "rc",
            "--netlist",
            "bad.sp",
            "--ports",
            ports,
            "--subckt-out",
            "out.subckt",
            "--touchstone-out",
            if ports.contains(',') {
                "out.s2p"
            } else {
                "out.s1p"
            },
            "--json",
        ];
        args.extend_from_slice(flags);
        let out = b.run(&args, false);
        let json = String::from_utf8(out.stdout).unwrap();
        let doc = fields(&json);
        assert_eq!(out.status.code(), Some(code), "{json}");
        assert_eq!(doc["status"], r#""ERROR""#);
        assert_eq!(doc["exit_code"], code.to_string());
        assert_eq!(doc["artifacts"], "[]");
        assert!(
            doc["diagnostics"].contains(r#""severity":"error""#),
            "{json}"
        );
        assert!(doc["diagnostics"].contains(reason), "{json}");
        assert_eq!(b.text("bad.sp"), deck);
        for file in ["out.subckt", "out.s1p", "out.s2p"] {
            assert_eq!(b.text(file), "original");
        }
    };
    for extra in [
        "V1 p 0 1\n",
        "I1 0 p 0\n",
        "Vbias p 0\n",
        "Iload p 0\n",
        "Gneg p 0 p 0 -1m\n",
        "Mbad x gate src bulk nch\n",
        "*|INSTANCE_SECTION\nXdev p 0 active\n",
    ] {
        reject(extra, "p", &[], 3, "expected RC card");
    }
    for bad in ["Rbad p a -1k\n", "Rbad p a 0\n", "Cbad a b -1f\n"] {
        reject(bad, "p", &[], 3, "invalid parasitic RC value");
    }
    reject("Rfloat x y 15\nCfloat y p 1p\n", "p", &[], 3, "interior");
    reject("Cfloat p q 1p\n", "p", &[], 3, "interior");
    reject(
        "Rleak p 0 1e22\n",
        "p",
        &[],
        3,
        "unresolved explicit R shunt",
    );
    reject(
        "Ctap p a 10f\nCleak p 0 1e-32\n",
        "p",
        &[],
        3,
        "unresolved explicit C shunt",
    );
    for (ports, reason) in [
        ("p,P", "duplicate"),
        ("p,0", "ground"),
        ("p,GnD", "ground"),
        ("ghost", "unknown"),
    ] {
        reject("", ports, &[], 3, reason);
    }
    reject(".subckt net p idle\n", "idle", &[], 3, "unconnected");
    reject(
        "",
        "p",
        &["--order", "1", "--rtol", "1e-9", "--fmax", "20G"],
        3,
        "bound",
    );
    reject("", "p,", &[], 2, "--ports");
    for (key, value) in [
        ("--order", "0"),
        ("--z0", "-1"),
        ("--threads", "0"),
        ("--fmax", "NaN"),
        ("--rtol", "1"),
        ("--reduce", "bad.dspf"),
    ] {
        reject("", "p", &[key, value], 2, key);
    }
    let message = b.error(&[
        "pdk",
        "rc",
        "--netlist",
        "bad.sp",
        "--ports",
        "p",
        "--subckt-out",
        "bad.sp",
    ]);
    assert!(message.contains("overwrite"));
    assert_eq!(b.text("bad.sp"), base);
}

#[test]
fn output_paths_are_checked_before_publishing() {
    let b = Bench::new();
    let help = b.ok(&["pdk", "rc", "--help"]);
    for flag in ["--subckt-out", "--touchstone-out", "--order", "--json"] {
        assert!(help.contains(flag));
    }
    b.deck("R1 p a 64\nC1 a 0 50f");
    let args = [
        "pdk",
        "rc",
        "--netlist",
        "case.sp",
        "--ports",
        "p",
        "--subckt-out",
    ];
    fs::write(b.0.join("keep.s1p"), "original").unwrap();
    for (flags, reason) in [
        (["keep.s1p", "--touchstone-out", "./keep.s1p"], "duplicate"),
        (["keep.s1p", "--touchstone-out", "bad.s2p"], ".s1p"),
        (
            ["keep.s1p", "--touchstone-out", "absent/line.s1p"],
            "absent",
        ),
        (["keep.s1p", "--name", "a\n.ends"], "subcircuit name"),
        (["model.json", "-o", "./model.json"], "overwrite"),
    ] {
        let out = b.run(&[&args[..], &flags, &["--json"]].concat(), false);
        let json = String::from_utf8(out.stdout).unwrap();
        let doc = fields(&json);
        assert_eq!(doc["status"], r#""ERROR""#);
        assert!(doc["diagnostics"].contains(reason), "{json}");
        assert_eq!(b.text("keep.s1p"), "original");
        assert!(!b.0.join("bad.s2p").exists());
        assert!(!b.0.join("model.json").exists());
    }
    let text = b.ok(&[&args[..], &["line.subckt"]].concat());
    assert!(text.contains("dc_open=true passive=true"));
    assert!(b.text("line.subckt").starts_with(".subckt rc_rom p1\n"));
}

#[test]
fn spef_aliases_and_pin_order_survive_spice_only_export() {
    let b = Bench::new();
    fs::write(
        b.0.join("line.spef"),
        "*R_UNIT 1 OHM *C_UNIT 1 PF *PORTS a I b O\n*D_NET a 0 *RES
1 a alias 0
2 alias x 40
3 x b 60
4 b 0 200
*END\n",
    )
    .unwrap();
    let json = b.ok(&[
        "pdk",
        "rc",
        "--netlist",
        "line.spef",
        "--ports",
        "b,alias",
        "--subckt-out",
        "line.subckt",
        "--json",
    ]);
    let summary = certificate(&json);
    assert_eq!(summary["order"], "0");
    assert!(!summary.contains_key("touchstone_sha256"));
    b.deck(".include line.subckt\nX1 b a rc_rom\nVdrive a 0 0\n.dc Vdrive 0 1 1");
    let dc = rows(&b.ok(&["dc", "case.sp", "--probe", "v(b)"]));
    assert!((dc[1][1] - 2. / 3.).abs() < 1e-12);
}
