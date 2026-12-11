//! Exercise Spectre card translation through the same CLI as the reference decks.
use std::fs;
use std::process::{Command, Output};
use std::sync::atomic::{AtomicUsize, Ordering};

fn run(command: &str, deck: &str, args: &[&str]) -> Output {
    static NEXT: AtomicUsize = AtomicUsize::new(0);
    let path = std::env::temp_dir().join(format!(
        "spectre-par-{}-{}.sp",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    ));
    fs::write(&path, deck).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_zams"))
        .args([command, "--netlist"])
        .arg(&path)
        .args(args)
        .output()
        .unwrap();
    fs::remove_file(path).unwrap();
    output
}

fn success(output: Output) -> String {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap()
}

#[test]
fn diode_model_matches_native_breakdown_and_charge() {
    let spectre = "simulator lang=spectre
parameters r=25Ohm
V1 (a 0) vsource dc=-5.6 mag=1
junction (a 0) clamp
model clamp diode (is=1pA rs=r bv=5.6V ibv=1mA cj0=2pF pb=.8V mj=.4)
scan dc dev=V1 start=-5.6 stop=-5.5 lin=2
resp ac freq=2MHz";
    let spice = "reference
V1 a 0 DC -5.6 AC 1
D1 a 0 clamp
.model clamp D(IS=1p RS=25 BV=5.6 IBV=1m CJO=2p VJ=.8 M=.4)
.dc V1 -5.6 -5.5 {(-5.5+5.6)/2}
.ac lin 1 2meg 2meg";
    for cmd in ["dc", "ac"] {
        let args = ["--probe", "i(v1)"];
        assert_eq!(
            success(run(cmd, spectre, &args)),
            success(run(cmd, spice, &args))
        );
    }
}

#[test]
fn included_diode_accepts_rs_alone_and_locates_unknown_parameters() {
    let model = std::env::temp_dir().join(format!("spectre-par-model-{}.scs", std::process::id()));
    let deck = format!(
        "simulator lang=spectre\ninclude \"{}\" section=tt\nV1 (a 0) vsource dc=.7\njunction (a 0) clamp",
        model.display()
    );
    let reference = "reference\nV1 a 0 .7\nD1 a 0 clamp\n.model clamp D(RS=1)";
    let write_model = |param| {
        let library = format!(
            "library lib\nsection tt\n// comment\nmodel clamp diode {param}=1\nendsection tt\nendlibrary"
        );
        fs::write(&model, library).unwrap();
    };
    write_model("rs");
    let args = ["--probe", "i(v1)"];
    let valid = run("dc", &deck, &args);
    write_model("rs99");
    let invalid = run("dc", &deck, &args);
    fs::remove_file(&model).unwrap();

    assert_eq!(success(valid), success(run("dc", reference, &args)));
    let err = String::from_utf8(invalid.stderr).unwrap();
    assert!(!invalid.status.success());
    assert!(
        err.contains(&format!("{}:4:", model.display())) && err.contains("rs99"),
        "{err}"
    );
}

#[test]
fn tf_aliases_bind_voltage_and_branch_outputs() {
    let spectre = "simulator lang=spectre
drive (in 0) vsource dc=1 mag=1
sense (in mid) vsource dc=0 mag=0
load (mid out) resistor r=1k
bottom (out 0) resistor r=3k";
    let spice = "reference
Vdrive in 0 1
Vsense in mid 0
R1 mid out 1k
R2 out 0 3k";
    for (card, reference) in [
        ("gain (in out) tf iprobe=drive", "v(in,out)"),
        ("gain tf output=V(out) input=drive", "v(out)"),
        ("gain tf oprobe=sense iprobe=drive", "i(Vsense)"),
        ("gain tf output=I(sense) input=drive", "i(Vsense)"),
    ] {
        assert_eq!(
            success(run("tf", &format!("{spectre}\n{card}"), &[])),
            success(run("tf", &format!("{spice}\n.tf {reference} Vdrive"), &[]))
        );
    }
}

#[test]
fn linear_grid_binds_local_counts_and_keeps_the_inner_axis_fastest() {
    let spectre = "simulator lang=spectre
parameters n=9
inst (out) dc n=2
subckt dc (out) n=1
drive (in 0) vsource dc=1 mag=1
load (0 out) isource dc=1 mag=0
path (in out) resistor r=2";
    let expected = "outer_value,inner_value,v(out)\n2,1,5\n2,0,4\n2,-1,3\n1,1,3\n1,0,2\n1,-1,1\n";
    for card in [
        "sw sweep dev=load param=dc start=2 stop=1 step=-1 {\nscan dc dev=drive start=1 stop=-1 lin=n\n}",
        "scan dc dev=drive start=1 stop=-1 lin=n dev2=load start2=2 stop2=1 lin2=n-1",
    ] {
        let deck = format!("{spectre}\n{card}\nends dc");
        assert_eq!(success(run("dc", &deck, &["--probe", "v(out)"])), expected);
    }
}

#[test]
fn dc_accepts_a_linear_range_around_an_operating_point() {
    let circuit = "simulator lang=spectre\ndrive (out 0) vsource dc=1";
    for (card, rows) in [
        ("scan dc dev=drive stop=2 lin=2", "0,0\n1,1\n2,2\n"),
        (
            "outer sweep dev=drive center=1 span=2 lin=2 {\nbias dc\n}",
            "0,0\n1,1\n2,2\n",
        ),
        ("scan dc dev=drive center=1 lin=2", "1,1\n"),
    ] {
        assert_eq!(
            success(run(
                "dc",
                &format!("{circuit}\n{card}"),
                &["--probe", "v(out)"]
            )),
            format!("source_value,v(out)\n{rows}")
        );
    }
}

#[test]
fn invalid_grids_and_conflicting_diode_aliases_are_located() {
    for (card, message) in [
        ("model d1 diode cj0=1p cjo=2p", "duplicate"),
        (r#"scan dc dev=drive start=0 stop="wide" lin=2"#, "wide"),
        (
            "scan dc dev=drive start=1 stop=2 lin=n/2",
            "positive integer",
        ),
        ("scan dc dev=drive start=1 stop=2 step=.5 lin=2", "step"),
        (
            "scan dc dev=drive start=1 stop=2 lin=2 dev2=drive start2=2 stop2=1 lin2=1",
            "distinct",
        ),
    ] {
        let deck =
            format!("simulator lang=spectre\nparameters n=1\ndrive (out 0) vsource dc=1\n{card}");
        let out = run("dc", &deck, &["--probe", "v(out)"]);
        let err = String::from_utf8(out.stderr).unwrap();
        assert!(
            !out.status.success() && err.contains(".sp:4:") && err.contains(message),
            "{err}"
        );
    }
}

#[test]
fn unused_subcircuit_dc_cannot_override_the_top_level_grid() {
    let top = "scan dc dev=drive start=0 stop=1 lin=2";
    let cell = "subckt unused (p)\nlocal (p 0) vsource dc=1\nsweep dc dev=local start=2 stop=9 lin=7\nends unused";
    for statements in [format!("{top}\n{cell}"), format!("{cell}\n{top}")] {
        let deck = format!("simulator lang=spectre\ndrive (out 0) vsource dc=1\n{statements}");
        assert_eq!(
            success(run("dc", &deck, &["--probe", "v(out)"])),
            "source_value,v(out)\n0,0\n0.5,0.5\n1,1\n"
        );
    }
}

#[test]
fn explicit_step_replaces_a_previous_top_level_linear_grid() {
    let src = "simulator lang=spectre
drive (out 0) vsource dc=1
first dc dev=drive start=0 stop=10 lin=2
last dc dev=drive start=3 stop=1 step=-1";
    assert_eq!(
        success(run("dc", src, &["--probe", "v(out)"])),
        "source_value,v(out)\n3,3\n2,2\n1,1\n"
    );
}

#[test]
fn only_instantiated_local_dc_grids_can_bind_the_sweep() {
    let used = "subckt active (out)\ndrive (out 0) vsource dc=1\nscan dc dev=drive start=0 stop=2 lin=2\nends active";
    let unused = "subckt unused (out)\ndrive (out 0) vsource dc=1\nscan dc dev=drive start=3 stop=7 lin=2\nends unused";
    for cells in [format!("{used}\n{unused}"), format!("{unused}\n{used}")] {
        let src = format!("simulator lang=spectre\ninst (out) active\n{cells}");
        assert_eq!(
            success(run("dc", &src, &["--probe", "v(out)"])),
            "source_value,v(out)\n0,0\n1,1\n2,2\n"
        );
    }
}

#[test]
fn dc_annotations_preserve_the_sweep_and_operating_point_in_either_order() {
    for scan in [
        "scan dc dev=drive start=0 stop=1 lin=2",
        "subckt sweep (p)\nscan dc dev=drive start=0 stop=1 lin=2\ndrive (p 0) vsource dc=1\nends sweep\nx1 (out) sweep",
    ] {
        for cards in [format!("{scan}\nbias dc annotate=status"), format!("bias dc annotate=status\n{scan}")] {
            let supply = if scan.starts_with("subckt") { "" } else { "drive (out 0) vsource dc=1" };
            let src = format!("simulator lang=spectre\n{supply}\n{cards}");
            assert_eq!(success(run("dc", &src, &["--probe", "v(out)"])),
                "source_value,v(out)\n0,0\n0.5,0.5\n1,1\n");
        }
    }
}

fn mc(deck: &str, probe: &str, mode: &str, runs: &str, threads: &str) -> String {
    success(run(
        "mc",
        deck,
        &[
            "--probe",
            probe,
            "--variation",
            mode,
            "--runs",
            runs,
            "--seed",
            "42",
            "--threads",
            threads,
        ],
    ))
}

fn samples(csv: &str) -> Vec<f64> {
    csv.lines()
        .skip(1)
        .enumerate()
        .map(|(i, line)| {
            let (index, value) = line.split_once(',').unwrap();
            assert_eq!(index.parse::<usize>().unwrap(), i);
            value.parse().unwrap()
        })
        .collect()
}

#[test]
fn statistics_moments_and_worker_replay() {
    // N(0,1) conditioned on |Z| <= 2. For the lognormal, compute the
    // moments in output units: E[exp(tZ)] = exp(t²/2) *
    // (Phi(2-t)-Phi(-2-t))/(Phi(2)-Phi(-2)).
    for (law, nominal, expected_mean, expected_sigma, lo, hi) in [
        (
            "gauss std=width percent=yes",
            10.,
            10.,
            0.8796256610342398,
            8.,
            12.,
        ),
        (
            "lnorm std=0.1",
            2.,
            2.0077492242297263,
            0.1766953318837202,
            2. * (-0.2f64).exp(),
            2. * 0.2f64.exp(),
        ),
        (
            "unif N=10 percent=yes",
            20.,
            20.,
            2. / 3f64.sqrt(),
            18.,
            22.,
        ),
    ] {
        let deck = format!(
            "simulator lang=spectre
parameters p={nominal} width=10
statistics {{ process {{ vary p dist={law} }} truncate tr=2 }}
Source (out 0) vsource dc=p"
        );
        let serial = mc(&deck, "v(out)", "process", "1024", "1");
        assert_eq!(serial, mc(&deck, "v(out)", "process", "1024", "20"));
        let values = samples(&serial);
        assert_eq!(values.len(), 1024);
        assert!(values.iter().all(|v| (lo..=hi).contains(v)));
        let mean = values.iter().sum::<f64>() / 1024.;
        let sd = (values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / 1023.).sqrt();
        let mean_error = (mean - expected_mean) / expected_sigma;
        let std_error = sd / expected_sigma - 1.;
        eprintln!(
            "{law}: mean error {mean_error:.6} sigma, std error {:.3}%",
            100. * std_error
        );
        assert!(mean_error.abs() <= 0.05, "{law} mean {mean}");
        assert!(std_error.abs() <= 0.05, "{law} sd {sd}");
    }
}

#[test]
fn statistical_paths_and_shared_process() {
    // The name "arm.leaf" is one escaped component. It must not collide
    // with the leaf in the separately declared "arm" hierarchy.
    let pre = "simulator lang=spectre
statistics { process { vary dv dist=gauss std=1 } mismatch { vary dv dist=gauss std=1 } }
parameters dv=0
subckt cell (p)
parameters local=dv
drive (p 0) vsource dc=local
ends
subckt pair (P)
leaf (P) cell
load (P 0) resistor r=1000
ends";
    let deck = format!("{pre}\nArm (a) pair\nArm.Leaf (b) cell");
    let reordered = format!("{pre}\nArm.Leaf (b) cell\nArm (a) pair");
    let get = |deck: &str, p, mode| samples(&mc(deck, p, mode, "32", "1"));
    let process = get(&deck, "v(a)", "process");
    assert_eq!(process, get(&deck, "v(b)", "process"));
    let ma = get(&deck, "v(a)", "mismatch");
    let mb = get(&deck, "v(b)", "mismatch");
    assert_ne!(ma, mb);
    assert_eq!(ma, get(&reordered, "v(a)", "mismatch"));
    assert_eq!(mb, get(&reordered, "v(b)", "mismatch"));
    let all = get(&deck, "v(a)", "all");
    assert_eq!(
        all,
        process
            .iter()
            .zip(ma)
            .map(|(p, m)| p + m)
            .collect::<Vec<_>>()
    );
    assert_eq!(
        success(run("dc", &deck, &["--probe", "v(a)"]))
            .lines()
            .last()
            .unwrap()
            .split(',')
            .next_back(),
        Some("0")
    );
}

#[test]
fn matched_divider_forwards_process_and_draws_mismatch_per_instance() {
    let deck = "simulator lang=spectre
parameters r=1k
statistics { process { vary r dist=gauss std=5 percent=yes } mismatch { vary r dist=gauss std=2 percent=yes } }
subckt arm (p n) r=100
load (p n) resistor r=r
ends
subckt upper (p n) r=100
leg (p n) arm r=r
ends
drive (in 0) vsource dc=1
top (in mid) upper r=2k
bottom (mid 0) arm r=2k";
    // The reference supplies the same nominal directly at both leaves, with
    // identical paths and draw keys. The caller's local r shadows the global r.
    let reference = deck.replace("leg (p n) arm r=r", "leg (p n) arm r=2k");
    for mode in ["process", "mismatch", "all"] {
        let output = mc(deck, "v(mid)", mode, "16", "1");
        assert_eq!(output, mc(&reference, "v(mid)", mode, "16", "1"));
        let values = samples(&output);
        if mode == "process" {
            assert!(values.iter().all(|v| (v - 0.5).abs() < 1e-8));
        } else {
            assert!(values.iter().any(|v| (v - 0.5).abs() > 1e-3));
        }
    }
}

#[test]
fn explicit_variation_requires_statistics() {
    let deck = "simulator lang=spectre\ndrive (out 0) vsource dc=1";
    let args = [
        "--probe", "v(out)", "--runs", "1", "--source", "drive", "--mean", "1", "--sigma", "0",
    ];
    assert_eq!(
        success(run("mc", deck, &args)),
        "run,source_value,v(out)\n0,1,1\n"
    );
    for mode in ["all", "process", "mismatch"] {
        let out = run(
            "mc",
            deck,
            &[args.as_slice(), &["--variation", mode]].concat(),
        );
        assert!(!out.status.success());
        assert!(String::from_utf8_lossy(&out.stderr)
            .contains("--variation requires a Spectre statistics block"));
    }
}

#[test]
fn statistics_rejects_correlation_and_invalid_options() {
    for (body, diagnostic) in [
        ("correlate param=[p q] cc=0.2", "correlate"),
        ("process { correlate param=[p q] cc=0.2 }", "correlate"),
        ("process { vary p dist=gauss std=1 vary q dist=gauss std=1 vary r dist=gauss std=1 } correlate param=[p q r] cc=-0.8", "non-PSD"),
        ("mismatch { vary p dist=gauss std=1 } correlate dev=[a b] cc=2", "non-PSD"),
        ("process { vary p dist=unif N=1 vary q dist=gauss std=1 } correlate param=[q p] cc=.2", "gauss or lnorm"),
        ("process { vary p dist=bogus std=2 }", "dist="),
        ("process { vary p dist=unif std=2 }", "requires n"),
        (
            "mismatch { vary p dist=gauss std=2 percent=maybe }",
            "percent",
        ),
        (
            "process { vary p dist=gauss std=1 } truncate tr=0",
            "truncation",
        ),
    ] {
        let deck=format!("simulator lang=spectre\nstatistics {{ {body} }}\nparameters p=1\nV1 (n 0) vsource dc=p");
        let output = run("mc", &deck, &["--probe", "v(n)", "--runs", "1"]);
        let err = String::from_utf8(output.stderr).unwrap();
        assert!(
            !output.status.success() && err.contains(":2:") && err.contains(diagnostic),
            "{err}"
        );
    }
}

#[test]
fn statistics_sweep_and_local_truncation() {
    // Vary the swept nominal, with a local truncation expression declared
    // after the vary card. The global cutoff is deliberately much larger.
    let deck = "simulator lang=spectre
parameters p=100 lim=0.1
statistics {
  mismatch { vary p dist=gauss std=10 percent=yes
             truncate tr=lim }
  truncate tr=3
}
subckt cell (pout)
out (pout 0) vsource dc=p
ends
unit (sample) cell
simulator lang=spice
.step param p list 10 20";
    let csv = mc(deck, "v(sample)", "mismatch", "32", "1");
    assert_eq!(csv, mc(deck, "v(sample)", "mismatch", "32", "20"));
    let rows = csv
        .lines()
        .skip(1)
        .map(|l| {
            l.split(',')
                .map(|v| v.parse::<f64>().unwrap())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 64);
    for (lo, hi) in rows[..32].iter().zip(&rows[32..]) {
        assert_eq!((lo[0], hi[0]), (10., 20.));
        assert_ne!(lo[2], 10.);
        assert!((lo[2] - 10.).abs() <= 0.1);
        assert_eq!(2. * lo[2], hi[2]);
    }
}

#[test]
fn statistics_percent_uses_the_process_sample_as_mismatch_center() {
    let deck = "simulator lang=spectre
statistics { process { vary r dist=unif N=2 } mismatch { vary r dist=unif N=10 percent=yes } }
subckt cell (out) r=10
drive (out 0) vsource dc=r
ends
A (out) cell";
    let get = |mode| samples(&mc(deck, "v(out)", mode, "24", "1"));
    let all = get("all");
    let process = get("process");
    let mismatch = get("mismatch");
    for ((a, p), m) in all.into_iter().zip(process).zip(mismatch) {
        assert!((a - p * m / 10.).abs() < 5e-15);
    }
    let default = success(run(
        "mc",
        deck,
        &["--probe", "v(out)", "--seed", "42", "--runs", "24"],
    ));
    assert_eq!(samples(&default), get("all"));
    let bad = run(
        "mc",
        deck,
        &["--probe", "v(out)", "--runs", "1", "--variation", "both"],
    );
    assert!(!bad.status.success());
    assert!(String::from_utf8(bad.stderr)
        .unwrap()
        .contains("--variation"));
}

#[test]
fn renamed_call_arguments_exclude_parent_mismatch_and_expressions_receive_process_variation() {
    let deck = "simulator lang=spectre
parameters r_nom=1000
statistics { process { vary r_nom dist=gauss std=50 } mismatch { vary r_nom dist=gauss std=20 } }
subckt arm (p n) r_val=10
load (p n) resistor r=r_val
ends
drive (in 0) vsource dc=1
top (in mid) arm r_val=r_nom
bottom (mid 0) resistor r=1000";
    for (mode, reference) in [("all", "process"), ("mismatch", "mismatch")] {
        let expected = if mode == "all" {
            deck.into()
        } else {
            deck.replace("r_val=r_nom", "r_val=1000")
        };
        assert_eq!(
            mc(deck, "v(mid)", mode, "8", "1"),
            mc(&expected, "v(mid)", reference, "8", "1")
        );
    }
    let direct = deck
        .replace("r_val", "r_nom")
        .replace("arm r_nom=r_nom", "arm r_nom=1000");
    let expression = direct.replace("arm r_nom=1000", "arm r_nom=1000+0*r_nom");
    assert_eq!(
        mc(&expression, "v(mid)", "process", "8", "1"),
        mc(&direct, "v(mid)", "process", "8", "1")
    );
}

#[test]
fn call_argument_aliases_use_process_only_dependencies() {
    let direct = "simulator lang=spectre
parameters r_nom=1000
statistics { process { vary r_nom dist=gauss std=50 } mismatch { vary r_nom dist=gauss std=20 } }
subckt arm (p n) r_val=1
load (p n) resistor r=r_val
ends
drive (in 0) vsource dc=1
top (in mid) arm r_val=2*r_nom
bottom (mid 0) resistor r=1000";
    let indirect = direct
        .replace(
            "parameters r_nom=1000",
            "parameters twice=2*alias alias=r_nom r_nom=1000",
        )
        .replace("r_val=2*r_nom", "r_val=twice");
    // A device-only expression may be singular at the process nominal yet
    // defined after mismatch sampling. Calls that never read it still work.
    let observed = format!("{direct}\nmonitor (nom 0) vsource dc=r_nom");
    let process = samples(&mc(&observed, "v(nom)", "process", "1", "1"))[0];
    let device_only = observed.replace(
        "parameters r_nom=1000",
        &format!("parameters r_nom=1000 local=1/(r_nom-{process})"),
    );
    assert_eq!(
        mc(&device_only, "v(mid)", "all", "1", "1"),
        mc(&observed, "v(mid)", "all", "1", "1")
    );
    for mode in ["all", "mismatch", "process"] {
        assert_eq!(
            mc(&indirect, "v(mid)", mode, "8", "1"),
            mc(direct, "v(mid)", mode, "8", "1")
        );
    }
}

fn correlation_deck(mode: &str, rho: f64, reversed: bool) -> String {
    let (vary, selector, circuit) = match mode {
        "process" => {
            let p = "vary p dist=gauss std=1";
            let q = "vary q dist=lnorm std=.5";
            let (vary, selector) = if reversed {
                (format!("{q} {p}"), "param=[q p]")
            } else {
                (format!("{p} {q}"), "param=[p q]")
            };
            let circuit = "P1 (a 0) vsource dc=p\nQ1 (b 0) vsource dc=q";
            (vary, selector, circuit.to_owned())
        }
        "mismatch" => {
            let (selector, calls) = if reversed {
                ("dev=[right left]", "Right (b) leg\nLeft (a) leg")
            } else {
                ("dev=[left right]", "Left (a) leg\nRight (b) leg")
            };
            let circuit = format!("subckt leg (out)\nQ1 (out 0) vsource dc=q\nends\n{calls}");
            ("vary q dist=lnorm std=.5".to_owned(), selector, circuit)
        }
        _ => unreachable!(),
    };
    let law = format!("{mode} {{ {vary} }}");
    let correlate = format!("correlate {selector} cc={rho}");
    let stats = if reversed {
        format!("{correlate} {law}")
    } else {
        format!("{law} {correlate}")
    };
    format!("simulator lang=spectre\nparameters p=0 q=1\nstatistics {{ {stats} }}\n{circuit}")
}

#[test]
fn correlation_worker_and_declaration_replay() {
    for rho in [-0.8, 0.0, 0.8] {
        for mode in ["process", "mismatch"] {
            let decks = [false, true].map(|reversed| correlation_deck(mode, rho, reversed));
            for probe in ["v(a)", "v(b)"] {
                let serial = mc(&decks[0], probe, mode, "64", "1");
                assert_eq!(samples(&serial).len(), 64);
                for (deck, workers) in [(&decks[0], "20"), (&decks[1], "1"), (&decks[1], "20")] {
                    assert_eq!(serial, mc(deck, probe, mode, "64", workers));
                }
            }
        }
    }
}

#[test]
fn matched_devices_reject_together_at_their_local_limits() {
    // The second member can invalidate a candidate already used by the first.
    // At cc=-1 the accepted pair must have exactly opposite deviations.
    let body = "simulator lang=spectre
parameters rho=-1
statistics { correlate dev=[A B] param=[x] cc=rho }
statistics { mismatch { vary x dist=gauss std=1 vary y dist=gauss std=1 truncate tr=t } }
subckt leg (p q) x=0 y=0 t=1
sx (p 0) vsource dc=x
sy (q 0) vsource dc=y
ends";
    let a = "A (ax ay) leg t=2";
    let b = "B (bx by) leg t=.2";
    let forward = format!("{body}\n{a}\n{b}");
    let reverse = format!("{body}\n{b}\n{a}");
    let get = |deck, probe, workers| mc(deck, probe, "mismatch", "128", workers);
    let ax = get(&forward, "v(ax)", "1");
    assert_eq!(ax, get(&reverse, "v(ax)", "20"));
    let bx = get(&forward, "v(bx)", "20");
    assert_eq!(bx, get(&reverse, "v(bx)", "1"));
    for (a, b) in samples(&ax).into_iter().zip(samples(&bx)) {
        assert_eq!(a, -b);
        assert!(a.abs() <= 0.2);
    }
    let independent = forward.replace("correlate dev=[A B] param=[x] cc=rho", "");
    for probe in ["v(ay)", "v(by)"] {
        assert_eq!(get(&forward, probe, "1"), get(&independent, probe, "20"));
    }
    let missing = forward.replace("[A B]", "[A missing]");
    let out = run("mc", &missing, &["--probe", "v(ax)", "--runs", "1"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("correlate dev=missing"));
}

#[test]
fn scalar_statistics_preserve_historical_draws() {
    let deck = "simulator lang=spectre
parameters p=2 q=3 r=4
statistics { process { vary p dist=gauss std=1 vary q dist=lnorm std=.3 vary r dist=unif N=1 } mismatch { vary p dist=lnorm std=.2 } truncate tr=1 }
subckt cell (pin)
source (pin 0) vsource dc=p+q+r
ends
unit (out) cell";
    assert_eq!(
        mc(deck, "v(out)", "all", "4", "1"),
        "run,v(out)\n0,7.367624898266135\n1,8.256530323305444\n2,7.981775158506658\n3,7.56613953945384\n"
    );
}

#[test]
fn correlated_process_coefficients_follow_the_sweep() {
    let deck = "simulator lang=spectre
parameters rho=.5 x=0 y=0
statistics { process { vary x dist=gauss std=1 vary y dist=gauss std=1 } correlate param=[x y] cc=rho }
drive (out 0) vsource dc=x+y
simulator lang=spice
.step param rho list -1 1";
    let csv = mc(deck, "v(out)", "process", "8", "1");
    for line in csv.lines().skip(1) {
        let fields: Vec<_> = line.split(',').collect();
        assert_eq!(fields[2] == "0", fields[0] == "-1");
    }
}

#[test]
fn overlapping_correlations_accept_singular_psd_and_reject_inconsistent_null_rows() {
    let deck = "simulator lang=spectre
parameters a=0 b=0 c=0
statistics { process { vary a dist=gauss std=1 vary b dist=gauss std=1 vary c dist=gauss std=1 }
correlate param=[a b] cc=1
correlate param=[b c] cc=.5
correlate param=[a c] cc=.5 }
source (out 0) vsource dc=a-b";
    assert!(samples(&mc(deck, "v(out)", "process", "32", "1"))
        .iter()
        .all(|&x| x == 0.));
    let bad = deck.replace("param=[a c] cc=.5", "param=[a c] cc=.6");
    let out = run("mc", &bad, &["--probe", "v(out)", "--runs", "1"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("non-PSD"));
}

#[test]
fn parameter_vectors_are_shared_for_process_and_local_for_mismatch() {
    let deck = "simulator lang=spectre
parameters p=0 q=0
statistics { process { vary p dist=gauss std=1 vary q dist=gauss std=1 }
             correlate param=[p q] cc=1
             mismatch { vary p dist=gauss std=1 vary q dist=gauss std=1 correlate param=[p q] cc=1 } }
simulator lang=spice
.subckt cell a b
vp a 0 p
vq b 0 q
.ends
x1 ap aq cell
x2 bp bq cell";
    for mode in ["process", "mismatch", "all"] {
        let get = |node| samples(&mc(deck, node, mode, "32", "1"));
        let a = get("v(ap)");
        let b = get("v(bp)");
        assert_eq!(a, get("v(aq)"));
        assert_eq!(b, get("v(bq)"));
        assert_eq!(a == b, mode == "process");
    }
}

#[test]
fn laplace_spectre_gain_semantics_and_hierarchical_branch() {
    let base = "simulator lang=spectre
stim (in 0) vsource dc=1 mag=1
subckt filter (out in)
parameters t=1m k=1
amp (out 0 in 0) MASTER numer=[2 3m] denom=[4 t] GAIN
ends filter
stage (out in) filter t=4m k=3
load (out 0) resistor r=2
sweep ac values=[0 1234]";
    for (option, factor) in [("gain=k", 6.), ("gainfactor=k", 3.), ("", 2.)] {
        for (master, probe, sign) in [
            ("svcvs", "v(out)", 1.),
            ("svcvs", "i(stage.amp)", -0.5),
            ("svccs", "v(out)", -2.),
        ] {
            let deck = base.replace("MASTER", master).replace("GAIN", option);
            let result = success(run("ac", &deck, &["--probe", probe]));
            for row in result.lines().skip(1) {
                use zams_solve::Complex64 as Z;
                let v: Vec<f64> = row.split(',').map(|s| s.parse().unwrap()).collect();
                let w = std::f64::consts::TAU * v[0];
                let want = Z::new(2., 3e-3 * w) / Z::new(4., 4e-3 * w) * (factor * sign);
                assert!(
                    (Z::new(v[1], v[2]) - want).abs() < 1e-9,
                    "{master} {option} {row}"
                );
            }
        }
    }
    let invalid = base
        .replace("MASTER", "svcvs")
        .replace("GAIN", "gain=1 gainfactor=1");
    let out = run("ac", &invalid, &["--probe", "v(out)"]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success()
            && out.stdout.is_empty()
            && err.contains(":5:")
            && err.contains("mutually exclusive"),
        "{err}"
    );
}

#[test]
fn laplace_origin_zero_and_mixed_language_coefficients() {
    let deck = "simulator lang=spectre
drive (in 0) vsource dc=2 mag=1
subckt cell (p in)
parameters t=4u
hf (p 0 in 0) svcvs numer=[0 t] denom=[4 t] gain=-3
ends cell
stage (out in) cell
sweep ac values=[0 1M]";
    let mixed = deck.replace(
        "hf (p 0 in 0) svcvs numer=[0 t] denom=[4 t] gain=-3",
        "simulator lang=spice\nEh p 0 in 0 LAPLACE (0,{-3*t}) / (4,{t})\nsimulator lang=spectre",
    );
    let args = ["--probe", "v(out)"];
    let csv = success(run("ac", deck, &args));
    assert_eq!(csv, success(run("ac", &mixed, &args)));
    let v: Vec<f64> = csv
        .lines()
        .last()
        .unwrap()
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();
    let s = zams_solve::Complex64::new(0., std::f64::consts::TAU * 4.);
    let h = s * (-3.) / (zams_solve::Complex64::new(4., 0.) + s);
    assert!((zams_solve::Complex64::new(v[1], v[2]) - h).abs() < 1e-9);
}

#[test]
fn laplace_comma_delimited_terminals_and_expressions() {
    let deck = "simulator lang=spectre
parameters t=1u
Vin (in 0) vsource mag=1
amp (out,0,in,0) MASTER numer=[1, t / 2] denom=[4, 2 * t]
load (out 0) resistor r=2
sweep ac values=[0 1M]";
    for master in ["svcvs", "svccs"] {
        let deck = deck.replace("MASTER", master);
        let reference = deck
            .replace("(out,0,in,0)", "(out 0 in 0)")
            .replace("[1, t / 2]", "[1 0.5u]")
            .replace("[4, 2 * t]", "[4 2u]");
        let args = ["--probe", "v(out)"];
        assert_eq!(
            success(run("ac", &deck, &args)),
            success(run("ac", &reference, &args))
        );
    }
}

#[test]
fn mixed_language_laplace_rejects_td_at_source_card() {
    for law in ["TD=5p LAPLACE in 0 1 / 1,1u", "in 0 LAPLACE 1 / 1,1u TD=5p"] {
        let deck = format!("simulator lang=spectre\nVin (in 0) vsource mag=1\nsimulator lang=spice\nEf out 0 {law}\nsimulator lang=spectre\nsweep ac freq=1M");
        let out = run("ac", &deck, &["--probe", "v(out)"]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success()
                && out.stdout.is_empty()
                && err.contains(":4:")
                && err.contains("TD on LAPLACE is unsupported"),
            "{err}"
        );
    }
}
