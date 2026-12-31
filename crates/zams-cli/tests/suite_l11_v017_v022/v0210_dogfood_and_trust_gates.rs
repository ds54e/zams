//! Release regressions exercised through the public CLI.
#![forbid(unsafe_code)]
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{
    fs,
    process::{Command, Output},
};

fn run(deck: &str, args: &str) -> Output {
    let dir = test_dir::create("rc21");
    fs::write(dir.join("a.sp"), deck).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(args.split_whitespace())
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    result
}
fn ok(out: Output) -> String {
    assert!(
        out.status.success() && !String::from_utf8_lossy(&out.stderr).contains("UNKNOWN"),
        "{out:?}"
    );
    String::from_utf8(out.stdout).unwrap()
}
fn deterministic(deck: &str, args: &str) -> Output {
    let invoke = |n| {
        let mut output = run(deck, &format!("{args} --threads {n}"));
        if args.contains("--json") {
            // Provenance records the requested worker count.
            output.stdout = String::from_utf8(output.stdout)
                .unwrap()
                .replacen(&format!(r#""threads":{n}}}"#), r#""threads":1}"#, 1)
                .into_bytes();
        }
        output
    };
    let first = invoke(1);
    for n in [4, 12] {
        assert_eq!(first, invoke(n), "{args} workers={n}");
    }
    first
}
fn unstable(out: Output) {
    assert_eq!(out.status.code(), Some(4), "{out:?}");
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("unstable orbit") && out.stdout.is_empty(),
        "{out:?}"
    );
}
const LATCH: &str = "Latch
Iin 0 out SIN(0 1u 1meg)
R1 out 0 10k
B1 out 0 I=-1m*V(out)+1m*V(out)^3
C1 out 0 10p
.tran 1n 1u
.end
";
const BEAT: &str = "Detector
I1 0 out SIN(10u 100n 1meg)
I2 0 out SIN(0 100n 1.1meg)
R1 out 0 100
D1 out 0 det
.model det D(IS=1e-12 KF=1e-13)
.end
";
const BLIND: &str = "Noise
Va a 0 sin(0 1 1meg)
Vb b 0 sin(0 1 1.1meg)
Rx x 0 1k
B1 out 0 V=v(x)*(1+(3*v(a)-4*v(a)^3)*(3*v(b)-4*v(b)^3))
.end
";
const BUCK: &str = "buck
Vin vin 0 10
Vpwm pwm 0 pulse(0 1 1u 200n 200n 3.8u 10u)
Vref ref 0 1
S1 vin sw pwm 0 switch
S2 sw 0 ref pwm switch on
.model switch SW(ron=0.02 roff=1meg vt=0.5 vh=0)
L1 sw out 100u
C1 out 0 47u
R1 out 0 8
.tran 100n 10u
.end
";
const LOOP: &str = "loop
Eamp ret 0 0 sum 100
Vprobe ret drv 0
R1 drv sum 10k
R2 sum 0 10k
.tran 10n 1u
.end
";
const G25: &str = "Growing
Vin in 0 sin(0 1 1meg)
R1 in out 1k
C1 out 0 1n
G1 out 0 out 0 -1251m
.tran 20n 10u
.end
";
#[test]
fn power_breakdown_counts_only_terminal_work_of_a_voltage_dependent_capacitor() {
    // The unity buffer keeps the same C(v) while requiring a live ddt
    // instead of the parser's single-voltage charge primitive.
    let deck = "switched RC
V1 a 0 SIN(5 2 1meg)
R1 a b 1k
Esense sense 0 b 0 1
C5 b 0 c='100p+1p*v(sense)'
Vck ck 0 pulse(0 1 13n 10n 10n 490n 1u)
S1 c 0 ck 0 sm
R2 a c 10k
.model sm sw(ron=1k roff=1meg vt=0.5 vh=0)
.tran 1n 20u
.end";
    let work = |src: &str| {
        let csv = ok(run(
            src,
            "pss --poincare a.sp --period 1u --power-breakdown",
        ));
        let total = |name| {
            csv.lines()
                .find(|line| line.split(',').next() == Some(name))
                .unwrap()
                .split(',')
                .nth(3)
                .unwrap()
                .parse::<f64>()
                .unwrap()
        };
        assert!(total("c5").abs() < 1e-13, "{csv}");
        total("v1")
    };
    let charge = deck.replace("c='100p+1p*v(sense)'", "q='100p*v(b)+0.5p*v(b)^2'");
    let reference = work(&charge);
    assert!((reference + 2.415928e-9).abs() < 1e-14);
    assert!((work(deck) - reference).abs() < 1e-14);
}

#[test]
fn issue_847_fast_rhp_cannot_disappear_on_both_implicit_meshes() {
    for mode in ["--power-breakdown", "--probe v(out)"] {
        let out = run(
            G25,
            &format!("pss --netlist a.sp --period 1u --poincare {mode}"),
        );
        assert!(
            !out.status.success()
                && out.stdout.is_empty()
                && !String::from_utf8_lossy(&out.stderr).starts_with("STABLE"),
            "{out:?}"
        );
    }
}
#[test]
fn issue_848_growth_over_ninety_nepers_and_two_tone_beat() {
    for two in [false, true] {
        let d = if two {
            LATCH.replace(".end", "I2 0 out SIN(0 1u 1.1meg)\n.end")
        } else {
            LATCH.to_string()
        };
        let f = if two { "--fund2 1.1meg" } else { "" };
        for extra in ["", "--pac 123k --source Iin", "--pxf 123k"] {
            unstable(run(
                &d,
                &format!("hb a.sp --probe v(out) --fund 1meg {f} {extra}"),
            ));
        }
    }
}
#[test]
fn issue_848_cmos_latch_and_mc() {
    let latch = "cross-coupled inverters
Vdd dd 0 1.8
I1 0 out SIN(0 1u 10meg)
R1 out dd 10k
R2 x dd 10k
Mn1 out x 0 0 n w=10u l=1u
Mn2 x out 0 0 n w=10u l=1u
Mp1 out x dd dd p w=10u l=1u
Mp2 x out dd dd p w=10u l=1u
.model n nmos level=1 kp=200u vto=0.4 lambda=0.01
.model p pmos level=1 kp=200u vto=-0.4 lambda=0.01
C1 out 0 1p
C2 x 0 1p
.end";
    unstable(run(latch, "hb a.sp --fund 10meg --probe v(out)"));
    unstable(run(
        LATCH,
        "mc --netlist a.sp --analysis hb --fund 1meg --harmonics 5 --probe v(out) --runs 2",
    ));
}
#[test]
fn g1_lossless_is_inconclusive_with_empty_json_table() {
    let out = deterministic(
        "LC\nI1 0 out SIN(0 1m 1meg)\nC1 out 0 1n\nL1 out 0 1u\n.end",
        "hb a.sp --fund 1meg --probe v(out) --json",
    );
    assert_eq!(out.status.code(), Some(5), "{out:?}");
    let j = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(j["summary"]["stability"].string(), "UNKNOWN");
    assert_eq!(j["summary"]["reason_code"].string(), "StabilityUndecidable");
    assert!(j["runs"].array()[0]["table"]["rows"].array().is_empty());
}
#[test]
fn g5_stable_diode_and_class_ab() {
    for d in [
        "detector
Vin in 0 sin(0 10m 1meg)
R1 in out 1k
C1 out 0 10n
D1 out 0 det
.model det d(is=1e-14)
.end",
        "class AB
Vdd dd 0 1.8
Vng gn 0 sin(1.45 10m 1meg)
Vpg gp 0 sin(0.35 10m 1meg)
Mn dd gn out 0 n w=10u l=1u
Mp 0 gp out dd p w=10u l=1u
.model n nmos level=1 kp=200u vto=0.4
.model p pmos level=1 kp=200u vto=-0.4
C1 out 0 100p
R1 out 0 10k
.end",
    ] {
        let out = ok(deterministic(
            d,
            "hb a.sp --fund 1meg --probe v(out) --json",
        ));
        assert_eq!(
            json::parse(&out)["runs"].array()[0]["stability"].string(),
            "STABLE"
        );
    }
}
#[test]
fn issue_849_white_only_beat_and_explicit_flicker() {
    for card in [false, true] {
        let deck = if card {
            BEAT.replace(".end", ".hbnoise v(out) lin 2 100k 120k flicker=no\n.end")
        } else {
            BEAT.to_owned()
        };
        let extra = if card { "" } else { "--pnoise 100k" };
        let out = run(
            &deck,
            &format!("hb a.sp --tones 1meg,1.1meg --probe v(out) {extra}"),
        );
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("white-only"),
            "{out:?}"
        );
        assert!(ok(out).contains("100000,"));
    }
    let out = run(
        BEAT,
        "hb a.sp --tones 1meg,1.1meg --probe v(out) --pnoise 100k --flicker",
    );
    assert!(
        !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("NoiseSingularity"),
        "{out:?}"
    );
}
#[test]
fn issue_850_parseval_detects_missing_third_by_third_conversion() {
    // sin(3a) sin(3b) contributes 1/4 to the mean squared gain.
    let cmd = "hb a.sp --tones 1meg,1.1meg --probe v(out) --pnoise 100k";
    let out = deterministic(BLIND, cmd);
    assert_eq!(out.status.code(), Some(5), "{out:?}");
    assert!(
        out.stdout.is_empty() && String::from_utf8_lossy(&out.stderr).contains("NoiseTruncation")
    );
    let reference = ok(run(
        &BLIND.replace(
            "B1 out 0 V=v(x)*(1+(3*v(a)-4*v(a)^3)*(3*v(b)-4*v(b)^3))",
            "E1 out 0 x 0 1",
        ),
        cmd,
    ));
    let full = ok(deterministic(
        BLIND,
        &format!("{cmd} --harmonics 7 --noise-truncation-tol 0.3"),
    ));
    let psd = |s: &str| {
        s.lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    assert!((psd(&full) / psd(&reference) - 1.25).abs() < 1e-8);
}
#[test]
fn issue_851_aligned_linear_switch() {
    for h in ["0.5n", "1n", "2n"] {
        let deck = format!(
            "RC
V1 in 0 1
V2 gate 0 pulse(0 1 10n 4n 4n 46n 100n)
S1 in out gate 0 sw
.model sw sw(ron=100 roff=1meg vt=0.5)
R1 out 0 1k
C1 out 0 1n
.tran {h} 100n
.end"
        );
        ok(deterministic(
            &deck,
            "pss --netlist a.sp --period 100n --poincare --probe v(out)",
        ));
    }
}
#[test]
fn issue_852_forced_wave_and_pac_refuse_lambda_2_46() {
    let d = LATCH.replace("10p", "1n");
    for cmd in ["pss", "pss --pac --frequency 123k --source Iin"] {
        unstable(run(
            &d,
            &format!("{cmd} --netlist a.sp --period 1u --probe v(out)"),
        ));
        let json_out = run(
            &d,
            &format!("{cmd} --netlist a.sp --period 1u --probe v(out) --json"),
        );
        assert_eq!(json_out.status.code(), Some(4), "{json_out:?}");
        let report = json::parse(std::str::from_utf8(&json_out.stdout).unwrap());
        assert_eq!(report["summary"]["stability"].string(), "UNSTABLE");
        assert_eq!(
            report["summary"]["reason_code"].string(),
            "DRIVEN_ORBIT_UNSTABLE"
        );
        assert!(report["runs"].array()[0]["table"]["rows"]
            .array()
            .is_empty());
    }
}
#[test]
fn issue_853_emir_refines_rms_peak_average_and_fm() {
    let dir = test_dir::create("emir-rc");
    fs::write(dir.join("a.dspf"), "R1 pad out 10 W=1u L=1u layer=M1\n").unwrap();
    for (drive, stop, avg, rms, peak) in [
        (
            "sin(0 1m 1meg)",
            "1u",
            2.,
            std::f64::consts::FRAC_1_SQRT_2 - 7e-6,
            2.,
        ),
        (
            "sin(0 1m 1meg)\nI2 out 0 sin(0 1m 1meg 0 0 90)",
            "1u",
            2.,
            2.,
            std::f64::consts::SQRT_2 - 1e-5,
        ),
        (
            "sin(0 -1m 1meg)",
            "0.5u",
            std::f64::consts::FRAC_2_PI - 1e-5,
            2.,
            2.,
        ),
        ("sffm(0 1m 1meg 2 300k)", "1u", 2., 2., 0.99999),
        (
            "sin(0 1m 1meg)",
            "1u",
            2.,
            std::f64::consts::FRAC_1_SQRT_2,
            2.,
        ),
    ] {
        fs::write(
            dir.join("a.sp"),
            format!("supply\nVp pad 0 1\nIload out 0 {drive}\n.tran 100n {stop}\n.end"),
        )
        .unwrap();
        fs::write(
            dir.join("l"),
            format!("[M1]\navg=\"{avg} mA/um\"\nrms=\"{rms} mA/um\"\npeak=\"{peak} mA/um\"\n"),
        )
        .unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args([
                "emir",
                "a.sp",
                "--parasitics",
                "a.dspf",
                "--limits",
                "l",
                "--pad",
                "pad",
            ])
            .output()
            .unwrap();
        let text = String::from_utf8_lossy(&out.stdout);
        if rms == std::f64::consts::FRAC_1_SQRT_2 {
            assert_eq!(out.status.code(), Some(5), "{out:?}");
            assert!(text.contains("INCONCLUSIVE") && text.contains(r#""time_resolved":false"#));
        }
        assert!(
            matches!(
                (out.status.code(), text.contains("INCONCLUSIVE")),
                (Some(5), true)
            ) || out.status.code() == Some(1) && text.contains("FAIL"),
            "{drive}: {out:?}"
        );
    }
    fs::remove_dir_all(dir).unwrap();
}
#[test]
fn issue_854_compat_uses_bound_models() {
    for (body, modes, reason) in [
        (
            "S1 a 0 b 0 sw\n.model sw sw(ron=1 roff=1meg)",
            "pss pac pnoise",
            "SWITCH_UNSUPPORTED",
        ),
        ("T1 a 0 b 0 z0=50 td=1n", "pss pac", "TLINE_UNSUPPORTED"),
        (
            "M1 a b 0 0 nch w=1u l=1u\n.model nch nmos level=1",
            "pnoise",
            "MOS1_UNSUPPORTED",
        ),
        (
            "Q1 a b 0 np\n.model np npn(tf=1n ptf=10)",
            "pss pac pnoise",
            "BJT_PTF_UNSUPPORTED",
        ),
        ("Q1 a b 0 np\n.model np npn", "sens", "BJT_UNSUPPORTED"),
    ] {
        for mode in modes.split_whitespace() {
            let out = run(
                &format!("capability\n{body}\nR1 a 0 1k\nV1 b 0 1\n.end"),
                &format!("compat a.sp --analysis {mode} --json"),
            );
            assert!(
                !out.status.success() && String::from_utf8_lossy(&out.stdout).contains(reason),
                "{mode} {out:?}"
            );
        }
    }
}
#[test]
fn issue_855_voltage_driven_probe_preserves_tian_gain() {
    let csv = ok(deterministic(
        LOOP,
        "stb a.sp --probe Vprobe --start 1k --period 1u --periodic",
    ));
    let t = csv
        .lines()
        .nth(1)
        .unwrap()
        .split(',')
        .nth(4)
        .unwrap()
        .parse::<f64>()
        .unwrap();
    assert!((t - 50.).abs() < 1e-9, "{csv}");
}
#[test]
fn issue_856_unit_powers_preserve_flux_division() {
    for law in ["pow(x,1)", "x**1", "x^1"] {
        let d = format!("parallel\nI1 0 a 3\nL1 a 0 flux={{1m*{law}}}\nL2 a 0 2m\n.op\n.end");
        assert_eq!(
            ok(run(&d, "dc a.sp --probe i(L1)")).lines().last(),
            Some("2")
        );
    }
}
#[test]
fn issue_857_series_meters_in_either_order() {
    let dir = test_dir::create("series-meter");
    fs::write(
        dir.join("die"),
        "device,time_s,temperature_K\nM1,0,300\nM1,1e-8,300\n",
    )
    .unwrap();
    fs::write(
        dir.join("law"),
        "device=M1
mechanism=HCI
polarity=nmos
A=0.2 V/A/s^n
Ea=0.025851999786435 eV
gamma=1 1/V
n=0.5 1
Vmin=0 V
Vmax=2 V
Tmin=250 K
Tmax=400 K
lifetime=1 s
current=i(Vsense)
Imin=0 A
Imax=1 A",
    )
    .unwrap();
    for chain in ["Vsense dd mid 0\nV2 mid d 0", "V2 mid d 0\nVsense dd mid 0"] {
        fs::write(dir.join("a.sp"),format!("stress\nVdd dd 0 1.2\n{chain}\nVg g 0 pulse(0 1.2 1n 100p 100p 4n 10n)\nM1 d g 0 0 nch W=2u L=1u\n.model nch nmos (level=1 vto=0.4 kp=60u)\n.assert v(d) 2\n.tran 100p 10n\n.end")).unwrap();
        let report = ok(Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args([
                "sim",
                "--soa",
                "--netlist",
                "a.sp",
                "--aging",
                "law",
                "--thermal-history",
                "die",
            ])
            .output()
            .unwrap());
        assert_eq!(json::parse(&report)["status"].string(), "resolved");
    }
    fs::remove_dir_all(dir).unwrap();
    let out = run(
        BUCK,
        "pss --netlist a.sp --period 10u --poincare --power-breakdown --probe v(out)",
    );
    assert!(!out.status.success() && String::from_utf8_lossy(&out.stderr).contains("--probe"));
}
#[test]
fn issue_858_linear_dc_endpoint_matches_card() {
    let d = "ac\nVin in 0 dc 0 ac 1\nR1 in out 1k\nC1 out 0 1n\n.ac lin 2 0 1\n.end";
    let cli = ok(run(
        d,
        "ac a.sp --probe v(out) --start 0 --stop 1 --points 2 --scale lin",
    ));
    assert_eq!(cli, ok(run(d, "ac a.sp --probe v(out)")));
    assert!(!run(
        d,
        "ac a.sp --probe v(out) --start 0 --stop 1 --points 2 --scale log"
    )
    .status
    .success());
}
#[test]
fn issue_859_complementary_contacts_and_active_low_model() {
    for h in ["100n", "50n", "25n"] {
        let d = BUCK.replace(".tran 100n", &format!(".tran {h}"));
        ok(run(
            &d,
            "pss --netlist a.sp --period 10u --poincare --probe v(out)",
        ));
    }
    let d="active low\nV1 in 0 1\nV2 gate 0 1\nS1 in out gate 0 sw\n.model sw SW(ron=1meg roff=1 vt=0.5)\nR1 out 0 1k\n.op\n.end";
    ok(run(d, "compat a.sp --analysis op"));
    let v = ok(run(d, "dc a.sp --probe v(out)"));
    assert!(v.lines().last().unwrap().parse::<f64>().unwrap() < 0.002);
}
#[test]
fn public_periodic_help_and_equals_preset() {
    let help = ok(run("", "--help"));
    for mode in ["--pac", "--pnoise", "--xf", "--pz"] {
        assert!(help.contains(mode));
    }
    for command in ["hb", "sp", "pss", "ac"] {
        assert!(help.contains(&format!("\n  {command} ")));
    }
    let deck = "linear\nVin in 0 1\nR1 in out 1k\nC1 out 0 1p\n.tran 1n 10n\n.end";
    let args = "sim --netlist a.sp --probe v(out)";
    assert_eq!(
        ok(run(deck, &format!("{args} --preset=ax"))),
        ok(run(deck, &format!("{args} --preset ax")))
    );
}

#[test]
fn issue_857_load_pull_refuses_an_unresolved_point_once() {
    let deck = "Negative output conductance
P1 in 0 port=1 z0=40
P2 out 0 port=2 z0=80
R1 out 0 100
C1 out 0 10n
G1 0 out out 0 0.015
G2 0 out in 0 0.01
.end";
    let args = "rf a.sp --engine hb --f1 1meg --rs 40 --rl 80 --harmonics 1 --load-pull";
    let out = run(deck, &format!("{args} 0.3j"));
    assert_eq!(out.status.code(), Some(5), "{out:?}");
    assert!(out.stdout.is_empty());
    assert_eq!(
        String::from_utf8_lossy(&out.stderr)
            .matches("stability: UNKNOWN")
            .count(),
        1
    );
    unstable(run(deck, &format!("{args} 0.8")));
    // Under an arbitrary passive tuner the Thevenin port remains dissipative.
    let passive = "RL output
P1 in 0 port=1 z0=40
P2 out 0 port=2 z0=80
Rin in 0 100
Ebuf src 0 in 0 2
Rseries src mid 70
Lseries mid out 1u
.end";
    let rows = ok(deterministic(passive, &format!("{args} 0.3j")));
    assert!(rows.contains("p_out_w") && rows.lines().count() == 2);
}

#[test]
fn issue_852_integration_damping_cannot_certify_a_lossless_pair() {
    let deck = "LC\nI1 0 out SIN(0 1m 1meg)\nC1 out 0 1n\nL1 out 0 1u\n.tran 1n 1u\n.end";
    for cmd in ["pss", "pss --pac --frequency 123k --source I1"] {
        let args = format!("{cmd} --netlist a.sp --period 1u --probe v(out) --json");
        let out = deterministic(deck, &args);
        assert_eq!(out.status.code(), Some(5), "{out:?}");
        let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(report["summary"]["stability"].string(), "UNKNOWN");
        assert!(report["runs"].array()[0]["table"]["rows"]
            .array()
            .is_empty());
        let damped = deck.replace(".end", "R1 out 0 1k\n.end");
        let stable = ok(deterministic(&damped, &args));
        assert_eq!(
            json::parse(&stable)["runs"].array()[0]["stability"].string(),
            "STABLE"
        );
    }
}

#[test]
fn forced_shooting_nonlinear_and_pnoise_gates_reject_growth_and_lossless_pairs() {
    let fast_nl = "fast rhp
Vin in 0 sin(0 1 1meg)
R1 in out 1k
C1 out 0 1n
G1 out 0 out 0 -1251m
Vx x 0 -1
Rx x y 1k
Dx y 0 dm
.model dm d(is=1e-14)
.tran 20n 1u
.end";
    for cmd in [
        "pss --netlist a.sp --period 1u --probe v(out) --json",
        "pss --pac --netlist a.sp --period 1u --frequency 123k --source Vin --probe v(out) --json",
        "pss --pnoise --netlist a.sp --period 1u --frequency 123k --probe v(out) --json",
    ] {
        let out = run(fast_nl, cmd);
        assert_eq!(out.status.code(), Some(4), "{cmd}: {out:?}");
        let j = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(j["summary"]["stability"].string(), "UNSTABLE");
        assert_eq!(
            j["summary"]["reason_code"].string(),
            "DRIVEN_ORBIT_UNSTABLE"
        );
        assert!(j["runs"].array()[0]["table"]["rows"].array().is_empty());
    }
    let coarse_latch = "cross-coupled inverters
Vdd dd 0 1.8
I1 0 out SIN(0 1u 1meg)
R1 out dd 10k
R2 x dd 10k
Mn1 out x 0 0 n w=10u l=1u
Mn2 x out 0 0 n w=10u l=1u
Mp1 out x dd dd p w=10u l=1u
Mp2 x out dd dd p w=10u l=1u
.model n nmos level=1 kp=200u vto=0.4 lambda=0.01
.model p pmos level=1 kp=200u vto=-0.4 lambda=0.01
C1 out 0 1p
C2 x 0 1p
.tran 8n 1u
.end";
    for cmd in [
        "pss --netlist a.sp --period 1u --probe v(out) --json",
        "pss --pac --netlist a.sp --period 1u --frequency 123k --source I1 --probe v(out) --json",
    ] {
        let out = run(coarse_latch, cmd);
        assert!(matches!(out.status.code(), Some(4 | 5)), "{cmd}: {out:?}");
        let j = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert!(j["runs"].array()[0]["table"]["rows"].array().is_empty());
        assert_ne!(j["summary"]["stability"].string(), "STABLE");
    }
    let lc_inert = "lc
I1 0 out sin(0 1m 1meg)
C1 out 0 1n
L1 out 0 1u
Vx x 0 -1
Rx x y 1k
Dx y 0 dm
.model dm d(is=1e-14)
.tran 1n 1u
.end";
    let lc_driven = lc_inert.replace("Vx x 0 -1", "Vx x 0 sin(0.6 0.1 1meg)");
    for deck in [lc_inert, lc_driven.as_str()] {
        for cmd in [
            "pss --netlist a.sp --period 1u --probe v(out) --json",
            "pss --pnoise --netlist a.sp --period 1u --frequency 123k --probe v(out) --json",
        ] {
            let out = run(deck, cmd);
            assert_eq!(out.status.code(), Some(5), "{cmd}: {out:?}");
            let j = json::parse(std::str::from_utf8(&out.stdout).unwrap());
            assert_eq!(j["summary"]["stability"].string(), "UNKNOWN");
            assert!(j["runs"].array()[0]["table"]["rows"].array().is_empty());
        }
    }
    let fast_lin = "fast
Vin in 0 sin(0 1 1meg)
R1 in out 1k
C1 out 0 1n
G1 out 0 out 0 -1251m
.tran 20n 1u
.end";
    let out = run(
        fast_lin,
        "pss --pnoise --netlist a.sp --period 1u --frequency 123k --probe v(out)",
    );
    assert_eq!(out.status.code(), Some(4), "{out:?}");
    assert!(out.stdout.is_empty());
    let qp_grow = format!(
        "{}
I2 0 out sin(0 1u 1.1meg)
.end",
        fast_lin.trim_end_matches(".end")
    );
    let out = run(
        &qp_grow,
        "hb a.sp --tones 1meg,1.1meg --probe v(out) --pnoise 100k --json",
    );
    assert_eq!(out.status.code(), Some(4), "{out:?}");
    assert_eq!(
        json::parse(std::str::from_utf8(&out.stdout).unwrap())["summary"]["reason_code"].string(),
        "DRIVEN_ORBIT_UNSTABLE"
    );
}

#[test]
fn hub_switching_and_sparse_pulse_growth_cannot_publish_stable() {
    // 1. Floating charge islands whose largest-capacitance node switches
    // mid-period must keep one fixed elimination hub across the entire orbit.
    let r_deck = "\
hub switching island
Va a 0 SIN(5 4 1meg)
D1 b a dj
C2 b c 4p
C3 c d 3.5p
G1 b 0 b 0 -4u
R2 c 0 10k
R3 d 0 1k
.model dj d(is=1e-18 cjo=10p vj=0.7 m=0.5)
Vcc vcc 0 5
Rb vcc qb 1meg
Rc vcc qc 10k
Q1 qc qb 0 qn
.model qn npn(is=1e-16 bf=100 cje=1p cjc=1p tf=10p)
.end
";
    let hub_deck = "\
hub
Iin a z SIN(0 1m 1e8)
Ra a 0 1k
Rz z 0 1k
Rm m 0 1k
C1 a z 10p
Gn a z a z -1m
Q1 z m a qm
.model qm npn(is=1e-18 bf=100 cje=1p cjc=1p vje=0.75 vjc=0.75 mje=0.33 mjc=0.33)
.end
";
    for (name, deck, args) in [
        (
            "hub_r",
            r_deck,
            "hb --netlist a.sp --fund 1meg --harmonics 15 --probe v(b) --json",
        ),
        (
            "hub_q",
            hub_deck,
            "hb --netlist a.sp --fund 1e8 --harmonics 8 --probe v(a,z) --json",
        ),
    ] {
        let out = run(deck, args);
        assert_eq!(
            out.status.code(),
            Some(4),
            "{name} hb must exit 4: stdout={} stderr={}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
    }

    // 2. Short growth window alongside a 17-stage diode-RC ladder (n > 16)
    // must be rejected on forced pss/pac/pnoise.
    let mut lad17 =
        String::from("lad17 pulse\n.model dd d(is=1e-14 cjo=1p)\nVin in 0 sin(0 0.5 1e6)\n");
    let mut prev = String::from("in");
    for i in 1..=17 {
        let cur = format!("n{i}");
        lad17.push_str(&format!(
            "R{i} {prev} {cur} 100\nC{i} {cur} 0 10p\nD{i} {cur} 0 dd\n"
        ));
        prev = cur;
    }
    lad17.push_str(
        "Vclk clk 0 pulse(0 1 402e-9 0.5n 0.5n 3e-9 1u)\n\
Cx x 0 10p\nRx x 0 100k\nIx 0 x sin(0 1n 1e6)\n\
Bx x 0 I=-1*v(clk)*v(x)\n.tran 1n 1u\n.end\n",
    );
    for args in [
        "pss --netlist a.sp --period 1u --probe v(n1)",
        "pss --pac --netlist a.sp --period 1u --frequency 1meg --probe v(n1)",
        "pss --pnoise --netlist a.sp --period 1u --frequency 1k --probe v(n1)",
    ] {
        let out = run(&lad17, args);
        assert!(
            matches!(out.status.code(), Some(4 | 5)),
            "lad17 {args} must refuse unstable pulse: rc={:?} stderr={}",
            out.status.code(),
            String::from_utf8_lossy(&out.stderr)
        );
    }

    // 3. Large irreducible block (> 256 rows) with a pulsed fast growing pole
    // must be rejected by sparse_midpoint frozen-pole checks.
    for coeff in ["0.1", "1"] {
        let mut lad260 =
            String::from("lad260 pulse\n.model dd d(is=1e-14 cjo=1p)\nVin in 0 sin(0 0.5 1e6)\n");
        let mut prev = String::from("in");
        for i in 1..=260 {
            let cur = format!("n{i}");
            lad260.push_str(&format!(
                "R{i} {prev} {cur} 100\nC{i} {cur} 0 10p\nD{i} {cur} 0 dd\n"
            ));
            prev = cur;
        }
        lad260.push_str(&format!(
            "Vclk clk 0 pulse(0 1 300.3n 1p 1p 100n 1u)\n\
Cx x 0 7p\nRc x n260 1k\nBx x 0 I=-{coeff}*v(clk)*v(x)\n.tran 4n 1u\n.end\n"
        ));
        let out = run(&lad260, "pss --netlist a.sp --period 1u --probe v(n1)");
        assert!(
            matches!(out.status.code(), Some(4 | 5)),
            "lad260 coeff={coeff} must refuse fast growing pole: rc={:?} stderr={}",
            out.status.code(),
            String::from_utf8_lossy(&out.stderr)
        );
    }
}

#[test]
fn issue_1522_prescribed_switch_crossing_at_another_clock_corner() {
    let deck = "clocked RC
V1 in 0 DC 1
Va a 0 PULSE(0 1 100n 2n 2n 400n 1u)
Vb b 0 PULSE(0 1 101n 2n 2n 500n 1u)
R1 in x 1k
C1 x 0 100p
S1 x 0 a 0 sm
.model sm sw vt=0.5 vh=0 ron=100 roff=1meg
.options method=trbdf2
.tran 1n 5u 0 1n
.end";
    let strobe = |deck: &str, probe: &str| {
        let args = format!("pss --netlist a.sp --period 1u --poincare --probe {probe}");
        let csv = ok(run(deck, &args));
        csv.lines()
            .last()
            .unwrap()
            .split_once(',')
            .unwrap()
            .1
            .parse::<f64>()
            .unwrap()
    };
    for corner in ["99n", "101n", "101.5n"] {
        let v = strobe(&deck.replace("101n", corner), "v(x)");
        assert!((v - 0.99273).abs() < 1e-4, "{corner}: {v}");
    }

    // The falling high-side gate and rising low-side gate each cross
    // during the other gate's edge. The second landing can round late.
    let half = "half bridge
Vin in 0 DC 5
Vh gh 0 PULSE(0 1 100n 2n 2n 396n 1u)
Vl gl 0 PULSE(0 1 499n 2n 2n 580n 1u)
S1 in sw gh 0 sm
S2 sw 0 gl 0 sm
Csw sw 0 100p
Rsw sw 0 10k
L1 sw out 10u
C1 out 0 1u
R1 out 0 5
.model sm sw vt=0.5 vh=0 ron=0.1 roff=1meg
.options method=trbdf2
.tran 1n 5u 0 1n
.end";
    let v = strobe(half, "v(out)");
    for delay in ["498.9999n", "499.0001n"] {
        let control = strobe(&half.replace("499n", delay), "v(out)");
        assert!((v - control).abs() < 1e-5, "{v} vs {control}");
    }
}
