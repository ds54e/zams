//! Black-box checks. Change one physical card, reparse and resolve both
//! decks in fresh processes. No solver internals enter the FD reference.
#[allow(dead_code)]
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "support/test_dir.rs"]
mod test_dir;

use json::Json;
use std::fs;
use std::process::{Command, Output};

const AMP: &str = "Asymmetric MOS amplifier
Vdd dd 0 1.8
Vss ss 0 0
Vp ip 0 .75
Vn in 0 .72
M1 out ip ss ss n w=12u l=1u
M2 out in ss ss n w=3u l=1u
Rload dd out 5k
Cout out ss 2p
.model n nmos(level=1 vto=0.4 kp=180u lambda=0.08)
.option reltol=1e-12 abstol=1e-16 vntol=1e-14
.end
";

const LDO: &str = "Feedback PMOS regulator
Vin in 0 2.2
Vref ref 0 0.8
Iload out 0 2m
Itail tail 0 300u
Mref gate ref tail 0 n W=90u L=1u
Mfb mirror sense tail 0 n W=90u L=1u
Mmirror mirror mirror in in pm W=80u L=1u
Mload gate mirror in in pm W=80u L=1u
Mpass out gate in in pp W=1000u L=1u
Rtop out fb 3k
Rbot fb 0 3k
Cfb fb 0 20p
Vloop fb sense 0
Rgate gate 0 35k
Cgate gate 0 18p
Resr out cap 3.2
Cout cap 0 8n
.model n nmos(level=1 vto=.41 kp=200u lambda=.22 gamma=.15 cox=4m cgdo=.25n)
.model pm pmos(level=1 vto=-.42 kp=90u lambda=.24 cox=4m cgdo=.25n)
.model pp pmos(level=1 vto=-.42 kp=90u lambda=.22 cox=4m cgdo=.3n cgso=.25n)
.option reltol=1e-12 abstol=1e-16 vntol=1e-14
.end
";

const CMP: &str = "Clocked StrongARM latch
Vrail vdd 0 1.2
Vclk clk 0 PWL(0 0 70p 1.2)
Vplus vp 0 .87225
Vminus vn 0 .86775
Rp vp ip 12k
Rn vn in 13k
Mip dp ip tail 0 n w=3.6u l=.18u
Min dn in tail 0 n w=3.5u l=.18u
Mtail tail clk 0 0 n w=7u l=.18u
Mln op on dp 0 n w=4u l=.18u
Mrn on op dn 0 n w=4u l=.18u
Mlp op on vdd vdd p w=5u l=.18u
Mrp on op vdd vdd p w=5u l=.18u
Mpc op clk vdd vdd p w=2.5u l=.18u
Mnc on clk vdd vdd p w=2.5u l=.18u
Mpr dp clk vdd vdd p w=1.8u l=.18u
Mnr dn clk vdd vdd p w=1.8u l=.18u
Coutp op 0 12f
Coutn on 0 12.6f
Cgd1 ip dp .7f
Cgd2 in dn .74f
Ccouple1 ip op .85f
Ccouple2 on in .8f
Cin1 ip 0 4f
Cin2 in 0 4.2f
Cdp dp 0 4f
Cdn dn 0 3.9f
Ctail tail 0 2f
.model n nmos(level=1 vto=.30 kp=220u lambda=.12)
.model p pmos(level=1 vto=-.31 kp=115u lambda=.12)
.end
";

const SRAM: &str = "6T cell
Vs vdd 0 1
Vwl wl 0 0
Vbl bl 0 1
Vblb blb 0 1
Mpu q qb vdd vdd p w=110n l=50n
Mpd q qb 0 0 n w=210n l=50n
Ma q wl bl 0 a w=150n l=50n
Mpu2 qb q vdd vdd p2 w=115n l=51n
Mpd2 qb q 0 0 n2 w=200n l=49n
Ma2 qb wl blb 0 a2 w=143n l=51n
.model p pmos(level=1 vto=-.29 kp=100u lambda=.14)
.model n nmos(level=1 vto=.26 kp=205u lambda=.12)
.model a nmos(level=1 vto=.25 kp=190u lambda=.16)
.model p2 pmos(level=1 vto=-.27 kp=105u lambda=.11)
.model n2 nmos(level=1 vto=.28 kp=198u lambda=.10)
.model a2 nmos(level=1 vto=.27 kp=200u lambda=.13)
.end
";

const LADDER: &str = "Weighted three-bit voltage DAC
V0 bit0 0 0
V1 bit1 0 0
V2 bit2 0 PWL(0 0 25p 0 175p 1)
Vdd dd 0 1
Rbias dd out 20k
R0 bit0 out 4050
R1 bit1 out 1980
R2 bit2 out 1000
Rload out 0 6k
Cload out 0 1p
.tran 5p 6n
.option reltol=1e-10 abstol=1e-16 vntol=1e-13
.end
";

fn invoke(mode: &str, deck: impl AsRef<[u8]>, args: &[&str]) -> Output {
    let dir = test_dir::create("analog-fom");
    let path = dir.join("cell.sp");
    fs::write(&path, deck).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_zams"))
        .args(["fom", mode])
        .arg(&path)
        .args(args)
        .output()
        .unwrap();
    fs::remove_dir_all(dir).unwrap();
    result
}

fn run(mode: &str, deck: &str, args: &[&str], threads: &str) -> String {
    let args = [args, &["--json", "--threads", threads]].concat();
    let result = invoke(mode, deck, &args);
    let doc = String::from_utf8(result.stdout).unwrap();
    assert!(
        result.status.success(),
        "{mode} {args:?}\n{doc}\n{}",
        String::from_utf8_lossy(&result.stderr)
    );
    doc
}

fn metric<'a>(doc: &'a Json, name: &str) -> &'a Json {
    doc["summary"]["metrics"]
        .array()
        .iter()
        .find(|row| row["name"].string() == name && (name != "inl" || row["code"].number() == 1.))
        .unwrap_or_else(|| panic!("missing {name}"))
}

fn certify(
    mode: &str,
    deck: &str,
    flags: &[&str],
    change: (&str, &str, f64),
    metrics: &[&str],
) -> Json {
    let (param, token, nominal) = change;
    assert_eq!(deck.matches(token).count(), 1);
    let one = run(mode, deck, flags, "1");
    assert_eq!(
        one,
        run(mode, deck, flags, "4"),
        "worker-dependent {mode} JSON"
    );
    let doc = json::parse(&one);
    assert_eq!(doc["schema"].string(), "zams.result/3");
    assert_eq!(doc["command"].string(), "fom");
    assert_eq!(doc["status"].string(), "COMPLETED");
    assert_eq!(doc["summary"]["mode"].string(), mode);
    for row in doc["summary"]["metrics"].array() {
        let ranked = row["sensitivities"].array();
        assert!(!ranked.is_empty());
        for s in ranked {
            assert_eq!(
                s["scaled"].number(),
                s["derivative"].number() * s["nominal"].number()
            );
        }
        assert!(ranked
            .windows(2)
            .all(|pair| pair[0]["scaled"].number().abs() >= pair[1]["scaled"].number().abs()));
    }
    let h = nominal.abs() * 1e-5;
    let shift = |delta| {
        let changed = deck.replace(token, &format!("{:e}", nominal + delta));
        json::parse(&run(mode, &changed, flags, "1"))
    };
    let (plus, minus) = (shift(h), shift(-h));
    for name in metrics {
        let axis = metric(&doc, name)["sensitivities"]
            .array()
            .iter()
            .find(|s| s["parameter"].string() == param)
            .unwrap();
        assert!((axis["nominal"].number() / nominal - 1.).abs() < 1e-12);
        let adj = axis["derivative"].number();
        let fd = (metric(&plus, name)["value"].number() - metric(&minus, name)["value"].number())
            / (2. * h);
        let rel = ((adj - fd) / fd).abs();
        println!("{mode} {name} / {param}  adjoint {adj:e}  FD {fd:e}  relative {rel:e}");
        assert!(
            fd.is_finite() && fd != 0. && rel <= 1e-3,
            "{mode} {name}: {rel:e}"
        );
    }
    doc
}

#[test]
fn analog_fom_ignores_latin1_comment_bytes() {
    let annotated = [
        AMP.trim_end_matches(".end\n").as_bytes(),
        b"* 25 \xb0C\n.end\n",
    ]
    .concat();
    let result = invoke("analog", annotated, &[]);
    assert!(result.status.success(), "{result:?}");
    assert_eq!(result.stdout, invoke("analog", AMP, &[]).stdout);
}

#[test]
fn amplifier_bias_and_moving_unity_crossing() {
    let doc = certify(
        "analog",
        AMP,
        &[
            "--param",
            "M1.w,rload,cout",
            "--freq",
            "8meg",
            "--band",
            "1k,1g",
        ],
        ("m1.w", "12u", 12e-6),
        &[
            "a_dm_dc",
            "dc_gain_db",
            "gain_db",
            "cmrr_db",
            "psrr_pos_db",
            "psrr_neg_db",
            "ugf_hz",
            "phase_margin_deg",
            "v_os",
        ],
    );
    // Both channels are saturated. Solve the drain KCL and the one-pole
    // transfer directly, neglecting the solver's tiny junction shunts.
    let current = 0.5 * 180e-6 * (12. * 0.35_f64.powi(2) + 3. * 0.32_f64.powi(2));
    let conductance = 1. / 5000. + 0.08 * current;
    let bias = (1.8 / 5000. - current) / conductance;
    let gain = -0.5 * 180e-6 * (12. * 0.35 - 3. * 0.32) * (1. + 0.08 * bias) / conductance;
    let ratio = (gain * gain - 1.).sqrt();
    for (name, expected) in [
        ("a_dm_dc", gain),
        (
            "ugf_hz",
            conductance * ratio / (std::f64::consts::TAU * 2e-12),
        ),
        ("phase_margin_deg", 180. - ratio.atan().to_degrees()),
    ] {
        assert!((metric(&doc, name)["value"].number() / expected - 1.).abs() < 1e-7);
    }
}

#[test]
fn ldo_supply_polarity_preserves_delivered_current_and_line_slope() {
    for supply in ["Vin in 0 2", "Vin 0 in -2"] {
        let deck = format!(
            "resistive regulator
{supply}
R1 in out 100
RL out 0 300
C1 out 0 100p
Iload out 0 1m
.end"
        );
        let doc = certify(
            "ldo",
            &deck,
            &[
                "--param",
                "Iload",
                "--freq",
                "1k",
                "--dropout",
                "1.425,1.8,2.2",
            ],
            ("iload", "1m", 1e-3),
            &["i_q", "v_out_dc", "dropout_v"],
        );
        // Vout = 0.75 Vin - 75 Iload. Iq = (Vin - Vout)/100 - Iload.
        assert!((metric(&doc, "dropout_v")["value"].number() - 0.575).abs() < 1e-12);
        let iq = metric(&doc, "i_q");
        assert!((iq["value"].number() - 0.00475).abs() < 1e-14);
        assert!((iq["sensitivities"].array()[0]["derivative"].number() + 0.25).abs() < 1e-12);
        assert!((metric(&doc, "line_regulation")["value"].number() - 0.75).abs() < 1e-12);
    }
}

#[test]
fn closed_loop_regulation_and_dropout() {
    certify(
        "ldo",
        LDO,
        &[
            "--param",
            "mpass.w,rtop,cout",
            "--freq",
            "80k,3meg,30meg",
            "--dropout",
            "1.5,1.51,2.2",
            "--loop-probe",
            "Vloop",
            "--band",
            "100,1g",
        ],
        ("mpass.w", "1000u", 0.001),
        &[
            "v_out_dc",
            "i_q",
            "line_regulation",
            "load_regulation",
            "psrr_db",
            "z_out_ohm",
            "droop_v",
            "dropout_v",
            "ugf_hz",
            "phase_margin_deg",
            "gain_margin_db",
        ],
    );
}

#[test]
fn latch_regeneration_and_kickback() {
    certify(
        "comparator",
        CMP,
        &["--param", "MiP.w,coutp,mpc.vto,rp"],
        ("mip.w", "3.6u", 3.6e-6),
        &["t_decision", "v_os_dyn", "delta_v_out", "v_kick_peak"],
    );
}

#[test]
fn renamed_latch_output_and_signed_pmos_threshold() {
    let deck = CMP
        .replace(" op ", " left ")
        .replace("Mlp left on vdd vdd p ", "Mlp left on vdd vdd pl ")
        .replace(
            ".end",
            ".model pl pmos(level=1 vto=-.3167 kp=115u lambda=.12)\n.end",
        );
    certify(
        "comparator",
        &deck,
        &[
            "--nodes",
            "vdd,clk,vp,vn,ip,in,left,on,dp,dn,tail",
            "--param",
            "Mlp.vto",
        ],
        ("mlp.vto", "-.3167", -0.3167),
        &["t_decision", "v_os_dyn", "delta_v_out", "v_kick_peak"],
    );
}

#[test]
fn butterfly_write_fold_and_read_current() {
    certify(
        "sram",
        SRAM,
        &["--param", "mpd.w", "--param", "mpu.vto,ma.w,vs"],
        ("mpd.w", "210n", 210e-9),
        &["snm_hold", "snm_read", "write_margin", "i_read"],
    );
}

#[test]
fn sram_uses_deck_spelling_for_dotted_storage_nodes() {
    let deck = SRAM.replace(" q ", " q.1 ");
    let read = |nodes| {
        let report = json::parse(&run(
            "sram",
            &deck,
            &["--param", "vs", "--nodes", nodes],
            "1",
        ));
        metric(&report, "snm_read")["value"].number()
    };
    assert_eq!(read("vdd,Q.1,qb,wl,bl,blb"), read("vdd,q%2e1,qb,wl,bl,blb"));
}

#[test]
fn issue_1526_cell_junction_limits_use_nominal_model_currents() {
    for (mode, deck, param, name) in [
        ("sram", SRAM, "vs", "snm_read"),
        ("comparator", CMP, "vcm", "t_decision"),
    ] {
        let hot = deck.replace(".end", ".temp 85\n.end");
        let value = |src| {
            let doc = json::parse(&run(mode, src, &["--param", param], "1"));
            metric(&doc, name)["value"].number()
        };
        assert_eq!(value(&hot), value(&hot.replace("level=1", "level=1 is=0")));
        let cold = deck
            .replace(".end", ".temp -40\n.end")
            .replace("level=1", "level=1 is=1p");
        reject(mode, &cold, &["--param", param]);
    }
}

#[test]
fn issue_1526_cell_checks_leakage_at_operating_temperature() {
    for (mode, deck, param) in [("sram", SRAM, "vs"), ("comparator", CMP, "vcm")] {
        let flags = ["--param", param];
        run(
            mode,
            &deck.replace(".end", ".options temp=125\n.end"),
            &flags,
            "1",
        );
        let hot = deck.replace(".end", ".temp 200\n.end");
        let error = reject(mode, &hot, &flags);
        assert!(error["diagnostics"].array()[0]["message"]
            .string()
            .contains("junction leakage"));
        run(
            mode,
            &hot.replace("level=1", "level=1 is=1e-17"),
            &flags,
            "1",
        );
    }
}

#[test]
fn symmetric_cell_keeps_both_active_lobes() {
    let deck = SRAM
        .replace("p2 w=115n l=51n", "p w=110n l=50n")
        .replace("n2 w=200n l=49n", "n w=210n l=50n")
        .replace("a2 w=143n l=51n", "a w=150n l=50n");
    let doc = json::parse(&run("sram", &deck, &["--param", "mpd.w"], "4"));
    for metric in ["snm_hold", "snm_read"] {
        let rows: Vec<_> = doc["summary"]["metrics"]
            .array()
            .iter()
            .filter(|m| m["name"].string() == metric)
            .collect();
        assert_eq!(rows.len(), 2);
        assert_eq!(rows[0]["lobe"].string(), "left");
        assert_eq!(rows[1]["lobe"].string(), "right");
        assert_eq!(rows[0]["value"].number(), rows[1]["value"].number());
        assert_ne!(
            rows[0]["sensitivities"].array()[0]["derivative"].number(),
            rows[1]["sensitivities"].array()[0]["derivative"].number()
        );
    }
}

// Independently sample a full-scale coherent tone and fit its fundamental.
// The CLI integrates the staircase analytically instead.
fn sampled_enob(levels: &[f64], adc: bool) -> f64 {
    let n = 1 << 18;
    let tone = |k| (std::f64::consts::TAU * (k as f64 + 0.5) / n as f64).cos();
    let sample = |x: f64| {
        let code = 0.5 * (x + 1.) * levels.len() as f64;
        if adc {
            levels[1..].partition_point(|v| *v <= code) as f64
        } else {
            levels[code as usize]
        }
    };
    let mut dc = 0.;
    let mut fundamental = 0.;
    for k in 0..n {
        let x = tone(k);
        let y = sample(x);
        dc += y / n as f64;
        fundamental += 2. * x * y / n as f64;
    }
    let error = (0..n)
        .map(|k| {
            let x = tone(k);
            (sample(x) - dc - fundamental * x).powi(2)
        })
        .sum::<f64>()
        / n as f64;
    (10. * (0.5 * fundamental.powi(2) / error).log10() - 1.76) / 6.02
}

#[test]
fn fom_converter_fine_steps_resolve_a_single_settling_band_crossing() {
    let deck = "One-bit RC DAC
Vdd vdd 0 1
V0 bit0 0 PWL(0 0 50.3n 0 52.3n 1 400n 1)
R1 bit0 out 10k
C1 out 0 2p
R2 out 0 90k
.tran 0.05n 400n
.end";
    let args = [
        "--bits",
        "1",
        "--param",
        "R1",
        "--settle",
        "vdd,bit0,.47,.1,.9,.009",
    ];
    // The 2 ns ramp drives an 18 ns pole. At 1% error the output moves
    // by only 10 uV per 20 ps step, below the 16 uV contact tolerance.
    let expected = 50.3e-9 + 18e-9 * (900. * (2_f64 / 18.).exp_m1()).ln();
    for step in ["0.05n 400n", "1n 400n 0 0.02n"] {
        let net = deck.replace("0.05n 400n", step);
        let doc = json::parse(&run("converter", &net, &args, "1"));
        let t = metric(&doc, "t_settle")["value"].number();
        assert!((t - expected).abs() < 1e-12, "{step}: {t}");
    }
}

#[test]
fn converter_settling_honors_tmax_independently_of_display_step() {
    let deck = "Two-bit RC DAC
V0 in 0 PWL(0 0 1n 0 2n 1)
V1 bit 0 0
Vdd dd 0 1
R0 in out 2k
R1 bit out 1k
Rload out 0 2k
Cload out 0 32.281p
.tran 20n 400n 0 0.1n
.option reltol=1e-8 abstol=1e-16 vntol=1e-12
.end";
    let args = ["--param", "r0", "--settle", "vdd,in,.51,0,.25,31.25u"];
    let one = run("converter", deck, &args, "1");
    for workers in ["4", "8"] {
        assert_eq!(one, run("converter", deck, &args, workers));
    }
    let fine = deck.replace("20n 400n", "0.1n 400n");
    assert_eq!(one, run("converter", &fine, &args, "1"));
    // Convolve the 1 ns ramp with the 500 ohm Thevenin RC response.
    // After the ramp, solve for the last entry into the 31.25 uV band.
    let tau = 500. * 32.281e-12_f64;
    let expected = 1e-9 + tau * (0.25 / 31.25e-6 * tau / 1e-9 * (1e-9 / tau).exp_m1()).ln();
    let settle = metric(&json::parse(&one), "t_settle")["value"].number();
    assert!((settle - expected).abs() < 1e-12, "{settle} vs {expected}");
}

#[test]
fn converter_code_adjoints_sine_and_settling() {
    let doc = certify(
        "converter",
        LADDER,
        &[
            "--bits",
            "3",
            "--param",
            "r2,r1",
            "--settle",
            "vdd,bit2,.51,.025,.53,.01",
        ],
        ("r2", "1000", 1000.),
        &[
            "lsb_v",
            "inl",
            "dnl",
            "worst_inl",
            "worst_dnl",
            "enob",
            "t_settle",
            "slew_rate",
            "t_pd",
        ],
    );
    // Independent divider solution at every code, including reference loading.
    let g = [1. / 4050., 1. / 1980., 1. / 1000.];
    let sum = g.iter().sum::<f64>() + 1. / 6000. + 1. / 20000.;
    let codes = doc["summary"]["metrics"]
        .array()
        .iter()
        .filter(|row| row["name"].string() == "voltage");
    assert_eq!(codes.clone().count(), 8);
    let mut levels = vec![];
    for (i, row) in codes.enumerate() {
        let drive = (0..3)
            .filter(|b| i & (1 << b) != 0)
            .map(|b| g[b])
            .sum::<f64>();
        assert!((row["value"].number() - (drive + 1. / 20000.) / sum).abs() < 1e-12);
        levels.push(7. * drive / g.iter().sum::<f64>());
    }
    assert!((metric(&doc, "enob")["value"].number() - sampled_enob(&levels, false)).abs() < 2e-4);
    let adc = certify(
        "converter",
        LADDER,
        &[
            "--kind",
            "adc",
            "--param",
            "r1",
            "--drive",
            "V0=0,1,0,1,0,1,0,1",
            "--drive",
            "V1=0,0,1,1,0,0,1,1",
            "--drive",
            "V2=0,0,0,0,1,1,1,1",
        ],
        ("r1", "1980", 1980.),
        &["inl", "dnl", "enob", "sinad_db"],
    );
    assert!((metric(&adc, "enob")["value"].number() - sampled_enob(&levels, true)).abs() < 2e-4);
}

fn reject(mode: &str, deck: &str, flags: &[&str]) -> Json {
    let output = invoke(mode, deck, &[flags, &["--json"]].concat());
    assert!(
        matches!(output.status.code(), Some(2..=4)),
        "{mode} {flags:?} {output:?}"
    );
    let doc = json::parse(std::str::from_utf8(&output.stdout).unwrap());
    assert_eq!(doc["status"].string(), "ERROR");
    assert_eq!(
        doc["exit_code"].number(),
        f64::from(output.status.code().unwrap())
    );
    assert!(!doc["diagnostics"].array().is_empty());
    assert!(!std::str::from_utf8(&output.stdout)
        .unwrap()
        .contains("\"sensitivities\""));
    assert!(!String::from_utf8_lossy(&output.stderr).contains("panicked"));
    doc
}

#[test]
fn fixed_cells_reject_global_shunts() {
    for (mode, deck) in [("sram", SRAM), ("comparator", CMP)] {
        for option in ["rshunt=50k", "cshunt=20f"] {
            reject(
                mode,
                &deck.replace(".end", &format!(".options {option}\n.end")),
                &[],
            );
        }
    }
}

#[test]
fn rejects_bad_options_decks_and_experiments() {
    for flags in [
        &["--junk"][..],
        &["--freq", "NaN"],
        &["--threads", "0"],
        &["--threads", "257"],
        &["--freq", "1", "--freq", "2"],
        &["--param", "M1.w,m1.W"],
        &["--param", "rghost"],
        &["--supply", "vdd"],
        &["--input-pos", "Vn"],
        &["--output", "unknown"],
        &["--band", "1,10"],
        &["--band", "1meg,1"],
        &["--freq"],
    ] {
        reject("analog", AMP, flags);
    }
    reject("unknown", AMP, &[]);
    reject(
        "analog",
        &AMP.replace("Cout out ss 2p", "L1 out ss 1n"),
        &[],
    );
    reject("ldo", &LDO.replace("Iload out 0", "Iload 0 out"), &[]);
    reject("ldo", LDO, &["--load-step", "2n:1m,2n:2m"]);
    reject("ldo", LDO, &["--dropout", "2.5,2,2.2"]);
    reject("ldo", LDO, &["--param", "vin,vin.dc"]);
    reject("ldo", LDO, &["--loop-probe", "vloop", "--band", "1k,2k"]);
    reject("comparator", &CMP.replace("Mlp op on", "Mlp op op"), &[]);
    reject("comparator", &CMP.replace("Cdp dp 0 4f", ""), &[]);
    reject("comparator", CMP, &["--steps", "1"]);
    reject("sram", &SRAM.replace("Ma q wl bl 0", "Ma q wl bl vdd"), &[]);
    reject("sram", &SRAM.replace(".end", "Rstray q 0 1k\n.end"), &[]);
    reject("sram", &SRAM.replace("kp=100u", "kp=100u gamma=.2"), &[]);
    reject("sram", SRAM, &["--points", "3"]);
    reject("converter", LADDER, &["--drive", "V0=1,2,3"]);
    reject("converter", LADDER, &["--high", "1", "--drive", "V0=0,1"]);
    reject(
        "converter",
        LADDER,
        &["--drive", "V0=0,1", "--drive", "v0=0,1"],
    );
    reject("converter", LADDER, &["--bits", "64"]);
    reject("converter", LADDER, &["--param", "v0"]);
    reject("converter", LADDER, &["--output-neg", "out"]);
    // At 100 ps the trigger coincides with a step boundary.
    reject(
        "converter",
        LADDER,
        &["--param", "r2", "--settle", "vdd,bit2,.5,.025,.53,.01"],
    );
    reject(
        "converter",
        &LADDER.replace("out 1000", "out 4000"),
        &["--kind", "adc"],
    );
}

#[test]
fn help_and_human_output_cover_all_modes() {
    for (mode, deck, name) in [
        ("analog", AMP, "dc_gain_db"),
        ("ldo", LDO, "line_regulation"),
        ("comparator", CMP, "v_os_dyn"),
        ("sram", SRAM, "snm_hold"),
        ("converter", LADDER, "worst_inl"),
    ] {
        let help = Command::new(env!("CARGO_BIN_EXE_zams"))
            .args(["fom", mode, "--help"])
            .output()
            .unwrap();
        assert!(help.status.success());
        assert!(String::from_utf8_lossy(&help.stdout).contains(&format!("zams fom {mode} FILE.sp")));
        let output = invoke(mode, deck, &[]);
        let text = String::from_utf8_lossy(&output.stdout);
        assert!(
            output.status.success() && text.contains(name) && text.contains("dF/dp"),
            "{mode} {output:?}"
        );
    }
}

#[test]
fn mos1_charge_in_analog_fom_matches_ac_and_moving_crossing_derivatives() {
    let deck = "ota
Vdd vdd 0 1.8
Vss vss 0 0
Vp vp 0 0.9 ac 0.5
Vn vn 0 0.9 ac 0.5 180
Ib vdd bias 20u
M5 bias bias vss vss nm w=10u l=1u
M0 t bias vss vss nm w=20u l=1u
M1 a vn t vss nm w=20u l=0.5u
M2 out vp t vss nm w=20u l=0.5u
M3 a a vdd vdd pm w=20u l=1u
M4 out a vdd vdd pm w=20u l=1u
CL out 0 1p
RL out 0 10meg
.model nm nmos level=1 vto=0.45 kp=200u lambda=0.1 tox=4n cgso=0.3n cgdo=0.3n
.model pm pmos level=1 vto=-0.45 kp=80u lambda=0.1 tox=4n cgso=0.3n cgdo=0.3n
.end";
    let doc = certify(
        "analog",
        deck,
        &["--param", "cl", "--band", "1meg,1g", "--reference", "0.9"],
        ("cl", "1p", 1e-12),
        &["ugf_hz", "phase_margin_deg"],
    );
    // .ac dec 200 1meg 1g, interpolating vdb(out) at the falling zero.
    let ugf = metric(&doc, "ugf_hz")["value"].number();
    let pm = metric(&doc, "phase_margin_deg")["value"].number();
    assert!(
        (ugf / 8.328158e7 - 1.).abs() < 1e-4 && (pm - 77.25136).abs() < 0.01,
        "{ugf} {pm}"
    );
}

#[test]
fn issue_1420_amplifier_honors_control_temperature() {
    let figures = |settings: &str| {
        let deck = AMP.replace(".end", &format!("{settings}\n.end"));
        let doc = json::parse(&run("analog", &deck, &["--freq", "10"], "1"));
        ["gain_db", "output_offset_v"].map(|name| metric(&doc, name)["value"].number())
    };
    let hot = figures(".options temp=125");
    assert_ne!(hot, figures(""));
    assert_eq!(
        figures(".control\noption temp=125\nop\nprint v(out)\n.endc"),
        hot
    );
}

#[test]
fn issue_2187_ldo_charge_and_gradients_follow_the_card() {
    let deck = "PMOS LDO
Vin in 0 3.3 ac 1
Vref ref 0 1.2
Iload out 0 20m
Itail tail 0 20u
M1 gate ref tail 0 n W=20u L=1u
M2 mir fbs tail 0 n W=20u L=1u
M3 mir mir in in p W=20u L=2u
M4 gate mir in in p W=20u L=2u
MP out gate in in p W=8000u L=0.5u
R1 out fb 120k
R2 fb 0 120k
Vloop fb fbs 0
Cout out 0 1n
.model n nmos(level=1 vto=.5 kp=170u lambda=.05 tox=7n cgso=.3n cgdo=.3n)
.model p pmos(level=1 vto=-.6 kp=60u lambda=.05 tox=7n cgso=.3n cgdo=.3n)
.option reltol=1e-10 abstol=1e-16 vntol=1e-13
.end";
    // Independent AC probe and STB Tian references at the same bias.
    for (oxide, psrr, gain, phase) in [
        ("tox=7n", 4.69936, 13.44919, 30.77060),
        ("cox=4.93306257m", 4.67152, 13.09999, 30.50994),
    ] {
        let doc = certify(
            "ldo",
            &deck.replace("tox=7n", oxide),
            &[
                "--freq",
                "10meg",
                "--loop-probe",
                "Vloop",
                "--param",
                "cout,mp.w",
            ],
            ("mp.w", "8000u", 8e-3),
            &["psrr_db", "z_out_ohm", "droop_v", "gain_margin_db"],
        );
        for (name, value) in [
            ("psrr_db", psrr),
            ("gain_margin_db", gain),
            ("phase_margin_deg", phase),
        ] {
            let got = metric(&doc, name)["value"].number();
            assert!((got - value).abs() < 1e-4, "{oxide} {name} {got}");
        }
    }
}

#[test]
fn issue_2187_converter_settling_uses_transient_gate_model() {
    let deck = "One-bit PMOS current cell
Vdd vdd 0 1.8
V0 d 0 PWL(0 0 1n 0 1.2n 1.8)
M1 g d 0 0 n W=4u L=0.5u
M2 g d vdd vdd p W=8u L=0.5u
M3 out g vdd vdd p W=40u L=0.5u
Rl out 0 1k
.model n nmos(level=1 vto=.5 kp=170u lambda=.05 tox=7n cgso=.3n cgdo=.3n)
.model p pmos(level=1 vto=-.5 kp=60u lambda=.05 tox=7n cgso=.3n cgdo=.3n)
.tran 5p 2n
.option reltol=1e-9 abstol=1e-16 vntol=1e-12
.end";
    // 1 ps .meas tran 50% trigger-to-output delays, rounded to 0.01 ps.
    for (oxide, delay) in [("tox=7n", 168.22e-12), ("cox=4.93306257m", 175.77e-12)] {
        let args = [
            "--bits",
            "1",
            "--high",
            "1.8",
            "--param",
            "Rl,m3.w",
            "--settle",
            "vdd,d,0.9,0,1.530036613,0.0153",
        ];
        let cards = deck.replace("tox=7n", oxide);
        let one = run("converter", &cards, &args, "1");
        assert_eq!(one, run("converter", &cards, &args, "4"));
        let got = metric(&json::parse(&one), "t_pd")["value"].number();
        assert!((got - delay).abs() < 0.3e-12, "{oxide} {got}");
    }
}
