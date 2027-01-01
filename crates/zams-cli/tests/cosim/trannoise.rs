use super::{column, success, Bench};
use std::{fs, os::unix::fs::PermissionsExt, process::Output};

fn run(b: &Bench, tag: &str, extra: &[&str]) -> Output {
    b.cosim_top(
        "dut.sp",
        "dut",
        &[
            &[
                "--wave-grid",
                "uniform",
                "--wave-out",
                &format!("{tag}.zwf"),
                "--event-log",
                &format!("{tag}.events"),
            ][..],
            extra,
        ]
        .concat(),
    )
}

fn metric<'a>(output: &'a str, name: &str) -> &'a str {
    output
        .lines()
        .find_map(|line| line.strip_prefix(name))
        .unwrap()
}

fn equal_run(b: &Bench, tag: &str, args: &[&str], cold: &str) -> String {
    let output = success(run(b, tag, args));
    for name in ["committed_trajectory_hash=", "event_log_hash="] {
        assert_eq!(metric(&output, name), metric(cold, name), "{tag} {name}");
    }
    for ext in ["zwf", "events"] {
        assert!(
            b.bytes(&format!("{tag}.{ext}")) == b.bytes(&format!("cold.{ext}")),
            "{tag}.{ext}"
        );
    }
    output
}

fn dummy_timer(b: &Bench, delay_fs: u64) {
    // An extra timer interrupts the peer with exactly the same drive word.
    // Each interruption follows the normal public OPEN, DRIVE and seal path.
    b.put("wake", &format!(r#"#!/bin/sh
set -eu
sed '/fork : await_arrival/a\                        begin #{delay_fs}; drive_woke = 1; end' "$4" > wake.sv
iverilog -g2012 -s "$2" -o wake.vvp "$3" wake.sv
exec vvp -n wake.vvp
"#));
    fs::set_permissions(b.0.join("wake"), fs::Permissions::from_mode(0o700)).unwrap();
}

#[test]
fn mid_cell_restore_and_electrically_idle_wakeups_are_bit_exact() {
    let b = Bench::new();
    // Bias, hence the resistor PSD, changes between the cell start and the cut.
    // The first two digital drives land inside a cell and on a cell edge.
    let deck = "noisy RC\nVdd vdd 0 1\nVr ramp 0 PWL(0 0 8n 1)\nR1 pad out r='1k*(1+v(ramp))'\nC1 out 0 1p\n.tran 20p 8n 0 20p";
    b.put("dut.sp", deck);
    b.put("dut.sv", "`timescale 1ps/1ps\nmodule dut(output reg drive, input sense); initial begin drive=0; #1370 drive=1; #630 drive=0; #3350 drive=1; end endmodule");
    b.put("map.json", r#"{"schema_version":3,"structure":{"sample_ps":10,"ports":{"d2a":[{"port":"drive","node":"pad"}],"a2d":[{"port":"sense","node":"out"}]}}}"#);
    let flags = [
        "--noise-fmax",
        "500meg",
        "--noise-seed",
        "18446744073709551615",
        "--noise-scale",
        "2.5",
    ];
    let saved = run(
        &b,
        "cold",
        &[
            &flags[..],
            &[
                "--save-at",
                "1370ps",
                "--save-state",
                "image",
                "--threads",
                "1",
            ],
        ]
        .concat(),
    );
    assert!(
        String::from_utf8_lossy(&saved.stderr).contains("at 1370 ps"),
        "{saved:?}"
    );
    let cold = success(saved);
    assert!(metric(&cold, "wasted_steps=").parse::<usize>().unwrap() > 0);
    equal_run(
        &b,
        "restore",
        &[&flags[..], &["--restart", "image", "--threads", "1"]].concat(),
        &cold,
    );

    for (slot, other) in [(1, "400meg"), (3, "0"), (5, "1")] {
        let mut changed = flags;
        changed[slot] = other;
        let error = run(
            &b,
            "mismatch",
            &[&changed[..], &["--restart", "image", "--threads", "1"]].concat(),
        );
        assert!(!error.status.success());
        assert!(String::from_utf8_lossy(&error.stderr)
            .contains("checkpoint format or configuration mismatch"));
        assert!(!b.0.join("mismatch.zwf").exists());
    }

    let changed = run(
        &b,
        "flicker",
        &[
            &flags[..],
            &["--noise-flicker", "--restart", "image", "--threads", "1"],
        ]
        .concat(),
    );
    assert!(!changed.status.success());
    assert!(String::from_utf8_lossy(&changed.stderr)
        .contains("checkpoint format or configuration mismatch"));
    assert!(!b.0.join("flicker.zwf").exists());

    let other_seed = success(run(
        &b,
        "other-seed",
        &[
            "--noise-fmax",
            "500meg",
            "--noise-scale",
            "2.5",
            "--noise-seed",
            "0",
        ],
    ));
    assert_ne!(
        metric(&other_seed, "committed_trajectory_hash="),
        metric(&cold, "committed_trajectory_hash=")
    );
    assert_ne!(b.bytes("other-seed.zwf"), b.bytes("cold.zwf"));
    if let Some(binary) = super::xezim::binary() {
        equal_run(
            &b,
            "xezim",
            &[
                &flags[..],
                &[
                    "--digital-backend",
                    "xezim",
                    "--digital-bin",
                    binary.to_str().unwrap(),
                    "--threads",
                    "20",
                ],
            ]
            .concat(),
            &cold,
        );
    }

    b.put(
        "dut.sp",
        &format!("{deck}\n.trannoise fmax=500meg seed=18446744073709551615 scale=2.5"),
    );
    equal_run(&b, "card", &["--threads", "20"], &cold);
    dummy_timer(&b, 37_000);
    let peer = ["--digital-backend", "sv-cmd", "--digital-bin", "./wake"];
    // This second cut has no drive change. The saved resistor current was
    // frozen at the preceding drive, when the ramp was at a different bias.
    let capture = run(
        &b,
        "wakes",
        &[
            &peer[..],
            &["--save-at", "1500ps", "--save-state", "idle-image"],
        ]
        .concat(),
    );
    let diagnostics = String::from_utf8_lossy(&capture.stderr);
    let cut: u64 = diagnostics
        .split_once("saved cosim checkpoint at ")
        .unwrap()
        .1
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    assert!((1500..1600).contains(&cut));
    let wakes = success(capture);
    for ext in ["events", "zwf"] {
        assert!(b.bytes(&format!("cold.{ext}")) == b.bytes(&format!("wakes.{ext}")));
    }
    equal_run(
        &b,
        "idle-restore",
        &[&peer[..], &["--restart", "idle-image"]].concat(),
        &cold,
    );
    assert_eq!(
        metric(&wakes, "committed_trajectory_hash="),
        metric(&cold, "committed_trajectory_hash=")
    );
    assert!(
        metric(&wakes, "ipc_exchanges=").parse::<usize>().unwrap()
            > metric(&cold, "ipc_exchanges=").parse::<usize>().unwrap() + 100
    );
}

#[test]
fn idle_cut_before_drive_preserves_uniform_samples_across_a_wave_block() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "RC ramp
Vdd vdd 0 1
Rpad pad 0 1k
Vr in 0 PWL(0 0 16n 1)
R1 in out 1k
C1 out 0 10p
.option method=be reltol=0.1 vntol=0.01
.tran 1n 10n 0 2n
.trannoise fmax=25meg seed=42
.end",
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1ps\nmodule dut(output reg drive=0); initial #8300 drive=1; endmodule",
    );
    b.put("map.json", r#"{"schema_version":3,"structure":{"sample_ps":1,"ports":{"d2a":[{"port":"drive","node":"pad"}]}},"observe":{"probes":["out"]}}"#);
    let cold = success(run(&b, "cold", &[]));
    // The timer wakes on a sample tick just after the first 8192 rows
    // flush. The drive at 8300 ps shortens the step covering both blocks.
    dummy_timer(&b, 8_191_000);
    let peer = ["--digital-backend", "sv-cmd", "--digital-bin", "./wake"];
    let saved = equal_run(
        &b,
        "saved",
        &[&peer[..], &["--save-at", "8192ps", "--save-state", "image"]].concat(),
        &cold,
    );
    assert_eq!(metric(&saved, "ipc_exchanges="), "4");
    equal_run(
        &b,
        "restored",
        &[&peer[..], &["--restart", "image"]].concat(),
        &cold,
    );
}

#[test]
fn quiet_subtick_clock_coalesces_coincident_source_edges() {
    let b = Bench::new();
    b.put("dut.sv", "module dut(input sense); endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":10,"ports":{"a2d":[{"port":"sense","node":"vdd"}]}},"observe":{"probes":["out"]}}"#,
    );
    b.put(
        "dut.sp",
        "quiet clock\nVdd vdd 0 1\nVx out 0 pulse(0 1 0 1p 1p 8p 20p)\nR1 out 0 1k\n.tran 2p 3n",
    );
    b.recording(
        "dut.sp",
        "dut",
        "quiet",
        &[
            "--noise-fmax",
            "1t",
            "--noise-scale",
            "0",
            "--tick",
            "1ps",
            "--wave-grid",
            "adaptive",
        ],
    );
    let mut wave = b.wave("quiet.zwf");
    let times = column(&mut wave, "time_s");
    assert!(times.windows(2).all(|w| w[0] < w[1]));
    for k in 1..6000 {
        let edge = k as f64 * 0.5e-12;
        let i = times.partition_point(|t| *t < edge - 1e-23);
        assert!((times[i] - edge).abs() < 1e-23, "{edge:e}");
    }
}

#[test]
fn noise_scale_multiplies_each_sample_and_flicker_fails_even_at_zero_gain() {
    let b = Bench::new();
    b.put("dut.sv", "module dut(input sense); endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":100,"ports":{"a2d":[{"port":"sense","node":"vdd"}]}},"observe":{"probes":["out"]}}"#,
    );
    let deck = "white resistor\nVdd vdd 0 1\nR1 out 0 1k\n.tran 100p 8n\n.trannoise fmax=500meg";
    b.put("dut.sp", deck);
    let trace = |gain, mode| {
        success(run(&b, gain, &["--mode", mode, "--noise-scale", gain]));
        column(&mut b.wave(&format!("{gain}.zwf")), "v(out)")
    };
    let unit = trace("1", "event");
    assert!(unit.iter().any(|v| *v != 0.));
    assert_eq!(
        trace("2", "sampled"),
        unit.iter().map(|v| 2. * v).collect::<Vec<_>>()
    );
    assert!(trace("0", "event").iter().all(|v| *v == 0.));
    b.put(
        "dut.sp",
        &format!("{deck}\n.model jd D(is=1e-15 kf=1e-24)\nD1 out 0 jd"),
    );
    let out = run(&b, "colored", &["--noise-scale", "0"]);
    assert!(!out.status.success() && String::from_utf8_lossy(&out.stderr).contains("1/f"));
    assert!(!b.0.join("colored.zwf").exists());
}

#[test]
fn thermal_rc_variance_matches_kt_over_c() {
    let b = Bench::new();
    b.put("dut.sv", "module dut(input sense); endmodule");
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":1000,"ports":{"a2d":[{"port":"sense","node":"vdd"}]}},"observe":{"probes":["out"]}}"#,
    );
    b.put("dut.sp", "thermal RC\nVdd vdd 0 1\nR1 out 0 1k\nC1 out 0 1p\n.tran 100p 4.2u\n.trannoise fmax=5g seed=5461");
    success(run(&b, "rc", &["--threads", "1"]));
    let samples = column(&mut b.wave("rc.zwf"), "v(out)");
    let samples = &samples[105..]; // 4096 samples after burn-in.
    assert_eq!(samples.len(), 4096);
    let mean = samples.iter().sum::<f64>() / samples.len() as f64;
    let power = samples.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / samples.len() as f64;
    let kt_c = 1.380649e-23 * 300.15 / 1e-12;
    println!("RC variance {power:e} V^2, kT/C {kt_c:e} V^2");
    assert!((power / kt_c - 1.).abs() < 0.11);
}

#[test]
#[ignore = "requires third_party/osdi with SG13G2 PSP103 and ngspice-47"]
fn clocked_psp103_decisions_follow_input_referred_ngspice_noise() {
    use std::process::Command;
    let b = Bench::new();
    let bundle =
        zams_api::clean_canonicalize(&zams_cli::env_compat::osdi_dir(None).unwrap()).unwrap();
    let lib = bundle.join("osdi/psp103.osdi");
    let ng = bundle.join("bin/ngspice");
    assert!(success(Command::new(&ng).arg("--version").output().unwrap()).contains("ngspice-47"));
    let model = fs::read_to_string(bundle.join("decks/ihp_sg13g2_lv_flat.mod")).unwrap();
    b.put("models.inc", &model);
    let pair = "SG13G2 differential comparator
.include models.inc
Vdd vdd 0 1.2
Vcm minus 0 0.65
Vi plus minus dc @DV@ ac 1
Rclk clk 0 1g
Eb bias 0 clk 0 0.55
Nt tail bias 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u
Rl vdd l 4k
Rr vdd r 4k
Nl l plus tail 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u
Nr r minus tail 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u";
    // Enable the tail in the first cell. Clock the decision 7.5 ns into
    // the next cell, after the differential output has settled.
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1ps
module dut(output reg enable=0, input cmp);
    reg decision;
    initial forever begin
        #2500 enable = 1;
        #15000 decision <= cmp;
        $strobe("decision %b", decision);
        #2500 enable = 0;
    end
endmodule"#,
    );
    b.put("map.json", r#"{"schema_version":3,"structure":{"sample_ps":2500,"ports":{"d2a":[{"port":"enable","node":"clk","rhi":1,"rlo":1}],"a2d":[{"port":"cmp","node":"r","ref_node":"l","vdiff_low":-1e-12,"vdiff_high":1e-12}]}}}"#);
    let deck = |dv: f64| {
        format!(
            "{}\n.tran 1n 20.48u 0 1n\n.end",
            pair.replace("@DV@", &format!("{dv:.17e}"))
        )
    };
    b.put("dut.sp", &deck(0.));
    let args = [
        "--osdi",
        lib.to_str().unwrap(),
        "--noise-fmax",
        "50meg",
        "--noise-seed",
        "83",
        "--threads",
        "1",
    ];
    // Check the unmodified foundry card first, including zero amplitude.
    for gain in ["0", "1"] {
        let out = run(
            &b,
            "colored",
            &[&args[..], &["--noise-scale", gain]].concat(),
        );
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("1/f"),
            "{out:?}"
        );
        assert!(!b.0.join("colored.events").exists());
    }
    // Only disable the six PSP103 flicker coefficients. Both simulators
    // read this same resulting model, including all native white sources.
    const FLICKER: &[&str] = &[
        "nfalw",
        "nfblw",
        "nfclw",
        "nfaedgelw",
        "nfbedgelw",
        "nfcedgelw",
    ];
    let white = model
        .lines()
        .map(|line| {
            if !line.starts_with('+') {
                return line.to_owned();
            }
            line.split_whitespace()
                .map(|token| match token.split_once('=') {
                    Some((key, _)) if FLICKER.contains(&key) => format!("{key}=0"),
                    _ => token.to_owned(),
                })
                .collect::<Vec<_>>()
                .join(" ")
        })
        .collect::<Vec<_>>()
        .join("\n");
    b.put("models.inc", &white);
    b.put(
        "reference.sp",
        &format!(
            "{}
Vclk clk 0 1.2
.control
pre_osdi {}
noise v(r,l) Vi lin 2 1k 2k
setplot noise1
set numdgt=17
set wr_singlescale
wrdata spectrum onoise_spectrum inoise_spectrum
quit
.endc
.end",
            pair.replace("@DV@", "0"),
            lib.display()
        ),
    );
    let oracle = success(
        Command::new(ng)
            .current_dir(&b.0)
            .args(["-n", "-b", "reference.sp"])
            .output()
            .unwrap(),
    );
    let spectrum =
        fs::read_to_string(b.0.join("spectrum")).unwrap_or_else(|e| panic!("{e}: {oracle}"));
    let densities: Vec<f64> = spectrum
        .lines()
        .next()
        .unwrap()
        .split_whitespace()
        .map(|v| v.parse().unwrap())
        .collect();
    let fmax: f64 = 50e6;
    let sigma_in = densities[2] * fmax.sqrt();
    assert!(sigma_in > 0.);
    let mut output_power = 0.;
    for (i, (z, prob)) in [(-1., 0.158655254), (0., 0.5), (1., 0.841344746)]
        .into_iter()
        .enumerate()
    {
        b.put("dut.sp", &deck(z * sigma_in));
        let tag = format!("pair-{i}");
        let seed = (83 + i).to_string();
        let mut trial = args;
        trial[5] = &seed;
        let save = if i == 0 {
            &["--save-at", "2882500ps", "--save-state", "clock-image"][..]
        } else {
            &[]
        };
        let stdout = success(run(&b, &tag, &[&trial[..], save].concat()));
        if i == 0 {
            let warm = success(run(
                &b,
                "clock-restore",
                &[&trial[..], &["--restart", "clock-image"]].concat(),
            ));
            assert_eq!(
                metric(&warm, "committed_trajectory_hash="),
                metric(&stdout, "committed_trajectory_hash=")
            );
            dummy_timer(&b, 3_700_000);
            let wakes = success(run(
                &b,
                "clock-wakes",
                &[
                    &trial[..],
                    &["--digital-backend", "sv-cmd", "--digital-bin", "./wake"],
                ]
                .concat(),
            ));
            assert!(
                metric(&wakes, "ipc_exchanges=").parse::<usize>().unwrap()
                    > metric(&stdout, "ipc_exchanges=").parse::<usize>().unwrap()
            );
            assert_eq!(
                metric(&wakes, "committed_trajectory_hash="),
                metric(&stdout, "committed_trajectory_hash=")
            );
            for ext in ["events", "zwf"] {
                let expected = b.bytes(&format!("{tag}.{ext}"));
                for name in ["clock-wakes", "clock-restore"] {
                    assert!(
                        expected == b.bytes(&format!("{name}.{ext}")),
                        "{name}.{ext}"
                    );
                }
            }
        }
        let decisions: Vec<_> = stdout
            .lines()
            .filter_map(|s| s.strip_prefix("decision "))
            .collect();
        assert_eq!(decisions.len(), 1024);
        assert!(decisions.iter().all(|&s| matches!(s, "0" | "1")));
        let n = decisions.len() as f64;
        let observed = decisions.iter().filter(|&&s| s == "1").count() as f64 / n;
        println!("dV/sigma={z} P(high)={observed} Phi={prob}");
        assert!((observed - prob).abs() <= 4. * (prob * (1. - prob) / n).sqrt());
        let mut wave = b.wave(&format!("{tag}.zwf"));
        let right = column(&mut wave, "v(r)");
        let left = column(&mut wave, "v(l)");
        let settled: Vec<_> = right
            .iter()
            .zip(left)
            .skip(7)
            .step_by(8)
            .map(|(r, l)| r - l)
            .collect();
        assert_eq!(settled.len(), decisions.len());
        for (&v, bit) in settled.iter().zip(decisions) {
            assert_eq!(v > 0., bit == "1");
        }
        let mean = settled.iter().sum::<f64>() / n;
        output_power += settled.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / n;
    }
    let psd = output_power / (3. * fmax);
    let expected = densities[1].powi(2);
    println!("PSP103 output PSD {psd:e}, ngspice-47 .noise {expected:e} V^2/Hz");
    assert!((psd / expected - 1.).abs() < 0.06);
}
