//! Live compact-model regressions. Compare the entire numerical output,
//! including every transient sample, across solver worker budgets.
#[path = "../support/oracle.rs"]
mod oracle;
#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{fs, path::Path, process::Command};

fn run(root: &Path, models: &[&str], deck: &str, args: &[&str]) -> String {
    let dir = test_dir::create("osdi-transient");
    let libs = models
        .iter()
        .map(|m| {
            root.join("osdi")
                .join(format!("{m}.osdi"))
                .display()
                .to_string()
        })
        .collect::<Vec<_>>()
        .join(",");
    fs::write(
        dir.join("input.sp"),
        deck.replace("$MODELS", root.join("ihp_sg13g2/models").to_str().unwrap()),
    )
    .unwrap();
    let solve = |threads: &str| {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(args)
            .args([
                "--netlist",
                "input.sp",
                "--osdi",
                &libs,
                "--threads",
                threads,
            ])
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{args:?} at {threads} threads: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8(output.stdout).unwrap()
    };
    let serial = solve("1");
    for threads in ["4", "8"] {
        assert_eq!(serial, solve(threads));
    }
    fs::remove_dir_all(dir).unwrap();
    serial
}

fn last_value(csv: &str) -> f64 {
    csv.lines()
        .last()
        .unwrap()
        .split(',')
        .nth(1)
        .unwrap()
        .parse()
        .unwrap()
}

#[test]
fn nqs_rf_flicker_tracks_small_signal_noise() {
    let Some(root) = oracle::osdi_dir() else {
        return;
    };
    let deck = "RF common source
.lib $MODELS/cornerMOSlv.lib mos_tt
Vdd vdd 0 1.2
Rd vdd out 1k
Cl out 0 20f
Vg in 0 dc 0.55 ac 1 sin(0.55 20m 1g)
Rg in g 200
X1 out g 0 0 sg13_lv_nmos w=20u l=0.13u ng=10 rfmode=1
.tran 5p 1n
.noise v(out) Vg dec 1 1k 1meg
.end";
    let analyze = |args: &[&str]| run(&root, &["psp103", "psp103_nqs"], deck, args);
    let dc = last_value(&analyze(&["noise"]));
    assert!((dc / 4.306e-16 - 1.).abs() < 0.001);
    for args in [
        &[
            "pss",
            "--pnoise",
            "--period",
            "1n",
            "--frequency",
            "1meg",
            "--probe",
            "v(out)",
            "--flicker",
        ][..],
        &[
            "hb",
            "--pnoise",
            "--fund",
            "1g",
            "--harmonics",
            "5",
            "--frequency",
            "1meg",
            "--probe",
            "v(out)",
            "--flicker",
        ],
    ] {
        let psd = last_value(&analyze(args));
        assert!((psd / dc - 1.).abs() < 0.01, "{psd} vs {dc}");
    }
    let sampled = analyze(&[
        "noise",
        "--sample-phase",
        "1n",
        "--probe",
        "v(out)",
        "--flicker",
    ]);
    assert!(sampled.contains("\"variance\":"));
    assert!(last_value(&analyze(&[
        "sim",
        "--noise-fmax",
        "20g",
        "--noise-flicker",
        "--probe",
        "v(out)"
    ]))
    .is_finite());
}

#[test]
fn parallel_followers_sample_like_one_doubled_device() {
    let Some(root) = oracle::osdi_dir() else {
        return;
    };
    let sample = |devices: &str| {
        let deck = format!(
            "Loaded stage
.lib $MODELS/cornerMOSlv.lib mos_tt
Vdd vdd 0 1.2
Cl o 0 200f
{devices}
.tran 20p 20n
.end"
        );
        last_value(&run(
            &root,
            &["psp103"],
            &deck,
            &[
                "pss",
                "--pnoise",
                "--period",
                "10n",
                "--frequency",
                "1meg",
                "--probe",
                "v(o)",
                "--readout",
                "sampled",
            ],
        ))
    };
    let follower = "Vin g 0 sin(0.9 0.05 100meg)
Rs o 0 10k
X1 vdd g o 0 sg13_lv_nmos w=2u l=0.3u";
    let doubled = sample(&format!("{follower} m=2"));
    let parallel = sample(&format!(
        "{follower}\nX2 vdd g o 0 sg13_lv_nmos w=2u l=0.3u"
    ));
    assert!((doubled / 3.22e-16 - 1.).abs() < 0.01);
    assert!((parallel / doubled - 1.).abs() < 1e-6);
    let biased = sample(
        "Vin g 0 sin(0.9 0.05 100meg)
Vb b 0 0.5
X1 vdd g o 0 sg13_lv_nmos w=2u l=0.3u
X2 o b 0 0 sg13_lv_nmos w=2u l=0.3u",
    );
    assert!(biased.is_finite() && biased > 0.);
    let inv = sample(
        "Vin g 0 sin(0.55 0.05 100meg)
X1 o g 0 0 sg13_lv_nmos w=2u l=0.3u
X2 o g vdd vdd sg13_lv_pmos w=5u l=0.3u",
    );
    assert!(inv.is_finite() && inv > 0.);
}

#[test]
fn inverter_with_source_resistance_has_compact_geometry_gradients() {
    let Some(root) = oracle::osdi_dir() else {
        return;
    };
    for (card, diffusion, levels, name, expected) in [
        ("rsh=8", "nrs=.1", "0 1.8", "mn.w", -497410.62),
        ("rdsmod=1", "", "1.8 0", "mp.w", 236297.75),
        ("tnoimod=1", "", "0 1.8", "mn.w", -498477.41),
    ] {
        let deck = format!(
            "BSIM4 inverter
.model n nmos level=54 vth0=.45 toxe=4e-9 {card}
.model p pmos level=54 vth0=-.45 toxe=4e-9 {card}
vdd dd 0 1.8
vin in 0 pulse({levels} 100p 50p 50p 1n 2n)
mn out in 0 0 n w=2u l=0.18u {diffusion}
mp out in dd dd p w=4u l=0.18u {diffusion}
cl out 0 50f
.tran 2p 200p
.end"
        );
        let csv = run(
            &root,
            &["bsim4_ecl"],
            &deck,
            &["sens", "--compact", "osdi", "--probe", "v(out)"],
        );
        let gradient = |param: &str| {
            csv.lines()
                .find(|line| line.starts_with(&format!("\"{param}\",")))
                .unwrap()
                .split(',')
                .nth(2)
                .unwrap()
                .parse::<f64>()
                .unwrap()
        };
        assert!((gradient(name) / expected - 1.).abs() < 1e-4);
        if card == "rsh=8" {
            assert!((gradient("mn.l") / 3383720.82 - 1.).abs() < 1e-4);
        }
    }
}

#[test]
fn vbic_pair_conserves_bias_at_a_step_and_starts_clocked_noise() {
    let Some(root) = oracle::osdi_dir() else {
        return;
    };
    // VBIC is an optional addition to the base OpenVAF bundle.
    if !root.join("osdi/vbic_1p3.osdi").is_file() {
        return;
    }
    let pair = "SG13G2 pair
.lib $MODELS/cornerHBT.lib hbt_typ
Vcc vcc 0 1.5
V1 bp 0 1
V2 bn 0 1
Rp bp b1 50
Rn bn b2 50
X1 o1 b1 t 0 npn13G2 Nx=2 selft=0
X2 out b2 t 0 npn13G2 Nx=2 selft=0
It t 0 2m
R1 vcc o1 200
R2 vcc out 200
.tran 20p 5n";
    let step = format!("{pair}\nVu u 0 PWL(0 0 1n 0 1n 1)\nRu u 0 1k\n.end");
    let csv = run(&root, &["vbic_1p3"], &step, &["sim", "--probe", "v(out)"]);
    assert!(csv.lines().count() > 250);
    for row in csv.lines().skip(1) {
        assert!((last_value(row) - 1.30026341).abs() < 1e-7);
    }
    let noisy = run(
        &root,
        &["vbic_1p3"],
        &format!("{pair}\n.end"),
        &[
            "sim",
            "--probe",
            "v(out)",
            "--noise-flicker",
            "--noise-fmax",
            "5g",
        ],
    );
    assert!((last_value(&noisy) - 1.30026341).abs() < 0.01);
    assert_ne!(last_value(&noisy), last_value(&csv));
}

#[test]
fn disabled_gate_noise_drives_a_loaded_stage_at_both_biases() {
    let Some(root) = oracle::osdi_dir() else {
        return;
    };
    for (bias, expected) in [("0", 1.2), ("0.7", 0.115)] {
        let deck = format!(
            "PSP103 common source
Vdd vdd 0 1.2
Rd vdd out 10k
Vg g 0 dc {bias} ac 1
M1 out g 0 0 nn w=1u l=0.13u
.model nn nmos level=103.6 swgeo=1 swign=0
C1 out 0 10f
.tran 50p 10n
.trannoise fmax=20g seed=1 flicker=yes
.end"
        );
        let csv = run(&root, &["psp103"], &deck, &["sim", "--probe", "v(out)"]);
        let samples: Vec<_> = csv.lines().skip(1).map(last_value).collect();
        assert!(samples.len() >= 200);
        assert!(samples.iter().all(|v| (v - expected).abs() < 0.01));
        assert!(samples.windows(2).any(|w| w[0] != w[1]));
    }
}
