use super::{success, Bench};
use std::{fs, os::unix::fs::PermissionsExt, path::Path, process::Output};

fn sar() -> Bench {
    let b = Bench::new();
    b.put("dut.sv", include_str!("sar.sv"));
    b.put("dut.sp", include_str!("sar.cir"));
    b.put("map.json", include_str!("map.json"));
    b
}

pub(super) fn run(b: &Bench, name: &str, args: &[&str]) -> Output {
    let wave = format!("{name}.zwf");
    let log = format!("{name}.events");
    let mut flags = vec!["--wave-out", &wave, "--event-log", &log];
    flags.extend_from_slice(args);
    b.cosim("dut.sp", &flags)
}

pub(super) fn parity(b: &Bench, name: &str, stdout: &str, expected: &str) {
    for key in [
        "ipc_exchanges=",
        "wasted_steps=",
        "committed_trajectory_hash=",
        "event_log_hash=",
    ] {
        let metric = expected.lines().find(|s| s.starts_with(key)).unwrap();
        assert!(
            stdout.lines().any(|s| s == metric),
            "{name}: {metric} vs {stdout}"
        );
    }
    for ext in ["zwf", "events"] {
        assert!(
            b.bytes(&format!("{name}.{ext}")) == b.bytes(&format!("cold.{ext}")),
            "{name}: {ext} differs from cold"
        );
    }
}

fn backends(b: &Bench) -> Vec<(&'static str, std::path::PathBuf)> {
    b.put(
        "peer",
        "#!/bin/sh\nset -eu\niverilog -g2012 -o \"$0.vvp\" \"$@\"\nexec vvp -n \"$0.vvp\"\n",
    );
    fs::set_permissions(b.0.join("peer"), fs::Permissions::from_mode(0o700)).unwrap();
    let mut backends = vec![("icarus", "iverilog".into()), ("sv-cmd", "./peer".into())];
    backends.extend(super::xezim::binary().map(|exe| ("xezim", exe)));
    backends
}

fn matrix(b: &Bench, target: &str, common: &[&str]) {
    let test = |name: &str, flags: &[&str]| success(run(b, name, &[common, flags].concat()));
    let cold = test("cold", &["--threads", "1"]);
    parity(b, "cold-20", &test("cold-20", &["--threads", "20"]), &cold);
    let backends = backends(b);
    for threads in ["1", "20"] {
        let state = format!("save-{threads}.ckpt");
        let saved = format!("save-{threads}");
        parity(
            b,
            &saved,
            &test(
                &saved,
                &[
                    "--threads",
                    threads,
                    "--save-at",
                    &format!("{}ps", target),
                    "--save-state",
                    &state,
                ],
            ),
            &cold,
        );
        let bytes = b.bytes(&state);
        assert!(bytes.starts_with(b"ZAMSCOSIMCKP5"));
        assert!(bytes.windows(10).any(|w| w == b"ZAMSBRCKP1"));
        for (backend, exe) in &backends {
            let dest = format!("{backend}-{threads}");
            let flags = [
                "--restart",
                &state,
                "--digital-backend",
                backend,
                "--digital-bin",
                exe.to_str().unwrap(),
                "--threads",
                threads,
            ];
            let peer_state = format!("{dest}.ckpt");
            let save = [
                "--save-at",
                &format!("{target}ps"),
                "--save-state",
                &peer_state,
            ];
            let saved = format!("{dest}-saved");
            parity(
                b,
                &saved,
                &test(&saved, &[&flags[2..], &save].concat()),
                &cold,
            );
            let mut flags = flags;
            flags[1] = &peer_state;
            parity(b, &dest, &test(&dest, &flags), &cold);
        }
    }
}

#[test]
fn held_drive_drains_observations_through_the_verified_cut() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "held drive\nVdd vdd 0 1\nR1 q x 1k\nC1 x 0 1p\n.tran 10p 10n\n.end\n",
    );
    b.put(
        "dut.sv",
        "`timescale 1ps/1fs\nmodule sar(output reg q); reg [3:0] n = 0;
         initial q = 0; always #1000 begin n = n + 1; q = ~q; end endmodule",
    );
    let common = ["--digital-backend", "icarus", "--probe", "v(x)"];
    let structure =
        r#""structure":{"settings":{"vdd":"vdd"},"ports":{"d2a":[{"port":"q","node":"q"}]}}"#;
    let save = |image, observe| {
        b.put(
            "map.json",
            &format!(r#"{{"schema_version":3,{structure}{observe}}}"#),
        );
        success(run(
            &b,
            "saved",
            &[&common[..], &["--save-at", "5000ps", "--save-state", image]].concat(),
        ));
    };
    let held = |backend: &str, image: &str, extra: &[&str]| {
        let result = b.cosim(
            "dut.sp",
            &[
                &["--digital-backend", backend, "--probe", "v(x)"][..],
                &["--restart", image, "--held-drive"],
                extra,
            ]
            .concat(),
        );
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(!stderr.contains("invalid or truncated reply"), "{stderr}");
        let out = success(result);
        out.lines()
            .find_map(|s| s.strip_prefix("v(x) = "))
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    save("plain.ckp", "");
    let expected = held("icarus", "plain.ckp", &["--no-wave"]);
    assert!((expected - 0.99378).abs() < 1e-5);
    save("obs.ckp", r#","observe":{"rtl":[{"name":"n","path":"n"}]}"#);
    assert_eq!(held("icarus", "obs.ckp", &["--no-wave"]), expected);
    let mut peers = vec![("icarus", "iverilog".into())];
    peers.extend(super::xezim::binary().map(|exe| ("xezim", exe)));
    if super::verilator::available() {
        peers.push(("verilator", "verilator".into()));
    }
    for (backend, exe) in peers {
        let path = format!("{backend}.observe");
        let extra = [
            "--digital-bin",
            exe.to_str().unwrap(),
            "--observe-out",
            &path,
        ];
        let image = format!("{backend}-obs.ckp");
        success(run(
            &b,
            &format!("{backend}-save"),
            &[
                "--digital-backend",
                backend,
                "--digital-bin",
                exe.to_str().unwrap(),
                "--save-at",
                "5000ps",
                "--save-state",
                &image,
            ],
        ));
        assert_eq!(held(backend, &image, &extra), expected);
        let log = String::from_utf8(b.bytes(&path)).unwrap();
        assert_eq!(log.lines().last(), Some("5000000\tn\t0101"));
    }
}

#[test]
fn sar_across_backends_and_worker_budgets() {
    matrix(&sar(), "19", &[]);
}

#[test]
#[ignore = "requires third_party/osdi with SG13G2 PSP103"]
fn sg13g2_psp103_across_backends_and_worker_budgets() {
    let b = Bench::new();
    let bundle =
        zams_api::clean_canonicalize(&zams_cli::env_compat::osdi_dir(None).unwrap()).unwrap();
    let devices = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/silicon_corpus/devices.inc");
    b.put(
        "dut.sp",
        &include_str!("psp103/sar.sp")
            .replace(
                "@MODELS@",
                bundle
                    .join("decks/ihp_sg13g2_lv_flat.mod")
                    .to_str()
                    .unwrap(),
            )
            .replace("@DEVICES@", devices.to_str().unwrap()),
    );
    b.put("dut.sv", include_str!("psp103/sar.sv"));
    b.put("map.json", include_str!("psp103/sar.json"));
    matrix(
        &b,
        "3200",
        &["--osdi", bundle.join("osdi/psp103.osdi").to_str().unwrap()],
    );
}

#[test]
fn sampled_adaptive_initial_and_terminal_cuts() {
    for (mode, grid, tick) in [
        ("sampled", "uniform", "21"),
        ("event", "adaptive", "20"),
        ("event", "uniform", "0"),
        ("event", "uniform", "48"),
    ] {
        let b = sar();
        let common = ["--mode", mode, "--wave-grid", grid];
        let cold = success(run(&b, "cold", &common));
        for (name, flags) in [
            (
                "save",
                &["--save-at", &format!("{}ps", tick), "--save-state", "image"][..],
            ),
            ("restore", &["--restart", "image"]),
        ] {
            let stdout = success(run(&b, name, &[&common[..], flags].concat()));
            parity(&b, name, &stdout, &cold);
        }
    }
}

#[test]
fn divergences_fail_closed_and_suffix_can_branch() {
    let b = sar();
    success(run(
        &b,
        "save",
        &["--save-at", "20ps", "--save-state", "image"],
    ));
    let reject = |flags: &[&str]| {
        let out = run(&b, "rejected", flags);
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("COSIM-RESTORE-DIVERGED"),
            "{out:?}"
        );
        for ext in ["zwf", "events"] {
            assert!(!b.0.join(format!("rejected.{ext}")).exists());
        }
    };
    let mut image = b.bytes("image");
    let n = image.len();
    image[n - 65] ^= 1; // final wire byte, just before the SHA-256
    fs::write(b.0.join("corrupt"), image).unwrap();
    reject(&["--restart", "corrupt"]);
    reject(&["--restart", "image", "--mode", "sampled"]);
    reject(&["--restart", "image", "--max-step", "0.2p"]);
    reject(&["--restart", "image", "--errpreset", "conservative"]);
    let sv = include_str!("sar.sv");
    // One changed bit in the cut DRIVE, with otherwise identical legal frames.
    b.put("dut.sv", &sv.replace("2'b10", "2'b11"));
    for (backend, exe) in backends(&b) {
        reject(&[
            "--restart",
            "image",
            "--digital-backend",
            backend,
            "--digital-bin",
            exe.to_str().unwrap(),
        ]);
    }
    for change in [
        sv.replace("#10;", "#9;"),
        sv.replace("trial = 0;", "trial = 0; #1 $finish;"),
    ] {
        b.put("dut.sv", &change);
        reject(&["--restart", "image"]);
    }
    b.put(
        "dut.sv",
        &sv.replace("#10 trial[0] = cmp;", "#10 trial[0] = ~cmp;"),
    );
    // A changed suffix is a different project even if the prefix agrees.
    reject(&["--restart", "image"]);
    success(run(
        &b,
        "new",
        &["--save-at", "20ps", "--save-state", "new-image"],
    ));
    let branch = success(run(&b, "branch", &["--restart", "new-image"]));
    let cold = success(run(&b, "cold", &[]));
    parity(&b, "branch", &branch, &cold);
    assert_ne!(b.bytes("branch.events"), b.bytes("save.events"));
}

#[test]
fn split_pins_and_rnm_wire_words_at_a_preempting_cut() {
    let b = super::rnm::mixed_fixture();
    fs::rename(b.0.join("mixed.sp"), b.0.join("dut.sp")).unwrap();
    let cold = success(run(&b, "cold", &[]));
    let saved = run(&b, "saved", &["--save-at", "4ps", "--save-state", "image"]);
    assert!(String::from_utf8_lossy(&saved.stderr).contains("checkpoint at 5 ps"));
    parity(&b, "saved", &success(saved), &cold);
    parity(
        &b,
        "restored",
        &success(run(&b, "restored", &["--restart", "image"])),
        &cold,
    );
    let sv = String::from_utf8(b.bytes("dut.sv")).unwrap();
    // Change just the sign of zero on a Norton word. Both map to zero conductance.
    b.put(
        "dut.sv",
        &sv.replace(
            "$realtobits(active ? 0.25 : 0.0)",
            "active ? $realtobits(0.25) : 64'h8000000000000000",
        ),
    );
    let out = run(&b, "bad", &["--restart", "image"]);
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("COSIM-RESTORE-DIVERGED"));
}

#[test]
fn restores_complete_and_partial_wave_blocks() {
    let b = sar();
    b.put(
        "dut.sp",
        &include_str!("sar.cir").replace("0.1p 48p", "5p 8400p"),
    );
    b.put(
        "dut.sv",
        &include_str!("sar.sv").replace("#2 $display", "#8200 trial = 0; #2 $display"),
    );
    let cold = success(run(&b, "cold", &["--wave-grid", "uniform"]));
    let saved = success(run(
        &b,
        "saved",
        &[
            "--wave-grid",
            "uniform",
            "--save-at",
            "8239ps",
            "--save-state",
            "image",
        ],
    ));
    parity(&b, "saved", &saved, &cold);
    let restored = success(run(
        &b,
        "restored",
        &["--wave-grid", "uniform", "--restart", "image"],
    ));
    parity(&b, "restored", &restored, &cold);
}

#[test]
fn recheckpoint_a_verified_prefix_on_another_backend() {
    let b = sar();
    let cold = success(run(&b, "cold", &[]));
    success(run(
        &b,
        "first",
        &["--save-at", "10ps", "--save-state", "first.ckpt"],
    ));
    for (backend, exe) in backends(&b) {
        let state = format!("{backend}.ckpt");
        let flags = [
            "--restart",
            "first.ckpt",
            "--save-at",
            "30ps",
            "--save-state",
            &state,
            "--digital-backend",
            backend,
            "--digital-bin",
            exe.to_str().unwrap(),
        ];
        let first = format!("first-{backend}.ckpt");
        let save = ["--save-at", "10ps", "--save-state", &first];
        success(run(
            &b,
            &format!("saved-{backend}"),
            &[&flags[6..], &save].concat(),
        ));
        let mut flags = flags;
        flags[1] = &first;
        parity(&b, backend, &success(run(&b, backend, &flags)), &cold);
        let name = format!("from-{backend}");
        parity(
            &b,
            &name,
            &success(run(
                &b,
                &name,
                &[&flags[6..], &["--restart", &state]].concat(),
            )),
            &cold,
        );
    }
}

#[test]
fn exact_wire_spelling_order_and_line_endings() {
    let b = sar();
    backends(&b);
    success(run(
        &b,
        "save",
        &[
            "--digital-backend",
            "sv-cmd",
            "--digital-bin",
            "./peer",
            "--save-at",
            "20ps",
            "--save-state",
            "image",
        ],
    ));
    for frame in [
        "ZAMS_COSIM 00\n",
        "ZAMS_COSIM 0\r\n",
        "ZAMS_COSIM 0 000\n",
        "ZAMS_CNSIM 0\n",
    ] {
        b.put(
            "peer",
            &format!("#!/bin/sh\nprintf '%s' '{frame}'\nread -r senses\n"),
        );
        fs::set_permissions(b.0.join("peer"), fs::Permissions::from_mode(0o700)).unwrap();
        let result = run(
            &b,
            "rejected",
            &[
                "--digital-backend",
                "sv-cmd",
                "--digital-bin",
                "./peer",
                "--restart",
                "image",
            ],
        );
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains("COSIM-RESTORE-DIVERGED"));
        assert!(!b.0.join("rejected.zwf").exists());
        assert!(!b.0.join("rejected.events").exists());
    }
}

#[test]
fn sub_ps_deadline_and_crossing_cuts_resume_with_the_same_budget() {
    for (step, sense, stop, cut) in [
        ("9.375f", "0", "16p", "2"),
        ("90f", "PWL(0 0 6.5p 1)", "64p", "4"),
    ] {
        let b = Bench::new();
        b.put(
            "dut.sp",
            &format!(
                "Quiet continuation\nVdd vdd 0 1\nVin in 0 {sense}\n.tran {step} {stop}\n.end"
            ),
        );
        b.put(
            "map.json",
            r#"{"schema_version":3,"structure":{"settings":{"high_ratio":0.51},"ports":{"a2d":[{"port":"sense","node":"in"}]}}}"#,
        );
        b.put("dut.sv", "module sar(input sense); endmodule");
        let common = ["--wave-grid", "adaptive"];
        let cold = success(run(&b, "cold", &common));
        let saved = run(
            &b,
            "save",
            &[
                &common[..],
                &["--save-at", &format!("{}ps", cut), "--save-state", "image"],
            ]
            .concat(),
        );
        assert!(
            String::from_utf8_lossy(&saved.stderr).contains(&format!("checkpoint at {cut} ps")),
            "{saved:?}"
        );
        parity(&b, "save", &success(saved), &cold);
        if cut == "4" {
            let edges = super::edges(&b.bytes("cold.events"), "sense");
            assert!(edges
                .iter()
                .any(|&(at, level)| at > 3. && at < 4. && level == 1));
        }
        let restored = success(run(
            &b,
            "restore",
            &[&common[..], &["--restart", "image"]].concat(),
        ));
        parity(&b, "restore", &restored, &cold);
    }
}

// Replace one section and re-sign the envelope so restore exercises semantic
// checks on otherwise well-framed, checksum-valid test images.
fn section_range(image: &[u8], section: usize) -> std::ops::Range<usize> {
    let mut offset = b"ZAMSCOSIMCKP5".len() + 64;
    for i in 0..=section {
        let size = u64::from_le_bytes(image[offset..offset + 8].try_into().unwrap()) as usize;
        let start = offset + 8;
        offset = start + size;
        if i == section {
            return start..offset;
        }
    }
    unreachable!()
}

fn reject_section(b: &Bench, image: &[u8], section: usize, data: &[u8], mode: &str, why: &str) {
    use std::io::Write;
    let range = section_range(image, section);
    let path = b.0.join("edited");
    let mut out = fs::File::create(&path).unwrap();
    out.write_all(&image[..range.start - 8]).unwrap();
    out.write_all(&(data.len() as u64).to_le_bytes()).unwrap();
    out.write_all(data).unwrap();
    out.write_all(&image[range.end..image.len() - 64]).unwrap();
    let sum = super::success(
        std::process::Command::new("sha256sum")
            .arg(&path)
            .output()
            .unwrap(),
    );
    out.write_all(&sum.as_bytes()[..64]).unwrap();
    drop(out);
    let result = run(b, "rejected", &["--restart", "edited", "--mode", mode]);
    let err = String::from_utf8_lossy(&result.stderr);
    assert!(
        !result.status.success() && err.contains("COSIM-RESTORE-DIVERGED") && err.contains(why),
        "{err}"
    );
    assert!(!b.0.join("rejected.zwf").exists() && !b.0.join("rejected.events").exists());
}

#[test]
fn rejects_bridge_from_another_cut_even_at_stop() {
    for mode in ["event", "sampled"] {
        let b = sar();
        for (name, tick) in [("early", "10"), ("terminal", "48")] {
            success(run(
                &b,
                name,
                &[
                    "--mode",
                    mode,
                    "--save-at",
                    &format!("{}ps", tick),
                    "--save-state",
                    name,
                ],
            ));
        }
        let early = b.bytes("early");
        let wave_error = if mode == "event" {
            "wave time"
        } else {
            "wave prefix length"
        };
        for (section, why) in [(1, "bridge time"), (2, wave_error)] {
            reject_section(
                &b,
                &b.bytes("terminal"),
                section,
                &early[section_range(&early, section)],
                mode,
                why,
            );
        }
    }
}

#[test]
fn rejects_inconsistent_host_generation_pad_watch_and_real_latches() {
    let b = super::rnm::mixed_fixture();
    fs::rename(b.0.join("mixed.sp"), b.0.join("dut.sp")).unwrap();
    success(run(
        &b,
        "save",
        &["--save-at", "0ps", "--save-state", "image"],
    ));
    let image = b.bytes("image");
    let host = &image[section_range(&image, 0)];
    let reject = |host: &[u8], why| reject_section(&b, &image, 0, host, "event", why);
    let mut changed = host.to_vec();
    changed[17] ^= 1;
    reject(&changed, "generation");
    let mut changed = host.to_vec();
    changed[33] = if host[33] == b'0' { b'1' } else { b'0' };
    reject(&changed, "drive latch");
    // Four header words, two drive bits, one receiver bit.
    let pad = 1 + 4 * 8 + 3;
    assert_eq!(host[pad..pad + 9], [0; 9]);
    for (count, at, level) in [(32u64, 0u64, b'0'), (0, 1, b'0'), (0, 0, b'x')] {
        let mut changed = host.to_vec();
        changed[pad..pad + 8].copy_from_slice(&count.to_le_bytes());
        changed[pad + 8] = 1;
        changed.splice(
            pad + 9..pad + 9,
            at.to_le_bytes().into_iter().chain([level]),
        );
        reject(&changed, "pad watch");
    }
    let words = pad + 9;
    // Sense, g and j wire words, followed by the converted Norton pair.
    assert_eq!(host.len(), words + 5 * 8);
    for (index, value, why) in [
        (0, f64::NAN, "RNM word"),
        (1, f64::INFINITY, "RNM word"),
        (2, 1., "differs from final DRIVE"),
        (3, 1., "differs from final DRIVE"),
        (3, -1., "Norton"),
        (3, f64::INFINITY, "Norton"),
        (4, f64::NEG_INFINITY, "Norton"),
    ] {
        let mut changed = host.to_vec();
        let start = words + 8 * index;
        changed[start..start + 8].copy_from_slice(&value.to_le_bytes());
        reject(&changed, why);
    }
}

#[test]
fn rejects_oversize_image_before_reading_the_contents() {
    let b = sar();
    fs::File::create(b.0.join("large"))
        .unwrap()
        .set_len((1 << 30) + 1)
        .unwrap();
    let out = run(&b, "reject", &["--restart", "large"]);
    assert!(
        !out.status.success() && String::from_utf8_lossy(&out.stderr).contains("exceeds 1 GiB"),
        "{out:?}"
    );
}

#[test]
fn active_controller_profile_and_private_cuts_match_the_legacy_peer() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "Controller pad\nVdd vdd 0 1\nRpad pad 0 10\n.tran 1p 2048p\n.end",
    );
    b.put("dut.sv", include_str!("../../benches/active_controller.sv"));
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"a2d":[{"port":"enable","node":"vdd"}],
        "d2a":[{"port":"drive","node":"pad"}]}}}"#,
    );
    // Suppress the generated peer's capability advertisement to exercise
    // the original numeric wire protocol and checkpoint encoding.
    b.put("legacy", "#!/bin/sh\nset -eu\nsed '/ZAMS_COSIM_RENEW_V4/d' \"$4\" > legacy.sv\niverilog -g2012 -s \"$2\" -o legacy.vvp \"$3\" legacy.sv\nexec vvp -n legacy.vvp\n");
    fs::set_permissions(b.0.join("legacy"), fs::Permissions::from_mode(0o700)).unwrap();
    for grid in ["adaptive", "uniform"] {
        let execute = |tag: &str, extra: &[&str]| {
            let name = format!("{grid}-{tag}");
            let wave = format!("{name}.zwf");
            let events = format!("{name}.events");
            let mut args = vec![
                "--profile",
                "--wave-out",
                &wave,
                "--event-log",
                &events,
                "--wave-grid",
                grid,
            ];
            args.extend_from_slice(extra);
            b.cosim_top("dut.sp", "active_controller", &args)
        };
        let old = format!("{grid}.old");
        let image = format!("{grid}.ckpt");
        let legacy = execute(
            "legacy",
            &[
                "--digital-backend",
                "sv-cmd",
                "--digital-bin",
                "./legacy",
                "--save-at",
                "20ps",
                "--save-state",
                &old,
            ],
        );
        let saved = execute("save", &["--save-at", "20ps", "--save-state", &image]);
        assert_eq!(saved.stderr, legacy.stderr, "checkpoint cut changed");
        let baseline = success(legacy);
        let profile = success(saved);
        println!("{grid}\n{profile}");
        super::profile_ms(&profile);
        let metric = |output: &str, key: &str| -> u64 {
            output
                .lines()
                .find_map(|s| s.strip_prefix(key))
                .unwrap()
                .parse()
                .unwrap()
        };
        assert!(
            metric(&profile, "private_renewals=") > 0 && metric(&profile, "exchanges_digital=") > 2
        );
        assert!(metric(&profile, "wasted_steps=") < metric(&baseline, "wasted_steps="));
        assert_eq!(
            metric(&profile, "ipc_exchanges="),
            metric(&baseline, "ipc_exchanges=")
        );
        success(execute("restore", &["--restart", &image]));
        success(execute(
            "old-restore",
            &[
                "--restart",
                &old,
                "--digital-backend",
                "sv-cmd",
                "--digital-bin",
                "./legacy",
            ],
        ));
        for tag in ["save", "restore", "old-restore"] {
            for ext in ["events", "zwf"] {
                assert!(
                    b.bytes(&format!("{grid}-legacy.{ext}"))
                        == b.bytes(&format!("{grid}-{tag}.{ext}")),
                    "{grid} {tag} {ext}"
                );
            }
        }
    }
}

#[test]
fn i2c_restore_during_clock_stretch_preserves_arbitration_and_bus_state() {
    let b = Bench::new();
    b.put("dut.sv", include_str!("i2c.sv"));
    b.put("dut.sp", include_str!("i2c.sp"));
    b.put("map.json", include_str!("i2c.json"));
    let probes = concat!(
        "v(sda),v(scl),d(a_sda),d(a_scl),d(b_sda),d(b_scl),",
        "d(ad),d(ad_en),d(ac),d(ac_en),d(bd),d(bd_en_n),d(bc),d(bc_en)"
    );
    let common = ["--digital-backend", "icarus", "--probe", probes];
    let execute = |name, flags: &[&str]| success(run(&b, name, &[&common[..], flags].concat()));
    let cold = execute("cold", &[]);
    assert!(cold.contains("SCL stretched") && cold.contains("A lost arbitration"));

    // A checks SCL at 52 ps. B holds both lines low until it releases
    // SCL at 70 ps. Check the actual sealed exchange falls in that window.
    let saved = execute("saved", &["--save-at", "52ps", "--save-state", "bus.ckpt"]);
    let cut: u64 = saved
        .lines()
        .find_map(|s| s.strip_prefix("branch.t_actual="))
        .unwrap()
        .parse()
        .unwrap();
    assert!((52..70).contains(&cut), "checkpoint at {cut} ps");
    let restored = execute("restored", &["--restart", "bus.ckpt"]);
    for (name, report) in [("saved", saved), ("restored", restored)] {
        assert!(report.contains("A lost arbitration"), "{name}: {report}");
        parity(&b, name, &report, &cold);
        for probe in probes.split(',') {
            let value = |text| super::boundary::scalar(text, probe).to_bits();
            assert_eq!(value(&report), value(&cold), "{name}: {probe}");
        }
    }
}

#[test]
fn mid_norton_ramp_restore_preserves_every_sample_and_crossing() {
    let b = Bench::new();
    b.put(
        "dut.sp",
        "slewing pad\nVdd vdd 0 1\nRload pad 0 100\nRmark mark 0 100\n.tran 0.25p 25p",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{
        "d2a":[{"port":"mark","node":"mark"}],
        "io_real":[{"node":"pad","g_out":"g","j_out":"j","v_in":"v",
                    "dc_g":0,"dc_j":0,"tr_ps":12,"levels":[0.4]}]
    }}}"#,
    );
    b.put(
        "dut.sv",
        r#"`timescale 1ps/1fs
module sar(input [63:0] v, output [63:0] g,j, output reg mark=0);
    reg drive=0;
    initial begin #2 drive=1; #7 drive=0; end
    initial #6 mark=1;
    assign g=$realtobits(drive ? 0.02 : 0.0);
    assign j=$realtobits(drive ? 0.03 : 0.0);
endmodule"#,
    );
    let mut peers = vec![("icarus", std::path::PathBuf::from("iverilog"))];
    peers.extend(super::xezim::binary().map(|bin| ("xezim", bin)));
    let common = ["--wave-grid", "uniform"];
    let cold = success(run(&b, "cold", &common));
    let pad = super::column(&mut b.wave("cold.zwf"), "v(pad)");
    assert!((pad[6] - 0.6).abs() < 1e-10 && pad[9] > pad[6] && pad[21].abs() < 1e-10);
    let log = String::from_utf8(b.bytes("cold.events")).unwrap();
    assert_eq!(
        log.lines()
            .filter(|l| l.contains("\ta2d_real\tv\t"))
            .count(),
        3
    );
    for threads in ["1", "20"] {
        for (writer, exe) in &peers {
            let image = format!("{writer}-{threads}.ckpt");
            let flags = [
                "--threads",
                threads,
                "--digital-backend",
                writer,
                "--digital-bin",
                exe.to_str().unwrap(),
                "--save-at",
                "6ps",
                "--save-state",
                &image,
            ];
            let tag = format!("save-{writer}-{threads}");
            let saved = run(&b, &tag, &[&common[..], &flags].concat());
            assert!(
                String::from_utf8_lossy(&saved.stderr)
                    .lines()
                    .any(|l| l == "saved cosim checkpoint at 6 ps"),
                "{saved:?}"
            );
            parity(&b, &tag, &success(saved), &cold);
            assert!(b.bytes(&image).starts_with(b"ZAMSCOSIMCKP5"));
            let (reader, bin) = (writer, exe);
            let flags = [
                "--threads",
                threads,
                "--digital-backend",
                reader,
                "--digital-bin",
                bin.to_str().unwrap(),
                "--restart",
                &image,
            ];
            let tag = format!("restore-{writer}-{threads}");
            parity(
                &b,
                &tag,
                &success(run(&b, &tag, &[&common[..], &flags].concat())),
                &cold,
            );
        }
    }
}

#[test]
fn fst_is_byte_identical_cold_saved_restored_and_offline() {
    let b = sar();
    for (name, args) in [
        ("cold", &["--vcd-out", "a.vcd"][..]),
        ("saved", &["--save-at", "19ps", "--save-state", "image"]),
        ("restored", &["--restart", "image"]),
    ] {
        let dest = format!("{name}.fst");
        success(run(&b, name, &[args, &["--fst-out", &dest]].concat()));
        assert_eq!(b.bytes(&dest), b.bytes("cold.fst"));
    }
    let export = ["wave", "export", "restored.zwf", "--format", "fst"];
    let files = ["--events", "restored.events", "--out", "offline.fst"];
    success(b.run(&[&export[..], &files].concat()));
    assert_eq!(b.bytes("offline.fst"), b.bytes("cold.fst"));
    assert!(b.bytes("a.vcd").starts_with(b"$timescale"));
    success(run(
        &b,
        "cold",
        &["--fst-out", "cold.fst", "--vcd-out", "a.vcd"],
    ));
    assert_eq!(b.bytes("cold.fst"), b.bytes("offline.fst"));
    for path in ["bad.events", "bad.zwf", "bad.vcd", "bad.ckpt"] {
        let traces = ["--fst-out", path, "--vcd-out", "bad.vcd"];
        let out = run(
            &b,
            "bad",
            &[
                &traces[..],
                &["--save-at", "19ps", "--save-state", "bad.ckpt"],
            ]
            .concat(),
        );
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("conflicting"),
            "{out:?}"
        );
        assert!(!b.0.join("bad.zwf").exists());
    }
}
