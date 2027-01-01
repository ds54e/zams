//! Independent archive, ngspice-47, batch launcher and NumPy consumers.
#![forbid(unsafe_code)]
#[allow(dead_code)]
#[path = "../support/cold_cli.rs"]
mod cold_cli;
#[allow(dead_code)]
#[path = "../support/engine_bundle.rs"]
mod engine_bundle;
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

use cold_cli::Bench;
use std::{fs, process::Command};
use zams_cli::pdk_install::{sha256_file, OsdiBundleManifest};

fn archive(b: &Bench, manifest: &str) -> String {
    let dir = b.0.join("payload");
    fs::write(dir.join("manifest.json"), manifest).unwrap();
    let tar = b.0.join("kit.tar.gz");
    assert!(Command::new("tar")
        .current_dir(dir)
        .arg("-czf")
        .arg(&tar)
        .arg(".")
        .status()
        .unwrap()
        .success());
    sha256_file(&tar).unwrap()
}

#[test]
fn named_install_rejects_bad_options_before_discovery() {
    let b = Bench::new();
    for flags in [
        &["--bogus"][..],
        &["--dest"],
        &["--dest", "--offline"],
        &["--dest", "-x"],
        &["--from-archive", "-x"],
        &["--dest", "other", "--offline"],
        &["--dest", "other", "--bogus"],
        &["--from", ".", "--dest", "other"],
        &["--dest", "other", "--dest", "again"],
        &["unexpected"],
    ] {
        let args = [&["pdk", "install", "gf180mcu"][..], flags].concat();
        let out = b.run(&args, false);
        assert_eq!(out.status.code(), Some(2), "{args:?} {out:?}");
        assert!(out.stdout.is_empty());
    }
    assert!(!b.0.join("other").exists());
}

#[test]
fn sg13g2_card_engines_require_psp_and_allow_optional_vbic() {
    let manifest = |engines: &str| {
        format!(
            r#"{{"schema":"zams.osdi-bundle/2","target":"any","kit":"sg13g2","engines":[{engines}],"entries":[{{"path":"cornerMOSlv.lib","sha256":"{}"}}]}}"#,
            "0".repeat(64)
        )
    };
    for engines in [r#""psp103""#, r#""psp103","vbic_1p3""#] {
        OsdiBundleManifest::parse(&manifest(engines)).unwrap();
    }
    for engines in [
        r#""vbic_1p3""#,
        r#""psp103","bsim4_ecl""#,
        r#""psp103","psp103""#,
    ] {
        assert!(OsdiBundleManifest::parse(&manifest(engines)).is_err());
    }
}

#[test]
fn fallback_and_portable_cards_are_separate_generations() {
    let b = Bench::new();
    let root = b.0.join("payload");
    fs::create_dir(&root).unwrap();
    engine_bundle::populate(&root);
    for name in ["psp103", "bsim3v3"] {
        fs::remove_file(root.join(format!("{name}.osdi"))).unwrap();
    }
    let file = root.join("bsim4_ecl.osdi");
    let hash = sha256_file(&file).unwrap();
    let manifest = format!(
        r#"{{"schema":"zams.osdi-bundle/2","target":"{}","engines":["bsim4_ecl"],"entries":[{{"name":"bsim4_ecl.osdi","sha256":"{hash}","osdi_minor":3,"noise_typed":false,"noise_laws":[]}}]}}"#,
        engine_bundle::host()
    );
    for platform in ["windows-x86_64", "macos-aarch64"] {
        OsdiBundleManifest::parse(&manifest.replace(&engine_bundle::host(), platform)).unwrap();
    }
    for bad in [
        manifest.replace("bsim4_ecl.osdi", "psp103.osdi"),
        manifest.replace("3,\"noise_typed\":false", "3"),
        manifest.replace(&engine_bundle::host(), "any"),
    ] {
        assert!(OsdiBundleManifest::parse(&bad).is_err());
    }
    let engine = archive(&b, &manifest);
    let path = std::env::join_paths(
        std::iter::once(b.0.clone())
            .chain(std::env::split_paths(&std::env::var_os("PATH").unwrap())),
    )
    .unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        for tool in ["python", "python3", "cc", "openvaf", "openvaf-r"] {
            let file = b.0.join(tool);
            fs::write(&file, "#!/bin/sh\ntouch sentinel\nexit 1\n").unwrap();
            fs::set_permissions(file, fs::Permissions::from_mode(0o755)).unwrap();
        }
    }
    let run = |args: &[&str]| {
        let out = b.command(args).env("PATH", &path).output().unwrap();
        assert!(out.status.success(), "{args:?} {out:?}");
        String::from_utf8(out.stdout).unwrap()
    };
    let installed = run(&[
        "pdk",
        "install",
        "--from-archive",
        "kit.tar.gz",
        "--sha256",
        &engine,
    ]);
    run(&[
        "pdk",
        "install",
        "--from-archive",
        "kit.tar.gz",
        "--sha256",
        &engine,
        "--dest",
        "custom",
    ]);
    for args in [
        &["pdk", "install", "sky130"][..],
        &["pdk", "install", "sky130", "--dest", "custom"],
    ] {
        let missing = b.run(args, false);
        assert_eq!(missing.status.code(), Some(3), "{missing:?}");
        assert!(missing.stdout.is_empty());
    }
    assert!(!b.0.join("cache/zams/osdi/pdk/sky130").exists());
    let missing = b.run(&["pdk", "install", "sg13g2", "--json"], false);
    assert_eq!(missing.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&missing.stdout).contains("MODEL_UNAVAILABLE"));
    fs::remove_file(file).unwrap();
    fs::create_dir_all(root.join("models/r+c")).unwrap();
    let index = "models/sky130.lib.spice";
    fs::write(root.join(index), ".lib tt\n.include r+c/b.lib\n.endl tt\n").unwrap();
    let lib = "models/r+c/b.lib";
    fs::write(root.join(lib), ".model foo nmos level=54\n").unwrap();
    let entries = [index, lib]
        .map(|p| {
            format!(
                r#"{{"path":"{p}","sha256":"{}"}}"#,
                sha256_file(&root.join(p)).unwrap()
            )
        })
        .join(",");
    let cards = format!(
        r#"{{"schema":"zams.osdi-bundle/2","target":"any","kit":"sky130","engines":["bsim4_ecl"],"entries":[{entries}]}}"#
    );
    for bad in [
        cards.replace(lib, "../escape.lib"),
        cards.replace(lib, "models/SKY130.lib.spice"),
        cards.replace(lib, "evil.osdi"),
    ] {
        assert!(OsdiBundleManifest::parse(&bad).is_err());
    }
    let digest = archive(&b, &cards);
    fs::create_dir(b.0.join("gf")).unwrap();
    fs::write(
        b.0.join("gf/sm141064.ngspice"),
        ".lib typical\n.endl typical\n",
    )
    .unwrap();
    run(&["pdk", "install", "gf180mcu", "--from", "gf"]);
    let custom = run(&[
        "pdk",
        "install",
        "sky130",
        "--dest",
        "custom",
        "--from-archive",
        "kit.tar.gz",
        "--sha256",
        &digest,
    ]);
    let tree = zams_api::clean_canonicalize(&b.0.join(custom.trim())).unwrap();
    assert!(tree.starts_with(zams_api::clean_canonicalize(&b.0.join("custom")).unwrap()));
    assert!(tree.join(index).is_file());
    assert_eq!(b.text("custom/current").trim(), engine);
    assert!(!b.0.join("cache/zams/osdi/pdk/sky130").exists());
    let report = run(&["pdk", "doctor", "--dest", "custom", "--json"]);
    assert!(
        report.contains(r#""gf180mcu":{"descriptor":"bsim4_ecl","installed":true"#),
        "{report}"
    );
    assert!(
        report.contains(r#""sky130":{"descriptor":"bsim4_ecl","installed":true"#),
        "{report}"
    );
    b.deck(".lib sky130 tt\nVd d 0 1\nR1 d out 1\nM1 out 0 0 0 foo\n.op");
    let out = b
        .command(&["case.sp"])
        .env("ZAMS_OSDI_DIR", b.0.join("custom"))
        .output()
        .unwrap();
    assert!(out.status.success(), "{out:?}");
    b.run(&["case.sp"], false);
    // A card install must not execute even the selected native engine.
    let alias = std::path::Path::new(installed.trim()).join("osdi/bsim4_ecl.osdi");
    let host = std::path::Path::new(installed.trim());
    let original = host.join("bsim4_ecl.osdi");
    let library = fs::read(&alias).unwrap();
    // Simulate a hash-verified generation on a machine without a loader.
    for path in [&original, &alias] {
        fs::write(path, "not a dynamic library").unwrap();
    }
    let record = host.join("manifest.json");
    fs::write(
        &record,
        manifest.replace(&hash, &sha256_file(&alias).unwrap()),
    )
    .unwrap();
    run(&[
        "pdk",
        "install",
        "sky130",
        "--from-archive",
        "kit.tar.gz",
        "--sha256",
        &digest,
    ]);
    for path in [&original, &alias] {
        fs::write(path, &library).unwrap();
    }
    fs::write(record, manifest).unwrap();
    fs::remove_file(b.0.join("kit.tar.gz")).unwrap();
    run(&["pdk", "install", "sky130", "--offline", "--sha256", &digest]);
    let report = run(&["pdk", "doctor", "--json"]);
    assert!(
        report.contains("\"osdi_minor\":3")
            && report.contains("\"sky130\":{\"descriptor\":\"bsim4_ecl\",\"installed\":true"),
        "{report}"
    );
    assert!(alias.is_file());
    b.deck(".lib sky130 tt\nVd d 0 1\nR1 d out 1\nM1 out 0 0 0 foo\n.op");
    run(&["case.sp"]);
    assert!(!b.0.join("sentinel").exists());
    fs::write(root.join(lib), "changed").unwrap();
    let corrupt = archive(&b, &cards);
    assert!(b
        .error(&[
            "pdk",
            "install",
            "sky130",
            "--from-archive",
            "kit.tar.gz",
            "--sha256",
            &corrupt
        ])
        .contains("SHA-256"));
    run(&["case.sp"]);
}

const DEVICE:&str="Vd dd 0 5\nR1 dd d 1k\nVg g 0 -0.5 AC 1\nJ1 d g 0 jj\n.model jj njf(vto=-2 beta=1m rd=12 rs=10 cgs=5p cgd=3p lambda=.01 kf=2e-15)";
fn values(b: &Bench) -> Vec<Vec<f64>> {
    b.ok(&["case.sp", "-o", "q.csv"]);
    b.text("q.csv")
        .lines()
        .skip(1)
        .map(|s| s.split(',').map(|v| v.parse().unwrap()).collect())
        .collect()
}
fn close(x: f64, y: f64, relative: f64) {
    assert!(
        (x - y).abs() <= relative * y.abs().max(1e-25),
        "{x:e} vs {y:e}"
    );
}

#[test]
fn jfet_operating_point_multiplicity_and_validation() {
    let b = Bench::new();
    b.deck(&format!("{DEVICE}\n.op"));
    close(values(&b)[0][0], 2.757639363199472, 1e-10);
    b.deck(&format!(
        "{}\n.op",
        DEVICE.replace(
            "J1 d g 0 jj",
            ".subckt dev d g s\nJ1 d g s jj 2 m=2\n.ends\nX1 d g 0 dev m=3"
        )
    ));
    let sub = values(&b);
    b.deck(&format!(
        "{}\n.op",
        DEVICE.replace("J1 d g 0 jj", "J1 d g 0 jj area=2 m=6")
    ));
    assert_eq!(values(&b), sub);
    let sens = b.ok(&["sens", "--netlist", "case.sp", "--probe", "v(d)"]);
    for param in ["j1.vto", "j1.beta", "j1.lambda", "j1.is"] {
        assert!(
            sens.contains(param),
            "missing JFET sensitivity {param}: {sens}"
        );
    }
    for params in ["level=2", "bad=1", "beta=1 beta=2", "rd=-1"] {
        b.deck(&format!(
            "Vd d 0 1\nJ1 d 0 0 jj\n.model jj njf({params})\n.op"
        ));
        assert!(b.error(&["case.sp"]).contains("case.sp:4:"));
    }
    for bad in ["J1 d 0 jj", "A1 d 0 jj", "J1 d 0 0 jj m=0"] {
        b.deck(&format!("Vd d 0 1\n{bad}\n.model jj njf\n.op"));
        b.run(&["case.sp"], false);
    }
}

#[test]
fn jfet_dc_ac_transient_noise_are_bit_exact_across_workers() {
    let b = Bench::new();
    for analysis in [
        ".dc Vg -2 0 0.1",
        ".ac lin 3 1k 1meg",
        ".noise v(d) Vg lin 3 1k 1meg",
        ".tran 1n 50n 0 0.1n",
    ] {
        let deck = if analysis.starts_with(".tran") {
            DEVICE.replace("-0.5 AC 1", "pulse(-2 -0.5 2n 1n 1n 20n 40n)")
        } else {
            DEVICE.into()
        };
        b.deck(&format!("{deck}\n{analysis}"));
        let mut reference = None;
        for n in ["1", "4", "12", "20"] {
            b.ok(&["case.sp", "--threads", n, "-o", "q.npy"]);
            let bytes = fs::read(b.0.join("q.npy")).unwrap();
            assert_eq!(reference.get_or_insert_with(|| bytes.clone()), &bytes);
        }
        let rows = values(&b);
        match &analysis[1..3] {
            "ac" => {
                close(rows[0][1], -2.8833378447016, 1e-9);
                close(rows[0][2], 3.586916971632783e-5, 1e-9);
            }
            "no" => close(rows[0][1], 6.399039192850424e-8_f64.powi(2), 1e-6),
            // ngspice-47, interpolated from adaptive time points at 20 ns.
            "tr" => close(rows[20][1], 2.757655511746047, 1e-6),
            _ => close(rows[0][1], 4.999999992989968, 1e-9),
        }
    }
}

#[test]
fn ngspice_47_independent_curves() {
    let Ok(version) = Command::new("ngspice").arg("--version").output() else {
        return;
    };
    let text = String::from_utf8_lossy(&version.stdout);
    assert!(!text.to_lowercase().contains("zams"));
    if !text.contains("ngspice-47") {
        eprintln!("requires ngspice-47");
        return;
    }
    let b = Bench::new();
    for temp in [-40, 27, 125] {
        for sign in [1, -1] {
            let model = if sign == 1 { "njf" } else { "pjf" };
            let body=format!(".temp {temp}\n.options reltol=1e-8\nVd dd 0 {}\nR1 dd d 1k\nVg g 0 {} AC 1\nJ1 d g 0 jj\n.model jj {model}(beta=1m b=.87 lambda=.01 rd=10 rs=12 vtotc=-1m bex=-1 cgs=5p cgd=3p kf=2e-15)",5*sign,-0.5*sign as f64);
            for analysis in [
                format!(
                    ".dc Vg {} {} {}",
                    -3 * sign,
                    0.5 * sign as f64,
                    0.25 * sign as f64
                ),
                ".dc Vd -1 1 0.25".into(),
                ".ac lin 3 1k 1meg".into(),
                ".noise v(d) Vg lin 3 1k 1meg".into(),
            ] {
                b.deck(&format!("{body}\n{analysis}"));
                let rows = values(&b);
                fs::write(
                    b.0.join("oracle.sp"),
                    format!("oracle\n{body}\n{analysis}\n.options filetype=ascii\n.end\n"),
                )
                .unwrap();
                let out = Command::new("ngspice")
                    .current_dir(&b.0)
                    .args(["-n", "-b", "-r", "oracle.raw", "oracle.sp"])
                    .output()
                    .unwrap();
                assert!(out.status.success(), "{out:?}");
                let raw = b.text("oracle.raw");
                assert!(raw.contains("Command: ngspice-47"));
                let (header, data) = raw.split_once("Values:\n").unwrap();
                let names: Vec<_> = header
                    .split_once("Variables:\n")
                    .unwrap()
                    .1
                    .lines()
                    .map(|l| l.split_whitespace().nth(1).unwrap())
                    .collect();
                let noise = analysis.starts_with(".noise");
                let col = names
                    .iter()
                    .position(|&s| s == if noise { "onoise_spectrum" } else { "v(d)" })
                    .unwrap();
                let points: usize = header
                    .split_once("No. Points:")
                    .unwrap()
                    .1
                    .split_whitespace()
                    .next()
                    .unwrap()
                    .parse()
                    .unwrap();
                assert_eq!(rows.len(), points);
                for (line, row) in data.lines().skip(col).step_by(names.len()).zip(rows) {
                    for (i, v) in line.trim().split(',').enumerate() {
                        let y: f64 = v.parse().unwrap();
                        let expected = if noise { y * y } else { y };
                        assert!(
                            (row[i + 1] - expected).abs()
                                < 2e-5 * expected.abs() + if noise { 1e-26 } else { 2e-9 },
                            "{model} {temp} {analysis}: {row:?} vs {line}"
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn npy_structured_payload_and_wave_export() {
    let b = Bench::new();
    b.deck("V1 out 0 1\nR1 out 0 1k\n.tran 1n 2n");
    b.ok(&["case.sp", "-o", "a.npy", "-o", "a.zwf"]);
    b.ok(&[
        "wave", "export", "a.zwf", "--format", "npy", "--out", "b.npy",
    ]);
    let a = fs::read(b.0.join("a.npy")).unwrap();
    assert_eq!(&a[..8], b"\x93NUMPY\x01\x00");
    let start = 10 + u16::from_le_bytes([a[8], a[9]]) as usize;
    assert_eq!(start % 64, 0);
    assert_eq!(a[start - 1], 10);
    assert_eq!(&a[start + 8..start + 16], &1f64.to_le_bytes());
    assert_eq!(a, fs::read(b.0.join("b.npy")).unwrap());
    b.deck("V1 out 0 0 AC 1\nR1 out 0 1k\n.ac lin 3 1k 1meg");
    b.ok(&["case.sp", "-o", "ac.npy"]);
    let ac = fs::read(b.0.join("ac.npy")).unwrap();
    assert!(String::from_utf8_lossy(&ac).contains("('v(out)', '<c16')"));
    if Command::new("python3")
        .args(["-c", "import numpy"])
        .output()
        .is_ok_and(|o| o.status.success())
    {
        assert!(Command::new("python3").current_dir(&b.0).args(["-c","import numpy as np; a=np.load('a.npy',allow_pickle=False); assert a.shape==(3,) and a['v(out)'][0]==1; c=np.load('ac.npy',allow_pickle=False); assert c['v(out)'].dtype=='<c16' and c['v(out)'][1]==1+0j"]).status().unwrap().success());
    }
    b.deck("V1 out 0 0 AC 1\nR1 out 0 1k\n.ac lin 3 1k 1meg\n.tran 1n 2n");
    b.run(&["case.sp", "-o", "a.npy"], false);
    assert_eq!(a, fs::read(b.0.join("a.npy")).unwrap());
}

#[test]
fn nested_npy_matches_csv_and_is_independent_of_thread_count() {
    let b = Bench::new();
    b.deck(".param load=1000\nV1 out 0 1\nV2 other 0 1\nR1 out other {load}\n.step param load list 1000 2000\n.dc V1 0 1 1 V2 1 2 1");
    b.ok(&["case.sp", "--threads", "1", "-o", "a.npy", "-o", "a.csv"]);
    b.ok(&["case.sp", "--threads", "20", "-o", "b.npy"]);
    let data = fs::read(b.0.join("a.npy")).unwrap();
    assert_eq!(data, fs::read(b.0.join("b.npy")).unwrap());
    let start = 10 + u16::from_le_bytes([data[8], data[9]]) as usize;
    let mut fields = std::str::from_utf8(&data[10..start]).unwrap();
    let csv = b.text("a.csv");
    let mut lines = csv.lines();
    for name in lines.next().unwrap().split(',') {
        fields = fields.split_once(&format!("('{name}', '<f8')")).unwrap().1;
    }
    let expected: Vec<_> = lines
        .flat_map(|r| r.split(','))
        .flat_map(|x| x.parse::<f64>().unwrap().to_le_bytes())
        .collect();
    assert_eq!(data[start..], expected);
}

#[test]
fn executable_name_selects_batch_log_and_raw() {
    let b = Bench::new();
    b.deck("V1 out 0 1\nR1 out 0 1k\n.op");
    let link = ngspice_link(&b);
    let launch = |args: &[&str]| {
        Command::new(&link)
            .current_dir(&b.0)
            .args(args)
            .output()
            .unwrap()
    };
    // A renamed executable has the ordinary batch grammar. Redirect logs
    // through the process streams and reserve -o for typed artifacts.
    let silent = Command::new(&link)
        .current_dir(&b.0)
        .args(["-b", "case.sp"])
        .stdout(std::process::Stdio::null())
        .output()
        .unwrap();
    assert!(
        silent.status.success() && silent.stdout.is_empty() && silent.stderr.is_empty(),
        "{silent:?}"
    );
    let default = fs::read(b.0.join("case.raw")).unwrap();
    fs::remove_file(b.0.join("case.raw")).unwrap();
    let result = launch(&["-b", "-r", "wave.raw", "case.sp"]);
    assert!(
        result.status.success() && result.stderr.is_empty(),
        "{result:?}"
    );
    assert!(String::from_utf8_lossy(&result.stdout).contains("op"));
    let raw = fs::read(b.0.join("wave.raw")).unwrap();
    assert!(String::from_utf8_lossy(&raw).contains("Binary:"));
    assert_eq!(default, raw);
    let old = b.text("case.sp");
    for path in ["case.sp", "wave.raw"] {
        assert_eq!(
            launch(&["-b", "-r", "wave.raw", "-o", path, "case.sp"])
                .status
                .code(),
            Some(2)
        );
    }
    #[cfg(unix)]
    {
        fs::hard_link(b.0.join("case.sp"), b.0.join("alias.raw")).unwrap();
        assert_eq!(
            launch(&["-bo", "alias.raw", "case.sp"]).status.code(),
            Some(2)
        );
        assert_eq!(b.text("alias.raw"), old);
        // Publishing the selected file atomically replaces just this link.
        assert!(launch(&["-b", "-r", "alias.raw", "case.sp"])
            .status
            .success());
        assert_eq!(fs::read(b.0.join("alias.raw")).unwrap(), raw);
    }
    assert_eq!(b.text("case.sp"), old);
    assert_eq!(fs::read(b.0.join("wave.raw")).unwrap(), raw);
    assert_eq!(
        launch(&["-b", "-o", "missing/log.json", "case.sp"])
            .status
            .code(),
        Some(6)
    );
    let missing = launch(&["-b", "-o", "log.json", "missing.sp"]);
    assert_eq!(missing.status.code(), Some(3));
    assert!(String::from_utf8_lossy(&missing.stderr).contains("missing.sp"));
    assert!(launch(&["--batch", "--out", "log.json", "case.sp"])
        .status
        .success());
    assert!(b.text("log.json").contains("zams.result/3"));
    assert!(!b.0.join("case.raw").exists());
    assert_eq!(launch(&["-s", "case.sp"]).status.code(), Some(2));
    b.ok(&["case.sp", "-o", "case.raw"]);
    assert_eq!(fs::read(b.0.join("case.raw")).unwrap(), raw);
    b.deck("V1 out 0 1\nR1 out 0 1k\n.op\n.control\nrun\nwrite deck.raw\n.endc");
    fs::write(b.0.join("deck.raw"), "keep").unwrap();
    assert_eq!(
        launch(&["-bo", "deck.raw", "case.sp"]).status.code(),
        Some(2)
    );
    assert_eq!(b.text("deck.raw"), "keep");
}

fn ngspice_link(b: &Bench) -> std::path::PathBuf {
    let link = b.0.join("my-NgSpice.exe");
    #[cfg(unix)]
    std::os::unix::fs::symlink(env!("CARGO_BIN_EXE_zams"), &link).unwrap();
    #[cfg(not(unix))]
    fs::copy(env!("CARGO_BIN_EXE_zams"), &link).unwrap();
    link
}

#[test]
fn ngspice_stdin_and_null_log_preserve_results_and_exit_status() {
    use std::{io::Write, process::Stdio};
    let b = Bench::new();
    let link = ngspice_link(&b);
    let null = if cfg!(windows) { "NUL" } else { "/dev/null" };
    fs::write(b.0.join("bias.inc"), "V1 out 0 1\nR1 out 0 1k\n").unwrap();
    let deck = "stdin deck\n.include bias.inc\n.op\n.end\n";
    let launch = |args: &[&str], input: &str| {
        let mut child = Command::new(&link)
            .current_dir(&b.0)
            .args(args)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        // A rejected invocation can exit before reading stdin.
        match child.stdin.take().unwrap().write_all(input.as_bytes()) {
            Err(err) if err.kind() == std::io::ErrorKind::BrokenPipe => (),
            result => result.unwrap(),
        }
        child.wait_with_output().unwrap()
    };
    for args in [
        &["-b", "-r", "wave.raw"][..],
        &["-b", "-r", "wave.raw", "-o", null, "-"],
        &["-bo", "run.log", "-r", "wave.raw"],
    ] {
        let out = launch(args, deck);
        assert_eq!(out.status.code(), Some(2), "{args:?} {out:?}");
        assert!(out.stdout.is_empty() && !out.stderr.is_empty());
        assert!(!b.0.join("wave.raw").exists());
    }
    fs::write(b.0.join("case.sp"), deck).unwrap();
    let run = |stdout: Stdio| {
        Command::new(&link)
            .current_dir(&b.0)
            .args(["-b", "-r", "wave.raw", "case.sp"])
            .stdout(stdout)
            .stderr(Stdio::null())
            .output()
            .unwrap()
    };
    let first = run(fs::File::create(b.0.join("run.log")).unwrap().into());
    assert!(first.status.success() && b.text("run.log").contains("op"));
    let raw = fs::read(b.0.join("wave.raw")).unwrap();
    assert!(String::from_utf8_lossy(&raw).contains("v(out)"));
    fs::remove_file(b.0.join("wave.raw")).unwrap();
    let silent = run(Stdio::null());
    assert!(silent.status.success() && silent.stdout.is_empty() && silent.stderr.is_empty());
    assert_eq!(raw, fs::read(b.0.join("wave.raw")).unwrap());
    fs::write(b.0.join("case.sp"), "bad\n.include missing.inc\n.end\n").unwrap();
    let bad = run(Stdio::null());
    assert_eq!(bad.status.code(), Some(3), "{bad:?}");
    assert!(bad.stdout.is_empty() && bad.stderr.is_empty());
    assert_eq!(raw, fs::read(b.0.join("wave.raw")).unwrap());
    assert!(!fs::read_dir(&b.0).unwrap().any(|e| e
        .unwrap()
        .file_name()
        .to_string_lossy()
        .starts_with(".zams-stdin-")));
}
