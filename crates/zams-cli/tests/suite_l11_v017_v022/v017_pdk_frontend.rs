//! Exercise startup discovery, foundry models and diagnostics through the CLI.
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

#[path = "../support/test_dir.rs"]
mod test_dir;

struct Deck(PathBuf);

impl Drop for Deck {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Deck {
    fn new(body: &str) -> Self {
        let d = Self(test_dir::create("zams-pdk-front"));
        d.write("deck/test.sp", &format!("PDK front end\n{body}\n.end\n"));
        d
    }
    fn write(&self, name: &str, body: &str) {
        let path = self.0.join(name);
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::write(path, body).unwrap();
    }
    fn command(&self, cmd: &str) -> Command {
        let mut c = Command::new(env!("CARGO_BIN_EXE_zams"));
        c.current_dir(&self.0)
            .env("HOME", self.0.join("home"))
            .env("PDK_ROOT", self.0.join("kits"))
            .env("PDK", "ihp-sg13g2")
            .env("ZAMS_CACHE_DIR", self.0.join("cache"))
            .env_remove("ZAMS_OSDI_DIR")
            .args([cmd, "--netlist", "deck/test.sp"]);
        c
    }
    fn run(&self, cmd: &str, ok: bool) -> (String, String) {
        let mut c = self.command(cmd);
        if matches!(cmd, "dc" | "ac" | "sim") {
            c.args(["--probe", "i(v1)"]);
        }
        result(c.output().unwrap(), ok)
    }
    fn current(&self) -> f64 {
        self.run("dc", true)
            .0
            .lines()
            .last()
            .unwrap()
            .parse()
            .unwrap()
    }
}

fn result(out: Output, ok: bool) -> (String, String) {
    let log = String::from_utf8(out.stderr).unwrap();
    let data = String::from_utf8(out.stdout).unwrap();
    assert_eq!(out.status.success(), ok, "{log}\n{data}");
    (data, log)
}

fn close(x: f64, expected: f64) {
    assert!(
        (x - expected).abs() < 1e-8 * expected.abs(),
        "{x:e} vs {expected:e}"
    );
}

#[test]
fn ihp_setcs_sourcepath_resolves_library_and_deferred_include() {
    for init in [
        "home/.spiceinit",
        "kits/ihp-sg13g2/libs.tech/ngspice/.spiceinit",
    ] {
        let d =
            Deck::new(".lib cornerMOSlv.lib mos_tt\nV1 a 0 1\n.if 1\n.include load.inc\n.endif");
        d.write(init,"* startup\nsetcs sourcepath = ( $sourcepath $PDK_ROOT/$PDK/libs.tech/ngspice/models )\nset sourcepath=( $sourcepath '${PDK_ROOT}/${PDK}/more models' )\noption temp=45\nset ngbehavior=hsa\nset num_threads=1");
        d.write(
            "kits/ihp-sg13g2/libs.tech/ngspice/models/cornerMOSlv.lib",
            ".lib mos_tt\n.param base=955\n.endl mos_tt",
        );
        d.write(
            "kits/ihp-sg13g2/more models/load.inc",
            "R1 a 0 {base+temper}",
        );
        close(d.current(), -0.001);
        d.write("deck/load.inc", "R1 a 0 500");
        close(d.current(), -0.002);
    }
}

#[test]
fn startup_is_data_and_the_deck_overrides_defaults() {
    let d = Deck::new("V1 a 0 1\nR1 a 0 {temper*10}\n.option temp=50");
    d.write("home/.spiceinit","shell touch executed\nsource bad.inc\npre_osdi bad.osdi\nset other=1\noption temp=20\n.option gmin=0\noption temp=13; shell touch executed");
    let (data, log) = d.run("dc", true);
    assert!(!d.0.join("executed").exists());
    for line in [1, 2, 3, 4, 7] {
        assert!(log.contains(&format!(".spiceinit:{line}:")), "{log}");
    }
    close(data.lines().last().unwrap().parse().unwrap(), -0.002);
}

#[test]
fn startup_rejects_untrusted_native_paths_before_load() {
    let d = Deck::new("V1 a 0 1\nR1 a 0 1k");
    d.write("kits/ihp-sg13g2/ok", "ok");
    d.write("kits/ihp-sg13g2-other/untrusted.osdi", "invalid");
    d.write("kits-other/untrusted.osdi", "invalid");
    let bad = d.0.join("kits/ihp-sg13g2-other/untrusted.osdi");
    for name in [
        bad.display().to_string(),
        "$PDK_ROOT/$PDK/../ihp-sg13g2-other/untrusted.osdi".into(),
        "$PDK_ROOT/$PDK/../../kits-other/untrusted.osdi".into(),
    ] {
        d.write(
            "home/.spiceinit",
            &format!("set sourcepath=( ../kits/ihp-sg13g2-other )\nosdi '{name}'"),
        );
        let (_, log) = d.run("dc", false);
        assert!(log.contains(".spiceinit:2: untrusted osdi"), "{log}");
    }
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink(bad, d.0.join("kits/ihp-sg13g2/escape.osdi")).unwrap();
        d.write("home/.spiceinit", "osdi $PDK_ROOT/$PDK/escape.osdi");
        let (_, log) = d.run("dc", false);
        assert!(log.contains(".spiceinit:1: untrusted osdi"), "{log}");
    }
}

#[test]
fn pdk_root_alone_never_trusts_a_library() {
    let d = Deck::new("V1 a 0 1\nR1 a 0 1k");
    d.write("kits/untrusted.osdi", "invalid");
    d.write("home/.spiceinit", "osdi '$PDK_ROOT/untrusted.osdi'");
    for kit in [None, Some(".")] {
        let mut cmd = d.command("dc");
        cmd.env_remove("PDK");
        if let Some(name) = kit {
            cmd.env("PDK", name);
        }
        let (_, log) = result(cmd.args(["--probe", "i(v1)"]).output().unwrap(), false);
        assert!(
            log.contains("untrusted osdi") && !log.contains("OSDI realpath="),
            "{log}"
        );
    }
}

#[test]
fn skipped_kit_startup_explains_the_absolute_root_requirement() {
    let d = Deck::new("V1 a 0 1\nR1 a 0 1k");
    d.write("kits/ihp-sg13g2/.spiceinit", "osdi missing.osdi");
    for absolute in [false, true] {
        let mut cmd = d.command("dc");
        if absolute {
            cmd.env_remove("PDK_ROOT")
                .env("PDK", d.0.join("kits/ihp-sg13g2"));
        } else {
            cmd.env("PDK_ROOT", "kits");
        }
        let (_, log) = result(cmd.args(["--probe", "i(v1)"]).output().unwrap(), true);
        assert!(
            log.lines().any(|line| line.starts_with("note: ignored ")
                && line.contains(".spiceinit")
                && line.contains("absolute PDK_ROOT")),
            "{log}"
        );
        assert!(!log.contains("missing.osdi"), "{log}");
    }
}

#[test]
fn sourcepath_refuses_untrusted_pre_osdi_before_loading() {
    let d = Deck::new(".lib cornerMOSlv.lib mos_tt\nV1 a 0 1\nR1 a 0 1k");
    d.write("home/.spiceinit", "set sourcepath=( ../evil )");
    // Use inert files. A dynamic loader error would fail the diagnostic check.
    d.write("evil/evil.osdi", "invalid");
    d.write("evil/evil/evil.osdi", "invalid");
    for (body, site) in [
        ("pre_osdi ./evil/evil.osdi", "cornerMOSlv.lib:2:"),
        (".param base=1k\npre_osdi evil.osdi", "cornerMOSlv.lib:3:"),
        (".include local.inc", "local.inc:2:"),
        (".if 1\n.lib nested.lib tt\n.endif", "leaf.inc:1:"),
    ] {
        d.write(
            "evil/cornerMOSlv.lib",
            &format!(".lib mos_tt\n{body}\n.endl"),
        );
        d.write("evil/local.inc", ".control\npre_osdi evil.osdi\n.endc");
        d.write(
            "evil/nested.lib",
            ".lib tt\n.if 1\n.include leaf.inc\n.endif\n.endl",
        );
        d.write("evil/leaf.inc", "PRE_OSDI evil.osdi");
        let (_, log) = d.run("dc", false);
        assert!(
            log.contains(&format!("{site} untrusted osdi")) && log.contains("evil.osdi"),
            "{log}"
        );
    }
}

#[test]
fn deferred_sourcepath_checks_a_previously_cached_local_target() {
    let d =
        Deck::new(".if 1\n.include local.inc\n.include wrapper.inc\n.endif\nV1 a 0 1\nR1 a 0 1k");
    d.write("home/.spiceinit", "set sourcepath=( ../models )");
    d.write("deck/local.inc", "pre_osdi local.osdi");
    d.write("deck/local.osdi", "invalid");
    d.write(
        "models/wrapper.inc",
        ".if 1\n.include ../deck/local.inc\n.endif",
    );
    let (_, log) = d.run("dc", false);
    assert!(log.contains("local.inc:1: untrusted osdi"), "{log}");
}

#[cfg(unix)]
#[test]
fn startup_loads_trusted_pdk_and_store_osdi() {
    let d = Deck::new("V1 a 0 1\n.model load resistor resistance=1k\nN1 a 0 load");
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    let kit = d.0.join("kits/ihp-sg13g2");
    let store = d.0.join("store");
    fs::create_dir_all(&kit).unwrap();
    fs::create_dir_all(&store).unwrap();
    assert!(Command::new("cc")
        .args(["-shared", "-fPIC"])
        .arg(source)
        .args(["-lm", "-o"])
        .arg(kit.join("load.osdi"))
        .status()
        .unwrap()
        .success());
    d.write("home/.spiceinit", "osdi '$PDK_ROOT/$PDK/load.osdi'");
    close(d.current(), -1e-3);
    d.write("home/.spiceinit", "osdi '$PDK/load.osdi'");
    let (data, _) = result(
        d.command("dc")
            .env("PDK", &kit)
            .env_remove("PDK_ROOT")
            .arg("--osdi")
            .arg(kit.join("load.osdi"))
            .args(["--probe", "i(v1)"])
            .output()
            .unwrap(),
        true,
    );
    close(data.lines().last().unwrap().parse().unwrap(), -1e-3);
    d.write("home/.spiceinit", "set sourcepath=( ../models )");
    d.write("deck/test.sp", "trusted library\n.include load.inc\nV1 a 0 1\n.model load resistor resistance=1k\nN1 a 0 load\n.end");
    d.write("models/load.inc", "pre_osdi ../kits/ihp-sg13g2/load.osdi");
    close(d.current(), -1e-3);
    d.write(
        "deck/test.sp",
        "trusted store\nV1 a 0 1\n.model load resistor resistance=1k\nN1 a 0 load\n.end",
    );
    fs::rename(kit.join("load.osdi"), store.join("load.osdi")).unwrap();
    d.write("home/.spiceinit", "osdi ../store/load.osdi");
    let (data, _) = result(
        d.command("dc")
            .env("ZAMS_OSDI_DIR", &store)
            .arg("--osdi")
            .arg(store.join("load.osdi"))
            .args(["--probe", "i(v1)"])
            .output()
            .unwrap(),
        true,
    );
    close(data.lines().last().unwrap().parse().unwrap(), -1e-3);
}

#[test]
fn local_startups_are_ignored_even_if_home_aliases_the_deck() {
    let d = Deck::new("V1 a 0 1\nR1 a 0 1k");
    d.write(".spiceinit", "osdi missing-cwd.osdi");
    d.write("deck/.spiceinit", "osdi missing-deck.osdi");
    let (_, log) = result(
        d.command("dc")
            .env("HOME", d.0.join("deck"))
            .args(["--probe", "i(v1)"])
            .output()
            .unwrap(),
        true,
    );
    assert_eq!(log.matches("ignored ").count(), 2, "{log}");
    assert!(!log.contains("missing-"), "{log}");
}

#[test]
fn relative_startup_paths_use_the_startup_directory() {
    let d = Deck::new("V1 a 0 1\nR1 a 0 1k");
    d.write("load.osdi", "wrong directory");
    d.write("home/.spiceinit", "osdi load.osdi");
    d.write("settings/init", "osdi load.osdi");
    for extra in [&[][..], &["--spiceinit", "settings/init"]] {
        let (_, log) = result(
            d.command("dc")
                .args(extra)
                .args(["--probe", "i(v1)"])
                .output()
                .unwrap(),
            false,
        );
        assert!(log.contains("cannot resolve osdi load.osdi"), "{log}");
    }
}

#[cfg(unix)]
#[test]
fn startup_symlinks_must_stay_inside_a_trusted_root() {
    let d = Deck::new("V1 a 0 1\nR1 a 0 1k");
    d.write("settings/init", "osdi escaped.osdi");
    d.write("outside.osdi", "not a library");
    std::os::unix::fs::symlink("../outside.osdi", d.0.join("settings/escaped.osdi")).unwrap();
    let (_, log) = result(
        d.command("dc")
            .args(["--spiceinit", "settings/init", "--probe", "i(v1)"])
            .output()
            .unwrap(),
        false,
    );
    assert!(
        log.contains("untrusted osdi") && !log.contains("OSDI realpath="),
        "{log}"
    );
    d.write("home/.spiceinit", "osdi ../outside.osdi");
    let (_, log) = result(
        d.command("dc")
            .env("PDK_ROOT", ".")
            .args(["--probe", "i(v1)"])
            .output()
            .unwrap(),
        false,
    );
    assert!(log.contains("untrusted osdi"), "{log}");
}

#[cfg(target_os = "linux")]
#[test]
fn startup_reports_private_image_hash_before_constructor() {
    let d = Deck::new("V1 a 0 1\n.model load resistor resistance=1k\nN1 a 0 load");
    d.write("settings/init", "osdi load.osdi");
    d.write("load.osdi", "wrong directory");
    d.write(
        "where.c",
        r#"#define _GNU_SOURCE
#include <dlfcn.h>
#include <stdio.h>
__attribute__((constructor)) static void where(void) {
    Dl_info info;
    if (dladdr((void *)where, &info)) fprintf(stderr, "constructor image=%s\n", info.dli_fname);
}
"#,
    );
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
    let model = d.0.join("settings/load.osdi");
    assert!(Command::new("cc")
        .args(["-shared", "-fPIC"])
        .arg(source)
        .arg(d.0.join("where.c"))
        .args(["-lm", "-ldl", "-o"])
        .arg(&model)
        .status()
        .unwrap()
        .success());
    let sha = zams_cli::pdk_install::sha256_file(&model).unwrap();
    let receipt = format!(
        "OSDI realpath={} SHA-256={sha}",
        zams_api::clean_canonicalize(&model).unwrap().display()
    );
    d.write("home/.spiceinit", "osdi ../settings/load.osdi");
    for explicit in [false, true] {
        let mut cmd = d.command("dc");
        if explicit {
            cmd.args(["--spiceinit", "settings/init"]);
        } else {
            cmd.env("PDK_ROOT", &d.0).env("PDK", "settings");
        }
        let (data, log) = result(cmd.args(["--probe", "i(v1)"]).output().unwrap(), true);
        close(data.lines().last().unwrap().parse().unwrap(), -1e-3);
        let (before, _) = log
            .split_once("constructor image=/proc/self/fd/")
            .unwrap_or_else(|| panic!("{log}"));
        assert!(before.contains(&receipt), "{log}");
    }
}

#[test]
fn unknown_options_warn_once_and_preserve_known_neighbors() {
    let (_, log) = Deck::new("V1 a 0 1\n.option seed=12").run("dc", false);
    assert!(log.contains("unknown .options name seed"), "{log}");
    let d = Deck::new(".include combined.inc\n.option warn KLU temp=50\n.if 0\n.option hidden\n.endif\nV1 a 0 1\nR1 a 0 {temper*10}");
    d.write(
        "deck/combined.inc",
        ".options parser scale=1.0u\n.option parser",
    );
    let (data, log) = d.run("dc", true);
    assert!(
        log.contains("combined.inc:2:") && log.contains("test.sp:3:"),
        "{log}"
    );
    for key in ["klu", "parser", "warn"] {
        assert_eq!(
            log.matches(&format!("unknown .options name {key}")).count(),
            1,
            "{log}"
        );
    }
    assert!(!log.contains("hidden"));
    close(data.lines().last().unwrap().parse().unwrap(), -0.002);
    for value in [
        "maxord=3",
        "method=bogus",
        "method=bogus maxord=1",
        "savecurrents=maybe",
        "savecurrents==on",
        "reltol=invalid",
        "scale=-1",
        "temp=bogus",
        "gmin=",
    ] {
        let (_, err) =
            Deck::new(&format!("V1 a 0 1\nR1 a 0 1k\n.option KLU {value}")).run("dc", false);
        assert!(
            err.contains(value.split('=').next().unwrap()) || err.contains("missing"),
            "{err}"
        );
    }
}

#[test]
fn unknown_option_warnings_are_shared_across_sweep_points_by_location() {
    let d = Deck::new(".step temp list 0 10 20 30 40 50\n.if temper<25\n.option klu\n.else\n.option klu\n.endif\nV1 a 0 1\nR1 a 0 1k");
    let (data, log) = d.run("dc", true);
    assert_eq!(data.lines().count(), 7);
    for line in [4, 6] {
        assert_eq!(
            log.matches(&format!("test.sp:{line}: unknown .options name klu"))
                .count(),
            1,
            "{log}"
        );
    }
}

#[test]
fn foundry_end_labels_warn_and_keep_the_opening_name() {
    for (open, close_name) in [
        ("cap_mim_1f5ff", "cap_mim_1f5"),
        ("diodevdd_4kv", "diodevdd"),
    ] {
        let d = Deck::new(&format!("V1 a 0 1\n.include models.inc\nX1 a {open}"));
        d.write(
            "deck/models.inc",
            &format!(".subckt {open} p\nR1 p 0 1k\n.ends {close_name}"),
        );
        let (data, log) = d.run("dc", true);
        close(data.lines().last().unwrap().parse().unwrap(), -0.001);
        assert!(
            log.contains("warning")
                && log.contains("models.inc:3:")
                && log.contains(open)
                && log.contains(close_name),
            "{log}"
        );
    }
    for body in [".ends orphan", ".subckt missing a"] {
        assert!(Deck::new(body).run("dc", false).1.contains("test.sp:2:"));
    }
}

#[test]
fn dc_temp_rebinds_resistance_and_unknown_dc_names_have_a_suggestion() {
    let d = Deck::new("V1 a 0 1\nR1 a 0 r={1000+temper}\n.dc TEMP -40 125 55");
    let rows = d.run("dc", true).0;
    assert_eq!(rows.lines().count(), 5, "{rows}");
    for (row, t) in rows.lines().skip(1).zip([-40., 15., 70., 125.]) {
        let (x, i) = row.split_once(',').unwrap();
        assert_eq!(x.parse::<f64>().unwrap(), t);
        close(i.parse().unwrap(), -1. / (1000. + t));
    }
    for sweep in ["vx 0 1 1", "vx list 2 3", "v1 1 2 1 vx 0 1 1"] {
        let d = Deck::new(&format!("V1 a 0 1\nIother a 0 1m\n.dc {sweep}"));
        let log = d.run("dc", false).1;
        for text in [
            "test.sp:4:",
            "unknown independent source 'vx'",
            "did you mean 'v1'",
        ] {
            assert!(log.contains(text), "{log}");
        }
    }
}

#[test]
fn nested_resistor_dc_rebuilds_both_axes_in_spice_order() {
    for (outer, expected) in [
        ("temp 27 127 100", [1., 2. / 3., 2. / 2.2, 2. / 3.4]),
        ("R2 1k 2k 1k", [1., 2. / 3., 4. / 3., 1.]),
    ] {
        // A DC axis must replace the resistor value even when its expression
        // references a parameter with the same name.
        let d = Deck::new(&format!(
            ".param r2=500\nV1 a 0 2\nR1 a out 1k tc1=2m\nR2 out 0 {{2*r2}}\n.dc R1 1k 2k 1k {outer}\n.print dc v(out)"
        ));
        let direct = d
            .command("dc")
            .args(["--probe", "v(out)"])
            .output()
            .unwrap();
        let batch = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&d.0)
            .args(["deck/test.sp", "-o", "dc.csv"])
            .output()
            .unwrap();
        result(batch, true);
        for data in [
            result(direct, true).0,
            fs::read_to_string(d.0.join("dc.csv")).unwrap(),
        ] {
            assert_eq!(data.lines().count(), 5, "{data}");
            for (row, value) in data.lines().skip(1).zip(expected) {
                close(row.rsplit(',').next().unwrap().parse().unwrap(), value);
            }
        }
        result(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&d.0)
                .args(["compat", "deck/test.sp"])
                .output()
                .unwrap(),
            true,
        );
    }
    let d = Deck::new("V1 a 0 1\nR1 a 0 1k\n.dc R1 1k 2k 1k Rmissing 1k 2k 1k");
    assert!(d
        .run("dc", false)
        .1
        .contains("unknown .dc resistor rmissing"));
}

#[test]
fn explicit_model_values_are_swept_before_applying_temperature_coefficients() {
    for instance in ["1k rm", "rm r=1k", "rm 1k"] {
        for axis in [".dc R1 1k 3k 2k", ".step R1 list 1k 3k\n.op"] {
            let d = Deck::new(&format!(
                "V1 a 0 2\nR1 a out {instance}\nR2 out 0 1k\n.model rm r(tc1=1m)\n.temp 77\n{axis}"
            ));
            let data = d.run("dc", true).0;
            assert_eq!(data.lines().count(), 3, "{data}");
            for (row, r) in data.lines().skip(1).zip([1000., 3000.]) {
                close(
                    row.rsplit(',').next().unwrap().parse().unwrap(),
                    -2. / (1000. + 1.05 * r),
                );
            }
        }
    }
    for instance in ["1n cm", "cm c=1n", "cm cap=1n", "cm 1n"] {
        let d = Deck::new(&format!(
            "V1 a 0 DC 0 AC 1\nC1 a 0 {instance}\n.model cm c(tc1=1m)\n.temp 77\n.step C1 list 1n 2n\n.ac lin 1 1k 1k"
        ));
        let data = d.run("ac", true).0;
        assert_eq!(data.lines().count(), 3, "{data}");
        for (row, c) in data.lines().skip(1).zip([1e-9, 2e-9]) {
            close(
                row.split(',').nth(3).unwrap().parse().unwrap(),
                -std::f64::consts::TAU * 1e3 * c * 1.05,
            );
        }
    }
    for (name, model) in [("R1", "r(rsh=10)"), ("C1", "c(cj=1p)")] {
        let d = Deck::new(&format!(
            "V1 a 0 1\n{name} a 0 geom l=1 w=1\n.model geom {model}\n.step {name} list 1 2\n.op"
        ));
        assert!(d.run("dc", false).1.contains("geometry-derived"));
    }
}

#[test]
fn nested_dc_rebinds_resistance_at_each_outer_temperature() {
    for sweep in [
        ".dc v1 1 2 1 TEMP 0 100 100",
        ".if 1\n.include sweep.inc\n.endif",
    ] {
        let d = Deck::new(&format!("V1 a 0 0\nR1 a 0 {{1000+10*temper}}\n{sweep}"));
        d.write("deck/sweep.inc", ".dc v1 1 2 1 TEMP 0 100 100");
        let data = d.run("dc", true).0;
        assert_eq!(
            data.lines().skip(1).collect::<Vec<_>>(),
            ["0,1,-0.001", "0,2,-0.002", "100,1,-0.0005", "100,2,-0.001"]
        );
    }
    let d = Deck::new("V1 a 0 0\nR1 a 0 1k\n.dc temp 0 100 100 v1 1 2 1");
    assert!(d.run("dc", false).1.contains("test.sp:4:"));
}

#[test]
fn gf180_ppolyf_u_transient_only_requires_flicker_for_noise_with_nonzero_kf() {
    for kf in ["0", "2.4e-23"] {
        let body = format!(
            ".subckt ppolyf_u 1 2 3 r_length=10u r_width=1u
.model body r(af=1.79 kf={kf} noise=1)
.model terminal r(rsh=60 af=1.79 kf={kf} noise=1)
Rt1 1 11 terminal l=1u w=r_width
Rb 11 21 body l=r_length w=r_width r='350*r_length/r_width+0*abs(v(11,21))'
Rt2 21 2 terminal l=1u w=r_width
.ends
V1 a 0 .1 AC 1
X1 a 0 0 ppolyf_u
.tran 1n 5n"
        );
        let d = Deck::new(&body);
        let (data, _) = d.run("sim", true);
        let last = data.lines().last().unwrap().split_once(',').unwrap();
        close(last.0.parse().unwrap(), 5e-9);
        close(last.1.parse().unwrap(), -0.1 / 3620.);
        let d = Deck::new(&format!("{body}\n.options trannoise_fmax=1G"));
        let (_, log) = d.run("sim", kf == "0");
        if kf != "0" {
            assert!(
                log.contains("test.sp:5:") && log.contains("resistor model kf="),
                "{log}"
            );
        }
        let loaded = body.replace("X1 a 0", "X1 a b");
        let d = Deck::new(&format!(
            "{loaded}\nRload b 0 1k\n.noise V(b) V1 lin 1 1k 1k"
        ));
        let csv = d.run("noise", true).0;
        let output: f64 = csv
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap();
        let thermal = 4. * 1.380649e-23 * 300.15 * 3620. * 1000. / 4620.;
        let flicker = kf.parse::<f64>().unwrap() * (0.1_f64 / 4620.).powf(1.79) / 1e3
            * (2. * 60. * 60. / 1e-12 + 3500. * 3500. / 1e-11)
            * (1000_f64 / 4620.).powi(2);
        assert!((output / (thermal + flicker) - 1.).abs() < 1e-12);
    }
}

#[test]
fn gf180_model_backed_poly_preserves_bias_temperature_and_parallel_factors() {
    let d = Deck::new(".subckt poly 11 21 r_n=2\n.model film r(tnom=25 tc1=.01 af=1.79 kf=2.4e-23 noise=1)\nRb 11 21 film l=2u w=1u\n+ r='(temper+975)*r_n+100*abs(v(11,21))' m=2\n.ends\nX1 a 0 poly m=3\n.temp 35\nV1 a 0 0\n.dc V1 -2 2 1");
    let data = d.run("dc", true).0;
    assert_eq!(data.lines().count(), 6);
    for row in data.lines().skip(1) {
        let (v, i) = row.split_once(',').unwrap();
        let v: f64 = v.parse().unwrap();
        let expected = -6. * v / ((2020. + 100. * v.abs()) * 1.1);
        assert!(
            (i.parse::<f64>().unwrap() - expected).abs() < 1e-12,
            "{row}"
        );
    }
}

#[test]
fn sky130_poly_and_pwr_use_absolute_base_in_parameters_and_live_expressions() {
    let d = Deck::new(".param l=-4 vc={0.1/pwr(l,0.5)*(1+.01*(temper-30))}\n.temp 40\nV1 a 0 -2\nRend a 0 r={1k*(1+min(abs(v(a,0))-1.7,0.3)*vc+pwr(v(a),3)*.01)}");
    close(d.current(), 2. / (1000. * (1. + 0.3 * 0.055 - 0.08)));
}

#[test]
fn pwr_distinguishes_parameters_from_signed_live_device_laws() {
    let d = Deck::new("V1 a 0 -2\nR1 a 0 r={1k*(3+pwr(v(a),3)*.1)}");
    close(d.current(), 2. / 2200.);
    let d = Deck::new(".param k=pwr(-2,3)\nV1 a 0 -2\nR1 a 0 {1k*(3+k*.1)}");
    close(d.current(), 2. / 3800.);
    let d = Deck::new("V1 a 0 0\nB1 a 0 I={pwr(v(a),-1)+1}\n.dc V1 -2 2 2");
    assert_eq!(
        d.run("dc", true).0.lines().skip(1).collect::<Vec<_>>(),
        ["-2,-0.5", "0,-1", "2,-1.5"]
    );
}

#[test]
fn isolbox_inactive_logarithm_is_not_evaluated_but_active_domain_errors_are_located() {
    let d = Deck::new(".subckt iso p xds=0\n.if xds<0.6\nD1 p 0 small\n.else\nD2 p 0 large\n.endif\n.model small d(level=3 js=1p)\n.model large d(level=3 js=1p bv='10+ln(xds)')\n.ends\nV1 a 0 0.1\nX1 a iso\nX2 a iso xds=1");
    assert!(d.current().is_finite());
    let bad =
        Deck::new(".param xds=0\n.model m d(level=3 js=1p bv='10+ln(xds)')\nV1 a 0 0.1\nD1 a 0 m");
    let log = bad.run("dc", false).1;
    assert!(
        log.contains("test.sp:3:") && log.contains("ln") && log.contains("positive"),
        "{log}"
    );
}

#[test]
fn bjt_flicker_is_only_required_by_noise() {
    let body = "V1 b 0 0 AC 1\n.model q npn(af=1.2 kf=1p)\nQ1 0 b 0 q";
    assert!(Deck::new(body).current().is_finite());
    let noise = format!("{body}\n.noise V(b) V1 lin 1 1k 1k");
    assert!(Deck::new(&noise).current().is_finite());
    Deck::new(&noise).run("noise", true);
    Deck::new(&noise.replace("kf=1p", "kf=0")).run("noise", true);
}

#[test]
fn bjt_xcjc_splits_capacitance_across_base_resistance() {
    for fraction in [0., 0.25, 1.] {
        let d = Deck::new(&format!("V1 b 0 0 AC 1\nQ1 0 b 0 q\n.model q npn(rb=1k cjc=1n xcjc={fraction} af=1)\n.ac lin 1 1meg 1meg"));
        let data = d.run("ac", true).0;
        let row: Vec<f64> = data
            .lines()
            .last()
            .unwrap()
            .split(',')
            .map(|x| x.parse().unwrap())
            .collect();
        let wc = std::f64::consts::TAU * 1e-3;
        let expected = -wc * (1. - fraction + fraction / (1. + (1000. * wc * fraction).powi(2)));
        close(row[2], expected);
    }
    assert!(Deck::new(".model q pnp(xcjc=1.1)\nQ1 a 0 0 q\nV1 a 0 0")
        .run("dc", false)
        .1
        .contains("xcjc"));
}

#[test]
fn gf180_tunneling_scales_with_perimeter_area_temperature_and_copies() {
    for (jtun, side, pj, t) in [
        (0., 2e-6, 2., 27.),
        (1e-6, 2e-6, 3., 50.),
        (1e-6, 0., 0., 27.),
    ] {
        let d = Deck::new(&format!(".options gmin=0 temp={t}\n.model well d(level=3 js=1e-30 jtun={jtun} jtunsw={side} ntun=2 xtitun=-4 keg=.5 eg=1.1)\nV1 a 0 -0.05\nD1 a 0 well area=2 pj={pj} m=3"));
        let ratio: f64 = (t + 273.15) / 300.15;
        let vt: f64 = 2. * (1.380649e-23 / 1.602176634e-19) * (t + 273.15);
        let sat = 3. * (2. * jtun + pj * side) * ((ratio - 1.) * 0.55 / vt - 2. * ratio.ln()).exp();
        close(d.current(), sat * (0.05 / vt).exp_m1());
    }
}

#[test]
fn unsupported_cards_have_actionable_locations() {
    for (body, expected) in [
        (
            ".model m nmos level=3\nM1 a a 0 0 m l=1u w=1u",
            "unsupported MOS level=3",
        ),
        (
            ".model m nmos level=103.6\nM1 a a 0 0 m l=1u w=1u",
            "zams pdk install sg13g2",
        ),
        (
            "M1 a a 0 0 m l=1u w=1u\n.model m psp103va",
            "zams pdk install sg13g2",
        ),
        ("a1 a 0 adc_bridge", "XSPICE devices are unsupported"),
        ("j1 a a 0 jj", "JFET model"),
        (".csparam result=42", "unsupported .csparam"),
    ] {
        let log = Deck::new(&format!("V1 a 0 1\n{body}")).run("dc", false).1;
        assert!(
            log.contains("test.sp:3:") && log.contains(expected),
            "{log}"
        );
        if body.contains("level=3") {
            assert!(
                log.contains("supported levels: 1") && log.contains("54"),
                "{log}"
            );
        }
    }
    let log = Deck::new("V1 a 0 1\n.width out=132\n.plot dc v(a)")
        .run("dc", true)
        .1;
    assert!(
        log.contains("test.sp:3: ignoring .width") && log.contains("test.sp:4: ignoring .plot"),
        "{log}"
    );
}

#[test]
fn mixed_language_unknown_option_has_its_physical_line() {
    let d = Deck::new("");
    d.write("deck/test.sp", "simulator lang=spectre\nV1 (a 0) vsource dc=1\nR1 (a 0) resistor r=1k\nsimulator lang=spice\n.options reltol=1m unknownflag");
    let (data, log) = d.run("dc", false);
    assert!(
        log.contains("test.sp:5: unknown .options name unknownflag"),
        "{log}"
    );
    assert!(data.is_empty());
}

#[test]
fn selected_include_supplies_temperature_list_and_rechecks_device_guards() {
    let d = Deck::new("V1 a 0 1\n.if 1\n.include sweep.inc\n.else\n.dc vx 0 1 1\n.endif\n.if temper<0\nR1 a 0 500\n.else\nR1 a 0 1k\n.endif");
    d.write("deck/sweep.inc", ".dc temp list -20 27 80");
    let rows = d.run("dc", true).0;
    assert_eq!(rows, "temp,i(v1)\n-20,-0.002\n27,-0.001\n80,-0.001\n");
}

#[test]
fn jtunsw_alone_can_supply_a_zero_area_sidewall() {
    let d = Deck::new(".options gmin=0\n.model m d(level=3 js=1p jtunsw=2u ntun=2)\nV1 a 0 -0.05\nD1 a 0 m area=0 pj=2");
    let vt: f64 = 2. * (1.380649e-23 / 1.602176634e-19) * 300.15;
    close(d.current(), 4e-6 * (0.05 / vt).exp_m1());
}
