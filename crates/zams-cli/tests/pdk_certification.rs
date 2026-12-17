//! Live ngspice-47 comparisons using the installed PDK bundle. Run with
//! `cargo test --offline -p zams-cli --test pdk_certification -- --nocapture`.
//! Set ZAMS_OSDI_DIR to the bundle root. SKY130 uses Berkeley BSIM4
//! against ngspice's native BSIM4 throughout.
#[path = "silicon_corpus/foundry.rs"]
mod foundry;
#[path = "../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../../zams-solve/tests/support/tier2.rs"]
mod tier2;

#[cfg(unix)]
use std::os::unix::fs::symlink as symlink_dir;
#[cfg(windows)]
use std::os::windows::fs::symlink_dir;
use std::{
    fmt::Write as _,
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
    sync::OnceLock,
};

const PYTHON: &str = if cfg!(windows) { "python" } else { "python3" };

fn root() -> &'static Path {
    static ROOT: OnceLock<PathBuf> = OnceLock::new();
    ROOT.get_or_init(|| {
        let path = zams_cli::env_compat::osdi_dir(None).unwrap();
        std::path::absolute(path).unwrap()
    })
}
const IHP: &str = "pdk_models/ihp-sg13g2-models/models";
const SKY: &str = "pdk_models/sky130-models";
const SKY130_LNA_INPUTS: &[&str] = &[
    if cfg!(windows) {
        "local/bin/ngspice.exe"
    } else {
        "local/bin/ngspice"
    },
    "pdk_manifest.json",
    "pdk_models/sky130-models/models/parameters/lod.spice",
];
const VOLTAGE_LIMIT: f64 = 2e-3;
const RELATIVE_LIMIT: f64 = 0.005;

fn library(name: &str) -> PathBuf {
    root().join(format!("osdi/{name}.osdi"))
}

fn verify_manifest(bundle: &Path) -> Output {
    Command::new(crate::PYTHON)
        .arg(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/pdk/verify_manifest.py"
        ))
        .arg(bundle)
        .args(gate1::LIBRARIES)
        .output()
        .unwrap()
}

fn certification_available(path: &Path, explicitly_selected: bool) -> bool {
    explicitly_selected || path.try_exists().unwrap()
}

static ECL_INSTALLED: OnceLock<bool> = OnceLock::new();

struct Bench(PathBuf);

// Both CLI processes read the same immutable deck and write to separate pipes.
fn thread_pair<T: Send>(run: impl Fn(&'static str) -> T + Sync) -> (T, T) {
    std::thread::scope(|scope| {
        let parallel = scope.spawn(|| run("20"));
        (run("1"), parallel.join().unwrap())
    })
}

impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

impl Bench {
    fn scratch() -> Self {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!(
            "pdk-cert-{}-{}",
            std::process::id(),
            std::thread::current().name().unwrap().replace("::", "-")
        ));
        fs::create_dir(&dir).unwrap();
        Self(dir)
    }

    fn ngspice(&self) -> Command {
        let bundled = zams_cli::env_compat::bundled_ngspice(root());
        let mut command = if bundled.try_exists().unwrap() {
            Command::new(bundled)
        } else {
            Command::new("ngspice")
        };
        command.current_dir(&self.0);
        zams_cli::env_compat::set_child_temp_dir(&mut command, &self.0);
        command
    }

    fn installed() -> Option<Self> {
        let bench = Self::models()?;
        assert!(bench.has_ngspice47(), "expected ngspice-47");
        Some(bench)
    }

    fn has_ngspice47(&self) -> bool {
        static AVAILABLE: OnceLock<bool> = OnceLock::new();
        *AVAILABLE.get_or_init(|| {
            let version = match self.ngspice().arg("--version").output() {
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => return false,
                result => success(result.unwrap()),
            };
            let supported = version.split_whitespace().any(|s| s == "ngspice-47");
            assert!(
                supported || !zams_cli::env_compat::bundled_ngspice(root()).exists(),
                "{version}"
            );
            supported
        })
    }

    fn models() -> Option<Self> {
        if !certification_available(root(), zams_cli::env_compat::OSDI_DIR.get().is_some()) {
            eprintln!("skipping live certification: no OSDI bundle installed");
            return None;
        }
        let bench = Self::scratch();
        ECL_INSTALLED.get_or_init(|| success(verify_manifest(root())).trim() == "installed");
        // ngspice pre_osdi treats quotes as part of the filename. Use a relative
        // path in the decks so installations with spaces work in both engines.
        symlink_dir(root(), bench.0.join("bundle")).unwrap();
        Some(bench)
    }

    // Each case writes fixed filenames in its own directory. Join in input
    // order so comparisons and diagnostics never depend on completion order.
    fn parallel_cases<R: Send>(
        &self,
        count: usize,
        run: impl Fn(&Bench, usize) -> R + Sync,
    ) -> Vec<R> {
        const WORKERS: usize = 4;
        let mut results = Vec::with_capacity(count);
        for start in (0..count).step_by(WORKERS) {
            std::thread::scope(|scope| {
                let mut jobs = Vec::new();
                for i in start..count.min(start + WORKERS) {
                    let run = &run;
                    jobs.push(scope.spawn(move || {
                        let dir = self.0.join(format!("case-{i}"));
                        fs::create_dir(&dir).unwrap();
                        let bench = Bench(dir);
                        symlink_dir(root(), bench.0.join("bundle")).unwrap();
                        run(&bench, i)
                    }));
                }
                results.extend(jobs.into_iter().map(|job| job.join().unwrap()));
            });
        }
        results
    }

    fn bsim4(&self) -> PathBuf {
        if *ECL_INSTALLED.get().unwrap() {
            return library("bsim4_ecl");
        }
        // The offline builder checks the archive, ABI and individual source hashes.
        static ECL: OnceLock<Vec<u8>> = OnceLock::new();
        let dest = self.0.join("bsim4_ecl.osdi");
        let bytes = ECL.get_or_init(|| {
            success(
                Command::new(crate::PYTHON)
                    .arg(concat!(
                        env!("CARGO_MANIFEST_DIR"),
                        "/../zams-osdi/pdk/prepare_bsim4_ecl.py"
                    ))
                    .args([root(), &dest])
                    .output()
                    .unwrap(),
            );
            fs::read(&dest).unwrap()
        });
        if !dest.exists() {
            fs::write(&dest, bytes).unwrap();
        }
        dest
    }

    // Project the foundry index onto the two cell families shipped in the bundle.
    // Preserve the section boundaries and relative include paths for both engines.
    fn sky130_index(&self) {
        let index =
            fs::read_to_string(root().join(format!("{SKY}/models/sky130.lib.spice"))).unwrap();
        let mut lib = String::new();
        for corner in ["tt", "ss", "ff"] {
            let start = format!(".lib {corner}\n");
            let (_, section) = index.split_once(&start).unwrap();
            let (section, _) = section.split_once(".endl").unwrap();
            writeln!(
                lib,
                "{start}.include bundle/{SKY}/models/parameters/lod.spice"
            )
            .unwrap();
            for line in section.lines() {
                if line.contains("/nfet_01v8/") || line.contains("/pfet_01v8/") {
                    let path = line.replace("../cells/", &format!("bundle/{SKY}/cells/"));
                    writeln!(lib, "{path}").unwrap();
                }
            }
            writeln!(lib, ".endl {corner}").unwrap();
        }
        fs::write(self.0.join("sky130.lib.spice"), lib).unwrap();
    }

    fn replay(&self, action: &str, lib: &Path, probe: &str) -> Output {
        let (one, many) =
            thread_pair(|threads| self.cli_with(action, lib, probe, &["--threads", threads]));
        assert!(
            many.status.success(),
            "{}",
            String::from_utf8_lossy(&many.stderr)
        );
        assert!(
            one.stdout == many.stdout && one.stderr == many.stderr,
            "{action} differs at 1/20 threads"
        );
        one
    }

    fn cli(&self, action: &str, lib: &Path, probes: &str) -> Output {
        self.cli_with(action, lib, probes, &[])
    }

    fn cli_with(&self, action: &str, lib: &Path, probes: &str, flags: &[&str]) -> Output {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.arg(action);
        if !probes.is_empty() {
            cmd.args(["--probe", probes]);
        }
        cmd.current_dir(&self.0)
            .args(["--netlist", "dut.sp", "--osdi"])
            .arg(lib)
            .args(flags)
            .output()
            .unwrap()
    }

    // Give ngspice the original includes, wrappers and geometry. In
    // particular ngspice resolves Sky130 bins with its own native BSIM4.
    fn reference(&self, body: &str, lib: Option<&str>, controls: &str) {
        let preload = lib
            .map(|name| format!("pre_osdi ./bundle/osdi/{name}.osdi\n"))
            .unwrap_or_default();
        let deck = format!("{body}\n.control\n{preload}set numdgt=17\nset wr_singlescale\n{controls}\nquit\n.endc\n.end\n");
        fs::write(self.0.join("reference.sp"), deck).unwrap();
        // ngspice may exit successfully after a failed analysis. Never let a
        // preceding batch supply this run's data.
        for file in ["dc.dat", "ac.dat", "wave.dat"] {
            fs::write(self.0.join(file), "").unwrap();
        }
        let out = self
            .ngspice()
            .args(["-b", "reference.sp"])
            .output()
            .unwrap();
        let log = format!(
            "{}{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(
            out.status.success()
                && !log.to_ascii_lowercase().contains("error")
                && !log.contains("aborted"),
            "{log}"
        );
    }

    fn verify(&self, lib: &str, circuit: &str, lo: f64, hi: f64) {
        let step = (hi - lo) / 4.;
        let sweep = format!("dc Vin {lo} {hi} {step}");
        let body = format!("PDK {lib}\n{circuit}\nVin in 0 PWL(0 {lo} 100p {lo} 500p {hi} 700p {hi} 950p {lo})\n.options temp=27 tnom=27 method=trap reltol=1e-5");
        let native = lib == "bsim4_ecl";
        let reference = if native {
            body.replace("dut bsim4_ecl", "dut nmos level=54")
                .replace("\nN1 ", "\nM1 ")
        } else {
            body.clone()
        };
        self.reference(&reference, (!native).then_some(lib), &format!("{sweep}\nwrdata dc.dat v(out)\ntran 10p 1n 0 0.5p\nlinearize v(out) i(vsense)\nwrdata wave.dat v(out) i(vsense)"));
        fs::write(
            self.0.join("dut.sp"),
            format!("{body}\n.{sweep}\n.tran 10p 1n 0 1p\n.end\n"),
        )
        .unwrap();
        let dut = if native { self.bsim4() } else { library(lib) };
        let dc = cli_rows(self.cli("dc", &dut, "v(out)"), "source_value,v(out)");
        let expected = self.data("dc.dat", 2);
        assert_eq!((dc.len(), expected.len()), (5, 5));
        for (i, (got, want)) in dc.iter().zip(expected).enumerate() {
            let bias = lo + i as f64 * step;
            for axis in [got[0], want[0]] {
                assert!(
                    (axis - bias).abs() < 1e-12,
                    "incorrect DC bias {axis} vs {bias}"
                );
            }
            let error = (got[1] - want[1]).abs();
            assert!(
                error <= VOLTAGE_LIMIT && error <= RELATIVE_LIMIT * want[1].abs(),
                "{lib} DC at {bias} V: {} vs {} V",
                got[1],
                want[1]
            );
        }

        let wave = cli_rows(
            self.cli("sim", &dut, "v(out),i(vsense)"),
            "time_s,v(out),i(vsense)",
        );
        self.compare_wave(lib, &wave);
    }

    fn passive(&self, body: &str, lib: Option<&str>, dc_open: bool) -> String {
        let simulate = |body: &str, cards: &str, controls: &str| {
            self.reference(body, lib, controls);
            fs::write(self.0.join("dut.sp"), format!("{body}\n{cards}\n.end\n")).unwrap();
        };
        let rows = |action, probe, header| {
            let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
            cmd.current_dir(&self.0)
                .args([action, "--netlist", "dut.sp", "--probe", probe]);
            if let Some(lib) = lib {
                cmd.arg("--osdi").arg(library(lib));
            }
            cli_rows(cmd.output().unwrap(), header)
        };
        let sweep = "ac dec 1 1meg 10g";
        simulate(
            &format!("{body}\nVin out 0 DC 1 AC 1"),
            &format!(".op\n.{sweep}"),
            &format!("op\nwrdata dc.dat i(vin)\n{sweep}\nwrdata ac.dat i(vin)"),
        );
        // Both engines report the current into a 1 V source, i.e. -Y.
        let dc = rows("dc", "i(vin)", "i(vin)");
        let ng = self.data("dc.dat", 2);
        assert_eq!((dc.len(), ng.len()), (1, 1));
        let dc_error = (dc[0][0] - ng[0][1]).abs();
        let dc_ref = ng[0][1].abs();
        if !dc_open {
            assert!(
                dc_ref > 0. && dc_error <= RELATIVE_LIMIT * dc_ref,
                "{body} DC: {dc:?} {ng:?}"
            );
        } else {
            // At steady state the ideal dielectric is an open circuit.
            assert!(
                dc[0][0].abs() <= 1e-14 && dc_ref <= 1e-14,
                "{body} DC: {dc:?} {ng:?}"
            );
        }
        let ac = rows(
            "ac",
            "i(vin)",
            "frequency_hz,real(i(vin)),imag(i(vin)),magnitude,phase_deg",
        );
        let ng = self.data("ac.dat", 3);
        assert_eq!((ac.len(), ng.len()), (5, 5));
        let mut ac_max: f64 = 0.;
        for (got, want) in ac.iter().zip(ng) {
            assert!((got[0] - want[0]).abs() < 1e-12 * want[0]);
            let error = (got[1] - want[1]).hypot(got[2] - want[2]) / want[1].hypot(want[2]);
            assert!(error <= RELATIVE_LIMIT, "{body} AC: {got:?} {want:?}");
            ac_max = ac_max.max(error);
        }
        let drive =
            "Vin in 0 PWL(0 0 100p 0 500p 1 700p 1 950p 0)\nRfeed in out 1k\nCload out 0 50f";
        simulate(
            &format!("{body}\n{drive}"),
            ".tran 10p 1n 0 1p",
            "tran 10p 1n 0 0.5p\nlinearize v(out)\nwrdata wave.dat v(out)",
        );
        let wave = rows("sim", "v(out)", "time_s,v(out)");
        let ng = self.data("wave.dat", 2);
        assert_eq!((wave.len(), ng.len()), (100, 101));
        assert!(
            ng.iter().any(|p| p[1] > 0.1),
            "{body}: insufficient transient swing"
        );
        let mut tran_max: f64 = 0.;
        for (got, want) in wave.iter().zip(&ng[1..]) {
            assert!((got[0] - want[0]).abs() < 1e-21);
            let error = (got[1] - want[1]).abs();
            assert!(error <= VOLTAGE_LIMIT, "{body} transient: {got:?} {want:?}");
            tran_max = tran_max.max(error);
        }
        let title = body.lines().next().unwrap();
        format!("{title} DC error {dc_error:e} S (reference {dc_ref:e} S), max relative AC error {ac_max:e}, max transient error {tran_max:e} V")
    }

    fn data(&self, file: &str, columns: usize) -> Vec<Vec<f64>> {
        fs::read_to_string(self.0.join(file))
            .unwrap()
            .lines()
            .map(|l| numbers(l.split_whitespace(), columns))
            .collect()
    }

    fn compare_wave(&self, lib: &str, wave: &[Vec<f64>]) {
        let reference = self.data("wave.dat", 3);
        assert_eq!(
            (wave.len(), reference.len()),
            (100, 101),
            "incomplete transient"
        );
        assert_eq!(reference[0][0], 0.);

        // Normalize current errors to the reference peak so that zero
        // crossings have a well-defined tolerance.
        let peak_current = reference[1..].iter().map(|r| r[2].abs()).fold(0., f64::max);
        assert!(peak_current > 0., "{lib} has zero reference current");
        let mut min = f64::INFINITY;
        let mut max = f64::NEG_INFINITY;
        for (i, (got, want)) in wave.iter().zip(&reference[1..]).enumerate() {
            let time = (i + 1) as f64 * 10e-12;
            for t in [got[0], want[0]] {
                assert!(
                    (t - time).abs() < 1e-21,
                    "invalid time {t:e}, expected {time:e}"
                );
            }
            let (v, ng) = (got[1], want[1]);
            assert!(
                (v - ng).abs() <= VOLTAGE_LIMIT,
                "{lib} at {time:e} s: {v} vs {ng} V"
            );
            assert!(
                (got[2] - want[2]).abs() <= RELATIVE_LIMIT * peak_current,
                "{lib} at {time:e} s: {} vs {} A (peak {peak_current:e} A)",
                got[2],
                want[2]
            );
            min = min.min(ng);
            max = max.max(ng);
        }
        assert!(
            max - min > 0.01,
            "{lib} has insufficient output swing: {min}..{max} V"
        );
    }
}

fn success(out: Output) -> String {
    assert!(
        out.status.success(),
        "{}\n{}",
        String::from_utf8_lossy(&out.stderr),
        String::from_utf8_lossy(&out.stdout)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn numbers<'a>(fields: impl Iterator<Item = &'a str>, columns: usize) -> Vec<f64> {
    let row: Vec<f64> = fields.map(|v| v.parse().unwrap()).collect();
    assert_eq!(row.len(), columns);
    assert!(row.iter().all(|x| x.is_finite()), "{row:?}");
    row
}

fn cli_rows(out: Output, header: &str) -> Vec<Vec<f64>> {
    let stdout = success(out);
    assert!(
        !stdout.contains("OSDI: Fatal:"),
        "fatal compact-model diagnostic: {stdout}"
    );
    // Some native models write setup diagnostics to stdout.
    let mut lines = stdout.lines().skip_while(|l| *l != header);
    assert_eq!(lines.next(), Some(header), "{stdout}");
    lines
        .map(|l| numbers(l.split(','), header.split(',').count()))
        .collect()
}

#[test]
fn only_an_absent_default_bundle_skips_live_certification() {
    let b = Bench::scratch();
    let bundle = b.0.join("osdi");
    assert!(!certification_available(&bundle, false));
    assert!(certification_available(&bundle, true));
    fs::create_dir(&bundle).unwrap();
    assert!(certification_available(&bundle, false));
    let result = verify_manifest(&bundle);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stderr).contains("pdk_manifest.json"));
}

#[test]
fn tier2_rejects_missing_and_legacy_bundles() {
    let test = "rf::sky130_lna";
    tier2::assert_missing_bundle_fails(test);
    let b = Bench::scratch();
    tier2::assert_rejected(test, &b.0, "missing bundle input");
    for input in SKY130_LNA_INPUTS {
        let file = b.0.join(input);
        fs::create_dir_all(file.parent().unwrap()).unwrap();
        fs::write(file, "fixture").unwrap();
    }
    fs::create_dir(b.0.join("osdi")).unwrap();
    let retired = b.0.join("osdi/bsim4.osdi");
    fs::write(&retired, "").unwrap();
    tier2::assert_rejected(test, &b.0, "found legacy artifact");
    fs::remove_file(retired).unwrap();
    for separator in ['-', '_'] {
        let legacy = b.0.join(format!("pdk_models/VA{separator}Models"));
        fs::create_dir(&legacy).unwrap();
        tier2::assert_rejected(test, &b.0, "found legacy artifact");
        fs::remove_dir(legacy).unwrap();
    }
}

#[test]
fn certification_rejects_missing_manifest_and_hash_mismatch_in_selected_bundle() {
    let b = Bench::scratch();
    let run = || {
        Command::new(std::env::current_exe().unwrap())
            .env("ZAMS_OSDI_DIR", &b.0)
            .args(["--exact", "gate1::bsim4_zero_bias_junctions", "--nocapture"])
            .output()
            .unwrap()
    };
    let failure = |out: Output, file: &Path, message: &str| {
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success()
                && error.contains(file.to_str().unwrap())
                && error.contains(message),
            "{error}"
        );
    };
    let manifest = b.0.join("pdk_manifest.json");
    failure(run(), &manifest, "missing PDK manifest");
    let entries: Vec<_> = gate1::LIBRARIES
        .iter()
        .map(|file| format!(r#"{{"file":"{file}","sha256":"{}"}}"#, "0".repeat(64)))
        .collect();
    fs::write(
        &manifest,
        format!(r#"{{"osdi_libraries":[{}]}}"#, entries.join(",")),
    )
    .unwrap();
    fs::create_dir(b.0.join("osdi")).unwrap();
    let bad = b.0.join("osdi").join(gate1::LIBRARIES[0]);
    fs::write(&bad, "corrupt").unwrap();
    failure(run(), &bad, "SHA-256 mismatch");

    let ecl = b.0.join("osdi").join("bsim4_ecl.osdi");
    fs::write(&ecl, "corrupt").unwrap();
    let mut entries = entries;
    entries.sort_by_key(|e| !e.contains("bsim4_ecl"));
    fs::write(
        &manifest,
        format!(r#"{{"osdi_libraries":[{}]}}"#, entries.join(",")),
    )
    .unwrap();
    failure(run(), &ecl, "SHA-256 mismatch");
}

#[test]
fn ngspice_uses_the_bench_scratch_directory_for_temporary_files() {
    let b = Bench::scratch();
    let cmd = b.ngspice();
    let keys: &[&str] = if cfg!(windows) {
        &["TMPDIR", "TMP", "TEMP"]
    } else {
        &["TMPDIR"]
    };
    for &key in keys {
        let (_, path) = cmd.get_envs().find(|(k, _)| *k == key).unwrap();
        assert_eq!(Path::new(path.unwrap()), b.0);
    }
    fs::File::create(b.0.join("writable")).unwrap();
}

mod margin {
    use super::*;

    fn run(b: &Bench, lib: &Path, axes: &[&str]) -> Output {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        cmd.current_dir(&b.0)
            .args(["margin", "--netlist", "dut.sp", "--osdi"])
            .arg(lib)
            .args([
                "--vdiff",
                "a,b",
                "--strobe",
                "200e-12",
                "--threshold",
                "0.01",
                "--workers",
                "2",
                "--out-witness",
                "witness.sp",
                "--verify-ngspice",
            ]);
        for axis in axes {
            cmd.args(["--axis", axis]);
        }
        cmd.output().unwrap()
    }

    // Reopen the published witness in fresh ngspice processes. Only its scale changes.
    fn verify(b: &Bench, lib: &Path, axes: &[&str]) -> String {
        let report = success(run(b, lib, axes));
        assert!(report.contains(&format!("parameters={} ", 2 * axes.len())));
        let witness = fs::read_to_string(b.0.join("witness.sp")).unwrap();
        for (scale, sign) in [(0., -1.), (0.95, -1.), (1., 1.)] {
            fs::write(
                b.0.join("replay.sp"),
                witness.replace(
                    ".param margin_scale=1\n",
                    &format!(".param margin_scale={scale}\n"),
                ),
            )
            .unwrap();
            let log = success(b.ngspice().args(["-b", "replay.sp"]).output().unwrap());
            let sample: f64 = log
                .lines()
                .find_map(|l| l.strip_prefix("margin_sample = "))
                .unwrap()
                .trim()
                .parse()
                .unwrap();
            assert!(sign * sample > 0., "{scale}x: {sample:e} V");
        }
        witness
    }

    #[test]
    fn sky130_model_axes_cold_replay() {
        let Some(b) = Bench::installed() else { return };
        fs::write(
            b.0.join("dut.sp"),
            include_str!("analysis/margin_sky130.sp"),
        )
        .unwrap();
        let witness = verify(&b, &b.bsim4(), &["vth0:model=0.01", "u0:model=0.001"]);
        let deck = zams_solve::parse_spice_str(&witness, None).unwrap();
        let devices: Vec<_> = deck.elements().iter().filter(|e| e.kind == 'm').collect();
        assert_eq!(devices.len(), 2);
        assert_ne!(devices[0].args[0], devices[1].args[0]);
        for key in ["vth0", "u0"] {
            let values = devices
                .iter()
                .map(|e| {
                    deck.models[&e.args[0]]
                        .numeric
                        .iter()
                        .find(|(name, _)| name == key)
                        .unwrap()
                        .1
                })
                .collect::<Vec<_>>();
            assert_ne!(values[0], values[1]);
        }
    }

    fn matched_pair(b: &Bench, model: &str, pins_and_card: &str, gate: &str) {
        fs::write(
            b.0.join("dut.sp"),
            format!(
                "Matched {model} pair
.model dut {model}
Vdd dd 0 1.2
Vg g 0 {gate}
Ra dd a 2k
Rb dd b 2k
Ca a 0 20f
Cb b 0 20f
Na a {pins_and_card}
Nb b {pins_and_card}
.tran 1p 200p
.end"
            ),
        )
        .unwrap();
    }

    #[test]
    fn unmatched_wrong_scope_and_aliased_axes_preserve_witness() {
        let Some(b) = Bench::installed() else { return };
        matched_pair(&b, "psp103va", "g 0 0 dut", "1.0");
        fs::write(b.0.join("witness.sp"), "previous witness").unwrap();
        for (axes, message) in [
            (["delvto=0.01", "oops:model=1"], "parameter oops"),
            (["delvto=0.01", "vfbo=0.01"], "Instance parameter vfbo"),
            (["tr:model=1", "tref:model=1"], "duplicate --axis"),
            (["w=1e-9", "W=2e-9"], "duplicate --axis"),
        ] {
            let result = run(&b, &library("psp103"), &axes);
            assert!(!result.status.success());
            let stderr = String::from_utf8_lossy(&result.stderr);
            assert!(stderr.contains(message), "{stderr}");
            assert_eq!(
                fs::read_to_string(b.0.join("witness.sp")).unwrap(),
                "previous witness"
            );
        }
    }

    #[test]
    fn finfet_and_vbic_native_defaults_cold_replay() {
        let Some(b) = Bench::installed() else { return };
        matched_pair(&b, "bsimcmg_va", "g 0 0 0 dut", "0.9");
        verify(&b, &library("bsimcmg"), &["phig:model=0.01"]);
        matched_pair(&b, "vbic13_4t", "g 0 0 dut", "0.735");
        verify(&b, &library("vbic_1p3"), &["is:model=5e-18"]);
    }

    #[test]
    fn psp103_instance_axes_cold_replay() {
        let Some(b) = Bench::installed() else { return };
        matched_pair(
            &b,
            "psp103va swgeo=1 vfbo=-0.95 uo=0.05",
            "g 0 0 dut w=2u l=0.5u",
            "PWL(0 0.85 200p 1.05)",
        );
        let witness = verify(&b, &library("psp103"), &["delvto=0.002", "factuo=0.01"]);
        assert_eq!(
            witness.lines().filter(|s| s.starts_with(".model ")).count(),
            1
        );
    }
}

mod gate1 {
    use super::*;

    #[test]
    fn level_54_matches_direct_ecl_with_si_binning() {
        let Some(b) = Bench::installed() else { return };
        let lib = b.bsim4();
        let run = |model: &str, kind: char, binunit: u8| {
            let deck = format!("BSIM4 routing\nVd d 0 1\nVg g 0 1\n{kind}1 d g 0 0 dut l=1u w=10u\n.model dut {model} binunit={binunit} vth0=0.5 lvth0=1e-7\n.end\n");
            fs::write(b.0.join("dut.sp"), deck).unwrap();
            let rows = cli_rows(b.cli("dc", &lib, "i(vd)"), "i(vd)");
            rows[0][0]
        };
        let routed = run("nmos level=54", 'M', 2);
        let direct = run("bsim4_ecl type=1", 'N', 2);
        assert!((routed / direct - 1.).abs() < 1e-12);
        // At L=1 um, SI binning adds 0.1 V to VTH0.
        assert!((routed / run("nmos level=54", 'M', 1) - 1.).abs() > 0.1);
    }

    #[test]
    fn gm_id_bsim4_schema() {
        let Some(b) = Bench::models() else { return };
        success(
            Command::new(crate::PYTHON)
                .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/schema_v1"))
                .args([
                    "-I",
                    "-B",
                    "contract.py",
                    env!("CARGO_BIN_EXE_zams"),
                    "gm-id",
                ])
                .arg(b.bsim4())
                .output()
                .unwrap(),
        );
    }

    #[test]
    fn bsim4_zero_bias_junctions() {
        use zams_osdi::{abi::ANALYSIS_TRAN, OsdiLibrary, ParamScope};
        let Some(b) = Bench::installed() else { return };
        let lib = unsafe { OsdiLibrary::load(b.bsim4()) }.unwrap();
        for polarity in [-1, 1] {
            let mut builder = lib.instance("bsim4_ecl").unwrap();
            builder
                .set_int_param(ParamScope::Model, "type", polarity)
                .unwrap();
            for (key, value) in [("as", 4e-12), ("ad", 1e-12)] {
                builder
                    .set_real_param(ParamScope::Instance, key, value)
                    .unwrap();
            }
            let mut device = builder.setup(320., &[0, 1, 2, 3], 4).unwrap();
            let initial = device.snapshot();
            for contact in [0, 2] {
                // Zero one junction at a time, with the other reverse biased.
                let mut bias = vec![0.; device.active_nodes()];
                bias[2 - contact] = f64::from(polarity) * 0.4;
                bias[1] = f64::from(polarity) * 0.9;
                device.restore(&initial).unwrap();
                let out = device.eval(&bias, 0., ANALYSIS_TRAN).unwrap();
                let stamped: f64 = out
                    .scatter
                    .jacobian
                    .iter()
                    .zip(out.jq)
                    .filter(|(&entry, _)| entry == (contact as u32, contact as u32))
                    .map(|(_, c)| c)
                    .sum();
                let [plus, minus] = [1e-6, -1e-6].map(|v| {
                    device.restore(&initial).unwrap();
                    bias[contact] = v;
                    device.eval(&bias, 0., ANALYSIS_TRAN).unwrap().q[contact]
                });
                let fd = (plus - minus) / 2e-6;
                assert!(
                    (stamped - fd).abs() <= 1e-19 + 1e-3 * fd.abs(),
                    "type={polarity} terminal={contact}: stamp {stamped:e}, FD {fd:e}"
                );
            }
        }
    }

    // Each transistor drives a loaded drain/collector. For two-terminal
    // devices and varactors the series resistor converts I or dQ/dt to V.
    macro_rules! models {
        ($( $name:ident: $file:literal, $model:literal, $instance:literal, $load:expr, $lo:expr, $hi:expr; )*) => {
            pub(super) const LIBRARIES: &[&str] = &[$(concat!($file, ".osdi")),*];
            $(
            #[test]
            fn $name() {
                let Some(b) = Bench::installed() else { return };
                b.verify($file, &format!(".model dut {}\nN1 {}\n{}", $model, $instance, $load), $lo, $hi);
            }
        )*};
    }
    const ACTIVE: &str = "Vsense dd 0 1.5\nRload dd out 1k\nCload out 0 50f";
    const SERIES: &str = "Vsense in supply 0\nRload supply out 2k";
    models! {
        asmhemt: "asmhemt", "asmhemt", "out in 0 0 0 dut", ACTIVE, -2., 0.;
        bsim4: "bsim4_ecl", "bsim4_ecl tnom=27", "out in 0 0 dut l=1u w=10u", ACTIVE, 0.6, 1.2;
        bsimbulk: "bsimbulk", "bsimbulk", "out in 0 0 0 dut", ACTIVE, 0.6, 1.2;
        bsimcmg: "bsimcmg", "bsimcmg_va", "out in 0 0 0 dut", ACTIVE, 0.6, 1.2;
        bsimsoi: "bsimsoi", "bsimsoi_va", "out in 0 0 dut", ACTIVE, 0.6, 1.2;
        hicum: "hicumL2", "hicumL2va", "out in 0 0 0 dut", ACTIVE, 0.68, 0.78;
        juncap200: "juncap200", "JUNCAP200", "out 0 dut ab=1e-10", SERIES, 0.3, 1.2;
        mextram505: "mextram505", "bjt505_va", "out in 0 0 dut", ACTIVE, 0.68, 0.78;
        mosvar: "mosvar", "mosvar", "out 0 0 dut l=0.6u w=5u", SERIES, 0.3, 1.2;
        psp103: "psp103", "PSP103VA", "out in 0 0 dut w=1u l=130n", ACTIVE, 0.6, 1.2;
        psp103_nqs: "psp103_nqs", "PSPNQS103VA swnqs=1", "out in 0 0 dut w=1u l=130n", ACTIVE, 0.6, 1.2;
        psp103t: "psp103t", "PSP103TVA rtho=1e4 ctho=1e-13", "out in 0 0 theta dut w=1u l=130n", ACTIVE, 0.6, 1.2;
        r3_cmc: "r3_cmc", "r3_cmc", "out 0 0 0 dut l=5u w=1u", SERIES, 0.3, 1.2;
        resistor: "resistor", "va_res", "out 0 dut r=2k", SERIES, 0.3, 1.2;
        vbic: "vbic_1p3", "vbic13_4t", "out in 0 0 dut", ACTIVE, 0.68, 0.78;
    }
}

mod gate2 {
    use super::*;

    fn cmos(voltage: &str, rail: f64, length: &str) {
        let Some(b) = Bench::installed() else { return };
        for corner in ["tt", "ss", "ff"] {
            eprintln!("SG13G2 {voltage} {corner}");
            let circuit = format!(
                ".lib bundle/{IHP}/cornerMOS{voltage}.lib mos_{corner}
Vsense dd 0 {rail}
Xp out in dd dd sg13_{voltage}_pmos w=2u l={length}
Xn out in 0 0 sg13_{voltage}_nmos w=1u l={length}
Rload dd out 20k
Cload out 0 20f"
            );
            b.verify("psp103", &circuit, 0.2, rail);
        }
    }
    #[test]
    fn lv_cmos() {
        cmos("lv", 1.2, "130n");
    }
    #[test]
    fn hv_cmos() {
        cmos("hv", 3.3, "450n");
    }
    #[test]
    fn npn13g2() {
        let Some(b) = Bench::installed() else { return };
        for cell in ["npn13G2", "npn13G2l", "npn13G2v"] {
            let circuit = format!(
                ".lib bundle/{IHP}/cornerHBT.lib hbt_typ
X1 out in 0 0 {cell}
Vsense dd 0 1.2
Rload dd out 1k
Cout out 0 50f"
            );
            b.verify("vbic_1p3", &circuit, 0.73, 0.82);
        }
    }

    #[test]
    fn scale_preserves_native_osdi_geometry() {
        let Some(b) = Bench::installed() else { return };
        let circuit = ".option scale=1u
.model dut psp103va
N1 out in 0 0 dut w=1u l=130n
Vsense dd 0 1.5
Rload dd out 1k
Cload out 0 50f";
        b.verify("psp103", circuit, 0.6, 1.2);
    }

    #[test]
    fn r3_cmc() {
        let Some(b) = Bench::installed() else { return };
        let circuit = format!(
            ".lib bundle/{IHP}/cornerRES.lib res_typ
X1 out 0 0 rsil l=5u m=2
Vsense in supply 0\nRload supply out 100"
        );
        b.verify("r3_cmc", &circuit, 0.3, 1.2);
    }

    #[test]
    fn sg13g2_capacitor_ic_reference_export() {
        let Some(b) = Bench::installed() else { return };
        let deck = format!(
            "IHP capacitor ICs
.lib bundle/{IHP}/cornerCAP.lib cap_typ
Xrf out ret 0 cap_rfcmim ic=0.2
Xpar out ret cparasitic c=50f ic=0.3
Xmim out ret cap_cmim ic=0.4
Vret ret 0 0.1
Vin in 0 PWL(0 0 1p 0 8p 1)
Rfeed in out 1k
.tran 1p 20p 0 0.05p
.end"
        );
        fs::write(b.0.join("dut.sp"), deck).unwrap();
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .args([
                "sim",
                "--netlist",
                "dut.sp",
                "--probe",
                "v(out)",
                "--verify-ngspice",
                "--atol",
                "2e-3",
            ])
            .output()
            .unwrap();
        let log = String::from_utf8_lossy(&out.stderr);
        for ic in ["2e-1", "3e-1", "4e-1"] {
            assert!(
                log.contains(&format!("capacitor ic={ic} is unused")),
                "{log}"
            );
        }
        let rows = cli_rows(out, "time_s,v(out)");
        assert_eq!(rows.len(), 20);
        assert!(rows.last().unwrap()[1] > 0.05);
    }

    #[test]
    fn sg13g2_passive_corners_and_geometry() {
        let Some(b) = Bench::installed() else { return };
        // IHP-Open-PDK e73adb4045731ddec21634146d536380057f6a26, including
        // both uninstantiated MoM wrappers pulled in by capacitors_mod.lib.
        for (file, hash) in [
            (
                "cornerRES.lib",
                "e0432415be26b0e530ea1acea44000c42d65904b406955464e4a7f97e95bfa2c",
            ),
            (
                "resistors_mod.lib",
                "b79812f31c7b757013a872fe419ad8c1cea3416f77f82826ac3ba34a4506e60d",
            ),
            (
                "cornerCAP.lib",
                "4fc4a0f17ca2aef66ca38c2d2e7cead3307b69508d304ed073129565ec1c3e56",
            ),
            (
                "capacitors_mod.lib",
                "ff9eb4cc9fdccc0645d9db0bd37e25e9fee2a633765910a7f55ac2084c49695f",
            ),
            (
                "cap_cmomi.lib",
                "ae6270ea4abf6ad409065d6d24df2a9aa5b121cba3d6facbc14d6a3ceb7b424f",
            ),
            (
                "cap_cmomf.lib",
                "410001def252a236f221442efcea6353874d1614db593db4142ea3b8a499a207",
            ),
        ] {
            verify_ihp_file(file, hash);
        }
        let mut cases = Vec::new();
        for corner in ["typ", "bcs", "wcs"] {
            for cell in ["rppd", "rhigh", "cap_cmim"] {
                let cap = cell == "cap_cmim";
                let (lib, section, pins, osdi) = if cap {
                    ("cornerCAP.lib", "cap", "out 0", None)
                } else {
                    ("cornerRES.lib", "res", "out 0 0", Some("r3_cmc"))
                };
                let geometries = if cap {
                    ["l=7u w=7u", "l=12u w=20u ic=0.2"]
                } else {
                    ["l=1u w=0.5u", "l=3u w=1u b=1"]
                };
                for geometry in geometries {
                    let body = format!("{cell} {corner} {geometry}\n.lib bundle/{IHP}/{lib} {section}_{corner}\nX1 {pins} {cell} {geometry}\n.options temp=27 tnom=27 method=trap reltol=1e-6");
                    cases.push((body, osdi, cap));
                }
            }
        }
        let reports = b.parallel_cases(cases.len(), |bench, i| {
            let (body, osdi, cap) = &cases[i];
            bench.passive(body, *osdi, *cap)
        });
        for report in reports {
            eprintln!("{report}");
        }
    }

    #[test]
    fn lv_body_junction() {
        // Exercise the embedded JUNCAP200 equations (SWJUNCAP=3) with
        // drain, gate and source shorted and a driven body terminal.
        let Some(b) = Bench::installed() else { return };
        let circuit = format!(
            ".lib bundle/{IHP}/cornerMOSlv.lib mos_tt
Xbody 0 0 0 out sg13_lv_nmos w=8u l=130n
Vsense in supply 0\nRload supply out 2k"
        );
        b.verify("psp103", &circuit, 0.3, 1.2);
    }

    #[test]
    fn juncap200() {
        let Some(b) = Bench::installed() else { return };
        // IHP supplies the junction calibration inside the PSP card.
        // Exercise the standalone descriptor with its bottom-area terms,
        // including the live corner expression for CJORBOT (LS=LG=0).
        let bytes = fs::read(root().join(format!("{IHP}/sg13g2_moslv_parm.lib"))).unwrap();
        let source = String::from_utf8_lossy(&bytes);
        let (_, tail) = source
            .split_once(".model sg13g2_lv_nmos_psp psp103va")
            .unwrap();
        let (psp, _) = tail.split_once("\n.model ").unwrap();
        let fields: Vec<_> = psp.split_whitespace().collect();
        let mut circuit =
            format!(".lib bundle/{IHP}/cornerMOSlv.lib mos_tt\n.model junction JUNCAP200");
        for name in [
            "trj",
            "imax",
            "frev",
            "cjorbot",
            "vbirbot",
            "pbot",
            "phigbot",
            "idsatrbot",
            "csrhbot",
            "ctatbot",
            "mefftatbot",
            "cbbtbot",
            "fbbtrbot",
            "stfbbtbot",
            "vbrbot",
            "pbrbot",
        ] {
            let assignment = fields
                .windows(3)
                .find(|w| w[0] == name && w[1] == "=")
                .unwrap_or_else(|| panic!("missing IHP junction parameter {name}"));
            write!(circuit, " {name}={}", assignment[2]).unwrap();
        }
        circuit.push_str(
            "\nN1 out 0 junction ab=100p ls=0 lg=0\nVsense in supply 0\nRload supply out 2k",
        );
        b.verify("juncap200", &circuit, 0.3, 1.2);
    }

    fn verify_ihp_file(file: &str, hash: &str) {
        let digest = success(
            Command::new(crate::PYTHON)
                .args(["-I", "-c", "import hashlib, pathlib, sys; print(hashlib.sha256(pathlib.Path(sys.argv[1]).read_bytes()).hexdigest())"])
                .arg(root().join(IHP).join(file))
                .output()
                .unwrap(),
        );
        assert_eq!(digest.trim(), hash, "{file}");
    }

    #[test]
    fn mosvar() {
        let Some(b) = Bench::installed() else { return };
        verify_ihp_file(
            "cornerMOShv.lib",
            "5a1f862dc304fdfe2fb9758b15d54809a688d83c3ce981dad2e8473b3e93481a",
        );
        verify_ihp_file(
            "sg13g2_svaricaphv_mod.lib",
            "b6ae39c7334c75c222ecdee9d6b04c9be48657e91351429aebac47d1192a9abb",
        );
        let cell = format!(
            ".lib bundle/{IHP}/cornerMOShv.lib mos_tt
Xvar out well out 0 sg13_hv_svaricap l=600n w=5u Nx=2 trise=10
Vwell well 0 0.2"
        );
        let circuit = format!("{cell}\nVsense in supply 0\nRload supply out 10k");
        b.verify("mosvar", &circuit, 0.3, 1.2);
        // The ideal well supply clamps the external end of rww. At 1 kHz
        // its internal end sees essentially the open-circuit Johnson voltage.
        fs::write(
            b.0.join("dut.sp"),
            format!("well noise\n{cell}\nVgate out 0 0\n.noise v(xvar.w0) Vwell lin 1 1k 1k\n.end"),
        )
        .unwrap();
        let noise = success(b.cli("noise", &library("mosvar"), "v(xvar.w0)"));
        let psd: f64 = noise
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap();
        let rww = (32.85 - 2.499e6 * 5e-6 + 4.759e6 * 5e-6 / 2.) * 2.;
        let expected = 4. * 1.380649e-23 * 300.15 * rww;
        assert!(
            (psd / expected - 1.).abs() < 1e-6,
            "{psd:e} vs {expected:e}"
        );
        // At reverse bias the well current is about 11 fA. Sense it at a
        // grounded well: subtracting the two ~1 V terminals of the wrapper's
        // 0.1 milliohm dummy resistor loses this signal in the reference MNA.
        let reverse = format!(
            "svaricap reverse leakage\n.lib bundle/{IHP}/cornerMOShv.lib mos_tt
Xvar other well other other sg13_hv_svaricap l=600n w=5u Nx=2 trise=10
Vwell well 0 0
Vother other 0 -1
.options temp=27 tnom=27 gmin=1e-19 reltol=1e-6"
        );
        b.reference(&reverse, Some("mosvar"), "op\nwrdata dc.dat i(vwell)");
        fs::write(b.0.join("dut.sp"), format!("{reverse}\n.op\n.end")).unwrap();
        let leakage = cli_rows(b.cli("dc", &library("mosvar"), "i(vwell)"), "i(vwell)")[0][0];
        let reference = b.data("dc.dat", 2)[0][1];
        assert!(
            reference < 0. && (leakage - reference).abs() <= RELATIVE_LIMIT * reference.abs(),
            "{leakage:e} vs {reference:e}"
        );
        // Drive the well against the two gates for AC and sidewall charge.
        let body = format!("svaricap well\n.lib bundle/{IHP}/cornerMOShv.lib mos_tt\nXvar 0 out 0 sub sg13_hv_svaricap l=600n w=5u Nx=2 trise=10\nVsub sub 0 1.4\n.options temp=27 tnom=27 gmin=1e-16 method=trap reltol=1e-6");
        eprintln!("{}", b.passive(&body, Some("mosvar"), false));
    }

    #[test]
    fn antenna_diodes() {
        let Some(b) = Bench::installed() else { return };
        verify_ihp_file(
            "diodes.lib",
            "e6211bd0318122fbeb707498ede893223c332098cbb21c441b28b9d8c365e83d",
        );
        for (cell, bias) in [("dantenna", -12.), ("dpantenna", -12.5)] {
            let body = format!("{cell}\n.include bundle/{IHP}/diodes.lib\nX1 out 0 {cell} l=1u w=2u\n.options temp=27 tnom=27 method=trap reltol=1e-6");
            eprintln!("{}", b.passive(&body, None, false));

            // The reverse knee exercises the Level-3 scaling of IBV by area.
            let reverse = format!("{body}\nVbias src 0 {bias}\nRfeed src out 10k");
            b.reference(&reverse, None, "op\nwrdata dc.dat v(out) i(vbias)");
            let reference = &b.data("dc.dat", 3)[0];
            fs::write(b.0.join("dut.sp"), format!("{reverse}\n.op\n.end")).unwrap();
            let result = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&b.0)
                .args(["dc", "--netlist", "dut.sp", "--probe", "i(vbias)"])
                .output()
                .unwrap();
            let current = cli_rows(result, "i(vbias)")[0][0];
            assert!(reference[2] > 1e-6);
            assert!((current - reference[2]).abs() <= RELATIVE_LIMIT * reference[2]);
            assert!((bias + 1e4 * current - reference[1]).abs() <= VOLTAGE_LIMIT);
        }
    }
}

mod gate3 {
    use super::*;
    use std::collections::BTreeMap;

    fn includes(cell: &str, corner: &str) -> String {
        let base = format!("bundle/{SKY}/cells/{cell}/sky130_fd_pr__{cell}");
        format!(".include {base}__mismatch.corner.spice\n.include {base}__{corner}.corner.spice")
    }

    // Use an interior drawn geometry for every foundry card. Both engines see
    // the unspecialized cell and independently select a bin for each instance.
    fn geometries(cell: &str, corner: &str, count: usize) -> Vec<(f64, f64)> {
        let model = format!("sky130_fd_pr__{cell}__model");
        let cards = fs::read_to_string(root().join(format!(
            "{SKY}/cells/{cell}/sky130_fd_pr__{cell}__{corner}.pm3.spice"
        )))
        .unwrap();
        let mut bins = Vec::new();
        let mut lines = cards.lines();
        while let Some(line) = lines.next() {
            if !line.starts_with(".model ") {
                continue;
            }
            assert_eq!(
                line.split_whitespace().nth(1).unwrap(),
                format!("{model}.{}", bins.len())
            );
            let bounds = lines
                .by_ref()
                .find(|s| !s.starts_with('*') && !s.trim().is_empty())
                .unwrap();
            let fields: Vec<_> = bounds.split_whitespace().collect();
            let ["+", "lmin", "=", lmin, "lmax", "=", lmax, "wmin", "=", wmin, "wmax", "=", wmax] =
                fields[..]
            else {
                panic!("missing Sky130 geometry bounds: {bounds}");
            };
            let mid = |min: &str, max: &str| {
                let (a, b) = (min.parse::<f64>().unwrap(), max.parse::<f64>().unwrap());
                assert!(0. < a && a < b);
                (a * b).sqrt() * 1e6 // drawn microns for .option scale=1u
            };
            bins.push((mid(lmin, lmax), mid(wmin, wmax)));
        }
        assert_eq!(bins.len(), count, "{cell}/{corner}");
        bins
    }

    const VDD: f64 = 1.8;

    fn midrail(voltage: f64) -> bool {
        0.15 * VDD < voltage && voltage < 0.85 * VDD
    }

    fn check_bins(cell: &str, corner: &str, count: usize, sign: f64) {
        let Some(b) = Bench::installed() else { return };
        b.sky130_index();
        let mut body = format!("Sky130 {cell} {corner}\n.options scale=1u temp=27 tnom=27 reltol=1e-5\n.lib \"sky130.lib.spice\" {corner}\nVdd dd 0 {}\nVin in 0 0\n",VDD * sign);
        let mut measures = String::new();
        let mut probes = Vec::new();
        let biases = [0.9 * sign, 1.4 * sign];
        for (i, (l, w)) in geometries(cell, corner, count).into_iter().enumerate() {
            // Scale the load with L/W so both short and long devices operate
            // away from the supply rails at the second bias.
            writeln!(
                body,
                "X{i} out{i} in 0 0 sky130_fd_pr__{cell} l={l} w={w}\nR{i} dd out{i} {}",
                (if sign > 0. { 1.4e4 } else { 9e4 }) * l / w
            )
            .unwrap();
            let probe = format!("v(out{i})");
            for (j, bias) in biases.iter().enumerate() {
                writeln!(measures, ".meas dc bin_{i}_{j} find {probe} at={bias}").unwrap();
            }
            probes.push(probe);
        }
        let sweep = format!("dc Vin {} {} {}", biases[0], biases[1], 0.5 * sign);
        b.reference(
            &body,
            None,
            &format!("{sweep}\nwrdata dc.dat {}", probes.join(" ")),
        );
        let reference = b.data("dc.dat", count + 1);
        assert_eq!(reference.len(), 2);
        for (row, bias) in reference.iter().zip(biases) {
            assert!((row[0] - bias).abs() < 1e-12);
        }
        fs::write(
            b.0.join("dut.sp"),
            format!("{body}.{sweep}\n{measures}.end\n"),
        )
        .unwrap();
        let out = b.replay("dc", &b.bsim4(), &probes[0]);
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        let csv = cli_rows(out, "source_value,v(out0)");
        assert_eq!(csv.len(), 2);
        let measured: BTreeMap<_, _> = stderr.lines().filter_map(|l| l.split_once(" = ")).collect();
        assert_eq!(measured.len(), count * 2);
        for i in 0..count {
            // Check at the high gate bias, with PMOS voltages measured toward its rail.
            for (j, row) in reference.iter().enumerate() {
                let v: f64 = measured[format!("bin_{i}_{j}").as_str()].parse().unwrap();
                let ng = row[i + 1];
                if j == 1 {
                    assert!(
                        midrail(sign * v) && midrail(sign * ng),
                        "{cell}/{corner} bin {i} outside mid-rail: {v} vs {ng} V"
                    );
                }
                let err = (v - ng).abs();
                assert!(
                    err <= VOLTAGE_LIMIT && err <= RELATIVE_LIMIT * ng.abs(),
                    "{cell}/{corner} bin {i} at {} V: {v} vs {ng} V",
                    row[0]
                );
            }
        }
        eprintln!(
            "SKY130 {cell}/{corner}: {} DC comparisons passed",
            count * 2
        );
    }

    #[test]
    fn sky130_ring_oscillator() {
        let Some(b) = Bench::installed() else { return };
        b.sky130_index();
        let mut body = String::from(
            "SKY130 three-stage ring\n.lib \"sky130.lib.spice\" tt
.options scale=1u temp=27 tnom=27 reltol=1e-5 method=trap
Vdd dd 0 1.8
Ikick 0 x0 PWL(0 0 100p 0 110p 1m 150p 1m 160p 0)\n",
        );
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            writeln!(
                body,
                "Xn{i} x{j} x{i} 0 0 sky130_fd_pr__nfet_01v8 l=.15 w=1
Xp{i} x{j} x{i} dd dd sky130_fd_pr__pfet_01v8 l=.15 w=3
C{i} x{j} 0 20f"
            )
            .unwrap();
        }
        let tran = "tran 1p 6n 0 1p";
        b.reference(&body, None, &format!("{tran}\nwrdata wave.dat v(x0)"));
        fs::write(b.0.join("dut.sp"), format!("{body}.{tran}\n.end\n")).unwrap();
        let frequency = |wave: Vec<Vec<f64>>| {
            let edges: Vec<_> = wave
                .windows(2)
                .filter_map(|w| {
                    let (a, b) = (&w[0], &w[1]);
                    (a[0] >= 2e-9 && a[1] < 0.9 && b[1] >= 0.9)
                        .then(|| a[0] + (b[0] - a[0]) * (0.9 - a[1]) / (b[1] - a[1]))
                })
                .collect();
            assert!(edges.len() >= 5, "{edges:?}");
            (edges.len() - 1) as f64 / (edges.last().unwrap() - edges[0])
        };
        let ng = frequency(b.data("wave.dat", 2));
        let hz = frequency(cli_rows(
            b.replay("sim", &b.bsim4(), "v(x0)"),
            "time_s,v(x0)",
        ));
        eprintln!("SKY130 ring {hz} Hz vs ngspice {ng} Hz");
        assert!((hz / ng - 1.).abs() < 0.005);
    }

    fn tt_nfet_circuit() -> String {
        format!(
            "Sky130 loaded NFET\n.options scale=1u temp=27 tnom=27 method=trap reltol=1e-5
.include bundle/{SKY}/models/parameters/lod.spice
{}
Vsense dd 0 {VDD}
X1 out in 0 0 sky130_fd_pr__nfet_01v8 l=0.15 w=1
Rload dd out 2k
Cload out 0 20f",
            includes("nfet_01v8", "tt")
        )
    }

    #[test]
    fn tt_nfet_transient() {
        let Some(b) = Bench::installed() else { return };
        let dut = b.bsim4();
        let circuit = tt_nfet_circuit();
        let body = format!("{circuit}\nVin in 0 PWL(0 1.2 100p 1.2 500p 1.6 700p 1.6 950p 1.2)");
        b.reference(
            &body,
            None,
            "tran 10p 1n 0 0.5p\nlinearize v(out) i(vsense)\nwrdata wave.dat v(out) i(vsense)",
        );
        fs::write(
            b.0.join("dut.sp"),
            format!("{body}\n.tran 10p 1n 0 1p\n.end\n"),
        )
        .unwrap();
        let wave = cli_rows(
            b.cli("sim", &dut, "v(out),i(vsense)"),
            "time_s,v(out),i(vsense)",
        );
        b.compare_wave("Sky130 nfet_01v8 TT", &wave);
    }

    #[test]
    fn tt_nfet_threshold_mismatch_mc() {
        let Some(b) = Bench::installed() else { return };
        let dut = b.bsim4();
        let circuit = tt_nfet_circuit();
        // The TT card defaults the standardized VTH0 mismatch draw to zero.
        // Replay the same sampled coefficient explicitly in native BSIM4.
        let draw = "sky130_fd_pr__nfet_01v8__vth0_slope_spectre";
        let body = format!("{circuit}\nVin in 0 1.4");
        fs::write(
            b.0.join("dut.sp"),
            format!("{body}\n.param {draw}=agauss(0,1,1)\nVdraw draw 0 {{{draw}}}\n.end\n"),
        )
        .unwrap();
        let mc = |probe| {
            cli_rows(
                b.cli_with("mc", &dut, probe, &["--runs", "5", "--seed", "42"]),
                &format!("run,{probe}"),
            )
        };
        let draws = mc("v(draw)");
        let trials = mc("v(out)");
        assert_eq!((draws.len(), trials.len()), (5, 5));
        assert!(trials
            .windows(2)
            .any(|w| (w[0][1] - w[1][1]).abs() > VOLTAGE_LIMIT));
        let references = b.parallel_cases(draws.len(), |bench, i| {
            bench.reference(
                &format!("{body}\n.param {draw}={:.17e}", draws[i][1]),
                None,
                "dc Vin 1.4 1.4 1\nwrdata dc.dat v(out)",
            );
            let reference = bench.data("dc.dat", 2);
            assert_eq!(reference.len(), 1);
            reference[0][1]
        });
        for (i, (row, sampled)) in trials.iter().zip(draws).enumerate() {
            assert_eq!((row[0], sampled[0]), (i as f64, i as f64));
            let v = row[1];
            let ng = references[i];
            assert!(midrail(v) && midrail(ng), "MC trial {i}: {v} vs {ng}");
            assert!((v - ng).abs() <= VOLTAGE_LIMIT, "MC trial {i}: {v} vs {ng}");
        }
    }

    #[test]
    fn mc_tran_sky130_frozen_replay() {
        let Some(b) = Bench::installed() else { return };
        let draw = "sky130_fd_pr__nfet_01v8__vth0_slope_spectre";
        let body = format!(
            "{}\nVin in 0 PWL(0 1.2 100p 1.2 500p 1.6)",
            tt_nfet_circuit()
        );
        mc_tran_replay(&b, &b.bsim4(), None, &body, draw, "1");
    }

    macro_rules! corners {
        ($($name:ident, $corner:literal, $cell:literal, $count:literal, $sign:expr;)*) => {$(
            #[test]
            fn $name() { check_bins($cell,$corner,$count,$sign); }
        )*};
    }
    corners! {
        nfet_tt, "tt", "nfet_01v8", 180, 1.;
        nfet_ss, "ss", "nfet_01v8", 180, 1.;
        nfet_ff, "ff", "nfet_01v8", 180, 1.;
        pfet_tt, "tt", "pfet_01v8", 108, -1.;
        pfet_ss, "ss", "pfet_01v8", 108, -1.;
        pfet_ff, "ff", "pfet_01v8", 108, -1.;
    }

    #[test]
    fn missing_cell_path() {
        let Some(b) = Bench::installed() else { return };
        // Stage the real corner index without its sibling cells so this failure
        // is reproducible even with a complete Sky130 installation.
        let models = b.0.join("models");
        fs::create_dir(&models).unwrap();
        fs::copy(
            root().join(format!("{SKY}/models/sky130.lib.spice")),
            models.join("sky130.lib.spice"),
        )
        .unwrap();
        fs::write(
            b.0.join("dut.sp"),
            "missing Sky130 cell\n.lib models/sky130.lib.spice tt\n.end\n",
        )
        .unwrap();
        let out = b.cli("dc", &b.bsim4(), "v(out)");
        assert_eq!(out.status.code(), Some(1));
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(
            error.contains("sky130.lib.spice:")
                && error.contains("cannot open include")
                && error
                    .replace('\\', "/")
                    .contains("cells/nfet_01v8/sky130_fd_pr__nfet_01v8__tt.corner.spice"),
            "{error}"
        );
    }

    #[test]
    fn external_hbt_thermal_pin() {
        let Some(b) = Bench::installed() else { return };
        fs::write(b.0.join("dut.sp"),format!("external HBT thermal pin\n.lib bundle/{IHP}/cornerHBT.lib hbt_typ\nX1 out in 0 0 theta npn13G2_5t\n.end\n")).unwrap();
        let out = b.cli("dc", &library("vbic_1p3"), "v(out)");
        assert_eq!(out.status.code(), Some(1));
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(
            error.contains("dut.sp:3:")
                && error.contains("npn13G2_5t external thermal terminal is unsupported"),
            "{error}"
        );
    }
}

mod rf {
    use super::*;

    #[test]
    fn psp103_hb_matches_ngspice_transient_spectrum() {
        let Some(b) = Bench::installed() else { return };
        let body = "PSP103 single-tone amplifier
.include bundle/oracle/models/ihp_sg13g2_lv_flat_tt.mod
.option temp=27 reltol=1e-9 abstol=1e-15 vntol=1e-11
Vdd rail 0 1.2
Vin gate 0 SIN(0.55 0.014 1meg)
Rd rail out 3k
Co out 0 20f
N1 out gate 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=1";
        b.reference(
            body,
            Some("psp103"),
            "tran 1n 3u 0 0.5n\nlinearize v(out)\nwrdata wave.dat v(out)",
        );
        fs::write(b.0.join("dut.sp"), format!("{body}\n.hb 1meg 9\n.end")).unwrap();
        let run = |workers| {
            success(b.cli_with(
                "hb",
                &library("psp103"),
                "v(out)",
                &["--threads", workers, "--format", "json"],
            ))
        };
        let (serial, parallel) = thread_pair(run);
        assert_eq!(serial, parallel);
        let report = json::parse(&serial);
        let wave = b.data("wave.dat", 2);
        assert_eq!(wave.len(), 3001);
        assert_eq!(report["columns"].array()[4].string(), "amplitude");
        let rows = report["rows"].array();
        assert_eq!(rows.len(), 10);
        for (h, row) in rows.iter().take(4).enumerate() {
            let (mut re, mut im) = (0., 0.);
            for (i, pt) in wave[2000..3000].iter().enumerate() {
                let angle = std::f64::consts::TAU * h as f64 * i as f64 / 1000.;
                let (sin, cos) = angle.sin_cos();
                re += cos * pt[1];
                im -= sin * pt[1];
            }
            let scale = if h == 0 { 0.001 } else { 0.002 };
            let (sin, cos) = row.at(5).to_radians().sin_cos();
            let error = (row.at(4) * cos - scale * re).hypot(row.at(4) * sin - scale * im);
            assert!(
                error <= RELATIVE_LIMIT * scale * re.hypot(im),
                "harmonic {h}: {error:e}"
            );
        }
    }

    const HEADER: &str = "frequency_hz,s11_re,s11_im,s12_re,s12_im,s21_re,s21_im,s22_re,s22_im,nf_db,nfmin_db,rn_ohm,gamma_opt_re,gamma_opt_im,k,delta_mag,mu,mu_prime";

    fn verify(deck: &str, sky: bool) {
        if sky {
            tier2::check_bundle(root(), SKY130_LNA_INPUTS);
        }
        let Some(bench) = Bench::installed() else {
            assert!(!sky || !tier2::required(), "required SKY130 LNA skipped");
            return;
        };
        let mut max_nf_error_db = 0.0_f64;
        let mut comparisons = 0;
        let mut check_nf = |hz: f64, db: f64| {
            assert!(db.abs() <= 0.05, "SKY130 NF error {db} dB at {hz} Hz");
            max_nf_error_db = max_nf_error_db.max(db.abs());
            comparisons += 1;
        };
        let lib = if sky {
            bench.bsim4()
        } else {
            library("psp103")
        };
        let run = |cmd, text: &str, header| {
            fs::write(bench.0.join("dut.sp"), text).unwrap();
            cli_rows(bench.replay(cmd, &lib, ""), header)
        };
        let sp = run("sp", deck, HEADER);
        assert_eq!(sp.len(), 3);
        // Independent ngspice-47 .sp with native voltage ports at TT, 290 K.
        let s21 = if sky {
            [
                (-3.258188, -0.576603),
                (-3.353258, -0.011418),
                (-3.331667, 0.307183),
            ]
        } else {
            [
                (-5.762596, -0.735971),
                (-5.807420, 0.514548),
                (-5.584609, 1.280779),
            ]
        };
        if sky {
            let native = deck
                .split_once(".sp lin")
                .unwrap()
                .0
                .replace("P1 in 0 dc 1.05 port=1", "V1 in 0 1.05 portnum 1 z0 50")
                .replace("P2 out 0 port=2", "V2 out 0 0 portnum 2 z0 50");
            bench.reference(&native, None, "sp lin 3 1G 3G 1\nwrdata ac.dat real(nf) real(nfmin) real(rn) real(sopt) imag(sopt)");
            let ng = bench.data("ac.dat", 6);
            assert_eq!(ng.len(), sp.len());
            for (p, row) in sp.iter().zip(ng) {
                assert_eq!(p[0], row[0]);
                check_nf(p[0], p[9] - row[1]);
                for (v, r) in p[10..14].iter().zip(&row[2..]) {
                    assert!((v - r).abs() < 0.005 * (1. + r.abs()), "{v} vs {r}");
                }
            }
        } else {
            let reference = [1.07248650, 0.02926727, 13.98396610, 0.97353602, 0.07193936];
            for (&measured, expected) in sp[0][9..14].iter().zip(reference) {
                assert!((measured - expected).abs() < 1e-6 * (1. + expected));
            }
        }
        for (p, (re, im)) in sp.iter().zip(s21) {
            assert!(
                (p[5] - re).hypot(p[6] - im) < 0.004,
                "S21 at {} Hz: {}",
                p[0],
                p[5]
            );
            assert!(p[9] >= p[10] && p[10] >= 0. && p[11] > 0. && p[12].hypot(p[13]) < 1.);
        }
        // Rebuild the two terminations without RF ports. For several complex
        // source impedances, compare the noise-parameter prediction with an
        // independent voltage-noise adjoint referred to the driving source.
        let bias = if sky { "1.05" } else { "0.8" };
        for (r, l) in [(50.0_f64, 0.), (20., 0.), (75., 5e-9)] {
            let source = if l == 0. { "src" } else { "series" };
            let mut drive = format!(
                "Vdrive src 0 {bias}\nGin in {source} in {source} {}",
                1. / r
            );
            if l > 0. {
                writeln!(drive, "\nLs src series {l:e}").unwrap();
            }
            let netlist = deck
                .replace(&format!("P1 in 0 dc {bias} port=1"), &drive)
                .replace("P2 out 0 port=2", "Gout out 0 out 0 0.02")
                .replace(".sp lin", ".noise V(out) Vdrive lin");
            let mut psd = run("noise", &netlist, "frequency_hz,output_psd,input_psd");
            assert_eq!(psd.len(), sp.len());
            if sky {
                let native = netlist
                    .split_once(".noise")
                    .unwrap()
                    .0
                    .replace("Vdrive src 0 1.05", "Vdrive src 0 1.05 AC 1");
                bench.reference(&native, None, "noise v(out) Vdrive lin 3 1G 3G\nsetplot noise1\nwrdata ac.dat inoise_spectrum");
                let ng = bench.data("ac.dat", 2);
                assert_eq!(ng.len(), psd.len());
                for (n, row) in psd.iter().zip(ng) {
                    assert_eq!(n[0], row[0]);
                    let source = 4. * 1.380649e-23 * 290. * r;
                    let db = 10. * ((source + n[2]) / (source + row[1].powi(2))).log10();
                    check_nf(n[0], db);
                }
                // Native .sp excludes BSIM4 flicker. Remove its measured fraction
                // only for the independent noise-parameter identity below.
                let ranked = success(bench.cli_with("noise", &lib, "", &["--top-k", "20"]));
                let mut flicker = ranked.lines().filter(|line| line.contains(".flicker["));
                for n in &mut psd {
                    let line = flicker.next().unwrap();
                    let power: f64 = line.rsplit_once(',').unwrap().1.parse().unwrap();
                    n[2] *= 1. - power / n[1];
                }
                assert!(flicker.next().is_none());
            }
            for (p, n) in sp.iter().zip(psd) {
                let x = std::f64::consts::TAU * p[0] * l;
                let denom = (r + 50.).powi(2) + x * x;
                let gr = (r * r + x * x - 2500.) / denom;
                let gi = 100. * x / denom;
                let predicted = 10f64.powf(p[10] / 10.)
                    + (4. * p[11] / 50.) * ((gr - p[12]).powi(2) + (gi - p[13]).powi(2))
                        / ((1. - gr * gr - gi * gi) * ((1. + p[12]).powi(2) + p[13] * p[13]));
                let measured = 1. + n[2] / (4. * 1.380649e-23 * 290. * r);
                assert!(
                    (predicted - measured).abs() < 1e-7 * measured,
                    "R={r}, L={l}, {} Hz: {predicted} / {measured}",
                    p[0]
                );
                if r == 50. {
                    assert!((p[9] - 10. * measured.log10()).abs() < 1e-7);
                }
            }
        }
        if sky {
            assert_eq!(comparisons, 12);
            println!("TIER2 check=sky130_lna model=bsim4_ecl comparisons={comparisons} max_nf_error_db={max_nf_error_db:e} limit_db=0.05");
        }
    }

    #[test]
    fn sg13g2_large_signal_lna() {
        let Some(bench) = Bench::installed() else {
            return;
        };
        fs::write(bench.0.join("dut.sp"), include_str!("sp/sg13g2_lna.sp")).unwrap();
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&bench.0)
            .args(["sp", "--netlist", "dut.sp", "--osdi"])
            .arg(library("psp103"))
            .args([
                "--rs", "50", "--rl", "50", "--f1", "1g", "--ip3", "1.025g", "--p1db",
            ])
            .output()
            .unwrap();
        let rows = cli_rows(
            output,
            "f1_hz,gain_db,input_p1db_dbm,output_p1db_dbm,f2_hz,iip3_dbm,oip3_dbm",
        );
        assert_eq!(rows.len(), 1);
        // Independent ngspice-47 PSP103 transients with 50-ohm terminations.
        // At -7/-6.9 dBm the one-tone gains were 14.2920/14.2653 dB.
        // At -30 dBm per tone the 1 GHz carrier and 975 MHz IM3 gave
        // -14.7301 and -80.9659 dBm over the last 40 ns of a 120 ns transient.
        let row = &rows[0];
        for (index, expected) in [
            (1, 15.283),
            (2, -6.965),
            (3, 7.318),
            (5, 3.118),
            (6, 18.401),
        ] {
            assert!(
                (row[index] - expected).abs() <= 0.1,
                "{row:?}, expected {expected}"
            );
        }
    }

    #[test]
    fn sg13g2_lna() {
        verify(include_str!("sp/sg13g2_lna.sp"), false);
    }
    #[test]
    fn sky130_lna() {
        verify(include_str!("sp/sky130_lna.sp"), true);
    }
}

#[test]
fn mc_tran_sg13g2_psp103_frozen_replay() {
    let Some(b) = Bench::installed() else { return };
    let body = "SG13G2 loaded NMOS
.include bundle/decks/ihp_sg13g2_lv_flat.mod
Vsupply dd 0 1.2
Vin in 0 PWL(0 .4 100p .4 500p .8)
N1 out in 0 0 sg13g2_lv_nmos_psp w=1u l=130n delvto={dvt}
Rload dd out 2k
Cload out 0 20f
.options method=trap temp=27 reltol=1e-5";
    mc_tran_replay(&b, &library("psp103"), Some("psp103"), body, "dvt", "8m");
}

// Report the realized model parameter through an ideal voltage source. Freeze
// that decimal in both standalone decks so neither reference calls an RNG.
fn mc_tran_replay(
    b: &Bench,
    lib: &Path,
    ng_lib: Option<&str>,
    body: &str,
    parameter: &str,
    sigma: &str,
) {
    let realized =
        |value: &str| format!("{body}\n.param {parameter}={value}\nVdraw draw 0 {{{parameter}}}");
    let write = |bench: &Bench, body: &str| {
        fs::write(
            bench.0.join("dut.sp"),
            format!("{body}\n.tran 2p 500p 0 1p\n.meas tran sample find v(out) at=400p\n.end"),
        )
        .unwrap()
    };
    write(b, &realized(&format!("agauss(0,{sigma},1)")));
    let run = |threads| {
        success(b.cli_with(
            "mc",
            lib,
            "v(draw)",
            &[
                "--analysis",
                "tran",
                "--runs",
                "20",
                "--seed",
                "42",
                "--threads",
                threads,
            ],
        ))
    };
    let (serial, parallel) = thread_pair(run);
    let header = "run,status,v(draw),sample\n";
    assert_eq!(serial, parallel);
    let records = serial.strip_prefix(header).unwrap();
    let mut draws = Vec::new();
    for (i, line) in records.lines().enumerate() {
        let fields: Vec<_> = line.split(',').collect();
        assert_eq!(fields.len(), 4);
        assert_eq!(fields[0], i.to_string());
        assert_eq!(fields[1], "ok");
        let sample: f64 = fields[3].parse().unwrap();
        draws.push((fields[2], sample));
    }
    assert_eq!(draws.len(), 20);
    let replays = b.parallel_cases(draws.len(), |bench, i| {
        let frozen = realized(draws[i].0);
        write(bench, &frozen);
        success(bench.cli_with("sim", lib, "v(draw)", &["--json-out", "sim.json"]));
        let report = fs::read_to_string(bench.0.join("sim.json")).unwrap();
        let sim = json::parse(&report)["measurements"]["sample"].number();
        bench.reference(
            &frozen,
            ng_lib,
            "tran 2p 500p 0 0.5p\nmeas tran sample find v(out) at=400p\nwrdata dc.dat sample",
        );
        (sim, bench.data("dc.dat", 2)[0][1])
    });
    let mut worst = 0_f64;
    for (i, (sim, ng)) in replays.into_iter().enumerate() {
        let (draw, sample) = draws[i];
        assert_eq!(
            sample.to_bits(),
            sim.to_bits(),
            "run {i}, {parameter}={draw}"
        );
        let error = (sample - ng).abs() / ng.abs();
        assert!(
            error <= 0.01,
            "run {i}, {parameter}={draw}: {sample} vs {ng}"
        );
        worst = worst.max(error);
    }
    assert!(draws.windows(2).any(|v| (v[1].1 - v[0].1).abs() > 1e-4));
    eprintln!("{parameter}: 20 frozen replays, sim 0 ULP, max ngspice relative error {worst:.3e}");
}

mod spectre_statistics {
    use super::*;

    // The pair shares a gate bias and a tail current. The differential voltage
    // cancels the common process draw and reveals independent threshold offsets.
    fn differential_pair(sky: bool) {
        let Some(bench) = Bench::installed() else {
            return;
        };
        let (library, models, parameter, devices, bias) = if sky {
            let cell = "sky130_fd_pr__nfet_01v8";
            let base = format!("bundle/{SKY}/cells/nfet_01v8/{cell}");
            (bench.bsim4(),
             format!(".options scale=1u\n.include bundle/{SKY}/models/parameters/lod.spice\n.include {base}__mismatch.corner.spice\n.include {base}__tt.corner.spice"),
             format!("{cell}__vth0_slope_spectre"),
             format!("Xleft a g tail 0 {cell} l=0.15 w=1.26\nXright b g tail 0 {cell} l=0.15 w=1.26"),1.05)
        } else {
            (library("psp103"), "simulator lang=spectre\nparameters dvt=0\nsimulator lang=spice\n.include bundle/decks/ihp_sg13g2_lv_flat.mod".into(),
             "dvt".into(), ".subckt input d g s\nNmos d g s 0 sg13g2_lv_nmos_psp w=1u l=130n delvto={dvt}\n.ends\nXleft a g tail input\nXright b g tail input".into(),0.8)
        };
        let width = if sky { "1" } else { "8m" };
        let deck = format!(
            "simulator lang=spectre
statistics {{
 process {{ vary {parameter} dist=gauss std={width} }}
 mismatch {{ vary {parameter} dist=gauss std={width} }}
 truncate tr=3
}}
simulator lang=spice
{models}
Vdd dd 0 1.2
Vg g 0 {bias}
Ra dd a 10k
Rb dd b 10k
Itail tail 0 20u
{devices}
Ediff out 0 a b 1
.end"
        );
        fs::write(bench.0.join("dut.sp"), deck).unwrap();
        let run = |mode, threads| {
            cli_rows(
                bench.cli_with(
                    "mc",
                    &library,
                    "v(out)",
                    &[
                        "--variation",
                        mode,
                        "--runs",
                        "20",
                        "--threads",
                        threads,
                        "--seed",
                        "42",
                    ],
                ),
                "run,v(out)",
            )
            .into_iter()
            .map(|row| row[1])
            .collect::<Vec<_>>()
        };
        let process = run("process", "1");
        assert_eq!(process.len(), 20);
        assert!(process.iter().all(|x| x.abs() < 1e-8), "{process:?}");
        let (offsets, parallel) = thread_pair(|threads| run("mismatch", threads));
        assert_eq!(
            offsets
                .iter()
                .copied()
                .map(f64::to_bits)
                .collect::<Vec<_>>(),
            parallel.into_iter().map(f64::to_bits).collect::<Vec<_>>()
        );
        assert!(
            offsets.iter().any(|x| *x > 1e-4) && offsets.iter().any(|x| *x < -1e-4),
            "{offsets:?}"
        );
        eprintln!(
            "{} drain offset range {:?} V",
            if sky { "Sky130" } else { "SG13G2" },
            offsets
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (
                    a.min(x),
                    b.max(x)
                ))
        );
    }

    #[test]
    fn sg13g2_threshold_mismatch() {
        differential_pair(false);
    }
    #[test]
    fn acmatch_rebiased_sg13g2_and_sky130() {
        let Some(bench) = Bench::installed() else {
            return;
        };
        let out = Command::new(crate::PYTHON)
            .current_dir(&bench.0)
            .args(["-B", "-E", "-s"])
            .arg(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/analysis/acmatch.py"
            ))
            .arg(env!("CARGO_BIN_EXE_zams"))
            .arg(root())
            .arg(bench.bsim4())
            .output()
            .unwrap();
        eprint!("{}", success(out));
    }

    #[test]
    fn dcmatch_sky130_scoped_models() {
        let Some(bench) = Bench::installed() else {
            return;
        };
        let out = Command::new(crate::PYTHON)
            .current_dir(&bench.0)
            .arg(concat!(
                env!("CARGO_MANIFEST_DIR"),
                "/tests/analysis/dcmatch_sky130.py"
            ))
            .arg(env!("CARGO_BIN_EXE_zams"))
            .arg(root())
            .arg(bench.bsim4())
            .output()
            .unwrap();
        eprint!("{}", success(out));
    }

    #[test]
    fn sky130_threshold_mismatch() {
        differential_pair(true);
    }
}

#[test]
fn sg13g2_mtline_crosstalk_against_ngspice_ladder() {
    use std::fmt::Write;
    let Some(b) = Bench::installed() else { return };
    let body = "SG13G2 CMOS Tx, terminated victim and CMOS Rx, 1 ns UI
.include bundle/oracle/models/ihp_sg13g2_lv_flat_tt.mod
.option temp=27 tnom=27 reltol=1e-6
.subckt inv d g vdd
Nn d g 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=1
Np d g vdd vdd sg13g2_lv_pmos_psp w=1u l=0.13u nf=1 mult=1
.ends
Vdd rail 0 1.2
Vin input 0 PWL(0 0 107p 0 319p 1.2)
Vbias bias 0 0.6
Rgate input gate 1k
Cgate gate 0 40f
Xtx tx gate rail inv
Ra tx a 50
Rb bias b 50
Rc bias c 50
Rd bias d 50
Xrx out d rail inv
Cload out 0 3f";
    // Independent distributed reference: pi cells, mutually coupled series
    // inductors, and explicit ground and conductor-to-conductor capacitances.
    let mut ladder = body.to_owned();
    let sections = 256;
    let dx = 0.04 / f64::from(sections);
    let mut previous = [String::new(), String::new()];
    for i in 0..=sections {
        let [a, b] = if i == 0 {
            ["a".into(), "b".into()]
        } else if i == sections {
            ["c".into(), "d".into()]
        } else {
            [format!("a{i}"), format!("b{i}")]
        };
        let w = if i == 0 || i == sections { dx / 2. } else { dx };
        write!(
            ladder,
            "\nCa{i} {a} 0 {:e}\nCb{i} {b} 0 {:e}\nCm{i} {a} {b} {:e}",
            90e-12 * w,
            90e-12 * w,
            10e-12 * w
        )
        .unwrap();
        if i > 0 {
            write!(
                ladder,
                "\nLa{i} {} {a} {:e}\nLb{i} {} {b} {:e}\nK{i} La{i} Lb{i} 0.16",
                previous[0],
                250e-9 * dx,
                previous[1],
                250e-9 * dx
            )
            .unwrap();
        }
        previous = [a, b];
    }
    b.reference(
        &ladder,
        Some("psp103"),
        "tran 0.5p 1n 0 0.25p\nlinearize v(b) v(d) v(out)\nwrdata wave.dat v(b) v(d) v(out)",
    );
    let reference = b.data("wave.dat", 4);
    let deck = format!(
        "{body}
.option method=be
.model pair W modeltype=rlgc n=2 lo=250n 40n 250n co=100p -10p 100p
Wtx a b 0 c d 0 RLGCMODEL=pair n=2 l=0.04
.tran 0.5p 1n 0 0.5p
.op
.end"
    );
    fs::write(b.0.join("dut.sp"), &deck).unwrap();
    let run = |threads| {
        cli_rows(
            b.cli_with(
                "sim",
                &library("psp103"),
                "v(b),v(d),v(out)",
                &["--threads", threads],
            ),
            "time_s,v(b),v(d),v(out)",
        )
    };
    let (dut, parallel) = thread_pair(run);
    assert!(dut
        .iter()
        .flatten()
        .map(|v| v.to_bits())
        .eq(parallel.iter().flatten().map(|v| v.to_bits())));
    assert_eq!((reference.len(), dut.len()), (2001, 2000));
    for j in 1..=3 {
        let peak = |rows: &[Vec<f64>]| {
            rows.iter()
                .map(|r| ((r[j] - rows[0][j]).abs(), r[0]))
                .max_by(|a, b| a.0.total_cmp(&b.0))
                .unwrap()
        };
        let (want, t) = peak(&reference);
        let (got, u) = peak(&dut);
        let error = (got / want - 1.).abs();
        let timing = (u - t).abs() / 1e-9;
        eprintln!("channel {j}: peak {got:e} V, relative error {error:e}, timing {timing:e} UI");
        assert!(want > 1e-4 && error <= 0.01 && timing <= 0.01);
    }
    // Keep .tran present to ensure the requested OP selects the frequency stamp.
    fs::write(
        b.0.join("dut.sp"),
        deck.replace("lo=250n", "ro=2 0 2 lo=250n"),
    )
    .unwrap();
    let op = success(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .args(["op", "--netlist", "dut.sp", "--osdi"])
            .arg(library("psp103"))
            .output()
            .unwrap(),
    );
    assert!(op.contains("xtx.nn"));
}

#[test]
fn qphb_sg13g2_lna_vs_ngspice47_transient_fft() {
    let Some(b) = Bench::installed() else { return };
    let lna = include_str!("sp/sg13g2_lna.sp");
    fs::write(b.0.join("dut.sp"), lna).unwrap();
    let rf = |workers, flags: &[&str]| {
        success(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&b.0)
                .args([
                    "rf",
                    "--netlist",
                    "dut.sp",
                    "--engine",
                    "qphb",
                    "--osdi",
                    "bundle/osdi/psp103.osdi",
                    "--rs",
                    "50",
                    "--rl",
                    "50",
                    "--f1",
                    "1g",
                    "--threads",
                    workers,
                ])
                .args(flags)
                .output()
                .unwrap(),
        )
    };
    let reference = |bench: &Bench, p1: f64, p2: Option<f64>| {
        let peak = |p: f64| 0.4_f64.sqrt() * 10_f64.powf(p / 20.);
        let drives = format!(
            "V1 v1 0 SIN(0.8 {} 1g)\nV2 v2 v1 SIN(0 {} 1.025g)\nR1 v2 in 50",
            peak(p1),
            p2.map_or(0., peak)
        );
        let body = lna
            .split_once(".sp lin")
            .unwrap()
            .0
            .replace("P1 in 0 dc 0.8 port=1", &drives)
            .replace("P2 out 0 port=2", "R2 out 0 50");
        // Exactly 40 and 41 carrier cycles in a rectangular, unpadded FFT.
        let dt = 40e-9 / 16384.;
        let controls = format!("tran {dt} {} 80n {}\nlinearize v(out)\nset specwindow=none\nfft v(out)\nwrdata wave.dat v(out)", 120e-9-dt, dt/2.);
        bench.reference(
            &(body + ".option reltol=1e-7 abstol=1e-14 vntol=1e-10 method=trap"),
            Some("psp103"),
            &controls,
        );
        let fft = bench.data("wave.dat", 3);
        assert_eq!(fft.len(), 8193);
        [40, 41, 39, 42, 38, 43].map(|k| {
            let row = &fft[k];
            assert!((row[0] - k as f64 * 25e6).abs() < 1.);
            10. * ((row[1] * row[1] + row[2] * row[2]) * 1000. / 100.).log10()
        })
    };
    let compare = |name, got: f64, expected: f64| {
        eprintln!(
            "{name}: QPHB {got:.5}, ngspice-47 {expected:.5} (delta {:.5} dB)",
            got - expected
        );
        assert!((got - expected).abs() <= 0.2, "{name}: {got} vs {expected}");
    };
    let sweep = [
        "--ip3",
        "1.025g",
        "--start-dbm",
        "-36",
        "--stop-dbm",
        "-18",
        "--step-db",
        "6",
    ];
    let (equal, parallel) = thread_pair(|threads| rf(threads, &sweep));
    assert_eq!(equal, parallel);
    let row = |csv: &str, n: usize| {
        csv.lines()
            .nth(n + 1)
            .unwrap()
            .split(',')
            .map(|v| v.parse::<f64>().ok())
            .collect::<Vec<_>>()
    };
    let weak = row(&equal, 1);
    let strong = row(&equal, 3);
    let spectra = b.parallel_cases(2, |bench, i| {
        let power = [-30., -18.][i];
        reference(bench, power, Some(power))
    });
    let fft = spectra[0];
    for (side, i) in [(0, 10), (1, 12)] {
        let iip3 = -30. + (fft[side] - fft[side + 2]) / 2.;
        compare("IIP3", weak[i].unwrap(), iip3);
        compare("OIP3", weak[i + 1].unwrap(), iip3 + fft[side] + 30.);
    }
    let fft = spectra[1];
    for (i, label) in [
        "F1",
        "F2",
        "IM3 lower",
        "IM3 upper",
        "IM5 lower",
        "IM5 upper",
    ]
    .into_iter()
    .enumerate()
    {
        compare(label, strong[4 + i].unwrap(), fft[i]);
    }
    let blocked = rf(
        "1",
        &[
            // The strong blocker generates harmonics beyond the default fifth order.
            "--harmonics",
            "7",
            "--blocker",
            "1.025g",
            "--start-dbm",
            "-12",
            "--stop-dbm",
            "-8",
            "--step-db",
            "4",
            "--wanted-dbm",
            "-50",
        ],
    );
    let powers = [None, Some(-12.), Some(-8.)];
    let levels = b.parallel_cases(powers.len(), |bench, i| {
        reference(bench, -50., powers[i])[0]
    });
    let baseline = levels[0];
    for (n, &wanted) in levels[1..].iter().enumerate() {
        compare("blocker gain", row(&blocked, n)[6].unwrap(), wanted + 50.);
        compare(
            "blocker compression",
            row(&blocked, n)[7].unwrap(),
            baseline - wanted,
        );
    }
}

#[test]
fn lossy_mtline_vs_ngspice47_cpl_mixed_mode_and_disk_restart() {
    let Some(b) = Bench::installed() else { return };
    let stimulus = "Vin src 0 PWL(0 0 100p 0 300p 1 800p 1 1n 0)\nRa src a 50\nRb b 0 50\nRc c 0 50\nRd d 0 50";
    let body = format!("Coupled lossy pair\n{stimulus}\n");
    let cpl = "Pwire a b 0 c d 0 pair\n.model pair CPL R=12 0 12 L=250n 40n 250n C=100p -10p 100p G=0 0 0 length=0.1";
    b.reference(
        &(body.clone() + cpl),
        None,
        "tran 2p 8n 0 1p\nlinearize v(b) v(d)\nwrdata wave.dat v(b) v(d)",
    );
    let reference = b.data("wave.dat", 3);
    let w = "Wwire a b 0 c d 0 RLGCMODEL=pair N=2 L=0.1\n.model pair W MODELTYPE=RLGC N=2 Ro=12 0 12 Lo=250n 40n 250n Co=100p -10p 100p";
    let deck = format!("{body}{w}\n.tran 2p 8n 0 1p\n.end\n");
    fs::write(b.0.join("line.sp"), &deck).unwrap();
    let run = |cmd, path, flags: &[&str]| {
        success(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&b.0)
                .args([cmd, "--netlist", path])
                .args(flags)
                .output()
                .unwrap(),
        )
    };
    let sim = |path, workers, args: &[&str]| {
        let mut flags = vec![
            "--probe",
            "v(src),v(a),v(b),v(c),v(d)",
            "--threads",
            workers,
        ];
        flags.extend(args);
        run("sim", path, &flags)
    };
    let wave = sim(
        "line.sp",
        "1",
        &["--save-state", "state", "--save-at", "4e-10"],
    );
    let restart = sim("line.sp", "1", &["--restart", "state"]);
    assert!(fs::read(b.0.join("state"))
        .unwrap()
        .starts_with(b"XAMSCKP2"));
    let suffix = restart.split_once('\n').unwrap().1;
    assert!(suffix.lines().count() > 3000 && wave.ends_with(suffix));
    let scs = format!("simulator lang=spectre\nwire (a c b d 0 0) mtline len=0.1 r=[12 0 12] l=[250n 40n 250n] c=[100p -10p 100p]\nsimulator lang=spice\n{stimulus}\n.tran 2p 8n 0 1p");
    fs::write(b.0.join("line.scs"), scs).unwrap();
    assert_eq!(wave, sim("line.scs", "20", &[]));
    let rows = wave
        .lines()
        .skip(1)
        .map(|l| numbers(l.split(','), 6))
        .collect::<Vec<_>>();
    assert_eq!(rows.len(), 4000);
    assert_eq!(reference.len(), 4001);
    for (col, k, name) in [(3, 1, "NEXT"), (5, 2, "FEXT")] {
        let mut max_err = 0_f64;
        let mut peak = 0_f64;
        for (v, r) in rows.iter().zip(&reference[1..]) {
            assert!((v[0] - r[0]).abs() < 1e-18);
            max_err = max_err.max((v[col] - r[k]).abs());
            peak = peak.max(r[k].abs());
        }
        eprintln!("{name} peak {peak:.6} V, max transient error {max_err:.6} V");
        assert!(peak > 0.005 && max_err < 0.002);
    }
    let ports = "P1 a 0 port=1\nP2 b 0 port=2\nP3 c 0 port=3\nP4 d 0 port=4";
    fs::write(
        b.0.join("sp.sp"),
        format!("Mixed-mode comparison\n{w}\n{ports}\n.sp lin 7 125meg 875meg 0"),
    )
    .unwrap();
    let sp = run("sp", "sp.sp", &["--mixed-mode"]);
    let header: Vec<_> = sp.lines().next().unwrap().split(',').collect();
    let col = |name: &str| header.iter().position(|s| *s == name).unwrap();
    assert_eq!(sp.lines().count(), 8);
    let mut worst = 0_f64;
    for line in sp.lines().skip(1) {
        let values = numbers(line.split(','), header.len());
        let hz = values[0];
        // With a symmetric pair, excitation of conductor a launches equal common
        // and differential waves. Unmix the return and transmission at both ends.
        let mut input = zams_solve::Complex64::default();
        let mut response = [input; 4];
        for r in &rows {
            let (s, c) = (-std::f64::consts::TAU * hz * r[0]).sin_cos();
            let z = zams_solve::Complex64::new(c, s);
            let incident = 0.5 * r[1];
            input += z * incident;
            for (v, x) in response.iter_mut().zip([
                r[2] - incident - r[3],
                r[2] - incident + r[3],
                r[4] - r[5],
                r[4] + r[5],
            ]) {
                *v += z * x;
            }
        }
        for (v, key) in response
            .into_iter()
            .zip(["sdd11", "scc11", "sdd21", "scc21"])
        {
            let target = zams_solve::Complex64::new(
                values[col(&format!("{key}_re"))],
                values[col(&format!("{key}_im"))],
            );
            worst = worst.max((v / input - target).abs());
        }
    }
    eprintln!("max transient vs frequency-domain mixed-mode |dS| {worst:.7}");
    assert!(worst < 0.002);
}

#[test]
fn sg13g2_data_rows_match_independent_ngspice47_bias_points() {
    let Some(b) = Bench::installed() else { return };
    let device = "SG13G2 row-wise amplifier bias
.include bundle/oracle/models/ihp_sg13g2_lv_flat_tt.mod
.options reltol=1e-9 abstol=1e-15 vntol=1e-11
Vdd rail 0 {supply}
Vin gate 0 {bias}
Rd rail out 3k
N1 out gate 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=1";
    let cases = [(1.2, 0.45, -20.), (0.95, 0.6, 80.), (1.1, 0.52, 27.)];
    let mut deck = format!("{device}\n.dc data=corners\n.data corners supply bias temp\n");
    for (supply, bias, temp) in cases {
        writeln!(deck, "{supply} {bias} {temp}").unwrap();
    }
    deck.push_str(".enddata\n.end\n");
    fs::write(b.0.join("dut.sp"), deck).unwrap();
    let run =
        |threads| success(b.cli_with("dc", &library("psp103"), "v(out)", &["--threads", threads]));
    let (serial, parallel) = thread_pair(run);
    assert_eq!(parallel, serial);
    let (_, body) = device.split_once('\n').unwrap();
    let mut spectre = format!(
        "simulator lang=spice\n{body}\nsimulator lang=spectre\nparameters supply=1.2 bias=0.45\ncorners paramset {{\nsupply bias temp\n"
    );
    for (supply, bias, temp) in cases {
        writeln!(spectre, "{supply} {bias} {temp}").unwrap();
    }
    spectre.push_str("}\ns sweep paramset=corners {\noperatingPoint dc\n}\n");
    fs::write(b.0.join("dut.sp"), spectre).unwrap();
    assert_eq!(parallel, run("20"));
    let mut rows = parallel.lines();
    assert_eq!(rows.next(), Some("corners,supply,bias,temp,v(out)"));
    for (i, (supply, bias, temp)) in cases.into_iter().enumerate() {
        let point = format!("{device}\n.param supply={supply} bias={bias}\n.temp {temp}");
        b.reference(&point, Some("psp103"), "op\nwrdata dc.dat v(out)");
        let expected = b.data("dc.dat", 2)[0][1];
        let row: Vec<f64> = rows
            .next()
            .unwrap()
            .split(',')
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(&row[..4], &[i as f64, supply, bias, temp]);
        assert!(
            (row[4] - expected).abs() <= 1e-6 + 1e-3 * expected.abs(),
            "corner {i}: {} vs {expected}",
            row[4]
        );
    }
    assert!(rows.next().is_none());
}

#[test]
fn qpac_qpxf_sg13g2_mixer_and_lna_vs_ngspice47() {
    let Some(b) = Bench::installed() else { return };
    let script = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/sp/qp_conversion.py");
    eprint!(
        "{}",
        success(
            Command::new(crate::PYTHON)
                .current_dir(&b.0)
                .arg(script)
                .arg(env!("CARGO_BIN_EXE_zams"))
                .output()
                .unwrap()
        )
    );
}

#[test]
fn sg13g2_spectre_altergroup_corners_match_standalone_and_ngspice47() {
    let Some(b) = Bench::installed() else { return };
    let mut sections = String::new();
    for corner in ["tt", "ff", "ss"] {
        writeln!(sections, "section mos_{corner}\nsimulator lang=spice\n.include bundle/oracle/models/ihp_sg13g2_lv_flat_{corner}.mod\nendsection").unwrap();
    }
    fs::write(b.0.join("corners.scs"), sections).unwrap();

    let circuit = "parameters bias=0.55
setup options temp=27 tnom=27 reltol=1e-9 iabstol=1e-15
supply (rail 0) vsource dc=1.2
vin (gate 0) vsource dc=bias mag=1
rd (rail out) resistor r=3k
simulator lang=spice
N1 out gate 0 0 sg13g2_lv_nmos_psp w=0.5u l=0.13u nf=1 mult=1 as=0.17p ad=0.17p ps=1.68u pd=1.68u dta=0 ngcon=2 delvto=0 factuo=1
simulator lang=spectre";
    let standalone = |corner| {
        format!("simulator lang=spectre\ninclude \"corners.scs\" section=mos_{corner}\n{circuit}\nbiasPoint dc\ngain ac freq=1M\n")
    };
    let corners = ["tt", "ff", "ss", "tt"];
    let mut grouped = standalone("tt");
    for (i, corner) in corners[1..].iter().enumerate() {
        writeln!(grouped, "change{i} altergroup {{\ninclude \"./corners.scs\" section=mos_{corner}\n}}\nop{i} dc\ngain{i} ac freq=1M").unwrap();
    }
    let write_deck = |s: &str| fs::write(b.0.join("dut.sp"), s).unwrap();
    let probes = [
        ("dc", "v(out)", "v(out)"),
        ("dc", "i(supply)", "i(supply)"),
        (
            "ac",
            "v(out)",
            "frequency_hz,real(v(out)),imag(v(out)),magnitude,phase_deg",
        ),
    ];
    let lib = library("psp103");
    write_deck(&grouped);
    let rows = probes.map(|(cmd, probe, header)| {
        let run = |threads| success(b.cli_with(cmd, &lib, probe, &["--threads", threads]));
        let (serial, parallel) = thread_pair(run);
        assert_eq!(serial, parallel);
        let mut lines = serial.lines();
        assert_eq!(lines.next().unwrap(), format!("alter,{header}"));
        let rows: Vec<_> = lines.map(str::to_owned).collect();
        assert_eq!(rows.len(), corners.len());
        rows
    });
    let mut volts = Vec::new();
    for (i, corner) in corners.into_iter().enumerate() {
        write_deck(&standalone(corner));
        for ((cmd, probe, _), rows) in probes.iter().zip(&rows) {
            let single = success(b.cli(cmd, &lib, probe));
            assert_eq!(rows[i], format!("{i},{}", single.lines().nth(1).unwrap()));
        }
        let point = format!(
            "SG13G2 common source {corner}\n.lib bundle/{IHP}/cornerMOSlv.lib mos_{corner}
.options temp=27 tnom=27 reltol=1e-9 abstol=1e-15
Vsupply rail 0 1.2
Vin gate 0 DC 0.55 AC 1
Rd rail out 3k
X1 out gate 0 0 sg13_lv_nmos w=0.5u l=0.13u ng=1 m=1"
        );
        b.reference(
            &point,
            Some("psp103"),
            "op\nwrdata dc.dat v(out) i(vsupply)\nac lin 1 1meg 1meg\nwrdata ac.dat v(out)",
        );
        let op = &b.data("dc.dat", 3)[0];
        let ac = &b.data("ac.dat", 3)[0];
        let v = numbers(rows[0][i].split(','), 2)[1];
        let current = numbers(rows[1][i].split(','), 2)[1];
        let gain = numbers(rows[2][i].split(','), 6);
        assert!(
            (v - op[1]).abs() <= VOLTAGE_LIMIT,
            "{corner}: {v} vs {op:?}"
        );
        assert!(
            (current - op[2]).abs() <= 1e-9 + RELATIVE_LIMIT * op[2].abs(),
            "{corner}: {current} vs {op:?}"
        );
        assert_eq!(gain[1], ac[0]);
        assert!(
            (gain[2] - ac[1]).hypot(gain[3] - ac[2]) <= RELATIVE_LIMIT * ac[1].hypot(ac[2]),
            "{corner}: {gain:?} vs {ac:?}"
        );
        eprintln!("mos_{corner} V(out)={v:.9} V, |ΔV|={:.3e} V, |ΔI|={:.3e} A, relative gain error={:.3e}",
            (v-op[1]).abs(), (current-op[2]).abs(), (gain[2]-ac[1]).hypot(gain[3]-ac[2])/ac[1].hypot(ac[2]));
        volts.push(v);
    }
    assert_eq!(volts[0].to_bits(), volts[3].to_bits());
    for (a, b) in [(0, 1), (0, 2), (1, 2)] {
        assert!((volts[a] - volts[b]).abs() > 0.01, "{volts:?}");
    }
}

#[test]
fn missing_explicit_vacask_fails_the_benchmark() {
    let bench = Bench::scratch();
    let run = Command::new(env!("CARGO_BIN_EXE_zams-bench"))
        .current_dir(&bench.0)
        .env("VACASK", "./missing-vacask")
        .env("ZAMS_OSDI_DIR", &bench.0)
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(
        !run.status.success() && err.contains("VACASK") && err.contains("missing-vacask"),
        "{err}"
    );
}

#[cfg(unix)]
#[test]
fn offline_pdk_install_and_doctor() {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/pdk");
    success(
        Command::new(crate::PYTHON)
            .current_dir(tests)
            .args(["-I", "-B", "install.py", env!("CARGO_BIN_EXE_zams")])
            .arg(root())
            .output()
            .unwrap(),
    );
}
