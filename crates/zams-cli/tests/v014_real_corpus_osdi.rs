//! Live Xschem probes. The CLI accepts voltage/branch probes. The OSDI
//! probes use the same deck loader, OP/DC solver and typed SPICE3 writer
//! as the CLI, through a small standalone host built only for live runs.
#[cfg(not(test))]
use std::{collections::BTreeMap, env, path::Path};
#[cfg(not(test))]
use zams_cli::test_support::{analysis, deck, wave, Result};

#[cfg(not(test))]
#[forbid(unsafe_code)]
pub fn export() -> Result<()> {
    use wave::raw::{
        write_raw_plots_atomic, Encoding, Observable, RawAnalysis, RawPlot, Sample, Sweep,
    };
    let mut args = env::args().skip(1);
    let library = args.next().unwrap();
    let workers = args.next().unwrap().parse()?;
    let output = args.next().unwrap();
    let flags = BTreeMap::from([("--osdi".into(), library)]);
    let mut deck = deck::load_deck(Path::new("dut.sp"), &flags)?;
    deck.set_dc_start()?;
    let mut circuit = deck.circuit()?;
    circuit.set_osdi_workers(workers);
    let resistances = deck.resistances(&circuit)?;
    let mut biases = Vec::new();
    let analysis = if let Some(axis) = &deck.dc {
        analysis::single_dc(
            &deck,
            &mut circuit,
            &resistances,
            &axis.source,
            &axis.values()?,
            &mut None,
            |v, x| biases.push((vec![Sample::Real(v)], x.to_vec())),
        )?;
        RawAnalysis::Dc(Sweep::Voltage, None)
    } else {
        let x = resistances.operating_point(&mut circuit, 0., None, None)?;
        biases.push((vec![], x));
        RawAnalysis::Op
    };

    let names: Vec<_> = args.collect();
    let signals: Vec<_> = names.iter().map(String::as_str).collect();
    // ngspice prefixes flattened paths with the device letter.
    let native: Vec<_> = deck
        .assembly_order()
        .into_iter()
        .filter(|(_, e)| deck::osdi_instance(&deck, e))
        .map(|(_, e)| format!("{}.{}", e.kind, e.name))
        .collect();
    for &label in &signals {
        let probe = Observable::parse(label)?;
        let Observable::Device { device, param } = &probe else {
            panic!("{label}")
        };
        let index = native
            .iter()
            .position(|name| name.eq_ignore_ascii_case(device))
            .unwrap_or_else(|| panic!("missing instance {device}"));
        let model = circuit.osdi_model_info(index).unwrap();
        let descriptor = if device.starts_with("n.") {
            "PSP103VA"
        } else {
            "bsim4_ecl"
        };
        assert!(
            model.name.eq_ignore_ascii_case(descriptor),
            "{label}: {}",
            model.name
        );
        let slot = probe
            .resolve_opvar(model)
            .unwrap_or_else(|| panic!("missing {label}"));
        let expected = match param.as_str() {
            "id" => "ng_id",
            "cgg" => "ng_cgg",
            "cgdo" => "ng_cgdo",
            "cgso" => "ng_cgso",
            _ => param,
        };
        assert_eq!(slot, expected, "{label} resolved against {}", model.name);
        for (row, x) in &mut biases {
            let [value] = circuit.dc_opvars(index, x, [slot])?;
            row.push(Sample::Real(value.unwrap()));
        }
    }
    let rows: Vec<_> = biases.iter().map(|(row, _)| row.as_slice()).collect();
    write_raw_plots_atomic(
        output,
        &[RawPlot {
            title: "OSDI device probes",
            analysis,
            encoding: Encoding::Binary,
            signals: &signals,
            rows: &rows,
        }],
    )?;
    Ok(())
}

#[cfg(test)]
#[path = "support/test_dir.rs"]
mod test_dir;

#[cfg(test)]
mod live {
    #![forbid(unsafe_code)]

    use super::test_dir;
    use std::{
        env,
        f64::consts::TAU,
        fs,
        path::{Path, PathBuf},
        process::{Command, Output},
    };
    use zams_cli::env_compat::{bundled_ngspice, executable_path, OSDI_DIR};
    use zams_cli::pdk_install::{current_bundle_dir, resolve_install_root};

    const ZAMS: &str = env!("CARGO_BIN_EXE_zams");
    const OPTIONS: &str = ".options temp=27 tnom=27 reltol=1e-8 abstol=1e-15 vntol=1e-10";
    const INVERTER: &str = include_str!("../../../examples/xschem/openrule1um_bsim3v3_inv.spice");
    type Trace = Vec<Vec<f64>>;

    fn run(cmd: &mut Command) -> Output {
        let out = cmd.output().unwrap_or_else(|e| panic!("{cmd:?}: {e}"));
        assert!(out.status.success(), "{cmd:?}: {out:?}");
        out
    }

    struct Scratch(PathBuf);

    impl Drop for Scratch {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    // Compile the export helper as a library. Ask Cargo for the exact dependency
    // paths so stale artifacts from other profiles are never selected.
    fn build_host(dir: &Path) -> PathBuf {
        use zams_cli::cosim_config::reader::Json;
        let manifest = Path::new(env!("CARGO_MANIFEST_DIR"));
        let artifacts = run(Command::new(env!("CARGO")).current_dir(manifest).args([
            "build",
            "--offline",
            "--locked",
            "--lib",
            "--message-format=json",
        ]));
        let mut libs = Vec::new();
        for line in std::str::from_utf8(&artifacts.stdout).unwrap().lines() {
            let Some((_, files)) = line.split_once(r#""filenames":"#) else {
                continue;
            };
            let paths = Json::new(files, "Cargo artifacts")
                .array(|j| j.string())
                .unwrap();
            libs.extend(
                paths
                    .into_iter()
                    .map(PathBuf::from)
                    .filter(|p| p.extension().is_some_and(|ext| ext == "rlib")),
            );
        }
        let rustc = || {
            let mut cmd = Command::new(env::var_os("RUSTC").unwrap_or_else(|| "rustc".into()));
            cmd.current_dir(dir).arg("--edition=2021");
            for path in &libs {
                cmd.arg("-L").arg(path.parent().unwrap());
            }
            cmd
        };
        let mut compile = rustc();
        for path in &libs {
            let name = path
                .file_stem()
                .unwrap()
                .to_str()
                .unwrap()
                .trim_start_matches("lib")
                .split('-')
                .next()
                .unwrap();
            if name.starts_with("zams_") {
                compile
                    .arg("--extern")
                    .arg(format!("{name}={}", path.display()));
            }
        }
        run(compile
            .args(["--crate-type=rlib", "--crate-name=device_host"])
            .env("CARGO_MANIFEST_DIR", manifest)
            .env("CARGO_PKG_VERSION", env!("CARGO_PKG_VERSION"))
            .arg(manifest.join("tests/v014_real_corpus_osdi.rs")));
        fs::write(
            dir.join("host.rs"),
            "fn main() { device_host::export().unwrap() }",
        )
        .unwrap();
        let exe = executable_path(dir.join("host"));
        run(rustc()
            .args([
                "--extern",
                "device_host=libdevice_host.rlib",
                "host.rs",
                "-o",
            ])
            .arg(&exe));
        exe
    }

    fn bsim3(root: &Path) -> PathBuf {
        if let Some(path) = env::var_os("ZAMS_BSIM3_OSDI").filter(|v| !v.is_empty()) {
            return std::path::absolute(path).unwrap();
        }
        let bundled = root.join("osdi/bsim3v3.osdi");
        if bundled.is_file() {
            return bundled;
        }
        // Older bundles omit BSIM3. VACASK ships Berkeley's sp_bsim3v3 in
        // mod/spice (the separate mod/bsim3v3.osdi is a different model).
        env::split_paths(&env::var_os("PATH").unwrap_or_default())
            .filter(|dir| dir.is_absolute())
            .filter_map(|dir| {
                zams_api::clean_canonicalize(&executable_path(dir.join("vacask"))).ok()
            })
            .find_map(|exe| {
                let lib = exe
                    .parent()?
                    .parent()?
                    .join("lib/vacask/mod/spice/bsim3v3.osdi");
                lib.is_file().then_some(lib)
            })
            .unwrap_or(bundled)
    }

    struct Suite {
        host: PathBuf,
        ng: PathBuf,
        bsim4: PathBuf,
        psp: PathBuf,
        bsim3: PathBuf,
        sky: String,
        ihp: String,
    }

    fn require_file(path: &Path) -> Result<(), String> {
        if path.metadata().is_ok_and(|m| m.is_file() && m.len() > 0) {
            Ok(())
        } else {
            Err(format!("missing or empty {}", path.display()))
        }
    }

    fn available(dir: &Path) -> Result<Suite, String> {
        let root = OSDI_DIR.absolute_path()?.unwrap_or_else(|| {
            let bundled = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/osdi");
            if bundled.is_dir() {
                bundled
            } else {
                resolve_install_root(None)
            }
        });
        let root = if root.join("current").is_file() {
            current_bundle_dir(&root).map_err(|e| e.to_string())?
        } else {
            root
        };
        let mut bsim4 = root.join("osdi/bsim4_ecl.osdi");
        let psp = root.join("osdi/psp103.osdi");
        let bsim3 = bsim3(&root);
        // The offline toolchain includes the models. Separate installations
        // use the same Tier 3 layout as v014_real_corpus.
        let (sky_root, ihp_root) = if root.join("pdk_models").is_dir() {
            (
                root.join("pdk_models/sky130-models"),
                root.join("pdk_models/ihp-sg13g2-models"),
            )
        } else {
            let models = env::var_os("ZAMS_TIER3_DIR")
                .map(PathBuf::from)
                .or_else(|| env::home_dir().map(|home| home.join("zams-tier3")))
                .ok_or("missing ZAMS_TIER3_DIR and home directory")?
                .join("pdks");
            (
                models.join("sky130A-models"),
                models.join("ihp-sg13g2-local"),
            )
        };
        let corner = ihp_root.join("models/cornerMOSlv.lib");
        let mut includes = vec![sky_root.join("models/parameters/lod.spice")];
        for cell in ["nfet_01v8", "pfet_01v8"] {
            for section in ["mismatch", "tt"] {
                includes.push(sky_root.join(format!(
                    "cells/{cell}/sky130_fd_pr__{cell}__{section}.corner.spice"
                )));
            }
        }
        for path in [&bsim4, &psp, &bsim3, &corner].into_iter().chain(&includes) {
            require_file(path)?;
        }
        let ng = [
            bundled_ngspice(&root),
            "ngspice-47".into(),
            "ngspice".into(),
        ]
        .into_iter()
        .find(|path| {
            Command::new(path).arg("-v").output().is_ok_and(|out| {
                out.status.success()
                    && String::from_utf8_lossy(&out.stdout)
                        .split_whitespace()
                        .any(|s| s == "ngspice-47")
            })
        })
        .ok_or("ngspice-47 unavailable")?;

        // Some installed adapters predate the appended BSIM4ask outputs. Build
        // the current adapter from the pinned offline inputs in our own directory.
        let info = run(Command::new(ZAMS)
            .args(["pdk", "inspect", "--osdi"])
            .arg(&bsim4));
        if !String::from_utf8_lossy(&info.stdout).contains("\"ng_id\"") {
            require_file(&root.join("tarballs/ngspice-47.tar.gz"))?;
            require_file(&root.join("osdi.h"))?;
            let script =
                Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/pdk/prepare_bsim4_ecl.py");
            bsim4 = dir.join("bsim4_ecl.osdi");
            run(
                Command::new(if cfg!(windows) { "python" } else { "python3" })
                    .arg(script)
                    .arg(&root)
                    .arg(&bsim4),
            );
        }

        let mut sky = format!("SKY130 TT\n{OPTIONS} scale=1u\n");
        for file in includes {
            sky.push_str(&format!(".include \"{}\"\n", file.display()));
        }
        // Reverse declaration order so the two BSIM4 probes must use assembled slots.
        sky.push_str(
            "Vd d 0 0.9
Vg g 0 0.85
Vdd dd 0 1.8
Xp d g dd dd sky130_fd_pr__pfet_01v8 w=2.25 l=.22
Xn d g 0 0 sky130_fd_pr__nfet_01v8 w=1.15 l=.22\n",
        );
        let ihp = format!(
            "IHP SG13G2 TT
{OPTIONS}
.lib \"{}\" mos_tt
Vd d 0 1.2
Vg g 0 0.85
Xm1 d g 0 0 sg13_lv_nmos w=0.5u l=0.13u ng=1 m=1\n",
            corner.display()
        );
        Ok(Suite {
            host: build_host(dir),
            ng,
            bsim4,
            psp,
            bsim3,
            sky,
            ihp,
        })
    }

    struct Case<'a> {
        host: Option<&'a Path>,
        body: &'a str,
        library: &'a Path,
        card: &'a str,
        signals: Vec<(String, &'static str)>,
    }

    // Read the actual binary payload independently of the writer and CLI stdout.
    // Check the entire schema (including the scale) and reject trailing bytes.
    fn decode(mut bytes: &[u8], plot: &str, variables: &[(String, &str)]) -> Trace {
        let mut line = || {
            let pos = bytes.iter().position(|&b| b == b'\n').unwrap();
            let (text, rest) = bytes.split_at(pos);
            bytes = &rest[1..];
            std::str::from_utf8(text).unwrap()
        };
        assert!(line().starts_with("Title: "));
        assert!(line().starts_with("Date: "));
        assert!(line().starts_with("Command: "));
        assert_eq!(line(), format!("Plotname: {plot}"));
        assert_eq!(line(), "Flags: real");
        assert_eq!(line(), format!("No. Variables: {}", variables.len()));
        let points: usize = line()
            .strip_prefix("No. Points: ")
            .unwrap()
            .trim()
            .parse()
            .unwrap();
        assert_eq!(line(), "Variables:");
        for (i, (label, unit)) in variables.iter().enumerate() {
            assert_eq!(line(), format!("\t{i}\t{label}\t{unit}"));
        }
        assert_eq!(line(), "Binary:");
        let stride = 8 * variables.len();
        assert_eq!(bytes.len(), points * stride);
        bytes
            .chunks_exact(stride)
            .map(|row| {
                row.as_chunks::<8>()
                    .0
                    .iter()
                    .copied()
                    .map(f64::from_le_bytes)
                    .collect()
            })
            .collect()
    }

    impl Case<'_> {
        fn native(&self, savecurrent: bool) -> Trace {
            let dir = Scratch(test_dir::create("osdi-corpus"));
            let option = if savecurrent {
                ".option savecurrent\n"
            } else {
                ""
            };
            fs::write(
                dir.0.join("dut.sp"),
                format!("{}{option}{}\n.end\n", self.body, self.card),
            )
            .unwrap();
            let mut variables = self.signals.clone();
            let (command, plot) = if self.card == ".op" {
                ("dc", "Operating Point")
            } else if self.card.starts_with(".dc ") {
                variables.insert(0, ("v(v-sweep)".into(), "voltage"));
                ("dc", "DC transfer characteristic")
            } else {
                variables.insert(0, ("time".into(), "time"));
                ("tran", "Transient Analysis")
            };
            let probes = self
                .signals
                .iter()
                .map(|(s, _)| s.as_str())
                .collect::<Vec<_>>()
                .join(",");
            let solve = |threads: &str| {
                let path = format!("{threads}.raw");
                if let Some(host) = self.host {
                    run(Command::new(host)
                        .current_dir(&dir.0)
                        .arg(self.library)
                        .args([threads, &path])
                        .args(self.signals.iter().map(|(label, _)| label)));
                    return fs::read(dir.0.join(path)).unwrap();
                }
                let out = run(Command::new(ZAMS)
                    .current_dir(&dir.0)
                    .args([
                        command,
                        "--netlist",
                        "dut.sp",
                        "--threads",
                        threads,
                        "--osdi",
                    ])
                    .arg(self.library)
                    .args(["--probe", &probes, "--raw-out", &path]));
                if savecurrent {
                    assert!(String::from_utf8_lossy(&out.stderr)
                        .contains("ignoring .option savecurrent"));
                }
                fs::read(dir.0.join(path)).unwrap()
            };
            let bytes = solve("1");
            assert!(
                bytes == solve("4"),
                "{} {probes}: expected 0 ULP between 1T and 4T RAW files",
                self.card
            );
            decode(&bytes, plot, &variables)
        }

        fn reference(&self, ng: &Path, preload: bool, calculations: &str, extra: &str) -> Trace {
            let dir = Scratch(test_dir::create("osdi-corpus"));
            // pre_osdi treats quotes as literal path characters.
            let preload = if preload {
                fs::copy(self.library, dir.0.join("psp103.osdi")).unwrap();
                "pre_osdi ./psp103.osdi"
            } else {
                ""
            };
            let probes = self
                .signals
                .iter()
                .map(|(s, _)| {
                    // ngspice save/wrdata uses the unwrapped device ask.
                    s.strip_prefix("i(@")
                        .map_or(s.as_str(), |_| &s[2..s.len() - 1])
                })
                .collect::<Vec<_>>()
                .join(" ");
            let input = format!(
                "{}{}
.control
{preload}
set numdgt=17
set wr_singlescale
save {probes}
run
{calculations}
wrdata oracle.dat {probes} {extra}
quit
.endc
.end
",
                self.body, self.card
            );
            fs::write(dir.0.join("oracle.sp"), input).unwrap();
            let out = run(Command::new(ng)
                .current_dir(&dir.0)
                .env("LC_ALL", "C")
                .args(["-n", "-b", "oracle.sp"]));
            // A failed control command can still return success.
            let log = format!(
                "{}{}",
                String::from_utf8_lossy(&out.stdout),
                String::from_utf8_lossy(&out.stderr)
            )
            .to_ascii_lowercase();
            let file = dir.0.join("oracle.dat");
            assert!(
                file.is_file() && !log.contains("error") && !log.contains("aborted"),
                "{log}"
            );
            let mut rows = vec![];
            for line in fs::read_to_string(file).unwrap().lines() {
                let mut row: Vec<f64> = line
                    .split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect();
                assert_eq!(
                    row.len(),
                    1 + self.signals.len() + extra.split_whitespace().count()
                );
                assert!(row.iter().all(|v| v.is_finite()));
                if self.card == ".op" {
                    row.remove(0); // wrdata adds a scale even at a single bias.
                }
                rows.push(row);
            }
            assert!(!rows.is_empty() && rows.windows(2).all(|p| p[0][0] < p[1][0]));
            rows
        }
    }

    fn close(name: &str, a: f64, b: f64, limit: f64) {
        assert!(
            a.is_finite() && b.is_finite() && (a - b).abs() <= limit,
            "{name}: Zams {a:e}, ngspice-47 {b:e}, tolerance {limit:e}"
        );
    }

    fn compare_dc(
        case: &Case,
        expected: &Trace,
        points: usize,
        tolerance: impl Fn(&str, f64) -> f64,
    ) -> Trace {
        let actual = case.native(false);
        assert_eq!(actual.len(), points);
        assert_eq!(expected.len(), points);
        let scale = usize::from(points > 1);
        for (a, b) in actual.iter().zip(expected) {
            if scale == 1 {
                close("DC sweep", a[0], b[0], 1e-12);
            }
            for (i, (name, unit)) in case.signals.iter().enumerate() {
                let target = b[i + scale];
                close(name, a[i + scale], target, tolerance(unit, target));
            }
        }
        actual
    }

    fn sky130(suite: &Suite) {
        let mut signals = vec![];
        let mut calculations = String::new();
        for kind in ["n", "p"] {
            let m = format!("@m.x{kind}.msky130_fd_pr__{kind}fet_01v8");
            signals.push((format!("i({m}[id])"), "current"));
            for param in ["cgg", "cgdo", "cgso"] {
                signals.push((format!("{m}[{param}]"), "capacitance"));
            }
            signals.push((format!("{m}[gm]"), "conductance"));
            calculations.push_str(&format!(
                "let ft{kind} = {m}[gm] / (2*pi*({m}[cgg]+{m}[cgdo]+{m}[cgso]))\n"
            ));
        }
        for (card, points) in [(".op", 1), (".dc Vg 0.4 1.4 0.1", 11)] {
            let case = Case {
                host: Some(&suite.host),
                body: &suite.sky,
                library: &suite.bsim4,
                card,
                signals: signals.clone(),
            };
            let oracle = case.reference(&suite.ng, false, &calculations, "ftn ftp");
            // Relative only, even for sub-fF overlaps and subthreshold currents.
            let rows = compare_dc(&case, &oracle, points, |_, y| 2e-6 * y.abs());
            let scale = usize::from(points > 1);
            for (row, expected) in rows.iter().zip(&oracle) {
                for (i, &[id, cgg, cgdo, cgso, gm]) in
                    row[scale..].as_chunks::<5>().0.iter().enumerate()
                {
                    assert!(id > 0. && cgg > 0. && cgdo > 0. && cgso > 0. && gm > 0.);
                    let ft = gm / (TAU * (cgg + cgdo + cgso));
                    let target = expected[row.len() + i];
                    close("SKY130 fT (Hz)", ft, target, 2e-6 * target);
                }
            }
        }
    }

    fn sg13g2(suite: &Suite) {
        for (card, points) in [(".op", 1), (".dc Vg 0.2 1.2 0.1", 11)] {
            let case = Case {
                host: Some(&suite.host),
                body: &suite.ihp,
                library: &suite.psp,
                card,
                signals: vec![
                    ("i(@n.xm1.nsg13_lv_nmos[ids])".into(), "current"),
                    ("i(@n.xm1.nsg13_lv_nmos[ide])".into(), "current"),
                ],
            };
            let oracle = case.reference(&suite.ng, true, "", "");
            // No absolute current floor. Even the smallest channel/terminal
            // difference must be resolved, with the correct sign, at every bias.
            let rows = compare_dc(&case, &oracle, points, |_, y| 1e-10 * y.abs());
            for (row, reference) in rows.iter().zip(oracle) {
                let [ids, ide] = *row.last_chunk::<2>().unwrap();
                let [channel, drain] = *reference.last_chunk::<2>().unwrap();
                assert_ne!(ids, ide, "{card}: aliased PSP103 currents");
                assert_ne!(channel, drain);
                close(
                    "ide - ids",
                    ide - ids,
                    drain - channel,
                    1e-6 * (drain - channel).abs(),
                );
            }
        }
    }

    fn openrule1um(suite: &Suite) {
        let (circuit, commands) = INVERTER.split_once("\n.op\n").unwrap();
        let body = format!("{circuit}\n.options reltol=1e-7 abstol=1e-14 vntol=1e-9\n");
        for kind in ["nmos", "pmos"] {
            assert!(body.contains(&format!("{kind} level=8 version=3.3.0")));
        }
        let mut cards = commands.lines();
        for (card, points) in [
            (".op", 1),
            (cards.next().unwrap(), 34),
            (cards.next().unwrap(), 200),
        ] {
            let case = Case {
                host: None,
                body: &body,
                library: &suite.bsim3,
                card,
                signals: vec![
                    ("v(in)".into(), "voltage"),
                    ("v(out)".into(), "voltage"),
                    ("i(vdd)".into(), "current"),
                ],
            };
            let oracle = case.reference(&suite.ng, false, "", "");
            let rows = if card.starts_with(".tran ") {
                let rows = case.native(false);
                assert_eq!(rows.len(), points);
                close("start", oracle[0][0], 0., 0.);
                close("stop", oracle.last().unwrap()[0], 20e-9, 1e-18);
                // ngspice uses adaptive time steps. Interpolate each signal onto
                // every 100 ps Zams print time, including both switching edges.
                for (i, row) in rows.iter().enumerate() {
                    let t = row[0];
                    close("time", t, (i + 1) as f64 * 100e-12, 1e-18);
                    let j = oracle.partition_point(|r| r[0] < t).min(oracle.len() - 1);
                    let (a, b) = (&oracle[j - 1], &oracle[j]);
                    let fraction = (t - a[0]) / (b[0] - a[0]);
                    // Allow 1 mV on voltages and 0.5 uA on supply current at
                    // pulse corners, where the capacitive current jumps.
                    for (k, limit) in [(1, 1e-3), (2, 1e-3), (3, 5e-7)] {
                        let v = a[k] + fraction * (b[k] - a[k]);
                        close(&case.signals[k - 1].0, row[k], v, limit);
                    }
                }
                assert!(rows[0][2] > 3.2 && rows[79][2] < 0.1 && rows[199][2] > 3.2);
                rows
            } else {
                compare_dc(&case, &oracle, points, |unit, _| match unit {
                    "current" => 1e-12,
                    _ => 5e-6,
                })
            };
            let with_option = case.native(true);
            assert_eq!(with_option.len(), points);
            assert!(
                rows.iter()
                    .flatten()
                    .map(|x| x.to_bits())
                    .eq(with_option.iter().flatten().map(|x| x.to_bits())),
                "{card}: .option savecurrent changed the output"
            );
        }
    }

    #[test]
    fn live_osdi_raw_1t_4t_and_ngspice47_parity() {
        let dir = Scratch(test_dir::create("osdi-corpus"));
        let suite = match available(&dir.0) {
            Ok(suite) => suite,
            Err(reason) => {
                assert!(
                    env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref() != Ok("1"),
                    "ZAMS_REQUIRE_PDK_BUNDLES=1: {reason}"
                );
                eprintln!("skipping live OSDI corpus: {reason}");
                return;
            }
        };
        sky130(&suite);
        sg13g2(&suite);
        openrule1um(&suite);
    }
}
