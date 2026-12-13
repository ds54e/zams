use super::{
    csv, env, finite, fs, run, stdout, vacask, Command, Path, PathBuf, Report, Row, State, Work,
};
use std::fmt::Write as _;

// Shared with pdk_certification, including the activity and grid requirements.
include!("../../../tests/silicon_corpus/inventory.rs");

pub(super) const NG: &str = "ngspice-47 KLU";
const DIVIDER: &str = include_str!("divider.sp");
const SWEEP: &str = "dc Vin 0 1 0.001";

#[derive(Clone, Copy)]
struct Engines<'a> {
    ng: Option<&'a Path>,
    vacask: Option<&'a Path>,
}

pub(super) fn executable(key: &str, names: &[&str]) -> Option<PathBuf> {
    if let Some(path) = env::var_os(key).filter(|path| !path.is_empty()) {
        let p = PathBuf::from(path);
        return Some(if p.components().count() > 1 {
            std::path::absolute(&p).ok()?
        } else {
            p
        });
    }
    env::split_paths(&env::var_os("PATH")?).find_map(|dir| {
        names
            .iter()
            .map(|name| dir.join(name))
            .find(|p| p.is_file())
            .and_then(|p| p.canonicalize().ok())
    })
}

pub fn benchmark(work: &Work, report: &mut Report) -> super::Result<()> {
    let bundle = zams_cli::env_compat::osdi_dir(None)?;
    let bundled = bundle.join("local/bin/ngspice");
    let ng = if env::var_os("NGSPICE").is_none() && bundled.is_file() {
        Some(bundled)
    } else {
        executable("NGSPICE", &["ngspice-47", "ngspice"])
    };
    let ng = match ng.as_deref() {
        Some(p) => match work
            .command(p)
            .arg("--version")
            .output()
            .map_err(Into::into)
            .and_then(stdout)
        {
            Ok(version) if version.split_whitespace().any(|s| s == "ngspice-47") => Some(p),
            _ => {
                eprintln!("Expected ngspice-47");
                None
            }
        },
        None => None,
    };
    let vacask = vacask::executable(work)?;
    report.vacask_absent = vacask.is_none();
    let engines = Engines {
        ng,
        vacask: vacask.as_deref(),
    };
    comparison(work, report, engines);
    for kit in &KITS {
        let installed = if bundle.is_dir() || zams_cli::env_compat::OSDI_DIR.get().is_some() {
            Some(install(work, &bundle, kit))
        } else {
            None
        };
        if let Some(Err(e)) = &installed {
            eprintln!("{} installation failed: {e}", kit.name);
        }
        if let (Some(exe), Some(Ok(files))) = (engines.vacask, &installed) {
            if kit.name == "SKY130" {
                vacask::probe_ecl(work, exe, &files.model)?;
            }
        }
        for case in inventory(kit) {
            let mut row = Row::new(kit.name, case.name);
            row.input(&format!("{}.{}\n.end\n", case.body, case.analysis));
            let result = match &installed {
                None => {
                    row.state = State::Skip;
                    Ok(())
                }
                Some(Err(_)) => Err("kit unavailable".into()),
                Some(Ok(kit_files)) => {
                    case.measure(work, kit, kit_files, engines, &mut row, report)
                }
            };
            report.record(row, result);
        }
    }
    Ok(())
}

struct Installed {
    model: String,
    cards: String,
    receipt: String,
}

fn install(work: &Work, bundle: &Path, kit: &Kit) -> super::Result<Installed> {
    // Use zams' checked offline installer, including the pinned ECL builder.
    let key = kit.name.to_lowercase();
    stdout(
        work.cli(&["pdk", "install", &key, "--from"])
            .arg(bundle)
            .output()?,
    )?;
    let receipt = fs::read_to_string(work.dir.join("cache/pdk").join(&key))?;
    let (engine, cards) = receipt
        .trim()
        .split_once(' ')
        .ok_or("invalid kit receipt")?;
    if cards == "-" {
        return Err("missing foundry cards".into());
    }
    let (model, lib) = if key == "sg13g2" {
        ("psp103.osdi", "cornerMOSlv.lib mos_tt")
    } else {
        (
            "bsim4_ecl.osdi",
            "models/sky130.lib.spice tt\n.options scale=1u",
        )
    };
    Ok(Installed {
        model: format!("cache/pdk/{engine}/{model}"),
        cards: format!(".lib cache/pdk/{cards}/{lib}"),
        receipt,
    })
}

impl Case {
    fn measure(
        &self,
        work: &Work,
        kit: &Kit,
        files: &Installed,
        engines: Engines,
        row: &mut Row,
        report: &mut Report,
    ) -> super::Result<()> {
        let body = self.body.replace(kit.corner, &files.cards);
        let deck = format!("{body}.{}\n.end\n", self.analysis);
        row.input(&format!("{}{deck}", files.receipt));
        fs::write(work.dir.join("dut.sp"), deck)?;
        let (action, header) = self.command();
        let command = |threads: &str| -> Command {
            let mut cmd = work.cli(&[
                action,
                "--netlist",
                "dut.sp",
                "--osdi",
                &files.model,
                "--threads",
                threads,
            ]);
            if action != "noise" {
                cmd.args(["--probe", "v(out)"]);
            }
            cmd
        };
        let (one, ns) = run(&mut command("1"))?;
        let many = command("20").output()?;
        if one.status != many.status || one.stdout != many.stdout || one.stderr != many.stderr {
            return Err("1/20 thread mismatch".into());
        }
        let err = String::from_utf8_lossy(&one.stderr);
        if one.status.code() == Some(1)
            && (err.contains("DC portfolio exhausted without a clean operating point")
                || err.contains("Newton iteration limit"))
        {
            row.state = State::Nonconverged;
            return Ok(());
        }
        let rows = csv(&stdout(one)?, header)?;
        self.validate(&rows, kit)?;
        row.metrics.push(("points", rows.len() as f64));
        if matches!(action, "dc" | "sim") {
            let Some(ng) = engines.ng else {
                row.state = State::Skip;
                return Ok(());
            };
            let model = (kit.name == "SG13G2").then_some(files.model.as_str());
            let (reference, t) = reference(work, ng, &body, &self.analysis, model)?;
            let worst = compare(&rows, &reference, &self.grid)?;
            row.metrics.push(("max_error_v", worst));
            let name = format!("{}/{}", kit.name, self.name);
            report.time(&name, NG, ns, t);
            Trace {
                rows: &rows,
                ns,
                grid: &self.grid,
                tran: action == "sim",
            }
            .compare_vacask(
                work,
                report,
                engines.vacask,
                &name,
                Some(&files.model),
                Some(worst),
            );
        }
        Ok(())
    }
}

fn reference(
    work: &Work,
    ng: &Path,
    body: &str,
    analysis: &str,
    model: Option<&str>,
) -> super::Result<(Vec<Vec<f64>>, u128)> {
    let preload = model
        .map(|p| format!("pre_osdi ./{p}\n"))
        .unwrap_or_default();
    let tran = analysis.starts_with("tran ");
    let linearize = if tran { "linearize v(out)\n" } else { "" };
    let deck = format!("{body}.option klu\n.control\n{preload}set numdgt=17\nset wr_singlescale\n{analysis}\n{linearize}wrdata wave.dat v(out)\nquit\n.endc\n.end\n");
    fs::write(work.dir.join("ref.sp"), deck)?;
    let wave = work.dir.join("wave.dat");
    fs::write(&wave, "")?;
    let (out, t) = run(work.command(ng).args(["-n", "-b", "ref.sp"]))?;
    let log = format!(
        "{}{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    if !out.status.success()
        || !log.contains("Using KLU as Direct Linear Solver")
        || log.to_lowercase().contains("error")
        || log.contains("aborted")
    {
        return Err(format!("ngspice KLU failed: {log}").into());
    }
    let mut rows = Vec::new();
    for line in fs::read_to_string(wave)?.lines() {
        let pair = line
            .split_whitespace()
            .map(finite)
            .collect::<super::Result<Vec<_>>>()?;
        if pair.len() != 2 {
            return Err("invalid wrdata".into());
        }
        rows.push(pair);
    }
    if tran {
        if rows.first().is_none_or(|r| r[0] != 0.) {
            return Err("missing time zero".into());
        }
        rows.remove(0);
    }
    Ok((rows, t))
}

pub fn compare(rows: &[Vec<f64>], reference: &[Vec<f64>], grid: &[f64]) -> super::Result<f64> {
    if grid.is_empty() || rows.iter().chain(reference).any(|r| r.len() != 2) {
        return Err("invalid voltage trace".into());
    }
    check_grid(rows, grid)?;
    check_grid(reference, grid)?;
    let worst = rows
        .iter()
        .zip(reference)
        .map(|(a, b)| (a[1] - b[1]).abs())
        .fold(0f64, f64::max);
    if worst > 2e-3 {
        return Err(format!("peak error {worst:e} V exceeds 2 mV").into());
    }
    Ok(worst)
}

// Reuse each validated one-thread zams run and its KLU comparison. Optional
// VACASK rows belong to a separate table, never to the 60 Tier-A rows.
struct Trace<'a> {
    rows: &'a [Vec<f64>],
    grid: &'a [f64],
    ns: u128,
    tran: bool,
}

impl Trace<'_> {
    fn compare_vacask(
        &self,
        work: &Work,
        report: &mut Report,
        exe: Option<&Path>,
        name: &str,
        model: Option<&str>,
        ng_error: Option<f64>,
    ) {
        let mut row = Row::new(
            model
                .and_then(|m| m.rsplit('/').next())
                .unwrap_or("divider"),
            name,
        );
        row.metrics.push(("points", self.grid.len() as f64));
        if let Some(err) = ng_error {
            row.metrics.push(("ngspice_max_error_v", err));
        }
        let result = (|| -> super::Result<()> {
            row.input(&fs::read_to_string(work.dir.join("dut.sp"))?);
            let Some(exe) = exe else {
                row.state = State::Skip;
                return Ok(());
            };
            let (other, t) = vacask::simulate(work, exe, model, self.tran, self.grid, &mut row)?;
            let worst = compare(self.rows, &other, self.grid)?;
            row.metrics.push(("vacask_max_error_v", worst));
            report.time(name, vacask::NAME, self.ns, t);
            Ok(())
        })();
        report.three_way(row, result);
    }
}

fn comparison(work: &Work, report: &mut Report, engines: Engines) {
    let grid: Vec<_> = (0..=1000).map(|i| f64::from(i) / 1000.).collect();
    let mut base = Row::new("DC divider", "zams");
    let deck = format!("{DIVIDER}.{SWEEP}\n.end\n");
    base.input(&deck);
    let zams = || -> super::Result<_> {
        fs::write(work.dir.join("dut.sp"), deck)?;
        let (out, ns) = run(&mut work.cli(&[
            "dc",
            "--netlist",
            "dut.sp",
            "--threads",
            "1",
            "--probe",
            "v(out)",
        ]))?;
        let rows = csv(&stdout(out)?, "source_value,v(out)")?;
        check_grid(&rows, &grid)?;
        if rows.iter().any(|r| (r[1] - r[0] / 2.).abs() > 1e-9) {
            return Err("divider gain != 0.5".into());
        }
        Ok((rows, ns))
    };
    let actual = zams();
    match &actual {
        Ok(_) => base.metrics.push(("points", grid.len() as f64)),
        Err(e) => {
            eprintln!("{e}");
            base.state = State::Fail;
        }
    }
    report.record(base, Ok(()));
    let mut row = Row::new("DC divider", NG);
    row.input(&format!("{DIVIDER}{SWEEP}"));
    let result = (|| -> super::Result<f64> {
        let ng = engines.ng.ok_or("requires ngspice-47 with KLU")?;
        let (rows, ns) = actual.as_ref().map_err(|_| "missing zams comparison")?;
        let (reference, t) = reference(work, ng, DIVIDER, SWEEP, None)?;
        let worst = compare(rows, &reference, &grid)?;
        row.metrics.push(("max_error_v", worst));
        report.time("DC divider", NG, *ns, t);
        Ok(worst)
    })();
    let ng_error = result.as_ref().ok().copied();
    report.record(row, result.map(|_| ()));
    if let Ok((rows, ns)) = actual {
        Trace {
            rows: &rows,
            grid: &grid,
            ns,
            tran: false,
        }
        .compare_vacask(work, report, engines.vacask, "DC divider", None, ng_error);
    }
}

#[test]
fn vacask_sweep_checks_real_voltage_vector_and_length() {
    let mut rawfile = b"Flags: real\nNo. Variables: 2\nNo. Points: 1001\nVariables:\n 0 bias voltage\n 1 out voltage\nBinary:\n".to_vec();
    for i in 0..=1000 {
        let v = f64::from(i) * 0.001;
        rawfile.extend(v.to_ne_bytes());
        rawfile.extend((v / 2.).to_ne_bytes());
    }
    assert_eq!(vacask::raw(&rawfile, "bias").unwrap()[500], [0.5, 0.25]);
    rawfile.pop();
    assert!(vacask::raw(&rawfile, "bias").is_err());
}
