//! Compare the actual CLI table to independent fixed-grid forward solves.
//! Each perturbation re-elaborates the foundry subcircuit and its geometry bin.
use std::{collections::BTreeMap, fs, path::Path, process::Command};
use zams_solve::{parse_spice_str, Simulator};

#[path = "../support/osdi_dir.rs"]
mod osdi_dir;
#[path = "../support/test_dir.rs"]
mod test_dir;

fn available(paths: &[&Path]) -> bool {
    if let Some(path) = paths
        .iter()
        .find(|p| !p.metadata().is_ok_and(|m| m.is_file() && m.len() > 0))
    {
        assert!(
            std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref() != Ok("1"),
            "required PDK file missing or empty: {}",
            path.display()
        );
        eprintln!("skipping optional PDK check, missing {}", path.display());
        return false;
    }
    true
}

fn table(src: &str, library: &Path) -> BTreeMap<String, (f64, f64)> {
    let dir = test_dir::create("zams-sens-osdi");
    fs::write(dir.join("circuit.sp"), src).unwrap();
    let run = |threads: &str, args: &[&str]| {
        let output = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(["sens", "--netlist", "circuit.sp", "--osdi"])
            .arg(library)
            .args(["--threads", threads])
            .args(args)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{args:?} {}",
            String::from_utf8_lossy(&output.stderr)
        );
        String::from_utf8(output.stdout).unwrap()
    };
    let full = run("1", &["--probe", "tran(v(out))"]);
    // CSV uses round-trip precision. Compare every column, including order and sign.
    for threads in ["1", "8"] {
        for args in [
            ["--probe", "tran(v(out))"],
            ["--checkpoints", "2"],
            ["--checkpoints", "4"],
            ["--probe", "tran(v(out),checkpoints=4)"],
            ["--checkpoints", "8"],
        ] {
            assert_eq!(run(threads, &args), full, "{threads}T {args:?}");
        }
    }
    fs::remove_dir_all(dir).unwrap();
    let mut lines = full.lines();
    assert_eq!(lines.next(), Some("parameter,value,derivative"));
    let mut rows = BTreeMap::new();
    for line in lines {
        let mut fields = line.split(',');
        let label = fields.next().unwrap().trim_matches('"');
        let value = fields.next().unwrap().parse::<f64>().unwrap();
        let d = fields.next().unwrap().parse::<f64>().unwrap();
        assert!(fields.next().is_none() && value.is_finite() && d.is_finite());
        assert!(
            rows.insert(label.to_owned(), (value, d)).is_none(),
            "{label}"
        );
    }
    rows
}

fn terminal(src: &str, library: &Path) -> (f64, Vec<u64>) {
    let mut deck = parse_spice_str(src, None).unwrap();
    assert!(deck.libraries.is_empty());
    deck.libraries.push(library.to_owned());
    // SAFETY: only the selected trusted native model from the local PDK bundle is loaded.
    let circuit = unsafe { deck.build_circuit() }.unwrap();
    assert!(circuit.traits().osdi);
    let out = circuit.node("out").unwrap();
    let stop = deck.tran.unwrap().1;
    let mut cfg = deck.transient_config().unwrap();
    // TSTEP is just the CLI print interval. Resolve the independent forward
    // differences on the same fine uniform grid as the passive checks.
    cfg.adaptive = false;
    cfg.max_step = stop / 1024.;
    cfg.initial_step = cfg.max_step;
    let mut sim = Simulator::new(circuit, cfg, vec![], true).unwrap();
    let mut mesh = vec![];
    while sim.time < stop {
        let (step, _) = sim.step(stop).unwrap();
        mesh.push(step.end.to_bits());
    }
    assert!(mesh.len() > 8);
    (sim.voltage(out), mesh)
}

// All geometry inputs here are independent of the diffusion parasitics.
// Write W/L in deck units, but divide by the actual span in metres.
fn check(name: &str, library: &Path, src: &str, scale: f64) -> usize {
    let rows = table(src, library);
    let (_, mesh) = terminal(src, library);
    let mut count = 0;
    let mut worst = 0_f64;
    for card in src
        .lines()
        .filter(|line| line.starts_with(['X', 'N', 'R', 'C']))
    {
        let fields: Vec<_> = card.split_ascii_whitespace().collect();
        let inst = fields[0].to_ascii_lowercase();
        let (label, first) = match card.as_bytes()[0] {
            b'X' => (format!("{inst}.m{}", fields[5]), 6),
            b'N' => (inst, 6),
            _ => (inst, 3),
        };
        for (i, field) in fields.iter().enumerate().skip(first) {
            let (axis, literal) = field.split_once('=').unwrap_or(("", field));
            if axis == "nf" {
                // These cards constrain finger counts to integers.
                assert!(!rows.contains_key(&format!("{label}.nf")));
                continue;
            }
            let key = if axis.is_empty() {
                label.clone()
            } else {
                format!("{label}.{axis}")
            };
            let (nominal, adjoint) = rows
                .get(&key)
                .unwrap_or_else(|| panic!("missing {key}: {rows:?}"));
            let unit = if matches!(axis, "w" | "l") { scale } else { 1. };
            let x = literal.parse::<f64>().unwrap();
            assert!(
                (nominal / (x * unit) - 1.).abs() < 1e-12,
                "{key}: {nominal}"
            );
            let solve = |v: f64| {
                let changed = if axis.is_empty() {
                    v.to_string()
                } else {
                    format!("{axis}={v}")
                };
                let mut replacement = fields.clone();
                replacement[i] = &changed;
                let (voltage, grid) = terminal(&src.replace(card, &replacement.join(" ")), library);
                assert_eq!(grid, mesh, "{key}");
                voltage
            };
            let (hi, lo) = (x * (1. + 1e-5), x * (1. - 1e-5));
            let fd = (solve(hi) - solve(lo)) / ((hi - lo) * unit);
            let relative = ((adjoint - fd) / fd).abs();
            assert!(
                fd.is_finite() && fd != 0. && *adjoint != 0. && relative <= 1e-4,
                "{name} {key}: adjoint {adjoint:e}, FD {fd:e}, relative {relative:e}"
            );
            worst = worst.max(relative);
            count += 1;
        }
    }
    eprintln!("{name}: {count} nonzero central differences, worst relative error {worst:e}, 0 ULP across budgets and threads");
    count
}

const OPTIONS: &str = ".options temp=27 tnom=27 method=trbdf2 reltol=1e-10 vntol=1e-13";
const TRAN: &str = ".tran 62.5p 1n\n.sens v(out)\n.end";

#[test]
fn sky130_tt_bsim4_inverter_and_five_transistor_ota() {
    let root = osdi_dir::osdi_dir();
    let lib = root.join("osdi/bsim4_ecl.osdi");
    let pdk = root.join("pdk_models/sky130-models");
    let lod = pdk.join("models/parameters/lod.spice");
    if !available(&[&lib, &lod]) {
        return;
    }
    let mut head = format!(
        "* SKY130 TT\n{OPTIONS} scale=1u\n.include \"{}\"\n",
        lod.display()
    );
    for cell in ["nfet_01v8", "pfet_01v8"] {
        for section in ["mismatch", "tt"] {
            let card = pdk.join(format!(
                "cells/{cell}/sky130_fd_pr__{cell}__{section}.corner.spice"
            ));
            head.push_str(&format!(".include \"{}\"\n", card.display()));
        }
    }
    let inverter = format!(
        "{head}Vdd dd 0 1.8
Vin in 0 pwl(0 .45 1n 1.15)
Xn out in 0 0 sky130_fd_pr__nfet_01v8 w=1.15 l=.22 m=1.2
Xp out in dd dd sky130_fd_pr__pfet_01v8 w=2.25 l=.22 m=1.1
Rload out 0 18000
Cload out 0 85e-15
{TRAN}"
    );
    let ota = format!(
        "{head}Vdd dd 0 1.8
Vin in 0 pwl(0 .88 1n .93)
Vref ref 0 .9
Vb bias 0 .72
X1 a in tail 0 sky130_fd_pr__nfet_01v8 w=2.25 l=.36
X2 out ref tail 0 sky130_fd_pr__nfet_01v8 w=2.25 l=.36
X3 a a dd dd sky130_fd_pr__pfet_01v8 w=4.25 l=.36
X4 out a dd dd sky130_fd_pr__pfet_01v8 w=4.25 l=.36
X5 tail bias 0 0 sky130_fd_pr__nfet_01v8 w=3.25 l=.32
Rload out 0 120000
Cload out 0 80e-15
Ca a 0 25e-15
Ctail tail 0 30e-15
{TRAN}"
    );
    let inv = check("SKY130 inverter", &lib, &inverter, 1e-6);
    let amp = check("SKY130 OTA", &lib, &ota, 1e-6);
    assert_eq!((inv, amp), (8, 14));
    assert!(inv + amp >= 20);
}

#[test]
fn sg13g2_psp103_inverter() {
    let root = osdi_dir::osdi_dir();
    let lib = root.join("osdi/psp103.osdi");
    let model = root.join("decks/ihp_sg13g2_lv_flat.mod");
    if !available(&[&lib, &model]) {
        return;
    }
    let src = format!(
        "* SG13G2 TT
{OPTIONS}
.include \"{}\"
Vdd dd 0 1.2
Vin in 0 pwl(0 .25 1n .82)
Nn out in 0 0 sg13g2_lv_nmos_psp w=1e-6 l=1.8e-7 nf=1 mult=1
Np out in dd dd sg13g2_lv_pmos_psp w=2e-6 l=1.8e-7 nf=1 mult=1
Rload out 0 18000
Cload out 0 85e-15
{TRAN}",
        model.display()
    );
    assert_eq!(check("SG13G2 inverter", &lib, &src, 1.), 8);
}
