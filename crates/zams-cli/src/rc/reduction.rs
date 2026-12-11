use super::Network;
use crate::{expr::scalar, output_path, parse_flags, Result, Scratch};
use std::{
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};
use zams_solve::ticer::{reduce, Branch};

const HELP: &str = "Usage: zams rc --netlist FILE.dspf|FILE.spef
  --reduce FILE.dspf  Write a port-preserving reduced extraction
  --ports A,B,...     Additional terminals to preserve (required for unannotated RC)
  --fmax HZ           Band edge (default 1e9 Hz)
  --rtol VALUE        Maximum relative port admittance error (default 0.01)
  --threads N         Reduction workers, 1 through 20 (default 20)
The four port checks run at fmax times 0.001, 0.01, 0.1 and 1.";

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let Some(flags) = parse_flags(
        args,
        &[
            "--netlist",
            "--reduce",
            "--ports",
            "--fmax",
            "--rtol",
            "--threads",
        ],
    )?
    else {
        println!("{HELP}");
        return Ok(());
    };
    let path = Path::new(flags.get("--netlist").ok_or("missing --netlist")?);
    let Some(dest) = flags.get("--reduce") else {
        if flags.len() != 1 {
            return Err("reduction options require --reduce".into());
        }
        let n = Network::load(path)?;
        println!(
            "nodes={} resistors={} capacitors={}",
            n.names.len(),
            n.resistors.len(),
            n.capacitors.len()
        );
        return Ok(());
    };
    let dest = output_path(Path::new(dest))?;
    if dest == path.canonicalize()? {
        return Err("reduction would overwrite the input".into());
    }
    if dest
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("spef"))
    {
        return Err("reduced output is DSPF, use a .dspf path".into());
    }
    let fmax = flags
        .get("--fmax")
        .map(|s| scalar(s))
        .transpose()?
        .unwrap_or(1e9);
    let rtol = flags
        .get("--rtol")
        .map(|s| scalar(s))
        .transpose()?
        .unwrap_or(0.01);
    let threads = flags
        .get("--threads")
        .map(|s| s.parse())
        .transpose()?
        .unwrap_or(20);
    let mut n = Network::load_bounded(path)?;
    if let Some(ports) = flags.get("--ports") {
        let mut exported: std::collections::BTreeSet<_> =
            n.formal_ports.iter().flatten().copied().collect();
        for name in ports.split(',') {
            let name = name.trim();
            let name = if name.eq_ignore_ascii_case("gnd") {
                "0"
            } else {
                name
            };
            let id = n
                .names
                .get(&name.to_ascii_lowercase())
                .ok_or_else(|| format!("unknown reduction port {name}"))?;
            n.ports.insert(*id);
            if let Some(formals) = &mut n.formal_ports {
                if exported.insert(*id) {
                    formals.push(*id);
                }
            }
        }
    }
    let mut edges = Vec::with_capacity(n.resistors.len() + n.capacitors.len());
    for (i, j, r) in std::mem::take(&mut n.resistors) {
        edges.push((i, j, Branch { g: 1. / r, c: 0. }));
    }
    for (i, j, c) in std::mem::take(&mut n.capacitors) {
        edges.push((i, j, Branch { g: 0., c }));
    }
    let ports: Vec<_> = n.ports.iter().copied().collect();
    let reduced = reduce(
        n.names.len(),
        &edges,
        &ports,
        n.names.get("0").copied(),
        fmax,
        rtol,
        threads,
    )?;
    for (i, j, b) in reduced.edges {
        if b.g > 0. {
            n.add(true, i, j, 1. / b.g)?;
        }
        if b.c > 0. {
            n.add(false, i, j, b.c)?;
        }
    }
    let scratch = Scratch::in_dir(dest.parent().ok_or("missing output parent")?)?;
    let stage = scratch.0.join("reduced.dspf");
    let mut out = BufWriter::new(File::create(&stage)?);
    let names = n.ordered_names();
    write!(out, ".subckt extracted")?;
    for row in n.formal_ports.as_deref().unwrap_or(&ports).chunks(16) {
        writeln!(out)?;
        write!(out, "+")?;
        for &i in row {
            write!(out, " {}", names[i as usize])?;
        }
    }
    writeln!(out)?;
    for pin in &n.pins {
        writeln!(
            out,
            "*|NET {} 0\n*|I ({} {} {} B 0 0 0)",
            pin.net, names[pin.node as usize], pin.instance, pin.terminal
        )?;
    }
    n.write_spice(&mut out)?;
    writeln!(out, ".ends")?;
    out.flush()?;
    drop(out);
    fs::rename(stage, dest)?;
    for (hz, delta, relative) in reduced.delta_y {
        println!("frequency_hz={hz:e} delta_y_s={delta:e} relative_delta_y={relative:e}");
    }
    println!(
        "eliminated={} resistors={} capacitors={}",
        reduced.eliminated,
        n.resistors.len(),
        n.capacitors.len()
    );
    Ok(())
}
