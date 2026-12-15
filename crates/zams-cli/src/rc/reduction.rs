use super::Network;
use crate::{expr::scalar, output_path, parse_flags, Result, Scratch};
use std::{
    borrow::Cow,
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

fn escape(name: &str) -> Cow<'_, str> {
    if !name.contains(['\\', '$', ';']) {
        return Cow::Borrowed(name);
    }
    let mut escaped = String::with_capacity(name.len());
    for c in name.chars() {
        if matches!(c, '\\' | '$' | ';') {
            escaped.push('\\');
        }
        escaped.push(c);
    }
    Cow::Owned(escaped)
}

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
        // Aliases retain their spelling for lookup, but share an electrical node.
        let aliases = n.aliases.iter().filter(|(id, target)| id != target).count();
        println!(
            "nodes={} resistors={} capacitors={}",
            n.names.len() - aliases,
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
        .map(|s| crate::integer(s))
        .transpose()?
        .unwrap_or(20);
    let mut n = Network::load_for_reduction(path)?;
    if let Some(ports) = flags.get("--ports") {
        let mut exported: std::collections::BTreeSet<_> =
            n.formal_ports.iter().flatten().copied().collect();
        for name in ports.split(',') {
            let name = name.trim();
            let name = if name.eq_ignore_ascii_case("gnd") && !n.names.contains_key("gnd") {
                "0"
            } else {
                name
            };
            let id = n
                .names
                .get(&name.to_ascii_lowercase())
                .ok_or_else(|| format!("unknown reduction port {name}"))?;
            let id = n.aliases.get(id).unwrap_or(id);
            n.ports.insert(*id);
            if let Some(formals) = &mut n.formal_ports {
                if exported.insert(*id) {
                    formals.push(*id);
                }
            }
        }
    }
    let mut edges = Vec::with_capacity(n.resistors.len() + n.capacitors.len());
    // A double reciprocal can change even an untouched resistor by one ULP.
    // Keep only those exceptions for exact export, keyed by undirected edge.
    let mut original_r = Vec::new();
    for (i, j, r) in std::mem::take(&mut n.resistors) {
        let g = r.recip();
        if rtol == 0. && g.recip() != r {
            original_r.push(((i.min(j), i.max(j)), r));
        }
        edges.push((i, j, Branch { g, c: 0. }));
    }
    original_r.sort_unstable_by_key(|&(pair, _)| pair);
    for (i, j, c) in std::mem::take(&mut n.capacitors) {
        edges.push((i, j, Branch { g: 0., c }));
    }
    // TICER can return its input unchanged when no approximation passes
    // the port checks. Give that exact fallback the same undirected edges
    // as a successful reduction. Stable sorting preserves summation order.
    edges.retain(|&(i, j, b)| i != j && b != Branch::default());
    for (i, j, _) in &mut edges {
        if i > j {
            std::mem::swap(i, j);
        }
    }
    edges.sort_by_key(|&(i, j, _)| (i, j));
    edges.dedup_by(|(i, j, b), (p, q, sum)| {
        if i != p || j != q {
            return false;
        }
        sum.g += b.g;
        sum.c += b.c;
        true
    });
    let ports: Vec<_> = n.ports.iter().copied().collect();
    // A hierarchical owner can also connect to a device left in the host
    // deck. Fix that node during elimination without exporting an extra port.
    let divider = n.divider.unwrap_or('/');
    for pin in &n.pins {
        if pin.internal_net(divider) {
            if let Some(&id) = n.names.get(&pin.net) {
                n.ports.insert(id);
            }
        }
    }
    // Owners without a pin or public port still connect to the host. Keep
    // their net declarations in the DSPF so reloading recovers the path.
    let mut private_owners = Vec::new();
    for owner in &n.hierarchical_owners {
        if let Some(&id) = n.names.get(owner) {
            if n.ports.insert(id) {
                private_owners.push(id);
            }
        }
    }
    let fixed: Vec<_> = std::mem::take(&mut n.ports).into_iter().collect();
    let reduced = reduce(
        n.names.len(),
        &edges,
        &fixed,
        n.names.get("0").copied(),
        fmax,
        rtol,
        threads,
    )?;
    for (i, j, b) in reduced.edges {
        if b.g > 0. {
            let r = original_r
                .binary_search_by_key(&(i, j), |&(pair, _)| pair)
                .ok()
                .map(|index| original_r[index].1)
                .filter(|r| r.recip() == b.g)
                .unwrap_or_else(|| b.g.recip());
            n.add(true, i, j, r)?;
        }
        if b.c > 0. {
            n.add(false, i, j, b.c)?;
        }
    }
    let scratch = Scratch::in_dir(dest.parent().ok_or("missing output parent")?)?;
    let stage = scratch.0.join("reduced.dspf");
    let mut out = BufWriter::new(File::create(&stage)?);
    let names: Vec<_> = n.ordered_names().into_iter().map(escape).collect();
    write!(out, ".subckt extracted")?;
    for row in n.formal_ports.as_deref().unwrap_or(&ports).chunks(16) {
        writeln!(out)?;
        write!(out, "+")?;
        for &i in row {
            write!(out, " {}", names[i as usize])?;
        }
    }
    writeln!(out)?;
    // Keep extracted port spellings intact, including hierarchical pin names.
    if let Some(divider) = n.divider {
        writeln!(out, "*|DIVIDER {}", escape(&divider.to_string()))?;
    }
    // Pin owners retain the declared name even when RC endpoints map to 0.
    if let Some(ground) = &n.dspf_ground {
        writeln!(out, "*|GROUND_NET {}", escape(ground))?;
    }
    for id in private_owners {
        writeln!(out, "*|NET {} 0", names[id as usize])?;
    }
    for pin in &n.pins {
        writeln!(
            out,
            "*|NET {} 0\n*|I ({} {} {} B 0 0 0)",
            escape(&pin.net),
            names[pin.node as usize],
            escape(&pin.instance),
            escape(&pin.terminal)
        )?;
    }
    n.write_branches(&mut out, &names)?;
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

#[cfg(test)]
#[test]
fn dspf_names_round_trip_before_comments() {
    for name in [r"a$b", r"$top$1", r"x\$pin", r"n;1", r"n\\2"] {
        for comment in [" $ trailing", "; trailing"] {
            let line = format!("{}{comment}", escape(name));
            assert_eq!(super::dspf_record(&line).trim(), name);
        }
    }
}
