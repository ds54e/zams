//! Run the large qualification on its own for a process-wide peak RSS.
//! cargo test --release -p zams-cli --bin zams rc::pex::qualify_100k -- --exact --nocapture
#[path = "../../../zams-solve/tests/support/pex_mesh.rs"]
mod pex_mesh;

use super::{CircuitBuilder, Network, Result};
use pex_mesh::Mesh;
use std::{
    fs::File,
    io::{BufWriter, Write},
};

fn parsed(mesh: &Mesh) -> Result<CircuitBuilder> {
    let temp = crate::Scratch::new()?;
    let path = temp.0.join("mesh.dspf");
    let mut out = BufWriter::new(File::create(&path)?);
    writeln!(out, "*|DSPF 1.0\n*|GROUND_NET VSS\n.SUBCKT mesh bus:0 VSS")?;
    let total: f64 = mesh.capacitors.iter().map(|&(_, _, c)| c).sum();
    writeln!(out, "*|NET BUS {total:e}\n*|P (BUS:0 B 0 0 0)")?;
    for (i, &(a, b, r)) in mesh.resistors.iter().enumerate() {
        writeln!(out, "R{i} BUS:{a} bus:{b} {r:e}")?;
    }
    for (i, &(a, b, c)) in mesh.capacitors.iter().enumerate() {
        if b == mesh.nodes {
            writeln!(out, "C{i} bus:{a} VSS {c:e}")?;
        } else {
            writeln!(out, "C{i} bus:{a} bus:{b} {c:e}")?;
        }
    }
    writeln!(out, ".ENDS")?;
    out.flush()?;
    let net = Network::load(&path)?;
    assert_eq!(net.names.len(), mesh.nodes as usize + 1);
    assert_eq!(net.names["0"], mesh.nodes);
    assert_eq!(net.formal_ports, Some(vec![0, mesh.nodes]));
    for (kind, parsed, expected) in [
        ("R", &net.resistors, &mesh.resistors),
        ("C", &net.capacitors, &mesh.capacitors),
    ] {
        assert_eq!(parsed.len(), expected.len());
        for (i, (actual, original)) in parsed.iter().zip(expected).enumerate() {
            assert_eq!(actual, original, "DSPF {kind}{i}");
        }
    }
    let mut builder = CircuitBuilder::new();
    net.stamp(&mut builder);
    Ok(builder)
}

fn compare(nodes: u32) -> Result<()> {
    let mesh = Mesh::new(nodes);
    eprintln!(
        "PEX nodes={nodes} resistors={} capacitors={}",
        mesh.resistors.len(),
        mesh.capacitors.len()
    );
    let mut reference = pex_mesh::Trace::default();
    mesh.qualify(mesh.synthetic(), "synthetic", &mut reference)?;
    mesh.qualify(parsed(&mesh)?, "DSPF", &mut reference)?;
    Ok(())
}

#[test]
fn dspf_matches_synthetic() -> Result<()> {
    compare(256)
}

#[cfg(not(debug_assertions))]
#[test]
fn qualify_100k() -> Result<()> {
    compare(102_400)?;
    #[cfg(target_os = "linux")]
    {
        let status = std::fs::read_to_string("/proc/self/status")?;
        let peak = status
            .lines()
            .find_map(|line| line.strip_prefix("VmHWM:"))
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap()
            .parse::<usize>()?;
        eprintln!("VmHWM={peak} KiB");
        assert!((1..2 * 1024 * 1024).contains(&peak));
    }
    Ok(())
}
