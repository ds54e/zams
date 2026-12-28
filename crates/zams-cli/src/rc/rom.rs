//! Standalone, certified common-ground RC and RLC export. Port order is explicit and
//! independent of both extraction order and the set of annotated PEX pins.
mod sprim;

use super::{Import, Network};
use crate::{
    batch_plan, outcome, quoted, quoted_list, regular_output_path, wave::raw::Destination, Result,
};
use std::{
    collections::BTreeMap,
    io::Write,
    path::{Path, PathBuf},
};
use zams_cli::pdk_install::{hex, sha256_bytes};
use zams_solve::{
    linear::Matrix,
    passive::{touchstone64, MAX_PORTS},
    Circuit, CircuitBuilder, Complex64, PassiveSchur, GROUND,
};

pub(super) const HELP: &str = "Certified passive RC macromodel
  zams pdk rc --netlist FILE --ports A,B,... --subckt-out FILE.subckt
              [--touchstone-out FILE.sNp] [--fmax HZ] [--order N] [--json]

Use a flat literal RC SPICE deck, DSPF or SPEF. Mark SPICE titles with * or .title.
List 1 to 64 distinct non-ground nodes in pin order (p1 through pN, also S order).
At least one internal node is required. Each internal node needs a DC path to
a port or ground. Ports may be open at DC. Use 0 or gnd as the common reference.

  --name NAME          SPICE subcircuit name (default rc_rom)
  --fmax HZ            Certify from DC through this frequency (default 1G)
  --order N            Maximum block Krylov order, 1..511 (default 6). Each block
                       adds up to one state per port, with 512 coordinates total
                       as the maximum, including ports.
  --rtol VALUE         Relative spectral Y error limit, 0 < rtol < 1 (default 1e-4)
  --z0 OHMS            Common real S reference impedance (default 50)
  --threads N          Independent column and frequency jobs, 1..20 (default 20)
  --touchstone-out     Write Touchstone 1.1 S RI at DC and 100 logarithmic
                       frequencies from fmax/1e9 through fmax. Match N to the pins.
  --json               Report the band bound, realized state count, DC-open status,
                       sampled peak singular value of S and artifact digests.
                       Add -o FILE.json to save the certificate.

For example, export a two-port interconnect and instantiate Xbus near far rc_rom.
  zams pdk rc --netlist bus.dspf --ports near,far --fmax 20G --order 6 \\
    --subckt-out bus.subckt --touchstone-out bus.s2p --json

Passive RLC reduction and sampled verification
  zams pdk rc --netlist FILE --ports A,B,... --sprim-order K
              [--touchstone-out FILE.sNp] [--fmax HZ] [--rtol VALUE] [--z0 OHMS] [--json]

  --sprim-order K      Use K Krylov blocks at each real shift, 0 and 0.65 times
                       2*pi*fmax. K must be positive with (4*K+1)*ports <= 512.
Use the RC inputs above or include uncoupled Lname p n henrys cards in SPICE
or DSPF. The network must be nonsingular at DC with the ports terminated in z0.
Use this mode without --reduce, --subckt-out, --name or --order.
Report full and reduced state counts, passivity and peak S gain. Check 101
equally spaced frequencies from DC to fmax and optionally save their S matrices.
The relative Frobenius error of the terminated port impedance must be at most
--rtol (default 1e-4) at each sample. This is a sampled check only.";

const SIGMA_TOL: f64 = 1e-12;

// At high fanout the naive diagonal sum can drift far enough to create
// a fictitious shunt. Sum the stamped couplings with compensation, keeping
// physical shunts separate so none can be mistaken for row roundoff.
fn stamp_diagonals(
    net: &Network,
    circuit: &Circuit,
    g: &mut Matrix,
    c: &mut Matrix,
    rc_ports: usize,
) -> Result<Vec<bool>> {
    let mut unshunted = Vec::new();
    // Match CircuitBuilder even when the two ground spellings have distinct IDs.
    let zero = net.names.get("0").copied();
    let gnd = net.names.get("gnd").copied();
    let is_ground = |id| Some(id) == zero || Some(id) == gnd;
    for (kind, branches, matrix) in [("R", &net.resistors, g), ("C", &net.capacitors, c)] {
        let mut shunts = vec![(0., None); matrix.dim()];
        for &(p, n, value) in branches {
            if value == 0. || is_ground(p) == is_ground(n) {
                continue;
            }
            let id = if is_ground(p) { n } else { p };
            let node = circuit
                .node(net.names.name(id))
                .ok_or("missing RC shunt node")?;
            let (total, name) = shunts.get_mut(node.0).ok_or("invalid RC shunt node")?;
            *total += if kind == "R" { value.recip() } else { value };
            *name = Some(id);
        }
        // A port grounded only through another port has zero reduced shunt.
        // For such meshes use export_rc's branch-difference products on
        // unshunted G rows, avoiding cancellation of large segment currents.
        let branch_products = kind == "R"
            && rc_ports > 1
            && shunts[..rc_ports].iter().any(|(_, id)| id.is_none())
            && shunts.iter().any(|(_, id)| id.is_some());
        // With all resistive shunts at ports, eliminating the interior
        // cannot create a path to ground that bypasses those ports.
        if branch_products && shunts[rc_ports..].iter().all(|(_, id)| id.is_none()) {
            unshunted.extend(shunts[..rc_ports].iter().map(|(_, id)| id.is_none()));
        }
        for (i, (shunt, id)) in shunts.into_iter().enumerate() {
            let mut off = 0.;
            let mut carry = 0.;
            for &(j, v) in matrix.row(i) {
                if j != i {
                    let term = -v - carry;
                    let next = off + term;
                    carry = (next - off) - term;
                    off = next;
                }
            }
            // export_rc treats 64 eps as zero. Allow two more for rounding
            // the compensated sum and the final addition.
            if let Some(id) = id {
                if shunt <= 66. * f64::EPSILON * off {
                    let name = net.names.name(id);
                    return Err(format!("unresolved explicit {kind} shunt at {name}").into());
                }
            } else if branch_products && off.is_normal() {
                // Round outward even for an exactly representable sum. export_rc
                // clamps this one-ulp residue to zero and charges it to the bound.
                off = off.next_up();
            }
            matrix.add(i, i, (off + shunt) - matrix.get(i, i));
        }
    }
    Ok(unshunted)
}

fn project_rc<T>(
    mut g: Matrix,
    unshunted: &[bool],
    export: impl Fn(&Matrix) -> Result<(T, Vec<Complex64>)>,
) -> Result<(T, Vec<Complex64>)> {
    let p = unshunted.len();
    let preserves_shunts = |y: &[Complex64]| {
        unshunted.iter().enumerate().all(|(i, &free)| {
            let row = &y[i * p..][..p];
            // Match the order in which the projected branches stamp the diagonal.
            let branches = row[..i].iter().chain(&row[i + 1..]);
            !free || row[i].re == branches.map(|v| -v.re).sum::<f64>()
        })
    };
    let first = export(&g)?;
    if !preserves_shunts(&first.1) {
        // A rounded DC projection can leave a positive row sum. Try the
        // other side of the compensated diagonal, one ulp below instead
        // of one above. Both projections go through the full certificate.
        for i in p..g.dim() {
            let d = g.get(i, i);
            let off = d.next_down();
            if off.is_normal() {
                g.add(i, i, off.next_down() - d);
            }
        }
        if let Ok(other) = export(&g) {
            if preserves_shunts(&other.1) {
                return Ok(other);
            }
        }
    }
    Ok(first)
}

#[cfg(test)]
#[test]
fn shunts_survive_distinct_ground_ids() -> Result<()> {
    // Exercise the diagonal rebuild without the importer's ground folding.
    let mut net = Network::default();
    let pin = net.intern("pin")?;
    let gnd = net.intern("GND")?;
    let zero = net.intern("0")?;
    net.add(true, pin, gnd, 64.)?;
    net.add(true, zero, pin, 32.)?;
    net.add(false, gnd, pin, 1e-12)?;
    let mut builder = CircuitBuilder::new();
    net.stamp(&mut builder)?;
    let circuit = builder.build()?;
    let (mut g, mut c) = circuit.jacobians(0., &circuit.initial())?;
    stamp_diagonals(&net, &circuit, &mut g, &mut c, 1)?;
    assert_eq!(g.get(0, 0), 3. / 64.);
    assert_eq!(c.get(0, 0), 1e-12);
    Ok(())
}

#[cfg(test)]
#[test]
fn wire_grounded_only_through_the_far_port() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("wire.sp");
    let check = |load: f64, wire: f64, extra: &str| -> Result<()> {
        std::fs::write(
            &path,
            format!(
                "* RC wire\nR1 a n1 5\nC1 n1 0 1f\nR2 n1 n2 5\nC2 n2 0 1f\n\
                     R3 n2 n3 5\nC3 n3 0 1f\nR4 n3 b {load}\nR5 b 0 1k\n{extra}.end\n"
            ),
        )?;
        for ports in [["a", "b"], ["b", "a"]] {
            let export = |threads| -> Result<_> {
                let ((g, c, _, _), unshunted) = matrices(&path, &ports, false)?;
                let (rom, y) = project_rc(g, &unshunted, |g| {
                    let rom = PassiveSchur::export_rc(g, &c, 2, 1e9, 1e-4, 6, threads)?;
                    let y = rom.evaluate(0., None)?.y;
                    Ok((rom, y))
                })?;
                let series = 1. / (load + wire);
                for (i, v) in y.iter().enumerate() {
                    let expected = match i {
                        1 | 2 => -series,
                        _ if ports[i / 2] == "b" => series + 1e-3,
                        _ => series,
                    };
                    assert!(
                        (v.re / expected - 1.).abs() < 1e-13,
                        "{ports:?} {load} {y:?}"
                    );
                }
                let spice = rom.spice("wire")?;
                assert_eq!(
                    spice.lines().filter(|s| s.starts_with("Rp")).count(),
                    2,
                    "{ports:?} {load} {spice}"
                );
                let s = rom.touchstone(&[0., 1e3, 1e6, 1e9], None, threads)?;
                let bits: Vec<_> = y.iter().map(|v| (v.re.to_bits(), v.im.to_bits())).collect();
                Ok((spice, s, bits))
            };
            assert_eq!(export(1)?, export(4)?);
        }
        Ok(())
    };
    for load in [10., 100., 1000., 1100., 1e4, 1e5] {
        check(load, 15., "")?;
        // R6 parallels the first two segments. Couple n2 to both ports.
        check(load, 10., "R6 a n2 10\nC4 n2 a 2f\nC5 n2 b 3f\n")?;
    }
    Ok(())
}

type Matrices = (Matrix, Matrix, Matrix, Matrix);

fn matrices(path: &Path, ports: &[&str], sprim: bool) -> Result<(Matrices, Vec<bool>)> {
    let mut inductors = Vec::new();
    let import = if sprim {
        Import::Sprim(&mut inductors)
    } else {
        Import::Rom
    };
    let mut net = Network::read(path, import)?;
    // SPEF aliases have already been applied to every branch. Only a host
    // circuit needs the extra zero-volt sources for old external spellings.
    let canonical = Network::canonical_node(&net.aliases);
    if net
        .boundary_shorts
        .iter()
        .any(|&(a, b)| canonical(a) != canonical(b))
    {
        return Err("unresolved ideal short in RC export".into());
    }
    net.boundary_shorts.clear();

    // Allocate boundary voltages first, then reuse the simulator's RC stamps.
    let mut builder = CircuitBuilder::new();
    for (i, &name) in ports.iter().enumerate() {
        let id = net.reduction_port(name)?;
        let node = builder.node(net.names.name(id));
        if node == GROUND {
            return Err(format!("--ports: {name} is ground").into());
        }
        if node.0 != i {
            return Err(format!("--ports: duplicate electrical port {name}").into());
        }
    }
    net.stamp(&mut builder)?;
    // Keep inductor currents separate from the nodal G and C Jacobians.
    let mut l = Matrix::new(inductors.len());
    let mut e = Matrix::new(inductors.len());
    let mut linked = vec![false; ports.len()];
    for (i, (a, b, value)) in inductors.into_iter().enumerate() {
        if canonical(a) == canonical(b) {
            return Err("shorted SPRIM inductor".into());
        }
        l.add(i, i, value);
        for (id, sign) in [(a, 1.), (b, -1.)] {
            let node = builder.node(net.names.name(canonical(id)));
            if node != GROUND {
                e.add(i, node.0, sign);
                if let Some(port) = linked.get_mut(node.0) {
                    *port = true;
                }
            }
        }
    }
    let circuit = builder.build()?;
    let (mut g, mut c) = circuit.jacobians(0., &circuit.initial())?;
    let rc_ports = if sprim { 0 } else { ports.len() };
    let unshunted = stamp_diagonals(&net, &circuit, &mut g, &mut c, rc_ports)?;
    for (i, &name) in ports.iter().enumerate() {
        if !linked[i] && g.get(i, i) == 0. && c.get(i, i) == 0. {
            return Err(format!("--ports: unconnected port {name}").into());
        }
    }
    if !sprim && g.dim() <= ports.len() {
        return Err("RC export requires at least one internal node".into());
    }
    Ok(((g, c, l, e), unshunted))
}

pub(super) fn destination(value: &str) -> Result<PathBuf> {
    if value == "-" || value.trim().is_empty() {
        return Err("expected a regular RC output file".into());
    }
    let path = regular_output_path(Path::new(value))
        .map_err(|e| outcome::output(format!("{value}: {e}")))?;
    if outcome::json() {
        let mut report = outcome::report();
        if report.json_files.contains(&path) {
            report.json_files.clear();
            return Err("RC output would overwrite the JSON report".into());
        }
    }
    Ok(path)
}

fn publish(outputs: impl Iterator<Item = (PathBuf, String)>) -> Result<()> {
    let mut staged = Vec::new();
    let mut paths = Vec::new();
    for (path, data) in outputs {
        let mut dest = Destination::new(path.clone())?;
        dest.file.write_all(data.as_bytes())?;
        paths.push(path.clone());
        staged.push((path, dest));
    }
    batch_plan::publish_staged(staged, |path| {
        if regular_output_path(path)? != path {
            return Err("RC output path changed".into());
        }
        Ok(())
    })?;
    for path in paths {
        outcome::artifact(&path, &path, true)?;
    }
    Ok(())
}

pub(super) fn run(
    flags: &BTreeMap<String, String>,
    path: &Path,
    fmax: f64,
    rtol: f64,
    threads: usize,
    mut report: impl Write,
) -> Result<()> {
    let ports: Vec<_> = flags
        .get("--ports")
        .ok_or("missing --ports")?
        .split(',')
        .map(str::trim)
        .collect();
    let p = ports.len();
    if !(1..=MAX_PORTS).contains(&p) {
        return Err(format!("--ports requires 1 through {MAX_PORTS} nodes").into());
    }
    let sprim = flags.contains_key("--sprim-order");
    let blocks = match flags.get("--sprim-order").or_else(|| flags.get("--order")) {
        Some(s) if sprim => s
            .parse::<usize>()
            .ok()
            .filter(|&k| (1..=(512 / p).saturating_sub(1) / 4).contains(&k))
            .ok_or("--sprim-order requires a positive integer with (4*K+1)*ports <= 512")?,
        Some(s) => crate::integer::<usize>(s)
            .ok()
            .filter(|v| (1..512).contains(v))
            .ok_or("--order requires a positive integer below 512")?,
        None => 6,
    };
    let z0 = flags
        .get("--z0")
        .map(|s| crate::number("--z0", s))
        .transpose()?
        .unwrap_or(50.);
    if !(z0 > 0. && z0.is_normal()) {
        return Err("--z0 requires a positive finite reference impedance".into());
    }
    let name = flags.get("--name").map_or("rc_rom", String::as_str);
    let spice_path = flags
        .get("--subckt-out")
        .map(|s| destination(s))
        .transpose()?;
    let touchstone_path = flags
        .get("--touchstone-out")
        .map(|s| destination(s))
        .transpose()?;
    if let Some(file) = &touchstone_path {
        if Some(file) == spice_path.as_ref() {
            return Err("duplicate RC output path".into());
        }
        if crate::touchstone::extension_ports(file) != Some(p) {
            return Err(format!("--touchstone-out requires a .s{p}p file for {p} ports").into());
        }
    }

    // Use the SPRIM package sweep's linear grid for RLC resonances. The RC
    // export keeps eleven intervals per decade and the exact band endpoint.
    let mut hz = vec![0.];
    if sprim {
        hz.extend((1..=100).map(|i| fmax * (i as f64 / 100.)));
    } else {
        hz.extend((0..100).map(|i| fmax * 10_f64.powf((i as f64 - 99.) / 11.)));
    }
    if !hz[1].is_normal() {
        return Err("--fmax is too small for the RC frequency grid".into());
    }
    let input = crate::source_text::canonicalize_input(path)
        .map_err(|e| outcome::input(format!("{}: {e}", path.display())))?;
    if spice_path.as_ref() == Some(&input) || touchstone_path.as_ref() == Some(&input) {
        return Err(outcome::input("RC export would overwrite the input"));
    }
    let (matrices, unshunted) = matrices(path, &ports, sprim).map_err(outcome::input)?;
    let Some(spice_path) = spice_path else {
        return sprim::Export {
            ports: &ports,
            blocks,
            hz: &hz,
            z0,
            rtol,
            threads,
        }
        .run(matrices, touchstone_path, report);
    };
    let (g, c, _, _) = matrices;
    let nodes = g.dim();
    let (rom, dc) = project_rc(g, &unshunted, |g| {
        let rom = PassiveSchur::export_rc(g, &c, p, fmax, rtol, blocks, threads)
            .map_err(|e| outcome::input(format!("cannot certify RC export: {e}")))?;
        let dc = rom.evaluate(0., Some(z0)).map_err(outcome::execution)?;
        Ok((rom, dc.y))
    })?;
    drop(c);
    let spice = rom.spice(name).map_err(|e| crate::Exit::Usage.error(e))?;
    let dc_open = dc.iter().all(|v| v.re == 0. && v.im == 0.);

    // Check the serialized S matrix independently of the continuous-band
    // certificate. Never clip a sample or publish an uncertified fallback.
    let text = rom
        .touchstone(&hz, Some(z0), threads)
        .map_err(outcome::execution)?;
    let data = touchstone64::parse_touchstone(&text, Some(p)).map_err(outcome::execution)?;
    let passivity = touchstone64::check_passivity(&data, SIGMA_TOL);
    let reciprocity = touchstone64::check_reciprocity(&data, 0.);
    if !passivity.passive || !reciprocity.reciprocal {
        return Err(outcome::execution(
            "RC scattering passivity or reciprocity check failed",
        ));
    }
    let bound = rom.relative_bound();
    let order = rom.order();
    let sigma = passivity.max_sigma;
    let touchstone = touchstone_path.map(|file| (file, text));
    let digest = |text: &str| quoted(&hex(&sha256_bytes(text.as_bytes())));
    let spice_digest = digest(&spice);
    let touchstone_digest = touchstone.as_ref().map(|(_, text)| digest(text));
    publish(std::iter::once((spice_path, spice)).chain(touchstone)).map_err(outcome::output)?;

    if outcome::json() {
        outcome::limit(
            "relative_y_error_bound",
            "accuracy",
            Some(bound),
            rtol,
            false,
        );
        outcome::limit("max_sigma", "passivity", Some(sigma), 1. + SIGMA_TOL, false);
        outcome::limit(
            "max_asymmetry",
            "reciprocity",
            Some(reciprocity.max_asymmetry),
            0.,
            false,
        );
        // Bind the certificate to the actual bytes, independent of where
        // the files are installed and of the parallel job budget.
        outcome::field("mode", quoted("rc_rom"));
        outcome::field("subckt", quoted(name));
        outcome::field("ports", format!("[{}]", quoted_list(&ports)));
        outcome::field("port_count", p.to_string());
        outcome::field("nodes", nodes.to_string());
        outcome::field("max_blocks", blocks.to_string());
        outcome::field("order", order.to_string());
        outcome::field("fmin_hz", "0".into());
        outcome::field("fmax_hz", fmax.to_string());
        outcome::field("rtol", rtol.to_string());
        outcome::field("relative_bound", bound.to_string());
        outcome::field("dc_open", dc_open.to_string());
        outcome::field("reference_ohm", z0.to_string());
        outcome::field("samples", data.samples().len().to_string());
        outcome::field("passivity_basis", quoted("positive_semidefinite_rc"));
        outcome::field("passive", passivity.passive.to_string());
        outcome::field("max_sigma", sigma.to_string());
        outcome::field("worst_freq_hz", passivity.worst_freq_hz.to_string());
        outcome::field("reciprocal", reciprocity.reciprocal.to_string());
        outcome::field("subckt_sha256", spice_digest);
        if let Some(hash) = touchstone_digest {
            outcome::field("touchstone_sha256", hash);
        }
    } else {
        writeln!(
            report,
            "subckt={name} ports={} nodes={nodes} order={order} fmax_hz={fmax:e} \
             relative_bound={bound:e} dc_open={dc_open} passive=true max_sigma={sigma:e}",
            ports.join(",")
        )
        .map_err(outcome::output)?;
    }
    Ok(())
}
