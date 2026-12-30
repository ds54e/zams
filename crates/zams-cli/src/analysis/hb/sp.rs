//! Finite-offset scattering in the solver's band-major power-wave basis.
use super::{prepare, quoted, Flags, LoadedDeck, Result, Table};
use crate::{analysis::network_file::NetworkFile, expr::scalar, rf::Port};
use std::io::Write;
use zams_solve::HbSpFullPoint;

pub(super) fn run(
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    for &key in super::FLAGS {
        if flags.contains_key(key)
            && !matches!(
                key,
                "--sp"
                    | "--hb-precond"
                    | "--fund"
                    | "--harmonics"
                    | "--offsets"
                    | "--sidebands"
                    | "--touchstone"
                    | "--touchstone-format"
            )
        {
            return Err(format!("{key} is incompatible with HB --sp").into());
        }
    }
    let (fund, k) = prepare(deck, flags)?;
    let offsets = match flags.get("--offsets") {
        None => vec![fund / 4.],
        Some(list) => list
            .split(',')
            .map(|s| scalar(s.trim()))
            .collect::<Result<Vec<_>>>()?,
    };
    table.check_nport_band(
        deck,
        fund * k as f64 + offsets.iter().copied().fold(0., f64::max),
    );
    let bands = flags
        .get("--sidebands")
        .map(String::as_str)
        .unwrap_or("1,-1")
        .split(',')
        .map(|s| crate::integer::<i32>(s.trim()))
        .collect::<std::result::Result<Vec<_>, _>>()
        .map_err(|_| "--sidebands requires comma-separated signed integers")?;
    let ports = deck.rf.analyzed_ports();
    if ports.is_empty() {
        return Err("HB --sp requires at least one RF port".into());
    }
    let size = ports
        .len()
        .checked_mul(bands.len())
        .ok_or("HBSP matrix dimension overflow")?;
    let file = NetworkFile::from_flags(deck, flags, size)?;
    if file.is_some() && offsets.windows(2).any(|pair| pair[0] >= pair[1]) {
        return Err("Touchstone requires strictly increasing offsets".into());
    }
    let circuit = deck.circuit()?;
    circuit.set_osdi_workers(workers);
    let orbit = match table.hb_krylov {
        None => circuit.harmonic_balance(fund, k)?,
        Some(_) => table.orbit(&circuit, fund, k)?,
    };
    deck.resistances(&circuit)?.check_hb(&orbit)?;
    let points = circuit.hb_sp_plan(&orbit)?.sweep_full(&offsets, &bands)?;

    table.columns(
        [
            "pump_hz",
            "offset_hz",
            "output_port",
            "output_port_name",
            "output_z0_ohm",
            "output_sideband",
            "output_signed_hz",
            "output_hz",
            "output_conjugated",
            "input_port",
            "input_port_name",
            "input_z0_ohm",
            "input_sideband",
            "input_signed_hz",
            "input_hz",
            "input_conjugated",
            "real",
            "imag",
        ]
        .map(String::from),
    )?;
    for (&offset, point) in offsets.iter().zip(&points) {
        report(table, fund, offset, point, ports);
    }
    if let Some(file) = file {
        file.write(
            |out| basis_header(out, fund, &bands, ports),
            offsets
                .into_iter()
                .zip(points.iter().map(|p| p.s.as_slice())),
        )?;
    }
    Ok(())
}

fn basis_header(
    out: &mut impl Write,
    fund: f64,
    bands: &[i32],
    ports: &[Port],
) -> std::io::Result<()> {
    writeln!(
        out,
        "! zams hbsp pump_hz={fund} axis=offset_hz signed_hz=sideband*pump_hz+offset_hz"
    )?;
    for (i, &m) in bands.iter().enumerate() {
        for (p, port) in ports.iter().enumerate() {
            let basis = i * ports.len() + p + 1;
            writeln!(
                out,
                "! zams hbsp basis={basis} port={} name={} sideband={m} conjugated={}",
                port.number.unwrap(),
                port.name,
                m < 0
            )?;
        }
    }
    Ok(())
}

fn report(table: &mut Table, fund: f64, offset: f64, point: &HbSpFullPoint, ports: &[Port]) {
    // Construct each coordinate once and use it for both matrix axes.
    let mut axis = Vec::with_capacity(point.s.len());
    for band in &point.bands {
        for port in ports {
            axis.push(format!(
                "{},{},{},{},{},{},{}",
                port.number.unwrap(),
                quoted(&port.name, table.json),
                port.z0,
                band.m,
                band.signed_hz,
                band.signed_hz.abs(),
                band.signed_hz < 0.
            ));
        }
    }
    for (output, row) in axis.iter().zip(&point.s) {
        for (input, z) in axis.iter().zip(row) {
            table.row(&format!(
                "{fund},{offset},{output},{input},{},{}",
                z.re, z.im
            ));
        }
    }
}
