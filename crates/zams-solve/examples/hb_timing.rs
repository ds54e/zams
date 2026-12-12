//! Time one complete single-tone PSP103 HB solve. Stdout contains the little-
//! endian f64 bits of every coefficient (real then imaginary, harmonic-major).
use std::{
    env,
    io::{self, Write},
    path::PathBuf,
    time::Instant,
};
use zams_solve::parse_spice_str;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let threads = env::args()
        .nth(1)
        .ok_or("usage: hb_timing THREADS")?
        .parse()?;
    let root = PathBuf::from(
        env::var_os("ZAMS_OSDI_DIR").ok_or("set ZAMS_OSDI_DIR to the PSP103 bundle root")?,
    );
    let mut deck = parse_spice_str(
        include_str!("../tests/support/hb-pxf/psp103.sp"),
        Some(&root),
    )?;
    deck.libraries.push(root.join("osdi/psp103.osdi"));
    // SAFETY: the benchmark uses the trusted local PSP103 bundle.
    let circuit = unsafe { deck.build_circuit()? };
    circuit.set_osdi_workers(threads);

    let start = Instant::now();
    let hb = circuit.harmonic_balance(16e6, 31)?;
    eprintln!("{:.9}", start.elapsed().as_secs_f64());
    let mut output = io::BufWriter::new(io::stdout().lock());
    for z in hb.harmonics.iter().flatten() {
        output.write_all(&z.re.to_le_bytes())?;
        output.write_all(&z.im.to_le_bytes())?;
    }
    output.flush()?;
    Ok(())
}
