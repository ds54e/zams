//! ngspice references use native level 54 for BSIM4 and preload PSP103 for SG13G2.
use super::*;
use std::{fs, path::Path, process::Command};

struct Bench {
    scratch: PathBuf,
    bundle: PathBuf,
}
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.scratch);
    }
}

const ANALYSIS: &str = "noise v(left,right) vin dec 4 1 1G";

impl Bench {
    fn reference(&self, body: &str, devices: [&str; 2]) -> Vec<[f64; 7]> {
        let mut vectors = String::from("onoise_spectrum inoise_spectrum");
        for m in devices {
            write!(vectors, " onoise.{m}.id onoise.{m}.1overf").unwrap();
        }
        self.oracle(body, &format!("{ANALYSIS} 1\nsetplot noise1"), &vectors)
            .into_iter()
            .map(|v| v.try_into().unwrap())
            .collect()
    }

    fn oracle(&self, body: &str, analysis: &str, vectors: &str) -> Vec<Vec<f64>> {
        let deck = format!(
            "{body}
.control
set numdgt=17
set wr_singlescale
{analysis}
wrdata noise.dat {vectors}
quit
.endc
.end"
        );
        // Resolve the same bundle-relative paths as parse_spice_str while
        // keeping the simulator and all of its output in the scratch directory.
        let mut resolved = String::new();
        for line in deck.lines() {
            if let Some(file) = line.strip_prefix(".include ") {
                writeln!(
                    resolved,
                    ".include \"{}\"",
                    self.bundle.join(file).display()
                )
                .unwrap();
            } else {
                writeln!(resolved, "{line}").unwrap();
            }
        }
        fs::write(self.scratch.join("ref.sp"), resolved).unwrap();
        // Never reuse an earlier corner's results after a failed analysis.
        let data = self.scratch.join("noise.dat");
        fs::write(&data, "").unwrap();
        let output = Command::new(self.bundle.join("local/bin/ngspice"))
            .current_dir(&self.scratch)
            .args(["-n", "-b", "ref.sp"])
            .output()
            .unwrap();
        let rows = fs::read_to_string(data).unwrap();
        assert!(
            output.status.success() && !rows.trim().is_empty(),
            "{output:?}"
        );
        rows.lines()
            .map(|line| {
                line.split_whitespace()
                    .map(|s| s.parse().unwrap())
                    .collect()
            })
            .collect()
    }

    fn verify(&self, body: &str, devices: [&str; 2], lib: &Path, tolerance: f64) -> Result<()> {
        let oracle = self.reference(body, devices);
        let mut deck = parse_spice_str(&format!("{body}\n.{ANALYSIS}"), Some(&self.bundle))?;
        deck.libraries.push(lib.into());
        let spec = deck.noise.as_ref().unwrap();
        let grid = spec.sweep.frequencies()?;
        assert_eq!(grid.len(), 37);
        assert_eq!(oracle.len(), grid.len());
        let sweep = |workers| {
            let c = unsafe { deck.build_circuit()? };
            c.set_osdi_workers(workers);
            let pair = (
                c.node(&spec.output.0).unwrap(),
                c.node(&spec.output.1).unwrap(),
            );
            c.ranked_noise_sweep(
                &grid,
                pair,
                &spec.input,
                usize::MAX,
                workers,
                &Backend::Sparse,
            )
        };
        let serial = sweep(1)?;
        let parallel = sweep(20)?;
        assert_eq!(serial.len(), grid.len());
        assert_eq!(parallel.len(), grid.len());
        let mut worst = [0.0_f64; 6];
        for ((a, b), expected) in serial.iter().zip(&parallel).zip(oracle) {
            let bits = |p: zams_solve::NoisePoint| {
                [p.frequency_hz, p.output_psd, p.input_psd].map(f64::to_bits)
            };
            assert_eq!(bits(a.point), bits(b.point));
            assert_eq!(a.contributors.len(), b.contributors.len());
            for ((k, x), (l, y)) in a.contributors.iter().zip(&b.contributors) {
                assert_eq!((k, x.to_bits()), (l, y.to_bits()));
            }
            let power = |i, name| {
                let prefix = format!("osdi[{i}].{name}[");
                a.contributors
                    .iter()
                    .find(|(label, _)| label.starts_with(&prefix))
                    .unwrap()
                    .1
            };
            let actual = [
                a.point.output_psd,
                a.point.input_psd,
                power(0, "thermal"),
                power(0, "flicker"),
                power(1, "thermal"),
                power(1, "flicker"),
            ];
            assert!((a.point.frequency_hz / expected[0] - 1.).abs() < 1e-12);
            // ngspice reports V/sqrt(Hz), the solver reports V²/Hz.
            for ((peak, v), &asd) in worst.iter_mut().zip(actual).zip(&expected[1..]) {
                let error = (v / (asd * asd) - 1.).abs();
                assert!(asd > 0. && v > 0. && error.is_finite());
                *peak = peak.max(error);
            }
        }
        eprintln!(
            "{} worst relative PSD errors {worst:?}",
            body.lines().next().unwrap()
        );
        assert!(worst.iter().all(|&e| e < tolerance));
        Ok(())
    }
}

const PAIR: &str = "ECL pair
.options temp=27 tnom=27 reltol=1e-8
.model dut nmos level=54 version=4.5 vth0=0.55 k1=0.53 k2=-0.0186 tnoimod=0 fnoimod=0 kf=1e-25 ef=0.85
Vdd dd 0 1.8
Vin in 0 1.02 AC 1
Vref ref 0 1
Rl dd left 4k
Rr dd right 4k
It tail 0 100u
Ma left in tail 0 dut w=2u l=0.5u
Mb right ref tail 0 dut w=2u l=0.5u";

fn scratch_bench(root: &Path, tag: &str) -> std::io::Result<Bench> {
    let scratch = std::env::temp_dir().join(format!("zams-{tag}-{}", std::process::id()));
    fs::create_dir(&scratch)?;
    let bench = Bench {
        scratch,
        bundle: root.to_owned(),
    };
    let version = Command::new(root.join("local/bin/ngspice"))
        .arg("--version")
        .output()?;
    assert!(
        version.status.success()
            && String::from_utf8_lossy(&version.stdout)
                .split_whitespace()
                .any(|s| s == "ngspice-47")
    );
    Ok(bench)
}

#[test]
fn bsim4_ecl_forward_reverse_ngspice47_1t_20t_zero_ulp(
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    let Some(lib) = library() else {
        return Ok(());
    };
    let root = zams_api::clean_canonicalize(&osdi_dir::osdi_dir())?;
    let bench = scratch_bench(&root, "ecl-noise")?;
    bench.verify(PAIR, ["ma", "mb"], &lib, 0.005)?;

    let reverse = PAIR
        .replace("ECL pair", "Reverse ECL pair")
        .replace(
            "tnoimod=0 fnoimod=0 kf=1e-25",
            "tnoimod=1 fnoimod=1 lintnoi=-50n",
        )
        .replace("left in tail", "tail in left")
        .replace("right ref tail", "tail ref right")
        .replace("w=2u", "nf=2 w=4u");
    bench.verify(&reverse, ["ma", "mb"], &lib, 0.005)?;
    Ok(())
}

#[test]
fn bsim4_ecl_nondefault_keta_noise_matches_ngspice47(
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    let Some(lib) = library() else { return Ok(()) };
    let root = zams_api::clean_canonicalize(&osdi_dir::osdi_dir())?;
    let bench = scratch_bench(&root, "ecl-noise-keta")?;
    let pair = PAIR
        .replace("version=4.5", "version=4.83")
        .replace("tnoimod=0 fnoimod=0", "tnoimod=1 fnoimod=1 keta=-0.12");
    bench.verify(&pair, ["ma", "mb"], &lib, 0.005)?;
    Ok(())
}

const SKY_LOD: &str = "pdk_models/sky130-models/models/parameters/lod.spice";

fn sky130_available() -> std::io::Result<bool> {
    // All SKY130 decks include this file. Let malformed cards and I/O errors fail.
    let lod = osdi_dir::osdi_dir().join(SKY_LOD);
    if lod.try_exists()? {
        return Ok(true);
    }
    assert!(
        !tier2::required(),
        "ZAMS_REQUIRE_PDK_BUNDLES=1 missing bundle input {}",
        lod.display()
    );
    eprintln!("SKY130 skipped, missing {}", lod.display());
    Ok(false)
}

fn sky130_bench(tag: &str) -> std::io::Result<Option<(Bench, PathBuf)>> {
    if !sky130_available()? {
        return Ok(None);
    }
    let lib = library().expect("SKY130 requires the Berkeley BSIM4 bundle");
    let bench = scratch_bench(&zams_api::clean_canonicalize(&osdi_dir::osdi_dir())?, tag)?;
    Ok(Some((bench, lib)))
}

#[test]
fn missing_sky130_cards_skip_only_when_optional() {
    let test = "bsim4_ecl::noise::bsim4_ecl_sky130_ngspice47_1t_20t_zero_ulp";
    let empty = native::build_dir();
    let out = Command::new(std::env::current_exe().unwrap())
        .env_remove("ZAMS_REQUIRE_PDK_BUNDLES")
        .env("ZAMS_OSDI_DIR", &empty)
        .args(["--exact", test, "--nocapture"])
        .output()
        .unwrap();
    assert!(
        out.status.success() && String::from_utf8_lossy(&out.stderr).contains("SKY130 skipped"),
        "{out:?}"
    );
    tier2::assert_rejected(test, &empty, "missing bundle input");
    fs::remove_dir(empty).unwrap();
}

#[test]
fn bsim4_ecl_sky130_ngspice47_1t_20t_zero_ulp(
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    let Some((bench, lib)) = sky130_bench("sky130-ecl")? else {
        return Ok(());
    };
    sky130_regenerative_dc_vs_ngspice47(&bench, &lib)?;
    for (cell, rail, input, bias, current) in [
        ("nfet_01v8", 1.8, 1.02, 1., 100),
        ("pfet_01v8", -1.8, -1.12, -1.1, -60),
    ] {
        let model = format!("sky130_fd_pr__{cell}");
        let base = format!("pdk_models/sky130-models/cells/{cell}/{model}");
        for corner in ["tt", "ff", "ss", "sf", "fs"] {
            let body = format!(
                "SKY130 {cell} {corner} ECL
.options temp=27 tnom=27 reltol=1e-8
.include {SKY_LOD}
.include {base}__mismatch.corner.spice
.include {base}__{corner}.corner.spice
Vdd dd 0 {rail}
Vin in 0 {input} AC 1
Vref ref 0 {bias}
Rl dd left 4k
Rr dd right 4k
It tail 0 {current}u
Xa left in tail 0 {model} l=0.15u w=1.26u
Xb right ref tail 0 {model} l=0.15u w=1.26u"
            );
            bench.verify(
                &body,
                [&format!("m.xa.m{model}"), &format!("m.xb.m{model}")],
                &lib,
                1e-4,
            )?;
        }
    }
    Ok(())
}

#[test]
fn bsim4_noise_stationary_hb_matches_sweep() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    // Independent forcing keeps the pair stationary. The folded result
    // must include exactly one copy of each channel law.
    let mut deck = parse_spice_str(&format!("{PAIR}\nVp pump 0 SIN(0 0.1 10meg)"), None)?;
    deck.libraries.push(path);
    let c = unsafe { deck.build_circuit()? };
    let probe = (c.node("left").unwrap(), c.node("right").unwrap());
    let grid = [10., 1.25e6];
    let reference = c.noise_sweep(&grid, probe, "vin", &Backend::Sparse)?;
    let solve = |workers| -> Result<Vec<_>> {
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance(1e7, 3)?;
        let mut bits = Vec::new();
        for point in &reference {
            let result = c.hb_pnoise_devices(&orbit, point.frequency_hz, [probe; 2])?;
            let actual = result.output_psd[0][0].re;
            assert!(
                (actual / point.output_psd - 1.).abs() < 1e-6,
                "{actual:e} {point:?}"
            );
            bits.push(actual.to_bits());
        }
        Ok(bits)
    };
    assert_eq!(solve(1)?, solve(20)?);
    Ok(())
}

#[test]
fn bsim4_clocked_noise_parallel_replay() -> Result<()> {
    let Some(path) = library() else { return Ok(()) };
    // Twenty eight-instance noise batches with shared output and tail rows.
    let mut src = PAIR
        .split("Ma left")
        .next()
        .unwrap()
        .replace("4k", "50")
        .replace("100u", "8m");
    for i in 0..80 {
        writeln!(src, "Ma{i} left in tail 0 dut w=2u l=0.5u").unwrap();
        writeln!(src, "Mb{i} right ref tail 0 dut w=2u l=0.5u").unwrap();
    }
    let run = |workers, kf: &str| -> Result<Vec<u64>> {
        let mut deck = parse_spice_str(&src.replace("1e-25", kf), None)?;
        deck.libraries.push(path.clone());
        let c = unsafe { deck.build_circuit()? };
        let (p, n) = (c.node("left").unwrap().0, c.node("right").unwrap().0);
        let h = 0.5e-9;
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: h,
            max_step: h,
            osdi_workers: workers,
            noise_fmax: Some(1e9),
            white_noise_seed: Some(42),
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        let mut trace = vec![];
        while sim.time < 8. * h {
            sim.step(8. * h)?;
            let diff = sim.x[p] - sim.x[n];
            assert!(diff.is_finite());
            trace.push(diff.to_bits());
        }
        Ok(trace)
    };
    let serial = run(1, "1e-25")?;
    assert_eq!(serial, run(20, "1e-25")?);
    assert_ne!(serial, run(1, "0")?);
    Ok(())
}

#[test]
fn tier2_rejects_missing_bundle() {
    tier2::assert_missing_bundle_fails("bsim4_ecl::noise::tier2_berkeley_offline");
}

#[test]
fn tier2_berkeley_offline() {
    if tier2::required() {
        berkeley_offline();
    }
}

#[test]
#[ignore = "requires third_party/osdi"]
fn berkeley_offline() {
    // --include-ignored can select both entry points in the same process.
    // They share the same scratch directory and offline library.
    static RUN: std::sync::Once = std::sync::Once::new();
    RUN.call_once(|| qualify_berkeley().unwrap());
}

fn qualify_berkeley() -> std::result::Result<(), Box<dyn std::error::Error>> {
    tier2::check_bundle(
        &osdi_dir::osdi_dir(),
        &[
            "local/bin/ngspice",
            "osdi.h",
            "tarballs/ngspice-47.tar.gz",
            SKY_LOD,
        ],
    );
    let Some((bench, lib)) = sky130_bench("berkeley")? else {
        return Ok(());
    };
    terminals(lib.clone())?;
    let modern = PAIR
        .replace("version=4.5", "version=4.83")
        .replace("tnoimod=0 fnoimod=0", "tnoimod=1 fnoimod=1");
    bench.verify(&modern, ["ma", "mb"], &lib, 0.005)?;
    bench.verify(PAIR, ["ma", "mb"], &lib, 0.005)?;
    let max_nf_error_db = bench.lna(&lib)?;
    let dc_points = bench.bins(&lib)?;
    differential(lib)?;
    println!("TIER2 check=berkeley_offline model=bsim4_ecl workers=1,20 dc_points={dc_points} max_nf_error_db={max_nf_error_db:e} limit_db=0.05");
    Ok(())
}

const SKY: &str = "pdk_models/sky130-models";
fn sky(cell: &str, corner: &str) -> String {
    let base = format!("{SKY}/cells/{cell}/sky130_fd_pr__{cell}");
    format!(
        "SKY130 {cell} {corner}
.include {SKY_LOD}
.include {base}__mismatch.corner.spice
.include {base}__{corner}.corner.spice"
    )
}

impl Bench {
    fn bins(&self, lib: &Path) -> Result<usize> {
        let mut passed = 0;
        for (cell, sign, count, load) in
            [("nfet_01v8", 1., 180, 1.4e4), ("pfet_01v8", -1., 108, 9e4)]
        {
            let name = format!("sky130_fd_pr__{cell}");
            for corner in ["tt", "ff", "ss"] {
                let source = format!("{SKY}/cells/{cell}/{name}__{corner}.pm3.spice");
                let cards = fs::read_to_string(self.bundle.join(source)).unwrap();
                let mut body = format!(
                    "{}\n.options temp=27 tnom=27 reltol=1e-5\nVdd dd 0 {}\nVin in 0 0\n",
                    sky(cell, corner),
                    sign * 1.8
                );
                let mut probes = String::new();
                let bounds = cards.lines().filter(|s| s.starts_with("+ lmin "));
                for (i, line) in bounds.enumerate() {
                    let fields: Vec<_> = line.split_whitespace().collect();
                    let value = |j: usize| fields[j].parse::<f64>().unwrap();
                    let (l, w) = ((value(3) * value(6)).sqrt(), (value(9) * value(12)).sqrt());
                    writeln!(
                        body,
                        "X{i} out{i} in 0 0 {name} l={l} w={w}\nR{i} dd out{i} {}",
                        load * l / w
                    )
                    .unwrap();
                    write!(probes, " v(out{i})").unwrap();
                }
                assert_eq!(probes.split_whitespace().count(), count);
                let rows = self.oracle(
                    &body,
                    &format!("dc Vin {} {} {}", 0.9 * sign, 1.4 * sign, 0.5 * sign),
                    &probes,
                );
                assert_eq!(rows.len(), 2);
                let mut deck = parse_spice_str(&body, Some(&self.bundle))?;
                deck.libraries.push(lib.into());
                let mut c = unsafe { deck.build_circuit()? };
                for (row, gate) in rows.into_iter().zip([0.9, 1.4]) {
                    assert!((row[0] - gate * sign).abs() < 1e-12);
                    assert_eq!(row.len(), count + 1);
                    let mut solve = |n| {
                        c.set_osdi_workers(n);
                        c.operating_point(None, Some(("vin", row[0])), &Backend::Sparse)
                    };
                    let x = solve(1)?;
                    assert!(x
                        .iter()
                        .zip(solve(20)?)
                        .all(|(a, b)| a.to_bits() == b.to_bits()));
                    for (i, want) in row[1..].iter().enumerate() {
                        let v = x[c.node(&format!("out{i}")).unwrap().0];
                        let err = (v - want).abs();
                        assert!(
                            err <= 2e-3 && err <= 0.005 * want.abs(),
                            "{cell}/{corner}/{i} {v} vs {want}"
                        );
                        passed += 1;
                    }
                }
            }
        }
        assert_eq!(passed, 1728);
        Ok(passed)
    }

    fn lna(&self, lib: &Path) -> Result<f64> {
        let analysis = "noise v(out) vin lin 21 1G 3G";
        let body = format!(
            "{}
.options temp=16.85 tnom=27
Vin src 0 1.05 AC 1
Rs src in 50
Vdd dd 0 1.8
Ld dd drain 30n
Rd dd drain 1k
Cout drain out 150p
Rl out 0 50
Xamp drain in 0 0 sky130_fd_pr__nfet_01v8 l=0.15u w=80u",
            sky("nfet_01v8", "tt")
        );
        let rows = self.oracle(
            &body,
            &format!("{analysis}\nsetplot noise1"),
            "inoise_spectrum",
        );
        let mut deck = parse_spice_str(&format!("{body}\n.{analysis}"), Some(&self.bundle))?;
        deck.libraries.push(lib.into());
        let grid = deck.noise.as_ref().unwrap().sweep.frequencies()?;
        let c = unsafe { deck.build_circuit()? };
        let ports = (c.node("out").unwrap(), zams_solve::GROUND);
        let sweep = |n| c.noise_sweep_with_workers(&grid, ports, "vin", n, &Backend::Sparse);
        let mut worst = 0.0_f64;
        assert_eq!(rows.len(), 21);
        let (one, many) = (sweep(1)?, sweep(20)?);
        assert_eq!((one.len(), many.len()), (21, 21));
        for ((a, b), row) in one.iter().zip(many).zip(rows) {
            assert_eq!(a.input_psd.to_bits(), b.input_psd.to_bits());
            assert_eq!(a.output_psd.to_bits(), b.output_psd.to_bits());
            assert!((a.frequency_hz / row[0] - 1.).abs() < 1e-12);
            // Both noise factors divide input PSD by the same 4 k T Rs.
            let db = 10. * (a.input_psd / row[1].powi(2)).log10().abs();
            assert!(db <= 0.05, "{db} dB at {} Hz", row[0]);
            worst = worst.max(db);
        }
        let lna = body
            .replace("Vin src 0 1.05 AC 1\nRs src in 50\n", "")
            .replace("Rl out 0 50\n", "");
        Ok(worst.max(coherent_berkeley(self, lib, &lna)?))
    }
}

const MODE_TWO: &str = "mode two
.model dut nmos level=54 version=4.83 vth0=0.55 k1=0.53 k2=-0.0186 tnoimod=2 fnoimod=0 kf=0
M1 d g 0 0 dut w=8u l=0.5u";

fn mode_two_bench() -> String {
    format!("{MODE_TWO}\nVdd dd 0 1.8\nVin src 0 1 AC 1\nRd dd d 50\nRg src g 50")
}

#[test]
fn tnoimod2_berkeley_descriptor_names_match_ngspice47(
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    let Some(lib) = library() else { return Ok(()) };
    let root = zams_api::clean_canonicalize(&osdi_dir::osdi_dir())?;
    let bench = scratch_bench(&root, "mode-two")?;
    // The CLI compatibility entry point builds the same pinned Berkeley
    // sources with only the descriptor's public name changed.
    let compat = bench.scratch.join("bsim4_ecl.osdi");
    let build = berkeley::python()
        .arg(Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-cli/pdk/prepare_bsim4.py"))
        .arg(root)
        .arg(&compat)
        .output()?;
    assert!(build.status.success(), "{build:?}");
    let forward = mode_two_bench();
    // Hold the physical drain at 0 V but keep it distinct from the bulk
    // during device qualification. The output is now the physical source.
    let reverse = forward.replace("M1 d g 0 0", "Vs s 0 0\nM1 s g d 0");
    for body in [forward, reverse] {
        let rows = bench.oracle(
            &body,
            "noise v(d) vin lin 3 1G 3G 1\nsetplot noise1",
            "onoise_spectrum onoise.m1.corl",
        );
        assert_eq!(rows.len(), 3);
        let grid: Vec<_> = rows.iter().map(|r| r[0]).collect();
        let check = |descriptor: &str, path: &Path| -> Result<Vec<u64>> {
            let mut deck = parse_spice_str(&body.replace("nmos level=54", descriptor), None)?;
            deck.libraries.push(path.into());
            let c = unsafe { deck.build_circuit()? };
            let ports = (c.node("d").unwrap(), zams_solve::GROUND);
            let points = c.ranked_noise_sweep(&grid, ports, "vin", 50, 1, &Backend::Sparse)?;
            assert_eq!(points.len(), rows.len());
            let mut bits = Vec::new();
            for (p, row) in points.iter().zip(&rows) {
                let corl = p
                    .contributors
                    .iter()
                    .find(|(s, _)| s.ends_with(".corl"))
                    .expect("missing TNOIMOD=2 correlated source")
                    .1;
                for (psd, asd) in [(p.point.output_psd, row[1]), (corl, row[2])] {
                    assert!(
                        asd > 0. && (psd / asd.powi(2) - 1.).abs() < 0.001,
                        "{descriptor} at {} Hz: {psd:e} vs {:e}",
                        row[0],
                        asd.powi(2)
                    );
                    bits.push(psd.to_bits());
                }
            }
            Ok(bits)
        };
        assert_eq!(check("bsim4_ecl", &lib)?, check("bsim4va", &compat)?);
    }
    Ok(())
}

fn coherent_berkeley(bench: &Bench, lib: &Path, lna: &str) -> Result<f64> {
    use zams_solve::{
        floquet::{ForcedOrbit, NoiseReadout, Shooting},
        GROUND,
    };
    let reference = bench.oracle(
        &format!("{lna}\nV1 in 0 1.05 portnum 1 z0 50\nV2 out 0 0 portnum 2 z0 50"),
        "sp lin 21 1G 3G 1",
        "real(nf) real(nfmin) real(rn)",
    );
    assert_eq!(reference.len(), 21);
    let grid: Vec<_> = reference.iter().map(|r| r[0]).collect();
    let builder = |text: &str| {
        let mut d = parse_spice_str(text, Some(&bench.bundle))?;
        d.libraries.push(lib.into());
        unsafe { d.circuit_builder() }
    };
    let mut b = builder(lna)?;
    for (name, v) in [("in", 1.05), ("out", 0.)] {
        let p = b.node(name);
        b.rf_port(p, GROUND, 50., v)?;
    }
    let c = b.build()?;
    let mut worst = [0f64; 3];
    let white = c.port_sweep(&grid, &Backend::Sparse)?;
    assert_eq!(white.len(), reference.len());
    let all = c.port_sweep_noise(&grid[..1], 1, true, &Backend::Sparse)?;
    assert!(all[0].c_b[1][1].re > white[0].c_b[1][1].re);
    for (p, r) in white.iter().zip(reference) {
        let kt = 290. * 1.380649e-23;
        let (s, g) = (p.s[0][0], p.s[1][0]);
        let a = p.c_b[1][1].re / kt / g.abs().powi(2);
        let b = p.c_b[0][1] / g.conj() * (1. / kt);
        let h = 0.5 * (a * (1. - s.abs().powi(2)) - p.c_b[0][0].re / kt) + (s.conj() * b).re;
        let det = a * p.c_b[0][0].re / kt - b.abs().powi(2);
        let min = h + (h * h + det).sqrt();
        let v = s * a + zams_solve::Complex64::new(a, 0.) - b;
        let rn = 12.5 * (v.abs().powi(2) + det) / a;
        let db = [
            10. * (1. + a).log10() - r[1],
            10. * (1. + min).log10() - r[2],
            10. * (rn / r[3]).log10(),
        ];
        for (w, e) in worst.iter_mut().zip(db) {
            assert!(e.is_finite());
            *w = w.max(e.abs());
        }
    }
    eprintln!("SKY130 worst NF, NFmin, Rn errors (dB) {worst:?}");
    assert!(worst.iter().all(|&v| v <= 0.05));

    let mut b = builder(MODE_TWO)?;
    for (name, v) in [("g", 1.), ("d", 1.8)] {
        let p = b.node(name);
        b.rf_port(p, GROUND, 50., v)?;
    }
    let rf = b.build()?;
    let x = rf.dc(0., &Backend::Sparse)?;
    let [pd, pg, tau] = rf
        .dc_opvars(0, &x, ["corl_d", "corl_g", "corl_tau"])?
        .map(Option::unwrap);
    let sweep = |n| rf.port_sweep_with_workers(&grid, n, &Backend::Sparse);
    for (p, q) in sweep(1)?.iter().zip(sweep(20)?) {
        assert_eq!(p.c_b, q.c_b);
        let cy = p.c_y.as_ref().unwrap();
        let u = TAU * p.frequency_hz * tau;
        let gate = pg * u * u / (1. + u * u);
        assert!(pd > 0. && gate > 0.);
        assert!((cy[0][0].re / gate - 1.).abs() < 1e-8);
        assert!((cy[0][1].im / (pd * gate).sqrt() - 1.).abs() < 1e-8);
        assert_eq!(cy[0][1], cy[1][0].conj());
        assert!(cy[0][0].re * cy[1][1].re >= cy[0][1].abs().powi(2));
    }
    let body = mode_two_bench();
    let rows = bench.oracle(
        &body,
        "noise v(d) vin lin 3 1G 3G 1\nsetplot noise1",
        "onoise_spectrum onoise.m1.corl",
    );
    let c = builder(&format!("{body}\nVp pump 0 SIN(0 0.1 4G)"))?.build()?;
    let d = c.node("d").unwrap();
    let hz = rows[1][0];
    let point = c
        .ranked_noise_sweep(&[hz], (d, GROUND), "vin", 50, 1, &Backend::Sparse)?
        .remove(0);
    let mut sources = point.contributors.iter();
    let corl = sources.find(|(s, _)| s.ends_with(".corl")).unwrap().1;
    assert!((corl / rows[1][2].powi(2) - 1.).abs() < 0.001);
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance(4e9, 3)?;
        let hb = c.hb_pnoise_devices(&orbit, hz, [(d, GROUND); 2])?;
        let period = 1. / 4e9;
        let sim = Simulator::new(
            c.clone(),
            Config {
                osdi_workers: workers,
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: period / 128.,
                max_step: period / 128.,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let shot = ForcedOrbit::shoot(
            &sim,
            Shooting {
                period,
                atol: 1e-10,
                rtol: 1e-8,
                max_newton: 8,
            },
        )?;
        let pn = shot.pnoise_devices(hz, d, NoiseReadout::TimeAverage)?;
        Ok([hb.output_psd[0][0].re, pn])
    };
    let [hb, pn] = run(1)?;
    assert_eq!([hb, pn].map(f64::to_bits), run(20)?.map(f64::to_bits));
    for p in [point.point.output_psd, hb, pn] {
        let reference = rows[1][1].powi(2);
        assert!((p / reference - 1.).abs() < 0.001, "{p:e} vs {reference:e}");
    }
    Ok(worst[0])
}

#[test]
fn sky130_source_follower_avoids_stalled_dc_corrections(
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    let Some((bench, lib)) = sky130_bench("follower")? else {
        return Ok(());
    };
    let body = format!(
        "{}
.options temp=27 tnom=27 reltol=1e-6 abstol=1e-14 vntol=1e-9
Vdd dd 0 1.8
Xbuf dd in out 0 sky130_fd_pr__nfet_01v8 l=0.15u w=1u as=0.3p ad=0.3p ps=2.6u pd=2.6u
Rs out 0 20k
Vin in 0 0",
        sky("nfet_01v8", "tt")
    );
    let reference = bench.oracle(&body, "dc Vin 0 1.8 0.225", "v(out)");
    assert_eq!(reference.len(), 9);
    let mut deck = parse_spice_str(&body, Some(&bench.bundle))?;
    deck.libraries.push(lib);
    let run = |workers| -> Result<_> {
        let mut c = unsafe { deck.build_circuit()? };
        c.set_osdi_workers(workers);
        let out = c.node("out").unwrap().0;
        let mut previous = None::<Vec<f64>>;
        let mut bits = Vec::new();
        let mut iterations = 0;
        for (i, row) in reference.iter().enumerate() {
            let vin = i as f64 * 0.225;
            let x = c.operating_point(previous.as_deref(), Some(("vin", vin)), &Backend::Auto)?;
            assert!((vin - row[0]).abs() < 1e-12);
            assert!(
                (x[out] - row[1]).abs() < 1e-6,
                "Vin={vin} out={} vs {}",
                x[out],
                row[1]
            );
            iterations += c.dc_stats().iterations;
            bits.extend(x.iter().map(|v| v.to_bits()));
            previous = Some(x);
        }
        // Include both the cold shunt ladder and all warm corrections.
        // A stalled watchdog used to spend 100 iterations on one bias alone.
        assert!(iterations < 150, "{iterations} DC iterations");
        Ok((iterations, bits))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn sky130_cascode_mirror_cold_sweep_matches_ngspice(
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    let Some((bench, lib)) = sky130_bench("cascode")? else {
        return Ok(());
    };
    // Both stacks start in weak inversion. Checking only the output rail
    // would miss a wrong operating point on either high-impedance node.
    let n = "sky130_fd_pr__nfet_01v8 l=0.15u w=1u as=0.3p ad=0.3p ps=2.6u pd=2.6u";
    let body = format!(
        "{}
.options temp=27 tnom=27 reltol=1e-6 abstol=1e-14 vntol=1e-9
Vdd dd 0 1.8
Rbias dd top 12k
Rref in top 4k
Xbias top top lower 0 {n}
Xref lower lower 0 0 {n}
Xcas out top middle 0 {n}
Xsink middle lower 0 0 {n}
Rload dd out 10k
Vin in 0 0",
        sky("nfet_01v8", "tt")
    );
    let reference = bench.oracle(
        &body,
        "dc Vin 0 1.8 0.225",
        "v(out) v(top) v(lower) v(middle)",
    );
    assert_eq!(reference.len(), 9);
    let mut deck = parse_spice_str(&body, Some(&bench.bundle))?;
    deck.libraries.push(lib);
    let sweep = zams_solve::DcSweep {
        source: "vin".into(),
        start: 0.,
        stop: 1.8,
        step: 0.225,
    };
    let run = |workers| -> Result<_> {
        let c = unsafe { deck.build_circuit()? };
        c.set_osdi_workers(workers);
        let points = c.dc_sweep(&sweep, &Backend::Auto)?;
        assert_eq!(points.len(), reference.len());
        let mut bits = Vec::new();
        for (point, row) in points.iter().zip(&reference) {
            assert_eq!(row.len(), 5);
            assert!((point.value - row[0]).abs() < 1e-12);
            for (name, expected) in ["out", "top", "lower", "middle"].into_iter().zip(&row[1..]) {
                let v = point.x[c.node(name).unwrap().0];
                assert!(
                    (v - expected).abs() < 1e-7,
                    "Vin={} {name}: {v} vs {expected}",
                    point.value
                );
            }
            bits.extend(point.x.iter().map(|v| v.to_bits()));
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

fn sky_cmos() -> String {
    let pmos = sky("pfet_01v8", "tt")
        .lines()
        .skip(2)
        .collect::<Vec<_>>()
        .join("\n");
    format!("{}\n{pmos}", sky("nfet_01v8", "tt"))
}

fn sky130_regenerative_dc_vs_ngspice47(bench: &Bench, lib: &Path) -> Result<()> {
    let models = format!(
        "{}
.options temp=27 tnom=27 reltol=1e-9 abstol=1e-14 vntol=1e-10
Vdd dd 0 1.8",
        sky_cmos()
    );
    let inverters = "Xp q qb dd dd sky130_fd_pr__pfet_01v8 l=0.15u w=2u
Xn q qb 0 0 sky130_fd_pr__nfet_01v8 l=0.15u w=1u
Xpb qb gate dd dd sky130_fd_pr__pfet_01v8 l=0.15u w=2u
Xnb qb gate 0 0 sky130_fd_pr__nfet_01v8 l=0.15u w=1u";
    // The reference uses the nominal SKY130 pw2nd_05v5 bottom-junction
    // area terms (1 and 8 square microns) and a weak PMOS startup path.
    let bandgap = "Vstart start 0 0.9
Xstart a start dd dd sky130_fd_pr__pfet_01v8 l=1u w=1u
.model unit D(is=2.75e-15 n=1.2928)
.model eight D(is=2.2e-14 n=1.2928)
D1 a 0 unit
D8 b 0 eight
R1 ref a 8k
R2 ref ptat 8k
R3 ptat b 1k
Eamp ref 0 a ptat 10000";
    for (kind, body, nodes) in [
        (
            "multifinger",
            // Both devices have 1 um fingers. Probe the loaded drains to
            // check the selected SKY130 model and the stamped total width.
            ".options wnflag=1
Vin in 0 0.9
X4 d4 in 0 0 sky130_fd_pr__nfet_01v8 l=0.15u w=4u nf=4
X10 d10 in 0 0 sky130_fd_pr__nfet_01v8 l=0.15u w=10u nf=10
R4 dd d4 1k
R10 dd d10 400"
                .into(),
            ["in", "d4", "d10"],
        ),
        (
            "Schmitt",
            format!("{inverters}\nVin in 0 1.12\nRi in gate 10k\nRf q gate 60k"),
            ["gate", "q", "qb"],
        ),
        (
            "latch",
            format!("{inverters}\nRfb q gate 100\nRset dd q 2k\nRreset qb 0 2k"),
            ["gate", "q", "qb"],
        ),
        ("bandgap", bandgap.into(), ["a", "b", "ref"]),
        (
            "hold",
            bandgap.replace("start 0 0.9", "start 0 1.3"),
            ["a", "b", "ref"],
        ),
    ] {
        let body = format!("{models}\n{body}");
        let probes = nodes.map(|n| format!("v({n})")).join(" ");
        let reference = bench.oracle(&body, "op", &probes);
        assert_eq!(reference[0].len(), nodes.len() + 1);
        let mut deck = parse_spice_str(body.split("\nEamp").next().unwrap(), Some(&bench.bundle))?;
        deck.libraries.push(lib.into());
        let run = |workers| -> Result<_> {
            let mut builder = unsafe { deck.circuit_builder()? };
            if matches!(kind, "bandgap" | "hold") {
                let [v, a, ptat] = ["ref", "a", "ptat"].map(|n| builder.node(n));
                builder.vcvs(v, zams_solve::GROUND, a, ptat, 1e4);
            }
            let mut c = builder.build()?;
            c.set_osdi_workers(workers);
            // Weaken the startup transistor after the reference has started.
            let x = if kind == "hold" {
                let start = c.operating_point(None, Some(("vstart", 0.9)), &Backend::Sparse)?;
                c.operating_point(Some(&start), None, &Backend::Sparse)?
            } else {
                c.dc(0., &Backend::Sparse)?
            };
            assert!(c.dc_residual(0., &x)?.iter().all(|r| r.abs() < 1e-9));
            for (node, expected) in nodes.iter().zip(&reference[0][1..]) {
                let v = x[c.node(node).unwrap().0];
                eprintln!("{kind} {node} {v} vs {expected}");
                assert!((v - expected).abs() <= 1e-6);
            }
            Ok((
                c.dc_stats().iterations,
                x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
            ))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn sky130_pfet_small_newton_reuses_lu_and_wakes_limiters(
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    let Some((bench, lib)) = sky130_bench("pfet-tran")? else {
        return Ok(());
    };
    for corner in ["tt", "ss", "ff"] {
        check_pfet(&bench, &lib, corner)?;
    }
    Ok(())
}

fn check_pfet(bench: &Bench, lib: &Path, corner: &str) -> Result<()> {
    // Four independent loads sharing the gate and supply give eight MNA
    // unknowns before any internal nodes added by the selected card.
    let mut body = format!(
        "{}
.options temp=27 tnom=27 reltol=1e-5 method=trap
Vdd dd 0 -1.8
Vin in 0 PWL(0 -0.9 100p -0.9 500p -1.4 700p -1.4 950p -0.9)",
        sky("pfet_01v8", corner)
    );
    for i in 0..4 {
        write!(
            body,
            "
X{i} out{i} in 0 0 sky130_fd_pr__pfet_01v8 l=0.15u w=1.26u
R{i} dd out{i} {}k
C{i} out{i} 0 20f",
            6 + 2 * i
        )
        .unwrap();
    }
    let probes = "v(out0) v(out1) v(out2) v(out3)";
    let dc = bench.oracle(&body, "dc Vin -0.9 -1.4 -0.05", probes);
    let wave = bench.oracle(
        &body,
        &format!("tran 10p 1n 0 0.5p\nlinearize {probes}"),
        probes,
    );
    assert_eq!((dc.len(), wave.len()), (11, 101));
    let mut deck = parse_spice_str(&format!("{body}\n.tran 10p 1n 0 1p"), Some(&bench.bundle))?;
    deck.libraries.push(lib.into());
    let run = |workers, tral: bool| -> Result<_> {
        let c = unsafe { deck.build_circuit()? };
        c.set_osdi_workers(workers);
        let outputs = [0, 1, 2, 3].map(|i| c.node(&format!("out{i}")).unwrap());
        let mut bits = Vec::new();
        let mut peak = 0_f64;
        let mut check = |row: &[f64], values: [f64; 4]| {
            assert_eq!(row.len(), 5);
            for (v, reference) in values.into_iter().zip(&row[1..]) {
                let error = (v - reference).abs();
                assert!(error <= 2e-3, "{row:?} got {v} error {error}");
                peak = peak.max(error);
            }
        };
        let sweep = zams_solve::DcSweep {
            source: "vin".into(),
            start: -0.9,
            stop: -1.4,
            step: -0.05,
        };
        let points = c.dc_sweep(&sweep, &Backend::Auto)?;
        assert_eq!(c.newton_timing().dense_fallbacks, 0);
        assert_eq!(points.len(), dc.len());
        for (point, row) in points.iter().zip(&dc) {
            assert!((point.value - row[0]).abs() < 1e-12);
            check(row, outputs.map(|n| point.x[n.0]));
            bits.extend(point.x.iter().map(|v| v.to_bits()));
        }
        let mut config = deck.transient_config()?;
        config.osdi_workers = workers;
        config.tral = tral.then(zams_solve::TralConfig::default);
        let mut sim = Simulator::new(c, config, vec![], true)?;
        assert!((8..=32).contains(&sim.x.len()));
        let mut sample = 0;
        while sim.time < 1e-9 {
            let (step, _) = sim.step(1e-9)?;
            bits.extend([step.end.to_bits(), step.middle.to_bits()]);
            bits.extend(
                step.stage
                    .iter()
                    .chain(step.last.iter())
                    .map(|v| v.to_bits()),
            );
            for i in 0..4 {
                let states = sim.accepted_osdi_states(i).unwrap();
                assert_eq!(states.len(), 12);
                bits.extend(states.iter().map(|v| v.to_bits()));
            }
            while sample < wave.len() && wave[sample][0] <= step.end + 1e-23 {
                let u = ((wave[sample][0] - step.start) / (step.end - step.start)).clamp(0., 1.);
                check(&wave[sample], outputs.map(|n| step.node_at(n, u)));
                sample += 1;
            }
        }
        assert_eq!(sample, wave.len());
        let stats = sim.tral_stats();
        let calls = sim.circuit.sparse_calls();
        eprintln!("PFET {corner} {workers}T TRAL={tral} peak={peak:e} V LU={calls:?} {stats:?}");
        assert_eq!(sim.circuit.newton_timing().dense_fallbacks, 0);
        assert!(calls.1 > 100);
        if tral {
            assert!(stats.latent_hits > 0 && stats.wake_events > 0);
        }
        Ok(bits)
    };
    for tral in [false, true] {
        assert!(run(1, tral)? == run(20, tral)?, "{corner}, TRAL={tral}");
    }
    Ok(())
}

#[test]
fn open_pdk_tran_matches_ngspice_and_thread_bits(
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    let have_sky130 = sky130_available()?;
    let Some(bsim) = library() else { return Ok(()) };
    let root = zams_api::clean_canonicalize(&osdi_dir::osdi_dir())?;
    let bench = scratch_bench(&root, "pdk-tran")?;
    // ngspice uses its built-in level 54 for SKY130 and the same pinned
    // PSP103 descriptor as the solver for the flattened SG13G2 TT cards.
    let sky = sky_cmos();
    let psp = root.join("osdi/psp103.osdi");
    // ngspice 47 treats quotes in pre_osdi as filename bytes. Use a
    // scratch-relative name even when the bundle path contains spaces.
    fs::copy(&psp, bench.scratch.join("psp103.osdi"))?;
    for (models, lib, rail, prefix, n, p, preload) in [
        (
            sky.as_str(),
            &bsim,
            1.8,
            "X",
            "sky130_fd_pr__nfet_01v8 l=0.15u w=1u as=0.3p ad=0.3p ps=2.6u pd=2.6u",
            "sky130_fd_pr__pfet_01v8 l=0.15u w=3u as=0.9p ad=0.9p ps=6.6u pd=6.6u",
            "",
        ),
        (
            "SG13G2 TT\n.include oracle/models/ihp_sg13g2_lv_flat_tt.mod",
            &psp,
            1.2,
            "N",
            "sg13g2_lv_nmos_psp l=130n w=1u",
            "sg13g2_lv_pmos_psp l=130n w=2u",
            "pre_osdi ./psp103.osdi\n",
        ),
    ] {
        if prefix == "X" && !have_sky130 {
            continue;
        }
        let inverter = |out| {
            format!(
                "Vin in 0 PWL(0 0 100p 0 250p {rail} 500p {rail} 650p 0)
{prefix}p {out} in dd dd {p}
{prefix}n {out} in 0 0 {n}
Cl {out} 0 10f"
            )
        };
        let ring = format!(
            "Ikick 0 out PWL(0 0 50p 0 60p 500u 90p 500u 100p 0)
{prefix}pa a out dd dd {p}
{prefix}na a out 0 0 {n}
{prefix}pb b a dd dd {p}
{prefix}nb b a 0 0 {n}
{prefix}pc out b dd dd {p}
{prefix}nc out b 0 0 {n}
Ca a 0 20f
Cb b 0 20f
Cl out 0 20f"
        );
        let mirror = format!(
            "Iref 0 bias PWL(0 10u 100p 10u 300p 80u 500p 80u 700p 10u)
{prefix}ref bias bias 0 0 {n}
{prefix}sink out bias 0 0 {n}
Rload dd out 10k
Cl out 0 10f"
        );
        let mut ladder = inverter("x0");
        for i in 1..40 {
            write!(ladder, "\nR{i} x{} x{i} 50\nC{i} x{i} 0 2f", i - 1)?;
        }
        ladder.push_str("\nR40 x39 out 50\nC40 out 0 2f");
        for (name, circuit, step) in [
            ("inv", inverter("out"), "0.25p"),
            ("ring", ring, "0.1p"),
            ("mirror", mirror, "0.25p"),
            ("ladder", ladder, "0.25p"),
        ] {
            let body = format!(
                "{models}
.options temp=27 tnom=27 method=trap reltol=1e-6 abstol=1e-14 vntol=1e-9
Vdd dd 0 {rail}
{circuit}"
            );
            let tran = format!("tran 5p 1n 0 {step}");
            let wave = bench.oracle(
                &body,
                &format!("{preload}{tran}\nlinearize v(out)"),
                "v(out)",
            );
            assert_eq!(wave.len(), 201);
            for (i, row) in wave.iter().enumerate() {
                assert_eq!(row.len(), 2);
                assert!((row[0] - i as f64 * 5e-12).abs() < 1e-21);
            }
            assert!(wave.iter().any(|r| (r[1] - wave[0][1]).abs() > 0.2));
            let mut deck = parse_spice_str(&format!("{body}\n.{tran}"), Some(&bench.bundle))?;
            deck.libraries.push(lib.clone());
            let run = |workers, wide_steps: bool| -> Result<_> {
                let mut config = deck.transient_config()?;
                config.osdi_workers = workers;
                let voltage_limit = if wide_steps {
                    // Let LTE choose the mesh through the transitions. Keep
                    // the same fine ngspice waveform as the reference.
                    config.max_step = 10e-12;
                    2e-3
                } else {
                    config.tral = Some(Default::default());
                    1e-4
                };
                let c = unsafe { deck.build_circuit()? };
                let out = c.node("out").unwrap();
                let mut sim = Simulator::new(c, config, vec![], true)?;
                let mut sample = 0;
                let mut peak = 0_f64;
                let mut reused = 0;
                let mut trace = Vec::new();
                while sim.time < 1e-9 {
                    let (s, _) = sim.step(1e-9)?;
                    reused += usize::from(sim.stats.last_linear.reused_factor);
                    trace.extend([s.end.to_bits(), s.middle.to_bits()]);
                    trace.extend(
                        s.first
                            .iter()
                            .chain(s.stage.iter())
                            .chain(s.last.iter())
                            .chain(sim.accepted_charge())
                            .chain(sim.accepted_qdot())
                            .map(|v| v.to_bits()),
                    );
                    while sample < wave.len() && wave[sample][0] <= s.end + 1e-23 {
                        let row = &wave[sample];
                        let u = ((row[0] - s.start) / (s.end - s.start)).clamp(0., 1.);
                        let err = (s.node_at(out, u) - row[1]).abs();
                        assert!(err < voltage_limit, "{name} at {} s error {err} V", row[0]);
                        peak = peak.max(err);
                        sample += 1;
                    }
                }
                let timing = sim.circuit.newton_timing();
                let iterations = timing.newton_iters_total();
                eprintln!(
                    "{} {name} {workers}T peak={peak:e} V reused={reused} Newton={iterations} chord={}",
                    models.lines().next().unwrap(), timing.chord_solves
                );
                // At these step sizes a smooth edge usually takes one full
                // Newton stamp. Include DC and rejected trials in the budget.
                if name == "inv" || name == "ring" {
                    let budget = if name == "inv" { 5000 } else { 10500 };
                    assert!(iterations <= budget, "{name} used {iterations} iterations");
                }
                trace.extend([iterations, timing.chord_solves]);
                assert_eq!(sample, wave.len());
                if wide_steps {
                    let stats = &sim.stats;
                    eprintln!(
                        "{name} accepted={} rejected={} {}",
                        stats.accepted, stats.rejected, stats.rejection_reasons
                    );
                    // Trials and rejections with the previous sqrt controller
                    // at the same 10 ps ceiling. Require fewer total trials
                    // as well as halving retries, so tiny steps cannot pass.
                    let (trials, rejected) = match (prefix, name) {
                        ("X", "ring") => (444, 101),
                        ("X", "inv") => (280, 58),
                        ("N", "ring") => (340, 57),
                        ("N", "inv") => (232, 40),
                        _ => unreachable!(),
                    };
                    assert!(
                        stats.accepted + stats.rejected < trials,
                        "{prefix} {name}: expected fewer than {trials} trials"
                    );
                    assert!(
                        2 * stats.rejected <= rejected,
                        "{prefix} {name}: expected at most half of {rejected} rejections"
                    );
                } else {
                    assert!(reused > 0, "{name} never reused a transient factor");
                }
                trace.extend([sim.trajectory_hash, sim.stats.accepted, sim.stats.rejected]);
                Ok(trace)
            };
            assert!(
                run(1, false)? == run(20, false)?,
                "{name} trajectory mismatch"
            );
            if name == "ring" || name == "inv" {
                assert!(
                    run(1, true)? == run(20, true)?,
                    "{name} adaptive trajectory mismatch"
                );
            }
        }
    }
    Ok(())
}
