//! Compile this target in release mode at 405dff43 and on the candidate. Save
//! the first test executable as $base and run the second one under the lock.
//! `flock -x /tmp/zams-bench.lock env SPECTRE_MOS1_BASELINE="$base" "$new"
//! v0490_netlist_spectre_mos1_turbo:: --ignored --nocapture`
use std::{env, fmt::Write, hint::black_box, path::Path, process::Command, time::Instant};
use zams_solve::{
    linear::Backend, parse_netlist, parse_spice_str, Config, Mos1, Result, Simulator, SpiceTemplate,
};

const SPECTRE: &str = "simulator lang=spectre
global 0 vdd
parameters (unit=1um wn=unit + unit)
Vdd (vdd 0) vsource dc=1.2V
Vin (in 0) vsource dc=0.6 mag=1 type=pulse val0=0 val1=1.2 delay=100ps rise=50ps fall=50ps width=500ps period=1ns
Mn (out in 0 0) nch (W=wn L=0.5um m=2 ad=2p as=1p)
Mp (out in vdd vdd) pch w=4*unit l=500nm ad=3p as=2p
Cl (out 0) capacitor c=20fF
model NCH mos1 (type=n level=1 kp=110u vto=400mV lambda=0.03 cj=0.001 cgdo=1n)
model pch pmos kp=80u vt0=-0.42 lambda=0.02 cj=0.002 cgso=2n";

// Explicit SI values in the other dialect provide an independent local reference.
const SPICE: &str = "* CMOS
Vdd vdd 0 1.2
Vin in 0 dc 0.6 pulse(0 1.2 0.0000000001 0.00000000005 0.00000000005 0.0000000005 0.000000001) ac 1
Mn out in 0 0 nch ad=0.000000000002 as=0.000000000001 l=0.0000005 m=2 w=0.000002
Mp out in vdd vdd pch ad=0.000000000003 as=0.000000000002 l=0.0000005 w=0.000004
Cl out 0 0.00000000000002
.model nch nmos level=1 kp=0.00011 vto=0.4 lambda=0.03 cj=0.001 cgdo=1e-9
.model pch pmos level=1 kp=0.00008 vt0=-0.42 lambda=0.02 cj=0.002 cgso=2e-9";

fn simulate(text: &str, workers: usize) -> Result<([Mos1; 2], Vec<u64>)> {
    let c = parse_netlist(text)?;
    c.set_osdi_workers(workers);
    let devices = ["mn", "mp"].map(|name| c.mos1_instance(name).unwrap().clone());
    let x = c.dc(0., &Backend::Auto)?;
    let mut values = c.charges(&x)?;
    values.extend(x);
    let grid: Vec<_> = (1..=41).map(|i| f64::from(i) * 1e7).collect();
    let ac = c.map_ac_frequencies(&grid, None, workers, &Backend::Auto, |p| p.x)?;
    for v in ac.into_iter().flatten() {
        values.extend([v.re, v.im]);
    }
    let mut sim = Simulator::new(
        c,
        Config {
            initial_step: 2e-11,
            max_step: 2e-11,
            osdi_workers: workers,
            adaptive: false,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    while sim.time < 1e-9 {
        let (step, _) = sim.step(1e-9)?;
        values.extend([step.start, step.middle, step.end]);
        values.extend_from_slice(&step.stage);
        values.extend_from_slice(&step.last);
    }
    assert!(values.iter().all(|v| v.is_finite()));
    Ok((devices, values.into_iter().map(f64::to_bits).collect()))
}

#[test]
fn same_machine_topology_parameters_and_zero_ulp() -> Result<()> {
    let deck = parse_spice_str(SPECTRE, None)?;
    let reference = parse_spice_str(SPICE, None)?;
    assert_eq!(deck.elements().len(), 5);
    assert_eq!(reference.elements().len(), 5);
    for (a, b) in deck.elements().iter().zip(reference.elements()) {
        assert_eq!((a.kind, &a.name, &a.nodes), (b.kind, &b.name, &b.nodes));
        assert_eq!(a.multiplier.to_bits(), b.multiplier.to_bits());
        assert_eq!(a.ac, b.ac);
        assert_eq!(a.args, b.args);
    }
    for (name, ty) in [("nch", "__cli_nmos1"), ("pch", "__cli_pmos1")] {
        let model = &deck.models[name];
        assert_eq!(model.model_type, ty);
        let mut expected = reference.models[name].numeric.clone();
        expected.retain(|(key, _)| key != "level");
        expected.sort_by(|a, b| a.0.cmp(&b.0));
        assert_eq!(model.numeric, expected);
    }
    let expected = simulate(SPICE, 1)?;
    for workers in [1, 4, 8] {
        assert_eq!(simulate(SPECTRE, workers)?, expected, "{workers} workers");
        assert_eq!(simulate(SPICE, workers)?, expected, "{workers} workers");
    }
    Ok(())
}

fn decks() -> (String, String) {
    let mut scs = String::from("simulator lang=spectre\nglobal 0 vdd\nparameters w0=2u\n");
    for i in 0..4096 {
        writeln!(
            scs,
            "Mn{i} (d{i} g 0 0) nch w=w0 l=180n ad=2p as=1p m=2
Mp{i} (d{i} g vdd vdd) pch (w=4u l=180n ad=3p as=2p)
R{i} (d{i} 0) resistor r=10k
C{i} (d{i} 0) capacitor c=15f"
        )
        .unwrap();
    }
    scs.push_str("model nch mos1 type=n vto=0.4 kp=110u\nmodel pch pmos vto=-0.4 kp=80u");
    let mut spice = String::from("* MOS1 model and geometry array\n");
    for i in 0..1024 {
        writeln!(spice, ".model n{i} nmos (level=1 vto=0.4 kp=110u gamma=0.5 phi=0.7 lambda=0.03 tox=10n ld=5n cgso=1n cgdo=1n cj=1m cjsw=1n mj=0.4 mjsw=0.3 pb=0.8)").unwrap();
        for j in 0..8 {
            writeln!(
                spice,
                "M{i}_{j} d{i} g 0 0 n{i} W=2u L=180n AD=2p AS=2p PD=6u PS=6u M=2"
            )
            .unwrap();
        }
    }
    (scs, spice)
}

fn repeated_cells() -> String {
    // The subcircuit shares one model across all 16,384 transistor stamps.
    let mut deck = String::from(
        "* array
.model nch nmos level=1 vto=0.4 kp=110u gamma=0.5 phi=0.7 lambda=0.03 tox=10n
+ ld=5n cgso=1n cgdo=1n cj=1m cjsw=1n mj=0.4 mjsw=0.3 pb=0.8 is=1e-14
+ js=1e-6 tnom=27 af=1 kf=1e-25 nlev=2 fc=0.4 xj=60n
.subckt bank d g\n",
    );
    for i in 0..32 {
        writeln!(deck, "M{i} d g 0 0 nch w=2u l=180n").unwrap();
    }
    deck.push_str(".ends bank\n");
    for i in 0..512 {
        writeln!(deck, "X{i} d{i} g bank").unwrap();
    }
    deck
}

fn measure(scs: &str, spice: &str, shared: &str) -> Result<[u128; 4]> {
    let start = Instant::now();
    let template = SpiceTemplate::spectre(
        black_box(scs),
        Path::new("bench.scs"),
        Path::new("."),
        &mut Default::default(),
    )?
    .unwrap();
    let lower = start.elapsed().as_nanos();
    drop(black_box(template));
    let parse = |text, last| -> Result<_> {
        let start = Instant::now();
        let circuit = parse_netlist(black_box(text))?;
        let ns = start.elapsed().as_nanos();
        assert!(circuit.mos1_instance(last).is_some());
        Ok(ns)
    };
    Ok([
        lower,
        parse(scs, "mp4095")?,
        parse(spice, "m1023_7")?,
        parse(shared, "x511.m31")?,
    ])
}

#[test]
#[ignore = "paired release benchmark, run under flock -x /tmp/zams-bench.lock"]
fn paired_release() -> Result<()> {
    const BASE: &str = "SPECTRE_MOS1_BASELINE";
    const LABELS: [&str; 4] = [
        "Spectre lowering",
        "Spectre to Circuit",
        "SPICE MOS1 to Circuit",
        "SPICE shared MOS1 to Circuit",
    ];
    let Some(base) = env::var_os(BASE).filter(|s| !s.is_empty()) else {
        let (scs, spice) = decks();
        let shared = repeated_cells();
        measure(&scs, &spice, &shared)?;
        let times = measure(&scs, &spice, &shared)?;
        if env::var_os(BASE).is_some() {
            let [lower, spectre, mos, cells] = times;
            println!("\nns {lower} {spectre} {mos} {cells}");
            let deck = parse_spice_str(SPECTRE, None)?;
            eprintln!("{:?} {:?}", deck.elements(), deck.models);
            for workers in [1, 4, 8] {
                eprintln!("{:?}", simulate(SPECTRE, workers)?);
            }
        } else {
            for (label, ns) in LABELS.into_iter().zip(times) {
                println!("{label} {:.6} ms", ns as f64 / 1e6);
            }
            println!("Set {BASE} to the release test executable from 405dff43 for paired timings.");
        }
        return Ok(());
    };
    // Use identical child processes and alternate order. Neither executable
    // startup, warm-up, input generation nor output verification is timed.
    let executables = [std::path::PathBuf::from(base), env::current_exe().unwrap()];
    let mut samples: [[Vec<u128>; 4]; 2] = Default::default();
    let mut reference = None;
    for round in 0..9 {
        for index in [round % 2, 1 - round % 2] {
            let output = Command::new(&executables[index])
                .env(BASE, "")
                .args(["--ignored", "--exact", "paired_release", "--nocapture"])
                .arg("v0490_netlist_spectre_mos1_turbo::paired_release")
                .output()
                .unwrap();
            assert!(
                output.status.success(),
                "{}",
                String::from_utf8_lossy(&output.stderr)
            );
            assert!(!output.stderr.is_empty());
            assert_eq!(
                reference.get_or_insert_with(|| output.stderr.clone()),
                &output.stderr
            );
            let stdout = String::from_utf8(output.stdout).unwrap();
            let row = stdout.lines().find_map(|s| s.strip_prefix("ns ")).unwrap();
            for (bucket, ns) in samples[index].iter_mut().zip(row.split_whitespace()) {
                bucket.push(ns.parse::<u128>().unwrap());
            }
        }
    }
    for (i, label) in LABELS.iter().enumerate() {
        let [old, new] = samples.each_mut().map(|runs| {
            runs[i].sort_unstable();
            runs[i][4] as f64 / 1e6
        });
        println!(
            "{label} (9 pairs, median) 405dff43 {old:.6} ms, candidate {new:.6} ms, {:.3}×",
            old / new
        );
    }
    Ok(())
}

#[test]
fn malformed_cards_and_empty_groups() -> Result<()> {
    for (body, detail) in [
        ("model dc", "model"),
        ("model fet unknown", "unsupported Spectre model type"),
        ("model fet mos1 (kp= vto=1)", "missing parameter"),
        ("model fet mos1 (kp==1)", "missing parameter"),
        ("model fet mos1 KP=1 kp=2", "duplicate parameter kp"),
        ("model fet mos1 vto=1 vt0=1", "conflicting MOS1"),
        ("model fet mos1 type=q", "invalid MOS polarity"),
        ("parameters ()", "parameters"),
        ("run sweep {\n}", "sweep"),
        ("subckt cell ()", "missing ends"),
    ] {
        let err = parse_netlist(&format!("simulator lang=spectre\n{body}"))
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("<input>:2:") && err.contains(detail),
            "{body} -> {err}"
        );
    }
    let deck = parse_spice_str(
        "simulator lang=spectre
subckt empty ()
ends empty
X1 () empty
model nch mos1 ()
M1 (a g 0 0) nch ()",
        None,
    )?;
    assert_eq!(deck.elements().len(), 1);
    assert_eq!(deck.models["nch"].numeric, [("kp".to_owned(), 20e-6)]);
    Ok(())
}

#[test]
fn invalid_drawn_scaled_and_effective_geometry() {
    for key in ["W", "L"] {
        for (value, scale) in [
            ("-1u", "1"),
            ("0", "1"),
            ("NaN", "1"),
            ("+inf", "1"),
            ("1e309", "1"),
            ("1e308", "2"),
            ("1e-300", "1e-100"),
        ] {
            let deck = format!("simulator lang=spectre\nopts options scale={scale}\nmodel fet mos1\nM1 (d g 0 0) fet {key}={value}");
            let err = parse_netlist(&deck).unwrap_err().to_string();
            assert!(
                err.contains("<input>:4:") && err.contains("finite"),
                "{deck} -> {err}"
            );
        }
    }
    let err = parse_netlist("* MOS1\n.model n nmos level=1 ld=1u\nM1 d g 0 0 n L=2u").unwrap_err();
    assert!(err.to_string().contains("MOS1 l"), "{err}");
}

#[test]
fn repeated_spice_model_values_preserve_first_and_last_bindings() -> Result<()> {
    // Intrinsic and setup fields used to disagree on which value to use.
    // Only the unambiguous card may reach either lookup.
    let run = |model, workers| {
        let text = SPICE.replace("kp=0.00011", model).replace(
            "m=2 w=0.000002",
            "m=2 w=2u nrd=2 nrs=1 pd=3u ps=4u delvto=0.02 delvt0=-0.01",
        );
        simulate(&text, workers)
    };
    let unique = "kp=110u ld=5n rsh=20 delvto=0.01 delvt0=0.02 cjsw=1n mjsw=0.2 cbd=2f";
    let reference = run(unique, 1)?;
    let repeated = "kp=100u kp=110u ld=5n ld=10n rsh=20 rsh=30 delvto=0.01 delvto=0.05 \
                    delvt0=0.02 cjsw=1n cjsw=5n mjsw=0.2 mjsw=0.4 cbd=2f cbd=8f";
    for workers in [1, 4, 8] {
        let err = run(repeated, workers).unwrap_err().to_string();
        assert_eq!(err, "<input>:7: .model nch: duplicate model parameter kp");
        assert_eq!(run(unique, workers)?, reference);
    }
    Ok(())
}
