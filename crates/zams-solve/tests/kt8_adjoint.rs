#[path = "support/osdi_dir.rs"]
mod osdi_dir;
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use zams_solve::{adjoint::AdjointTape, *};

const PS: f64 = 1e-12;
const FC: f64 = 1e-15;

fn fixed(method: Method, h: f64) -> Config {
    Config {
        method,
        initial_step: h,
        max_step: h,
        adaptive: false,
        ..Config::default()
    }
}

fn objective(s: &Simulator, p: Node, n: Node) -> Vec<f64> {
    let mut c = vec![0.; s.x.len()];
    c[p.0] = 1.;
    c[n.0] = -1.;
    c
}

#[derive(Clone, Copy)]
struct Pulse {
    center: f64,
    width: f64,
    charge: f64,
}

impl Pulse {
    fn peak(self) -> f64 {
        2. * self.charge / self.width
    }

    // Use the smooth-source entry point for fixed-mesh differentiation so that
    // adding the perturbation never inserts extra steps or SpiceTrap restarts.
    fn stamp(self, b: &mut CircuitBuilder, n: Node) {
        b.smooth_current(GROUND, n, move |t| {
            let u = (t - self.center) / (0.5 * self.width);
            let slope = if u.abs() < 1. {
                -u.signum() * self.peak() * 2. / self.width
            } else {
                0.
            };
            (self.peak() * (1. - u.abs()).max(0.), slope)
        });
    }
}

// Cross-coupled CMOS inverters with a clocked equalization FET. Releasing
// equalization exposes positive feedback. A weak bias breaks exact symmetry.
fn latch(case: usize, method: Method, strike: Option<(Node, Pulse)>) -> Simulator {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    let rail = b.node("vdd");
    let clk = b.node("eq");
    let release = (20 + (case * 17 % 45) * 2) as f64 * PS;
    b.voltage(rail, GROUND, Source::Dc(1.2));
    b.voltage(
        clk,
        GROUND,
        Source::Pwl(vec![(0., 1.2), (release, 1.2), (release + 8. * PS, 0.)]),
    );
    for (out, gate) in [(p, n), (n, p)] {
        b.mos1(Mos1::new(MosType::Nmos, out, gate, GROUND, GROUND));
        b.mos1(Mos1::new(MosType::Pmos, out, gate, rail, rail));
        let loaded = out == if case.is_multiple_of(2) { p } else { n };
        b.nonlinear_capacitor(NonlinearCapacitor::new(
            out,
            GROUND,
            if loaded { 16e-15 } else { 6e-15 },
            2e-15,
        ));
    }
    let mut equalizer = Mos1::new(MosType::Nmos, p, clk, n, GROUND);
    equalizer.kp *= 8.;
    b.mos1(equalizer);
    b.resistor(rail, p, 1e6);
    if let Some((node, pulse)) = strike {
        pulse.stamp(&mut b, node);
    }
    Simulator::new(b.build().unwrap(), fixed(method, 2. * PS), vec![], true).unwrap()
}

#[test]
fn last_legal_twenty_ps_pulse_changes_the_leading_node() -> Result<()> {
    // The faster node overtakes the slower one only in the last legal step.
    let mut b = CircuitBuilder::new();
    let fast = b.node("fast");
    let slow = b.node("slow");
    b.capacitor(fast, GROUND, 1e-15);
    b.resistor(fast, GROUND, 5e3);
    b.capacitor(slow, GROUND, 7e-15);
    b.resistor(slow, GROUND, 100e-12 / 7e-15);
    let circuit = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let strobe = 1.5e-9_f64;
        let mut cfg = fixed(Method::BackwardEuler, PS);
        // Allow rounded 1 ps additions to drift just beyond the last legal
        // center so the adjoint still exercises its endpoint clamp.
        cfg.max_step = PS + (strobe.next_up() - strobe);
        cfg.osdi_workers = osdi_workers;
        let mut sim = Simulator::new(circuit.clone(), cfg, vec![], true)?;
        let width = 20. * PS;
        let tape = AdjointTape::record(&mut sim, strobe)?;
        let heat = tape.backward(&objective(&sim, fast, slow))?;
        let nodes = [slow, fast];
        let peaks = heat.top_node_peaks(&nodes, width, 2)?;
        assert_eq!(peaks[0].node, fast);
        assert_eq!(peaks[0].t_inj, strobe - width / 2.);
        assert_eq!(heat.top_node_peaks(&nodes, width + PS, 1)?[0].node, slow);
        let triangles = heat.top_candidates(&nodes, width, 1)?;
        assert_eq!(triangles[0].t_inj, strobe - width / 2.);
        Ok([peaks[0], peaks[1], triangles[0]]
            .map(|p| (p.node, p.t_inj.to_bits(), p.signed_lambda.to_bits())))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn nonlinear_charge_gradient_matches_finite_slew_pulses() {
    let mut worst: f64 = 0.;
    for method in [
        Method::BackwardEuler,
        Method::SpiceTrap,
        Method::Gear2,
        Method::Trapezoidal,
        Method::TrBdf2,
    ] {
        let stop = 180. * PS;
        let mut base = latch(3, method, None);
        let p = base.circuit.node("p").unwrap();
        let n = base.circuit.node("n").unwrap();
        let c = objective(&base, p, n);
        let heat = AdjointTape::record(&mut base, stop)
            .unwrap()
            .backward(&c)
            .unwrap();
        assert_eq!(heat.steps.len() as u64, base.stats.accepted);
        assert_eq!(heat.samples[heat.steps.last().unwrap().endpoint].time, stop);
        let m0 = base.voltage(p) - base.voltage(n);
        for node in [p, n] {
            for center in [42., 88., 150.].map(|v| v * PS) {
                let single_sample = matches!(
                    method,
                    Method::BackwardEuler | Method::SpiceTrap | Method::Gear2
                );
                let pulse = Pulse {
                    center,
                    width: if single_sample { 4. * PS } else { 12. * PS },
                    charge: 1e-18,
                };
                let mut pert = latch(3, method, Some((node, pulse)));
                pert.advance(stop).unwrap();
                let fd = (pert.voltage(p) - pert.voltage(n) - m0) / pulse.charge;
                let sensitivity = if single_sample {
                    let sample = heat
                        .samples
                        .iter()
                        .find(|s| (s.time - center).abs() < 1e-21)
                        .unwrap();
                    sample.lambda[node.0]
                } else {
                    heat.triangle_sensitivity(node, center, pulse.width)
                        .unwrap()
                };
                let err = (fd / sensitivity - 1.).abs();
                assert!(
                    err <= 1e-3,
                    "{method:?} {node:?} {center:e} adj={sensitivity:e} fd={fd:e} err={err:e}"
                );
                worst = worst.max(err);
            }
        }
        assert!(heat
            .top_candidates(&[base.circuit.node("vdd").unwrap()], 12. * PS, 1)
            .unwrap()
            .is_empty());
    }
    println!("Tier 1 maximum forward FD relative error {worst:.9e}");
}

#[test]
fn hidden_phase_equal_budget() {
    const WIDTH: f64 = 12. * PS;
    let stop = 160. * PS;
    let mut wins = 0;
    for case in 0..20 {
        let method = Method::BackwardEuler;
        let mut sim = latch(case, method, None);
        let p = sim.circuit.node("p").unwrap();
        let n = sim.circuit.node("n").unwrap();
        let c = objective(&sim, p, n);
        let heat = AdjointTape::record(&mut sim, stop)
            .unwrap()
            .backward(&c)
            .unwrap();
        let baseline = sim.voltage(p) - sim.voltage(n);
        // The decision threshold is fixed before either search sees a trial.
        let threshold = baseline - (0.6 + (case * 7 % 13) as f64 * 0.12) * 1e-3;
        let guided: Vec<_> = heat
            .top_candidates(&[p, n], WIDTH, 4)
            .unwrap()
            .into_iter()
            .map(|v| (v.node, v.t_inj, -v.signed_lambda.signum()))
            .collect();
        // Two nodes x two uniform bin centers. Both strategies get the polarity
        // of the differential objective and four nonlinear screening trials.
        let grid: Vec<_> = [(p, -1.), (n, 1.)]
            .into_iter()
            .flat_map(|(node, sign)| [0.25, 0.75].map(|phase| (node, phase * stop, sign)))
            .collect();
        let search = |targets: &[(Node, f64, f64)]| {
            let trial = |(node, center, sign), q: f64| {
                let pulse = Pulse {
                    center,
                    width: WIDTH,
                    charge: q * sign,
                };
                let mut s = latch(case, method, Some((node, pulse)));
                s.advance(stop).unwrap();
                s.voltage(p) - s.voltage(n)
            };
            let high = 0.5 * FC;
            let (best, m) = targets
                .iter()
                .map(|&target| (target, trial(target, high)))
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .unwrap();
            assert!(m < threshold, "case {case} failed to bracket");
            let (mut lo, mut hi) = (0., high);
            for _ in 0..10 {
                let mid = (lo + hi) * 0.5;
                if trial(best, mid) < threshold {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            hi
        };
        let adj = search(&guided);
        let uniform = search(&grid);
        println!(
            "case {case:02} guided {:.6} fC grid {:.6} fC",
            adj / FC,
            uniform / FC
        );
        wins += usize::from(adj <= uniform);
    }
    println!("Hidden-phase score {wins}/20");
    assert!(wins >= 18);
}

fn xezim(deck: &SpiceDeck, cfg: Config) -> Simulator {
    Simulator::new(unsafe { deck.build_circuit() }.unwrap(), cfg, vec![], true).unwrap()
}

fn outputs(s: &Simulator) -> (f64, f64) {
    (
        s.voltage(s.circuit.node("outp").unwrap()),
        s.voltage(s.circuit.node("outn").unwrap()),
    )
}

struct Oracle {
    body: String,
    ngspice: PathBuf,
    dir: PathBuf,
}

impl Oracle {
    fn load() -> Self {
        let root = osdi_dir::osdi_dir();
        let src = fs::read_to_string(root.join("oracle/kt5/kt5_comp_sensitivity.sp")).unwrap();
        let cards =
            fs::read_to_string(root.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod")).unwrap();
        let body = src
            .split_once(".control")
            .unwrap()
            .0
            .replace(".include ../models/ihp_sg13g2_lv_flat_tt.mod", &cards);
        let lib = root.join("osdi/psp103.osdi");
        let body = format!(
            "{body}
{{PULSE}}
.control
pre_osdi {}
set numdgt=16
tran 2p 1.6n
let settled_p = v(outp)[length(v(outp))-1]
let settled_n = v(outn)[length(v(outn))-1]
print settled_p settled_n
quit
.endc
.end
",
            lib.display()
        );
        let stamp = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir =
            std::env::temp_dir().join(format!("kt8-strongarm-{}-{stamp}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        Self {
            body,
            ngspice: root.join("local/bin/ngspice"),
            dir,
        }
    }

    fn deck(&self, node: &str, pulse: Pulse) -> String {
        // An I source from node to ground extracts charge for positive current.
        self.body.replace(
            "{PULSE}",
            &format!(
                "* KT-8a signed charge into {node} = {:.12} fC, pulse peak = {:.9} ps\nI_upset {node} 0 PWL(0 0 {:.17e} 0 {:.17e} {:.17e} {:.17e} 0)",
                pulse.charge / FC, pulse.center / PS,
                pulse.center - pulse.width * 0.5,
                pulse.center,
                -pulse.peak(),
                pulse.center + pulse.width * 0.5
            ),
        )
    }

    fn ng(&self, path: &Path) -> (f64, f64) {
        let run = Command::new(&self.ngspice)
            .args(["-b"])
            .arg(path)
            .current_dir(&self.dir)
            .output()
            .unwrap();
        let log = String::from_utf8_lossy(&run.stdout);
        let stderr = String::from_utf8_lossy(&run.stderr);
        assert!(
            run.status.success() && log.contains("ngspice-47"),
            "{log}\n{stderr}"
        );
        let measurement = |key: &str| {
            log.lines()
                .find_map(|l| {
                    let (k, v) = l.split_once('=')?;
                    (k.trim() == key)
                        .then(|| v.split_whitespace().next()?.parse::<f64>().ok())
                        .flatten()
                })
                .unwrap_or_else(|| panic!("missing {key}: {log}\n{stderr}"))
        };
        (measurement("settled_p"), measurement("settled_n"))
    }
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn strongarm_minimum_charge_dual_engine_witness() {
    let oracle = Oracle::load();
    let original = parse_spice_str(&oracle.body.replace("{PULSE}", ""), None).unwrap();
    assert_eq!(
        original.elements().iter().filter(|e| e.kind == 'n').count(),
        15
    );
    let strobe = 930. * PS;
    let cfg = fixed(Method::BackwardEuler, 2. * PS);
    let mut base = xezim(&original, cfg.clone());
    let mut names = BTreeMap::new();
    for e in original.elements() {
        for name in &e.nodes {
            if let Some(node) = base.circuit.node(name) {
                names.insert(node.0, name.as_str());
            }
        }
    }
    base.advance(200. * PS).unwrap();
    let c = objective(
        &base,
        base.circuit.node("outp").unwrap(),
        base.circuit.node("outn").unwrap(),
    );
    let heat = AdjointTape::record(&mut base, strobe)
        .unwrap()
        .backward(&c)
        .unwrap();
    let (p, n) = outputs(&base);
    let nodes: Vec<_> = names.keys().copied().map(Node).collect();
    let width = 20. * PS;
    let best = heat.top_candidates(&nodes, width, 1).unwrap()[0];
    let node = names[&best.node.0];
    let pulse = |charge| Pulse {
        center: best.t_inj,
        width,
        charge,
    };
    let margin = |charge| {
        let mut builder = unsafe { original.circuit_builder() }.unwrap();
        pulse(charge).stamp(&mut builder, best.node);
        let mut pert = Simulator::new(builder.build().unwrap(), cfg.clone(), vec![], true).unwrap();
        pert.advance(200. * PS).unwrap();
        pert.advance(strobe).unwrap();
        let (pp, pn) = outputs(&pert);
        pp - pn
    };
    let dq = 1e-18;
    let plus = margin(dq);
    let forward_fd = (plus - (p - n)) / dq;
    let central_fd = (plus - margin(-dq)) / (2. * dq);
    let relative_error = |fd: f64| (fd / best.signed_lambda - 1.).abs();
    println!(
        "PSP103 node={node} peak={:.9} ps adj={:.12e} V/C forward FD={forward_fd:.12e} err={:.9e} central FD={central_fd:.12e} err={:.9e}",
        best.t_inj / PS, best.signed_lambda, relative_error(forward_fd), relative_error(central_fd)
    );
    assert!(relative_error(forward_fd) < 1e-2);
    assert!(relative_error(central_fd) < 1e-4);

    // The shared bracket uses the conjunction of both nonlinear decisions.
    // Each evaluation runs the same deck on the two independent engines.
    let run = |q: f64, file: &str| {
        let path = oracle.dir.join(file);
        fs::write(
            &path,
            oracle.deck(node, pulse(-q * best.signed_lambda.signum())),
        )
        .unwrap();
        let d = parse_spice_file(&path).unwrap();
        let mut s = xezim(&d, d.transient_config().unwrap());
        s.advance(d.tran.unwrap().1).unwrap();
        (outputs(&s), oracle.ng(&path))
    };
    let clean = run(0., "clean.sp");
    let resolved = |(p, n): (f64, f64)| p > 1.1 && n < 0.1;
    assert!(resolved(clean.0) && resolved(clean.1), "{clean:?}");
    // Mid-supply logic thresholds at the deck's 1.6 ns readout.
    let flip =
        |((p, n), (a, b)): ((f64, f64), (f64, f64))| p < 0.6 && n > 0.6 && a < 0.6 && b > 0.6;
    let mut hi = ((p - n) / best.signed_lambda).abs().max(1e-18);
    let mut lo = 0.;
    while !flip(run(hi, "trial.sp")) {
        lo = hi;
        hi *= 2.;
        assert!(hi < 100. * FC, "no upset bracket");
    }
    for _ in 0..16 {
        let mid = (lo + hi) * 0.5;
        if flip(run(mid, "trial.sp")) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    let witness = run(1.05 * hi, "witness_strongarm_upset.sp");
    println!("Q_miss={:.12} Q_hit={:.12} Q_witness={:.12} fC; clean (Xezim, ngspice)={clean:?}; witness={witness:?}; deck={}",
        lo/FC,hi/FC,1.05*hi/FC,oracle.dir.join("witness_strongarm_upset.sp").display());
    for (outp, outn) in [witness.0, witness.1] {
        assert!(resolved((outn, outp)));
    }
    fs::remove_file(oracle.dir.join("trial.sp")).unwrap();
    fs::remove_file(oracle.dir.join("clean.sp")).unwrap();
}
