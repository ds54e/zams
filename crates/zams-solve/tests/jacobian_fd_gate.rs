//! Unlimited directional derivatives of the assembled DAE at accepted states.
//! Run with --nocapture for the per-circuit verdict ledger. BSIM3 uses the
//! Berkeley 3.3.0 adapter built by tools/osdi-bsim3/build.sh in ZAMS_OSDI_DIR.
//! Set ZAMS_REQUIRE_PDK_BUNDLES=1 to require both live BSIM3 cases. All
//! other circuits, including BSIM4, run without an external model.
//!
//! Each probe is one output row of Jv or (dQ/dx)v. Normalize by the row
//! 1-norm (an upper bound for unit directions), or the measured slope if
//! larger. This keeps KVL, KCL, charge and flux in their own units. A tiny
//! charge derivative cannot pass merely because it is expressed in farads.

#[path = "support/osdi_dir.rs"]
mod osdi_dir;

use zams_solve::{
    linear::Matrix, parse_spice_str, Circuit, Config, DeviceEval, EvalFlags, EvalPoint, LocalStamp,
    Method, Node, Result, SimSnapshot, Simulator, TabulatedPassive, GROUND,
};

const H: [f64; 6] = [1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Verdict {
    Floor,
    Quadratic,
    Unknown,
    Nonsmooth,
    Plateau,
    Unresolved,
}

fn classify(errors: [f64; 6], crossed: usize) -> Verdict {
    assert!(errors.iter().all(|e| e.is_finite() && *e >= 0.));
    // Only the leading brackets can cross a piecewise boundary. Keep
    // checking the entire smooth suffix, in particular any plateau there.
    let smooth = &errors[crossed..];
    // A plateau spans at least two decades within a 10% band.
    if smooth.windows(3).any(|w| {
        let low = w.iter().copied().fold(f64::INFINITY, f64::min);
        low > 1e-5 && w.iter().all(|e| *e <= 1.1 * low)
    }) {
        return Verdict::Plateau;
    }
    if smooth.iter().any(|e| *e <= 1e-10) {
        return Verdict::Floor;
    }
    if smooth.windows(3).any(|w| {
        w[2] <= 1e-6
            && w.windows(2)
                .all(|p| (1.8..=2.2).contains(&(p[0] / p[1]).log10()))
    }) {
        return Verdict::Quadratic;
    }
    match smooth.len() {
        0 => Verdict::Nonsmooth,
        1 | 2 => Verdict::Unknown,
        _ => Verdict::Unresolved,
    }
}

#[test]
fn classification_requires_evidence() {
    use Verdict::*;
    assert_eq!(classify([1e-10; 6], 0), Floor);
    assert_eq!(classify([1e-3, 1e-5, 1e-7, 2e-8, 3e-8, 4e-8], 0), Quadratic);
    assert_eq!(
        classify([1e-3, 1e-5, 1e-6, 1e-8, 2e-8, 3e-8], 0),
        Unresolved
    );
    // Recorded dQd/dVb at 20 ns on the pinned BSIM3 CAPMOD=3 adapter.
    // Keep this positive control even on hosts without the external model.
    let errors = [1.60688, 1.60817, 1.60819, 1.60819, 1.60817, 1.60833].map(|x| x * 1e-5);
    assert_eq!(classify(errors, 0), Plateau);
    assert_eq!(classify([1e-3; 6], 3), Plateau);
    assert_eq!(classify([1e-3; 6], 4), Unknown);
    assert_eq!(classify([1e-3; 6], 6), Nonsmooth);
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Case {
    RlcK,
    Diode,
    Bjt,
    Mos1,
    Bsim3,
    Bsim3Ctm,
    Bsim4,
    Jfet,
    Controlled,
}

// The solver's behavioral source interface. B1 draws 1m*(|V| + V^3) A.
// The derivative at zero selects the right branch. The tabulated capacitor
// below has its only interior knot at the very same voltage.
struct Behavioral([Node; 2]);

impl DeviceEval for Behavioral {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn behavioral_source(&self) -> Option<&str> {
        Some("b1")
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let v = p.x[0] - p.x[1];
        let i = 1e-3 * (v.abs() + v * v * v);
        let sign = if v < 0. { -1. } else { 1. };
        let g = 1e-3 * (sign + 3. * v * v);
        s.f.copy_from_slice(&[i, -i]);
        s.jf.copy_from_slice(&[g, -g, -g, g]);
        EvalFlags::default()
    }
}

impl Case {
    fn circuit(self) -> Result<Circuit> {
        let cards = match self {
            Self::RlcK => {
                "Vin in 0 PWL(0 .15 10n .7 20n -.4 30n .2)
                R1 in p 80
                C1 p 0 40p
                R2 s 0 120
                C2 s 0 25p"
            }
            Self::Diode => {
                "Vin in 0 PWL(0 -.8 10n -.2 20n .72 30n .95)
                R1 in a 120
                D1 a 0 junc
                .model junc d(is=10f n=1 cjo=2p vj=.8 m=.4 fc=.5 tt=1n)"
            }
            Self::Bjt => {
                "Vdd dd 0 1.5
                Rc dd c 2k
                Vb b 0 PWL(0 -.1 10n .62 20n .75 30n .64)
                Q1 c b 0 dut
                .model dut npn(is=1f bf=90 br=3 vaf=40 cje=1p cjc=.5p tf=.5n tr=2n)"
            }
            Self::Jfet => {
                "Vdd dd 0 PWL(0 1.5 20n 1.5 30n .2)
                Rd dd d 500
                Vg g 0 PWL(0 -2.6 10n -1.4 20n -.7 30n -.3)
                Vs s 0 .05
                J1 d g s nj
                .model nj njf(vto=-2 beta=200u lambda=.03 cgd=3p cgs=5p)"
            }
            Self::Mos1 | Self::Bsim3 | Self::Bsim3Ctm | Self::Bsim4 => {
                "Vdd dd 0 PWL(0 1.5 20n 1.5 30n .2)
                Rd dd d 200
                Vg g 0 PWL(0 -.2 10n .5 20n 1.12 30n 1.45)
                Vs s 0 .05
                Vb b 0 PWL(0 -.15 30n -.3)
                M1 d g s b nch w=10u l=1u ad=3p as=3p"
            }
            Self::Controlled => {
                "Vin in 0 PWL(0 0 10n .3 20n -.45 30n .75)
                R1 in 0 1k
                G1 out 0 in 0 .002
                E1 e 0 in 0 1.5
                F1 out 0 Vin .5
                H1 h 0 Vin 200
                R2 out e 1k
                R3 out h 2k
                C1 out 0 2p"
            }
        };
        let model = match self {
            Self::Mos1 => ".model nch nmos level=1 vto=.5 gamma=.4 phi=.6 kp=150u lambda=.03 tox=8n cgso=2e-10 cgdo=2e-10 cj=1m",
            Self::Bsim3 => ".model nch nmos level=49 capmod=2 version=3.3.0 vth0=.5 tox=8n u0=450",
            Self::Bsim3Ctm => ".model nch nmos level=49 capmod=3 version=3.3.0 vth0=.5 tox=8n u0=450",
            Self::Bsim4 => ".model nch nmos level=54 vth0=.5 k1=.53 k2=-.0186",
            _ => "",
        };
        let input = format!(
            "* {self:?}\n.options gmin=0.0 reltol=1e-8 vntol=1e-10 abstol=1e-15\n{cards}\n{model}\n.end"
        );
        let mut deck = parse_spice_str(&input, None)?;
        assert_eq!(
            deck.options["gmin"].parse::<f64>().unwrap().to_bits(),
            0.0_f64.to_bits()
        );
        assert!(!deck.options.contains_key("rshunt") && !deck.options.contains_key("cshunt"));
        let mut b = if matches!(self, Self::Bsim3 | Self::Bsim3Ctm) {
            let path = osdi_dir::osdi_dir().join("osdi/bsim3v3.osdi");
            deck.libraries.push(path.clone());
            // SAFETY: only load the adapter identified in tools/osdi-bsim3/PIN.json.
            let sha = "14fb7bfd78f9b7796d0a7c0d9e5d9be2eb1aabb31a4dda3bb64ff843eff9bbc8";
            let receipts = [(path, sha.into())].into();
            unsafe { deck.circuit_builder_with_sha256(Some(&receipts))? }
        } else {
            deck.builtin_builder()?
        };
        b.set_osdi_bypass(false);
        if self == Self::RlcK {
            let (p, s) = (b.node("p"), b.node("s"));
            let (l1, l2) = (500e-9, 800e-9);
            let a = b.named_inductor("l1", p, GROUND, l1)?;
            let z = b.named_inductor("l2", s, GROUND, l2)?;
            b.mutual_inductance("k12", (a, z), (l1, l2), 0.65);
        }
        if self == Self::Controlled {
            let pair = [b.node("in"), GROUND];
            b.device(Box::new(Behavioral(pair)));
            b.device(Box::new(TabulatedPassive::capacitor(
                pair,
                300.,
                &[-1., 0., 1.],
                &[300.],
                &[-1e-12, 0., 3e-12],
            )?));
        }
        b.build()
    }
}

// Check the actual terminal biases and storage at each accepted state.
// Margins are much wider than the largest probe, except at the deliberate knots.
fn coverage(case: Case, point: usize, sim: &Simulator, jf: &Matrix, jq: &Matrix) {
    let node = |name| sim.circuit.node(name).unwrap().0;
    let v = |name| sim.x[node(name)];
    let cap = |name| jq.get(node(name), node(name));
    match case {
        Case::RlcK => {
            let [a, b] = ["l1", "l2"].map(|name| sim.circuit.branch(name).unwrap().0);
            assert!(jq.get(a, b) < 0. && jq.get(b, a) < 0. && cap("p") > 0.);
        }
        Case::Diode => {
            assert!(if point < 2 {
                v("a") < -0.1
            } else {
                v("a") > 0.55
            });
            assert!(cap("a") > 1e-12);
        }
        Case::Bjt => {
            let (be, bc) = (v("b"), v("b") - v("c"));
            match point {
                0 => assert!(be < 0. && bc < 0.),    // cutoff
                2 => assert!(be > 0.65 && bc > 0.5), // saturation
                _ => assert!(be > 0.55 && bc < 0.),  // forward active
            }
            // Saturation adds diffusion storage well above CJE + CJC.
            assert!(cap("b") > if point == 2 { 10e-12 } else { 0. });
        }
        Case::Mos1 | Case::Bsim3 | Case::Bsim3Ctm | Case::Bsim4 => {
            let gs = v("g") - v("s");
            let ds = v("d") - v("s");
            let gm = jf.get(node("d"), node("g"));
            assert!(v("b") - v("s") < -0.1 && cap("g") > 0.);
            match point {
                0 => assert!(gs < 0. && gm.abs() < 1e-8), // cutoff
                1 => {
                    assert!(gs > 0. && gs < 0.5);
                    // The BSIM cards still conduct in weak inversion.
                    if case != Case::Mos1 {
                        assert!(gm > 0. && gm < 1e-4);
                    }
                }
                2 => {
                    assert!(gs > 1. && ds > gs && gm > 1e-4); // saturation
                    assert!(jf.get(node("d"), node("b")) > 0.);
                }
                _ => assert!(gs > 1. && ds > 0. && ds < 0.2 && gm > 0.), // triode
            }
        }
        Case::Jfet => {
            assert!(cap("g") > 0.);
            let gs = v("g") - v("s");
            assert!(if point == 0 { gs < -2. } else { gs > -2. });
        }
        Case::Controlled => {
            let branch = |name| sim.circuit.branch(name).unwrap().0;
            assert_ne!(jf.get(node("out"), node("in")), 0.);
            assert_ne!(jf.get(branch("e1"), node("in")), 0.);
            assert_ne!(jf.get(node("out"), branch("vin")), 0.);
            assert_ne!(jf.get(branch("h1"), branch("vin")), 0.);
        }
    }
}

// Known upstream finding in ngspice-47 b3ld.c, CAPMOD=3, T0 < 0.
// VdseffCV = VdsatCV*T4, but the body derivative uses (1-T5) in
// place of (T4-T5). Changing just that factor in a private diagnostic
// build isolated these signed errors in the D/G/S/B rows, per volt of
// bulk-to-source drive. The actual tests always use the unmodified pin.
// Retain FAIL verdicts. Only this measured discrepancy at h=1e-5 is
// expected, including its sign and projection onto the mixed direction.
fn known_ctm_delta(c: &Circuit, point: usize, row: usize, v: &[f64]) -> Option<f64> {
    let offsets = match point {
        1 => [-2.020978e-23, 1.471874e-23, -5.179953e-24, 1.067099e-23],
        2 => [-6.241176e-19, 4.590992e-19, -1.605742e-19, 3.255926e-19],
        _ => return None,
    };
    let pins = ["d", "g", "s", "b"].map(|name| c.node(name).unwrap().0);
    let delta = v[pins[3]] - v[pins[2]];
    let i = pins.iter().position(|&pin| pin == row)?;
    (delta != 0.).then_some(offsets[i] * delta)
}

fn directions(n: usize) -> impl Iterator<Item = Vec<f64>> {
    (0..n + 2).map(move |d| {
        let mut v: Vec<_> = (0..n)
            .map(|i| match d {
                _ if d < n => f64::from(i == d),
                _ if d == n => {
                    if i % 2 == 0 {
                        1.
                    } else {
                        -1.
                    }
                }
                _ => (i + 1) as f64,
            })
            .collect();
        let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        for x in &mut v {
            *x /= norm;
        }
        v
    })
}

#[derive(Debug, PartialEq, Eq)]
struct Probe {
    product: u64,
    fd: [u64; 6],
    verdict: Verdict,
}

#[derive(Default)]
struct Replay {
    states: Vec<Vec<u64>>,
    probes: [Vec<Probe>; 2],
}

fn probe(
    sim: &mut Simulator,
    case: Case,
    point: usize,
    saved: &SimSnapshot,
    replay: &mut Replay,
) -> Result<()> {
    sim.restore(saved)?;
    let t = sim.time;
    let x = sim.x.clone();
    let dc = point == 0;
    let kink = (case == Case::Controlled).then(|| sim.circuit.node("in").unwrap().0);
    // The bias and F/Q APIs use EvalMode::SAMPLE (ENABLE_LIM=0).
    // No continuation terms, integration weights or history currents enter here.
    let (jf, jq) = if dc {
        sim.circuit.jacobians(t, &x)?
    } else {
        sim.circuit.transient_jacobians(t, &x)?
    };
    let n = x.len();
    coverage(case, point, sim, &jf, &jq);
    for (direction, v) in directions(n).enumerate() {
        assert!((v.iter().map(|x| x * x).sum::<f64>() - 1.).abs() < 1e-14);
        let products = [jf.product(&v), jq.product(&v)];
        let mut slopes = [vec![[0.; 6]; n], vec![[0.; 6]; n]];
        let mut sample = |delta: f64| -> Result<_> {
            let y: Vec<_> = x.iter().zip(&v).map(|(a, b)| a + delta * b).collect();
            sim.restore(saved)?;
            let f = if dc {
                sim.circuit.dc_residual(t, &y)?
            } else {
                sim.circuit.flow(t, &y)?
            };
            sim.restore(saved)?;
            Ok([f, sim.circuit.charges_at(t, &y)?])
        };
        for (k, h) in H.into_iter().enumerate() {
            let hi = sample(h)?;
            let lo = sample(-h)?;
            for law in 0..2 {
                for row in 0..n {
                    slopes[law][row][k] = (hi[law][row] - lo[law][row]) / (2. * h);
                }
            }
        }
        for (law, matrix) in [&jf, &jq].into_iter().enumerate() {
            for row in 0..n {
                let exact = products[law][row];
                let fd = slopes[law][row];
                let scale = matrix.row(row).iter().map(|(_, a)| a.abs()).sum::<f64>();
                assert!(scale.is_finite() && exact.is_finite() && fd.iter().all(|x| x.is_finite()));
                let errors = fd.map(|a| {
                    if a == exact {
                        0.
                    } else {
                        (a - exact).abs() / scale.max(a.abs())
                    }
                });
                let crossed = if kink == Some(row) {
                    H.iter()
                        .filter(|&&h| x[row].abs() < h * v[row].abs())
                        .count()
                } else {
                    0
                };
                let verdict = classify(errors, crossed);
                if matches!(verdict, Verdict::Plateau | Verdict::Unresolved) {
                    let known = case == Case::Bsim3Ctm
                        && law == 1
                        && known_ctm_delta(&sim.circuit, point, row, &v)
                            .is_some_and(|delta| (exact - fd[2] - delta).abs() < 2e-24);
                    assert!(
                        known,
                        "FAIL {case:?} t={t:e} dir={direction} {} row={row} {verdict:?} \
                         product={exact:e} fd={fd:?} errors={errors:?}",
                        ["F", "Q"][law]
                    );
                }
                replay.probes[law].push(Probe {
                    product: exact.to_bits(),
                    fd: fd.map(f64::to_bits),
                    verdict,
                });
            }
        }
    }
    sim.restore(saved)
}

fn run(case: Case, osdi_workers: usize) -> Result<Replay> {
    let config = Config {
        method: Method::BackwardEuler,
        osdi_workers,
        initial_step: 2.5e-10,
        max_step: 2.5e-10,
        adaptive: false,
        ..Config::default()
    };
    // dc=true solves the initial operating point. Finish the trajectory
    // before any probes so that they cannot influence the next step.
    let mut sim = Simulator::new(case.circuit()?, config, vec![], true)?;
    let mut replay = Replay::default();
    let mut marks = vec![sim.snapshot()?];
    replay.record(&sim);
    for end in [10e-9, 20e-9, 30e-9] {
        while sim.time < end {
            let (step, _) = sim.step(end)?;
            sim.recycle_step(step);
            replay.record(&sim);
        }
        assert_eq!(sim.time.to_bits(), end.to_bits());
        marks.push(sim.snapshot()?);
    }
    for (point, saved) in marks.iter().enumerate() {
        probe(&mut sim, case, point, saved, &mut replay)?;
    }
    let n = sim.x.len();
    for probes in &replay.probes {
        assert_eq!(probes.len(), 4 * (n + 2) * n);
    }
    Ok(replay)
}

impl Replay {
    fn record(&mut self, sim: &Simulator) {
        let mut state = vec![sim.time.to_bits()];
        state.extend(
            sim.x
                .iter()
                .chain(sim.accepted_charge())
                .map(|x| x.to_bits()),
        );
        self.states.push(state);
    }
}

fn compare(case: Case, one: Replay, four: Replay) {
    assert_eq!(one.states.len(), four.states.len(), "{case:?} step count");
    for (i, (a, b)) in one.states.iter().zip(&four.states).enumerate() {
        assert_eq!(a, b, "{case:?} accepted state {i}");
    }
    for (law, (a, b)) in one.probes.iter().zip(&four.probes).enumerate() {
        let name = ["F", "Q"][law];
        let mut counts = [0; 6];
        assert_eq!(a.len(), b.len());
        for (i, (p, q)) in a.iter().zip(b).enumerate() {
            assert_eq!(p, q, "{case:?} {name} probe {i}");
            counts[p.verdict as usize] += 1;
        }
        let [floor, quadratic, unknown, nonsmooth, plateau, unresolved] = counts;
        eprintln!(
            "{case:?} {name} PASS floor={floor} quadratic={quadratic} \
             UNKNOWN={unknown} NONSMOOTH={nonsmooth} FAIL plateau={plateau} unresolved={unresolved}"
        );
        // Only the input axis and the two dense directions straddle the
        // behavioral absolute value and the table knot at the DC point.
        assert_eq!(unknown, 0);
        assert_eq!(nonsmooth, if case == Case::Controlled { 3 } else { 0 });
        if case == Case::Bsim3Ctm && law == 1 {
            assert_eq!(
                (plateau, unresolved),
                (4, 15),
                "pinned BSIM3 CAPMOD=3 finding changed"
            );
        } else {
            assert_eq!((plateau, unresolved), (0, 0));
        }
    }
}

#[test]
fn harvested_directional_derivatives() -> Result<()> {
    use Case::*;
    let mut cases = vec![RlcK, Diode, Bjt, Mos1, Bsim4, Jfet, Controlled];
    // BSIM3 has no built-in provider. Never substitute a mock or BSIM4.
    let lib = osdi_dir::osdi_dir().join("osdi/bsim3v3.osdi");
    if lib.try_exists().unwrap() {
        cases.extend([Bsim3, Bsim3Ctm]);
    } else {
        assert_ne!(
            std::env::var("ZAMS_REQUIRE_PDK_BUNDLES").as_deref(),
            Ok("1"),
            "required BSIM3 adapter missing at {}",
            lib.display()
        );
        eprintln!("BSIM3 unavailable at {} (set ZAMS_OSDI_DIR)", lib.display());
    }

    // Small matrices may use serial kernels even with four solver workers.
    // Replay independent circuits concurrently too, in fixed output order.
    for batch in cases.chunks(4) {
        let serial = batch
            .iter()
            .map(|&case| run(case, 1))
            .collect::<Result<Vec<_>>>()?;
        std::thread::scope(|scope| -> Result<()> {
            let jobs: Vec<_> = batch
                .iter()
                .map(|&case| scope.spawn(move || run(case, 4)))
                .collect();
            for ((&case, one), job) in batch.iter().zip(serial).zip(jobs) {
                compare(case, one, job.join().unwrap()?);
            }
            Ok(())
        })?;
    }
    Ok(())
}
