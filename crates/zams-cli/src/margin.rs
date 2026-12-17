//! First-order reliability analysis of a smooth transient decision margin.
pub(super) mod deck;
mod verify;

use self::deck::WitnessDeck;
use crate::{difference, number, output_path, parse_flags_with, simulator, Result, Scratch};
use std::{fs, path::Path};
use zams_osdi::ParamScope;
use zams_solve::{adjoint::AdjointTape, parse_spice_str, GROUND};

const HELP: &str =
    "Usage: zams margin --netlist FILE --vdiff P,N --strobe SEC --out-witness FILE [OPTIONS]
Find a local decision boundary for v(P)-v(N)-threshold with up to 15 HL-RF evaluations.
Each matching OSDI device has an independent additive Gaussian shift per axis.
  --axis NAME[:model]=SIGMA  Repeat for scalar real parameters in native units.
                         Default scope is instance. :model varies a private model card.
                         Example: --axis vth0:model=0.01 --axis u0:model=0.001
  --osdi FILE            Load a native model library alongside deck libraries
Without --axis, PSP103 devices use the two legacy instance shifts.
  --sigma-delvto VOLTS   Threshold-shift standard deviation (default 0.0002)
  --sigma-factuo VALUE   Mobility-factor standard deviation (default 0.001)
  --threshold VOLTS      Decision threshold (default 0)
  --workers N            Parallel gradient and Monte Carlo workers (default 1)
  --verify-ngspice       Cold-replay nominal, 0.95x, and 1.00x in ngspice-47
  --mc-2000              Also check predicted voltage sigma against 2,000 independent
                         ngspice-47 transients (fixed seed 0, normal-theory 95% CI)
  --osdi-dir DIR         Select ngspice toolchain bundle
WitnessDeck includes flattened model and device cards and uses the installed OSDI library.
Edit .param margin_scale=1 to replay scaled shifts. Zero margin is inconclusive.";

#[derive(Clone)]
struct AxisRequest {
    name: String,
    scope: ParamScope,
    sigma: f64,
    fixed_step: Option<f64>,
}

impl AxisRequest {
    fn parse(value: &str) -> Result<Self> {
        let (key, sigma) = value
            .split_once('=')
            .ok_or("--axis requires NAME[:model]=SIGMA")?;
        let key = key.to_ascii_lowercase();
        let (name, scope) = match key.strip_suffix(":model") {
            Some(name) => (name, ParamScope::Model),
            None => (key.as_str(), ParamScope::Instance),
        };
        if name.is_empty() || !name.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_') {
            return Err(format!(
                "invalid --axis parameter or scope {key:?}, expected NAME[:model]"
            )
            .into());
        }
        let sigma = number("--axis sigma", sigma)?;
        if sigma <= 0. {
            return Err("--axis sigma must be positive".into());
        }
        Ok(Self {
            name: name.into(),
            scope,
            sigma,
            fixed_step: None,
        })
    }
}

#[derive(Clone)]
pub(super) struct Mismatch {
    requests: Vec<AxisRequest>,
    psp_only: bool,
}

impl Mismatch {
    pub fn psp103(delvto: f64, factuo: f64) -> Self {
        let requests = [("delvto", delvto, 1e-6), ("factuo", factuo, 1e-5)]
            .into_iter()
            .filter(|(_, sigma, _)| *sigma > 0.)
            .map(|(name, sigma, step)| AxisRequest {
                name: name.into(),
                scope: ParamScope::Instance,
                sigma,
                fixed_step: Some(step),
            })
            .collect();
        Self {
            requests,
            psp_only: true,
        }
    }
}

#[derive(Clone)]
pub(super) struct Settings {
    pub p: String,
    pub n: String,
    pub strobe: f64,
    pub threshold: f64,
    pub mismatch: Mismatch,
    pub workers: usize,
}

fn norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum::<f64>().sqrt()
}

pub(super) struct DesignPoint {
    pub normal: Vec<f64>,
    pub z: Vec<f64>,
    nominal: f64,
    sigma: f64,
    iterations: usize,
}

pub(super) fn search(
    dim: usize,
    mut evaluate: impl FnMut(&[f64]) -> Result<(f64, Vec<f64>)>,
) -> Result<DesignPoint> {
    let mut z = vec![0.; dim];
    let mut nominal = 0.;
    let mut sigma = 0.;
    for iterations in 1..=15 {
        let (margin, grad) = evaluate(&z)?;
        let length = norm(&grad);
        if !(margin.is_finite() && length.is_finite() && length > 0.) {
            return Err("margin requires a finite readout and nonzero finite gradient".into());
        }
        if iterations == 1 {
            nominal = margin;
            sigma = length;
            if nominal == 0. {
                return Err("nominal decision is on the threshold".into());
            }
        }
        // Closest point to the origin on g(z) + grad . (u - z) = 0.
        let projected = z
            .iter()
            .zip(&grad)
            .map(|(z, g)| z * (g / length))
            .sum::<f64>()
            - margin / length;
        let next: Vec<_> = grad.iter().map(|g| (g / length) * projected).collect();
        let movement = z
            .iter()
            .zip(&next)
            .map(|(a, b)| (a - b).powi(2))
            .sum::<f64>()
            .sqrt();
        if iterations > 1 && margin.abs() <= 0.002 * nominal.abs() && movement <= 0.002 * norm(&z) {
            return Ok(DesignPoint {
                z,
                normal: grad,
                nominal,
                sigma,
                iterations,
            });
        }
        z = next;
    }
    Err("HL-RF did not converge in 15 evaluations".into())
}

impl Settings {
    pub(super) fn evaluate(
        &self,
        text: &str,
        template: &WitnessDeck,
        gradient: bool,
    ) -> Result<(f64, Vec<f64>)> {
        let deck = parse_spice_str(text, None)?;
        let mut sim = simulator(&deck, deck.transient_config()?, None)?;
        let node = |name: &str| {
            sim.circuit
                .probe_node(name)
                .ok_or_else(|| format!("unknown --vdiff node {name}"))
        };
        let nodes = (node(&self.p)?, node(&self.n)?);
        let mut grad = vec![];
        if gradient {
            let mut objective = vec![0.; sim.x.len()];
            for (n, weight) in [(nodes.0, 1.), (nodes.1, -1.)] {
                if n != GROUND {
                    objective[n.0] = weight;
                }
            }
            let tape = AdjointTape::record(&mut sim, self.strobe)?;
            let params: Vec<_> = template.axes.iter().map(|a| a.spec.clone()).collect();
            grad = tape.param_gradient_scoped(&objective, &params, self.workers)?;
            for (g, a) in grad.iter_mut().zip(&template.axes) {
                *g *= a.sigma;
            }
        } else {
            sim.advance(self.strobe)?;
        }
        Ok((difference(&sim, nodes)? - self.threshold, grad))
    }
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let mut axes = Vec::new();
    let Some(flags) = parse_flags_with(
        args,
        &[
            "--netlist",
            "--vdiff",
            "--strobe",
            "--out-witness",
            "--threshold",
            "--axis",
            "--osdi",
            "--sigma-delvto",
            "--sigma-factuo",
            "--workers",
            "--verify-ngspice",
            "--mc-2000",
            "--osdi-dir",
        ],
        |flag, value| {
            if flag == "--axis" {
                axes.push(value.to_owned());
                true
            } else {
                false
            }
        },
    )?
    else {
        println!("{HELP}");
        return Ok(());
    };
    let required = |key: &str| flags.get(key).ok_or_else(|| format!("missing {key}"));
    let scalar = |key: &str, default| flags.get(key).map_or(Ok(default), |s| number(key, s));
    let pair = required("--vdiff")?
        .split_once(',')
        .ok_or("--vdiff requires two node names")?;
    let normalize = |name: &str| -> Result<String> {
        let name = name.trim().to_ascii_lowercase();
        if name.is_empty()
            || !name
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || "_.$:#-%".contains(c))
        {
            return Err("invalid --vdiff node name".into());
        }
        Ok(if name == "gnd" { "0".into() } else { name })
    };
    let mismatch = if axes.is_empty() {
        let delvto = scalar("--sigma-delvto", 0.0002)?;
        let factuo = scalar("--sigma-factuo", 0.001)?;
        if delvto < 0. || factuo < 0. || delvto.max(factuo) == 0. {
            return Err("require at least one positive mismatch sigma (neither negative)".into());
        }
        Mismatch::psp103(delvto, factuo)
    } else {
        if flags.contains_key("--sigma-delvto") || flags.contains_key("--sigma-factuo") {
            return Err("use --axis or legacy --sigma switches separately".into());
        }
        let mut requests = Vec::new();
        for axis in axes {
            let req = AxisRequest::parse(&axis)?;
            if requests
                .iter()
                .any(|r: &AxisRequest| r.name == req.name && r.scope == req.scope)
            {
                return Err(format!("duplicate --axis {axis}").into());
            }
            requests.push(req);
        }
        Mismatch {
            requests,
            psp_only: false,
        }
    };
    let mut settings = Settings {
        p: normalize(pair.0)?,
        n: normalize(pair.1)?,
        strobe: number("--strobe", required("--strobe")?)?,
        threshold: scalar("--threshold", 0.)?,
        mismatch,
        workers: flags
            .get("--workers")
            .map_or(Ok(1), |s| crate::integer::<usize>(s))?,
    };
    if settings.p == settings.n || settings.strobe <= 0. || settings.workers == 0 {
        return Err("require distinct nodes, positive strobe and workers".into());
    }
    let path = Path::new(required("--netlist")?);
    let dest = output_path(Path::new(required("--out-witness")?))?;
    let deck = crate::deck::load_deck(path, &flags)?;
    if !deck.nports.is_empty() {
        return Err("margin cannot export Touchstone nports in a standalone witness".into());
    }
    if deck.inputs.contains(&dest) {
        return Err("witness would overwrite a simulation input".into());
    }
    if !deck.extra.is_empty() || !deck.rf.ports.is_empty() || !deck.rf.lines.is_empty() {
        return Err("cannot export additional device stamps in a standalone margin witness".into());
    }
    // Resolve on the original hierarchy before moving to flat witness names.
    for name in [&mut settings.p, &mut settings.n] {
        let canonical =
            crate::terminal(&deck, name)?.ok_or_else(|| format!("unknown --vdiff node {name}"))?;
        *name = crate::spice_spelling(canonical);
    }
    if settings.p == settings.n {
        return Err("--vdiff requires two distinct nodes".into());
    }
    let template = WitnessDeck::new(&deck, &settings)?;
    let point = search(template.axes.len(), |z| {
        settings.evaluate(&template.render(z, 1.), &template, true)
    })?;
    // Place the witness strictly on the failure side. Both sides of this
    // small bracket must actually change polarity before publishing it.
    let witness_z: Vec<_> = point.z.iter().map(|v| 1.025 * v).collect();
    let witness = template.render(&witness_z, 1.);
    let pass = template.render(&witness_z, 0.95);
    let nominal_sign = point.nominal.signum();
    let pass_margin = settings.evaluate(&pass, &template, false)?.0;
    let fail_margin = settings.evaluate(&witness, &template, false)?.0;
    verify::bracket(nominal_sign, pass_margin, fail_margin)?;
    println!("parameters={} hl_rf_iterations={} nominal_margin_v={:e} sigma_v={:e} beta_hl_rf={:e} beta_pass={:e} beta_fail={:e}", template.axes.len(), point.iterations, point.nominal, point.sigma, norm(&point.z), 0.95*norm(&witness_z), norm(&witness_z));
    println!("Zams 0.95x pass {pass_margin:e} V, 1.00x fail {fail_margin:e} V");
    let mc = flags.contains_key("--mc-2000");
    if mc || flags.contains_key("--verify-ngspice") {
        let binary = crate::ngspice47(flags.get("--osdi-dir").map(Path::new))?;
        verify::witnesses(
            &binary,
            nominal_sign,
            &template.render(&witness_z, 0.),
            &pass,
            &witness,
        )?;
        if mc {
            verify::monte_carlo(&binary, &template, point.sigma, settings.workers)?;
        }
    }
    let stage = Scratch::in_dir(dest.parent().ok_or("missing output directory")?)?;
    let artifact = stage.0.join("witness.sp");
    fs::write(&artifact, witness)?;
    fs::rename(artifact, dest)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scoped_axis_syntax_and_units() {
        let r = AxisRequest::parse("IS:MODEL=5e-18").unwrap();
        assert_eq!(
            (r.name.as_str(), r.scope, r.sigma),
            ("is", ParamScope::Model, 5e-18)
        );
        assert_eq!(
            AxisRequest::parse("W=1e-9").unwrap().scope,
            ParamScope::Instance
        );
        for bad in [
            "",
            "=1",
            ":model=1",
            "w:mod=1",
            "w::model=1",
            "w=0",
            "w=-1",
            "w=inf",
            "w=NaN",
            "w=1=2",
        ] {
            assert!(AxisRequest::parse(bad).is_err(), "{bad}");
        }
    }

    #[test]
    fn hl_rf_uses_the_nearest_point_on_the_tangent_and_nominal_sigma() {
        let p = search(2, |z| Ok((-10. + 3. * z[0] - 4. * z[1], vec![3., -4.]))).unwrap();
        assert_eq!(p.iterations, 2);
        assert_eq!((p.sigma, p.nominal), (5., -10.));
        assert_eq!(p.z, [1.2, -1.6]);
        assert_eq!(norm(&p.z), 2.);
    }

    #[test]
    fn hl_rf_rejects_degenerate_and_unconverged_design_points() {
        assert!(search(1, |_| Ok((1., vec![0.]))).is_err());
        assert!(search(1, |_| Ok((0., vec![1.]))).is_err());
        // z² + 1 has no real boundary.
        let mut calls = 0;
        assert!(search(1, |z| {
            calls += 1;
            let x = z[0] + 2.;
            Ok((x * x + 1., vec![2. * x]))
        })
        .is_err());
        assert_eq!(calls, 15);
        assert!(verify::bracket(-1., -0.1, 0.).is_err());
        assert!(verify::bracket(-1., -0.1, 0.1).is_ok());
    }

    #[cfg(unix)]
    #[test]
    fn shared_subcircuits_receive_distinct_shifts_in_osdi_insertion_order() {
        let source = "mismatch\n.model device psp103va\n.model other other_va\n\
            .subckt cell d vt=0\nNpair d 0 0 0 device delvto=vt\n.ends\n\
            Nother a 0 other\nXa a cell vt=3m\nXb b cell vt=-1m\n.tran 1p 20p\n.end";
        let mut d = parse_spice_str(source, None).unwrap();
        let bundle = crate::osdi_dir(None).unwrap();
        let scratch = Scratch::new().unwrap();
        let library =
            if std::env::var_os("ZAMS_OSDI_DIR").is_none() && !bundle.try_exists().unwrap() {
                let library = scratch.0.join("model.osdi");
                let source = Path::new(env!("CARGO_MANIFEST_DIR"))
                    .join("../zams-osdi/tests/osdi_mock/mock_mos4.c");
                assert!(std::process::Command::new("cc")
                    .args(["-shared", "-fPIC", "-O2", "-DPSP_MISMATCH_FIXTURE"])
                    .arg(source)
                    .args(["-lm", "-o"])
                    .arg(&library)
                    .status()
                    .unwrap()
                    .success());
                library
            } else {
                bundle.join("osdi/psp103.osdi")
            };
        d.libraries.push(library);
        let settings = Settings {
            p: "a".into(),
            n: "b".into(),
            strobe: 1e-11,
            threshold: 0.,
            mismatch: Mismatch::psp103(0.01, 0.02),
            workers: 1,
        };
        let w = WitnessDeck::new(&d, &settings).unwrap();
        assert_eq!(
            w.axes
                .iter()
                .map(|a| (a.spec.instance, a.spec.name.as_str()))
                .collect::<Vec<_>>(),
            [(1, "delvto"), (1, "factuo"), (2, "delvto"), (2, "factuo")]
        );
        let text = w.render(&[1., 2., -3., -4.], 0.5);
        let replay = parse_spice_str(&text, None).unwrap();
        for (e, expected) in replay.elements()[1..]
            .iter()
            .zip([[0.008, 1.02], [-0.016, 0.96]])
        {
            for (field, value) in e.args[1..].as_chunks::<2>().0.iter().zip(expected) {
                assert!((field[1].parse::<f64>().unwrap() - value).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn shortened_witness_preserves_original_sine_at_strobe() -> Result<()> {
        let settings = Settings {
            p: "out".into(),
            n: "0".into(),
            strobe: 250e-12,
            threshold: 0.,
            mismatch: Mismatch::psp103(0., 0.),
            workers: 1,
        };
        for args in ["0 1", "0 1 0 10p 2e8 30", "0 1 2G"] {
            let source = format!("sine witness\nV1 out 0 sin({args})\n.tran 10p 1n\n.end");
            let d = parse_spice_str(&source, None)?;
            let template = WitnessDeck::new(&d, &settings)?;
            let expected = settings.evaluate(&source, &template, false)?.0;
            let actual = settings
                .evaluate(&template.render(&[], 1.), &template, false)?
                .0;
            assert!(
                (actual - expected).abs() < 1e-12,
                "{args}: {actual} vs {expected}"
            );
        }
        Ok(())
    }

    #[test]
    fn witness_decodes_dotted_local_terminals_and_initial_conditions_once() -> Result<()> {
        let source = "dotted terminal
.subckt cell rail
R1 rail q.n 1k
C1 q.n 0 1p
.ic v(q.n)=.2
.ends
V1 rail 0 1
Xcmp rail cell
.tran 1p 1n
.end";
        let settings = Settings {
            p: "xcmp.q.n".into(),
            n: "0".into(),
            strobe: 250e-12,
            threshold: 0.,
            mismatch: Mismatch::psp103(0., 0.),
            workers: 1,
        };
        let deck = parse_spice_str(source, None)?;
        let template = WitnessDeck::new(&deck, &settings)?;
        let text = template.render(&[], 1.);
        assert!(
            text.contains("rail xcmp.q.n ") && text.contains(".ic v(xcmp.q.n)"),
            "{text}"
        );
        assert!(!text.contains("%2e"), "{text}");
        let original = settings.evaluate(source, &template, false)?.0;
        let replay = settings.evaluate(&text, &template, false)?.0;
        assert!((original - replay).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn witness_round_trips_model_capacitor_geometry() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("cap.scs");
        fs::write(
            &path,
            "simulator lang=spectre
drive (outp 0) vsource dc=1
simulator lang=spice
.model cmod C(cj=1)
C1 outp 0 cmod w=2u l=3u m=4
.tran 1p 20p",
        )?;
        let deck = crate::deck::load_deck(&path, &Default::default())?;
        let settings = Settings {
            p: "outp".into(),
            n: "0".into(),
            strobe: 10e-12,
            threshold: 0.,
            mismatch: Mismatch::psp103(0., 0.),
            workers: 1,
        };
        let text = WitnessDeck::new(&deck, &settings)?.render(&[], 1.);
        let replay = parse_spice_str(&text, None)?;
        assert_eq!(replay.elements()[1].args, deck.elements()[1].args);
        assert!(text.contains("cmod w=") && text.contains(" l="), "{text}");
        Ok(())
    }

    #[test]
    fn witness_preserves_switch_multiplicity_on_a_shared_model() -> Result<()> {
        let source = "shared switches
.model margin_model_0 sw(ron=8 roff=4k vt=0.5 vh=0.1)
.subckt cell p g
S1 p 0 g 0 margin_model_0
.ends
V1 rail 0 1
R1 rail p 8
R2 rail q 8
X1 p rail cell m=4
X2 q rail cell
.tran 1p 20p
.end";
        let settings = Settings {
            p: "p".into(),
            n: "q".into(),
            strobe: 10e-12,
            threshold: 0.,
            mismatch: Mismatch::psp103(0., 0.),
            workers: 1,
        };
        let deck = parse_spice_str(source, None)?;
        let template = WitnessDeck::new(&deck, &settings)?;
        let text = template.render(&[], 1.);
        let replay = parse_spice_str(&text, None)?;
        let switches: Vec<_> = replay.elements().iter().filter(|e| e.kind == 's').collect();
        assert_eq!(switches.len(), 2);
        for (i, e) in switches.iter().enumerate() {
            assert_eq!(e.multiplier, 1., "{text}");
            assert_eq!(e.args, [format!("margin_model_{}", i + 1)]);
            let original = &deck.elements()[3 + i];
            assert_eq!(
                replay.switch_model(e)?.numeric,
                deck.switch_model(original)?.numeric
            );
        }
        let expected = settings.evaluate(source, &template, false)?.0;
        let actual = settings.evaluate(&text, &template, false)?.0;
        assert_eq!(expected.to_bits(), actual.to_bits(), "{text}");
        Ok(())
    }

    #[test]
    fn witness_round_trips_bare_diode_multiplicity() -> Result<()> {
        let settings = Settings {
            p: "p".into(),
            n: "0".into(),
            strobe: 10e-12,
            threshold: 0.,
            mismatch: Mismatch::psp103(0., 0.),
            workers: 1,
        };
        for diode in ["D1 p 0 m=3", "D1 p 0 1e-13 .03 m=3"] {
            let source = format!("diode\nV1 rail 0 .6\nR1 rail p 1k\n{diode}\n.tran 1p 20p\n.end");
            let deck = parse_spice_str(&source, None)?;
            let template = WitnessDeck::new(&deck, &settings)?;
            let text = template.render(&[], 1.);
            let expected = settings.evaluate(&source, &template, false)?.0;
            let actual = settings.evaluate(&text, &template, false)?.0;
            assert_eq!(expected.to_bits(), actual.to_bits(), "{text}");
        }
        Ok(())
    }

    #[test]
    fn witness_round_trips_diode_instance_parameters() -> Result<()> {
        let source = "diode
.param a=2
.model junction D is=1e-13
V1 rail 0 .5
R1 rail p 1k
D1 p 0 junction area={a} pj=2u m=3 off
.tran 1p 20p
.end";
        let settings = Settings {
            p: "p".into(),
            n: "0".into(),
            strobe: 10e-12,
            threshold: 0.,
            mismatch: Mismatch::psp103(0., 0.),
            workers: 1,
        };
        let deck = parse_spice_str(source, None)?;
        let template = WitnessDeck::new(&deck, &settings)?;
        let text = template.render(&[], 1.);
        let replay = parse_spice_str(&text, None)?;
        assert!(text.contains(" m=3 off\n"), "{text}");
        assert_eq!(replay.elements()[2].args, deck.elements()[2].args);
        let expected = settings.evaluate(source, &template, false)?.0;
        let actual = settings.evaluate(&text, &template, false)?.0;
        assert!((expected - actual).abs() < 1e-12);
        Ok(())
    }
    #[test]
    fn witness_rejects_flattening_collisions_and_duplicate_diode_flags() -> Result<()> {
        let settings = Settings {
            p: "p".into(),
            n: "0".into(),
            strobe: 10e-12,
            threshold: 0.,
            mismatch: Mismatch::psp103(0., 0.),
            workers: 1,
        };
        for (body, diagnostic) in [
            (".model j d\nD1 p 0 j off=0 off", "duplicate diode parameter off"),
            (".model x.j d\n.subckt cell a\n.model j d\nD1 a 0 j\n.ends\nX p cell", "ambiguous flattened model x.j"),
            (".subckt cell a\nR1 a b 1k\n.ends\nX p cell\nR2 x.b 0 1k", "ambiguous flattened terminals"),
            (".subckt cell a\nR1 a 0 1k\n.ends\n.subckt outer a\nX2 a cell\n.ends\nX1 p outer\nX1.X2 p cell", "ambiguous flattened device x1.x2.r1"),
        ] {
            let deck = parse_spice_str(&format!("collision\n{body}\n.tran 1p 20p\n.end"), None)?;
            let error = WitnessDeck::new(&deck, &settings).err().expect("unsafe witness").to_string();
            assert!(error.contains(diagnostic), "{error}");
        }
        Ok(())
    }
}
