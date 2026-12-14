//! Worst-decision sizing of the archived four-conversion SAR.
mod noise;
mod verify;

use crate::{
    expr::scalar,
    inline_cards,
    margin::{deck::WitnessDeck, search, Mismatch, Settings},
    ngspice47, osdi_dir, output_path, parse_flags, Result, Scratch,
};
use std::{collections::BTreeSet, fs, ops::Range, path::Path, thread};
use zams_solve::{
    api::AmsError,
    dbeta::{ascend, Evaluation, MosSizing, Surface},
    SpiceDeck,
};

const HELP: &str = "Usage: zams dbeta | synthesize [OPTIONS]
Size the four-conversion 61-MOS SAR for worst signed FORM beta >= 4.
Scale MOS widths, diffusion geometry and capacitances together. Evaluate
independent DELVTO/FACTUO mismatch and guard input-referred thermal noise.
  --netlist FILE     61-MOS SAR deck (defaults to the example in the OSDI bundle)
  --out-netlist FILE Save the frozen, runnable nominal design
  --max-steps N      SQP trial budget, including rejected trials (default 50, max 50)
  --workers N        Parallel gradient and ngspice workers (default up to 16)
  --mc-2000          Blind-check all four decisions on 2,000 fresh ngspice-47 dies
  --mc-seed N        Reproduce a holdout run (default: generated after sizing)
  --osdi-dir DIR     PSP103 model and ngspice-47 toolchain bundle
  -h, --help         Show this help";

// The later, higher common-mode conversions regenerate faster. Observe the
// continuous differential before rail clipping. The oracle also reads the
// actual buffered decisions at the end of each evaluation phase.
const STROBES: [f64; 4] = [17.42e-9, 37.42e-9, 57.20e-9, 77.20e-9];
const SIGNS: [f64; 4] = [1., -1., 1., -1.];
const STOP: f64 = 80e-9;
const LSB: f64 = 1.2 / 1024.;
const GOAL: f64 = 4.;
const BOUNDS: [[f64; 2]; 1] = [[1., 18.]];
const DIMS: usize = 122;
const SIGMA_DELVTO: f64 = 0.0002;
const SIGMA_FACTUO: f64 = 0.001;

// Preserve die/mode order regardless of worker count, and let each worker
// reuse its own native simulator or ngspice scratch directory.
fn parallel<T: Send>(
    count: usize,
    workers: usize,
    batch: impl Fn(Range<usize>) -> Result<Vec<T>> + Sync,
) -> Result<Vec<T>> {
    let chunk = count.div_ceil(workers);
    thread::scope(|scope| {
        let mut jobs = Vec::new();
        for start in (0..count).step_by(chunk) {
            let range = start..(start + chunk).min(count);
            let batch = &batch;
            jobs.push(scope.spawn(move || batch(range).map_err(|e| e.to_string())));
        }
        let mut values = Vec::with_capacity(count);
        for job in jobs {
            values.extend(job.join().map_err(|_| "sizing worker panicked")??);
        }
        Ok(values)
    })
}

struct Bench {
    deck: SpiceDeck,
    devices: Vec<(String, MosSizing)>,
    settings: Settings,
}

impl Bench {
    fn load(path: &Path, workers: usize) -> Result<Self> {
        let deck = crate::front::parse_spice_file(path)?;
        let mut devices = Vec::new();
        for e in deck
            .elements()
            .iter()
            .filter(|e| matches!(e.kind, 'm' | 'n'))
        {
            let model = deck
                .models
                .get(&e.args[0])
                .ok_or_else(|| format!("missing MOS model {} for {}", e.args[0], e.name))?;
            if !model.model_type.starts_with("psp103") {
                return Err(format!("expected PSP103 instance at {}", e.name).into());
            }
            let params = e.args[1..].as_chunks::<2>().0;
            let field = |name: &str| -> Result<f64> {
                scalar(
                    &params
                        .iter()
                        .find(|[k, _]| k == name)
                        .ok_or_else(|| format!("missing {name} on {}", e.name))?[1],
                )
            };
            if field("nf")? != 1. {
                return Err(format!("sizing requires a single finger on {}", e.name).into());
            }
            let width = field("w")?;
            let geometry = MosSizing {
                width,
                length: field("l")?,
                fingers: 1,
                diffusion_depth: field("ad")? / width,
            };
            for (key, value, ..) in geometry.parameters()? {
                if (field(key)? - value).abs() > value * 1e-9 {
                    return Err(format!("{} does not have rectangular diffusion", e.name).into());
                }
            }
            devices.push((e.name.clone(), geometry));
        }
        if devices.len() != 61 {
            return Err(format!("expected 61 PSP103 instances, found {}", devices.len()).into());
        }
        Ok(Self {
            deck,
            devices,
            settings: Settings {
                p: "xafe.xcomp.qp".into(),
                n: "xafe.xcomp.qn".into(),
                strobe: STOP,
                threshold: 0.,
                mismatch: Mismatch::psp103(SIGMA_DELVTO, SIGMA_FACTUO),
                workers,
            },
        })
    }

    fn sized(&self, scale: f64) -> Result<WitnessDeck> {
        let mut deck = self.deck.clone();
        for (name, original) in &self.devices {
            deck.set_mos_sizing(
                name,
                MosSizing {
                    width: original.width * scale,
                    ..*original
                },
            )?;
        }
        // Every MOS area increases by scale at fixed length/multiplicity.
        // The same standardized die must use the resized Pelgrom sigmas.
        let settings = Settings {
            mismatch: Mismatch::psp103(SIGMA_DELVTO / scale.sqrt(), SIGMA_FACTUO / scale.sqrt()),
            ..self.settings.clone()
        };
        WitnessDeck::scaled(&deck, &settings, scale)
    }

    fn surface(
        &self,
        mode: usize,
        workers: usize,
        decks: [&WitnessDeck; 3],
        h: f64,
    ) -> Result<Surface> {
        let [template, plus, minus] = decks;
        let at = STROBES[mode];
        let sign = SIGNS[mode];
        let settings = Settings {
            strobe: at,
            workers,
            ..self.settings.clone()
        };
        let margin = |deck: &WitnessDeck, z: &[f64], gradient| -> Result<(f64, Vec<f64>)> {
            let (m, mut g) = settings.evaluate(&deck.render(z, 1.), deck, gradient)?;
            for v in &mut g {
                *v *= sign;
            }
            Ok((m * sign, g))
        };
        let point = search(template.axes.len(), |z| margin(template, z, true))?;
        // Envelope derivative at fixed standardized failure point. The
        // physical partial includes both geometry and sigma's area law.
        let dm = (margin(plus, &point.z, false)?.0 - margin(minus, &point.z, false)?.0) / (2. * h);
        Ok(Surface::envelope(&point.z, &point.normal, &[dm])?)
    }

    fn evaluate(&self, scale: f64) -> Result<Evaluation> {
        let sigma = noise::input_sigma(&self.sized(scale)?, self.settings.workers)?;
        self.form(scale, sigma)
    }

    fn form(&self, scale: f64, sigma_n: f64) -> Result<Evaluation> {
        let template = self.sized(scale)?;
        let h = scale * 0.002;
        let plus = self.sized(scale + h)?;
        let minus = self.sized(scale - h)?;
        let modes = STROBES.len();
        let lanes = self.settings.workers.min(modes);
        let surfaces = parallel(modes, lanes, |indices| {
            indices
                .map(|i| {
                    self.surface(
                        i,
                        self.settings.workers / lanes,
                        [&template, &plus, &minus],
                        h,
                    )
                    .map_err(|e| format!("decision {i} at width scale {scale}: {e}").into())
                })
                .collect()
        })?;
        let modes: Vec<_> = surfaces.iter().map(Surface::beta).collect();
        eprintln!("width_scale={scale:.6} decision_beta={modes:?} sigma_n_v={sigma_n:e}");
        Ok(Evaluation { surfaces, sigma_n })
    }
}

fn protocol_error(err: Box<dyn std::error::Error>) -> AmsError {
    AmsError::ProtocolViolation(err.to_string())
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    let Some(flags) = parse_flags(
        args,
        &[
            "--netlist",
            "--out-netlist",
            "--max-steps",
            "--workers",
            "--mc-2000",
            "--mc-seed",
            "--osdi-dir",
        ],
    )?
    else {
        println!("{HELP}");
        return Ok(());
    };
    let workers = flags
        .get("--workers")
        .map(|s| crate::integer::<usize>(s))
        .transpose()?
        .unwrap_or_else(|| std::thread::available_parallelism().map_or(1, |n| n.get().min(16)));
    let steps = flags
        .get("--max-steps")
        .map(|s| crate::integer::<usize>(s))
        .transpose()?
        .unwrap_or(50);
    if workers == 0 || !(1..=50).contains(&steps) {
        return Err("require positive workers and --max-steps in 1..=50".into());
    }
    let mc = flags.contains_key("--mc-2000");
    let seed = flags
        .get("--mc-seed")
        .map(|s| crate::integer::<u64>(s))
        .transpose()?;
    if seed.is_some() && !mc {
        return Err("--mc-seed requires --mc-2000".into());
    }
    let dir = flags.get("--osdi-dir").map(Path::new);
    let binary = mc.then(|| ngspice47(dir)).transpose()?;
    let archived = osdi_dir(dir)?.join("oracle/kt5/kt5_psp103_comp_dac.sp");
    let path = flags.get("--netlist").map(Path::new).unwrap_or(&archived);
    let bench = Bench::load(path, workers)?;
    let dest = flags
        .get("--out-netlist")
        .map(|s| output_path(Path::new(s)))
        .transpose()?;
    if let Some(path_out) = &dest {
        let mut inputs = BTreeSet::new();
        inline_cards(path, &mut inputs, &mut String::new())?;
        for lib in &bench.deck.libraries {
            inputs.insert(lib.canonicalize()?);
        }
        if path_out.is_dir() || inputs.contains(path_out) {
            return Err("invalid or overlapping output netlist".into());
        }
    }
    let baseline = bench.evaluate(1.)?;
    let initial = baseline.worst_beta();
    let limit = 0.25 * LSB;
    let mut scale = 1.;
    let mut restoration_steps = 0;
    let mut accepted = 0;
    let mut sigma = baseline.sigma_n;
    if sigma > limit {
        // Phase I SQP maximizes min(1, limit/sigma). The area law supplies
        // its local slope. Independent X4 paths measure actual improvement
        // at every trial, with the initial noise as the restoration ceiling.
        let initial_sigma = sigma;
        let phase = ascend(&[scale], &BOUNDS, 4. * initial_sigma, steps, |x| {
            let measured = if x[0] == 1. {
                initial_sigma
            } else {
                noise::input_sigma(&bench.sized(x[0]).map_err(protocol_error)?, workers)
                    .map_err(protocol_error)?
            };
            let score = limit / measured;
            let (value, slope) = if score >= 1. {
                (1., 0.)
            } else {
                (score, 0.5 * score / x[0])
            };
            eprintln!("restoration width_scale={:.6} sigma_n_v={measured:e}", x[0]);
            Ok(Evaluation {
                surfaces: vec![Surface::envelope(&[value], &[-1.], &[slope])?],
                sigma_n: measured,
            })
        })?;
        scale = phase.design[0];
        restoration_steps = phase.trials;
        accepted = phase.accepted;
        sigma = phase.evaluation.sigma_n;
        if sigma > limit {
            return Err(format!(
                "noise restoration missed 0.25 LSB after {restoration_steps} SQP trials"
            )
            .into());
        }
    }
    let mut first = Some(if scale == 1. {
        baseline
    } else {
        bench.form(scale, sigma)?
    });
    let result = ascend(&[scale], &BOUNDS, LSB, steps - restoration_steps, |x| {
        if let Some(first) = first.take() {
            return Ok(first);
        }
        bench.evaluate(x[0]).map_err(protocol_error)
    })?;
    let beta = result.evaluation.worst_beta();
    println!("initial_beta={initial:.8} final_beta={beta:.8} sqp_steps={} restoration_steps={restoration_steps} accepted_steps={} width_scale={:.8} sigma_n_v={:e}",
        restoration_steps + result.trials, accepted + result.accepted, result.design[0],result.evaluation.sigma_n);
    if beta < GOAL {
        return Err(format!("sizing missed beta target {GOAL}").into());
    }
    let mut frozen = bench.sized(result.design[0])?;
    verify::measurements(&mut frozen, &bench.deck)?;
    if let Some(binary) = binary {
        verify::holdout(&binary, &frozen, workers, seed)?;
    }
    if let Some(dest) = dest {
        let dir = Scratch::in_dir(dest.parent().ok_or("missing output directory")?)?;
        let staged = dir.0.join("sized.sp");
        fs::write(&staged, frozen.render(&[0.; DIMS], 1.))?;
        fs::rename(staged, dest)?;
    }
    Ok(())
}
