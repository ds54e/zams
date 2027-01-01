//! Continuous-time integer-N small-signal loop, one-sided phase densities.
use super::*;
use crate::{outcome, periodic, Exit};
use zams_cli::cosim_config::reader::Json;
use zams_solve::{floquet::NoiseReadout, Complex64 as Z, XfSource};

#[derive(Default)]
struct Spec {
    n: f64,
    fref: f64,
    icp: f64,
    kvco: f64,
    shooting_kvco: Option<f64>,
    grid: Vec<f64>,
    z: Vec<Z>,
    vco: Vec<f64>,
    pump: Vec<f64>,
    filter: Vec<f64>,
    reference: Vec<f64>,
    divider: Vec<f64>,
    limits: BTreeMap<String, f64>,
    names: Flags,
}

impl Spec {
    fn parse(text: &str) -> Result<Self> {
        let mut j = Json::new(text, "integer-N PLL");
        let mut s = Self::default();
        j.object(|key, j| {
            match key {
                "n" => s.n = j.finite()?,
                "icp_a" => s.icp = j.finite()?,
                "fref_hz" => s.fref = j.finite()?,
                "kvco_hz_per_v" => s.kvco = j.finite()?,
                "offsets_hz" => s.grid = j.array(|j| j.finite())?,
                "z_ohm" => {
                    s.z = j.array(|j| {
                        let pair = j.array(|j| j.finite())?;
                        let [re, im] = pair[..] else {
                            return Err("expected [real,imag] impedance".into());
                        };
                        Ok(Z::new(re, im))
                    })?
                }
                "s_vco" => s.vco = j.array(|j| j.nonnegative())?,
                "s_icp" => s.pump = j.array(|j| j.nonnegative())?,
                "s_vf" => s.filter = j.array(|j| j.nonnegative())?,
                "s_ref" => s.reference = j.array(|j| j.nonnegative())?,
                "s_div" => s.divider = j.array(|j| j.nonnegative())?,
                "limits" => j.object(|key, j| {
                    if !matches!(
                        key,
                        "max_jitter_s"
                            | "min_phase_margin_deg"
                            | "max_l_dbc_per_hz"
                            | "max_unity_gain_hz"
                    ) {
                        return Err(format!("unknown PLL limit {key}").into());
                    }
                    s.limits.insert(key.into(), j.finite()?);
                    Ok(())
                })?,
                "vco_deck" | "vco_probe" | "control_source" | "charge_pump_deck" | "pump_probe"
                | "filter_deck" | "filter_source" | "filter_probe" => {
                    s.names.insert(key.into(), j.string()?);
                }
                _ => return Err(format!("unknown integer-N PLL field {key}").into()),
            }
            Ok(())
        })?;
        if !j.rest().is_empty() {
            return Err("trailing PLL spec data".into());
        }
        if s.n < 1. || s.n.fract() != 0. || s.n > u32::MAX as f64 {
            return Err("fractional-N unsupported, require positive integer n".into());
        }
        if s.fref <= 0.
            || s.icp <= 0.
            || s.grid.len() < 2
            || s.grid[0] <= 0.
            || s.grid.windows(2).any(|p| p[0] >= p[1])
            || *s.grid.last().unwrap() > s.fref / 2.
        {
            return Err(
                "require positive fref_hz, icp_a and increasing offsets_hz up to fref/2".into(),
            );
        }
        Ok(s)
    }

    fn decks(&mut self, root: &Path, flags: &Flags) -> Result<()> {
        let workers = threads(flags)?;
        let name = |k: &str, default: &str| {
            self.names
                .get(k)
                .map_or_else(|| default.to_owned(), Clone::clone)
        };
        if let Some(path) = self.names.get("filter_deck") {
            if !self.z.is_empty() || !self.filter.is_empty() {
                return Err("duplicate filter inputs".into());
            }
            let deck = crate::deck::load_single_deck(&root.join(path), flags, false, Some("ac"))?;
            crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
            let c = deck.circuit()?;
            let out = deck.resolve_pair(&name("filter_probe", "v(ctrl)"), &c)?;
            let input = name("filter_source", "itest");
            let xf = c
                .xf_sweep_with_workers(&self.grid, out, workers, &Backend::Sparse)
                .map_err(outcome::execution)?;
            let i = xf
                .sources
                .iter()
                .position(|s| matches!(s,XfSource::Current(n) if n.eq_ignore_ascii_case(&input)))
                .ok_or("missing filter test current")?;
            self.z = xf.points.iter().map(|p| p.gains[i]).collect();
            outcome::phase(Exit::Exec);
            self.filter = c
                .noise_sweep_with_workers(&self.grid, out, &input, workers, &Backend::Sparse)?
                .iter()
                .map(|p| p.output_psd)
                .collect();
            outcome::phase(Exit::Input);
        }
        if let Some(path) = self.names.get("charge_pump_deck") {
            if !self.pump.is_empty() {
                return Err("duplicate pump inputs".into());
            }
            let deck = crate::deck::load_forced_deck(&root.join(path), flags, "pnoise")?;
            crate::soa::check_assertions(&deck, crate::soa::Scope::Point(1))?;
            periodic::noise::validate_models(&deck)?;
            let c = deck.circuit()?;
            // Read the short-circuit current through a 0 V sense source.
            let row = c
                .branch(&name("pump_probe", "vsense").to_ascii_lowercase())
                .ok_or("missing charge-pump sense branch")?;
            let period = 1. / self.fref;
            let mut cfg = periodic::forced_config(&deck, period, flags)?;
            cfg.osdi_workers = workers;
            let r = deck.resistances(&c)?;
            outcome::phase(Exit::Exec);
            let sim = r.start(c, cfg, vec![])?;
            let orbit = periodic::shoot(&sim, period, flags, &r)?;
            for &f in &self.grid {
                self.pump.push(orbit.pnoise_devices(
                    f,
                    (row, zams_solve::GROUND),
                    NoiseReadout::TimeAverage,
                )?);
            }
            outcome::phase(Exit::Input);
        }
        if let Some(path) = self.names.get("vco_deck") {
            if self.kvco != 0. || !self.vco.is_empty() {
                return Err("duplicate VCO inputs".into());
            }
            let mut deck = crate::deck::load_transient_deck(&root.join(path), flags)?;
            crate::soa::check_assertions(&deck, crate::soa::Scope::Point(2))?;
            periodic::noise::validate_models(&deck)?;
            let src = name("control_source", "vctrl").to_ascii_lowercase();
            let bias = deck
                .elements()
                .iter()
                .find(|e| e.kind == 'v' && e.name.eq_ignore_ascii_case(&src))
                .and_then(|e| crate::deck::dc_source_value(&e.args))
                .ok_or("missing DC VCO tuning voltage")?;
            let mut opts = flags.clone();
            opts.insert("--probe".into(), name("vco_probe", "v(out)"));
            opts.insert("--fund".into(), (self.n * self.fref).to_string());
            opts.insert("--period".into(), (1. / (self.n * self.fref)).to_string());
            opts.entry("--harmonics".into()).or_insert("15".into());
            let c = deck.circuit()?;
            let shoot = periodic::autonomous::Options::parse(&opts)?;
            deck.transient_config()?;
            outcome::phase(Exit::Exec);
            let (_, hb, _) =
                hb::autonomous::solve(&deck, &c, &opts, workers, &mut std::io::sink())?;
            self.kvco = *c
                .hb_auto_adjoint(&hb)?
                .source_sensitivities
                .get(&src)
                .ok_or("missing VCO sensitivity")?;
            let (orbit, _) = shoot.shoot(&deck)?;
            let dv = 1e-4 * bias.abs().max(1.);
            deck.set_dc_source(&src, bias + dv)?;
            let high = shoot.shoot(&deck)?.0.period.recip();
            deck.set_dc_source(&src, bias - dv)?;
            let low = shoot.shoot(&deck)?.0.period.recip();
            let slope = (high - low) / (2. * dv);
            self.shooting_kvco = Some(slope);
            if !slope.is_finite() || (slope - self.kvco).abs() > 0.01 * self.kvco.abs() {
                return Err(Exit::Inconclusive
                    .error(format!("Kvco mismatch: HB {}, shooting {slope}", self.kvco)));
            }
            // The nominal circuit and orbit share the original control bias.
            // Reuse the linearization, but solve the bias response at each offset.
            let response = c.shooting_phase_response(&orbit)?;
            let mut warnings = Table::default();
            warnings.warn_phase_band(
                orbit.period.recip(),
                orbit.transverse_radius()?,
                &self.grid,
                None,
            );
            warnings.emit_phase_warning()?;
            for &f in &self.grid {
                let point = match &response {
                    Some(r) => r.phase_noise_at(f, false)?.0,
                    None => orbit.phase_noise_at(f)?,
                };
                self.vco.push(point.phase_psd);
            }
            outcome::phase(Exit::Input);
        }
        Ok(())
    }

    fn report(mut self) -> Result<()> {
        let len = self.grid.len();
        if self.reference.is_empty() {
            self.reference.resize(len, 0.)
        }
        if self.divider.is_empty() {
            self.divider.resize(len, 0.)
        }
        if self.kvco == 0.
            || !self.kvco.is_finite()
            || self.z.len() != len
            || [
                &self.filter,
                &self.pump,
                &self.vco,
                &self.reference,
                &self.divider,
            ]
            .iter()
            .any(|s| s.len() != len)
        {
            return Err("need nonzero Kvco and one impedance and density per offset".into());
        }
        let mut spots = String::new();
        let mut last: Option<(f64, f64, f64, f64)> = None;
        let mut unity = None;
        let mut pm = f64::INFINITY;
        let mut variance = 0.;
        let mut worst = f64::NEG_INFINITY;
        for (i, &f) in self.grid.iter().enumerate() {
            let g = self.z[i] * Z::new(0., -self.icp * self.kvco / (self.n * TAU * f));
            let closed = (Z::new(1., 0.) + g).abs().powi(2);
            let magnitude = g.abs();
            let transfer = magnitude.powi(2) / closed;
            let reference = self.n.powi(2) * transfer * self.reference[i];
            let divider = self.n.powi(2) * transfer * self.divider[i];
            let pump = (TAU * self.n / self.icp).powi(2) * transfer * self.pump[i];
            let filter = (self.kvco / f).powi(2) * self.filter[i] / closed;
            let vco = self.vco[i] / closed;
            let total = reference + divider + pump + filter + vco;
            if !total.is_finite() || !magnitude.is_finite() {
                return Err(Exit::Inconclusive.error("singular PLL loop"));
            }
            // Anchor the first sample on the charge-pump loop's lagging
            // branch. Keep whole turns even between non-crossing samples.
            let mut phase = g.im.atan2(g.re).to_degrees();
            if let Some((prev, mag, angle, power)) = last {
                phase -= 360. * ((phase - angle + 180.) / 360.).floor();
                variance += (f - prev) * (total + power) * 0.5;
                // The grid increases strictly. Keep the last crossing in
                // either direction and the least margin independently.
                if (mag > 1. && magnitude < 1.) || (mag < 1. && magnitude > 1.) {
                    if mag == 0. || magnitude == 0. {
                        return Err(Exit::Inconclusive
                            .error("cannot interpolate through a loop transmission zero"));
                    }
                    let a = mag.ln() / (mag.ln() - magnitude.ln());
                    unity = Some(prev * (f / prev).powf(a));
                    let margin = 180. + angle + a * (phase - angle);
                    pm = pm.min(margin);
                }
                spots.push(',');
            } else if phase > 0. {
                phase -= 360.;
            }
            if magnitude == 1. {
                unity = Some(f);
                pm = pm.min(180. + phase);
            }
            last = Some((f, magnitude, phase, total));
            let level = 10. * (total * 0.5).log10();
            worst = worst.max(level);
            write!(
                spots,
                r#"{{"offset_hz":{f},"reference":{reference},"divider":{divider},"charge_pump":{pump},"filter":{filter},"vco":{vco},"phase_psd":{total},"l_dbc_per_hz":{}}}"#,
                crate::json_number(level.is_finite().then_some(level))
            )?;
        }
        // A final above-unity sample bounds the bandwidth from below,
        // even if an earlier downward crossing was inside the allowed band.
        let unbracketed = last.filter(|&(_, mag, _, _)| mag > 1.);
        if unity.is_some_and(|ug| ug > self.fref / 10.)
            || unbracketed.is_some_and(|(f, ..)| f >= self.fref / 10.)
        {
            return Err(Exit::Inconclusive.error("unity gain exceeds fref/10"));
        }
        let ug = unity
            .filter(|_| unbracketed.is_none())
            .ok_or_else(|| Exit::Inconclusive.error("offset grid must bracket unity gain"))?;
        if pm <= 0. {
            return Err(Exit::Inconclusive.error("nonpositive PLL phase margin"));
        }
        let jitter = variance.sqrt() / (TAU * self.n * self.fref);
        if !jitter.is_finite() {
            return Err(Exit::Inconclusive.error("unresolved jitter integral"));
        }
        for (name, &bound) in &self.limits {
            let value = match name.as_str() {
                "max_jitter_s" => jitter,
                "min_phase_margin_deg" => pm,
                "max_unity_gain_hz" => ug,
                _ => worst,
            };
            outcome::limit(
                name,
                "pll",
                value.is_finite().then_some(value),
                bound,
                name.starts_with("min"),
            );
        }
        writeln!(
            outcome::stdout(),
            r#"{{{}"kvco_hz_per_v":{},"shooting_kvco_hz_per_v":{},"unity_gain_hz":{ug},"phase_margin_deg":{pm},"rms_jitter_s":{jitter},"spots":[{spots}]}}"#,
            crate::JSON_V1_PREFIX,
            self.kvco,
            crate::json_number(self.shooting_kvco)
        )?;
        Ok(())
    }
}

pub(super) fn run(args: Vec<String>) -> Result<()> {
    if args.iter().any(|s| s == "--fractional-n") {
        return Err(Exit::Input.error("fractional-N unsupported"));
    }
    let Some(flags) = crate::parse_flags(
        args,
        &[
            "--pll-noise",
            "--threads",
            "--osdi",
            "--harmonics",
            "--format",
        ],
    )?
    else {
        writeln!(outcome::stdout(), "{}", large_signal::HELP)?;
        return Ok(());
    };
    let workers = threads(&flags)?;
    if outcome::json() {
        outcome::report().threads = Some(workers);
    }
    let path = Path::new(required(&flags, "--pll-noise")?);
    outcome::phase(Exit::Input);
    if let Some(k) = flags.get("--harmonics") {
        if !(1..=31).contains(&crate::integer::<usize>(k)?) {
            return Err("--harmonics must be in 1..=31".into());
        }
    }
    let mut spec = Spec::parse(&crate::source_text::read_input_text(
        path,
        crate::source_text::MAX_CONFIG_BYTES,
    )?)?;
    spec.decks(path.parent().unwrap_or(Path::new(".")), &flags)?;
    spec.report()
}

#[test]
fn pll_vco_spectrum_tracks_tuning_line_at_each_offset() -> Result<()> {
    let dir = crate::Scratch::new()?;
    // Independent autonomous PSS and HB references, rounded to 0.01 dB.
    // The RC suppresses tuning noise, while the damped choke boosts it.
    for (line, reference) in [
        ("Rx t x 100k\nCx x 0 10n", [-126.60, -154.21, -174.42]),
        (
            "Lx t x 100m\nRz x y 10k\nCz y 0 100n\nCx x 0 1n",
            [-133.76, -145.75, -173.34],
        ),
        ("Rx t x 1", [-134.06, -154.06, -174.06]),
    ] {
        std::fs::write(
            dir.0.join("vco.sp"),
            format!(
                "VCO
L1 a 0 1u
R1 a 0 1k
B1 a 0 I=-8e-3*v(a)+3e-3*v(a)**3
C1 a 0 0.7n
D1 a x dv
.model dv d(is=1e-15 cjo=600p vj=0.8 m=0.5)
Vctrl t 0 DC 3
{line}
Rk a k 100
Ck k 0 1p
.ic v(k)=0.5
.tran 0.5n 20u
.end"
            ),
        )?;
        let mut baseline = None;
        for workers in ["1", "4"] {
            let flags = Flags::from([("--threads".into(), workers.into())]);
            let mut spec = Spec::parse(
                r#"{"n":1,"fref_hz":5.08e6,"icp_a":1e-3,
                "vco_deck":"vco.sp","vco_probe":"v(a)","control_source":"Vctrl",
                "offsets_hz":[10,1e3,1e4,1e5],"z_ohm":[[10,0],[1,0],[1,0],[1,0]],
                "s_icp":[0,0,0,0],"s_vf":[0,0,0,0]}"#,
            )?;
            spec.decks(&dir.0, &flags)?;
            assert_eq!(spec.vco.len(), 4);
            for (&power, db) in spec.vco[1..].iter().zip(reference) {
                let actual = 10. * (power / 2.).log10();
                assert!((actual - db).abs() < 0.05, "{line}: {actual} vs {db}");
            }
            let bits: Vec<_> = spec.vco.iter().map(|p| p.to_bits()).collect();
            assert_eq!(&bits, baseline.get_or_insert_with(|| bits.clone()));
        }
    }
    Ok(())
}
