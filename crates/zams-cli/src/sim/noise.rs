//! Resolve deck and command-line settings before circuit initialization.
use crate::{deck::LoadedDeck, expr::scalar, Result};
use std::collections::BTreeMap;
use zams_solve::Config;

type Map = BTreeMap<String, String>;

// The solver XORs the seed with splitmix64(cell). Advance the trial counter
// by SplitMix's odd stride so it cannot cancel the cell counter at base zero.
// Translation preserves the standalone stream for run zero.
pub(crate) fn trial_seed(base: u64, run: u64) -> u64 {
    use crate::analysis::{splitmix64, SPLITMIX_GAMMA};
    let state = base.wrapping_add(run.wrapping_mul(SPLITMIX_GAMMA));
    base ^ splitmix64(base) ^ splitmix64(state)
}

// Derive from the resolved deck seed and absolute trial ordinal. All captures
// of the same trial, including separate measurement solves, must replay it.
pub(crate) fn seed_trial(config: &mut Config, run: u64) {
    config.white_noise_seed = config.white_noise_seed.map(|base| trial_seed(base, run));
}

pub(crate) fn spice_options(
    args: &str,
    bind: impl Fn(&str, &str) -> Result<String>,
) -> Result<String> {
    let fields = crate::front::tokens(args)?;
    let mut options = Map::new();
    crate::front::visit_assignments(&fields, |key, words| {
        let key = key.to_ascii_lowercase();
        let key = key.strip_prefix("noise").unwrap_or(&key);
        if !matches!(key, "fmax" | "seed" | "scale" | "flicker") {
            return Err(format!("unsupported .trannoise parameter {key}").into());
        }
        let raw = words.join(" ");
        let val = if key == "fmax" && raw.eq_ignore_ascii_case("auto") {
            // Preserve the keyword for the same scoped ambiguity check as
            // .options trannoise_fmax. Braced names still go through bind.
            raw
        } else if key == "flicker" {
            u8::from(crate::rf::flicker_switch(&raw)?).to_string()
        } else if key == "seed" {
            // Match .options and --noise-seed without rounding a scaled
            // integer through the expression evaluator's binary64 values.
            // Braces around a literal must not route its low bits through f64.
            let literal = raw
                .strip_prefix('{')
                .and_then(|s| s.strip_suffix('}'))
                .map(str::trim)
                .unwrap_or(&raw);
            let magnitude = literal.strip_prefix('+').unwrap_or(literal);
            match crate::integer::<u64>(literal) {
                Ok(seed) => seed.to_string(),
                Err(_) if zams_cli::numeric::decimal(magnitude).is_some() => {
                    return Err("noise seed requires an unsigned integer".into());
                }
                Err(_) => bind(key, &raw)?,
            }
        } else {
            bind(key, &raw)?
        };
        if options.insert(key.into(), val).is_some() {
            return Err(format!("duplicate .trannoise {key}").into());
        }
        Ok(())
    })?;
    if options.is_empty() {
        return Err("empty .trannoise card".into());
    }
    Ok(format!(
        ".options {}",
        options
            .into_iter()
            .map(|(k, v)| format!("trannoise_{k}={v}"))
            .collect::<Vec<_>>()
            .join(" ")
    ))
}

pub(crate) fn integer_seed(x: f64) -> Result<u64> {
    if !(0. ..(1_u64 << 53) as f64).contains(&x) || x.fract() != 0. {
        return Err(
            "noise seed expression requires an exactly representable unsigned integer".into(),
        );
    }
    Ok(x as u64)
}

fn setting<T: PartialEq>(
    flags: &Map,
    options: &Map,
    name: &str,
    parse: impl Fn(&str) -> Result<T>,
) -> Result<Option<T>> {
    let flag = format!("--noise-{name}");
    let read = |v: &String| parse(v).map_err(|e| format!("{flag}: {e}"));
    let cli = flags.get(&flag).map(read).transpose()?;
    let card = options
        .get(&format!("trannoise_{name}"))
        .map(read)
        .transpose()?;
    if cli.is_some() && card.is_some() && cli != card {
        return Err(format!("{flag} conflicts with the transient noise card").into());
    }
    Ok(cli.or(card))
}

pub(crate) fn unsupported_options<'a>(
    deck: &'a zams_solve::SpiceDeck,
    command: &'a str,
) -> impl Iterator<Item = (&'a str, String)> {
    deck.options
        .keys()
        .filter(|k| k.starts_with("trannoise_"))
        .map(move |key| {
            (
                key.as_str(),
                format!("{command} does not support transient noise ({key})"),
            )
        })
}

pub(crate) fn reject_unsupported(deck: &zams_solve::SpiceDeck, command: &str) -> Result<()> {
    if let Some((_, reason)) = unsupported_options(deck, command).next() {
        return Err(reason.into());
    }
    Ok(())
}

impl LoadedDeck {
    pub(crate) fn transient_config(&self) -> Result<Config> {
        reject_unsupported(self, "this analysis")?;
        let config = self.base.transient_config()?;
        // Check deck controls before simulator startup also solves the DC bias.
        if config.trtol.is_some_and(|v| !v.is_finite() || v <= 0.)
            || config.max_step < config.min_step
            || config.initial_step <= 0.
        {
            return Err(crate::outcome::input("invalid step control"));
        }
        Ok(config)
    }

    pub fn noise_config(
        &self,
        circuit: &zams_solve::Circuit,
        flags: &Map,
        stop: f64,
    ) -> Result<Config> {
        let mut config = self.transient_noise_settings(flags, stop)?;
        config.spd_ldlt = circuit.sparse_rc_candidate();
        self.validate_noise_config(circuit, &config)?;
        Ok(config)
    }

    pub(crate) fn validate_noise_config(
        &self,
        circuit: &zams_solve::Circuit,
        config: &Config,
    ) -> Result<()> {
        if config.noise_fmax.is_none() {
            return Ok(());
        }
        if config.noise_flicker {
            // Simulator checks the actual device hooks and pinned PSP103
            // descriptors when initializing the clocked noise bank.
            crate::periodic::noise::validate_models(self)?;
        } else {
            // Preserve declaration checks even with zero noise scale.
            crate::periodic::noise::validate_white_models(self)?;
            crate::periodic::noise::validate_native(self, circuit, true)?;
            self.check_transient_noise()?;
        }
        Ok(())
    }

    pub(crate) fn flicker_enabled(&self, flags: &Map) -> Result<bool> {
        Ok(setting(flags, &self.options, "flicker", |v| {
            // A bare CLI flag has no value, a bare SPICE option is "true".
            if v.is_empty() || v.eq_ignore_ascii_case("true") {
                Ok(true)
            } else if v.eq_ignore_ascii_case("false") {
                Ok(false)
            } else {
                crate::rf::flicker_switch(v)
            }
        })?
        .unwrap_or(false))
    }

    pub(super) fn auto_noise_fmax(&self, flags: &Map) -> bool {
        [
            flags.get("--noise-fmax"),
            self.options.get("trannoise_fmax"),
        ]
        .into_iter()
        .flatten()
        .any(|v| v.eq_ignore_ascii_case("auto"))
    }

    pub(crate) fn transient_noise_settings(&self, flags: &Map, stop: f64) -> Result<Config> {
        // This path consumes the noise settings before returning the configuration.
        let mut config = self.base.transient_config()?;
        // Use only the validated, explicit TMAX. The effective max_step can
        // come from TSTEP or change later under a preset or measurement.
        let auto = if self.auto_noise_fmax(flags) {
            let tmax = self
                .tran_max_step()
                .ok_or("noise fmax auto requires an explicit .tran tmax")?;
            Some(0.25 / tmax)
        } else {
            None
        };
        crate::limits::transient(config.max_step, stop)?;
        let options = &self.options;
        let fmax = setting(flags, options, "fmax", |v| match auto {
            Some(hz) if v.eq_ignore_ascii_case("auto") => Ok(hz),
            _ => scalar(v),
        })?;
        let fmin = setting(flags, options, "fmin", scalar)?;
        let seed = setting(flags, options, "seed", |v| Ok(crate::integer::<u64>(v)?))?;
        let scale = setting(flags, options, "scale", scalar)?;
        let Some(fmax) = fmax else {
            if fmin.is_some()
                || seed.is_some()
                || scale.is_some()
                || flags.contains_key("--noise-flicker")
                || options.contains_key("trannoise_flicker")
            {
                return Err("transient noise options require a noise fmax".into());
            }
            return Ok(config);
        };
        let scale = scale.unwrap_or(1.);
        if !fmax.is_finite() || fmax <= 0. || !(0.5 / fmax).is_finite() {
            return Err("noise fmax must define a finite positive cell width".into());
        }
        if fmax * stop > 5_000_000. {
            return Err("transient noise exceeds the limit of 1e7 cells (2*fmax*tstop)".into());
        }
        if scale < 0. {
            return Err("noise scale must be nonnegative".into());
        }
        config.white_noise_seed = Some(seed.unwrap_or(0));
        config.noise_fmax = Some(fmax);
        config.noise_flicker = self.flicker_enabled(flags)?;
        if let Some(low) = fmin {
            if !low.is_finite() || low <= 0. || low >= fmax {
                return Err("--noise-fmin must be finite, positive and below noise fmax".into());
            }
            if fmax / low > Config::MAX_NOISE_BAND_RATIO {
                return Err("--noise-fmin is too low: fmax/fmin must not exceed 1e18".into());
            }
            if !config.noise_flicker {
                return Err("--noise-fmin requires --noise-flicker or a flicker noise card".into());
            }
            config.noise_fmin = Some(low);
        }
        config.noise_stop = Some(stop);
        config.noise_names = self.osdi_noise_names();
        config.noise_scale = scale;
        Ok(config)
    }

    pub(crate) fn osdi_noise_names(&self) -> std::sync::Arc<[String]> {
        self.assembly_order()
            .into_iter()
            .filter(|(_, e)| crate::deck::osdi_instance(self, e))
            .map(|(_, e)| self.display_name(&e.name).to_owned())
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use crate::{
        machine::object,
        sim::{run_with_output, run_with_stats},
        Result, Scratch,
    };
    use std::{fs, io};

    const RC: &str = "thermal RC\nR1 out 0 1k\nC1 out 0 1p\n.tran 100p 2n";

    fn simulate(deck: &str, options: &str) -> Result<(Vec<u8>, String)> {
        let dir = Scratch::new()?;
        let netlist = dir.0.join("noise.sp");
        let json = dir.0.join("run.json");
        let wave = dir.0.join("run.zwf");
        fs::write(&netlist, deck)?;
        let mut args = vec![
            "--netlist".into(),
            netlist.display().to_string(),
            "--probe".into(),
            "v(out)".into(),
            "--wave-grid".into(),
            "accepted".into(),
            "--wave-out".into(),
            wave.display().to_string(),
            "--json".into(),
        ];
        args.extend(options.split_whitespace().map(str::to_owned));
        run_with_stats(args, || Ok(Box::new(io::sink())), Some(&json))?;
        Ok((fs::read(wave)?, fs::read_to_string(json)?))
    }

    const PINK: &str = "diode flicker\nI1 0 out 10u\nR1 out 0 1meg\nD1 out 0 dm\n.model dm d(is=1e-14 kf=1e-12 af=1 cjo=10p)\n.tran 50n 2u\n";
    const NOISE: &str = "--noise-fmax 1meg --noise-flicker --noise-seed 123";

    #[test]
    fn noise_fmin_requires_a_valid_flicker_band() {
        for low in ["0", "-1", "NaN", "inf", "1meg", "2meg", "invalid"] {
            let err = simulate(RC, &format!("{NOISE} --noise-fmin {low}")).unwrap_err();
            assert!(err.to_string().contains("--noise-fmin"), "{low}: {err}");
        }
        for options in [
            "--noise-fmin 1k",
            "--noise-flicker --noise-fmin 1k",
            "--noise-fmax 1meg --noise-fmin 1k",
        ] {
            assert!(simulate(RC, options).is_err(), "{options}");
        }
        let err = simulate(RC, &format!("{NOISE} --noise-fmin 1e-13")).unwrap_err();
        assert!(err.to_string().contains("fmax/fmin must not exceed 1e18"));
        assert!(simulate(RC, &format!("{NOISE} --noise-fmin 1e-12")).is_ok());
    }

    #[test]
    fn noise_fmin_accepted_waveform_is_bit_exact_across_workers() -> Result<()> {
        let options = format!("{NOISE} --noise-fmin 1k");
        let (reference, report) = simulate(PINK, &format!("{options} --threads 1"))?;
        assert_eq!(object(object(&report)?["trannoise"])?["fmin_hz"], "1000");
        for threads in [4, 8] {
            let (wave, _) = simulate(PINK, &format!("{options} --threads {threads}"))?;
            assert_eq!(wave, reference);
        }
        assert_ne!(simulate(PINK, NOISE)?.0, reference);
        assert_ne!(
            simulate(PINK, &format!("{NOISE} --noise-fmin 10k"))?.0,
            reference
        );
        let card = format!("{PINK}.trannoise fmax=1meg seed=123 flicker=yes");
        assert_eq!(simulate(&card, "--noise-fmin 1k")?.0, reference);
        Ok(())
    }

    // Canonical contributor order on x86-64 Linux. The normal generator uses
    // platform libm, so only pin the golden bytes on this platform.
    #[cfg(all(target_os = "linux", target_arch = "x86_64", target_env = "gnu"))]
    #[test]
    fn omitted_noise_fmin_preserves_baseline_csv_waveform_and_checkpoint() -> Result<()> {
        use zams_solve::{fnv1a, FNV_OFFSET};
        let dir = Scratch::new()?;
        let path = |name| dir.0.join(name);
        let deck = path("noise.sp");
        let csv = path("out.csv");
        let wave = path("run.zwf");
        let checkpoint = path("run.ckp");
        fs::write(&deck, PINK)?;
        let mut args = vec![
            "--netlist".into(),
            deck.display().to_string(),
            "--probe".into(),
            "v(out)".into(),
        ];
        args.extend(NOISE.split_whitespace().map(str::to_owned));
        run_with_output(args.clone(), || Ok(Box::new(fs::File::create(&csv)?)))?;
        args.extend([
            "--wave-grid".into(),
            "accepted".into(),
            "--wave-out".into(),
            wave.display().to_string(),
            "--save-state".into(),
            checkpoint.display().to_string(),
        ]);
        run_with_output(args, || Ok(Box::new(io::sink())))?;
        for (file, len, hash) in [
            (csv, 1854, 0xfaca11da61e5897c),
            (wave, 1090, 0xdfaca7e78e6a0613),
            // SOLVPOL2 binds the effective post-optimization policy.
            (checkpoint, 689, 0x2f0b4c100c737a2e),
        ] {
            let bytes = fs::read(&file)?;
            assert_eq!(
                (bytes.len(), fnv1a(FNV_OFFSET, &bytes)),
                (len, hash),
                "{file:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn bjt_excess_phase_refuses_trannoise_only_when_requested() -> Result<()> {
        let deck = format!("{RC}\nQ1 out 0 0 qmod\n.model qmod npn(tf=100p ptf=20)");
        simulate(&deck, "")?;
        simulate(&deck.replace("ptf=20", "ptf=0"), "--noise-fmax 1g")?;
        for (card, flags) in [(".trannoise fmax=1g", ""), ("", "--noise-fmax 1g")] {
            let err = simulate(&format!("{deck}\n{card}"), flags)
                .unwrap_err()
                .to_string();
            assert!(
                err.contains("BJT_PTF_UNSUPPORTED") && err.contains("analysis=trannoise"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn auto_fmax_replays_numeric_noise_at_every_accepted_step() -> Result<()> {
        let deck = format!("{RC} 0 37p");
        let hz = 0.25_f64 / 37e-12;
        let (reference, report) = simulate(&deck, &format!("--noise-fmax {hz:e}"))?;
        let explicit = object(&report)?;
        assert_eq!(explicit["noise_fmax_source"], r#""explicit""#);
        assert_eq!(explicit["cell_limited_steps"], "27");
        for (card, args) in [
            ("", "--noise-fmax AuTo"),
            (".trannoise fmax=AUTO", ""),
            (".options trannoise_fmax=auto", ""),
        ] {
            let (wave, report) = simulate(&format!("{deck}\n{card}"), args)?;
            let run = object(&report)?;
            assert_eq!(run["noise_fmax_source"], r#""auto""#);
            assert_eq!(run["trannoise"], explicit["trannoise"]);
            let resolved = object(run["trannoise"])?["fmax_hz"].parse::<f64>()?;
            assert_eq!(resolved.to_bits(), hz.to_bits());
            assert_eq!(run["cell_limited_steps"], explicit["cell_limited_steps"]);
            assert!(wave == reference, "{card} {args}");
        }
        let (quiet, report) = simulate(&deck, "")?;
        assert!(quiet != reference);
        let run = object(&report)?;
        for key in ["trannoise", "noise_fmax_source", "cell_limited_steps"] {
            assert!(!run.contains_key(key));
        }
        Ok(())
    }

    #[test]
    fn auto_fmax_requires_explicit_tmax_and_obeys_cell_limit() {
        let missing = "noise fmax auto requires an explicit .tran tmax";
        for (suffix, flags, expected) in [
            ("", "--noise-fmax auto", missing),
            ("\n.trannoise fmax=auto", "", missing),
            (" 0\n.options trannoise_fmax=auto", "", missing),
            (" 0 5e-17", "--noise-fmax auto", "1e7 cells"),
            (" 0 37p", "--noise-seed 42", "require a noise fmax"),
            (
                " 0 37p\n.trannoise fmax=auto",
                "--noise-fmax 1g",
                "conflicts",
            ),
        ] {
            let err = simulate(&format!("{RC}{suffix}"), flags).unwrap_err();
            assert!(err.to_string().contains(expected), "{err}");
        }
    }

    #[test]
    fn spice_auto_parameter_requires_braces_for_noise_fmax() -> Result<()> {
        for card in [".trannoise fmax", ".options trannoise_fmax"] {
            let local = ".subckt load x\nR2 x 0 1k\n.param AUTO=1e9";
            for deck in [
                format!("{RC} 0 37p\n{card}=AuTo\n.param AUTO=1e9"),
                format!("{RC} 0 37p\n{local}\n{card}=AuTo\n.ends\nX1 out load"),
            ] {
                let err = simulate(&deck, "").unwrap_err();
                assert!(err.to_string().contains("ambiguous"), "{err}");
                let (_, report) = simulate(&deck.replace("AuTo", "{auto}"), "")?;
                let run = object(&report)?;
                assert_eq!(run["noise_fmax_source"], r#""explicit""#);
                assert_eq!(object(run["trannoise"])?["fmax_hz"], "1000000000");
            }
            // A parameter in an instantiated child is invisible at the root.
            let deck = format!("{RC} 0 37p\n{local}\n.ends\nX1 out load\n{card}=auto");
            let (_, report) = simulate(&deck, "")?;
            assert_eq!(object(&report)?["noise_fmax_source"], r#""auto""#);
        }
        Ok(())
    }

    #[test]
    fn spectre_noisefmax_auto_remains_a_parameter_expression() -> Result<()> {
        let deck = "simulator lang=spectre\nparameters auto=1G\nR1 (out 0) resistor r=1k\nt tran step=100p stop=2n maxstep=37p noisefmax=auto";
        let (_, report) = simulate(deck, "")?;
        let run = object(&report)?;
        assert_eq!(run["noise_fmax_source"], r#""explicit""#);
        assert_eq!(object(run["trannoise"])?["fmax_hz"], "1000000000");
        let err = simulate(&deck.replace("parameters auto=1G\n", ""), "").unwrap_err();
        assert!(
            err.to_string().contains("undefined parameter auto"),
            "{err}"
        );
        Ok(())
    }
}
