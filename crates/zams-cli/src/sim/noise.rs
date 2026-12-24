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
        let val = if key == "flicker" {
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

pub(crate) fn reject_unsupported(deck: &zams_solve::SpiceDeck, command: &str) -> Result<()> {
    if let Some(key) = deck.options.keys().find(|k| k.starts_with("trannoise_")) {
        return Err(format!("{command} does not support transient noise ({key})").into());
    }
    Ok(())
}

impl LoadedDeck {
    pub(crate) fn transient_config(&self) -> Result<Config> {
        reject_unsupported(self, "this analysis")?;
        Ok(self.base.transient_config()?)
    }

    pub(crate) fn noise_config(
        &self,
        circuit: &zams_solve::Circuit,
        flags: &Map,
        stop: f64,
    ) -> Result<Config> {
        let mut config = self.transient_noise_settings(flags, stop)?;
        config.spd_ldlt = circuit.sparse_rc_candidate();
        self.validate_noise_config(circuit, &config, flags)?;
        Ok(config)
    }

    pub(crate) fn validate_noise_config(
        &self,
        circuit: &zams_solve::Circuit,
        config: &Config,
        flags: &Map,
    ) -> Result<()> {
        if config.noise_fmax.is_none() {
            return Ok(());
        }
        if self.flicker_enabled(flags)? {
            // Simulator checks the actual device hooks and pinned PSP103
            // descriptors when initializing the clocked noise bank.
            crate::periodic::noise::validate_models(self)?;
        } else {
            // Clocked noise includes all declared diode KF sources. Reject
            // them before starting the bank, even with zero noise scale.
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

    pub(crate) fn transient_noise_settings(&self, flags: &Map, stop: f64) -> Result<Config> {
        // This path consumes the noise settings before returning the configuration.
        let mut config = self.base.transient_config()?;
        crate::limits::transient(config.max_step, stop)?;
        let options = &self.options;
        let fmax = setting(flags, options, "fmax", scalar)?;
        let seed = setting(flags, options, "seed", |v| Ok(crate::integer::<u64>(v)?))?;
        let scale = setting(flags, options, "scale", scalar)?;
        let Some(fmax) = fmax else {
            if seed.is_some()
                || scale.is_some()
                || flags.contains_key("--noise-flicker")
                || options.contains_key("trannoise_flicker")
            {
                return Err("transient noise options require a noise fmax".into());
            }
            return Ok(config);
        };
        let scale = scale.unwrap_or(1.);
        if fmax <= 0. || !(0.5 / fmax).is_finite() {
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
        config.noise_stop = Some(stop);
        config.noise_names = self
            .elements()
            .iter()
            .filter(|e| crate::deck::osdi_instance(self, e))
            .map(|e| self.display_name(&e.name).to_owned())
            .collect();
        config.noise_scale = scale;
        Ok(config)
    }
}
