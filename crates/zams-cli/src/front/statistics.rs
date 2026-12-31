use super::*;

// A renamed argument carries both the caller's sample and the center
// needed if a descendant binds the original varied parameter again.
#[derive(Clone)]
pub(super) struct Process {
    name: String,
    center: f64,
}

#[derive(Clone)]
pub(super) struct Binding {
    pub value: f64,
    // Only pure name aliases carry a variation source across call boundaries.
    pub process: Option<Process>,
}

impl Binding {
    fn nominal(value: f64) -> Self {
        Self {
            value,
            process: None,
        }
    }

    fn expression(
        expressions: &ExprCache,
        rhs: &str,
        key: DrawKey,
        mut resolve: impl FnMut(&str, bool) -> Result<Self>,
    ) -> Result<Self> {
        let expr = expressions.parse(rhs, key)?;
        if let Expr::Name(name) = expr {
            return resolve(&name, true);
        }
        eval_constant(expr, rhs, &mut |k| Ok(resolve(k, false)?.value)).map(Self::nominal)
    }
}

// An alias can be defined at the sampled device value but singular at its
// process-only nominal. Report that error only if a call uses the alias.
pub(super) type ProcessValues = ScopedEnv<std::result::Result<Binding, String>>;

type CallDefs = BTreeMap<String, (usize, String)>;

pub(super) struct Arguments<'a> {
    caller: &'a Scope,
    trial: Option<&'a Trial<'a>>,
    defs: &'a CallDefs,
    key: DrawKey<'a>,
    spectre: bool,
    values: BTreeMap<String, Binding>,
    active: BTreeSet<String>,
    unmatched: BTreeSet<String>,
}

impl<'a> Arguments<'a> {
    pub(super) fn new(
        caller: &'a Scope,
        defs: &'a CallDefs,
        key: DrawKey<'a>,
        trial: Option<&'a Trial<'a>>,
        spectre: bool,
    ) -> Self {
        Self {
            caller,
            trial,
            defs,
            key,
            spectre,
            values: BTreeMap::new(),
            active: BTreeSet::new(),
            unmatched: BTreeSet::new(),
        }
    }

    // Keep only new names until sibling references and the child's
    // conditional declarations have both been resolved.
    pub(super) fn check_targets(&mut self, original: Option<&str>, sub: &str, defaults: &Defs) {
        self.unmatched.extend(
            self.defs
                .keys()
                .filter(|k| k.as_str() != "m" && !defaults.contains_key(*k))
                .cloned(),
        );
        if let Some(args) = original.filter(|_| !self.unmatched.is_empty()) {
            if let Ok((pins, base)) = header(args) {
                if pins.last().is_some_and(|master| master == sub) {
                    self.unmatched.retain(|k| !base.contains_key(k));
                }
            }
        }
    }

    pub(super) fn into_unmatched(self) -> BTreeSet<String> {
        self.unmatched
    }

    // Replay the original X expressions in card order. A statistical draw
    // must stay frozen to the trial value instead of sampling again in ngspice.
    pub(super) fn reference_args(&self) -> OrderedParams {
        let mut args: Vec<_> = self.defs.iter().collect();
        args.sort_unstable_by_key(|(_, (index, _))| *index);
        args.into_iter()
            .map(|(name, (_, rhs))| {
                let rhs = if statistical_expression(rhs) {
                    format!("{:e}", self.values[name].value)
                } else {
                    rhs.clone()
                };
                (name.clone(), rhs)
            })
            .collect()
    }

    pub(super) fn get(&mut self, name: &str) -> Result<Binding> {
        if let Some(binding) = self.values.get(name) {
            return Ok(binding.clone());
        }
        if !self.active.insert(name.into()) {
            return Err(format!("circular .param dependency at {name}").into());
        }
        let arg = Binding::expression(
            &self.caller.expressions,
            &self.defs[name].1,
            self.key.named(name),
            |key, alias| self.lookup(name, key, alias),
        );
        self.active.remove(name);
        let arg = arg?;
        self.values.insert(name.into(), arg.clone());
        Ok(arg)
    }

    fn lookup(&mut self, formal: &str, name: &str, alias: bool) -> Result<Binding> {
        // A sibling reference is valid even when a caller binding takes
        // precedence over the later argument. A self-reference is not a use.
        if formal != name {
            self.unmatched.remove(name);
        }
        // Spectre evaluates all arguments in the caller, including m. Only
        // SPICE X cards can see siblings by card position or forward reference.
        if !self.spectre
            && name != formal
            && self.defs.get(name).is_some_and(|(i, _)| {
                *i < self.defs[formal].0 || !self.caller.env.contains_key(name)
            })
        {
            return self.get(name);
        }
        // A formal with its own mismatch law draws at the child site.
        // This also covers a renamed alias whose process identity was
        // broken by arithmetic along the way. For r=r+... only r is reset.
        if let Some(Ok(binding)) = self.caller.process_values.get(name) {
            let child_mismatch = alias
                && self
                    .trial
                    .and_then(|trial| trial.stats.laws(formal))
                    .is_some_and(|laws| laws.mismatch.is_some());
            if child_mismatch || binding.process.as_ref().is_some_and(|p| p.name == formal) {
                return Ok(binding.clone());
            }
            if alias && binding.process.is_some() {
                return Ok(Binding {
                    value: lookup(&self.caller.env, name)?,
                    process: binding.process.clone(),
                });
            }
        }
        lookup(&self.caller.env, name).map(Binding::nominal)
    }
}

// Resolve varied definitions before their dependents, including forward
// references. Local parameters and call-site overrides supply the nominal
// value in their scope. Inherited targets start from the shared process draw.
struct Bindings<'a> {
    expressions: &'a ExprCache,
    defs: &'a Defs,
    env: ProcessValues,
    inherited: Option<ScopedEnv>,
    overrides: &'a Env,
    process_args: &'a BTreeMap<String, Process>,
    process: &'a ProcessValues,
    coefficient_samples: Option<ProcessValues>,
    key: DrawKey<'a>,
    path: &'a str,
    trial: &'a Trial<'a>,
    draw_process: bool,
    mismatch_multiplier: Option<f64>,
    active: BTreeSet<String>,
}
impl Bindings<'_> {
    fn get(&mut self, name: &str) -> Result<Binding> {
        if let Some(v) = self.env.get(name) {
            return Ok(v.clone()?);
        }
        if let Some(&value) = self.inherited.as_ref().and_then(|env| env.get(name)) {
            let process = self
                .process
                .get(name)
                .and_then(|v| v.as_ref().ok())
                .and_then(|v| v.process.clone());
            return Ok(Binding { value, process });
        }
        if !self.active.insert(name.into()) {
            return Err(format!("circular statistical parameter dependency at {name}").into());
        }
        let value = self.evaluate(name);
        self.active.remove(name);
        self.env.insert(
            name.into(),
            value.as_ref().cloned().map_err(ToString::to_string),
        );
        value
    }

    fn evaluate(&mut self, name: &str) -> Result<Binding> {
        // A process law used by a mismatch coefficient has already been
        // evaluated without any device-local noise. Reuse that exact center.
        let center = self
            .coefficient_samples
            .as_ref()
            .and_then(|values| values.get(name))
            .filter(|_| {
                self.trial
                    .stats
                    .laws(name)
                    .is_some_and(|l| l.process.is_some())
            });
        let mut binding = if let Some(center) = center {
            center.clone()?
        } else if let Some(&value) = self.overrides.get(name) {
            let process = self.process_args.get(name).cloned();
            let value = match &process {
                Some(p) if self.mismatch_multiplier.is_none() || p.name == name => p.center,
                _ => value,
            };
            Binding { value, process }
        } else if let Some(rhs) = self.defs.get(name) {
            Binding::expression(
                self.expressions,
                rhs,
                self.key.named(self.path).named(name),
                |k, _| self.get(k),
            )?
        } else if let Some(v) = self.process.get(name) {
            v.clone()?
        } else {
            Binding::nominal(lookup(&Env::new(), name)?)
        };
        if let Some(laws) = self.trial.stats.laws(name) {
            let key = self.key;
            let path = self.path;
            let trial = self.trial;
            let draw_process =
                self.draw_process && binding.process.as_ref().is_none_or(|p| p.name != name);
            let multiplier = self.mismatch_multiplier;
            let mut width = |rhs: &str| constant(rhs, None, &mut |k| Ok(self.get(k)?.value));
            if let Some(law) = laws.process.as_ref().filter(|_| draw_process) {
                binding.value = trial.draw(name, None, law, binding.value, key, &mut width)?;
            }
            // Retain alias identity even in mismatch-only trials.
            if laws.process.is_some() || binding.process.is_none() {
                binding.process = Some(Process {
                    name: name.to_owned(),
                    center: binding.value,
                });
            }
            if let (Some(law), Some(m)) = (&laws.mismatch, multiplier) {
                binding.value =
                    trial.draw(name, Some((path, m)), law, binding.value, key, &mut width)?;
            }
        }
        Ok(binding)
    }
}

// A predicate sees the declarations available at that point in source order.
// Keep its memoized expressions private. Later declarations can change their
// dependencies, while the trial retains the same underlying draw coordinates.
pub(super) struct TrialBindings<'a> {
    targets: Vec<&'a String>,
    devices: Bindings<'a>,
    process: Bindings<'a>,
}

impl<'a> TrialBindings<'a> {
    pub(super) fn new(
        scope: &'a Scope,
        defs: &'a Defs,
        seed: DrawKey<'a>,
        trial: &'a Trial<'a>,
    ) -> Result<Self> {
        // Statistical bindings can follow nominal definitions recursively
        // before the ordinary resolver sees them.
        parameters::check_cycles(defs, &scope.overrides)?;
        if scope.path.is_empty() {
            trial.bind_process(|expr| {
                let mut env = scope.env.child();
                for (name, &value) in &scope.overrides {
                    env.insert(name.clone(), value);
                }
                constant(expr, None, &mut |name| {
                    resolve(name, defs, &mut env, seed.named(""))
                })
            })?;
        }
        let defines = |name: &str| defs.contains_key(name) || scope.overrides.contains_key(name);
        // An inherited process-only parameter already contains the sampled
        // dependencies of its defining scope. Only mismatch needs a new site.
        let targets = trial
            .stats
            .names()
            .filter(|k| {
                defines(k)
                    || (scope.process_values.contains_key(k)
                        && trial
                            .stats
                            .laws(k)
                            .is_some_and(|laws| laws.mismatch.is_some()))
            })
            .collect::<Vec<_>>();
        // Inherit device samples and process-only aliases lazily. Only local
        // declarations, overrides and fresh mismatch sites need rebinding.
        let mut inherited = scope.env.child();
        let mut process_values = scope.process_values.child();
        for name in targets
            .iter()
            .copied()
            .chain(defs.keys())
            .chain(scope.overrides.keys())
        {
            inherited.hide(name);
            process_values.hide(name);
        }
        let binder = |env, inherited, draw_mismatch: bool| Bindings {
            expressions: &scope.expressions,
            defs,
            env,
            inherited,
            overrides: &scope.overrides,
            process_args: &scope.process_args,
            process: &scope.process_values,
            coefficient_samples: None,
            key: seed,
            path: &scope.path,
            trial,
            draw_process: trial.variation != Variation::Mismatch,
            mismatch_multiplier: draw_mismatch
                .then(|| scope.multiplier * scope.pending_m.as_ref().map_or(1., |m| m.value)),
            active: Default::default(),
        };
        let mut devices = binder(
            ProcessValues::default(),
            Some(inherited),
            trial.variation != Variation::Process,
        );
        let mut process = binder(process_values, None, false);
        if scope.path.is_empty() {
            // Mismatch-only coefficients see nominal values. Do not reuse
            // those evaluations as centers for mismatch-dependent definitions.
            let mut nominal = binder(ProcessValues::default(), None, false);
            let coefficients = if trial.variation == Variation::Mismatch {
                &mut nominal
            } else {
                &mut process
            };
            trial.bind_mismatch(|expr| {
                constant(expr, None, &mut |name| Ok(coefficients.get(name)?.value))
            })?;
            if trial.variation != Variation::Mismatch {
                devices.coefficient_samples = Some(process.env.clone());
            }
        }
        Ok(Self {
            targets,
            devices,
            process,
        })
    }

    // Guards and LIST operands may themselves select a correlation coefficient.
    // Wait for a varied dependency before binding the statistical model.
    pub(super) fn varied(
        samples: &mut Option<Self>,
        name: &str,
        scope: &'a Scope,
        defs: &'a Defs,
        seed: DrawKey<'a>,
        trial: &'a Trial<'a>,
    ) -> Result<Option<f64>> {
        if trial.stats.laws(name).is_none() {
            return Ok(None);
        }
        let bindings = match samples {
            Some(bindings) => bindings,
            None => samples.insert(Self::new(scope, defs, seed, trial)?),
        };
        Ok(Some(bindings.devices.get(name)?.value))
    }
}

impl Expansion<'_> {
    pub(super) fn check_statistics(&self) -> Result<()> {
        if let Some(trial) = self.statistics {
            for (path, names) in trial.required().iter() {
                for (name, origin) in names {
                    if !self
                        .bound_devices
                        .get(path)
                        .is_some_and(|bound| bound.contains(name))
                    {
                        return Err(format!(
                            "{origin}: correlate dev={path} has no bound mismatch parameter {name}"
                        )
                        .into());
                    }
                }
            }
            if let Some(name) = trial
                .stats
                .names()
                .find(|k| !self.bound_statistics.contains(*k))
            {
                return Err(format!("undefined statistical parameter {name}").into());
            }
        }
        Ok(())
    }

    pub(super) fn bind_statistics(
        &mut self,
        scope: &mut Scope,
        defs: &Defs,
        trial: &Trial,
        parent: Option<&str>,
    ) -> Result<()> {
        // Only the selected scope can bind shared cutoffs. A predicate
        // may still be about to shadow an inherited limit.
        // A sweep coordinate and an unvaried constant definition stay fixed
        // across rejection retries. A call argument can depend on a draw.
        let defines = |name: &str| defs.contains_key(name) || scope.overrides.contains_key(name);
        trial.bind_cutoffs(&scope.path, parent, defines, |expr, inherited| {
            let root = scope.path.is_empty();
            if !root {
                if let Ok(Expr::Name(name)) = Expr::parse(expr) {
                    if !defines(&name) {
                        return inherited;
                    }
                }
            }
            // Follow aliases and arithmetic in the defining scope. Only
            // top-level overrides (sweep coordinates) are fixed across retries.
            let mut env = ScopedEnv::from(&scope.overrides);
            constant(expr, None, &mut |name| {
                resolve_with(
                    name,
                    defs,
                    &mut env,
                    self.seed.named(&scope.path),
                    &mut |key| {
                        if trial.stats.laws(key).is_some()
                            || (!root
                                && (scope.overrides.contains_key(key) || !defs.contains_key(key)))
                        {
                            return Err("candidate-dependent cutoff".into());
                        }
                        Ok(None)
                    },
                )
            })
            .ok()
        });
        let TrialBindings {
            targets,
            mut devices,
            mut process,
        } = TrialBindings::new(scope, defs, self.seed, trial)?;
        if trial.required().contains_key(&scope.path) {
            self.bound_devices
                .entry(scope.path.clone())
                .or_default()
                .extend(targets.iter().map(|n| (*n).clone()));
        }
        let mut sampled = Env::new();
        for name in &targets {
            let binding = devices.get(name)?;
            sampled.insert((*name).clone(), binding.value);
            // A process-only target has no mismatch of its own to strip.
            // Recomputing it with nominal dependencies would lose the
            // defining instance's sample when a child forwards an alias.
            if trial.stats.laws(name).unwrap().mismatch.is_none() {
                process.env.insert((*name).clone(), Ok(binding));
            }
            self.bound_statistics.insert((*name).clone());
        }
        trial.check_unbound_cutoffs(&scope.path, self.seed, &sampled, |expr| {
            constant(expr, None, &mut |key| Ok(devices.get(key)?.value)).ok()
        })?;
        for name in targets
            .into_iter()
            .chain(defs.keys())
            .chain(scope.overrides.keys())
        {
            // get caches both the value and any deferred evaluation error.
            let _ = process.get(name);
        }
        scope.process_values = process.env;
        scope.overrides.extend(sampled);
        Ok(())
    }
}

// Structural selection happens before hierarchy expansion. Use the same
// trial and draw identities as render(), but expose only coordinates and
// varied bindings so derived parameters follow the selected declarations.
pub(crate) fn sampled_overrides(
    defaults: &Defs,
    coordinates: &Env,
    seed: DrawKey,
    trial: &Trial,
) -> Result<Env> {
    let mut scope = Scope::point(coordinates.clone());
    let mut expansion = Expansion {
        seed,
        ..Default::default()
    };
    expansion.bind_statistics(&mut scope, defaults, trial, None)?;
    Ok(scope.overrides)
}

pub(crate) fn sample_hierarchy<'a>(
    layout: &'a crate::spectre::sampling::Hierarchy,
    coordinates: Env,
    key: DrawKey<'a>,
    trial: Option<&'a Trial<'a>>,
    inputs: &mut BTreeSet<PathBuf>,
) -> Result<(Vec<SpiceLine>, Replay<'a>, SpiceWindings)> {
    let (mut root, _) = Block::spectre_root(&layout.lines)?;
    root.swaps.clone_from(&layout.swaps);
    root.deferred_views = layout.deferred_views.as_deref();
    let mut expansion = Expansion {
        seed: key,
        statistics: trial,
        hierarchy_warnings: layout.warnings.as_deref(),
        spectre_hierarchy: Some(Replay::new(layout)),
        pending_network: layout.network.as_deref(),
        ..Default::default()
    };
    root.parameter_temp = coordinates.contains_key("temp")
        && root.params.spice_temp(expansion.spectre_hierarchy.as_ref())
        && layout.selects_temp_parameter();
    let mut out = Vec::new();
    expansion.render(&root, &[], Scope::point(coordinates), &mut out)?;
    if let Some(pins) = expansion.pins.take() {
        pins.finish()?;
    }
    expansion.check_statistics()?;
    inputs.append(&mut expansion.inputs);
    let windings = SpiceWindings {
        multipliers: expansion.winding_multipliers,
        nominals: expansion.rf.sensitivity_nominals,
    };
    Ok((out, expansion.spectre_hierarchy.unwrap(), windings))
}
