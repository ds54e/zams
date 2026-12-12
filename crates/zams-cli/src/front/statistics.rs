use super::*;

// An alias can be defined at the sampled device value but singular at its
// process-only nominal. Report that error only if a call uses the alias.
pub(super) type ProcessValues = BTreeMap<String, std::result::Result<f64, String>>;

impl Scope {
    pub(super) fn call_argument(
        &self,
        formal: &str,
        rhs: &str,
        key: DrawKey,
    ) -> Result<(f64, bool)> {
        let expr = Expr::parse_with_seed(rhs, Some(key))?;
        let forwarded =
            matches!(&expr, Expr::Name(k) if k == formal && self.process_values.contains_key(k));
        let value = eval_constant(expr, rhs, &mut |k| match self.process_values.get(k) {
            Some(value) => Ok(value.clone()?),
            None => lookup(&self.env, k),
        })?;
        Ok((value, forwarded))
    }
}

// Resolve varied definitions before their dependents, including forward
// references. Local parameters and call-site overrides supply the nominal
// value in their scope. Inherited targets start from the shared process draw.
struct Bindings<'a> {
    defs: &'a Defs,
    env: ProcessValues,
    overrides: &'a Env,
    process_args: &'a BTreeSet<String>,
    process: &'a ProcessValues,
    key: DrawKey<'a>,
    path: &'a str,
    trial: &'a Trial<'a>,
    draw_process: bool,
    draw_mismatch: bool,
    active: BTreeSet<String>,
}
impl Bindings<'_> {
    fn get(&mut self, name: &str) -> Result<f64> {
        if let Some(v) = self.env.get(name) {
            return Ok(v.clone()?);
        }
        if !self.active.insert(name.into()) {
            return Err(format!("circular statistical parameter dependency at {name}").into());
        }
        let value = self.evaluate(name);
        self.active.remove(name);
        self.env.insert(
            name.into(),
            value.as_ref().copied().map_err(ToString::to_string),
        );
        value
    }

    fn evaluate(&mut self, name: &str) -> Result<f64> {
        let needs_process = !self.process_args.contains(name)
            && (self.overrides.contains_key(name) || self.defs.contains_key(name));
        let nominal = if let Some(&v) = self.overrides.get(name) {
            v
        } else if let Some(rhs) = self.defs.get(name) {
            constant(rhs, Some(self.key.named(self.path).named(name)), &mut |k| {
                self.get(k)
            })?
        } else if let Some(v) = self.process.get(name) {
            v.clone()?
        } else {
            lookup(&Env::new(), name)?
        };
        let mut x = nominal;
        if let Some(laws) = self.trial.stats.laws(name) {
            let key = self.key;
            let path = self.path;
            let trial = self.trial;
            let draw_process = self.draw_process && needs_process;
            let draw_mismatch = self.draw_mismatch;
            let mut width = |rhs: &str| constant(rhs, None, &mut |k| self.get(k));
            if let Some(law) = laws.process.as_ref().filter(|_| draw_process) {
                x = trial.draw(name, None, law, x, key, &mut width)?;
            }
            if let Some(law) = laws.mismatch.as_ref().filter(|_| draw_mismatch) {
                x = trial.draw(name, Some(path), law, x, key, &mut width)?;
            }
        }
        Ok(x)
    }
}
impl Expansion<'_> {
    pub(super) fn check_statistics(&self) -> Result<()> {
        if let Some(trial) = self.statistics {
            for (path, names) in trial.required() {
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
    ) -> Result<()> {
        if scope.path.is_empty() {
            trial.bind_coefficients(|expr| {
                let mut env = scope.env.clone();
                env.extend(scope.overrides.clone());
                constant(expr, None, &mut |name| {
                    resolve(
                        name,
                        defs,
                        &mut env,
                        &mut BTreeSet::new(),
                        self.seed.named(""),
                    )
                })
            })?;
        }
        let targets = trial
            .stats
            .names()
            .filter(|k| {
                defs.contains_key(*k)
                    || scope.overrides.contains_key(*k)
                    || scope.process_values.contains_key(*k)
            })
            .collect::<Vec<_>>();
        if trial.required().contains_key(&scope.path) {
            self.bound_devices
                .entry(scope.path.clone())
                .or_default()
                .extend(targets.iter().map(|n| (*n).clone()));
        }
        let binder = |mut env: ProcessValues, draw_mismatch| {
            for name in targets
                .iter()
                .copied()
                .chain(defs.keys())
                .chain(scope.overrides.keys())
            {
                env.remove(name);
            }
            Bindings {
                defs,
                env,
                overrides: &scope.overrides,
                process_args: &scope.process_args,
                process: &scope.process_values,
                key: self.seed,
                path: &scope.path,
                trial,
                draw_process: trial.variation != Variation::Mismatch,
                draw_mismatch,
                active: Default::default(),
            }
        };
        // The caller needs two lexical environments. Device values include
        // mismatch. Call operands, including transitive aliases, use only the
        // shared process draw and the same keyed nominal expressions.
        let mut devices = binder(
            scope.env.iter().map(|(k, &v)| (k.clone(), Ok(v))).collect(),
            trial.variation != Variation::Process,
        );
        let mut process = binder(scope.process_values.clone(), false);
        let mut sampled = Env::new();
        for name in &targets {
            sampled.insert((*name).clone(), devices.get(name)?);
            self.bound_statistics.insert((*name).clone());
        }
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

pub(crate) fn sample_hierarchy(
    lines: &[SpiceLine],
    coordinates: Env,
    key: DrawKey,
    trial: &Trial,
) -> Result<Vec<SpiceLine>> {
    let root = Block::read(&mut lines.iter(), None)?;
    let mut expansion = Expansion {
        seed: key,
        statistics: Some(trial),
        spectre_hierarchy: true,
        ..Default::default()
    };
    let mut out = Vec::new();
    expansion.render(&root, &[], Scope::point(coordinates), &mut out)?;
    expansion.check_statistics()?;
    Ok(out)
}
