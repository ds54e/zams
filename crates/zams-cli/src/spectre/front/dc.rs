use super::{split, tokens, Declarations, Line, Master, Params};
use crate::spectre::{located, DcGrid};
use crate::Result;
use std::collections::BTreeSet;

impl Params {
    pub(in crate::spectre) fn dc_params(fields: &[&str]) -> Result<Self> {
        let mut params = Self::read(fields)?;
        params.annotate()?;
        Ok(params)
    }

    fn dc_axis(mut self, suffix: &str, operands: &mut Vec<String>) -> Result<String> {
        let mut source = self.raw("dev")?;
        zams_solve::SpiceTemplate::unescape_spectre_names(&mut source);
        if !zams_solve::SpiceTemplate::spectre_circuit_name(&source) {
            return Err(format!("invalid DC source {source}").into());
        }
        if self.0.remove("param").is_some_and(|s| s != "dc") {
            return Err("only a source dc parameter sweep is supported".into());
        }
        if self.contains("values") {
            let values = self.vector("values")?;
            self.finish()?;
            if values.is_empty() {
                return Err("empty DC sweep".into());
            }
            crate::limits::points("DC values", values.len())?;
            return Ok(format!("{source} list {}", values.join(" ")));
        }
        let (start, stop) = self.limits()?;
        if self.0.contains_key("lin") {
            let count = self.expr("lin")?;
            self.finish()?;
            operands.push(format!("lin{suffix}={count} stop{suffix}={stop}"));
            // The native .dc card binds the source and start in lexical scope.
            // Once the model operands have also been bound, replace this singleton.
            return Ok(format!("{source} {start} {start} 1"));
        }
        let step = self.expr("step")?;
        self.finish()?;
        Ok(format!("{source} {start} {stop} {step}"))
    }
}

impl Declarations {
    pub(in crate::spectre) fn shadowed_dc(&self, lines: &[Line]) -> Result<BTreeSet<usize>> {
        if let Some(&top) = self.dc_cards.iter().find(|&&i| self.scope_at[i] == 0) {
            return Ok(self
                .dc_cards
                .iter()
                .copied()
                .filter(|&i| i != top)
                .collect());
        }
        if self.dc_cards.is_empty() {
            return Ok(BTreeSet::new());
        }
        // Declarations can follow their instances. Resolve calls now that every
        // lexical master is known, before the native duplicate-analysis check.
        let mut children = vec![Vec::new(); self.scopes.len()];
        for (line, &scope) in lines.iter().zip(&self.scope_at) {
            let (cmd, args) = split(&line.text);
            let master = if line.spice && cmd.starts_with(['x', 'X']) {
                crate::front::header(args)?.0.pop()
            } else if !line.spice
                && !matches!(cmd, "subckt" | "ends" | "model" | "parameters" | "global")
            {
                super::instance_parts(&tokens(&line.text)?[1..]).map(|(_, name, _)| name.to_owned())
            } else {
                None
            };
            if let Some(Master::Cell(child)) = master.and_then(|name| self.master(scope, &name)) {
                children[scope].push(child);
            }
        }
        let mut active = BTreeSet::new();
        let mut pending = vec![0];
        while let Some(scope) = pending.pop() {
            if active.insert(scope) {
                pending.extend(&children[scope]);
            }
        }
        Ok(self
            .dc_cards
            .iter()
            .copied()
            .filter(|&i| !active.contains(&self.scope_at[i]))
            .collect())
    }

    pub(super) fn dc(&mut self, fields: &[&str], line: &Line) -> Result<String> {
        let mut p = Params::dc_params(fields)?;
        if p.contains("values") && (line.outer.is_some() || p.contains("dev2")) {
            return Err("DC values requires a single source axis".into());
        }
        let mut operands = Vec::new();
        let mut axes = Vec::new();
        if let Some((args, origin)) = line.outer.as_deref() {
            if !p.0.is_empty() {
                axes.push(p.dc_axis("", &mut operands)?);
            }
            let suffix = if axes.is_empty() { "" } else { "2" };
            let outer = (|| Params::dc_params(&tokens(args)?)?.dc_axis(suffix, &mut operands))()
                .map_err(|e| located(Some(origin), e))?;
            axes.push(outer);
        } else if p.0.is_empty() {
            return Ok(".op".into());
        } else {
            let second = [
                "dev", "param", "start", "stop", "center", "span", "lin", "step",
            ]
            .into_iter()
            .filter_map(|key| p.0.remove(&format!("{key}2")).map(|v| (key.to_owned(), v)))
            .collect();
            axes.push(p.dc_axis("", &mut operands)?);
            let outer = Params(second);
            if !outer.0.is_empty() {
                axes.push(outer.dc_axis("2", &mut operands)?);
            }
        }
        if !operands.is_empty() {
            let tag = self.grid_name("dc");
            self.grid_card = Some(format!(".model {tag} grid {}", operands.join(" ")));
            self.dc_grids.push(DcGrid {
                tag,
                top_level: self.scope == 0,
                origin: line.origin.clone(),
            });
        }
        Ok(format!(".dc {}", axes.join(" ")))
    }
}
