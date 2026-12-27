use super::{diff::Change, Layout, Result};
use crate::{
    json_number,
    outcome::{self, Check},
    quoted, Exit,
};
use std::{collections::BTreeMap, io::Write};

#[derive(Default)]
struct Delta {
    r: f64,
    c: f64,
    cc: f64,
    metric: f64,
}

impl Delta {
    fn add(&mut self, kind: &str, value: f64, metric: f64) {
        match kind {
            "R" => self.r += value,
            "C_cc" => self.cc += value,
            _ => self.c += value,
        }
        self.metric += metric;
    }

    fn fields(&self) -> Result<String> {
        if ![self.r, self.c, self.cc, self.metric]
            .into_iter()
            .all(f64::is_finite)
        {
            return Err("unrepresentable ECO difference".into());
        }
        Ok(format!(
            r#""delta_r":{},"delta_c":{},"delta_cc":{},"delta_metric":{}"#,
            self.r, self.c, self.cc, self.metric
        ))
    }
}

fn status(old: bool, new: bool) -> &'static str {
    match (old, new) {
        (false, _) => "added",
        (_, false) => "removed",
        _ => "modified",
    }
}

fn location(xy: Option<[f64; 2]>, layer: Option<&str>, fields: String) -> String {
    let coord = xy.map_or_else(|| "null".into(), |[x, y]| format!("[{x},{y}]"));
    let layer = layer.map_or_else(|| "null".into(), quoted);
    format!(r#""coord":{coord},{fields},"layer":{layer}"#)
}

pub(super) fn publish(
    metric: &str,
    old: &Layout,
    new: &Layout,
    edits: &[Change],
    replay: &[f64],
    after: f64,
) -> Result<()> {
    let before = replay[0];
    let replay_all = replay[edits.len()];
    let total = after - before;
    // The ordered steps telescope on the old host. Subtract the endpoints
    // directly so rounding in per-net subtotals cannot create a residual.
    let sum = replay_all - before;
    let residual = after - replay_all;
    if ![total, sum, residual].into_iter().all(f64::is_finite) {
        return Err("unrepresentable ECO difference".into());
    }
    let mut totals = BTreeMap::<&str, Delta>::new();
    let mut segments = Vec::new();
    for (i, edit) in edits.iter().enumerate() {
        let a = edit.old.map(|j| old.map.records[j].nominal_value);
        let b = edit.new.map(|j| new.map.records[j].nominal_value);
        let value = b.unwrap_or_default() - a.unwrap_or_default();
        let change = replay[i + 1] - replay[i];
        // A mirrored coupling has already been deduplicated by the importer.
        // Charge it once to its owning D_NET, retaining the other plate by name.
        totals
            .entry(&edit.net)
            .or_default()
            .add(edit.kind, value, change);
        let mut delta = Delta::default();
        delta.add(edit.kind, value, change);
        let (source, index) = match edit.new {
            Some(j) => (new, j),
            None => (old, edit.old.unwrap()),
        };
        let p = &source.map.records[index];
        let site = source.map.segment_location(p);
        let fields = format!(
            r#""net":{},"segment_id":{},"kind":{},"aggressor_net":{},"status":"{}","step":{},"metric_before":{},"metric_after":{},"old_value":{},"new_value":{},{},{},"source_file":{},"line":{},"nodes":{}"#,
            quoted(&edit.net),
            quoted(edit.segment),
            quoted(edit.kind),
            p.aggressor_net
                .as_ref()
                .map_or_else(|| "null".into(), |n| quoted(&n.to_ascii_lowercase())),
            status(a.is_some(), b.is_some()),
            i + 1,
            replay[i],
            replay[i + 1],
            json_number(a),
            json_number(b),
            delta.fields()?,
            location(site.xy, site.layer, site.fields()),
            quoted(&source.map.file),
            p.line,
            source.rc.terminal_locations(p)
        );
        segments.push((edit.key(), change, fields));
    }
    let mut nets = Vec::new();
    for (name, delta) in totals {
        let existed = old.nets.contains(name);
        let exists = new.nets.contains(name);
        let map = if exists { new.map } else { old.map };
        let site = map.net_location(&[name.into()]);
        let fields = format!(
            r#""net":{},"status":"{}",{},{}"#,
            quoted(name),
            status(existed, exists),
            delta.fields()?,
            location(site.xy, site.layer, site.fields())
        );
        nets.push((name, delta.metric, fields));
    }
    let scale = replay.iter().map(|v| v.abs()).fold(after.abs(), f64::max);
    let tolerance = 64. * f64::EPSILON * scale;
    let additive = residual.abs() <= tolerance;
    let mut check = Check::new(
        "ECO residual",
        "additivity",
        if additive {
            Exit::Ok
        } else {
            Exit::Inconclusive
        },
    );
    check.value = Some(residual.abs());
    check.max = Some(tolerance);
    outcome::check(check);
    writeln!(
        outcome::stdout(),
        r#"{{"mode":"eco","attribution":"ordered_replay","metric":{},"solves":{},"old_metric":{before},"new_metric":{after},"replay_all_metric":{replay_all},"delta_metric":{total},"total_delta_metric":{total},"sum_attributed_delta":{sum},"residual":{residual},"additive":{additive},"nets":[{}],"segments":[{}]}}"#,
        quoted(metric),
        replay.len() + 1,
        ranked(nets),
        ranked(segments)
    )?;
    Ok(())
}

fn ranked<K: Ord>(mut rows: Vec<(K, f64, String)>) -> String {
    rows.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()).then_with(|| a.0.cmp(&b.0)));
    rows.into_iter()
        .enumerate()
        .map(|(i, (_, _, fields))| format!(r#"{{"rank":{},{fields}}}"#, i + 1))
        .collect::<Vec<_>>()
        .join(",")
}
