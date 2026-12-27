use super::*;

impl Report<'_> {
    pub fn markdown(&self) -> String {
        let p = self.plan;
        let reference = &p.cases[p.reference];
        let analysis = if p.rf() { "RF" } else { "Transient" };
        let mut out = format!("# {analysis} comparison\n\nReference **{} ({}T)**. {SCOPE} Thread counts are requested or declared.\n\n",
            reference.name, reference.threads);
        if p.profile {
            out.push_str("Zams wall times include profiling.\n\n");
        }
        if p.cases.iter().any(|c| matches!(c.adapter, Adapter::Import)) {
            out.push_str("Imported waveforms are accuracy-only.\n\n");
        }
        writeln!(out, "Suite `{}`.\n", p.suite).unwrap();
        out.push_str("Paired × is the median reference/candidate time ratio. ");
        if p.rf() {
            out.push_str("All 200 log-spaced frequencies from 10 MHz to 20 GHz and every result column must match bit for bit.\n\n");
        } else {
            out.push_str("Errors are worst across runs. RMS is time-weighted. Δ is the largest absolute crossing shift.\n\n");
        }
        if let Some(mode) = &p.zams_sparse_lu_mode {
            writeln!(out, "- zams_sparse_lu_mode `{mode}`").unwrap();
        }
        for (key, value) in &self.host {
            let value = value.replace(['\n', '\r', '`'], " ");
            writeln!(out, "- {key} `{value}`").unwrap();
        }
        for (case, binary) in &self.binaries {
            let p = &binary.provenance;
            write!(
                out,
                "- {case} SHA-256 `{}` (measured locally)",
                binary.sha256
            )
            .unwrap();
            if let Some(version) = &p.engine_version {
                write!(out, " `{}`", cell(version)).unwrap();
            }
            if let Some(sha) = &p.engine_commit {
                write!(out, " commit `{sha}`").unwrap();
            }
            out.push('\n');
            for patch in &p.applied_patches {
                writeln!(
                    out,
                    "  - Patch `{}` SHA-256 `{}`",
                    cell(&patch.name),
                    patch.sha256
                )
                .unwrap();
            }
        }
        out.push_str("\nMeasured solve_only_s and e2e_s are medians in seconds. A dash means unavailable. Paired ratios and wall statistics use end-to-end times.\n");
        if p.cases
            .iter()
            .any(|c| matches!(c.adapter, Adapter::Ngspice(..)))
        {
            out.push_str("\nngspice trantime covers transient stepping after initialization. Zams solve_ns includes solver initialization when profiled.\n");
        }
        for (signals, rows) in &self.boards {
            writeln!(out, "\n## {}\n", signals.workload.spec().0).unwrap();
            if let Some(hash) = &signals.deck_sha256 {
                writeln!(out, "Deck SHA-256 `{hash}`\n").unwrap();
            }
            if let Workload::PexMesh(mesh) = signals.workload {
                let tight = mesh.tight();
                writeln!(out, "Seed {}. Timed deck `reltol={:e} abstol={:e}`. Errors use a separate tight cx (1T) run at `reltol={:e} abstol={:e}`, deck SHA-256 `{}`.\n",
                    mesh.seed, mesh.reltol, mesh.abstol, tight.reltol, tight.abstol,
                    signals.reference_sha256.as_deref().unwrap()).unwrap();
            }
            self.table(&mut out, signals, rows);
        }
        self.regime_table(&mut out);
        if !p.published.is_empty() {
            out.push_str("\n## Published comparisons\n\nExcluded from all measurements, ratios and gates.\n\n| Name | Workload | solve_only_s | e2e_s | Origin | Source | Note |\n|---|---|---:|---:|---|---|---|\n");
            for q in &p.published {
                if let MeasurementOrigin::PublishedQuoted { source, note } = &q.provenance.origin {
                    writeln!(
                        out,
                        "| {} | {} | {} | {} | {} | {} | {} |",
                        cell(&q.name),
                        cell(&q.workload),
                        display_seconds(q.solve_only_s),
                        display_seconds(q.e2e_s),
                        provenance::QUOTED,
                        cell(source),
                        cell(note)
                    )
                    .unwrap();
                }
            }
        }
        if p.baseline_json.is_some() {
            self.delta_table(&mut out);
        }
        out
    }

    fn delta_table(&self, out: &mut String) {
        out.push_str("\n## A/B Delta Summary\n\nA is the baseline. B is this run. Speedup measures throughput gain. Regression measures the increase in median wall time. Error changes are B − A.\n\n");
        if let Some(max) = self.plan.max_regression_pct {
            writeln!(out, "All timed rows passed the {max}% regression limit.").unwrap();
        }
        if self.plan.rf() {
            out.push_str("| Workload | Case | A ms | B ms | Speedup % | Regression % |\n|---|---|---:|---:|---:|---:|\n");
        } else {
            writeln!(
                out,
                "Largest absolute change in peak error was {} mV.\n",
                display_error(self.max_accuracy_delta_mv())
            )
            .unwrap();
            out.push_str("| Workload | Case | A ms | B ms | Speedup % | Regression % | Δ max mV | Δ RMS mV | Δ max ps |\n\
                      |---|---|---:|---:|---:|---:|---:|---:|---:|\n");
        }
        for d in &self.deltas {
            let timing = d.timing.as_ref().map_or_else(
                || "— | — | — | —".into(),
                |t| {
                    format!(
                        "{:.3} | {:.3} | {:+.2} | {:+.2}",
                        t.baseline_ms, t.current_ms, t.speedup_pct, t.regression_pct
                    )
                },
            );
            if self.plan.rf() {
                writeln!(out, "| {} | {} | {timing} |", d.workload, d.name).unwrap();
                continue;
            }
            writeln!(
                out,
                "| {} | {} | {timing} | {} | {} | {} |",
                d.workload,
                d.name,
                display_error(d.peak_mv),
                display_error(d.rms_mv),
                d.crossing_ps.map_or_else(|| "—".into(), display_error)
            )
            .unwrap();
        }
    }

    fn table(&self, out: &mut String, signals: &Signals, rows: &[Row]) {
        let p = self.plan;
        let probe = signals.probe.replace('|', "\\|").replace('`', "&#96;");
        if p.rf() {
            writeln!(out, "{probe}.\n").unwrap();
            if let Some(gain) = rows[p.reference].s21 {
                writeln!(
                    out,
                    "Mid-band |S21| {:.9}, peak |S21| {:.9} at {:.6} MHz.\n",
                    gain.midband,
                    gain.peak,
                    gain.peak_hz / 1e6
                )
                .unwrap();
            }
            out.push_str("| Case | Threads | Runs | Median ms | IQR ms | Paired × | Bit parity | Gate |\n|---|---:|---:|---:|---:|---:|---|---|\n");
        } else {
            writeln!(
                out,
                "Probe `{probe}` at {} V. Limits are {} mV peak, {} mV RMS and {} ps.\n",
                signals.threshold,
                p.limits.peak_mv,
                p.limits.rms_mv,
                p.limits.crossing_ps.unwrap_or_default()
            )
            .unwrap();
            out.push_str("| Case | Threads | Runs | Median ms | IQR ms | Paired × | Max mV | RMS mV | Max Δ ps | Codes | Bit parity | Gate | solve_only_s | e2e_s |\n\
                      |---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---:|\n");
        }
        for (case, row) in p.cases.iter().zip(rows) {
            let wall = row.wall().map_or_else(
                || "— | —".into(),
                |s| format!("{:.3} | {:.3}", s.median, s.q3 - s.q1),
            );
            let ratio = row
                .speedup()
                .map_or_else(|| "—".into(), |s| format!("{:.3}", s.median));
            let a = row.accuracy;
            let gate = a.gate(&p.limits);
            if p.rf() {
                writeln!(
                    out,
                    "| {} | {} | {} | {wall} | {ratio} | {} | {gate} |",
                    case.name,
                    case.threads,
                    row.wall_ns.len(),
                    self.parity(case).as_deref().unwrap_or("—")
                )
                .unwrap();
                continue;
            }
            let ps = a.crossing_ps.map_or_else(|| "—".into(), display_error);
            let name = match case.adapter {
                Adapter::Import => format!("{} (import)", case.name),
                _ => case.name.clone(),
            };
            writeln!(
                out,
                "| {name} | {} | {} | {wall} | {ratio} | {} | {} | {ps} | {} | {} | {gate} | {} | {} |",
                case.threads,
                row.wall_ns.len(),
                display_error(a.peak_mv),
                display_error(a.rms_mv),
                row.codes().as_deref().unwrap_or("—"),
                self.parity(case).as_deref().unwrap_or("—"),
                display_seconds(row.solve_only_s()),
                display_seconds(row.e2e_s())
            )
            .unwrap();
        }
        if let Workload::K7c(_, noise) = signals.workload {
            if !noise.args().is_empty() {
                writeln!(out, "\nNoise options `{}`. V13-2 requires serial resistor draws to take at least 10% of solve time.\n", noise.args().join(" ")).unwrap();
                for (case, row) in p.cases.iter().zip(rows) {
                    if let Some(peak) = row.flicker_peak_uv {
                        writeln!(
                            out,
                            "- {} peak clocked KF difference {peak:.3} µV",
                            case.name
                        )
                        .unwrap();
                    }
                    let result = row.draw_pct().map_or_else(
                        || "unavailable".into(),
                        |pct| {
                            format!(
                                "{pct:.3}% ({})",
                                if pct >= 10. { "met" } else { "below threshold" }
                            )
                        },
                    );
                    writeln!(out, "- {} measured share {result}", case.name).unwrap();
                }
            }
        }
        if signals.workload == crate::Workload::Grid {
            out.push_str("\nPeak and RMS errors include both `v(out)` and `v(bounce)`.\n\n");
            for (case, row) in p.cases.iter().zip(rows) {
                if let Some(g) = row.accuracy.grid {
                    writeln!(
                        out,
                        "- {} measured {:.4} mV worst IR drop and {:.4} mV peak ground bounce.",
                        case.name, g.drop_mv, g.bounce_mv
                    )
                    .unwrap();
                }
            }
        }
        if p.profile {
            out.push_str("\n### Zams profile medians (ms)\n\n| Case | Parse | Model load | Qualify | Build | Solve |\n|---|---:|---:|---:|---:|---:|\n");
            for (case, row) in p
                .cases
                .iter()
                .zip(rows)
                .filter(|(_, r)| !r.profiles.is_empty())
            {
                write!(out, "| {} |", case.name).unwrap();
                for i in 0..STAGES.len() {
                    let stats = Stats::of(row.profiles.iter().map(|v| v[i] as f64 * 1e-6)).unwrap();
                    write!(out, " {:.6} |", stats.median).unwrap();
                }
                out.push('\n');
            }
        }
    }
}

fn cell(value: &str) -> String {
    value.replace(['\n', '\r', '`'], " ").replace('|', "\\|")
}

fn display_seconds(value: Option<f64>) -> String {
    value.map_or_else(|| "—".into(), |v| v.to_string())
}

fn display_error(value: f64) -> String {
    if value == 0.0 {
        "0".into()
    } else if value.abs() < 0.001 {
        format!("{value:.3e}")
    } else {
        format!("{value:.4}")
    }
}
