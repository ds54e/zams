use super::*;
use crate::{pex_mesh::Tier, CpuRegimeGate};

// Integer nanosecond samples have integral or half-nanosecond medians.
// Recover those units only on an exact round trip, so independent seconds
// conversions cannot push 5x or 20x over a boundary. Keep finer phase data.
fn gap(left: f64, right: f64) -> f64 {
    let [a, b] = [left, right].map(|s| (s * 2e9).round());
    if a / 2e9 == left && b / 2e9 == right {
        a / b
    } else {
        left / right
    }
}

pub(super) struct Comparison<'a> {
    zams: &'a str,
    peer: &'a str,
    basis: &'static str,
    gap_x: f64,
    rms_uv: f64,
    verdict: Option<CpuRegimeGate>,
}

impl Comparison<'_> {
    pub(super) fn json(&self) -> String {
        object(&[
            ("workload", quote(Tier::Large.id())),
            ("threads", "16".into()),
            ("zams", quote(self.zams)),
            ("peer", quote(self.peer)),
            ("basis", quote(self.basis)),
            ("gap_x", self.gap_x.to_string()),
            ("worst_rms_uv", self.rms_uv.to_string()),
            ("verdict", optional(self.verdict.map(|v| quote(v.as_str())))),
        ])
    }
}

impl Report<'_> {
    pub(super) fn regimes(&self) -> Vec<Comparison<'_>> {
        let mut comparisons = Vec::new();
        for (signals, rows) in &self.boards {
            if !matches!(signals.workload, Workload::PexMesh(m) if m.tier == Tier::Large) {
                continue;
            }
            // Only native local runs share a known worker budget and deck.
            let cases = self
                .plan
                .cases
                .iter()
                .zip(rows)
                .filter(|(c, _)| c.threads == 16);
            for (zams, a) in cases
                .clone()
                .filter(|(c, _)| matches!(c.adapter, Adapter::Zams(_)))
            {
                for (peer, b) in cases
                    .clone()
                    .filter(|(c, _)| matches!(c.adapter, Adapter::Ngspice(..)))
                {
                    let rms_uv = a.accuracy.rms_mv.max(b.accuracy.rms_mv) * 1e3;
                    for (basis, left, right) in [
                        ("e2e_s", a.e2e_s(), b.e2e_s()),
                        ("solve_only_s", a.solve_only_s(), b.solve_only_s()),
                    ] {
                        let (Some(left), Some(right)) = (left, right) else {
                            continue;
                        };
                        let gap_x = gap(left, right);
                        if gap_x.is_finite() && gap_x > 0. {
                            comparisons.push(Comparison {
                                zams: &zams.name,
                                peer: &peer.name,
                                basis,
                                gap_x,
                                rms_uv,
                                verdict: CpuRegimeGate::evaluate(gap_x, rms_uv),
                            });
                        }
                    }
                }
            }
        }
        comparisons
    }

    pub(super) fn regime_table(&self, out: &mut String) {
        let comparisons = self.regimes();
        if comparisons.is_empty() {
            return;
        }
        out.push_str("\n## Large mesh CPU regime (16T)\n\nGap is median Zams time divided by median peer time. Both waveforms must match tight cx within 17 µV RMS.\n\n| Zams | Peer | Basis | Gap × | Worst RMS µV | Verdict |\n|---|---|---|---:|---:|---|\n");
        for c in comparisons {
            writeln!(
                out,
                "| {} | {} | {} | {:.4} | {:.4} | {} |",
                c.zams,
                c.peer,
                c.basis,
                c.gap_x,
                c.rms_uv,
                c.verdict
                    .map_or("withheld (RMS above 17 µV)", CpuRegimeGate::as_str)
            )
            .unwrap();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pex_mesh::Mesh;

    #[test]
    fn exact_e2e_boundaries_ignore_other_threads_and_absent_phases() {
        let args = "--suite pex_mesh --mesh-tiers large --zams sim --presets cx \
                    --threads 1,16 --ngspice-47 ng --ngspice-modes klu";
        let plan = Plan::parse(args.split_whitespace().map(String::from)).unwrap();
        let signals = Signals::new(Workload::PexMesh(Mesh {
            tier: Tier::Large,
            ..Mesh::default()
        }));
        for (multiple, band) in [
            (5, CpuRegimeGate::Competitive),
            (20, CpuRegimeGate::SolverTrackResponse),
        ] {
            // In floating-point seconds, 0.0050001 / 0.00100002 rounds above 5.
            let rows = [1, multiple * 1_000_020, 1, 1_000_020].map(|ns| Row {
                wall_ns: vec![ns],
                solve_only_s: vec![None],
                ..Row::default()
            });
            let mut report = Report {
                plan: &plan,
                boards: vec![(signals.clone(), rows.into())],
                binaries: Default::default(),
                host: vec![],
                deltas: vec![],
            };
            let gates = report.regimes();
            assert_eq!(gates.len(), 1);
            assert_eq!(gates[0].basis, "e2e_s");
            assert_eq!(gates[0].verdict, Some(band));
            for row in &mut report.boards[0].1 {
                row.solve_only_s = vec![row.e2e_s()];
            }
            let gates = report.regimes();
            assert_eq!(gates.len(), 2);
            assert_eq!(gates[1].basis, "solve_only_s");
            assert_eq!(gates[1].verdict, Some(band));
        }
        assert!(gap(0.0050001_f64.next_up(), 0.00100002) > 5.);
    }
}
