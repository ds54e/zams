//! Output policy shared by adjoint and mismatch tables only.
use super::{write_numbers, Table};
use std::fmt::Write as _;
use zams_solve::AcMismatchPolar;

#[path = "campaign_rank.rs"]
pub(crate) mod campaign_rank;

use campaign_rank::{RankSpec, RankStatus, Ranking};

pub(super) struct DeviceRank {
    pub spec: RankSpec,
    pub owners: Vec<Option<String>>,
}

impl DeviceRank {
    pub fn parse(probe: &str) -> crate::Result<Option<(Self, &str)>> {
        let Some(args) = probe.strip_prefix("rank(") else {
            return Ok(None);
        };
        let usage = "expected rank(spec,corner,sigma_mc,n_runs,probe)";
        let fields = crate::front::comma_list(args.strip_suffix(')').ok_or(usage)?)?;
        let [name, corner, sigma, runs, output] = fields.as_slice() else {
            return Err(usage.into());
        };
        let spec = RankSpec {
            spec_name: name.trim().to_owned(),
            corner: corner.trim().to_owned(),
            campaign_sigma: sigma.trim().parse()?,
            n_runs: runs.trim().parse()?,
        };
        Ok(Some((
            Self {
                spec,
                owners: Vec::new(),
            },
            output.trim(),
        )))
    }

    pub fn rank(&self, variance: f64, terms: impl Iterator<Item = f64>) -> Ranking {
        self.spec.rank(
            variance,
            self.owners.iter().map(Option::as_deref).zip(terms),
        )
    }

    pub fn columns(table: &mut Table, axes: &[&str]) -> crate::Result<()> {
        table.columns(
            axes.iter()
                .copied()
                .chain([
                    "spec_name",
                    "corner",
                    "device_path",
                    "signed_share",
                    "cumulative_share",
                    "sigma_contribution",
                    "status",
                    "reason",
                    "adjoint_sigma",
                    "campaign_sigma",
                    "threshold",
                ])
                .map(str::to_owned),
        )
    }

    pub fn emit(&self, table: &mut Table, result: Ranking) {
        if let Some((_, last)) = &mut table.campaign_rank {
            *last = Some(result);
            return;
        }
        let json = table.json;
        let quote = |text: &str| super::hb::quoted(text, json);
        let missing = table.missing();
        let (status, reason, comparison) = match result.status {
            RankStatus::Ranked => ("ranked", missing.to_owned(), [None; 3]),
            RankStatus::Nonlinear {
                adjoint_sigma,
                campaign_sigma,
                threshold,
            } => (
                "nonlinear",
                missing.to_owned(),
                [adjoint_sigma, campaign_sigma, threshold].map(Some),
            ),
            RankStatus::Unranked { reason } => ("unranked", quote(&reason), [None; 3]),
        };
        let status = quote(status);
        if result.rows.is_empty() {
            let name = quote(&self.spec.spec_name);
            let corner = quote(&self.spec.corner);
            table.screening_row(
                format_args!(
                    "{name},{corner},{missing},{missing},{missing},{missing},{status},{reason}"
                ),
                comparison,
            );
        }
        for row in result
            .rows
            .iter()
            .take(table.screening_limit.unwrap_or(usize::MAX))
        {
            let name = quote(&row.spec_name);
            let corner = quote(&row.corner);
            let path = quote(&row.device_path);
            let values = table.screening_fields(
                [
                    row.signed_share,
                    row.cumulative_share,
                    row.sigma_contribution,
                ]
                .map(Some),
            );
            table.screening_row(
                format_args!("{name},{corner},{path},{values},{status},{reason}"),
                comparison,
            );
        }
    }
}

// Canonicalize only exact zeros. Keep the solver's signed inputs intact for
// phase calculations and let Display round-trip every other finite value.
fn value(x: f64) -> Option<f64> {
    x.is_finite().then_some(if x == 0. { 0. } else { x })
}

pub(super) fn polar(p: Option<AcMismatchPolar>) -> [Option<f64>; 3] {
    p.map_or([None; 3], |p| [p.magnitude, p.db, p.phase_deg].map(Some))
}

impl Table {
    // Fields before the draw/parameter label, shared by a group of rows.
    pub(super) fn screening_fields(&self, fields: impl IntoIterator<Item = Option<f64>>) -> String {
        let mut out = String::new();
        write_numbers(
            &mut out,
            fields.into_iter().map(|x| x.and_then(value)),
            self.missing(),
        );
        out
    }

    pub(super) fn screening_row(
        &mut self,
        prefix: std::fmt::Arguments<'_>,
        fields: impl IntoIterator<Item = Option<f64>>,
    ) {
        let missing = self.missing();
        self.row_with(|out| {
            write!(out, "{prefix},").unwrap();
            write_numbers(out, fields.into_iter().map(|x| x.and_then(value)), missing);
        });
    }

    // Rank only after projection and reduction. Stable ties retain the original
    // draw/parameter order and unavailable scores sort after all finite ones.
    pub(super) fn contributors<T>(
        &self,
        mut rows: impl Iterator<Item = T>,
        score: impl Fn(&T) -> f64,
    ) -> impl Iterator<Item = T> {
        // The default path streams rows without computing ranking keys.
        let mut ranked = Vec::new();
        if let Some(limit) = self.screening_limit {
            ranked.extend(
                rows.by_ref()
                    .map(|row| (value(score(&row).abs()).unwrap_or(-1.), row)),
            );
            ranked.sort_by(|a, b| b.0.total_cmp(&a.0));
            ranked.truncate(limit);
        }
        ranked.into_iter().map(|(_, row)| row).chain(rows)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_zero_and_missing_cells_preserve_adjacent_floats() {
        for json in [false, true] {
            let mut table = Table {
                json,
                ..Table::default()
            };
            let fields = [-0., 0., f64::NAN, f64::INFINITY, f64::NEG_INFINITY].map(Some);
            let expected = if json { "0,0,null,null,null" } else { "0,0,,," };
            assert_eq!(table.screening_fields(fields), expected);
            table.screening_row(format_args!(r#""-0""#), fields);
            let row = format!(r#""-0",{expected}"#);
            assert_eq!(
                table.rows,
                if json {
                    format!("[{row}]\n")
                } else {
                    format!("{row}\n")
                }
            );
            let finite = [
                -f64::from_bits(1),
                f64::from_bits(1),
                1.,
                1_f64.next_up(),
                f64::MAX,
            ];
            let text = table.screening_fields(finite.map(Some));
            assert_eq!(
                text.split(',')
                    .map(|v| v.parse::<f64>().unwrap().to_bits())
                    .collect::<Vec<_>>(),
                finite.map(f64::to_bits)
            );
        }
    }

    #[test]
    fn ranked_shares_keep_sign_ties_and_missing_scores_last() {
        let scores = [
            f64::NAN,
            -0.,
            0.,
            -2.,
            2.,
            f64::NEG_INFINITY,
            2_f64.next_up(),
        ];
        let table = Table {
            screening_limit: Some(6),
            ..Table::default()
        };
        assert_eq!(
            table
                .contributors(0..scores.len(), |&i| scores[i])
                .collect::<Vec<_>>(),
            [6, 3, 4, 1, 2, 0]
        );
    }
}
