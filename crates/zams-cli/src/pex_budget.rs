//! Single-frequency Tian loop-gain budget at the two DC operating points.
//! The extraction is already stamped. Only the extracted Jacobians are
//! differentiated, holding bias and every other device fixed.
mod lyrdb;
#[cfg(test)]
mod tests;

use crate::{
    json_envelope::v1_header,
    pdk_install::{hex, sha256_bytes},
    quote_json as quote,
};
use std::{collections::BTreeMap, f64::consts::TAU, fmt::Write};
use zams_solve::{
    linear::Matrix,
    pex_adjoint::{PexElement, RcValue},
    pex_s1::{tian_solve, Probe, WireEdge, WireEdges},
    stb_adjoint::LoopGain,
    Complex64, Node, GROUND,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

pub struct LinearizedLoop {
    pub g: Matrix,
    pub c: Matrix,
    pub probe: Probe,
}

/// One original physical segment. Sites stay in extraction order even if
/// WireEdges reverses the terminals for the sensitivity solve.
pub struct Segment<'a> {
    pub net: &'a str,
    pub id: &'a str,
    pub layer: &'a str,
    pub aggressor: Option<&'a str>,
    pub terminals: (Node, Node),
    pub value: RcValue,
    pub sites: [Option<[f64; 2]>; 2],
}

impl Segment<'_> {
    fn kind(&self) -> &'static str {
        match self.value {
            RcValue::Ohms(_) => "R",
            RcValue::Farads(_) if [self.terminals.0, self.terminals.1].contains(&GROUND) => "C_gnd",
            RcValue::Farads(_) => "C_cc",
        }
    }

    fn nominal(&self) -> f64 {
        match self.value {
            RcValue::Ohms(r) => r,
            RcValue::Farads(c) => c,
        }
    }
}

struct Contribution<'a> {
    segment: &'a Segment<'a>,
    delta: Complex64,
    impact: f64,
}

#[derive(Default)]
struct Net {
    impact: f64,
    r_ohm: f64,
    c_gnd_f: f64,
    c_cc_f: f64,
    count: usize,
}

pub struct Budget<'a> {
    probe: &'a str,
    frequency_hz: f64,
    schematic_gain: f64,
    extracted_gain: f64,
    nets: Vec<(&'a str, Net)>,
    segments: Vec<Contribution<'a>>,
}

// ln(|T_pex| / |T_sch|). Preserve tiny relative changes near unity and
// avoid overflowing or underflowing the quotient for disparate magnitudes.
fn log_ratio(pex: f64, sch: f64) -> Option<f64> {
    if pex == 0. || sch == 0. {
        None
    } else if (pex - sch).abs() <= 0.5 * sch {
        Some(((pex - sch) / sch).ln_1p())
    } else {
        Some(pex.ln() - sch.ln())
    }
}

impl<'a> Budget<'a> {
    pub fn solve(
        probe: &'a str,
        frequency_hz: f64,
        schematic: &LinearizedLoop,
        extracted: &LinearizedLoop,
        segments: &'a [Segment<'a>],
        workers: usize,
    ) -> Result<Self> {
        if workers == 0 || segments.is_empty() {
            return Err("PEX budget requires workers and at least one wire".into());
        }
        let mut records = BTreeMap::new();
        let mut edges = Vec::with_capacity(segments.len());
        for s in segments {
            if s.net.trim().is_empty()
                || s.id.trim().is_empty()
                || s.sites.iter().flatten().flatten().any(|x| !x.is_finite())
            {
                return Err("invalid PEX segment identity or coordinates".into());
            }
            // SPEF row numbers restart for each net and RC section. Frame
            // the net so delimiters embedded in names cannot collide.
            let name = format!("{}:{}:{}:{}", s.net.len(), s.net, s.kind(), s.id);
            records.insert(name.clone(), s);
            edges.push(WireEdge {
                element: PexElement {
                    name,
                    terminals: s.terminals,
                    value: s.value,
                },
                xy: s.sites[0].or(s.sites[1]),
            });
        }
        let wires = WireEdges::new(edges)?;
        let solve = |point: &LinearizedLoop, wires: &WireEdges| {
            tian_solve(
                &point.g,
                &point.c,
                frequency_hz * TAU,
                point.probe,
                LoopGain::Tian,
                wires,
            )
        };
        // At most two independent factorizations. Never split the reduction
        // over wires, so the addition order cannot depend on the budget.
        let reference = || solve(schematic, &WireEdges::default());
        let (before, after) = if workers == 1 {
            (reference()?, solve(extracted, &wires)?)
        } else {
            std::thread::scope(|scope| -> Result<_> {
                let job = scope.spawn(reference);
                let full = solve(extracted, &wires);
                Ok((job.join().map_err(|_| "schematic solve panicked")??, full?))
            })?
        };
        let schematic_gain = before.return_ratio.abs();
        let extracted_gain = after.return_ratio.abs();
        if !schematic_gain.is_finite() || !extracted_gain.is_finite() {
            return Err("non-finite Tian gain".into());
        }

        let mut nets = BTreeMap::<_, Net>::new();
        let mut ranked = Vec::with_capacity(segments.len());
        for (wire, dt) in wires.iter().zip(after.derivatives) {
            let segment = records[&wire.element.name];
            let delta = dt * segment.nominal();
            let impact = delta.abs();
            // Count a mirrored coupling once, on its extraction owner.
            let net = nets.entry(segment.net).or_default();
            net.count += 1;
            net.impact += impact;
            let sum = match segment.value {
                RcValue::Ohms(_) => &mut net.r_ohm,
                RcValue::Farads(_) if segment.kind() == "C_gnd" => &mut net.c_gnd_f,
                RcValue::Farads(_) => &mut net.c_cc_f,
            };
            *sum += segment.nominal();
            if !sum.is_finite() || !net.impact.is_finite() {
                return Err(format!("non-finite RC budget for {}", segment.net).into());
            }
            ranked.push(Contribution {
                segment,
                delta,
                impact,
            });
        }
        ranked.sort_unstable_by(|a, b| {
            let key = |s: &Contribution<'a>| (s.segment.net, s.segment.kind(), s.segment.id);
            b.impact
                .total_cmp(&a.impact)
                .then_with(|| key(a).cmp(&key(b)))
        });
        let mut nets: Vec<_> = nets.into_iter().collect();
        nets.sort_unstable_by(|(a, x), (b, y)| y.impact.total_cmp(&x.impact).then(a.cmp(b)));
        Ok(Self {
            probe,
            frequency_hz,
            schematic_gain,
            extracted_gain,
            nets,
            segments: ranked,
        })
    }

    /// The optional CLI limit applies to this magnitude alone. k_log is
    /// computed only during serialization and has no path to a verdict.
    pub fn extracted_gain(&self) -> f64 {
        self.extracted_gain
    }

    /// Hash the exact compact UTF-8 payload object, excluding its envelope,
    /// hashes and final newline. The shortest round-trip float spelling
    /// keeps -0.0 distinct even in readers that parse -0 as an integer.
    pub fn json(&self, schematic: &[u8; 32], parasitics: &[u8; 32], passed: bool) -> String {
        let k_log = log_ratio(self.extracted_gain, self.schematic_gain)
            .map_or_else(|| "null".into(), |v| format!("{v:?}"));
        let mut payload = format!(
            r#"{{"extracted_gain":{:?},"frequency_hz":{:?},"k_log":{k_log},"k_log_mode":"report_only","nets":["#,
            self.extracted_gain, self.frequency_hz,
        );
        for (i, (name, net)) in self.nets.iter().enumerate() {
            if i != 0 {
                payload.push(',');
            }
            write!(payload,
                r#"{{"c_cc_f":{:?},"c_gnd_f":{:?},"impact":{:?},"net":{},"r_ohm":{:?},"rank":{},"segment_count":{}}}"#,
                net.c_cc_f, net.c_gnd_f, net.impact, quote(name), net.r_ohm, i + 1, net.count,
            ).unwrap();
        }
        write!(
            payload,
            r#"],"probe":{},"schematic_gain":{:?},"segments":["#,
            quote(self.probe),
            self.schematic_gain
        )
        .unwrap();
        for (i, row) in self.segments.iter().enumerate() {
            if i != 0 {
                payload.push(',');
            }
            let s = row.segment;
            let xy = |point: Option<[f64; 2]>| {
                point.map_or_else(|| "null".into(), |[x, y]| format!("[{x:?},{y:?}]"))
            };
            write!(payload, concat!(
                r#"{{"aggressor_net":{},"contribution_im":{:?},"contribution_re":{:?},"impact":{:?},"kind":{},"#,
                r#""layer":{},"net":{},"nominal":{:?},"rank":{},"segment_id":{},"sites":[{},{}]}}"#),
                s.aggressor.map_or_else(|| "null".into(), quote), row.delta.im, row.delta.re, row.impact,
                quote(s.kind()), quote(s.layer), quote(s.net), s.nominal(), i + 1, quote(s.id),
                xy(s.sites[0]), xy(s.sites[1]),
            ).unwrap();
        }
        payload.push_str("]}");
        let header = v1_header(
            Some("zams.pex_budget/1"),
            if passed { "PASS" } else { "FAIL" },
        );
        format!(
            r#"{{{header},"schematic_sha256":"{}","parasitics_sha256":"{}","budget_sha256":"{}","payload":{payload}}}"#,
            hex(schematic),
            hex(parasitics),
            hex(&sha256_bytes(payload.as_bytes())),
        )
    }
}
