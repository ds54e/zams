//! Measure only sealed dense intervals. The internal word changes at physical
//! publications, while the DUT word changes at the next OPEN reply.
use super::*;
use crate::{outcome::Check, Exit};
use zams_cli::cosim_config::reader::Json;
use zams_solve::CommittedSegment;

pub(super) fn request(j: &mut Json<'_>) -> Result<(String, f64)> {
    let (mut name, mut max) = (None, None);
    j.object(|key, j| {
        match key {
            "port" => name = Some(j.string()?),
            "max_v" => max = Some(j.nonnegative()?),
            _ => return Err(format!("unknown rnm_drift field {key}").into()),
        }
        Ok(())
    })?;
    Ok((
        name.ok_or("rnm_drift requires port")?,
        max.ok_or("rnm_drift requires max_v")?,
    ))
}

#[derive(Clone)]
pub(super) struct Meter {
    group: usize,
    slot: usize,
    nodes: [zams_solve::Node; 2],
    delta: [f64; 2],
    explicit: bool,
    limit: Option<f64>,
    cursor: usize,
    // Snapshot of the last word actually sent and the reply being settled.
    dut: f64,
    next: Option<f64>,
    published: f64,
    internal: f64,
    peak: f64,
    error: f64,
    excess: f64,
}

impl Meter {
    pub fn new(
        group: usize,
        slot: usize,
        nodes: [zams_solve::Node; 2],
        sense: &map::RealSense,
        limit: Option<f64>,
    ) -> Self {
        Self {
            group,
            slot,
            nodes,
            limit,
            delta: [sense.delta_abs, sense.delta_rel],
            explicit: !sense.levels.is_empty() || sense.slope.is_some(),
            cursor: 0,
            dut: 0.,
            next: None,
            published: 0.,
            internal: 0.,
            peak: 0.,
            error: 0.,
            excess: 0.,
        }
    }
    fn width(&self) -> f64 {
        self.delta[0] + self.delta[1] * self.published.abs()
    }
    fn update(&mut self, v: f64) {
        // Explicit level/slope notifications do not recenter the deadband.
        if !self.explicit
            || (v - self.published).abs() + 64. * f64::EPSILON * v.abs().max(1.) >= self.width()
        {
            self.published = v;
        }
    }
    pub fn reply(&mut self, v: f64) {
        self.next = Some(v);
    }
    pub fn seal(&mut self, v: f64, first: bool) {
        if first {
            self.published = v;
        } else {
            self.update(v);
        }
        if let Some(word) = self.next.take() {
            self.dut = word;
        }
        self.cursor = 0;
    }
    fn interval(
        &mut self,
        s: &CommittedSegment<'_>,
        left: PhysTime,
        right: PhysTime,
    ) -> Result<()> {
        if right <= left {
            return Ok(());
        }
        self.arc(s, s.fraction(left), s.fraction(right), 3)
    }

    fn arc(&mut self, s: &CommittedSegment<'_>, a: f64, b: f64, remaining: usize) -> Result<()> {
        let [p, n] = self.nodes;
        let sample = |u| s.step.node_at(p, u) - s.step.node_at(n, u);
        let (x, m, y) = (sample(a), sample((a + b) * 0.5), sample(b));
        // Through (0,x), (1/2,m), (1,y), in local arc coordinates.
        let curvature = 2. * ((x - m) + (y - m));
        let slope = y - x - curvature;
        let vertex = -slope / (2. * curvature);
        let mut values = [x, y, m];
        if (0.0..1.0).contains(&vertex) {
            values[2] = sample(a + vertex * (b - a));
        }
        // Refit ambiguous arcs on smaller domains. The error floor accounts
        // for cancellation in the two terminal voltages as well as the word.
        let scale = [a, (a + b) * 0.5, b]
            .into_iter()
            .map(|u| s.step.node_at(p, u).abs().max(s.step.node_at(n, u).abs()))
            .fold(self.dut.abs(), f64::max);
        let error = scale * (64. * f64::EPSILON);
        let local = values
            .iter()
            .map(|v| (v - self.dut).abs())
            .fold(0., f64::max);
        let mid = (a + b) * 0.5;
        if remaining > 0
            && a < mid
            && mid < b
            && self.limit.is_some_and(|max| (local - max).abs() <= error)
        {
            self.arc(s, a, mid, remaining - 1)?;
            return self.arc(s, mid, b, remaining - 1);
        }
        self.error = self.error.max(error);
        for v in values {
            let d = (v - self.dut).abs();
            let internal = (v - self.published).abs();
            if !d.is_finite() || !internal.is_finite() {
                return Err("nonfinite RNM drift".into());
            }
            self.internal = self.internal.max(internal);
            self.excess = self.excess.max(internal - self.width());
            self.peak = self.peak.max(d);
        }
        Ok(())
    }
    pub fn sample(
        &mut self,
        group: usize,
        s: &CommittedSegment<'_>,
        events: &[AmsBoundaryEvent],
    ) -> Result<()> {
        if self.group != group {
            return Ok(());
        }
        let mut start = s.start;
        while let Some(e) = events.get(self.cursor).filter(|e| e.at <= s.end) {
            self.cursor += 1;
            if e.slot as usize != self.slot {
                continue;
            }
            if let AmsValue::Norton { j, .. } = e.drive.value {
                self.interval(s, start, e.at)?;
                self.update(j);
                start = start.max(e.at);
            }
        }
        self.interval(s, start, s.end)
    }
    pub fn save(&self, out: &mut Vec<u8>) {
        for v in [
            self.dut,
            self.published,
            self.internal,
            self.peak,
            self.error,
            self.excess,
        ] {
            out.extend(v.to_le_bytes());
        }
    }
    pub fn restore(&mut self, input: &mut impl std::io::Read) -> Result<()> {
        for v in [
            &mut self.dut,
            &mut self.published,
            &mut self.internal,
            &mut self.peak,
            &mut self.error,
            &mut self.excess,
        ] {
            *v = f64::from_bits(checkpoint::word(input)?);
            if !v.is_finite() {
                return Err("invalid RNM drift checkpoint".into());
            }
        }
        if self
            .internal
            .min(self.peak)
            .min(self.error)
            .min(self.excess)
            < 0.
        {
            return Err("negative RNM drift maximum".into());
        }
        Ok(())
    }
    fn verdict(&self, port: &str, max: f64) -> Check {
        let exit = if self.peak + self.error <= max {
            Exit::Ok
        } else if self.peak - self.error > max {
            Exit::Fail
        } else {
            Exit::Inconclusive
        };
        let mut check = Check::new(port, "rnm_drift", exit);
        check.max = Some(max);
        check.value = Some(self.peak);
        check.margin = Some(max - self.peak);
        check.unit = Some("V");
        check
    }
}

pub(super) fn report(
    map: &Map,
    meters: &[Meter],
    checks: &mut Vec<Check>,
    mut out: Option<&mut dyn Write>,
) -> Result<()> {
    let mut rows = Vec::new();
    for (sense, m) in map.a2d_real.iter().zip(meters) {
        let name = &sense.port;
        let status = if let Some(&limit) = map.rnm_drift.get(name) {
            let mut check = m.verdict(name, limit);
            check.binding = !map.drift_report_only;
            let status = check.exit.status(true);
            checks.push(check);
            status
        } else {
            "NOT_CHECKED"
        };
        if let Some(out) = out.as_mut() {
            if crate::outcome::json() {
                rows.push(format!(r#"{{"port":{},"internal_v":{},"dut_v":{},"lo":{},"hi":{},"band_excess_v":{},"status":"{}"}}"#,crate::quoted(name),m.internal,m.peak,(m.peak-m.error).max(0.),m.peak+m.error,m.excess,status));
            } else {
                writeln!(out,"rnm_drift[{name}].internal_v={}\nrnm_drift[{name}].dut_v={}\nrnm_drift[{name}].status={status}",m.internal,m.peak)?;
            }
        }
    }
    if !rows.is_empty() {
        crate::outcome::field("rnm_drift", format!("[{}]", rows.join(",")));
    }
    Ok(())
}
