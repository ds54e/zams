//! Driven single-tone HB readouts shared by mismatch and sampled trials.
use super::{
    dcmatch::{pair, Projection},
    *,
};
use zams_solve::{AcMismatchPolar, Complex64, HarmonicBalance, HbMismatchPoint, Node};

pub(super) const HELP: &str = "Estimate driven single-tone HB mismatch at zero statistical draw.
  --probe EXPR          v(p), v(p,n) or i(branch). Overrides the Spectre card output.
  --fund HZ --harmonics K   Set fundamental and HB order (1..31), overriding the HB card.
  --harmonic H,...      Ordered bins 0..K (default 1). Also accepts --sens-harmonics.
  --h VALUE             Elaboration half-step in standard deviations (default 0.001).
Spectre example with an inline grid
  spread (out 0) hbmatch fund=1M harmonics=9 harmonic=[0 1 2 3]
Omit fund and harmonics to use a separate HB card. Each harmonic and draw reports
the normalized Fourier coefficient (half the peak phasor above DC), its signed
sensitivity, Cartesian covariance and sigmas, RMS and polar sigmas. HD in dBc
uses the shared fundamental, even when omitted. Undefined polar values at DC
or a null and unavailable distortion metrics are empty in CSV and null in JSON.";

#[derive(PartialEq)]
pub(super) struct Grid {
    fund: f64,
    k: usize,
    pub bins: Vec<usize>,
}

impl Grid {
    pub fn new(deck: &LoadedDeck, flags: &Flags) -> Result<Self> {
        if deck.rf.fund2.is_some() || deck.rf.hb_autonomous {
            return Err("mismatch and MC require driven single-tone HB".into());
        }
        let (fund, k) = hb::prepare(deck, flags)?;
        let bins = match (flags.get("--harmonic"), flags.get("--sens-harmonics")) {
            (Some(_), Some(_)) => return Err("choose --harmonic or --sens-harmonics".into()),
            (Some(list), _) => hb::harmonics("--harmonic", list, k)?,
            (_, Some(list)) => hb::harmonics("--sens-harmonics", list, k)?,
            _ if !deck.rf.match_harmonics.is_empty() => deck.rf.match_harmonics.clone(),
            _ => vec![1],
        };
        if let Some(h) = bins.iter().find(|&&h| h > k) {
            return Err(format!("requested harmonic {h} exceeds HB order K={k}").into());
        }
        Ok(Self { fund, k, bins })
    }

    fn orbit(
        &self,
        deck: &LoadedDeck,
        c: &Circuit,
        counters: Option<&mut PhaseCounters>,
    ) -> Result<HarmonicBalance> {
        // HB works on private circuits. The caller's DC stats do not see its corrections.
        let (orbit, corrections) = c.harmonic_balance_counted(self.fund, self.k)?;
        if let Some(counts) = counters {
            counts.merge(PhaseCounters {
                newton_iterations: corrections as u64,
                ..Default::default()
            });
        }
        deck.resistances(c)?.check_hb(&orbit)?;
        Ok(orbit)
    }

    pub fn sample(
        &self,
        deck: &LoadedDeck,
        c: &mut Circuit,
        nodes: &[Node],
        sampled_source: bool,
        counters: &mut Option<PhaseCounters>,
    ) -> Result<Vec<Option<f64>>> {
        let orbit = match self.orbit(deck, c, counters.as_mut()) {
            Ok(orbit) => orbit,
            // Replacing the sole tone leaves a constant solution. Let HB
            // validate the devices and other sources before taking this limit.
            Err(err)
                if sampled_source
                    && err
                        .to_string()
                        .contains("harmonic balance requires nonzero forcing") =>
            {
                let resistances = deck.resistances(c)?;
                let dc = counted_dc(c, counters, |c| {
                    resistances.operating_point(c, 0., None, None)
                })?;
                let value = voltage(&dc, nodes[0]) - voltage(&dc, nodes[1]);
                return Ok(
                    self.sample_bins(|h| Complex64::new(if h == 0 { value } else { 0. }, 0.))
                );
            }
            Err(err) => return Err(err),
        };
        Ok(self.sample_bins(|h| hb::differential(&orbit.harmonics[h], nodes[0], nodes[1])))
    }

    fn sample_bins(&self, y: impl Fn(usize) -> Complex64) -> Vec<Option<f64>> {
        let mut row = Vec::new();
        for &h in &self.bins {
            let z = y(h);
            row.extend([z.re, z.im, z.abs()].map(Some));
            if h >= 2 {
                row.push(distortion(z, y(1)));
            }
        }
        row
    }
}

fn distortion(y: Complex64, carrier: Complex64) -> Option<f64> {
    hb::hd_dbc(y.abs(), carrier.abs())
}

pub(super) fn report(
    deck: &LoadedDeck,
    c: &Circuit,
    probe: &str,
    grid: Grid,
    draws: Projection,
    table: &mut Table,
) -> Result<()> {
    let output = pair(deck, c, probe)?;
    let orbit = grid.orbit(deck, c, None)?;
    table.columns(
        [
            "probe",
            "harmonic",
            "frequency_hz",
            "draw",
            "nominal_real",
            "nominal_imag",
            "sensitivity_real",
            "sensitivity_imag",
            "cov_rr",
            "cov_ri",
            "cov_ir",
            "cov_ii",
            "sigma_re",
            "sigma_im",
            "rms",
            "sigma_mag",
            "sigma_db",
            "sigma_phase_deg",
            "hd_dbc",
            "sigma_dbc",
        ]
        .map(str::to_owned),
    )?;
    let probe = hb::quoted(&probe.to_ascii_lowercase(), table.json);
    let parameters = acmatch::ac_parameters(draws.parameters);
    let points = if parameters.is_empty() {
        // Shadowed and unused draws still have rows. No physical axes to differentiate.
        let y = |h: usize| hb::differential(&orbit.harmonics[h], output.0, output.1);
        grid.bins
            .iter()
            .map(|&h| {
                let output = y(h);
                let hd_dbc = (h >= 2).then(|| distortion(output, y(1))).flatten();
                HbMismatchPoint {
                    harmonic: h,
                    frequency_hz: h as f64 * grid.fund,
                    output,
                    derivatives: vec![],
                    sensitivities: vec![Complex64::default(); draws.labels.len()],
                    covariance: [[0.; 2]; 2],
                    sigma_re: 0.,
                    sigma_im: 0.,
                    rms: 0.,
                    polar: (h > 0 && output != Complex64::default()).then_some(AcMismatchPolar {
                        magnitude: 0.,
                        db: 0.,
                        phase_deg: 0.,
                    }),
                    hd_dbc,
                    sigma_dbc: hd_dbc.map(|_| 0.),
                }
            })
            .collect()
    } else {
        c.hb_mismatch(
            &orbit,
            &grid.bins,
            output,
            &parameters,
            &draws.columns,
            draws.correlation.as_deref(),
        )?
        .points
    };
    for p in points {
        let [[rr, ri], [ir, ii]] = p.covariance;
        let polar = screening::polar(p.polar);
        let hz = table.screening_fields([Some(p.frequency_hz)]);
        let rows = draws.labels.iter().zip(p.sensitivities);
        for (draw, s) in table.contributors(rows, |(_, s)| s.abs()) {
            table.screening_row(
                format_args!("{probe},{},{hz},{draw}", p.harmonic),
                [
                    p.output.re,
                    p.output.im,
                    s.re,
                    s.im,
                    rr,
                    ri,
                    ir,
                    ii,
                    p.sigma_re,
                    p.sigma_im,
                    p.rms,
                ]
                .into_iter()
                .map(Some)
                .chain(polar)
                .chain([p.hd_dbc, p.sigma_dbc]),
            );
        }
    }
    Ok(())
}
