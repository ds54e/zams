//! Symmetric split of the telegrapher generator. Each loss block is a
//! positive-real multiport, between exact lossless modal flights.
use super::*;
use crate::detmath;
use crate::GROUND;

type Port = (Node, Node);
#[derive(Clone, Debug)]
pub(super) struct Cascade {
    flight: ModalLine,
    sections: usize,
    skin: Vec<(f64, f64)>,
    dielectric: Vec<(f64, f64)>,
}

impl Cascade {
    pub(super) fn model(
        line: &RlgcLine,
        ds: Option<&DjordjevicSarkar>,
        m: usize,
        z0: f64,
    ) -> Result<RlgcModel> {
        let mut ideal = line.clone();
        ideal.r.fill(0.);
        ideal.g.fill(0.);
        ideal.rs = None;
        ideal.gd = None;
        // Put loss at section centers. Adjacent half flights combine.
        let sections = 32;
        ideal.length /= 2. * sections as f64;
        let RlgcModel::Modal(flight) =
            ModalLine::synthesize(&ideal, None, m, RlgcLine::automatic_scalar)?
        else {
            unreachable!()
        };
        // sqrt(s/pi) = integral s/(s+p) sqrt(p/pi) d log(p)/pi.
        // Logarithmic midpoint quadrature gives positive Foster weights
        // shared by every conductor and every section.
        let mut skin = vec![];
        if line.rs.iter().flatten().any(|&v| v != 0.) {
            for k in -6..=35 {
                let p = TAU * detmath::powi(4_f64, k);
                skin.push((
                    p,
                    detmath::sqrt(p / std::f64::consts::PI) * detmath::log(4_f64)
                        / std::f64::consts::PI,
                ));
            }
        }
        let mut dielectric = vec![];
        if let Some(d) = ds {
            let span = detmath::log(d.f_high) - detmath::log(d.f_low);
            let count = span.ceil().max(1.) as usize;
            for k in 0..count {
                let p = TAU * d.f_low * detmath::exp((k as f64 + 0.5) * span / count as f64);
                dielectric.push((p, p / count as f64));
            }
        }
        let cascade = Self {
            flight,
            sections,
            skin,
            dielectric,
        };
        let mut model = PassiveModel::from_rlgc_frequency(line, z0, ds.cloned())?;
        model.rlgc.as_mut().unwrap().transient = Transient::Nonmodal(Box::new(cascade));
        Ok(RlgcModel::Fitted {
            model: Arc::new(model),
            z0,
        })
    }

    // Store relaxation states in the bilinear channel integrator so the
    // MNA system needs two unknowns per conductor independent of order.
    // The lower-left block maps x to -sum w s/(s+p) x / scale.
    // The channel equation adds this to the auxiliary output row.
    fn filter(terms: &[(f64, f64)], m: usize) -> Result<Option<(Arc<PassiveModel>, f64)>> {
        if terms.is_empty() {
            return Ok(None);
        }
        let scale = 2. * terms.iter().map(|t| t.1).sum::<f64>();
        let n = 2 * m;
        let mut direct = vec![0.; n * n];
        let mut modes = vec![];
        for &(rate, w) in terms {
            let mut residue = vec![C::default(); n * n];
            for j in 0..m {
                let k = (j + m) * n + j;
                residue[k].re = w / scale;
                direct[k] -= w / scale;
            }
            modes.push(crate::passive::Mode {
                pole: C::new(-rate, 0.),
                residue,
            });
        }
        let model = PassiveModel::from_modes(vec![0.; n], direct, modes)?;
        Ok(Some((Arc::new(model), scale)))
    }

    pub(super) fn stamp(
        &self,
        b: &mut CircuitBuilder,
        ports: &[Port],
        physical: &Distributed,
    ) -> Result<()> {
        let m = self.flight.modes().len();
        if !b.valid_line_ports(ports, 2 * m) {
            return Err(error("invalid nonmodal RLGC ports"));
        }
        let nodes = |b: &mut CircuitBuilder| {
            (0..m)
                .map(|_| (b.aux_unknown(), GROUND))
                .collect::<Vec<_>>()
        };
        let line = &physical.line;
        let dx = line.length / self.sections as f64;
        let skin = Self::filter(&self.skin, m)?;
        let dielectric = Self::filter(&self.dielectric, m)?;
        let mut left = ports[..m].to_vec();
        let mut flight = self.flight.clone();
        // A tied zero-R conductor closes one loop through the entire
        // cascade. Break it on the first flight only.
        let mut chords = flight.dc_chords(ports, Some(&line.r));
        for section in 0..=self.sections {
            let right = if section == self.sections {
                ports[m..].to_vec()
            } else {
                nodes(b)
            };
            b.internal_flights(|b| {
                flight.stamp_modes(b, &[left.as_slice(), right.as_slice()].concat(), chords)
            })?;
            chords = [false; 4];
            if section == self.sections {
                break;
            }
            flight = self.flight.clone();
            if section + 1 < self.sections {
                flight.double_flight();
            }
            left = nodes(b);
            let currents = nodes(b);
            for ((&(p, n), &(q, r)), &(i, _)) in right.iter().zip(&left).zip(&currents) {
                b.vccs(p, n, i, GROUND, 1.);
                b.vccs(q, r, i, GROUND, -1.);
                b.vccs(i, GROUND, p, n, -1.);
                b.vccs(i, GROUND, q, r, 1.);
            }
            // Series voltage drop Z I, shunt current Y V. Congruence
            // with the same PSD coefficient at every pole preserves loss.
            for (ports, constant, dynamic, terms) in [
                (&currents, &line.r, line.rs.as_ref(), &skin),
                (
                    &left,
                    &line.g,
                    physical.dielectric.as_ref().map(|d| &d.delta_c),
                    &dielectric,
                ),
            ] {
                let multiply =
                    |drive: &[Port], matrix: &[f64], weight: f64, b: &mut CircuitBuilder| {
                        for (i, &(p, n)) in ports.iter().enumerate() {
                            for (j, &(x, y)) in drive.iter().enumerate() {
                                let g = matrix[i * m + j] * dx * weight;
                                if g != 0. {
                                    b.vccs(p, n, x, y, g);
                                }
                            }
                        }
                    };
                multiply(ports, constant, 1., b);
                if let (Some(matrix), Some((filter, scale))) = (dynamic, terms) {
                    let drive = nodes(b);
                    let response = nodes(b);
                    for (&(input, _), &(p, n)) in drive.iter().zip(ports) {
                        b.vccs(input, GROUND, input, GROUND, 1.);
                        b.vccs(input, GROUND, p, n, -1.);
                    }
                    for &(output, _) in &response {
                        b.vccs(output, GROUND, output, GROUND, 1.);
                    }
                    b.add_channel(
                        drive.iter().chain(&response).map(|p| p.0).collect(),
                        1.,
                        filter.clone(),
                    );
                    multiply(&response, matrix, *scale, b);
                }
            }
        }
        Ok(())
    }
}
