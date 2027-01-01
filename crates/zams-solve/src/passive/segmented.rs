//! Scattering impulse response of equal Branin sections separated by lumped
//! R/G two-ports. Sum paths on the section clock once, so a transient step
//! interpolates only the original launches, never a cascade of interpolants.
use super::RlgcLine;
use crate::detmath;
use crate::{Complex64 as C, Result};
use std::f64::consts::TAU;

/// Travel time, same-end reflection and opposite-end transmission.
pub(super) type WaveTap = (f64, f64, f64);

pub(super) const MAX_SECTIONS: usize = 512;

#[derive(Clone, Debug)]
pub(super) struct Segmented {
    pub td: f64,
    pub band_hz: f64,
    pub dc: Vec<C>,
    pub taps: Vec<WaveTap>,
}

impl Segmented {
    pub fn new(
        line: &RlgcLine,
        z0: f64,
        td: f64,
        reference: f64,
        hz: &[f64],
    ) -> Result<Option<Self>> {
        let loss = line.length * (line.r[0] / z0) + line.length * (line.g[0] * z0);
        if detmath::exp(-0.5 * loss) < 1e-10 {
            return Ok(None);
        }

        // Start with at least four sections per wavelength and at most
        // 1/32 of normalized series + shunt loss per section. Verify the
        // actual impulse response at DC, the grid and quarter holdouts.
        let cycles = hz[hz.len() - 1] * td;
        // Refinement shares the same total tick budget as the first attempt.
        let mut remaining_ticks = 8192;
        for n in [64, 128, 256, MAX_SECTIONS] {
            if (n as f64) < (4. * cycles).max(32. * loss) {
                continue;
            }
            let Some(mut model) =
                Self::impulse(line, z0, td, reference, n, &mut remaining_ticks, 0.95)?
            else {
                return Ok(None);
            };
            let checks = hz.windows(2).flat_map(|p| {
                [
                    p[0] + (p[1] - p[0]) * 0.25,
                    p[0] + (p[1] - p[0]) * 0.5,
                    p[0] + (p[1] - p[0]) * 0.75,
                    p[1],
                ]
            });
            let mut resolved = true;
            for f in std::iter::once(0.).chain(checks) {
                let exact = line.scattering(f, reference)?;
                if !model
                    .impulse_scattering(f)
                    .into_iter()
                    .zip(exact)
                    .all(|(a, b)| (a - b).abs() <= 0.002)
                {
                    resolved = false;
                    break;
                }
            }
            if resolved {
                model.band_hz = hz[hz.len() - 1];
                return Ok(Some(model));
            }
        }
        Ok(None)
    }

    pub(super) fn legacy(
        line: &RlgcLine,
        z0: f64,
        td: f64,
        reference: f64,
    ) -> Result<Option<Self>> {
        let mut ticks = 1_000_000;
        Self::impulse(line, z0, td, reference, 128, &mut ticks, 1.)
    }

    fn impulse(
        line: &RlgcLine,
        z0: f64,
        td: f64,
        reference: f64,
        n: usize,
        remaining_ticks: &mut usize,
        max_reflection: f64,
    ) -> Result<Option<Self>> {
        // Symmetric splitting: half a loss section at each terminal, with
        // full loss sections between the lossless LC flight intervals.
        let dc = line.scattering(0., reference)?;
        let loss = |fraction| -> Result<(f64, f64)> {
            let mut lump = line.clone();
            lump.length *= fraction;
            // The DC two-port is the equivalent resistive pi of this length.
            let s = lump.scattering(0., z0)?;
            Ok((s[0].re, s[1].re))
        };
        let (rh, th) = loss(0.5 / n as f64)?;
        let (r, t) = loss(1. / n as f64)?;
        // A change of wave reference is a lossless junction. Cascade it
        // with the end half-lump. Use equal power normalization in both
        // directions, including when a caller requests a non-native Zref.
        let ratio = z0.min(reference) / z0.max(reference);
        let mismatch = ((1. - ratio) / (1. + ratio)).copysign(z0 - reference);
        let den = 1. + mismatch * rh;
        let enter = (2. * detmath::sqrt(ratio) / (1. + ratio)) * th / den;
        let inside = rh - mismatch * th * th / den;
        if inside.abs() > max_reflection {
            return Ok(None);
        }
        let outside = (mismatch + rh) / den;
        let mut taps = vec![(0., outside, 0.)];
        // Launch a unit impulse from the left. Each tick transports both
        // wave arrays by one section before scattering at the junctions.
        let mut forward = vec![0.; n];
        let mut reverse = vec![0.; n];
        forward[0] = enter;
        for tick in 1..=*remaining_ticks {
            *remaining_ticks -= 1;
            let near = reverse[0];
            let far = forward[n - 1];
            if near != 0. || far != 0. {
                taps.push((td * (tick as f64 / n as f64), enter * near, enter * far));
            }
            // Walk the junctions with saved incident waves, before overwriting
            // either outgoing wave. Symmetry gives the other input column.
            let mut from_left = forward[0];
            forward[0] = inside * near;
            for k in 1..n {
                let from_right = reverse[k];
                reverse[k - 1] = r * from_left + t * from_right;
                from_left = std::mem::replace(&mut forward[k], t * from_left + r * from_right);
            }
            reverse[n - 1] = inside * far;
            if tick % n == 0 {
                // Interior scattering has |r|+t <= 1. An end encounter
                // releases enter times its incident wave and retains at
                // most |inside|. Bound the sum of all omitted taps.
                let remaining: f64 = forward.iter().chain(&reverse).map(|v| v.abs()).sum();
                if remaining == 0. || remaining * enter < 1e-14 * (1. - inside.abs()) {
                    if taps.last().unwrap().0.is_finite() {
                        return Ok(Some(Self {
                            td,
                            band_hz: 0.,
                            dc,
                            taps,
                        }));
                    }
                    break;
                }
            }
        }
        Ok(None)
    }

    pub fn scattering(&self, hz: f64) -> Vec<C> {
        if hz == 0. {
            self.dc.clone()
        } else {
            self.impulse_scattering(hz)
        }
    }

    fn impulse_scattering(&self, hz: f64) -> Vec<C> {
        let (mut r, mut t) = (C::default(), C::default());
        for &(delay, reflection, transmission) in &self.taps {
            let (sin, cos) = detmath::sin_cos(-TAU * hz * delay);
            let phase = C::new(cos, sin);
            r += phase * reflection;
            t += phase * transmission;
        }
        vec![r, t, t, r]
    }
}
