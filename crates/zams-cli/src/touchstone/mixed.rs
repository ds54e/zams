//! Touchstone 2.x mixed-mode power waves (IBIS Appendix A).
use super::{Result, Z};
use std::f64::consts::{FRAC_1_SQRT_2, SQRT_2};

#[derive(Clone, Copy, PartialEq)]
enum Mode {
    Single(usize),
    Differential(usize, usize),
    Common(usize, usize),
}

impl Mode {
    fn parse(field: &str, n: usize) -> Option<Self> {
        let port = |s: &str| {
            if !s.bytes().all(|b| b.is_ascii_digit()) {
                return None;
            }
            let i = s.parse::<usize>().ok()?.checked_sub(1)?;
            (i < n).then_some(i)
        };
        let (kind, ports) = field.split_at_checked(1)?;
        match kind {
            "S" | "s" => Some(Self::Single(port(ports)?)),
            "D" | "d" | "C" | "c" => {
                let (a, b) = ports.split_once(',')?;
                let (a, b) = (port(a)?, port(b)?);
                if a == b {
                    None
                } else if kind.eq_ignore_ascii_case("D") {
                    Some(Self::Differential(a, b))
                } else {
                    Some(Self::Common(a, b))
                }
            }
            _ => None,
        }
    }
}

// A row of the inverse basis matrix. A physical port is either a single
// wave or (common + sign * differential) / sqrt(2).
#[derive(Clone, Copy)]
struct Port {
    main: usize,
    differential: Option<(usize, f64)>,
}

pub(super) struct Order {
    ports: Vec<Port>,
    scratch: Vec<Z>,
}

impl Order {
    pub(super) fn new(fields: &[&str], references: &[f64]) -> Result<Self> {
        let n = references.len();
        let modes = fields
            .iter()
            .map(|s| {
                Mode::parse(s, n)
                    .ok_or_else(|| format!("invalid [Mixed-Mode Order] descriptor {s:?}"))
            })
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let mut ports = vec![None; n];
        let mut assign = |i: usize, main, differential| -> Result<()> {
            let port = Port { main, differential };
            if ports[i].replace(port).is_some() {
                return Err(format!("[Mixed-Mode Order] reuses port {}", i + 1).into());
            }
            Ok(())
        };
        for (main, mode) in modes.iter().enumerate() {
            match *mode {
                Mode::Single(i) => assign(i, main, None)?,
                Mode::Common(i, j) => {
                    let d = modes
                        .iter()
                        .position(|m| *m == Mode::Differential(i, j))
                        .ok_or("[Mixed-Mode Order] requires matching D and C pairs")?;
                    if references[i] != references[j] {
                        return Err(
                            "[Mixed-Mode Order] paired ports require equal references".into()
                        );
                    }
                    for (p, sign) in [(i, 1.), (j, -1.)] {
                        assign(p, main, Some((d, sign)))?;
                    }
                }
                // With exactly n descriptors, covering all n physical ports
                // also rules out duplicate and unpaired differential modes.
                Mode::Differential(..) => {}
            }
        }
        let ports = ports
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or("[Mixed-Mode Order] must cover every port with S or matching D and C pairs")?;
        Ok(Self {
            ports,
            scratch: vec![Z::default(); n * n],
        })
    }

    // Physical Y and Z must first be normalized in the file's modal basis.
    // Work with square roots so even 2R need not be representable as f64.
    pub(super) fn roots(&self, references: &[f64]) -> Vec<f64> {
        let mut roots = vec![0.; references.len()];
        for (p, &r) in self.ports.iter().zip(references) {
            if let Some((d, _)) = p.differential {
                roots[p.main] = (r * 0.5).sqrt();
                roots[d] = if r > f64::MAX * 0.5 {
                    r.sqrt() * SQRT_2
                } else {
                    (r * 2.).sqrt()
                };
            } else {
                roots[p.main] = r.sqrt();
            }
        }
        roots
    }

    pub(super) fn single_ended(&mut self, matrix: &mut [Z]) {
        // S = T^t S_m T. Combine the two 1/sqrt(2) factors exactly when
        // both axes are paired. A pure permutation is just a bitwise copy.
        let n = self.ports.len();
        let at = |i: usize, j: usize| matrix[i * n + j];
        let mean = |x: Z, y: Z| Z::new(x.re.midpoint(y.re), x.im.midpoint(y.im));
        for (i, row) in self.ports.iter().enumerate() {
            for (j, col) in self.ports.iter().enumerate() {
                let (a, b) = (row.main, col.main);
                let base = at(a, b);
                self.scratch[i * n + j] = match (row.differential, col.differential) {
                    (None, None) => base,
                    (Some((d, s)), None) => (base + at(d, b) * s) * FRAC_1_SQRT_2,
                    (None, Some((d, s))) => (base + at(a, d) * s) * FRAC_1_SQRT_2,
                    (Some((d, s)), Some((e, t))) => {
                        mean(base, at(d, e) * (s * t)) + mean(at(d, b) * s, at(a, e) * t)
                    }
                };
            }
        }
        matrix.copy_from_slice(&self.scratch);
    }
}
