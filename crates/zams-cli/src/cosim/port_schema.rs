//! A simulator-independent description of selected digital signals.
//!
//! The case-sensitive path relative to the DUT is the identity. Wire indices
//! are positions in ascending path order, independent of declaration order,
//! simulator handles and callback order. A schema describes a set of signals,
//! never a request to connect or drive them.
use super::{map::identifier, Result};
use std::{fmt, str::FromStr};

const VERSION: &str = "zams.port-schema/1";

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Direction {
    Input,
    Output,
    Inout,
    /// An observed signal inside a module, with no port direction.
    Internal,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Discipline {
    /// Packed, MSB first, with the four logic states 0, 1, X and Z.
    Logic,
    /// IEEE 754 binary64, even on simulators reporting a scalar real.
    Real,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Port {
    pub path: String,
    pub direction: Direction,
    pub width: usize,
    pub discipline: Discipline,
}

/// Validated, unique signals in canonical wire order.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PortSchema(Vec<Port>);

impl PortSchema {
    /// Match the width limit of the passive RTL recording format.
    pub const MAX_WIDTH: usize = 1024;

    pub fn new(mut ports: Vec<Port>) -> Result<Self> {
        ports.sort_unstable_by(|a, b| a.path.cmp(&b.path));
        let mut previous = None;
        for port in &ports {
            port.path.split('.').try_for_each(identifier)?;
            if previous == Some(&port.path) {
                return Err(format!("duplicate port path {:?}", port.path).into());
            }
            previous = Some(&port.path);
            if !(1..=Self::MAX_WIDTH).contains(&port.width)
                || (port.discipline == Discipline::Real && port.width != 64)
            {
                return Err(format!(
                    "invalid width {} for {:?} signal {}",
                    port.width, port.discipline, port.path
                )
                .into());
            }
        }
        Ok(Self(ports))
    }

    pub fn ports(&self) -> &[Port] {
        &self.0
    }

    /// Reject a missing, additional, renamed or differently typed signal.
    pub fn verify(&self, actual: &Self) -> Result<()> {
        if self.0.len() != actual.0.len() {
            return Err(format!(
                "port schema mismatch: expected {} signals, got {}",
                self.0.len(),
                actual.0.len()
            )
            .into());
        }
        for (expected, found) in self.0.iter().zip(&actual.0) {
            if expected != found {
                return Err(
                    format!("port schema mismatch: expected {expected:?}, got {found:?}").into(),
                );
            }
        }
        Ok(())
    }
}

/// One ASCII line without a terminator. Simple SV identifiers need no escaping.
impl fmt::Display for PortSchema {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{VERSION} {}", self.0.len())?;
        for port in &self.0 {
            let direction = match port.direction {
                Direction::Input => "input",
                Direction::Output => "output",
                Direction::Inout => "inout",
                Direction::Internal => "internal",
            };
            let discipline = match port.discipline {
                Discipline::Logic => "logic",
                Discipline::Real => "real",
            };
            write!(f, " {}:{direction}:{discipline}:{}", port.path, port.width)?;
        }
        Ok(())
    }
}

impl FromStr for PortSchema {
    type Err = Box<dyn std::error::Error>;

    fn from_str(line: &str) -> Result<Self> {
        let mut fields = line.split(' ');
        if fields.next() != Some(VERSION) {
            return Err("unsupported port schema version".into());
        }
        let count: usize = fields.next().ok_or("missing port count")?.parse()?;
        // Never allocate from an untrusted count.
        let mut ports = Vec::new();
        for field in fields {
            let mut parts = field.split(':');
            let path = parts.next().unwrap().to_owned();
            let direction = match parts.next() {
                Some("input") => Direction::Input,
                Some("output") => Direction::Output,
                Some("inout") => Direction::Inout,
                Some("internal") => Direction::Internal,
                _ => return Err(format!("invalid direction for {path}").into()),
            };
            let discipline = match parts.next() {
                Some("logic") => Discipline::Logic,
                Some("real") => Discipline::Real,
                _ => return Err(format!("invalid discipline for {path}").into()),
            };
            let width = parts.next().ok_or("missing port width")?.parse()?;
            if parts.next().is_some() {
                return Err("extra port field".into());
            }
            ports.push(Port {
                path,
                direction,
                width,
                discipline,
            });
        }
        if ports.len() != count {
            return Err("port count mismatch".into());
        }
        let schema = Self::new(ports)?;
        // Reordering a peer's declarations would change its wire indices.
        if schema.to_string() != line {
            return Err("noncanonical port schema".into());
        }
        Ok(schema)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn logic(path: &str) -> Port {
        Port {
            path: path.into(),
            direction: Direction::Input,
            discipline: Discipline::Logic,
            width: 1,
        }
    }

    #[test]
    fn canonical_indices_and_bytes_survive_round_trip() -> Result<()> {
        let mut ports = vec![
            Port {
                direction: Direction::Internal,
                width: 72,
                ..logic("u.data")
            },
            Port {
                direction: Direction::Inout,
                width: 1024,
                ..logic("pad")
            },
            logic("A"),
            Port {
                direction: Direction::Output,
                width: 64,
                discipline: Discipline::Real,
                ..logic("a$1")
            },
        ];
        let golden = "zams.port-schema/1 4 A:input:logic:1 a$1:output:real:64 pad:inout:logic:1024 u.data:internal:logic:72";
        let expected = golden.parse::<PortSchema>()?;
        for _ in 0..ports.len() {
            ports.rotate_left(1);
            let schema = PortSchema::new(ports.clone())?;
            assert_eq!(schema.ports()[2].path, "pad");
            assert_eq!(schema.to_string(), golden);
            expected.verify(&schema)?;
        }
        assert_eq!("zams.port-schema/1 0".parse::<PortSchema>()?.ports(), &[]);
        Ok(())
    }

    #[test]
    fn construction_rejects_bad_names_duplicates_and_widths() {
        for name in ["", "a..b", ".a", "a.", "1a", "a:b", "a[0]", "a b", "a\n"] {
            assert!(PortSchema::new(vec![logic(name)]).is_err(), "{name:?}");
        }
        let distinct = Port {
            direction: Direction::Output,
            ..logic("u.a")
        };
        assert!(PortSchema::new(vec![logic("u.a"), logic("b"), distinct]).is_err());
        for width in [0, 1025, usize::MAX] {
            assert!(PortSchema::new(vec![Port {
                width,
                ..logic("a")
            }])
            .is_err());
        }
        assert!(PortSchema::new(vec![Port {
            discipline: Discipline::Real,
            ..logic("r")
        }])
        .is_err());
    }

    #[test]
    fn decoding_is_strict_and_never_renumbers_the_wire() {
        for text in [
            "zams.port-schema/2 0",
            "zams.port-schema/1",
            "zams.port-schema/1 2 a:input:logic:1",
            "zams.port-schema/1 2 b:input:logic:1 a:input:logic:1",
            "zams.port-schema/1 2 a:input:logic:1 a:output:logic:2",
            "zams.port-schema/1 1 a:ref:logic:1",
            "zams.port-schema/1 1 a:input:array:3",
            "zams.port-schema/1 1 a:input:logic:0",
            "zams.port-schema/1 1 a:input:logic:-1",
            "zams.port-schema/1 1 a:input:logic:01",
            "zams.port-schema/1 1 a:input:logic:1:extra",
            "zams.port-schema/1 1 a:input:logic:1\n",
        ] {
            assert!(text.parse::<PortSchema>().is_err(), "{text:?}");
        }
    }

    #[test]
    fn verification_checks_the_entire_contract() -> Result<()> {
        let item = Port {
            width: 64,
            ..logic("p")
        };
        let expected = PortSchema::new(vec![item.clone()])?;
        for changed in [
            Port {
                path: "P".into(),
                ..item.clone()
            },
            Port {
                width: 63,
                ..item.clone()
            },
            Port {
                direction: Direction::Inout,
                ..item.clone()
            },
            Port {
                discipline: Discipline::Real,
                ..item.clone()
            },
        ] {
            assert!(expected.verify(&PortSchema::new(vec![changed])?).is_err());
        }
        let empty = PortSchema::new(vec![])?;
        assert!(empty.verify(&expected).is_err());
        assert!(expected.verify(&empty).is_err());
        Ok(())
    }
}
