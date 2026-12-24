//! DTL is MSB first on disk. The sense bus stores bit zero first.
use super::*;
use zams_cli::cosim_config::reader::Json;

#[derive(Clone, Debug)]
pub(super) struct HostPort {
    pub name: String,
    pub init: Vec<Logic>,
}

fn bits(word: &str, width: usize) -> Result<Vec<Logic>> {
    if width == 0 || word.len() != width {
        return Err(format!("expected {width} host bits").into());
    }
    word.bytes()
        .rev()
        .map(|b| {
            Ok(match b {
                b'0' => Logic::Low,
                b'1' => Logic::High,
                b'x' => Logic::X,
                b'z' => Logic::Z,
                _ => return Err("host bits must be 0, 1, x or z".into()),
            })
        })
        .collect()
}

impl HostPort {
    pub fn parse(j: &mut Json<'_>) -> Result<Self> {
        let (mut name, mut width, mut init) = (None, None, None);
        j.object(|k, j| {
            match k {
                "port" => name = Some(j.string()?),
                "width" => width = Some(j.number()?.parse::<usize>()?),
                "init" => init = Some(j.string()?),
                _ => return Err(format!("unknown host field {k}").into()),
            }
            Ok(())
        })?;
        let name = name.ok_or("missing host port")?;
        map::identifier(&name)?;
        Ok(Self {
            name,
            init: bits(
                &init.ok_or("missing host init")?,
                width.ok_or("missing host width")?,
            )?,
        })
    }
    pub fn spec(&self) -> String {
        format!("{}:{}", self.name, self.init.len())
    }
}

#[derive(Default)]
pub(super) struct HostStim {
    pub edges: Vec<(u64, usize, Logic)>,
    pub effective: usize,
}

impl HostStim {
    pub fn parse(
        text: &str,
        ports: &[HostPort],
        fs: u64,
        cut: u64,
        stop: u64,
        grid: Option<u64>,
        binary: bool,
    ) -> Result<Self> {
        let mut lines = text.lines();
        let header = format!("#zams.dtl/1 tick_fs={fs}");
        if lines.next() != Some(header.as_str()) {
            return Err(format!("expected {header}").into());
        }
        let mut values = Vec::new();
        let mut offsets = BTreeMap::new();
        for p in ports {
            offsets.insert(p.name.as_str(), (values.len(), p.init.len()));
            values.extend_from_slice(&p.init);
        }
        let mut result = Self::default();
        let mut last = None;
        for (i, line) in lines.enumerate() {
            let mut fields = line.split_ascii_whitespace();
            let (Some(t), Some(name), Some(word), None) =
                (fields.next(), fields.next(), fields.next(), fields.next())
            else {
                return Err(format!("DTL line {} expected tick port bits", i + 2).into());
            };
            let tick = t.parse::<u64>()?;
            if !t.bytes().all(|c| c.is_ascii_digit())
                || tick <= cut
                || tick > stop
                || grid.is_some_and(|p| !tick.is_multiple_of(p))
            {
                return Err(format!("DTL tick {t} must be on grid in ({cut}, {stop}]").into());
            }
            if last >= Some((tick, name)) {
                return Err("DTL requires strictly increasing (tick, port)".into());
            }
            last = Some((tick, name));
            let &(start, width) = offsets
                .get(name)
                .ok_or_else(|| format!("{name} is not a declared host input"))?;
            let next = bits(word, width)?;
            if binary && !two_state(&next) {
                return Err("X/Z stimulus on two-state backend".into());
            }
            result.effective += usize::from(values[start..start + width] != next);
            values[start..start + width].copy_from_slice(&next);
            result.edges.extend(
                next.into_iter()
                    .enumerate()
                    .map(|(i, b)| (tick, start + i, b)),
            );
        }
        Ok(result)
    }
    pub fn next_after(&self, tick: u64) -> Option<u64> {
        self.edges
            .get(self.edges.partition_point(|e| e.0 <= tick))
            .map(|e| e.0)
    }
}

pub fn two_state(bits: &[Logic]) -> bool {
    bits.iter().all(|b| matches!(b, Logic::Low | Logic::High))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn ordering_and_endianness() {
        let ports = [
            HostPort {
                name: "a".into(),
                init: vec![Logic::Low; 2],
            },
            HostPort {
                name: "b".into(),
                init: vec![Logic::High],
            },
        ];
        let parse = |s: &str| {
            HostStim::parse(
                &format!("#zams.dtl/1 tick_fs=10\n{s}"),
                &ports,
                10,
                2,
                8,
                Some(2),
                false,
            )
        };
        assert!(parse("").unwrap().edges.is_empty());
        for bad in [
            "2 a 11",
            "3 a 11",
            "10 a 11",
            "4 a 11\n4 a 00",
            "4 b 1\n4 a 00",
            "6 b 1\n4 a 00",
            "4 b X",
            "4 a 0",
            "4 b 0 #",
            "4 c 1",
            "+4 b 0",
            "4 b 0\n\n",
        ] {
            assert!(parse(bad).is_err(), "{bad}");
        }
        let s = parse("4 a 10\n4 b 1\n8 a xz").unwrap();
        assert_eq!(s.next_after(0), Some(4));
        assert_eq!(s.next_after(4), Some(8));
        assert_eq!(s.next_after(8), None);
        assert_eq!(s.effective, 2);
        assert_eq!(s.edges[3], (8, 0, Logic::Z));
    }
}
