//! Geometry is indexed by extraction IDs, independently of solver aliases.
//! A representative is always a measured point, never a centroid or box corner.
use super::{escape, Network, ParasiticProvenance, WireMap};
use crate::quoted;
use std::collections::{HashMap, HashSet};
use zams_solve::ticer::Branch;

#[derive(Clone, Copy, Default, Debug)]
pub(crate) struct Location<'a> {
    pub xy: Option<[f64; 2]>,
    pub bbox: Option<[f64; 4]>,
    pub layer: Option<&'a str>,
}

impl<'a> Location<'a> {
    fn point(&mut self, [x, y]: [f64; 2]) {
        self.xy.get_or_insert([x, y]);
        self.extend([x, y, x, y]);
    }

    fn extend(&mut self, [x, y, u, v]: [f64; 4]) {
        self.bbox = Some(match self.bbox {
            Some([a, b, c, d]) => [a.min(x), b.min(y), c.max(u), d.max(v)],
            None => [x, y, u, v],
        });
    }

    fn merge(&mut self, other: Self) {
        if let Some(bbox) = other.bbox {
            self.extend(bbox);
        }
        // Prefer a segment with both a site and a layer, then one with
        // a site. Equal candidates retain extraction order.
        if (other.xy.is_some(), other.layer.is_some()) > (self.xy.is_some(), self.layer.is_some()) {
            self.xy = other.xy;
            self.layer = other.layer;
        }
    }

    pub fn fields(&self) -> String {
        let bbox = self.bbox.map_or_else(
            || "null".into(),
            |[a, b, c, d]| format!("[{a},{b},{c},{d}]"),
        );
        format!(r#""xy":{},"bbox":{bbox}"#, xy_json(self.xy))
    }

    pub fn text(&self) -> Option<String> {
        let [x, y] = self.xy?;
        let layer = self
            .layer
            .map_or_else(String::new, |l| format!(" layer={l}"));
        let mut text = format!("xy=({x}, {y}){layer}");
        if let Some([a, b, c, d]) = self.bbox {
            if a != c || b != d {
                text.push_str(&format!(" bbox=[{a}, {b}, {c}, {d}]"));
            }
        }
        Some(text)
    }
}

fn xy_json(xy: Option<[f64; 2]>) -> String {
    xy.map_or_else(|| "null".into(), |[x, y]| format!("[{x},{y}]"))
}

impl Network {
    pub(crate) fn terminal_locations(&self, p: &ParasiticProvenance) -> String {
        let map = self.wires.as_ref().unwrap();
        let node = |i| {
            let name = escape(self.names.name(i), self.divider.unwrap_or('/'));
            format!(
                r#"{{"name":{},"xy":{}}}"#,
                quoted(&name),
                xy_json(map.coordinates.get(&i).copied())
            )
        };
        format!("[{},{}]", node(p.source_nodes.0), node(p.source_nodes.1))
    }
}

impl WireMap {
    pub fn segment_location<'a>(&self, p: &'a ParasiticProvenance) -> Location<'a> {
        self.source_location(p, [true; 2])
    }

    // When reporting just one side of a coupling, never use a site from
    // the opposite net to stand in for an unlocated terminal.
    fn source_location<'a>(&self, p: &'a ParasiticProvenance, sides: [bool; 2]) -> Location<'a> {
        let mut location = Location {
            layer: (p.layer != "unknown").then_some(&p.layer),
            ..Location::default()
        };
        for (node, use_site) in [p.source_nodes.0, p.source_nodes.1].into_iter().zip(sides) {
            if let Some(&xy) = self.coordinates.get(&node).filter(|_| use_site) {
                location.point(xy);
            }
        }
        location
    }

    // One seed per requested output, using the accepted TICER tape (also
    // through re-exported DSPF stages). A pair can carry both G and C, so
    // seed the requested coefficient only. Never materialize a Jacobian.
    pub fn branch_location(&self, index: usize, resistor: bool) -> Location<'_> {
        let Some(pairs) = self
            .reduction
            .as_ref()
            .map(|(_, pairs)| pairs)
            .or_else(|| self.history.first().map(|stage| &stage.pairs))
        else {
            return self.segment_location(&self.records[index]);
        };
        // The archive has separate R and C cards for a shared pair.
        // Reverse mode indexes by undirected pair, so seed both copies.
        let key = |(a, b): (u32, u32)| (a.min(b), a.max(b));
        let selected = key(pairs[index]);
        let seed = if resistor {
            Branch { g: 1., c: 0. }
        } else {
            Branch { g: 0., c: 1. }
        };
        let seeds = pairs
            .iter()
            .map(|&pair| {
                if key(pair) == selected {
                    seed
                } else {
                    Branch::default()
                }
            })
            .collect();
        let source = self.original();
        let derivatives = self.pullback(seeds);
        let mut contributes: Vec<_> = source
            .records
            .iter()
            .zip(derivatives)
            .map(|(p, d)| {
                let coefficient = if p.kind == "R" { d.g } else { d.c };
                coefficient != 0. && p.nominal_value > 0.
            })
            .collect();
        if !resistor {
            let retained = self.history.last().map_or(pairs, |stage| &stage.pairs);
            source.load_paths(retained, &mut contributes);
        }
        let mut result = Location::default();
        for (p, included) in source.records.iter().zip(contributes) {
            if included {
                result.merge(source.segment_location(p));
            }
        }
        result
    }

    // A capacitor transferred along a one-port RC tree has dC/dG = 0
    // on its series wires. Peel eliminated resistive leaves towards the
    // surviving ports, carrying only paths that actually supplied a load.
    fn load_paths(&self, retained: &[(u32, u32)], contributes: &mut [bool]) {
        let mut adjacent: HashMap<u32, HashSet<u32>> = HashMap::new();
        let mut loaded = HashSet::new();
        for (p, &included) in self.records.iter().zip(contributes.iter()) {
            let (i, j) = p.endpoints;
            if p.kind == "R" && i != j && p.nominal_value > 0. {
                adjacent.entry(i).or_default().insert(j);
                adjacent.entry(j).or_default().insert(i);
            } else if included {
                loaded.extend([i, j]);
            }
        }
        for (i, j) in retained {
            adjacent.remove(i);
            adjacent.remove(j);
        }
        let mut leaves: Vec<_> = adjacent
            .iter()
            .filter_map(|(&k, v)| (v.len() == 1).then_some(k))
            .collect();
        let mut paths = HashSet::new();
        while let Some(k) = leaves.pop() {
            let Some(&j) = adjacent.remove(&k).unwrap().iter().next() else {
                continue;
            };
            if loaded.contains(&k) {
                paths.insert((k.min(j), k.max(j)));
                loaded.insert(j);
            }
            if let Some(neighbors) = adjacent.get_mut(&j) {
                neighbors.remove(&k);
                if neighbors.len() == 1 {
                    leaves.push(j);
                }
            }
        }
        for (p, included) in self.records.iter().zip(contributes) {
            let (i, j) = p.endpoints;
            *included |= p.kind == "R" && paths.contains(&(i.min(j), i.max(j)));
        }
    }

    pub fn net_location(&self, names: &[String]) -> Location<'_> {
        let has = |s: &str| names.iter().any(|name| s.eq_ignore_ascii_case(name));
        let source = self.original();
        let mut result = Location::default();
        // After elimination a fill edge can acquire a different owner.
        // Conversely a dangling stub from the same net may contribute
        // nothing. Trace just the selected outputs through the archive.
        if self.archived_eliminations() > 0 && !source.coordinates.is_empty() {
            for (i, p) in self.records.iter().enumerate() {
                if has(&p.net_name) || p.aggressor_net.as_deref().is_some_and(has) {
                    result.merge(self.branch_location(i, p.kind == "R"));
                }
            }
            return result;
        }
        for p in &source.records {
            let owner = has(&p.net_name);
            let other = p.aggressor_net.as_deref().map_or(owner, has);
            if !owner && !other {
                continue;
            }
            let sides = if p.aggressor_first {
                [other, owner]
            } else {
                [owner, other]
            };
            result.merge(source.source_location(p, sides));
        }
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Result, Scratch};
    use std::fs;

    const ROUTE: &str = r#"*SPEF "IEEE 1481-1998"
*DIVIDER /
*DELIMITER |
*C_UNIT 1 FF
*R_UNIT 1 OHM
*NAME_MAP
*1 Line
*2 Far
*3 U1
*4 Tap
*PORTS
*1 I *C 1.125
-4.25 *2 O
dark I black O
*D_NET *1 2 *V 1
*CONN
*P *1 I
*P *2 O *L 0 *C 9 2
*N *1|2 *C -10 14
*CAP
1 *1|2 2
*RES
1 *1 *1|2 10 W=1u layer=M3
2 *1|2 *2 20 // layer=M4
*END
*D_NET dark 0
*CONN
*P dark I
*P black O
*N dark|1
*RES
1 dark dark|1 10
2 dark|1 black 10
*END
*D_NET *4 0
*CONN
*P *4 B *C 0 0
*I *3|pin B *D cell *C 3.125 -8e-3
*RES
1 *4 *3|pin 5
*END"#;

    #[test]
    fn spef_xy_follows_physical_nodes_and_reduced_r_and_c() -> Result<()> {
        let scratch = Scratch::new()?;
        let path = scratch.0.join("route.spef");
        fs::write(&path, ROUTE)?;
        let mut net = Network::load_wires(&path)?;
        let map = net.wires.as_ref().unwrap();
        assert_eq!(map.coordinates.len(), 5);
        for (name, expected) in [
            ("line", Some([1.125, -4.25])),
            ("far", Some([9., 2.])),
            ("line|2", Some([-10., 14.])),
            ("dark", None),
            ("dark|1", None),
            ("black", None),
            ("tap", Some([0., 0.])),
            ("u1|pin", Some([3.125, -0.008])),
            ("0", None),
        ] {
            assert_eq!(
                map.coordinates.get(&net.names[name]).copied(),
                expected,
                "{name}"
            );
        }
        let plain = ROUTE
            .replace("*C 1.125\n-4.25", "")
            .replace("*C 9 2", "")
            .replace("*C -10 14", "")
            .replace("*C 0 0", "")
            .replace("*C 3.125 -8e-3", "");
        fs::write(&path, plain)?;
        let mut reference = Network::load_wires(&path)?;
        let matrices = |network: &Network| -> Result<_> {
            let mut builder = zams_solve::CircuitBuilder::new();
            network.stamp(&mut builder)?;
            let circuit = builder.build()?;
            let (g, c) = circuit.jacobians(0., &circuit.initial())?;
            Ok([g, c].map(|matrix| {
                (0..matrix.dim())
                    .map(|i| {
                        matrix
                            .row(i)
                            .iter()
                            .map(|(j, v)| (*j, v.to_bits()))
                            .collect::<Vec<_>>()
                    })
                    .collect::<Vec<_>>()
            }))
        };
        assert!(reference.same_stamps(&net));
        assert_eq!(matrices(&reference)?, matrices(&net)?);
        let reduce = |n: &mut Network| n.wire_partition(&Default::default(), &[], Some(1e6), 1);
        assert_eq!(reduce(&mut net)?.0, 2);
        assert_eq!(reduce(&mut reference)?.0, 2);
        assert!(reference.same_stamps(&net));
        assert_eq!(matrices(&reference)?, matrices(&net)?);
        let map = net.wires.as_ref().unwrap();
        let mut seen = (0, 0, 0);
        for (i, (a, b)) in map.pairs().enumerate() {
            let pair = [net.names.name(a), net.names.name(b)];
            let resistor = !pair.contains(&"0");
            let location = map.branch_location(i, resistor);
            if pair.contains(&"dark") {
                assert!(location.xy.is_none() && location.bbox.is_none());
                seen.2 += 1;
            } else if pair.contains(&"line") || pair.contains(&"far") {
                assert_eq!(location.xy, Some([1.125, -4.25]));
                assert_eq!(location.bbox, Some([-10., -4.25, 9., 14.]));
                assert_eq!(location.layer, Some("M3"));
                if resistor {
                    seen.0 += 1;
                } else {
                    seen.1 += 1;
                }
            }
        }
        assert_eq!(seen, (1, 2, 1));
        Ok(())
    }

    #[test]
    fn spef_xy_transferred_load_includes_only_its_series_path() -> Result<()> {
        let scratch = Scratch::new()?;
        let path = scratch.0.join("tail.spef");
        fs::write(
            &path,
            "*R_UNIT 1 OHM *C_UNIT 1 FF *PORTS p I *C 1 4
            *D_NET p 2 *CONN *P p I *N mid *C 3 -8 *N tail *C 10 5
            *N stub *C 800 900 *N unused *C 1500 2000
            *CAP 1 tail 2 *RES 1 p mid 10 layer=M7 2 mid tail 20 3 mid stub 30 *END",
        )?;
        let mut net = Network::load_wires(&path)?;
        assert_eq!(net.coordinates["unused"], [1500., 2000.]);
        assert!(!net.names.contains_key("unused"));
        assert_eq!(
            net.wire_partition(&Default::default(), &[], Some(1e6), 1)?
                .0,
            3
        );
        let map = net.wires.as_ref().unwrap();
        assert_eq!(map.pairs().count(), 1);
        let site = map.branch_location(0, false);
        assert_eq!(site.xy, Some([1., 4.]));
        assert_eq!(site.bbox, Some([1., -8., 10., 5.]));
        assert_eq!(site.layer, Some("M7"));
        Ok(())
    }

    #[test]
    fn spef_xy_preserves_short_endpoints_and_late_aggressors() -> Result<()> {
        let scratch = Scratch::new()?;
        let path = scratch.0.join("aliases.spef");
        fs::write(
            &path,
            "*R_UNIT 1 OHM *C_UNIT 1 FF *PORTS in I *C 1 2
            *D_NET in 2 *CONN *P in I *C 2 3 *N tap *C 4 5
            *CAP 1 other in 2 *RES 1 in tap 0 2 tap load 1 *END
            *D_NET other 2 *CONN *P other O *C 100 200 *CAP 1 in other 2 *END",
        )?;
        let net = Network::load_wires(&path)?;
        let map = net.wires.as_ref().unwrap();
        assert_eq!(map.records.len(), 3);
        let short = &map.records[1];
        assert_eq!(short.endpoints.0, short.endpoints.1);
        assert_eq!(map.segment_location(short).bbox, Some([2., 3., 4., 5.]));
        assert_eq!(map.segment_location(&map.records[2]).xy, Some([4., 5.]));
        assert_eq!(
            map.net_location(&["in".into()]).bbox,
            Some([2., 3., 4., 5.])
        );
        assert_eq!(
            map.net_location(&["other".into()]).bbox,
            Some([100., 200., 100., 200.])
        );
        Ok(())
    }

    #[test]
    fn spef_xy_rejects_bad_cards_and_resets_the_target() -> Result<()> {
        let scratch = Scratch::new()?;
        let path = scratch.0.join("bad.spef");
        for bad in ["*C 2", "*C NaN 3", "*C 1 inf", "*C 1e500 -3", "*C 1 2 3"] {
            fs::write(&path, ROUTE.replace("*C -10 14", bad))?;
            let err = Network::load_wires(&path).err().unwrap().to_string();
            assert!(err.contains("two finite SPEF coordinates"), "{err}");
        }
        fs::write(&path, ROUTE.replace("*CONN", "*CONN *C 1 2"))?;
        assert!(Network::load_wires(&path).is_err());
        Ok(())
    }
}
