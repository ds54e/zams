//! Point-local primitive templates. All slots are local to a template until
//! replay. In particular, indexing a terminal here never allocates an MNA row.
use super::{
    error, fields, primitive, BTreeMap, BTreeSet, Card, ParsedPrimitive, Result, Scope, SourceLine,
    SpiceDeck, SpiceElement,
};
use crate::{escape_spice_name, Complex64};
use std::{collections::HashMap, sync::Arc};

fn index(n: usize) -> Result<u32> {
    u32::try_from(n).map_err(|_| error("hierarchy index exceeds u32"))
}

// Path 0 is the top level. Each call stores only its final component.
#[derive(Clone, Debug, Default)]
pub(super) struct Paths(Vec<(u32, Box<str>)>);

impl Paths {
    pub(super) fn child(&mut self, parent: u32, component: &str) -> Result<u32> {
        let id = index(self.0.len() + 1)?;
        self.0.push((
            parent,
            escape_spice_name(&component.to_ascii_lowercase())
                .into_owned()
                .into(),
        ));
        Ok(id)
    }

    pub(super) fn qualify(&self, id: u32, local: &str) -> String {
        fn append(paths: &Paths, id: u32, out: &mut String) {
            if id != 0 {
                let (parent, component) = &paths.0[id as usize - 1];
                append(paths, *parent, out);
                out.push_str(component);
                out.push('.');
            }
        }
        let mut out = String::new();
        append(self, id, &mut out);
        out.push_str(&escape_spice_name(local));
        out
    }
}

#[derive(Clone, Debug)]
enum Terminal {
    Global(String),
    Local(String),
    Port(u32),
}

#[derive(Clone, Debug, Default)]
struct SubcktTemplate {
    ports: Vec<String>,
    terminals: Vec<Terminal>,
    // Connectivity is a contiguous array of u32 terminal slots in card order.
    offsets: Vec<u32>,
    pins: Vec<u32>,
    names: Vec<String>,
    kinds: Vec<char>,
    locations: Vec<Option<SourceLine>>,
}

// Device arguments are specialized for each set of parameter overrides.
#[derive(Clone, Debug)]
struct Parameters {
    template: u32,
    args: Vec<Vec<String>>,
    ac: Vec<Option<Complex64>>,
    multipliers: Vec<f64>,
    polar: Vec<(usize, (f64, f64))>,
}

impl SubcktTemplate {
    fn new(
        elements: &[ParsedPrimitive],
        scope: &Scope,
        globals: &BTreeSet<String>,
    ) -> Result<Self> {
        let mut t = Self::default();
        let mut slots = HashMap::new();
        t.offsets.push(0);
        for (e, _) in elements {
            for name in &e.nodes {
                let slot = if let Some(&slot) = slots.get(name) {
                    slot
                } else {
                    let slot = index(t.terminals.len())?;
                    slots.insert(name.clone(), slot);
                    // Match Scope::terminal, retaining the slot for replay on each call.
                    let terminal = if name == "0" || name == "gnd" {
                        Terminal::Global("0".into())
                    } else if scope.ports.contains_key(name) {
                        let binding = index(t.ports.len())?;
                        t.ports.push(name.clone());
                        Terminal::Port(binding)
                    } else if globals.contains(name) {
                        Terminal::Global(name.clone())
                    } else {
                        Terminal::Local(name.clone())
                    };
                    t.terminals.push(terminal);
                    slot
                };
                t.pins.push(slot);
            }
            t.offsets.push(index(t.pins.len())?);
            t.names.push(e.name.clone());
            t.kinds.push(e.kind);
            t.locations.push(e.location.clone());
        }
        Ok(t)
    }
}

// Card addresses identify immutable lexical definitions during a single elaboration.
type Specialization = (*const Card, u32, u64, Vec<(String, u64)>);

#[derive(Default)]
pub(super) struct Compiler {
    templates: HashMap<(*const Card, Vec<usize>), u32>,
    specializations: HashMap<Specialization, u32>,
    symbols: HashMap<Arc<str>, u32>,
}

impl Compiler {
    pub(super) fn emit(
        &mut self,
        deck: &mut SpiceDeck,
        scope: &Scope,
        cards: &[Card],
        globals: &BTreeSet<String>,
    ) -> Result<()> {
        let start = std::ptr::from_ref(&cards[0]);
        let key = (
            start,
            // Equal-valued siblings may bind different instance-local models.
            scope
                .lexical
                .iter()
                .rev()
                .find(|f| !f.models.is_empty())
                .map_or(0, |f| f.prefix),
            scope.multiplier.to_bits(),
            scope
                .values
                .iter()
                .map(|(k, v)| (k.clone(), v.to_bits()))
                .collect(),
        );
        let plan = &mut deck.expansion;
        let params = match self.specializations.entry(key) {
            std::collections::hash_map::Entry::Occupied(e) => *e.get(),
            std::collections::hash_map::Entry::Vacant(e) => {
                let mut elements = Vec::with_capacity(cards.len());
                for card in cards {
                    let kind = card.kind.unwrap_or(card.cmd.as_bytes()[0]);
                    let w = fields(&card.args)?;
                    let at = |e| {
                        let e = if card.kind.is_none() {
                            error(format!("{} {}: {e}", card.cmd, card.args))
                        } else {
                            e
                        };
                        super::super::located(card.source.as_ref(), e)
                    };
                    let parsed = primitive(scope, &card.cmd, kind, &w, card.source.as_ref(), None)
                        .map_err(at)?;
                    elements.push(parsed);
                }
                // In a five-field Q card a parameter can select the area form,
                // changing the fourth pin from an explicit substrate to ground.
                let q_with_area = elements
                    .iter()
                    .enumerate()
                    .filter_map(|(i, (e, _))| (e.kind == 'q' && e.args.len() == 2).then_some(i))
                    .collect();
                let template = match self.templates.entry((start, q_with_area)) {
                    std::collections::hash_map::Entry::Occupied(e) => *e.get(),
                    std::collections::hash_map::Entry::Vacant(e) => {
                        let id = index(plan.templates.len())?;
                        plan.templates
                            .push(SubcktTemplate::new(&elements, scope, globals)?);
                        *e.insert(id)
                    }
                };
                let id = index(plan.parameters.len())?;
                let polar = elements
                    .iter()
                    .enumerate()
                    .filter_map(|(i, (_, p))| p.map(|v| (i, v)))
                    .collect();
                let multipliers = elements.iter().map(|(e, _)| e.multiplier).collect();
                let (args, ac) = elements.into_iter().map(|(e, _)| (e.args, e.ac)).unzip();
                plan.parameters.push(Parameters {
                    template,
                    args,
                    ac,
                    polar,
                    multipliers,
                });
                *e.insert(id)
            }
        };
        plan.bind(
            params,
            scope,
            deck.elements.len(),
            &mut self.symbols,
            &mut deck.ac_sources,
        )
    }
}

#[derive(Clone, Debug)]
struct Run {
    parameters: u32,
    path: u32,
    bindings: u32,
    flat_before: usize,
}

#[derive(Clone, Default, Debug)]
pub(in crate::netlist) struct Expansion {
    pub(super) paths: Paths,
    templates: Vec<SubcktTemplate>,
    parameters: Vec<Parameters>,
    runs: Vec<Run>,
    bindings: Vec<(u32, u32)>,
    element_count: usize,
    symbols: Vec<Arc<str>>,
}

pub(in crate::netlist) struct ElementView<'a> {
    pub name: &'a str,
    pub kind: char,
    pub nodes: &'a [&'a str],
    pub args: &'a [&'a str],
    pub location: Option<&'a SourceLine>,
    pub ac: Option<Complex64>,
    pub multiplier: f64,
}

impl ElementView<'_> {
    pub(in crate::netlist) fn to_element(&self) -> SpiceElement {
        SpiceElement {
            name: self.name.into(),
            kind: self.kind,
            location: self.location.cloned(),
            nodes: self.nodes.iter().map(|&s| s.into()).collect(),
            args: self.args.iter().map(|&s| s.into()).collect(),
            ac: self.ac,
            multiplier: self.multiplier,
        }
    }
}

impl Expansion {
    pub(in crate::netlist) fn is_empty(&self) -> bool {
        self.runs.is_empty()
    }

    pub(in crate::netlist) fn element_count(&self) -> usize {
        self.element_count
    }

    fn bind(
        &mut self,
        parameters: u32,
        scope: &Scope,
        flat_before: usize,
        symbols: &mut HashMap<Arc<str>, u32>,
        ac: &mut BTreeMap<usize, (f64, f64)>,
    ) -> Result<()> {
        let params = &self.parameters[parameters as usize];
        let t = &self.templates[params.template as usize];
        let bindings = index(self.bindings.len())?;
        for port in &t.ports {
            let (path, label) = &scope.ports[port];
            let name = label.as_str();
            let symbol = if let Some(&id) = symbols.get(name) {
                id
            } else {
                let id = index(self.symbols.len())?;
                let symbol: Arc<str> = name.into();
                symbols.insert(symbol.clone(), id);
                self.symbols.push(symbol);
                id
            };
            self.bindings.push((*path, symbol));
        }
        for &(slot, polar) in &params.polar {
            ac.insert(flat_before + self.element_count + slot, polar);
        }
        self.element_count += t.names.len();
        self.runs.push(Run {
            parameters,
            path: scope.prefix,
            bindings,
            flat_before,
        });
        Ok(())
    }

    // The same traversal serves the circuit builder and the public flat slice.
    // Resolve only the current run's names, borrowing its immutable arguments.
    pub(in crate::netlist) fn visit<E>(
        &self,
        flat: &[SpiceElement],
        mut f: impl FnMut(ElementView) -> std::result::Result<(), E>,
    ) -> std::result::Result<(), E> {
        fn visit_flat<E>(
            elements: &[SpiceElement],
            f: &mut impl FnMut(ElementView) -> std::result::Result<(), E>,
        ) -> std::result::Result<(), E> {
            let mut nodes = Vec::new();
            let mut args = Vec::new();
            for e in elements {
                nodes.clear();
                nodes.extend(e.nodes.iter().map(String::as_str));
                args.clear();
                args.extend(e.args.iter().map(String::as_str));
                f(ElementView {
                    name: &e.name,
                    kind: e.kind,
                    nodes: &nodes,
                    args: &args,
                    location: e.location.as_ref(),
                    ac: e.ac,
                    multiplier: e.multiplier,
                })?;
            }
            Ok(())
        }
        let mut start = 0;
        for run in &self.runs {
            visit_flat(&flat[start..run.flat_before], &mut f)?;
            start = run.flat_before;
            let params = &self.parameters[run.parameters as usize];
            let t = &self.templates[params.template as usize];
            let binding = |slot: u32| {
                let (path, symbol) = self.bindings[run.bindings as usize + slot as usize];
                (path, self.symbols[symbol as usize].as_ref())
            };
            let prefix = self.paths.qualify(run.path, "");
            let terminals: Vec<std::borrow::Cow<'_, str>> = t
                .terminals
                .iter()
                .map(|node| match node {
                    Terminal::Port(port) => match binding(*port) {
                        (0, label) => escape_spice_name(label),
                        (path, label) => self.paths.qualify(path, label).into(),
                    },
                    Terminal::Global(name) => escape_spice_name(name),
                    Terminal::Local(name) => format!("{prefix}{}", escape_spice_name(name)).into(),
                })
                .collect();
            let mut nodes = Vec::new();
            let mut args = Vec::new();
            let prefix_len = prefix.len();
            let mut name = prefix;
            for (i, span) in t.offsets.windows(2).enumerate() {
                nodes.clear();
                nodes.extend(
                    t.pins[span[0] as usize..span[1] as usize]
                        .iter()
                        .map(|&pin| terminals[pin as usize].as_ref()),
                );
                name.truncate(prefix_len);
                name.push_str(&escape_spice_name(&t.names[i]));
                args.clear();
                args.extend(params.args[i].iter().map(String::as_str));
                f(ElementView {
                    name: &name,
                    kind: t.kinds[i],
                    nodes: &nodes,
                    args: &args,
                    location: t.locations[i].as_ref(),
                    ac: params.ac[i],
                    multiplier: params.multipliers[i],
                })?;
            }
        }
        visit_flat(&flat[start..], &mut f)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{linear::Backend, SpiceLine, SpiceTemplate};

    #[test]
    fn dotted_instance_and_nested_path_have_independent_internal_nodes() -> Result<()> {
        let t = SpiceTemplate::from_lines(
            ".subckt leaf a
            R1 a m 1k
            R2 m 0 1k
            .ends
            .subckt parent a
            X2 a leaf
            .ends
            V1 a 0 2
            V2 b 0 6
            X1 a parent
            X1.X2 b leaf
            V3 x1.x2.m 0 8
            X1%2eX2 x1.x2.m leaf"
                .lines()
                .map(|s| SpiceLine {
                    text: s.trim().into(),
                    source: None,
                })
                .collect(),
        )?;
        for deck in [t.point(0)?, t.point_flat(0)?] {
            let c = unsafe { deck.build_circuit()? };
            let x = c.dc(0., &Backend::Auto)?;
            for (name, expected) in [
                ("x1.x2.m", 1.),
                ("x1%2ex2.m", 3.),
                ("x1%252ex2.m", 4.),
                ("x1%2ex2%2em", 8.),
            ] {
                assert_eq!(x[c.node(name).unwrap().0], expected);
            }
        }
        Ok(())
    }

    #[test]
    fn nested_templates_preserve_bindings_card_order_and_source_edits() -> Result<()> {
        let text = ".global rail
            .subckt pair p r=1k
            .model junction d(is=1e-14)
            .subckt load a
            Rload a mid {r}
            Dload mid gnd junction
            Iload mid rail 1u ac 0 -45
            .ends
            Rfeed p local 10
            Xload local load
            .ic v(local)=0.2
            Vtap tap local 0.01
            Rtap tap rail 2k
            .ends
            Vrail rail 0 1
            Xa rail pair
            Rsep rail 0 12k
            Xb rail pair r=2k
            Xc rail pair
            Iend rail 0 1u ac 2 30";
        let t = SpiceTemplate::from_lines(
            text.lines()
                .enumerate()
                .map(|(i, line)| SpiceLine {
                    text: line.trim().into(),
                    source: Some(SourceLine {
                        file: std::path::Path::new("array.sp").into(),
                        line: i + 1,
                    }),
                })
                .collect(),
        )?;
        let soa = t.point(0)?;
        let flat = t.point_flat(0)?;
        assert_eq!(soa.expansion.templates.len(), 3);
        assert_eq!(soa.expansion.runs.len(), 9);
        assert_eq!(soa.elements.len(), 3);
        assert_eq!(soa.ic, flat.ic);
        assert_eq!(soa.ac_sources, flat.ac_sources);
        let circuit = unsafe { soa.build_circuit()? };
        assert!(soa.flat_view.get().is_none());
        let reference = unsafe { flat.build_circuit()? };
        let bits = |v: Vec<f64>| v.into_iter().map(f64::to_bits).collect::<Vec<_>>();
        assert_eq!(
            bits(circuit.dc(0., &Backend::Auto)?),
            bits(reference.dc(0., &Backend::Auto)?)
        );

        assert_eq!(soa.elements().len(), flat.elements().len());
        for (a, b) in soa.elements().iter().zip(flat.elements()) {
            assert_eq!(
                (&a.name, &a.nodes, &a.args, a.kind, a.ac, &a.location),
                (&b.name, &b.nodes, &b.args, b.kind, b.ac, &b.location)
            );
        }
        let d = &soa.elements()[3];
        assert_eq!(d.name, "xa.xload.dload");
        assert_eq!(d.nodes, ["xa.xload.mid", "0"]);
        assert_eq!(d.args, ["xa.junction"]);
        let mut edited = soa.clone();
        edited.set_dc_source("XB.XLOAD.ILOAD", 2e-6)?;
        let find = |deck: &SpiceDeck| {
            deck.elements()
                .iter()
                .find(|e| e.name == "xb.xload.iload")
                .unwrap()
                .args
                .clone()
        };
        assert_eq!(find(&soa), ["1u"]);
        assert_eq!(find(&edited), ["0.000002"]);
        let mut flat_edited = flat;
        flat_edited.set_dc_source("xb.xload.iload", 2e-6)?;
        assert_eq!(
            bits(unsafe { edited.build_circuit()? }.dc(0., &Backend::Auto)?),
            bits(unsafe { flat_edited.build_circuit()? }.dc(0., &Backend::Auto)?)
        );
        Ok(())
    }
}
