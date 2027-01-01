//! Solved-state inspection. Keep numeric rows until the ordered sweep commits.
use super::{op, Circuit, DeckPlan, Flags, LoadedDeck, Result, Table};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
    io::Write,
    path::Path,
};
use zams_cli::quote_json as quote;
use zams_solve::{voltage, Node, TerminalCaps, GROUND};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    Oppoint,
    Captab,
}

impl Kind {
    pub(crate) fn parse(s: &str) -> Result<Self> {
        match s {
            "oppoint" => Ok(Self::Oppoint),
            "captab" => Ok(Self::Captab),
            _ => Err("info requires oppoint or captab".into()),
        }
    }
}

pub(crate) struct Request {
    pub kind: Kind,
    pub times: Vec<f64>,
}

pub(super) fn op_request(deck: &LoadedDeck, flags: &Flags) -> Result<Option<Kind>> {
    let cli = flags.get("--info").map(|v| Kind::parse(v)).transpose()?;
    let card = deck.info.as_ref().map(|r| r.kind);
    if cli.is_some() && card.is_some() && cli != card {
        return Err("conflicting --info and info card".into());
    }
    let kind = cli.or(card);
    if kind.is_some()
        && ([
            "--raw-out",
            "--instance",
            "--devices",
            "--op-info",
            "--probe",
        ]
        .iter()
        .any(|k| flags.contains_key(*k))
            || flags.get("--format").is_some_and(|s| s != "json"))
    {
        return Err(
            "info requires JSON and cannot be combined with the ordinary op table or RAW output"
                .into(),
        );
    }
    if flags.contains_key("--headroom-min") && kind != Some(Kind::Oppoint) {
        return Err("--headroom-min requires info oppoint".into());
    }
    if flags.contains_key("--top-k") && kind.is_none() {
        return Err("--top-k requires --info".into());
    }
    Ok(kind)
}

struct InfoRow {
    point: usize,
    order: usize,
    time: Option<f64>,
    path: String,
    kind: &'static str,
    region: Option<f64>,
    reversed: Option<bool>,
    vov: Option<f64>,
    headroom: Option<f64>,
    headroom_kind: &'static str,
    gm: Option<f64>,
    gds: Option<f64>,
    ft: Option<f64>,
    caps: TerminalCaps,
    nets: Vec<String>,
    volts: Vec<f64>,
}

type Omissions = BTreeMap<(usize, String), String>;
type Names = BTreeMap<Node, String>;
fn names(c: &Circuit) -> Names {
    c.named_nodes()
        .chain([("0", GROUND)])
        .map(|(s, n)| (n, s.to_owned()))
        .collect()
}

struct Sample {
    rows: Vec<InfoRow>,
    // Standalone charge laws contribute to pairs without inventing
    // transistor operating-point fields such as region and headroom.
    storage: Vec<(String, String, f64)>,
}

fn rows(
    deck: &LoadedDeck,
    c: &Circuit,
    x: &[f64],
    point: usize,
    time: Option<f64>,
    kind: Kind,
    omitted: &mut Omissions,
) -> Result<Sample> {
    let names = names(c);
    let mut out = vec![];
    let mut unreduced = BTreeMap::new();
    let (mut native, mut bipolar, mut jfet) = (0, 0, 0);
    // CircuitBuilder stamps Spectre MOS1 extras after ordinary elements.
    let mut mos1 = c.mos1_points(x);
    let cards = deck.assembly_order();
    let ordinary = cards
        .iter()
        .map(|&(i, e)| (i, e.name.as_str(), e.kind, Some(e)));
    let extras = deck
        .spectre_mos1_names()
        .enumerate()
        .map(|(i, name)| (cards.len() + i, name, 'm', None));
    for (order, name, letter, element) in ordinary.chain(extras) {
        let path = deck.probe_name(name).to_owned();
        let mut ft = None;
        let (kind, region, reversed, vov, headroom, headroom_kind, gm, gds, caps) = if let Some(e) =
            element.filter(|e| crate::deck::osdi_instance(deck, e))
        {
            let i = native;
            native += 1;
            // A two-terminal device has no independent control terminal.
            // Count its native slot and keep its charge in captab.
            if kind == Kind::Oppoint && e.nodes.len() < 3 {
                continue;
            }
            let info = c.osdi_model_info(i).ok_or("missing OSDI model")?;
            if time.is_some_and(|t| t > 0.) && info.uses_abstime {
                return Err(
                    format!("info at positive time unsupported for {path} (uses_abstime)").into(),
                );
            }
            let family = op::ModelFamily::classify(info.name);
            let scale = c.osdi_opvar_scale(i)?;
            let stamp = if c.osdi_use_mos_stamp(i, scale)? {
                c.osdi_mos_admittance(i, x)
                    .map(|(caps, gm, gds)| (caps, Some((gm, gds))))
            } else {
                c.osdi_caps(i, x).map(|caps| (caps, None))
            };
            let (caps, conductances) = match stamp {
                Ok(stamp) => stamp,
                Err(err) if time.is_none() && TerminalCaps::is_singular_reduction(&err) => {
                    unreduced.insert((point, path), err.to_string());
                    continue;
                }
                Err(err) => return Err(format!("{path}: {err}").into()),
            };
            if family == op::ModelFamily::Vbic13 {
                // The VBIC adapter already pairs intrinsic gm with its
                // junction capacitances before reducing the external pins.
                let [gm, go, bc, be, ce, native_ft] =
                    c.info_opvars(i, x, ["gm", "go", "vbc", "vbe", "vce", "ft"])?;
                ft = native_ft.filter(|&value| value > 0. && gm.is_some_and(|g| g > 0.));
                // VBIC differentiates with respect to Vbc. At fixed Vbe,
                // Vbc = Vbe - Vce, so the output conductance is -go.
                let gds = go.map(|v| -v);
                (
                    "vbic",
                    be.zip(bc).map(|(be, bc)| bjt_region(be, -bc)),
                    ce.map(|v| v < 0.),
                    None,
                    bc.map(|v| -v),
                    "vbc",
                    gm,
                    gds,
                    caps,
                )
            } else {
                let values = c.info_opvars(i, x, op::MARGIN_KEYS)?;
                let m = op::mos_margins(c, i, op::model_polarity(deck, e), values);
                let [gm, gds, region] = c.info_opvars(i, x, ["gm", "gds", "region"])?;
                let (gm, gds) = match conductances {
                    Some((gm, gds)) => (Some(gm), Some(gds)),
                    None => (gm.map(|v| v * scale), gds.map(|v| v * scale)),
                };
                (
                    "osdi",
                    m.region.or(region),
                    m.reversed,
                    m.overdrive,
                    m.headroom,
                    if m.psp { "vsat" } else { "vdsat" },
                    gm,
                    gds,
                    caps,
                )
            }
        } else if element.is_some_and(|e| deck.builtin_bsim4_instance(e)) {
            if kind == Kind::Captab {
                // charge_caps reduces the whole lane group once, including shared pins.
                continue;
            }
            return Err(format!("{path}: BSIM4 device info requires bsim4_ecl.osdi").into());
        } else if let Some(e) = element.filter(|e| e.kind == 'j' && kind == Kind::Oppoint) {
            // Captab handles JFET storage separately, including omissions.
            let caps = c.jfet_caps(jfet, x)?;
            jfet += 1;
            if caps.reduction == zams_solve::Reduction::Schur1 {
                // RD/RS hide the intrinsic D/S voltages from the terminal table.
                ("jfet", None, None, None, None, "vdsat", None, None, caps)
            } else {
                let pins = [0, 1, 2].map(|i| voltage(x, caps.nodes[i]));
                let p = deck.jfet_point(e, pins, caps)?;
                ft = p.ft;
                let region = p.vov.map(|u| {
                    if u <= 0. {
                        0.
                    } else if p.headroom < 0. {
                        1.
                    } else {
                        2.
                    }
                });
                (
                    "jfet",
                    region,
                    Some(p.reversed),
                    p.vov,
                    Some(p.headroom),
                    "vdsat",
                    Some(p.gm),
                    Some(p.gds),
                    p.caps,
                )
            }
        } else if matches!(letter, 'm' | 'q') {
            let mos = letter == 'm';
            let p = if mos {
                mos1.next().ok_or("missing MOS1 stamp")??
            } else {
                bipolar += 1;
                c.bjt_point(bipolar - 1, x)?
            };
            ft = p.ft;
            let region = if let Some(u) = p.vov {
                op::region(p.drive, u, p.headroom)
            } else {
                bjt_region(p.drive, p.headroom)
            };
            (
                if mos { "mos1" } else { "bjt" },
                Some(region),
                Some(p.reversed),
                p.vov,
                Some(p.headroom),
                if mos { "vdsat" } else { "vbc" },
                Some(p.gm),
                Some(p.gds),
                p.caps,
            )
        } else {
            continue;
        };
        let nets = caps
            .nodes
            .iter()
            .map(|n| {
                names
                    .get(n)
                    .cloned()
                    .ok_or_else(|| format!("unresolved pin on {path}"))
            })
            .collect::<std::result::Result<_, _>>()?;
        let volts = caps.nodes.iter().map(|&n| voltage(x, n)).collect();
        out.push(InfoRow {
            point,
            order,
            time,
            path,
            kind,
            region,
            reversed,
            vov,
            headroom,
            headroom_kind,
            gm,
            gds,
            ft,
            caps,
            nets,
            volts,
        });
    }
    // The device cursors follow assembly order. Reports retain card order.
    out.sort_unstable_by_key(|row| row.order);
    // Keep useful rows in a mixed deck, but never report an empty success
    // when every device failed reduction.
    if out.is_empty() {
        if let Some(((_, path), err)) = unreduced.first_key_value() {
            return Err(format!("{path}: {err}").into());
        }
    }
    omitted.append(&mut unreduced);
    let mut storage = Vec::new();
    if kind == Kind::Captab {
        let mut add = |name: &str, caps: zams_solve::Result<TerminalCaps>| {
            let caps = match caps {
                Ok(caps) => caps,
                Err(err) => {
                    omitted.insert((point, deck.probe_name(name).into()), err.to_string());
                    return;
                }
            };
            // A control may only set a capacitance coefficient. Include
            // it as a terminal only if its charge derivative is nonzero.
            let n = caps.nodes.len();
            let first = storage.len();
            for (k, &v) in caps.c.iter().enumerate() {
                if v == 0. {
                    continue;
                }
                let a = names.get(&caps.nodes[k / n]);
                let b = names.get(&caps.nodes[k % n]);
                let (Some(a), Some(b)) = (a, b) else {
                    storage.truncate(first);
                    omitted.insert(
                        (point, deck.probe_name(name).into()),
                        "non-voltage charge control".into(),
                    );
                    return;
                };
                if a != b {
                    storage.push((a.clone(), b.clone(), v));
                }
            }
        };
        for (i, (_, e)) in cards.iter().filter(|(_, e)| e.kind == 'd').enumerate() {
            add(&e.name, c.diode_caps(i, x));
        }
        for (i, (_, e)) in cards.iter().filter(|(_, e)| e.kind == 'j').enumerate() {
            add(&e.name, c.jfet_caps(i, x));
        }
        for (name, caps) in c.charge_caps(x, time.unwrap_or(0.)) {
            add(name, caps);
        }
    }
    Ok(Sample { rows: out, storage })
}

fn bjt_region(be: f64, headroom: f64) -> f64 {
    if be <= 0. && headroom >= 0. {
        0.
    } else if headroom < 0. {
        1.
    } else {
        2.
    }
}

#[derive(Default)]
struct Pair {
    ij: f64,
    ji: f64,
    fixed: f64,
    cc: f64,
    cg: f64,
    base: f64,
}
impl Pair {
    fn total(&self) -> f64 {
        -self.ij + self.fixed + self.cc + self.cg
    }
    fn delta(&self) -> f64 {
        self.base - self.ij + self.cc + self.cg
    }
}
type Pairs = BTreeMap<(String, String), Pair>;

// Store each unordered net pair once, retaining both directed derivatives.
// For a shunt i is the signal net and j is ground.
fn entry<'a>(pairs: &'a mut Pairs, a: &str, b: &str) -> Option<(&'a mut Pair, bool)> {
    if a == b {
        return None;
    }
    let forward = b == "0" || (a != "0" && a < b);
    let key = if forward {
        (a.into(), b.into())
    } else {
        (b.into(), a.into())
    };
    Some((pairs.entry(key).or_default(), forward))
}

fn devices(pairs: &mut Pairs, sample: &Sample, owners: &BTreeMap<String, String>, baseline: bool) {
    let mut add = |a: &String, b: &String, v: f64| {
        let a = owners.get(a).unwrap_or(a);
        let b = owners.get(b).unwrap_or(b);
        if let Some((pair, forward)) = entry(pairs, a, b) {
            if baseline {
                if forward {
                    pair.base += v;
                }
            } else if forward {
                pair.ij += v;
            } else {
                pair.ji += v;
            }
        }
    };
    for row in &sample.rows {
        let n = row.nets.len();
        for (i, a) in row.nets.iter().enumerate() {
            for (j, b) in row.nets.iter().enumerate() {
                add(a, b, row.caps.c[i * n + j]);
            }
        }
    }
    for (a, b, v) in &sample.storage {
        add(a, b, *v);
    }
}
fn fixed(pairs: &mut Pairs, c: &Circuit) -> Result<()> {
    let names = names(c);
    for &(p, n, value) in c.fixed_capacitors() {
        let a = names.get(&p).ok_or("private fixed capacitor terminal")?;
        let b = names.get(&n).ok_or("private fixed capacitor terminal")?;
        if let Some((pair, _)) = entry(pairs, a, b) {
            pair.fixed += value;
        }
    }
    Ok(())
}

pub(crate) struct Report {
    kind: Kind,
    limit: usize,
    minimum: Option<f64>,
    rows: Vec<InfoRow>,
    pairs: Vec<(usize, Option<f64>, String, String, Pair)>,
    points: Vec<String>,
    samples: Vec<String>,
    omitted: Omissions,
    extracted: bool,
}

impl Report {
    fn new(deck: &LoadedDeck, point: usize, kind: Kind) -> Self {
        let coordinates = deck
            .coordinates
            .iter()
            .map(|(key, value)| format!("{}:{value}", quote(key)))
            .collect::<Vec<_>>()
            .join(",");
        Self {
            kind,
            limit: usize::MAX,
            minimum: None,
            rows: vec![],
            pairs: vec![],
            samples: vec![],
            omitted: BTreeMap::new(),
            points: vec![format!(
                r#"{{"point":{point},"coordinates":{{{coordinates}}}}}"#
            )],
            extracted: deck.parasitics.is_some(),
        }
    }
    pub(crate) fn merge(&mut self, mut other: Self) -> Result<()> {
        if self.kind != other.kind {
            return Err("inconsistent sweep info".into());
        }
        self.rows.append(&mut other.rows);
        self.pairs.append(&mut other.pairs);
        self.points.append(&mut other.points);
        self.samples.append(&mut other.samples);
        self.omitted.append(&mut other.omitted);
        Ok(())
    }
    fn sample(
        &mut self,
        deck: &LoadedDeck,
        c: &Circuit,
        x: &[f64],
        point: usize,
        time: Option<f64>,
        base: Option<(&Circuit, &Sample)>,
    ) -> Result<()> {
        let sample = rows(deck, c, x, point, time, self.kind, &mut self.omitted)?;
        if let Some(t) = time {
            let volts = c
                .named_nodes()
                .map(|(name, n)| format!("{}:{}", quote(name), voltage(x, n)))
                .collect::<Vec<_>>()
                .join(",");
            self.samples.push(format!(
                r#"{{"point":{point},"time":{t},"voltages":{{{volts}}}}}"#
            ));
        }
        if self.kind == Kind::Captab {
            let mut pairs = Pairs::new();
            let mut owners = BTreeMap::new();
            if let Some(rc) = &deck.parasitics {
                let (schematic, original) = base.ok_or("missing schematic reference for captab")?;
                owners = rc.cap_owners(schematic)?;
                devices(&mut pairs, original, &BTreeMap::new(), true);
                fixed(&mut pairs, schematic)?;
                // Network already matched mirrored SPEF couplings.
                for (p, n, value) in rc.capacitances() {
                    let (p, n) = (&owners[p], &owners[n]);
                    if let Some((pair, _)) = entry(&mut pairs, p, n) {
                        if p == "0" || n == "0" {
                            pair.cg += value;
                        } else {
                            pair.cc += value;
                        }
                    }
                }
            } else {
                fixed(&mut pairs, c)?;
            }
            devices(&mut pairs, &sample, &owners, false);
            self.pairs.extend(
                pairs
                    .into_iter()
                    .map(|((a, b), pair)| (point, time, a, b, pair)),
            );
        }
        self.rows.extend(sample.rows);
        Ok(())
    }
}

pub(crate) fn reference(
    flags: &Flags,
    point: usize,
    transient: bool,
    extracted: bool,
) -> Result<LoadedDeck> {
    let mut flags = flags.clone();
    if !extracted {
        flags.remove("--parasitics");
    }
    let (cards, network) = crate::deck::load_inputs(
        Path::new(&flags["--netlist"]),
        &flags,
        false,
        Some(if transient { "tran" } else { "op" }),
    )?;
    let mut plan = DeckPlan::new(&cards, &flags, network)?;
    if !transient {
        plan.line_domain = crate::mtline::Domain::Frequency;
    }
    plan.point(point, &plan.models)
}

fn bias(deck: &LoadedDeck, table: &Table) -> Result<(Circuit, Vec<f64>)> {
    let mut c = table.dc_circuit(deck, 1)?;
    let x = super::dc_bias(deck, &mut c, &mut None)?;
    deck.check_swept_bias(&c, &x)?;
    Ok((c, x))
}
pub(super) fn op(deck: &LoadedDeck, flags: &Flags, table: &mut Table, kind: Kind) -> Result<()> {
    let point = table.run;
    let mut report = Report::new(deck, point, kind);
    if flags.contains_key("--top-k") {
        report.limit = usize::try_from(super::count(flags, "--top-k")?)?;
    }
    report.minimum = flags
        .get("--headroom-min")
        .map(|s| crate::number("--headroom-min", s))
        .transpose()?;
    let base = if kind == Kind::Captab && deck.parasitics.is_some() {
        let original = reference(flags, point, false, false)?;
        let (c, x) = bias(&original, table)?;
        let devices = rows(&original, &c, &x, point, None, kind, &mut report.omitted)?;
        Some((c, devices))
    } else {
        None
    };
    let (c, x) = bias(deck, table)?;
    table.osdi_warnings.extend(deck.osdi_warnings(false));
    report.sample(
        deck,
        &c,
        &x,
        point,
        None,
        base.as_ref().map(|(c, r)| (c, r)),
    )?;
    table.info = Some(report);
    Ok(())
}

pub(crate) fn transient(
    deck: &LoadedDeck,
    point: usize,
    request: &Request,
    c: Circuit,
    config: zams_solve::Config,
    stop: f64,
    schematic: Option<&LoadedDeck>,
) -> Result<Report> {
    let mut report = Report::new(deck, point, request.kind);
    let mut baseline = vec![];
    let original = if let Some(base) = schematic {
        let circuit = base.circuit()?;
        landings(
            base,
            request,
            circuit.worker_clone()?,
            config.clone(),
            stop,
            |sim| {
                baseline.push(rows(
                    base,
                    &sim.circuit,
                    &sim.x,
                    point,
                    Some(sim.time),
                    Kind::Captab,
                    &mut report.omitted,
                )?);
                Ok(())
            },
        )?;
        Some(circuit)
    } else {
        None
    };
    let mut samples = baseline.iter();
    landings(deck, request, c, config, stop, |sim| {
        let base = original.as_ref().zip(samples.next());
        report.sample(deck, &sim.circuit, &sim.x, point, Some(sim.time), base)
    })?;
    Ok(report)
}

// The worker follows the ordinary accepted mesh. Each interior target
// branches from the same left endpoint, even for several in one step.
fn landings(
    deck: &LoadedDeck,
    request: &Request,
    c: Circuit,
    config: zams_solve::Config,
    stop: f64,
    mut sample: impl FnMut(&zams_solve::Simulator) -> Result<()>,
) -> Result<()> {
    if request.times.iter().any(|&t| t > 0.)
        && (0..)
            .map_while(|i| c.osdi_model_info(i))
            .any(|m| m.uses_abstime)
    {
        return Err("infotimes at positive time unsupported for uses_abstime models".into());
    }
    let res = deck.resistances(&c)?;
    let mut sim = crate::sim::start_transient(deck, c, config, &res)?;
    let mut times = request.times.iter().copied().peekable();
    if let Some(t) = times.next_if_eq(&0.) {
        if sim.time.to_bits() != t.to_bits() {
            return Err("failed exact landing at zero".into());
        }
        sample(&sim)?;
    }
    crate::sim::prepare_transient(&mut sim, deck, &res)?;
    while let Some(&next) = times.peek() {
        let before = (next <= sim.time + 2. * sim.config.max_step)
            .then(|| sim.snapshot())
            .transpose()?;
        let (step, _) = sim.step(stop)?;
        res.check_endpoint(&sim, &step)?;
        if step.end < next {
            continue;
        }
        let after = sim.snapshot()?;
        while let Some(t) = times.next_if(|&t| t <= step.end) {
            if t < step.end {
                sim.restore(before.as_ref().ok_or("missing infotimes snapshot")?)?;
                while sim.time < t {
                    let (part, _) = sim.step(t)?;
                    res.check_endpoint(&sim, &part)?;
                }
            }
            if sim.time.to_bits() != t.to_bits() {
                return Err(format!("failed exact landing at {t}").into());
            }
            sample(&sim)?;
            sim.restore(&after)?;
        }
    }
    Ok(())
}

fn number(v: Option<f64>) -> String {
    v.filter(|x| x.is_finite())
        .map_or_else(|| "null".into(), |x| x.to_string())
}
fn strings(values: &[String]) -> String {
    values
        .iter()
        .map(|s| quote(s))
        .collect::<Vec<_>>()
        .join(",")
}

impl InfoRow {
    fn cutoff(&self) -> bool {
        self.region == Some(0.)
    }
    fn rank(&self) -> Option<f64> {
        self.headroom.filter(|v| v.is_finite())
    }
    fn json(&self, minimum: Option<f64>) -> String {
        let mut status = vec![];
        if self.cutoff() {
            status.push("cutoff");
        } else if self.kind == "jfet" && self.headroom.is_none() {
            status.push("missing headroom (intrinsic voltages behind RD/RS unavailable)");
        } else if self.rank().is_none() {
            status.push("missing headroom");
        } else if self.headroom.zip(minimum).is_some_and(|(v, min)| v < min) {
            status.push("below minimum");
        }
        if self.region.is_none() {
            status.push("missing region");
        }
        if self.headroom_kind != "vbc" && self.vov.is_none() {
            status.push("missing overdrive");
        }
        let gain = self
            .gm
            .zip(self.gds)
            .filter(|(_, d)| *d > 0.)
            .map(|(g, d)| g / d)
            .filter(|v| v.is_finite());
        if gain.is_none() {
            status.push("gm/gds unavailable");
        }
        let c = &self.caps;
        let (residual, tolerance) = c.conservation();
        if residual > tolerance {
            status.push("charge conservation failed");
        }
        let n = c.pins.len();
        let mos = c
            .pins
            .iter()
            .take(4)
            .map(String::as_str)
            .eq(["d", "g", "s", "b"]);
        let ft = if mos && self.kind == "osdi" {
            self.gm
                .and_then(|gm| zams_solve::DevicePoint::transition_frequency(gm, c.c[n + 1]))
        } else {
            self.ft
        };
        if ft.is_none() {
            status.push("fT unavailable");
        }
        if status.is_empty() {
            status.push("ok");
        }
        let mut out = format!(
            r#"{{"point":{},"time":{},"path":{},"kind":"{}","region":{},"reversed":{},"vov":{},"headroom":{},"headroom_kind":"{}","gm":{},"gds":{},"gm_over_gds":{},"ft":{},"status":{}"#,
            self.point,
            number(self.time),
            quote(&self.path),
            self.kind,
            number(self.region),
            self.reversed
                .map_or_else(|| "null".into(), |b| b.to_string()),
            number(self.vov),
            number(self.headroom),
            self.headroom_kind,
            number(self.gm),
            number(self.gds),
            number(gain),
            number(ft),
            quote(&status.join(", "))
        );
        write!(out,r#","volts":{:?},"caps":{{"pins":[{}],"nets":[{}],"c":{:?},"reduction":"{:?}","law":"{:?}","isothermal":true,"residual":{},"tolerance":{}}}"#,self.volts,strings(&c.pins),strings(&self.nets),c.c,c.reduction,c.law,residual,tolerance).unwrap();
        if mos {
            for (name, i, j) in [
                ("cgg", 1, 1),
                ("cgs", 1, 2),
                ("cgd", 1, 0),
                ("cdg", 0, 1),
                ("cgb", 1, 3),
                ("cdb", 0, 3),
            ] {
                let v = c.c[i * n + j];
                write!(out, r#","{name}_F":{}"#, if i == j { v } else { -v }).unwrap();
            }
        } else if self.headroom_kind == "vbc" {
            write!(out, r#","cbb_F":{}"#, c.c[n + 1]).unwrap();
        }
        out.push('}');
        out
    }
}

impl Report {
    pub(crate) fn write(mut self, writer: impl Write) -> Result<()> {
        let mut out = std::io::BufWriter::new(writer);
        let kind = match self.kind {
            Kind::Oppoint => "oppoint",
            Kind::Captab => "captab",
        };
        write!(
            out,
            r#"{{"schema":"zams.info/1","schema_version":1,"info":"{kind}","points":[{}],"samples":[{}],"rows":["#,
            self.points.join(","),
            self.samples.join(",")
        )?;
        let mut hierarchy = BTreeMap::new();
        if self.kind == Kind::Oppoint {
            self.rows.sort_by(|a, b| {
                let rank = match (a.rank(), b.rank()) {
                    (Some(x), Some(y)) => x.total_cmp(&y),
                    (x, y) => x.is_some().cmp(&y.is_some()),
                };
                rank.then(a.point.cmp(&b.point)).then(a.order.cmp(&b.order))
            });
            for row in self.rows.iter().filter(|r| !r.cutoff()) {
                let mut path = row.path.as_str();
                while let Some((parent, _)) = path.rsplit_once('.') {
                    hierarchy.entry(parent).or_insert(row);
                    path = parent;
                }
            }
        }
        let visible = |r: &&InfoRow| self.kind == Kind::Captab || !r.cutoff();
        let limit = if self.kind == Kind::Captab {
            usize::MAX
        } else {
            self.limit
        };
        for (i, row) in self.rows.iter().filter(visible).take(limit).enumerate() {
            if i > 0 {
                write!(out, ",")?;
            }
            write!(out, "{}", row.json(self.minimum))?;
        }
        write!(out, r#"],"cutoff":["#)?;
        for (i, row) in self
            .rows
            .iter()
            .filter(|r| self.kind == Kind::Oppoint && r.cutoff())
            .enumerate()
        {
            if i > 0 {
                write!(out, ",")?;
            }
            write!(out, "{}", row.json(self.minimum))?;
        }
        write!(out, r#"],"hierarchy":["#)?;
        for (i, (path, row)) in hierarchy.into_iter().enumerate() {
            if i > 0 {
                write!(out, ",")?;
            }
            write!(
                out,
                r#"{{"path":{},"worst":{},"headroom":{},"point":{},"time":{}}}"#,
                quote(path),
                quote(&row.path),
                number(row.headroom),
                row.point,
                number(row.time)
            )?;
        }
        write!(out, r#"],"pairs":["#)?;
        let score = |p: &Pair| {
            if self.extracted {
                p.delta().abs()
            } else {
                p.total().abs()
            }
        };
        self.pairs.sort_by(|a, b| {
            score(&b.4)
                .total_cmp(&score(&a.4))
                .then(a.2.cmp(&b.2))
                .then(a.3.cmp(&b.3))
                .then(a.0.cmp(&b.0))
        });
        for (i, (point, time, a, b, p)) in self.pairs.iter().take(self.limit).enumerate() {
            if i > 0 {
                write!(out, ",")?;
            }
            let delta = if self.extracted { p.delta() } else { 0. };
            write!(
                out,
                r#"{{"point":{point},"time":{},"i":{},"j":{},"device_ij":{},"device_ji":{},"nonreciprocal":{},"ground":{},"fixed_C":{},"pex_Cc":{},"pex_Cg":{},"total":{},"total_ji":{},"schematic":{},"device_bias_shift":{},"delta":{}}}"#,
                number(*time),
                quote(a),
                quote(b),
                p.ij,
                p.ji,
                p.ij - p.ji,
                p.cg,
                p.fixed,
                p.cc,
                p.cg,
                p.total(),
                -p.ji + p.fixed + p.cg + p.cc,
                if self.extracted {
                    p.fixed - p.base
                } else {
                    p.total()
                },
                if self.extracted { p.base - p.ij } else { 0. },
                delta
            )?;
        }
        if self.kind == Kind::Captab || !self.omitted.is_empty() {
            write!(out, r#"],"omitted":["#)?;
            // Preserve the sorted list of names for existing readers. A sweep
            // can report the same device successfully at other points.
            let paths: BTreeSet<_> = self.omitted.keys().map(|(_, path)| path).collect();
            for (i, name) in paths.into_iter().enumerate() {
                if i > 0 {
                    write!(out, ",")?;
                }
                write!(out, "{}", quote(name))?;
            }
            if self.points.len() > 1 && !self.omitted.is_empty() {
                write!(out, r#"],"omissions":["#)?;
                for (i, ((point, name), reason)) in self.omitted.iter().enumerate() {
                    if i > 0 {
                        write!(out, ",")?;
                    }
                    write!(
                        out,
                        r#"{{"point":{point},"path":{},"reason":{}}}"#,
                        quote(name),
                        quote(reason)
                    )?;
                    eprintln!("warning: {kind} omitted {name} at point {point}: {reason}");
                }
            } else {
                for ((_, name), reason) in &self.omitted {
                    eprintln!("warning: {kind} omitted {name}: {reason}");
                }
            }
        }
        writeln!(out, "]}}")?;
        Ok(out.flush()?)
    }
}
