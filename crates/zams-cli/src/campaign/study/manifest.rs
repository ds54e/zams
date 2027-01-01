use super::*;

#[derive(Default, Debug, PartialEq)]
pub(super) struct Study {
    pub seed: u64,
    pub runs: u64,
    pub variation: String,
    pub dut: String,
    pub corners: Vec<String>,
    pub temps: Vec<f64>,
    pub sets: BTreeMap<String, Vec<String>>,
    pub tests: Vec<Test>,
    pub specs: Vec<Limit>,
}
#[derive(Default, Debug, PartialEq)]
pub(super) struct Test {
    pub name: String,
    pub netlist: String,
    pub analysis: String,
    pub options: Flags,
    pub params: BTreeMap<String, Binding>,
    pub capture: Vec<Capture>,
    pub calc: Vec<Calc>,
}
#[derive(Default, Debug, PartialEq)]
pub(super) struct Capture {
    pub name: String,
    pub kind: String,
    pub probe: String,
    pub n: usize,
    pub start: f64,
    pub step: Option<f64>,
    pub initial: f64,
    pub target: f64,
    pub bits: usize,
    pub grid: Vec<f64>,
    pub drives: String,
    pub unit: String,
}
#[derive(Default, Debug, PartialEq)]
pub(super) struct Calc {
    pub name: String,
    pub op: String,
    pub input: String,
    pub bin: usize,
    pub window: String,
    pub harmonics: usize,
    pub bits: usize,
    pub fit: String,
    pub mode: String,
    pub index: Option<usize>,
    pub lsb: f64,
    pub mask: Vec<[f64; 2]>,
    pub unit: String,
    pub carrier: Option<f64>,
}
#[derive(Default, Debug, PartialEq)]
pub(super) struct Limit {
    pub name: String,
    pub test: String,
    pub calc: String,
    pub min: Option<f64>,
    pub max: Option<f64>,
}

fn scalar(j: &mut Json) -> Result<String> {
    if j.rest().starts_with('"') {
        j.string()
    } else {
        Ok(j.number()?.into())
    }
}
pub(super) fn value(j: &mut Json) -> Result<f64> {
    let x = crate::expr::scalar(&scalar(j)?)?;
    if !x.is_finite() {
        return Err("nonfinite study value".into());
    }
    Ok(x)
}
fn capture(j: &mut Json) -> Result<Capture> {
    let mut c = Capture {
        kind: "scalar".into(),
        ..Default::default()
    };
    if j.rest().starts_with('"') {
        c.probe = j.string()?;
    } else {
        // Kind may come last. Check presence even for explicit zero values.
        let mut start = None;
        let mut unit = None;
        j.object(|k, j| {
            match k {
                "name" => c.name = j.string()?,
                "kind" => c.kind = j.string()?.to_ascii_lowercase(),
                "probe" => c.probe = j.string()?,
                "n" => c.n = j.number()?.parse()?,
                "start" | "t0" => start = Some(value(j)?),
                "step" => c.step = Some(value(j)?),
                "bits" => c.bits = j.number()?.parse()?,
                "initial" => c.initial = value(j)?,
                "final" => c.target = value(j)?,
                "grid" => {
                    c.grid = j.array(value)?;
                    if c.grid.is_empty() {
                        return Err("empty capture grid".into());
                    }
                }
                "drives" => c.drives = j.string()?,
                "unit" => unit = Some(j.string()?),
                _ => return Err(format!("unknown capture field {k}").into()),
            }
            Ok(())
        })?;
        if unit.is_some() && c.kind != "psd" {
            return Err(format!("capture unit does not apply to {}", c.kind).into());
        }
        if start.is_some() && !matches!(c.kind.as_str(), "samples" | "strobe" | "settling") {
            return Err(format!("capture start/t0 does not apply to {}", c.kind).into());
        }
        c.start = start.unwrap_or_default();
        c.unit = unit.unwrap_or_default();
    }
    if c.name.is_empty() {
        c.name.clone_from(&c.probe)
    }
    if c.probe.is_empty() {
        c.probe.clone_from(&c.name)
    }
    if c.n > 65535
        || c.grid.len() > 65535
        || c.start < 0.
        || c.step.is_some_and(|x| x <= 0.)
        || c.bits > 52
    {
        return Err("invalid capture dimensions".into());
    }
    Ok(c)
}
fn calculator(j: &mut Json) -> Result<Calc> {
    let mut c = Calc {
        window: "rect".into(),
        harmonics: 5,
        fit: "endpoint".into(),
        mode: "dac".into(),
        ..Default::default()
    };
    j.object(|k, j| {
        match k {
            "name" => c.name = j.string()?,
            "op" => c.op = j.string()?.to_ascii_lowercase(),
            "input" | "capture" => c.input = j.string()?,
            "bin" => c.bin = j.number()?.parse()?,
            "window" => c.window = j.string()?,
            "harmonics" => c.harmonics = j.number()?.parse()?,
            "bits" => c.bits = j.number()?.parse()?,
            "fit" => c.fit = j.string()?,
            "mode" => c.mode = j.string()?,
            "index" => c.index = Some(j.number()?.parse()?),
            "lsb" => c.lsb = value(j)?,
            "unit" => c.unit = j.string()?,
            "carrier" => c.carrier = Some(value(j)?),
            "mask" => {
                c.mask = j.array(|j| {
                    j.array(value)?
                        .try_into()
                        .map_err(|_| "expected [frequency,dB]".into())
                })?
            }
            _ => return Err(format!("unknown calc field {k}").into()),
        }
        Ok(())
    })?;
    Ok(c)
}
#[derive(Debug, PartialEq)]
pub(super) struct Binding {
    pub from_test: String,
    pub calc: String,
    pub nominal: Option<f64>,
}

impl Binding {
    pub fn calculator<'a>(&self, study: &'a Study) -> Option<&'a Calc> {
        study
            .tests
            .iter()
            .find(|t| t.name == self.from_test)
            .and_then(|t| t.calc.iter().find(|c| c.name == self.calc))
    }
}

fn binding(j: &mut Json) -> Result<Binding> {
    let (mut from_test, mut calc, mut nominal) = (None, None, None);
    j.object(|key, j| {
        match key {
            "from_test" => from_test = Some(j.string()?),
            "calc" => calc = Some(j.string()?),
            "nominal" => nominal = Some(value(j)?),
            _ => return Err(format!("unknown study parameter field {key}").into()),
        }
        Ok(())
    })?;
    Ok(Binding {
        from_test: from_test.ok_or("missing from_test")?,
        calc: calc.ok_or("missing from_test calc")?,
        nominal,
    })
}

fn test(j: &mut Json) -> Result<Test> {
    let mut t = Test::default();
    j.object(|k, j| {
        match k {
            "name" => t.name = j.string()?,
            "netlist" => t.netlist = j.string()?,
            "analysis" if j.rest().starts_with('"') => t.analysis = j.string()?,
            "analysis" => j.object(|key, j| {
                match key {
                    "kind" => t.analysis = j.string()?,
                    "parasitics" | "period" | "sv" | "veryl" | "filelist" | "top" | "connect"
                    | "digital_backend" | "digital_bin" | "mode" | "tick" | "max_step"
                    | "config" => {
                        let flag = if key == "filelist" {
                            "-f".into()
                        } else {
                            format!("--{}", key.replace('_', "-"))
                        };
                        t.options.insert(flag, scalar(j)?);
                    }
                    _ => return Err(format!("unknown analysis field {key}").into()),
                }
                Ok(())
            })?,
            "params" => j.object(|name, j| {
                if name.len() > 128
                    || !crate::front::parameters::ordinary_parameter(name)
                    || t.params
                        .insert(name.to_ascii_lowercase(), binding(j)?)
                        .is_some()
                {
                    return Err(format!("invalid or duplicate study parameter {name:?}").into());
                }
                Ok(())
            })?,
            "capture" => t.capture = j.array(capture)?,
            "calc" => t.calc = j.array(calculator)?,
            _ => return Err(format!("unknown study test field {k}").into()),
        }
        Ok(())
    })?;
    if !matches!(
        t.analysis.as_str(),
        "dc" | "ac" | "stb" | "noise" | "tran" | "pss" | "cosim"
    ) || t.netlist.is_empty()
        || t.capture.is_empty()
        || !t
            .name
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b"_-".contains(&b))
    {
        return Err("invalid study test name, netlist, analysis or capture".into());
    }
    if t.options.keys().any(|k| {
        if k == "--parasitics" {
            t.analysis == "cosim"
        } else if k == "--period" {
            t.analysis != "pss"
        } else {
            t.analysis != "cosim"
        }
    }) {
        return Err("option does not apply to this analysis".into());
    }
    let mut names = BTreeSet::new();
    for c in &t.capture {
        if !c.grid.is_empty()
            && (!matches!(t.analysis.as_str(), "ac" | "stb" | "noise")
                || matches!(c.kind.as_str(), "measure" | "device"))
        {
            return Err(format!("capture grid does not apply to {} {}", t.analysis, c.kind).into());
        }
        let valid = match c.kind.as_str() {
            "scalar" | "device" => true,
            "measure" => matches!(t.analysis.as_str(), "dc" | "tran" | "ac" | "cosim"),
            "levels" => t.analysis == "dc",
            "samples" | "strobe" => t.analysis == "tran" && c.n > 0,
            "settling" => t.analysis == "tran" && c.bits > 0 && c.initial != c.target,
            "complex" => t.analysis == "ac",
            "psrr" | "cmrr" => t.analysis == "ac" && !c.drives.is_empty(),
            "psd" => {
                t.analysis == "noise"
                    && matches!(
                        c.unit.as_str(),
                        "V²/Hz" | "V^2/Hz" | "V/√Hz" | "V/sqrt(Hz)" | "dBc/Hz"
                    )
            }
            _ => false,
        };
        if !valid || c.name.is_empty() || !names.insert(&c.name) {
            return Err(format!("invalid or duplicate capture {} ({})", c.name, c.kind).into());
        }
    }
    for c in &mut t.calc {
        if c.input.is_empty() && t.capture.len() == 1 {
            c.input.clone_from(&t.capture[0].name)
        }
        if c.name.is_empty()
            || !names.insert(&c.name)
            || !t.capture.iter().any(|x| x.name == c.input)
        {
            return Err("invalid calc name or capture reference".into());
        }
    }
    Ok(t)
}

pub(super) fn limits(j: &mut Json) -> Result<Vec<Limit>> {
    j.array(|j| {
        let mut s = Limit::default();
        j.object(|k, j| {
            match k {
                "name" => s.name = j.string()?,
                "test" => s.test = j.string()?,
                "calc" => s.calc = j.string()?,
                "min" => s.min = Some(value(j)?),
                "max" => s.max = Some(value(j)?),
                _ => return Err(format!("unknown spec field {k}").into()),
            }
            Ok(())
        })?;
        if s.min.is_none() && s.max.is_none() || s.min.zip(s.max).is_some_and(|(lo, hi)| lo > hi) {
            return Err("invalid spec limits".into());
        }
        Ok(s)
    })
}
impl Study {
    pub fn parse(src: &str) -> Result<Self> {
        let mut j = Json::new(src, "study");
        let mut s = Self {
            variation: "all".into(),
            ..Default::default()
        };
        let mut schema = String::new();
        let mut seed = None;
        let mut sets = Vec::new();
        j.object(|k, j| {
            match k {
                "schema" => schema = j.string()?,
                "seed" => seed = Some(j.number()?.parse()?),
                "runs" => s.runs = j.number()?.parse()?,
                "variation" => s.variation = j.string()?,
                "dut" => s.dut = j.string()?.to_ascii_lowercase(),
                "corners" => {
                    s.corners = j.array(|j| {
                        if j.rest().starts_with('"') {
                            return j.string();
                        }
                        let (mut name, mut file) = (String::new(), String::new());
                        j.object(|k, j| {
                            match k {
                                "name" => name = j.string()?,
                                "file" => file = j.string()?,
                                _ => return Err("unknown corner field".into()),
                            }
                            Ok(())
                        })?;
                        Ok(format!("{name}={file}"))
                    })?
                }
                "temps" => s.temps = j.array(value)?,
                "sets" => j.object(|key, j| {
                    let values = if j.rest().starts_with('[') {
                        j.array(scalar)?
                    } else {
                        vec![scalar(j)?]
                    };
                    if values.is_empty()
                        || key.contains(['=', '\0'])
                        || values.iter().any(|v| v.contains('\0'))
                    {
                        return Err("invalid set axis".into());
                    }
                    sets.push((key.to_owned(), values));
                    Ok(())
                })?,
                "tests" => s.tests = j.array(test)?,
                "specs" => s.specs = limits(j)?,
                _ => return Err(format!("unknown study field {k}").into()),
            }
            Ok(())
        })?;
        s.seed = seed.ok_or("missing study seed")?;
        if !j.rest().is_empty()
            || schema != "zams.study/1"
            || s.runs == 0
            || s.tests.is_empty()
            || s.dut.is_empty()
            || !matches!(s.variation.as_str(), "all" | "mismatch" | "process")
        {
            return Err("invalid zams.study/1 manifest".into());
        }
        // A connect map can qualify a SPICE parameter with a case-sensitive
        // island name. The tests may follow the sets in the manifest.
        let mapped = s.tests.iter().any(|t| t.options.contains_key("--connect"));
        for (mut key, values) in sets {
            let start = key.find('.').filter(|_| mapped).map_or(0, |i| i + 1);
            key[start..].make_ascii_lowercase();
            if s.sets.insert(key, values).is_some() {
                return Err("invalid set axis".into());
            }
        }
        let mut names = BTreeSet::new();
        if s.tests
            .iter()
            .any(|t| t.name.is_empty() || !names.insert(&t.name))
        {
            return Err("empty or duplicate test name".into());
        }
        crate::limits::trials(s.tests.len(), s.runs)?;
        if s.tests.iter().any(|t| !t.params.is_empty()) {
            s.order_dependencies()?;
        }
        s.validate_specs()?;
        Ok(s)
    }
    // Kahn's algorithm with manifest order as the tie breaker.
    fn order_dependencies(&mut self) -> Result<()> {
        let indices: BTreeMap<_, _> = self
            .tests
            .iter()
            .enumerate()
            .map(|(i, t)| (t.name.as_str(), i))
            .collect();
        let mut pending = Vec::new();
        let mut consumers = vec![vec![]; self.tests.len()];
        let mut ready = BTreeSet::new();
        for (i, t) in self.tests.iter().enumerate() {
            pending.push(t.params.len());
            if t.params.is_empty() {
                ready.insert(i);
            }
            for (name, b) in &t.params {
                if self.sets.contains_key(name) {
                    return Err(format!("parameter {name} also defined in sets").into());
                }
                let &source = indices
                    .get(b.from_test.as_str())
                    .ok_or_else(|| format!("unknown from_test {}", b.from_test))?;
                if source == i {
                    return Err(format!("{} references itself", t.name).into());
                }
                // Every Calc reduces a capture to one f64. Raw captures can be vectors.
                if !self.tests[source].calc.iter().any(|c| c.name == b.calc) {
                    return Err(format!("unknown from_test calc {}.{}", b.from_test, b.calc).into());
                }
                consumers[source].push(i);
            }
        }
        let mut ordered = Vec::new();
        while let Some(i) = ready.pop_first() {
            ordered.push(std::mem::take(&mut self.tests[i]));
            for &next in &consumers[i] {
                pending[next] -= 1;
                if pending[next] == 0 {
                    ready.insert(next);
                }
            }
        }
        if ordered.len() != self.tests.len() {
            return Err("cycle in from_test dependencies".into());
        }
        self.tests = ordered;
        Ok(())
    }

    pub fn validate_specs(&self) -> Result<()> {
        let mut names = BTreeSet::new();
        for l in &self.specs {
            if l.name.is_empty()
                || !names.insert(&l.name)
                || !self.tests.iter().any(|t| {
                    t.name == l.test
                        && (t.calc.iter().any(|c| c.name == l.calc)
                            || t.capture.iter().any(|c| c.name == l.calc))
                })
            {
                return Err(format!("invalid or duplicate spec {}", l.name).into());
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn capture_rejects_unused_fields() {
        let parse = |analysis: &str, fields: &str| {
            let src = format!(
                r#"{{"name":"t","netlist":"t.sp","capture":[{{"probe":"q",{fields}}}],"analysis":"{analysis}"}}"#
            );
            test(&mut Json::new(&src, "study"))
        };
        for (analysis, fields, key) in [
            ("noise", r#""unit":"V/√Hz""#, "unit"),
            ("tran", r#""start":"1u""#, "start"),
            ("tran", r#""t0":0,"kind":"scalar""#, "t0"),
            ("tran", r#""kind":"samples","n":1,"grid":["1u"]"#, "grid"),
            ("ac", r#""kind":"measure","grid":[1000]"#, "grid"),
        ] {
            let err = parse(analysis, fields).unwrap_err().to_string();
            assert!(err.contains(key), "{err}");
        }
        parse("noise", r#""unit":"V/√Hz","kind":"psd","grid":[1000]"#).unwrap();
        parse("ac", r#""grid":[1000]"#).unwrap();
        parse("tran", r#""start":"1u","kind":"samples","n":1"#).unwrap();
    }

    #[test]
    fn issue_1532_only_connect_maps_preserve_set_prefix_case() -> Result<()> {
        for analysis in [r#""dc""#, r#"{"kind":"cosim","connect":"map.json"}"#] {
            let study = format!(
                r#"{{"schema":"zams.study/1","seed":1,"runs":1,"dut":"xdut",
                "sets":{{"X1.RL":1,"BIAS":2}},
                "tests":[{{"name":"test","analysis":{analysis},"netlist":"a.sp","capture":["v(x)"]}}]}}"#
            );
            let parsed = Study::parse(&study)?;
            assert!(parsed.sets.contains_key("bias"));
            let mapped = analysis.contains("connect");
            assert!(parsed
                .sets
                .contains_key(if mapped { "X1.rl" } else { "x1.rl" }));
            let duplicate = study.replace(r#""BIAS""#, r#""x1.rl""#);
            assert_eq!(Study::parse(&duplicate).is_ok(), mapped);
            assert!(Study::parse(&duplicate.replace("x1.rl", "X1.rl")).is_err());
        }
        Ok(())
    }

    #[test]
    fn from_test_orders_multiple_inputs_and_rejects_set_collisions() -> Result<()> {
        let src = r#"{"schema":"zams.study/1","seed":1,"runs":1,"dut":"xdut",
            "tests":[
              {"name":"load","analysis":"dc","netlist":"b.sp","capture":["v(y)"],
               "params":{"_a":{"from_test":"left","calc":"x"},
                         "B2":{"from_test":"right","calc":"x"}}},
              {"name":"right","analysis":"dc","netlist":"a.sp","capture":["v(x)"],
               "calc":[{"name":"x","op":"value"}]},
              {"name":"left","analysis":"dc","netlist":"a.sp","capture":["v(x)"],
               "calc":[{"name":"x","op":"value"}]}
            ]}"#;
        let s = Study::parse(src)?;
        assert!(s
            .tests
            .iter()
            .map(|t| t.name.as_str())
            .eq(["right", "left", "load"]));
        assert!(s.tests[2].params.contains_key("b2"));
        assert!(Study::parse(&src.replace(r#""tests":"#, r#""sets":{"b2":1},"tests":"#)).is_err());
        assert!(Study::parse(&src.replace(r#""calc":"x""#, r#""calc":"v(x)""#)).is_err());
        Ok(())
    }
}
