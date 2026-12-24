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
        j.object(|k, j| {
            match k {
                "name" => c.name = j.string()?,
                "kind" => c.kind = j.string()?.to_ascii_lowercase(),
                "probe" => c.probe = j.string()?,
                "n" => c.n = j.number()?.parse()?,
                "start" | "t0" => c.start = value(j)?,
                "step" => c.step = Some(value(j)?),
                "bits" => c.bits = j.number()?.parse()?,
                "initial" => c.initial = value(j)?,
                "final" => c.target = value(j)?,
                "grid" => c.grid = j.array(value)?,
                "drives" => c.drives = j.string()?,
                "unit" => c.unit = j.string()?,
                _ => return Err(format!("unknown capture field {k}").into()),
            }
            Ok(())
        })?;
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
                        || s.sets.insert(key.to_ascii_lowercase(), values).is_some()
                    {
                        return Err("invalid set axis".into());
                    }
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
        let mut names = BTreeSet::new();
        if s.tests
            .iter()
            .any(|t| t.name.is_empty() || !names.insert(&t.name))
        {
            return Err("empty or duplicate test name".into());
        }
        crate::limits::trials(s.tests.len(), s.runs)?;
        s.validate_specs()?;
        Ok(s)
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
