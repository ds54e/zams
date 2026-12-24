use super::*;

// Keep the VM lookup key intact when applying settype to a RAW column.
fn typed_label(name: String, kind: &str) -> String {
    match kind {
        "current" if !name.contains('(') => format!("i({name})"),
        "voltage" if !name.contains('(') => format!("v({name})"),
        _ => name,
    }
}

fn redirect(args: &str, echo: bool) -> Result<(&str, Option<(&str, bool)>)> {
    let mut quote = None;
    let mut depth = 0usize;
    for (i, c) in args.char_indices() {
        if let Some(q) = quote {
            if c == q {
                quote = None
            }
            continue;
        }
        match c {
            '"' | '\'' => quote = Some(c),
            '(' if !echo => depth += 1,
            ')' => depth = depth.saturating_sub(1),
            '>' if depth == 0 => {
                let tail = &args[i + 1..];
                let (file, rest) = cards::file_arg(tail.strip_prefix('>').unwrap_or(tail))?;
                if !rest.is_empty() {
                    return Err("unexpected text after redirection".into());
                }
                return Ok((args[..i].trim(), Some((file, tail.starts_with('>')))));
            }
            '`' | '|' => return Err("unsupported redirection".into()),
            _ => {}
        }
    }
    Ok((args, None))
}

impl State {
    fn wrdata(&self, args: &str, out: &mut Vec<u8>) -> Result<()> {
        let p = &self.plots[&self.current];
        let vectors = if args.is_empty() || args.eq_ignore_ascii_case("all") {
            self.list(&p.saved.join(" "))?
        } else {
            self.list(args)?
        };
        let scale = vectors
            .iter()
            .find_map(|(_, v)| v.scale.as_ref())
            .unwrap_or(&p.scale);
        let rows = vectors.iter().map(|(_, v)| v.data.len()).max().unwrap_or(1);
        let mut names = vec![];
        for (i, (name, v)) in vectors.iter().enumerate() {
            v.check_scale(scale)?;
            if v.data.len() != 1 && v.data.len() != rows {
                return Err("incompatible vector lengths".into());
            }
            if i == 0 || !self.wr.single {
                names.push(scale.name.as_str());
            }
            names.push(name);
            if v.complex {
                names.push(name)
            }
        }
        if self.wr.names {
            writeln!(out, "{}", names.join(" "))?
        }
        let precision = self.wr.precision;
        for i in 0..rows {
            for (j, (_, v)) in vectors.iter().enumerate() {
                if j == 0 || !self.wr.single {
                    let scale = scale.axis.get(i).ok_or("missing scale value")?;
                    write!(out, " {scale:.precision$e}")?;
                }
                let z = v.at(i);
                write!(out, " {:.precision$e}", z.re)?;
                if v.complex {
                    write!(out, " {:.precision$e}", z.im)?;
                }
            }
            writeln!(out)?;
        }
        Ok(())
    }

    fn console_text(
        &self,
        cmd: &str,
        body: &str,
        console: bool,
        bytes: &mut Vec<u8>,
    ) -> Result<()> {
        if cmd == "echo" {
            writeln!(bytes, "{}", body.trim_matches(['"', '\'']))?
        } else {
            for (name, v) in self.vector_list(body, console)? {
                for z in v.data {
                    write!(bytes, "{name} = {:.16e}", z.re)?;
                    if v.complex {
                        write!(bytes, ",{:.16e}", z.im)?
                    }
                    writeln!(bytes)?;
                }
            }
        }
        Ok(())
    }

    pub(super) fn output(
        &mut self,
        cmd: &str,
        args: &str,
        plan: &mut BatchPlan,
        plots: &mut Vec<Plot>,
    ) -> Result<()> {
        let mut bytes = vec![];
        let (file, append) = match cmd {
            "echo" | "print" => {
                let (body, dest) = redirect(args, cmd == "echo")?;
                self.console_text(cmd, body, dest.is_none(), &mut bytes)?;
                let Some(dest) = dest else {
                    self.budget.reserve(0, 0, bytes.len())?;
                    plan.console.extend(bytes);
                    return Ok(());
                };
                dest
            }
            "write" if args.is_empty() => return Ok(()),
            _ => {
                let (file, rest) = cards::file_arg(args)?;
                if cmd == "wrdata" {
                    self.wrdata(rest, &mut bytes)?
                }
                (file, self.append)
            }
        };
        if file.is_empty()
            || file.contains(['|', '<', '>', '`', '$'])
            || file.starts_with("//")
            || file.replace('\\', "/").split('/').any(|part| part == "..")
        {
            return Err("invalid output filename".into());
        }
        let prior = std::mem::replace(&mut plan.failure, Exit::Output);
        let path = control::destination(
            &env::current_dir()?.canonicalize()?,
            file,
            &plan.inputs,
            cmd == "write" && !plan.options.output.is_empty(),
        )?;
        plan.failure = prior;
        if cmd == "write" {
            self.write_raw(args, path, append, plan, plots)?;
        } else {
            self.budget.reserve(0, 0, bytes.len())?;
            let entry = plan.text.entry(path).or_insert_with(|| Text {
                append,
                bytes: vec![],
            });
            if !append {
                entry.bytes.clear();
                entry.append = false
            }
            entry.bytes.extend(bytes);
        }
        Ok(())
    }

    fn write_raw(
        &mut self,
        args: &str,
        path: PathBuf,
        append: bool,
        plan: &BatchPlan,
        plots: &mut Vec<Plot>,
    ) -> Result<()> {
        let (_, rest) = cards::file_arg(args)?;
        let p = &self.plots[&self.current];
        let src = p.source.as_ref().ok_or("write requires an analysis")?;
        let mut plot = Plot {
            file: path,
            kind: FileKind::Raw,
            append,
            title: src.title.clone(),
            analysis: src.analysis,
            encoding: if self.ascii || plan.options.ascii {
                Encoding::Ascii
            } else {
                Encoding::Binary
            },
            labels: vec![],
            nodes: vec![],
            bias: None,
            values: vec![],
            coordinates: src.coordinates.clone(),
            samples: vec![],
            data: None,
            custom: None,
        };
        let names = Self::raw_names(rest, p, src)?;
        // Exported copies and retained VM vectors are independently
        // bounded. A single write can contain the entire live plot.
        self.raw_budget.reserve(
            1,
            p.scale.axis.len().saturating_mul(src.axes + names.len()),
            0,
        )?;
        let fields = self.raw_fields(&mut plot, p, src, names)?;
        for (i, &x) in p.scale.axis.iter().enumerate() {
            if src.axes != 0 {
                plot.samples.push(Sample::Real(x))
            }
            if src.axes == 2 {
                plot.samples.push(Sample::Real(p.scale.outer[i]))
            }
            for v in &fields {
                let z = v.at(i);
                plot.samples.push(if v.complex {
                    Sample::Complex(z.re, z.im)
                } else {
                    Sample::Real(z.re)
                });
            }
        }
        if let Some((kind, redirect)) = plan
            .options
            .output
            .iter()
            .find(|(k, _)| *k == FileKind::Raw)
        {
            if *kind == FileKind::Raw {
                plot.file = redirect.clone();
                plot.append = p.output > 0;
                plots[p.output] = plot;
            }
        } else if plan.options.output.is_empty() {
            plots.push(plot)
        }
        Ok(())
    }

    fn raw_names<'a>(rest: &'a str, p: &'a Data, src: &Metadata) -> Result<Vec<&'a str>> {
        let mut names = Vec::new();
        for name in crate::front::comma_fields(if rest.is_empty() { "all" } else { rest })? {
            if name.eq_ignore_ascii_case("all") {
                names.extend(p.saved.iter().map(String::as_str));
                // SP starts with the port matrices. Include derived
                // spectra such as Cseries and Rseries on the same grid.
                if matches!(src.analysis, RawAnalysis::Sp(_)) {
                    names.extend(p.vars.iter().filter_map(|(key, v)| {
                        (key != &p.scale.name
                            && !p.saved.contains(key)
                            && v.data.len() == p.scale.axis.len())
                        .then_some(key.as_str())
                    }));
                }
            } else if src.axes == 0 || !name.eq_ignore_ascii_case(&p.scale.name) {
                names.push(name);
            }
        }
        if names.is_empty() {
            return Err("write requires at least one signal".into());
        }
        Ok(names)
    }

    fn raw_fields(
        &self,
        plot: &mut Plot,
        p: &Data,
        src: &Metadata,
        names: Vec<&str>,
    ) -> Result<Vec<Vector>> {
        let mut fields = vec![];
        let mut types = vec![];
        let mut reserved = BTreeSet::new();
        let user = p.plot_name.as_ref().map(|name| {
            let kind = p.types.get(&p.scale.name).map_or("notype", String::as_str);
            let axis = typed_label(p.scale.name.clone(), kind);
            reserved.insert(axis.clone());
            (name.clone(), axis, kind.to_owned())
        });
        if src.axes > 0 {
            reserved.insert(p.scale.name.clone());
            if let RawAnalysis::Dc(inner, outer) = src.analysis {
                reserved.insert(inner.axis(false).0.into());
                if let Some(axis) = outer {
                    let name = axis.axis(true).0;
                    reserved.insert(name.into());
                    if axis == raw::Sweep::Voltage {
                        reserved.insert("v-outer".into());
                    }
                }
            }
        }
        let mut custom = p.plot_name.is_some()
            || (matches!(src.analysis, RawAnalysis::Noise { .. }) && src.axes == 0);
        for name in names {
            let (label, kind) = self.raw_label(name, p, src, &mut custom)?;
            let label = if let Some(t) = p.types.get(&label) {
                custom = true;
                types.push(t.clone());
                typed_label(label, t)
            } else {
                types.push(if matches!(src.analysis, RawAnalysis::Sp(_)) {
                    RawSchema::port_type(&label).into()
                } else {
                    kind.as_str().into()
                });
                label
            };
            if !reserved.insert(label.clone())
                || label
                    .strip_prefix("v(")
                    .and_then(|s| s.strip_suffix(')'))
                    .is_some_and(|alias| !reserved.insert(alias.into()))
            {
                return Err(format!("ambiguous RAW variable name {label}").into());
            }
            let v = self.eval(name)?;
            v.check_scale(&p.scale)?;
            if v.data.len() != 1 && v.data.len() != p.scale.axis.len() {
                return Err("incompatible write vector length".into());
            }
            if v.complex
                && !matches!(
                    src.analysis,
                    RawAnalysis::Ac | RawAnalysis::Sp(_) | RawAnalysis::Sens(true)
                )
            {
                return Err("complex sample in real RAW plot".into());
            }
            plot.labels.push(label);
            fields.push(v);
        }
        if matches!(src.analysis, RawAnalysis::Noise { .. }) && plot.labels != p.saved {
            custom = true;
        }
        if custom {
            plot.custom = Some(RawSchema {
                types,
                user,
                axes: src.axes,
            });
        }
        Ok(fields)
    }

    fn raw_label(
        &self,
        name: &str,
        p: &Data,
        src: &Metadata,
        custom: &mut bool,
    ) -> Result<(String, raw::RawType)> {
        let key = name.to_ascii_lowercase();
        Ok(
            if matches!(src.analysis, RawAnalysis::Noise { .. }) && p.saved.contains(&key) {
                let current = matches!(
                    src.analysis,
                    RawAnalysis::Noise {
                        current_input: true
                    }
                ) && key.starts_with("inoise_");
                let kind = match (src.axes == 0, current) {
                    (true, true) => raw::RawType::Current,
                    (true, false) => raw::RawType::Voltage,
                    (false, true) => raw::RawType::CurrentDensity,
                    (false, false) => raw::RawType::VoltageDensity,
                };
                (key, kind)
            } else if matches!(
                src.analysis,
                RawAnalysis::Four | RawAnalysis::Tf | RawAnalysis::Sens(_)
            ) && p.vars.contains_key(&key)
            {
                (key, raw::RawType::NoType)
            } else if !p.vars.contains_key(&key)
                && !p.vars.contains_key(&format!("v({key})"))
                && p.vars.contains_key(&format!("i({key})"))
            {
                (format!("i({key})"), raw::RawType::Current)
            } else if key.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'_')
                && (p.vars.contains_key(&key)
                    || self.plots["const"].vars.contains_key(&key)
                        && !p.vars.contains_key(&format!("v({key})")))
            {
                *custom = true;
                (key, raw::RawType::NoType)
            } else {
                let observable = raw::Observable::parse(name)?;
                let label = observable.canonical_name();
                // Operators such as + and - are also legal in node names.
                // A bare RAW name must identify an actual stored probe.
                if !key.contains('(') && !p.vars.contains_key(&label) && !p.vars.contains_key(&key)
                {
                    return Err(format!("invalid RAW vector {name}").into());
                }
                (label, observable.kind())
            },
        )
    }
}

// Control plots also have integrated totals and arbitrary untyped let vectors.
pub(in crate::batch_plan) struct RawSchema {
    types: Vec<String>,
    user: Option<(String, String, String)>,
    axes: usize,
}

impl RawSchema {
    fn port_type(label: &str) -> &'static str {
        match label.split_once('_') {
            Some(("s", _)) => "s-param",
            Some(("y", _)) => "admittance",
            Some(("z", _)) => "impedance",
            _ => "notype",
        }
    }

    pub(in crate::batch_plan) fn ports(labels: &[String]) -> Self {
        Self {
            axes: 1,
            user: None,
            types: labels.iter().map(|s| Self::port_type(s).into()).collect(),
        }
    }

    pub(in crate::batch_plan) fn write(&self, plot: &Plot, out: &mut impl Write) -> Result<()> {
        use raw::RawType::{Frequency, Time};
        let complex = matches!(
            plot.analysis,
            RawAnalysis::Ac | RawAnalysis::Sp(_) | RawAnalysis::Sens(true)
        );
        let ascii = plot.encoding == Encoding::Ascii;
        let width = self.axes + self.types.len();
        let mut columns = vec![];
        let name = match plot.analysis {
            RawAnalysis::Dc(inner, outer) => {
                columns.push(inner.axis(false));
                if let Some(axis) = outer {
                    columns.push(axis.axis(true));
                }
                plot.analysis.names().0
            }
            RawAnalysis::Noise { .. } if self.axes == 0 => "Integrated Noise",
            RawAnalysis::Op
            | RawAnalysis::Tran
            | RawAnalysis::Ac
            | RawAnalysis::Sp(_)
            | RawAnalysis::Noise { .. }
            | RawAnalysis::Tf
            | RawAnalysis::Sens(_)
            | RawAnalysis::Four => plot.analysis.names().0,
            _ => return Err("unsupported control RAW analysis".into()),
        };
        if self.axes == 1 && columns.is_empty() {
            columns.push(if plot.analysis == RawAnalysis::Tran {
                ("time", Time)
            } else {
                ("frequency", Frequency)
            });
        }
        let mut columns: Vec<_> = columns
            .iter()
            .map(|(label, kind)| (*label, kind.as_str()))
            .collect();
        let name = if let Some((name, axis, kind)) = &self.user {
            columns[0] = (axis, kind);
            name.as_str()
        } else {
            name
        };
        columns.extend(
            plot.labels
                .iter()
                .map(String::as_str)
                .zip(self.types.iter().map(String::as_str)),
        );
        let encoder = raw::Encoder { ascii, complex };
        encoder.header(out, &plot.title, name, columns.into_iter(), |out| {
            write!(out, "{:<20}", plot.samples.len() / width)
        })?;
        for (i, row) in plot.samples.chunks_exact(width).enumerate() {
            encoder.samples(out, i as u64, row.iter().copied().map(Ok))?;
        }
        Ok(())
    }
}
