use super::*;
use std::borrow::Cow;

// Keep the VM lookup key intact when applying settype to a RAW column.
fn typed_label(name: String, kind: &str) -> String {
    match kind {
        "current" if !name.contains('(') => format!("i({name})"),
        "voltage" if !name.contains('(') => format!("v({name})"),
        _ => name,
    }
}

// Process echo quotes and redirections in the same pass. A quoted '>'
// is text, and a comparison inside a print expression belongs to the parser.
fn redirect(args: &str, echo: bool) -> Result<(String, Option<(&str, bool)>)> {
    let mut body = String::new();
    let mut quote = None;
    let mut depth = 0usize;
    let mut end = 0;
    let mut chars = args.char_indices().peekable();
    while let Some((i, c)) = chars.next() {
        if let Some((q, _)) = quote {
            if c == q {
                quote = None;
                if !echo {
                    body.push(c);
                }
            } else if c == '\\' && chars.peek().is_some_and(|&(_, ch)| ch == q) {
                if !echo {
                    body.push(c);
                }
                body.push(chars.next().unwrap().1);
            } else {
                body.push(c);
            }
            end = body.len();
            continue;
        }
        match c {
            '"' | '\'' => {
                quote = Some((c, body.len()));
                if echo {
                    continue;
                }
            }
            '(' if !echo => depth += 1,
            ')' => depth = depth.saturating_sub(1),
            '>' if depth == 0 => {
                let tail = &args[i + 1..];
                let (file, rest) = cards::file_arg(tail.strip_prefix('>').unwrap_or(tail))?;
                if !rest.is_empty() {
                    return Err("unexpected text after redirection".into());
                }
                body.truncate(end);
                return Ok((body, Some((file, tail.starts_with('>')))));
            }
            '`' | '|' => return Err("unsupported redirection".into()),
            _ => {}
        }
        body.push(c);
        if !c.is_whitespace() {
            end = body.len();
        }
    }
    if let Some((q, at)) = quote.filter(|_| echo) {
        body.insert(at, q);
    }
    Ok((body, None))
}

impl Text {
    fn stage(mut self, plan: &mut BatchPlan, path: PathBuf) {
        self.case = plan.cards.alter_case;
        if let Some(prior) = plan.text.get_mut(&path) {
            // A fresh VM owns only this case's suffix. Preserve the first
            // write's decision about appending to an existing disk file.
            if prior.case != self.case {
                prior.case = self.case;
                prior.case_start = prior.bytes.len();
            }
            if !self.append {
                prior.bytes.truncate(prior.case_start);
                if prior.case_start == 0 {
                    prior.append = false;
                }
            }
            prior.bytes.extend(self.bytes);
        } else {
            plan.text.insert(path, self);
        }
    }
}

impl Data {
    fn all_names(&self) -> impl Iterator<Item = &str> {
        self.saved
            .iter()
            .chain(self.let_names.iter().filter(|name| {
                self.vars.contains_key(*name)
                    && (self.scale.bias || **name != self.scale.name)
                    && !self.saved.contains(name)
            }))
            .map(String::as_str)
    }
}

enum RawName<'a> {
    Stored(&'a str),
    Expression(Cow<'a, str>),
}

impl RawName<'_> {
    fn vector(&self, vm: &State) -> Result<(&str, Vector)> {
        match self {
            Self::Stored(key) => Ok((key, vm.saved_output(key)?)),
            Self::Expression(expr) => Ok((expr, vm.eval(expr)?)),
        }
    }
}

// A standalone analysis may run on a worker. Keep its inputs portable
// until the ordered writer can evaluate them on one shared control scale.
pub(crate) struct ExpressionTable {
    body: String,
    options: raw::Wrdata,
    grid: Scale,
    params: BTreeMap<String, f64>,
    columns: Vec<(String, Vec<Complex64>)>,
    complex: bool,
    budget: Budget,
}

impl ExpressionTable {
    pub(crate) fn bind<T>(
        body: String,
        options: raw::Wrdata,
        deck: &LoadedDeck,
        scale: &str,
        complex: bool,
        mut bind: impl FnMut(&str) -> Result<T>,
    ) -> Result<(Self, Vec<T>)> {
        let names = std::cell::RefCell::new(BTreeSet::new());
        check_vector_list(&body.to_ascii_lowercase(), |name| {
            names.borrow_mut().insert(name.to_owned());
            Ok(())
        })?;
        let mut columns = Vec::new();
        let mut fields = Vec::new();
        let mut params = BTreeMap::new();
        for name in names.into_inner() {
            if name == scale || matches!(name.as_str(), "pi" | "j" | "v(0)" | "v(gnd)") {
                continue;
            }
            if let Some(value) = deck.parameters.get(&name) {
                params.insert(name, *value);
                continue;
            }
            fields.push(bind(&name)?);
            columns.push((name, Vec::new()));
        }
        Ok((
            Self {
                body,
                options,
                grid: Scale {
                    name: scale.to_owned(),
                    ..Default::default()
                },
                params,
                columns,
                complex,
                budget: Budget::default(),
            },
            fields,
        ))
    }

    pub(crate) fn push(&mut self, x: f64, values: impl Iterator<Item = Complex64>) -> Result<()> {
        self.budget.reserve(0, self.columns.len() + 1, 0)?;
        self.grid.axis.push(x);
        for ((_, column), value) in self.columns.iter_mut().zip(values) {
            column.push(value);
        }
        Ok(())
    }

    pub(crate) fn write(self, out: &mut impl Write) -> Result<()> {
        let mut vm = State::new(false, &[]);
        vm.configure_wrdata(self.options);
        let mut plot = Data {
            scale: Rc::new(self.grid),
            params: self.params,
            ..Default::default()
        };
        let mut axis = Vector::real(plot.scale.axis.clone());
        axis.scale = Some(plot.scale.clone());
        plot.vars.insert(plot.scale.name.clone(), axis);
        for (name, data) in self.columns {
            plot.vars.insert(
                name,
                Vector {
                    data,
                    complex: self.complex,
                    scale: Some(plot.scale.clone()),
                    open_resistance: false,
                },
            );
        }
        vm.current = "analysis".into();
        vm.plots.insert(vm.current.clone(), plot);
        vm.wrdata(&self.body, out)
    }
}

// Bind already solved standalone frequency results to the same plot
// names, units, integrated noise totals and vector selection as a deck run.
pub(crate) enum FrequencyData<'a> {
    Noise(&'a str, &'a [[f64; 3]]),
    Ports(&'a [zams_solve::PortPoint]),
}

impl FrequencyData<'_> {
    pub(crate) fn encode(
        self,
        deck: &LoadedDeck,
        run: usize,
        requests: &[Request],
    ) -> Result<Vec<Cursor<Vec<u8>>>> {
        let (kind, analysis) = match self {
            Self::Noise(source, _) => (Analysis::Noise, RawAnalysis::noise(deck, source)),
            Self::Ports(_) => (
                Analysis::Sp,
                RawAnalysis::Sp(deck.rf.analyzed_ports().len()),
            ),
        };
        let mut plot = Plot::empty_raw(
            analysis,
            raw::plot_title(run, deck),
            deck.coordinates.clone(),
        );
        match self {
            Self::Noise(_, rows) => {
                plot.labels = vec!["output_psd".into(), "input_psd".into()];
                for &[hz, output, input] in rows {
                    plot.samples
                        .extend([hz, output.sqrt(), input.sqrt()].map(Sample::Real));
                }
            }
            Self::Ports(points) => plot.store_ports(points),
        }
        let mut vm = State::new(false, &[]);
        vm.begin_step(kind);
        vm.budget.reserve(1, plot.samples.len(), 0)?;
        let report = Run {
            analysis: kind.name(),
            ..Default::default()
        };
        vm.store(
            plot,
            deck,
            &report,
            (run, 0, SweepPoint::default()),
            vec![],
            std::iter::empty(),
        );
        let default_plot = vm.current.clone();
        requests
            .iter()
            .map(|req| {
                vm.set_plot(match req.target {
                    Target::Noise(name) => name,
                    _ => &default_plot,
                })?;
                let body = req.vectors.join(" ");
                let mut out = Cursor::default();
                match req.format {
                    Format::Data(options) => {
                        vm.configure_wrdata(options);
                        vm.wrdata(&body, &mut out)?;
                    }
                    Format::Raw(ascii) => {
                        let (selected, _) = vm.raw_plot(&body, req.file.clone(), ascii)?;
                        if let Some(schema) = &selected.custom {
                            schema.write(&selected, &mut out)?;
                        } else {
                            // Standard noise spectra have two implicit RAW variables.
                            raw::RawPlot {
                                title: &selected.title,
                                analysis: selected.analysis,
                                encoding: selected.encoding,
                                signals: &[],
                                rows: &selected.rows().collect::<Vec<_>>(),
                            }
                            .write(&mut out, None)?;
                        }
                    }
                }
                Ok(out)
            })
            .collect()
    }
}

impl State {
    // A saved name may contain operators or resemble a qualified reference.
    // Only fall back to evaluation for saves spelled as derived probes.
    fn saved_output(&self, key: &str) -> Result<Vector> {
        self.plots[&self.current]
            .vars
            .get(&key.to_ascii_lowercase())
            .map_or_else(|| self.eval(key), |v| Ok(v.clone()))
    }

    fn all_vectors(&self, include_axes: bool) -> Result<Vec<(String, Vector)>> {
        let p = &self.plots[&self.current];
        let axes = p.source.as_ref().map_or(0, |src| src.axes);
        [p.scale.name.as_str(), "outer_value"]
            .into_iter()
            .take(if include_axes { axes } else { 0 })
            .chain(p.all_names())
            .map(|key| Ok((key.to_owned(), self.saved_output(key)?)))
            .collect()
    }

    fn configure_wrdata(&mut self, options: raw::Wrdata) {
        self.wr = options;
        self.units = match options.radians {
            Some(true) => Units::Radians,
            Some(false) => Units::Degrees,
            None => Units::Native,
        };
    }

    fn wrdata(&self, args: &str, out: &mut impl Write) -> Result<()> {
        let p = &self.plots[&self.current];
        let vectors = if args.is_empty() || args.eq_ignore_ascii_case("all") {
            self.all_vectors(false)?
        } else {
            if crate::deck::probe::list(args).any(str::is_empty) {
                return Err("expected vector list".into());
            }
            self.list(args)?
        };
        let scale = vectors
            .iter()
            .find_map(|(_, v)| v.scale.as_ref())
            .unwrap_or(&p.scale);
        let rows = vectors.iter().map(|(_, v)| v.data.len()).max().unwrap_or(1);
        let mut names = vec![];
        for (i, (name, v)) in vectors.iter().enumerate() {
            check_finite(v)?;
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

    pub(super) fn display(&mut self, echo: bool, args: &str, plan: &mut BatchPlan) -> Result<()> {
        // Recognize only a literal leading flag, before expansion and unquoting.
        let (no_newline, args) = match cards::split(args) {
            ("-n", rest) if echo => (true, rest),
            _ => (false, args),
        };
        let current = self.current.clone();
        let mut plots = self.sweep_plots(&current);
        if plots.len() > 1 {
            // A plain message or an explicitly qualified list (op1.p op2.p)
            // is one request, even while the last sweep is still selected.
            let (expanded, local) = self.expand_output(args)?;
            let varies = std::cell::Cell::new(local);
            if !echo && !local {
                let (body, _) = redirect(&expanded, false)?;
                check_vector_list(&body.to_ascii_lowercase(), |key| {
                    varies.set(varies.get() || self.plot_local(key));
                    Ok(())
                })?;
            }
            if !varies.get() {
                plots = vec![current.clone()];
            }
        }
        // Stage a complete command. '>' truncates each destination once,
        // even when different points expand to the same filename.
        let mut files = BTreeMap::new();
        let mut console = Vec::new();
        for plot in plots {
            self.current = plot;
            let expanded = self.expand(args)?;
            let (body, dest) = redirect(&expanded, echo)?;
            let mut bytes = vec![];
            if echo {
                bytes.extend_from_slice(body.as_bytes());
                if !no_newline {
                    bytes.push(b'\n');
                }
            } else {
                if crate::deck::probe::list(&body).any(str::is_empty) {
                    return Err("expected vector list".into());
                }
                let vectors = if body.eq_ignore_ascii_case("all") {
                    self.all_vectors(true)?
                } else {
                    self.vector_list(&body, dest.is_none())?
                };
                for (name, v) in vectors {
                    check_finite(&v)?;
                    for z in v.data {
                        write!(bytes, "{name} = {:.16e}", z.re)?;
                        if v.complex {
                            write!(bytes, ",{:.16e}", z.im)?
                        }
                        writeln!(bytes)?;
                    }
                }
            }
            self.budget.reserve(0, 0, bytes.len())?;
            if let Some((file, append)) = dest {
                let path = Self::destination(file, false, plan)?;
                let entry = files.entry(path).or_insert_with(|| Text {
                    append,
                    ..Default::default()
                });
                entry.bytes.extend(bytes);
            } else {
                console.extend(bytes);
            }
        }
        self.current = current;
        plan.console.extend(console);
        for (path, text) in files {
            text.stage(plan, path);
        }
        Ok(())
    }

    fn destination(file: &str, write: bool, plan: &mut BatchPlan) -> Result<PathBuf> {
        if file.is_empty()
            || file.contains(['|', '<', '>', '`', '$'])
            || file.starts_with("//")
            || file.replace('\\', "/").split('/').any(|part| part == "..")
        {
            return Err("invalid output filename".into());
        }
        let prior = std::mem::replace(&mut plan.failure, Exit::Output);
        let path = control::destination(
            &zams_api::clean_canonicalize(&env::current_dir()?)?,
            file,
            &plan.inputs,
            write && !plan.options.output.is_empty(),
        )?;
        plan.failure = prior;
        Ok(path)
    }

    pub(super) fn output(
        &mut self,
        cmd: &str,
        args: &str,
        plan: &mut BatchPlan,
        plots: &mut Vec<Plot>,
        destinations: &mut BTreeSet<PathBuf>,
    ) -> Result<()> {
        let write = cmd.eq_ignore_ascii_case("write");
        // Only a syntactically bare write can select the default file.
        let expanded;
        let (file, rest) = if write && args.is_empty() {
            (
                self.strings
                    .get("rawfile")
                    .map_or("rawspice.raw", |path| unquote_word(path)),
                "",
            )
        } else {
            expanded = self.expand_argument(args, &mut plan.failure)?;
            cards::file_arg(&expanded)?
        };
        // Without appendwrite, replace each destination once per command.
        let mut append = |path: &Path| self.append || !destinations.insert(path.to_owned());
        if write {
            let path = Self::destination(file, true, plan)?;
            let append = append(&path);
            // Only lookup against the completed plot is an execution error.
            let (mut plot, source) =
                self.raw_plot(rest, path, plan.options.ascii)
                    .inspect_err(|err| {
                        if err.is::<expr::UnknownVector>() {
                            plan.failure = Exit::Exec;
                        }
                    })?;
            plot.control_case = plan.cards.alter_case;
            plot.append = append;
            if let Some((_, redirect)) = plan
                .options
                .output
                .iter()
                .find(|(k, _)| *k == FileKind::Raw)
            {
                plot.file = redirect.clone();
                if source.solved() {
                    // Redirect the originating analysis, even when the first
                    // destination for that run is a CSV or another format.
                    let slot = plots
                        .iter_mut()
                        .skip(source.output)
                        .find(|p| p.kind == FileKind::Raw && p.file == *redirect)
                        .ok_or("missing RAW output for analysis")?;
                    plot.append = slot.append;
                    *slot = plot;
                } else {
                    plot.append = !plots.is_empty();
                    plots.push(plot);
                }
            } else if plan.options.output.is_empty() {
                plots.push(plot);
            }
        } else {
            let mut bytes = vec![];
            self.wrdata(rest, &mut bytes)?;
            let path = Self::destination(file, false, plan)?;
            self.budget.reserve(0, 0, bytes.len())?;
            Text {
                append: append(&path),
                bytes,
                ..Default::default()
            }
            .stage(plan, path);
        }
        Ok(())
    }

    fn raw_plot(&mut self, rest: &str, path: PathBuf, ascii: bool) -> Result<(Plot, &Data)> {
        let current = &self.plots[&self.current];
        let names = Self::raw_names(rest, current)?;
        // Like wrdata, take the first scaled vector as the reference. Identity
        // distinguishes two live plots even when their grids happen to match.
        let mut owner = &self.current;
        for name in &names {
            if let Some(scale) = name.vector(self)?.1.scale {
                if !Rc::ptr_eq(&scale, &current.scale) {
                    if let Some((key, _)) = self
                        .plots
                        .iter()
                        .find(|(_, p)| Rc::ptr_eq(&scale, &p.scale))
                    {
                        owner = key;
                    }
                }
                break;
            }
        }
        let p = &self.plots[owner];
        let src = p.source.as_ref().ok_or("write requires an analysis")?;
        let mut plot = Plot::empty_raw(src.analysis, src.title.clone(), src.coordinates.clone());
        plot.file = path;
        plot.append = self.append;
        if self.ascii || ascii {
            plot.encoding = Encoding::Ascii;
        }
        // Exported copies and retained VM vectors are independently
        // bounded. A single write can contain the entire live plot.
        self.raw_budget.reserve(
            1,
            p.scale.axis.len().saturating_mul(src.axes + names.len()),
            0,
        )?;
        let fields = self.raw_fields(&mut plot, owner, p, src, names)?;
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
        Ok((plot, p))
    }

    fn raw_names<'a>(rest: &'a str, p: &'a Data) -> Result<Vec<RawName<'a>>> {
        let mut names = Vec::new();
        let fields = crate::front::comma_fields(if rest.is_empty() { "all" } else { rest })?;
        // A separate operator connects its operands. Keep a signed vector
        // such as -v(out) as its own column in a whitespace-separated list.
        let operator = |s: &str| matches!(s, "+" | "-" | "*" | "/" | "%" | "^" | "**");
        for group in fields.chunk_by(|a, b| operator(a) || operator(b)) {
            let name = match group {
                [name] => Cow::Borrowed(*name),
                _ => Cow::Owned(group.concat()),
            };
            if name.eq_ignore_ascii_case("all") {
                // Keep explicit selections such as "all gain" unique.
                let explicit = |key: &str| {
                    fields
                        .chunk_by(|a, b| operator(a) || operator(b))
                        .any(|group| matches!(group, [field] if field.eq_ignore_ascii_case(key)))
                };
                names.extend(
                    p.all_names()
                        .filter(|key| !explicit(key))
                        .map(RawName::Stored),
                );
                // SP starts with the port matrices. Include derived
                // spectra such as Cseries and Rseries on the same grid.
                if p.source
                    .as_ref()
                    .is_some_and(|s| matches!(s.analysis, RawAnalysis::Sp(_)))
                {
                    names.extend(p.vars.iter().filter_map(|(key, v)| {
                        (key != &p.scale.name
                            && !p.saved.contains(key)
                            && !p.let_names.contains(key)
                            && !explicit(key)
                            && v.data.len() == p.scale.axis.len())
                        .then_some(RawName::Stored(key.as_str()))
                    }));
                }
            } else if p.source.as_ref().is_none_or(|s| s.axes == 0)
                || !name.eq_ignore_ascii_case(&p.scale.name)
            {
                names.push(RawName::Expression(name));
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
        owner: &str,
        p: &Data,
        src: &Metadata,
        names: Vec<RawName<'_>>,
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
        for field in &names {
            let (name, v) = field.vector(self)?;
            check_finite(&v)?;
            v.check_scale(&p.scale)?;
            let name = name
                .split_once('.')
                .filter(|(prefix, _)| prefix.eq_ignore_ascii_case(owner))
                .map_or(name, |(_, key)| key);
            let (label, kind) = Self::raw_label(name, p, src, &mut custom);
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
        name: &str,
        p: &Data,
        src: &Metadata,
        custom: &mut bool,
    ) -> (String, raw::RawType) {
        let key = name.to_ascii_lowercase();
        if let Some((output, input)) = src.analysis.noise_types(src.axes == 0) {
            if p.saved.contains(&key) {
                let kind = if key.starts_with("inoise_") {
                    input
                } else {
                    output
                };
                return (key, kind);
            }
        }
        if matches!(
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
        } else {
            // Only stored probes and explicit probe calls carry physical
            // types. A bare expression like -y is also a legal node name.
            if let Ok(observable) = raw::Observable::parse(name) {
                let label = observable.canonical_name();
                if key.contains('(')
                    || key.starts_with('@')
                    || (!p.vars.contains_key(&key) && p.vars.contains_key(&label))
                {
                    return (label, observable.kind());
                }
            }
            // The VM already evaluated the expression. Export it like a
            // let vector, retaining its spelling as a single RAW field.
            *custom = true;
            (key.split_whitespace().collect(), raw::RawType::NoType)
        }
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
            RawAnalysis::Noise { squared, .. } if self.axes == 0 => {
                if squared {
                    "Integrated Noise - V^2 or A^2"
                } else {
                    "Integrated Noise"
                }
            }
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
