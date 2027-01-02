//! One invocation owns the result stream. Command writers can still stream
//! CSV directly when no machine report was requested.
use crate::{quoted, Result};
use std::io::{self, Write};
use std::sync::{Mutex, OnceLock};

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
pub enum Exit {
    #[default]
    Ok = 0,
    Fail = 1,
    Usage = 2,
    Input = 3,
    Exec = 4,
    Inconclusive = 5,
    Output = 6,
}
impl Exit {
    pub fn code(self) -> std::process::ExitCode {
        std::process::ExitCode::from(self as u8)
    }
    pub fn from_code(code: Option<i32>) -> Self {
        match code {
            Some(0) => Self::Ok,
            Some(1) => Self::Fail,
            Some(2) => Self::Usage,
            Some(3) => Self::Input,
            Some(5) => Self::Inconclusive,
            Some(6) => Self::Output,
            _ => Self::Exec,
        }
    }
    pub fn merge(self, other: Self) -> Self {
        let rank = |e| match e {
            Self::Ok => 0,
            Self::Inconclusive => 1,
            Self::Fail => 2,
            _ => 3,
        };
        if rank(other) > rank(self) {
            other
        } else {
            self
        }
    }
    pub fn status(self, checked: bool) -> &'static str {
        match self {
            Self::Ok if checked => "PASS",
            Self::Ok => "COMPLETED",
            Self::Fail => "FAIL",
            Self::Inconclusive => "INCONCLUSIVE",
            _ => "ERROR",
        }
    }
    pub fn error(self, message: impl ToString) -> Box<dyn std::error::Error> {
        self.error_with_hint(message, None)
    }
    pub fn error_with_hint(
        self,
        message: impl ToString,
        hint: Option<&'static str>,
    ) -> Box<dyn std::error::Error> {
        Box::new(CliError(self, message.to_string(), hint, None))
    }
}
#[derive(Debug)]
pub struct CliError(pub Exit, String, Option<&'static str>, Option<String>);

pub fn corner_error(name: &str, e: Box<dyn std::error::Error>) -> Box<dyn std::error::Error> {
    Box::new(CliError(
        classify(e.as_ref()),
        format!("corner {name}: {e}"),
        e.downcast_ref::<CliError>().and_then(|e| e.2),
        Some(name.to_owned()),
    ))
}

impl std::fmt::Display for CliError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.1)
    }
}
impl std::error::Error for CliError {}
#[derive(Debug)]
pub struct CodedError {
    pub exit: Exit,
    pub code: &'static str,
    pub file: String,
    pub line: Option<usize>,
    pub object: String,
    pub hint: &'static str,
    pub message: String,
}
impl std::fmt::Display for CodedError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.file)?;
        if let Some(line) = self.line {
            write!(f, ":{line}")?;
        }
        write!(f, ": {}: {} ({})", self.code, self.message, self.hint)
    }
}
impl std::error::Error for CodedError {}
pub fn context(prefix: String, e: Box<dyn std::error::Error>) -> Box<dyn std::error::Error> {
    match e.downcast::<CodedError>() {
        Ok(mut e) => {
            e.message = format!("{prefix}: {}", e.message);
            e
        }
        Err(e) => input(format!("{prefix}: {e}")),
    }
}
pub fn output(e: impl ToString) -> Box<dyn std::error::Error> {
    Exit::Output.error(e)
}
pub fn input_source(e: Box<dyn std::error::Error>) -> Box<dyn std::error::Error> {
    if e.is::<CodedError>() {
        e
    } else {
        input(e)
    }
}
pub fn input(e: impl ToString) -> Box<dyn std::error::Error> {
    Exit::Input.error(e)
}

// Some transient APIs both validate the deck or measurement and solve it.
// Only recognize solver diagnostics at those boundaries. A name supplied
// by the caller can itself contain words such as "singular".
pub fn transient_error(e: zams_api::AmsError) -> Box<dyn std::error::Error> {
    use zams_api::AmsError;
    match &e {
        AmsError::ProtocolViolation(message)
            if message.contains("\ntransient failure postmortem ")
                || [
                    "singular ",
                    "structurally singular matrix ",
                    "DC portfolio exhausted",
                    "Newton iteration limit",
                    "DC residual exceeds tolerance",
                    "DC line search exhausted",
                    "ill-conditioned dense matrix",
                    "non-finite sparse factor entry",
                ]
                .iter()
                .any(|prefix| message.starts_with(prefix)) =>
        {
            execution(e)
        }
        AmsError::NoiseUnresolved(_)
        | AmsError::CrossingUnresolved(_)
        | AmsError::ComparatorChatter { .. } => e.into(),
        _ => input(e),
    }
}

pub fn execution(e: impl ToString) -> Box<dyn std::error::Error> {
    Exit::Exec.error(e)
}

#[derive(Debug, PartialEq, Clone)]
pub struct Check {
    pub name: String,
    pub kind: &'static str,
    pub binding: bool,
    pub exit: Exit,
    pub value: Option<f64>,
    pub min: Option<f64>,
    pub max: Option<f64>,
    pub margin: Option<f64>,
    pub uncertainty: Option<f64>,
    pub unit: Option<&'static str>,
    /// Owning run for a table-local point, used to rank truncated previews.
    pub run_index: Option<usize>,
    pub point: Option<usize>,
    pub object: Option<String>,
    pub t_s: Option<f64>,
    pub dwell: Option<f64>,
    pub reason: Option<String>,
}
impl Check {
    pub fn new(name: impl Into<String>, kind: &'static str, exit: Exit) -> Self {
        Self {
            name: name.into(),
            kind,
            exit,
            binding: true,
            value: None,
            min: None,
            max: None,
            margin: None,
            uncertainty: None,
            unit: None,
            run_index: None,
            point: None,
            object: None,
            t_s: None,
            dwell: None,
            reason: None,
        }
    }
    pub fn json(&self) -> String {
        use crate::json_number as n;
        let uncertainty = self.uncertainty.map_or_else(String::new, |u| {
            format!(",\"uncertainty_s\":{}", n(Some(u)))
        });
        format!(
            r#"{{"name":{},"kind":{},"status":"{}","binding":{},"value":{},"unit":{},"min":{},"max":{},"margin":{},"point":{},"t_s":{},"object":{},"reason":{}{uncertainty}{}}}"#,
            quoted(&self.name),
            quoted(self.kind),
            self.exit.status(true),
            self.binding,
            n(self.value),
            self.unit.map_or("null".into(), quoted),
            n(self.min),
            n(self.max),
            n(self.margin),
            self.point.map_or("null".into(), |v| v.to_string()),
            n(self.t_s),
            self.object.as_deref().map_or("null".into(), quoted),
            self.reason.as_deref().map_or("null".into(), quoted),
            self.dwell
                .map_or_else(String::new, |v| format!(",\"dwell_s\":{}", n(Some(v))))
        )
    }
}
#[derive(Default)]
pub struct Located<'a> {
    pub file: Option<&'a std::path::Path>,
    pub line: Option<usize>,
    pub object: Option<&'a str>,
    pub t_s: Option<f64>,
    pub hint: Option<&'a str>,
}

impl<'a> Located<'a> {
    pub fn new(
        source: Option<&'a zams_solve::SourceLine>,
        object: &'a str,
        t_s: Option<f64>,
    ) -> Self {
        Self {
            file: source.map(|s| s.file.as_ref()),
            line: source.map(|s| s.line),
            object: Some(object),
            t_s,
            hint: None,
        }
    }

    // Some deck readers (and child commands) return only the formatted
    // SourceLine. Match the numeric suffix, keeping colons inside the path.
    fn input(message: &'a str) -> Option<Self> {
        fn coordinate(text: &str) -> Option<(&str, usize)> {
            let prefix = text.trim_end_matches(|c: char| c.is_ascii_digit());
            let n = text[prefix.len()..].parse().ok()?;
            (n > 0).then_some((prefix.strip_suffix(':')?, n))
        }

        message
            .match_indices(char::is_whitespace)
            .find_map(|(end, _)| {
                let text = &message[..end];
                let (prefix, last) = coordinate(text.strip_suffix(':').unwrap_or(text))?;
                // Prefer FILE:LINE:COL even if FILE:LINE also exists. A bare
                // whitespace delimiter is used by UNSUPPORTED_VAMS spans.
                coordinate(prefix)
                    .into_iter()
                    .chain(text.ends_with(':').then_some((prefix, last)))
                    .find_map(|(path, line)| {
                        let file = std::iter::once(path)
                            .chain(path.match_indices(": ").map(|(i, _)| &path[i + 2..]))
                            .chain(path.rsplit_once("UNSUPPORTED_VAMS ").map(|(_, p)| p))
                            .chain(path.split_whitespace().next_back())
                            .map(std::path::Path::new)
                            .find(|path| path.is_file())?;
                        Some(Self {
                            file: Some(file),
                            line: Some(line),
                            ..Self::default()
                        })
                    })
            })
    }
}

/// Information lost when a sweep is flattened into a JSON table.
#[derive(Default)]
pub struct TableLayout {
    /// Ordered (row, column, value) entries for numbers encoded as JSON null.
    pub nonfinite: Vec<(usize, usize, f64)>,
    /// Preserve point boundaries for interrupted sweeps, even with repeated coordinates.
    pub axes: Vec<String>,
    pub point_ends: Vec<usize>,
}

#[derive(Default)]
pub struct Outcome {
    pub exit: Exit,
    pub checks: Vec<Check>,
    pub diagnostics: Vec<String>,
    pub artifacts: Vec<String>,
    pub fields: std::collections::BTreeMap<String, String>,
    pub provenance: std::collections::BTreeMap<String, String>,
    /// None withholds the worker count for a worker-independent report.
    pub threads: Option<usize>,
    pub body: Vec<u8>,
    pub table: Option<TableLayout>,
    pub policy: Option<zams_api::result_v3::ResolvedPolicy>,
    pub determinism: Option<zams_api::result_v3::Determinism>,
    pub no_clobber: bool,
    pub json_files: Vec<std::path::PathBuf>,
    pub csv_files: Vec<std::path::PathBuf>,
    pub report_conflict: Option<String>,
}
impl Outcome {
    // A single manifest describes only evidence common to all runs. Never
    // silently certify the last point of a heterogeneous sweep.
    pub fn observe(
        &mut self,
        policy: Option<zams_api::result_v3::ResolvedPolicy>,
        d: zams_api::result_v3::Determinism,
    ) {
        if let Some(previous) = &mut self.determinism {
            if self.policy != policy {
                self.policy = None;
            }
            if previous.trajectory_hash != d.trajectory_hash {
                previous.trajectory_hash = None;
            }
            previous.thread_count = previous
                .thread_count
                .zip(d.thread_count)
                .map(|(a, b)| a.max(b));
            previous.fp_control_word_ok &= d.fp_control_word_ok;
            self.threads = previous.thread_count;
        } else {
            self.threads = d.thread_count;
            self.policy = policy;
            self.determinism = Some(d);
        }
    }

    pub fn observe_child(&mut self, text: &str, requested: Option<usize>) -> Result<()> {
        let child = zams_api::result_v3::ResultV3::from_json(text)?;
        if child.git_sha.as_deref() != option_env!("BUILD_GIT_SHA")
            || requested.is_some_and(|n| child.determinism.thread_count != Some(n))
        {
            return Err("child build or solver worker count mismatch".into());
        }
        self.observe(child.resolved_policy, child.determinism);
        Ok(())
    }

    /// Project the result/2 fields for the manifest adapter. Pass the renderer's
    /// final binding flag, which includes checks from nested study reports.
    pub fn result_v2(&self, checked: bool) -> zams_api::result_v3::ResultV2<'static> {
        zams_api::result_v3::ResultV2 {
            zams_version: crate::json_envelope::PACKAGE_VERSION,
            status: self.exit.status(checked),
            exit_code: self.exit as u8,
            threads: self.threads,
        }
    }

    pub fn internal_failure(&mut self) {
        self.exit = Exit::Exec;
        self.body.clear();
        self.table = None;
        self.diagnostic("INTERNAL", "error", "internal command panic");
    }
    pub fn diagnostic(&mut self, code: &str, severity: &str, message: &str) {
        // The entry point also looks for orbit markers in the displayed
        // error. A rejected operand cannot establish an orbit verdict.
        if matches!(self.exit, Exit::Usage | Exit::Input | Exit::Output)
            && crate::orbit_diagnostic(message).is_some_and(|(_, reason)| reason == code)
        {
            self.fields.remove("stability");
            self.fields.remove("reason_code");
            self.record(self.exit, message);
            return;
        }
        self.diagnostic_at(code, severity, Located::default(), message);
    }
    pub fn diagnostic_at(&mut self, code: &str, severity: &str, loc: Located<'_>, message: &str) {
        self.push_diagnostic(code, severity, loc, message, None);
    }
    fn push_diagnostic(
        &mut self,
        code: &str,
        severity: &str,
        loc: Located<'_>,
        message: &str,
        corner: Option<&str>,
    ) {
        let corner =
            corner.map_or_else(String::new, |name| format!(r#","corner":{}"#, quoted(name)));
        self.diagnostics.push(format!(
            r#"{{"code":{},"severity":{},"file":{},"line":{},"object":{},"t_s":{},"message":{},"hint":{}{corner}}}"#,
            quoted(code),
            quoted(severity),
            loc.file.map_or("null".into(), |p| quoted(&p.to_string_lossy())),
            loc.line.map_or("null".into(), |v| v.to_string()),
            loc.object.map_or("null".into(), quoted),
            crate::json_number(loc.t_s),
            quoted(message),
            loc.hint.map_or("null".into(), quoted),
        ));
    }
    pub fn record_orbit_error(&mut self, e: &(dyn std::error::Error + 'static)) -> bool {
        let message = e.to_string();
        let Some((stability, reason)) = crate::orbit_diagnostic(&message) else {
            return false;
        };
        let exit = classify(e);
        if !matches!(exit, Exit::Exec | Exit::Inconclusive) {
            return false;
        }
        self.fields.insert("stability".into(), quoted(stability));
        self.fields.insert("reason_code".into(), quoted(reason));
        self.exit = self.exit.merge(exit);
        self.diagnostic(reason, "error", &message);
        true
    }
    pub fn record_error(&mut self, e: &(dyn std::error::Error + 'static)) {
        if let Some(zams_api::AmsError::ComparatorChatter {
            time_bits, source, ..
        }) = e.downcast_ref()
        {
            self.exit = self.exit.merge(Exit::Exec);
            let mut loc = Located::input(source).unwrap_or_default();
            loc.object = Some(
                source
                    .rsplit_once(": ")
                    .map_or(source.as_str(), |(_, name)| name),
            );
            loc.t_s = Some(f64::from_bits(*time_bits));
            self.diagnostic_at("COMPARATOR_CHATTER", "error", loc, &e.to_string());
        } else if let Some(e) = e.downcast_ref::<CodedError>() {
            self.exit = self.exit.merge(e.exit);
            self.diagnostic_at(
                e.code,
                "error",
                Located {
                    file: Some(std::path::Path::new(&e.file)),
                    line: e.line,
                    object: Some(&e.object),
                    hint: Some(e.hint),
                    ..Located::default()
                },
                &e.message,
            );
        } else {
            self.record_with_context(classify(e), &e.to_string(), e.downcast_ref::<CliError>());
        }
    }
    pub fn record(&mut self, exit: Exit, message: &str) {
        self.record_with_context(exit, message, None);
    }
    fn record_with_context(&mut self, exit: Exit, message: &str, error: Option<&CliError>) {
        self.exit = self.exit.merge(exit);
        let code = match exit {
            Exit::Fail => "FAIL",
            Exit::Usage => "USAGE",
            Exit::Input if message.contains("MODEL_UNAVAILABLE:") => "MODEL_UNAVAILABLE",
            Exit::Input => "INPUT",
            Exit::Exec => "EXECUTION",
            Exit::Output => "OUTPUT",
            Exit::Inconclusive => "INCONCLUSIVE",
            Exit::Ok => return,
        };
        let mut loc = if exit == Exit::Input {
            Located::input(message).unwrap_or_default()
        } else {
            Located::default()
        };
        loc.hint = error.and_then(|e| e.2);
        self.push_diagnostic(
            code,
            "error",
            loc,
            message,
            error.and_then(|e| e.3.as_deref()),
        )
    }
}
struct Invocation {
    json: bool,
    phase: Mutex<Exit>,
    report: Mutex<Outcome>,
}
static INVOCATION: OnceLock<Invocation> = OnceLock::new();
pub fn start(json: bool, threads: Option<usize>) {
    let _ = INVOCATION.set(Invocation {
        json,
        phase: Mutex::new(Exit::Usage),
        report: Mutex::new(Outcome {
            threads,
            ..Default::default()
        }),
    });
}
pub fn active() -> bool {
    INVOCATION.get().is_some()
}
pub fn json() -> bool {
    INVOCATION.get().is_some_and(|s| s.json)
}
pub fn phase(e: Exit) {
    if let Some(s) = INVOCATION.get() {
        *s.phase.lock().unwrap_or_else(|e| e.into_inner()) = e;
    }
}
fn diagnostic_exit(message: &str) -> Option<Exit> {
    if message.contains("UNSUPPORTED_VAMS ") {
        return Some(Exit::Input);
    }
    let (stability, _) = crate::orbit_diagnostic(message)?;
    Some(if stability == "UNSTABLE" {
        Exit::Exec
    } else {
        Exit::Inconclusive
    })
}

pub fn classify(e: &(dyn std::error::Error + 'static)) -> Exit {
    // Filenames and other operands can contain diagnostic keywords. Only
    // generic execution errors need refinement (e.g. unresolved HB stability).
    if let Some(zams_api::AmsError::ComparatorChatter { .. }) = e.downcast_ref() {
        return Exit::Exec;
    }
    if let Some(e) = e.downcast_ref::<CodedError>() {
        return e.exit;
    }
    if let Some(e) = e.downcast_ref::<CliError>() {
        if e.0 != Exit::Exec {
            return e.0;
        }
    }
    let message = e.to_string();
    if let Some(exit) = diagnostic_exit(&message) {
        // Untyped path errors retain the current phase when the apparent
        // solver diagnostic was supplied verbatim by the caller.
        let echoed = std::env::args_os().skip(1).any(|arg| {
            arg.to_str()
                .is_some_and(|s| diagnostic_exit(s).is_some() && message.contains(s))
        });
        if !echoed {
            return exit;
        }
    }
    let mut cause = Some(e);
    while let Some(err) = cause {
        if matches!(
            err.downcast_ref::<zams_api::AmsError>(),
            Some(
                zams_api::AmsError::NoiseUnresolved(_) | zams_api::AmsError::CrossingUnresolved(_)
            )
        ) {
            return Exit::Inconclusive;
        }
        cause = err.source();
    }
    if let Some(e) = e.downcast_ref::<CliError>() {
        return e.0;
    }
    if e.downcast_ref::<crate::cosim::TrialCircuitError>()
        .is_some_and(|e| e.numerical())
    {
        return Exit::Exec;
    }
    if e.downcast_ref::<io::Error>().is_some_and(|e| {
        matches!(
            e.kind(),
            io::ErrorKind::BrokenPipe
                | io::ErrorKind::StorageFull
                | io::ErrorKind::WriteZero
                | io::ErrorKind::QuotaExceeded
        )
    }) {
        return Exit::Output;
    }
    let phase = INVOCATION.get().map_or(Exit::Usage, |s| {
        *s.phase.lock().unwrap_or_else(|e| e.into_inner())
    });
    if phase == Exit::Usage && e.is::<io::Error>() {
        Exit::Input
    } else {
        phase
    }
}
pub fn report() -> std::sync::MutexGuard<'static, Outcome> {
    INVOCATION
        .get()
        .expect("CLI initialized")
        .report
        .lock()
        .unwrap_or_else(|e| e.into_inner())
}
pub fn check(check: Check) {
    if INVOCATION.get().is_none() {
        return;
    }
    let mut r = report();
    if check.binding {
        r.exit = r.exit.merge(check.exit);
    }
    if json() {
        r.checks.push(check);
    }
}
pub fn field(key: &str, value: String) {
    if json() {
        report().fields.insert(key.into(), value);
    }
}
pub fn artifact(path: &std::path::Path, source: &std::path::Path, complete: bool) -> Result<()> {
    if json() {
        let bytes = source.metadata()?.len();
        let hash = zams_cli::pdk_install::sha256_file(source)?;
        let ext = path.extension().and_then(|v| v.to_str()).unwrap_or("data");
        report().artifacts.push(format!(
            r#"{{"path":{},"format":{},"bytes":{bytes},"sha256":"{hash}","complete":{complete}}}"#,
            quoted(&path.to_string_lossy()),
            quoted(ext)
        ));
    }
    Ok(())
}

// Child startup messages describe the invocation. Forward them verbatim
// before adding a corner or worker label to the child's own diagnostic.
pub fn child_diagnostics(stderr: &[u8]) -> &[u8] {
    let mut rest = stderr;
    for line in stderr.split_inclusive(|&b| b == b'\n') {
        if !line.starts_with(b"OSDI realpath=") && !line.starts_with(b"note: ignored ") {
            break;
        }
        let _ = io::stderr().write_all(line);
        rest = &rest[line.len()..];
    }
    rest
}

pub struct Writer;
pub fn stdout() -> Writer {
    Writer
}
impl Write for Writer {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        if json() {
            report().body.extend_from_slice(data);
            Ok(data.len())
        } else {
            io::stdout().write(data)
        }
    }
    fn flush(&mut self) -> io::Result<()> {
        if json() {
            Ok(())
        } else {
            io::stdout().flush()
        }
    }
}

#[test]
fn result_v2_projection_matches_live_envelope() {
    use crate::machine::{object, render};
    use Exit::*;
    for exit in [Ok, Fail, Usage, Input, Exec, Inconclusive, Output] {
        for binding in [false, true] {
            let mut check = Check::new("limit", "test", exit);
            check.binding = binding;
            let report = Outcome {
                exit,
                checks: vec![check],
                threads: binding.then_some(4),
                ..Default::default()
            };
            let text = render("sim", "", &report, false).unwrap();
            let live = object(&text).unwrap();
            let provenance = object(live["provenance"]).unwrap();
            let source = report.result_v2(binding);
            assert_eq!(live["schema"], r#""zams.result/3""#);
            if binding && exit == Exit::Ok {
                assert_eq!(live["verdict"], r#""INCOMPLETE""#);
                assert_eq!(live["resolved_policy"], "null");
            }
            assert_eq!(live["status"], quoted(source.status));
            assert_eq!(live["exit_code"], source.exit_code.to_string());
            assert_eq!(provenance["zams_version"], quoted(source.zams_version));
            assert_eq!(
                provenance["threads"],
                source
                    .threads
                    .map_or_else(|| "null".into(), |n| n.to_string())
            );
        }
    }
}

#[test]
fn input_location_keeps_the_source_inside_a_child_command_error() {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("Cargo.toml");
    let message = format!(
        "sim with 1 thread(s) failed (exit status: 3): zams: {}:4: bad input",
        path.display()
    );
    let loc = Located::input(&message).unwrap();
    assert_eq!(loc.file, Some(path.as_path()));
    assert_eq!(loc.line, Some(4));
    assert!(Located::input("invalid value:42: expected a voltage").is_none());
}

#[test]
fn exit_rank_all_pairs() {
    use Exit::*;
    let all = [Ok, Inconclusive, Fail, Usage, Input, Exec, Output];
    for (i, &a) in all.iter().enumerate() {
        for (j, &b) in all.iter().enumerate() {
            assert_eq!(a.merge(b), if i >= 3 || i >= j { a } else { b });
        }
    }
}

pub fn limit(name: &str, kind: &'static str, value: Option<f64>, bound: f64, minimum: bool) {
    let margin = value
        .filter(|v| v.is_finite() && bound.is_finite())
        .map(|v| if minimum { v - bound } else { bound - v });
    let status = match margin {
        None => Exit::Inconclusive,
        Some(m) if m < 0. => Exit::Fail,
        _ => Exit::Ok,
    };
    let mut c = Check::new(name, kind, status);
    c.value = value;
    c.margin = margin;
    if minimum {
        c.min = Some(bound)
    } else {
        c.max = Some(bound)
    }
    check(c);
}
