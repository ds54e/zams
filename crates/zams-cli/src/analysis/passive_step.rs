//! `zams sp step FILE.sNp`: fit a Touchstone network with the causal passive
//! nport fitter, then evaluate the closed-form step, ramp or pulse response
//! of one scattering entry with `zams_solve::passive::step`.
use crate::outcome::{self, Exit};
use crate::Result;
use std::io::{BufWriter, Read as _, Write};
use std::path::{Path, PathBuf};
use zams_cli::quote_json as quoted;
use zams_solve::passive::step::StepKernel;

/// Touchstone inputs larger than this are rejected before parsing.
const MAX_INPUT_BYTES: u64 = 256 << 20;
const MAX_POINTS: usize = 1_000_000;
const DEFAULT_POINTS: usize = 1001;

/// True when the arguments select the Touchstone step subcommand. A regular
/// file named `step` in the working directory keeps its established meaning
/// as the positional `zams sp` deck, and help stays with `zams sp --help`.
pub(crate) fn handles(args: &[String]) -> bool {
    let mut words = args.iter().filter(|a| *a != "--json");
    words.next().is_some_and(|c| c == "sp")
        && words.next().is_some_and(|s| s == "step")
        && !args.iter().any(|a| crate::help::is_help(a))
        && !Path::new("step").is_file()
}

#[derive(Clone, Copy, PartialEq)]
enum Response {
    Step,
    Ramp(f64),
    Pulse(f64),
}

struct Options {
    input: PathBuf,
    entry: Option<(usize, usize)>,
    response: Response,
    stop: f64,
    points: usize,
    out: Option<PathBuf>,
}

fn usage(message: impl ToString) -> Box<dyn std::error::Error> {
    Exit::Usage.error(message)
}

fn positive_time(flag: &str, value: &str) -> Result<f64> {
    let v = crate::cli_support::number(flag, value).map_err(usage)?;
    if !v.is_finite() || v <= 0. {
        return Err(usage(format!(
            "{flag} must be a finite positive time in seconds, got {value:?}"
        )));
    }
    Ok(v)
}

fn port_index(value: &str) -> Option<usize> {
    crate::integer::<usize>(value).ok().filter(|&n| n >= 1)
}

fn parse(args: &[String]) -> Result<Options> {
    if args.iter().filter(|a| *a == "--json").count() > 1 {
        return Err(usage("duplicate --json"));
    }
    let mut input = None;
    let mut values: std::collections::BTreeMap<&str, &str> = Default::default();
    let mut iter = args.iter().map(String::as_str);
    // handles() matched the command words. Keep subsequent flags in place
    // so a --json in a value position cannot join two unrelated operands.
    iter.find(|&word| word == "step");
    while let Some(arg) = iter.next() {
        if arg == "--json" {
            continue;
        }
        if let Some(flag) = arg.strip_prefix("--") {
            let flag = match flag {
                "entry" | "response" | "rise" | "width" | "stop" | "points" | "out" => arg,
                _ => return Err(usage(format!("unknown sp step option {arg}"))),
            };
            let value = iter
                .next()
                .filter(|v| !v.starts_with('-'))
                .ok_or_else(|| usage(format!("missing value for {flag}")))?;
            if values.insert(flag, value).is_some() {
                return Err(usage(format!("duplicate {flag}")));
            }
        } else if arg.starts_with('-') && arg != "-" {
            return Err(usage(format!("unknown sp step option {arg}")));
        } else if input.replace(PathBuf::from(arg)).is_some() {
            return Err(usage("sp step takes exactly one Touchstone FILE.sNp"));
        }
    }
    let input = input.ok_or_else(|| usage("sp step requires a Touchstone FILE.sNp"))?;
    let entry = values
        .get("--entry")
        .map(|v| {
            v.split_once(',')
                .and_then(|(o, i)| Some((port_index(o)?, port_index(i)?)))
                .ok_or_else(|| usage(format!("--entry expects OUT,IN port numbers, got {v:?}")))
        })
        .transpose()?;
    let rise = values
        .get("--rise")
        .map(|v| positive_time("--rise", v))
        .transpose()?;
    let width = values
        .get("--width")
        .map(|v| positive_time("--width", v))
        .transpose()?;
    let response = match values.get("--response").copied().unwrap_or("step") {
        "step" if rise.is_none() && width.is_none() => Response::Step,
        "ramp" if width.is_none() => {
            Response::Ramp(rise.ok_or_else(|| usage("--response ramp requires --rise S"))?)
        }
        "pulse" if rise.is_none() => {
            Response::Pulse(width.ok_or_else(|| usage("--response pulse requires --width S"))?)
        }
        "step" | "ramp" | "pulse" => {
            return Err(usage(
                "--rise applies only to --response ramp and --width only to --response pulse",
            ))
        }
        other => {
            return Err(usage(format!(
                "--response expects step, ramp or pulse, got {other:?}"
            )))
        }
    };
    let stop = positive_time(
        "--stop",
        values
            .get("--stop")
            .ok_or_else(|| usage("sp step requires --stop S"))?,
    )?;
    let points = match values.get("--points") {
        None => DEFAULT_POINTS,
        Some(v) => crate::integer::<usize>(v)
            .ok()
            .filter(|n| (2..=MAX_POINTS).contains(n))
            .ok_or_else(|| {
                usage(format!(
                    "--points must be 2 through {MAX_POINTS}, got {v:?}"
                ))
            })?,
    };
    if stop / (points - 1) as f64 == 0. {
        return Err(usage(
            "--stop is too small to resolve the requested --points",
        ));
    }
    let out = values.get("--out").map(PathBuf::from);
    if out
        .as_deref()
        .is_some_and(|p| !p.extension().is_some_and(|e| e.eq_ignore_ascii_case("csv")))
    {
        return Err(usage("--out expects a FILE.csv destination"));
    }
    Ok(Options {
        input,
        entry,
        response,
        stop,
        points,
        out,
    })
}

/// Read a regular Touchstone file of at most `MAX_INPUT_BYTES`.
fn read_input(path: &Path) -> Result<(PathBuf, String, usize)> {
    let fail = |e: &dyn std::fmt::Display| outcome::input(format!("{}: {e}", path.display()));
    let ext = path
        .extension()
        .unwrap_or_default()
        .to_string_lossy()
        .to_ascii_lowercase();
    let ports = (1..=zams_solve::passive::MAX_PORTS)
        .find(|n| ext == format!("s{n}p"))
        .ok_or_else(|| usage(format!("{}: expected .s1p through .s64p", path.display())))?;
    let canonical = crate::source_text::canonicalize_input(path).map_err(|e| fail(&e))?;
    if !canonical.metadata().map_err(|e| fail(&e))?.is_file() {
        return Err(fail(&"Touchstone input is not a regular file"));
    }
    let mut options = std::fs::File::options();
    options.read(true);
    // A FIFO can replace a regular file between metadata and open.
    #[cfg(unix)]
    {
        use std::env::consts::{ARCH, OS};
        use std::os::unix::fs::OpenOptionsExt;
        // O_NONBLOCK differs across Unix ABIs. Only set known flag values.
        let nonblock = match (OS, ARCH) {
            ("linux", "mips" | "mips64" | "mips32r6" | "mips64r6") => 0x80,
            ("linux", "sparc" | "sparc64") => 0x4000,
            ("linux" | "android", _) => 0x800,
            ("solaris" | "illumos", _) => 0x80,
            ("freebsd" | "openbsd" | "netbsd" | "dragonfly", _) => 4,
            _ if cfg!(target_vendor = "apple") => 4,
            _ => {
                return Err(fail(
                    &"nonblocking Touchstone input unavailable on this Unix target",
                ))
            }
        };
        options.custom_flags(nonblock);
    }
    let file = options.open(&canonical).map_err(|e| fail(&e))?;
    let meta = file.metadata().map_err(|e| fail(&e))?;
    if !meta.is_file() {
        return Err(fail(&"Touchstone input is not a regular file"));
    }
    if meta.len() > MAX_INPUT_BYTES {
        return Err(fail(&"Touchstone input exceeds 256 MiB"));
    }
    let mut bytes = Vec::new();
    file.take(MAX_INPUT_BYTES + 1)
        .read_to_end(&mut bytes)
        .map_err(|e| fail(&e))?;
    if bytes.len() as u64 > MAX_INPUT_BYTES {
        return Err(fail(&"Touchstone input exceeds 256 MiB"));
    }
    let text = String::from_utf8(bytes).map_err(|_| fail(&"Touchstone input is not UTF-8"))?;
    Ok((canonical, text, ports))
}

/// Canonical output destination, rejecting any path that names the input.
fn output_path(out: &Path, input: &Path) -> Result<PathBuf> {
    // Resolve links first, so a link to the input is a collision rather
    // than a generic irregular destination.
    let same = std::fs::canonicalize(out).is_ok_and(|p| p == input) || same_file(out, input);
    if same {
        return Err(outcome::input(format!(
            "--out {} would overwrite the Touchstone input",
            out.display()
        )));
    }
    zams_cli::publish::regular_output_path(out).map_err(outcome::output)
}

#[cfg(unix)]
fn same_file(a: &Path, b: &Path) -> bool {
    use std::os::unix::fs::MetadataExt as _;
    match (std::fs::metadata(a), std::fs::metadata(b)) {
        (Ok(a), Ok(b)) => a.dev() == b.dev() && a.ino() == b.ino(),
        _ => false,
    }
}

#[cfg(not(unix))]
fn same_file(_: &Path, _: &Path) -> bool {
    false
}

fn evaluate(kernel: &StepKernel, response: Response, t: f64) -> Result<f64> {
    Ok(match response {
        Response::Step => kernel.step(t)?,
        Response::Ramp(rise) => kernel.ramp(t, rise)?,
        Response::Pulse(width) => kernel.pulse(t, width)?,
    })
}

pub(crate) fn run(args: &[String]) -> Result<()> {
    let options = parse(args)?;
    outcome::phase(Exit::Input);
    let (canonical, text, ports) = read_input(&options.input)?;
    let dest = options
        .out
        .as_deref()
        .map(|out| output_path(out, &canonical))
        .transpose()?;
    let (row, col) = options
        .entry
        .unwrap_or(if ports == 1 { (1, 1) } else { (2, 1) });
    if row > ports || col > ports {
        return Err(usage(format!(
            "--entry {row},{col} is outside the {ports}-port network"
        )));
    }
    let model = crate::touchstone::fit_standalone(&options.input, &text, ports)
        .map_err(|e| outcome::input(format!("{}: {e}", options.input.display())))?;
    outcome::phase(Exit::Exec);
    let kernel = model
        .step_kernel(row - 1, col - 1)
        .map_err(outcome::execution)?;
    let kind = match options.response {
        Response::Step => "step",
        Response::Ramp(_) => "ramp",
        Response::Pulse(_) => "pulse",
    };
    let column = format!("s{row}_{col}_{kind}");
    let json = outcome::json();
    let mut preview = Vec::new();
    let mut stream = |mut csv: Option<&mut dyn Write>| -> Result<()> {
        if let Some(writer) = &mut csv {
            writeln!(writer, "time_s,{column}").map_err(outcome::output)?;
        }
        let last = options.points - 1;
        for i in 0..=last {
            let t = if i == last {
                options.stop
            } else {
                i as f64 / last as f64 * options.stop
            };
            let y = evaluate(&kernel, options.response, t).map_err(outcome::execution)?;
            if !y.is_finite() {
                return Err(outcome::execution(format!(
                    "non-finite {kind} response at t={t:e} s"
                )));
            }
            if let Some(writer) = &mut csv {
                writeln!(writer, "{t:e},{y:e}").map_err(outcome::output)?;
            }
            if json && i < 20 {
                preview.push(format!("[{t:e},{y:e}]"));
            }
        }
        if let Some(writer) = csv {
            writer.flush().map_err(outcome::output)?;
        }
        Ok(())
    };
    outcome::phase(Exit::Output);
    if let Some(dest) = dest {
        let mut staged =
            crate::wave::raw::Destination::new(dest.clone()).map_err(outcome::output)?;
        stream(Some(&mut staged.file))?;
        staged.file.get_ref().sync_all().map_err(outcome::output)?;
        staged.commit().map_err(outcome::output)?;
        outcome::artifact(&dest, &dest, true).map_err(outcome::output)?;
    } else if json {
        stream(None)?;
    } else {
        stream(Some(&mut BufWriter::new(std::io::stdout().lock())))?;
    }
    if json {
        outcome::field("input", quoted(&options.input.to_string_lossy()));
        outcome::field("ports", ports.to_string());
        outcome::field("entry", format!("[{row},{col}]"));
        outcome::field("response", quoted(kind));
        if let Response::Ramp(v) | Response::Pulse(v) = options.response {
            let key = if kind == "ramp" { "rise_s" } else { "width_s" };
            outcome::field(key, format!("{v:e}"));
        }
        outcome::field("delay_s", format!("{:e}", kernel.delay()));
        outcome::field("dc_gain", format!("{:e}", kernel.dc_gain()));
        outcome::field("poles", model.pole_count().to_string());
        let body = preview.join(",");
        write!(
            outcome::stdout(),
            r#"{{"columns":["time_s",{}],"rows":[{body}],"stream_count":{}}}"#,
            quoted(&column),
            options.points
        )
        .map_err(outcome::output)?;
    }
    Ok(())
}
