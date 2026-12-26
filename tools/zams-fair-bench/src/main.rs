use std::{
    env,
    fs::File,
    io::{self, Write},
    process::ExitCode,
};
use zams_fair_bench::{Plan, Result, HELP};

fn publish(path: Option<&str>, fallback: impl Write, text: &str) -> Result<()> {
    match path {
        Some(file) => File::create_new(file)
            .and_then(|mut f| f.write_all(text.as_bytes()))
            .map_err(|e| format!("writing {file}: {e}"))?,
        None => {
            let mut out = fallback;
            out.write_all(text.as_bytes())?;
            out.flush()?;
        }
    }
    Ok(())
}

fn execute() -> Result<()> {
    let args: Vec<_> = env::args().skip(1).collect();
    if matches!(args.as_slice(), [flag] if flag == "-h" || flag == "--help") {
        println!("{HELP}");
        return Ok(());
    }
    let plan = Plan::parse(args)?;
    let report = plan.run()?;
    publish(
        plan.json_path.as_deref(),
        io::stdout().lock(),
        &report.json(),
    )?;
    publish(
        plan.markdown_path.as_deref(),
        io::stderr().lock(),
        &report.markdown(),
    )
}

fn main() -> ExitCode {
    match execute() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("zams-fair-bench: {e}");
            ExitCode::FAILURE
        }
    }
}
