use super::{run_point, DeckPlan, Flags, Result, Table};
use crate::deck::ModelCache;
use std::{
    collections::BTreeMap,
    fmt::Write as _,
    io::{self, Write as _},
    sync::Mutex,
    thread,
};

struct Point {
    table: Table,
    error: Option<String>,
}

// Keep the formatted rows in their point buffers until all points succeed.
#[derive(Default)]
struct Output {
    columns: Vec<String>,
    rows: Vec<String>,
    mc_files: Vec<std::path::PathBuf>,
}

impl Table {
    pub(super) fn coordinate_prefix(
        &self,
        axes: &[String],
        coordinates: &BTreeMap<String, f64>,
    ) -> String {
        let mut prefix = String::new();
        for axis in axes {
            if let Some(value) = coordinates.get(axis) {
                write!(prefix, "{value}").unwrap();
            } else if self.json {
                prefix.push_str("null");
            }
            prefix.push(',');
        }
        prefix
    }

    pub(crate) fn write(self, writer: impl io::Write) -> Result<()> {
        let json = self.json;
        let mut output = Output::default();
        output.commit(Point {
            table: self,
            error: None,
        })?;
        output.finish(vec![], json, std::iter::empty(), writer)
    }
}

impl Output {
    fn commit(&mut self, point: Point) -> Result<()> {
        let table = point.table;
        let (before, after) = table.diagnostics.split_at(table.columns_at);
        let mut err = io::stderr().lock();
        err.write_all(before)?;
        if self.columns.is_empty() {
            self.columns = table.columns;
        } else if !table.columns.is_empty() && self.columns != table.columns {
            return Err("inconsistent sweep output columns".into());
        }
        err.write_all(after)?;
        if let Some(error) = point.error {
            return Err(error.into());
        }
        for path in &table.mc_files {
            io::copy(
                &mut std::fs::File::open(path.with_extension("err"))?,
                &mut err,
            )?;
        }
        self.mc_files.extend(table.mc_files);
        if !table.rows.is_empty() {
            self.rows.push(table.rows);
        }
        Ok(())
    }

    fn spool_scalar(&mut self, mut table: Table, spool: &mut impl io::Write) -> Result<()> {
        let comma = table.json && !self.columns.is_empty();
        let rows = std::mem::take(&mut table.rows);
        self.commit(Point { table, error: None })?;
        if comma {
            spool.write_all(b",")?;
        }
        Ok(spool.write_all(rows.as_bytes())?)
    }

    fn finish(
        self,
        axes: Vec<String>,
        json: bool,
        envelope_files: impl Iterator<Item = std::path::PathBuf>,
        writer: impl io::Write,
    ) -> Result<()> {
        let columns = axes.into_iter().chain(self.columns);
        let mut out = io::BufWriter::new(writer);
        if json {
            let columns = columns
                .map(|s| crate::quoted(&s))
                .collect::<Vec<_>>()
                .join(",");
            let schema = crate::JSON_V1_PREFIX;
            write!(out, "{{{schema}\"columns\":[{columns}],\"rows\":[")?;
        } else {
            writeln!(out, "{}", columns.collect::<Vec<_>>().join(","))?;
        }
        for (i, rows) in self.rows.into_iter().enumerate() {
            if json && i != 0 {
                out.write_all(b",")?;
            }
            out.write_all(rows.as_bytes())?;
        }
        for (i, path) in self.mc_files.into_iter().chain(envelope_files).enumerate() {
            if json && i != 0 {
                out.write_all(b",")?;
            }
            io::copy(&mut std::fs::File::open(path)?, &mut out)?;
        }
        if json {
            writeln!(out, "]}}")?;
        }
        Ok(out.flush()?)
    }
}

// A CLI process runs one command. For structured MC rows, reserve the original
// stdout for the result writer before any trial can load a native model.
// OSDI display callbacks (and native stdio at process exit) then go to stderr.
#[cfg(unix)]
fn mc_output() -> io::Result<std::fs::File> {
    use std::os::fd::{AsFd, AsRawFd};
    unsafe extern "C" {
        fn dup2(oldfd: i32, newfd: i32) -> i32;
    }
    let stdout = io::stdout();
    stdout.lock().flush()?;
    let result = stdout.as_fd().try_clone_to_owned()?;
    // SAFETY: both descriptors are live standard streams. dup2 atomically
    // replaces fd 1 while the owned duplicate keeps the result stream open.
    if unsafe { dup2(io::stderr().as_raw_fd(), stdout.as_raw_fd()) } == -1 {
        return Err(io::Error::last_os_error());
    }
    Ok(result.into())
}

/// Stage scalar tables until every point has validated its schema. Reserve
/// stdout before the callback loads any native models.
pub(super) fn write_mc_tables(
    json: bool,
    scalar_sweep: bool,
    build: impl FnOnce(&mut dyn FnMut(Table) -> Result<()>) -> Result<Vec<String>>,
) -> Result<()> {
    #[cfg(unix)]
    let writer = mc_output()?;
    let mut output = Output::default();
    // All scalar corners share one spool, so neither rows nor one path per
    // corner accumulate while we wait for the final schema check.
    let dir = scalar_sweep.then(crate::Scratch::new).transpose()?;
    let path = dir.as_ref().map(|dir| dir.0.join("rows"));
    let mut spool = path
        .as_ref()
        .map(std::fs::File::create)
        .transpose()?
        .map(io::BufWriter::new);
    let axes = build(&mut |table| match &mut spool {
        Some(rows) => output.spool_scalar(table, rows),
        None => output.commit(Point { table, error: None }),
    })?;
    if let Some(mut rows) = spool {
        rows.flush()?;
    }
    #[cfg(not(unix))]
    let writer = io::stdout().lock();
    output.finish(axes, json, path.into_iter(), writer)
}

pub(super) fn worker_counts(points: usize, budget: usize) -> (usize, usize) {
    let outer = points.min(budget);
    (outer, if outer > 1 { 1 } else { budget })
}

pub(super) fn run(
    plan: &DeckPlan,
    command: &str,
    flags: &Flags,
    json: bool,
    budget: usize,
) -> Result<()> {
    let mismatch = super::mismatch(command);
    #[cfg(unix)]
    let mc_writer = (mismatch || command == "mc" && flags.contains_key("--analysis"))
        .then(mc_output)
        .transpose()?;
    let count = plan.template.point_count();
    let (outer, inner) = worker_counts(count, budget);
    let spool = (command == "mc")
        .then(|| super::mc::Spool::new(inner))
        .transpose()?;
    // Stage one envelope table per deck point until the whole sweep succeeds.
    let envelope_dir = (command == "envlp").then(crate::Scratch::new).transpose()?;
    let axes = plan.template.axes();
    let point = |i, cache: &ModelCache| {
        let mut table = Table {
            json,
            ..Default::default()
        };
        let ledger = crate::front::DrawLedger::default();
        let deck = if mismatch {
            plan.frozen_point(i, &ledger, cache)
        } else if command == "mc" && flags.contains_key("--analysis") && plan.resample_params {
            super::mc::schema_deck(plan, i, flags, cache)
        } else {
            plan.point(i, cache)
        };
        let result = deck.and_then(|mut deck| {
            table.prefix = table.coordinate_prefix(&axes, &deck.coordinates);
            if !axes.is_empty() {
                writeln!(table.diagnostics, "sweep {i} {:?}", deck.coordinates)?;
            }
            if mismatch {
                let probe = if command == "stbmatch" {
                    super::lti::stb_probe(&deck, flags)?
                } else {
                    plan.mismatch_probe(i)?
                }
                .to_owned();
                super::dcmatch::run(
                    &mut deck,
                    ledger,
                    super::dcmatch::Readout {
                        probe: &probe,
                        flags,
                        command,
                    },
                    &mut table,
                    inner,
                    |side| plan.frozen_point(i, side, cache),
                )
            } else if let Some(spool) = &spool {
                table.mc_files = super::mc::run(plan, i, deck, flags, &mut table, spool)?;
                Ok(())
            } else if let Some(dir) = &envelope_dir {
                let file = std::fs::File::create(dir.0.join(i.to_string()))?;
                let mut rows = io::BufWriter::new(file);
                super::envelope::run(&mut deck, flags, &mut table, inner, &mut rows)?;
                Ok(rows.flush()?)
            } else {
                run_point(command, deck, flags, &mut table, inner)
            }
        });
        Point {
            table,
            error: result.err().map(|e| e.to_string()),
        }
    };

    let mut output = Output::default();
    if outer <= 1 {
        let cache = ModelCache::default();
        for i in 0..count {
            output.commit(point(i, &cache))?;
        }
    } else {
        run_parallel(count, outer, point, &mut output)?;
    }
    let envelope_files = envelope_dir
        .iter()
        .flat_map(|dir| (0..count).map(|i| dir.0.join(i.to_string())));
    #[cfg(unix)]
    if let Some(writer) = mc_writer {
        return output.finish(axes, json, envelope_files, writer);
    }
    output.finish(axes, json, envelope_files, io::stdout().lock())
}

fn run_parallel(
    count: usize,
    workers: usize,
    point: impl Fn(usize, &ModelCache) -> Point + Sync,
    output: &mut Output,
) -> Result<()> {
    // A worker claims its next index after finishing a point. Only claiming
    // work and committing consecutive results need the lock.
    struct Queue<'a> {
        remaining: std::ops::Range<usize>,
        next_commit: usize,
        ready: BTreeMap<usize, Point>,
        output: &'a mut Output,
        error: Option<String>,
    }
    let queue = Mutex::new(Queue {
        remaining: workers..count,
        next_commit: 0,
        ready: BTreeMap::new(),
        output,
        error: None,
    });
    let work = |mut index| {
        let cache = ModelCache::default();
        loop {
            let result = point(index, &cache);
            let mut q = queue.lock().unwrap();
            if q.error.is_some() {
                return;
            }
            if result.error.is_some() {
                // All earlier indices are already assigned. Let them finish
                // so the first error in deck order wins.
                q.remaining = count..count;
            }
            q.ready.insert(index, result);
            let mut next = q.next_commit;
            while let Some(result) = q.ready.remove(&next) {
                if let Err(e) = q.output.commit(result) {
                    q.error = Some(e.to_string());
                    return;
                }
                next += 1;
            }
            q.next_commit = next;
            match q.remaining.next() {
                Some(i) => index = i,
                None => return,
            }
        }
    };
    thread::scope(|scope| -> Result<()> {
        for worker in 1..workers {
            let work = &work;
            if let Err(e) = thread::Builder::new().spawn_scoped(scope, move || work(worker)) {
                queue.lock().unwrap().remaining = count..count;
                return Err(e.into());
            }
        }
        work(0);
        Ok(())
    })?;
    if let Some(error) = queue.into_inner().unwrap().error {
        return Err(error.into());
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn scalar_sweep_spools_every_completed_row() -> Result<()> {
    let mut output = Output::default();
    let mut spool = Vec::new();
    for point in 0..256 {
        let mut table = Table {
            json: true,
            ..Default::default()
        };
        table.columns(["point".into()])?;
        table.row(&point.to_string());
        spool.clear();
        output.spool_scalar(table, &mut spool)?;
        let separator = if point == 0 { "" } else { "," };
        assert_eq!(spool, format!("{separator}[{point}]\n").as_bytes());
        assert!(output.rows.is_empty() && output.mc_files.is_empty());
    }
    Ok(())
}
