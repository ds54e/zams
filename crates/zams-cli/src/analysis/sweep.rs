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
        if !table.rows.is_empty() {
            self.rows.push(table.rows);
        }
        Ok(())
    }

    fn finish(self, axes: Vec<String>, json: bool) -> Result<()> {
        let columns = axes.into_iter().chain(self.columns);
        let mut out = io::BufWriter::new(io::stdout().lock());
        if json {
            let columns = columns
                .map(|s| crate::quoted(&s))
                .collect::<Vec<_>>()
                .join(",");
            write!(out, "{{\"columns\":[{columns}],\"rows\":[")?;
        } else {
            writeln!(out, "{}", columns.collect::<Vec<_>>().join(","))?;
        }
        for (i, rows) in self.rows.into_iter().enumerate() {
            if json && i != 0 {
                out.write_all(b",")?;
            }
            out.write_all(rows.as_bytes())?;
        }
        if json {
            writeln!(out, "]}}")?;
        }
        Ok(out.flush()?)
    }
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
    let count = plan.template.point_count();
    let (outer, inner) = worker_counts(count, budget);
    let axes = plan.template.axes();
    let point = |i, cache: &ModelCache| {
        let mut table = Table {
            json,
            ..Default::default()
        };
        let result = plan.point(i, cache).and_then(|deck| {
            for axis in &axes {
                if let Some(value) = deck.coordinates.get(axis) {
                    write!(table.prefix, "{value}")?;
                } else if json {
                    table.prefix.push_str("null");
                }
                table.prefix.push(',');
            }
            if !axes.is_empty() {
                writeln!(table.diagnostics, "sweep {i} {:?}", deck.coordinates)?;
            }
            if command == "mc" {
                let probe = super::Probe::parse(super::required(flags, "--probe")?)?;
                super::mc::run(plan, i, deck, &probe, flags, &mut table, inner)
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
    output.finish(axes, json)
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
