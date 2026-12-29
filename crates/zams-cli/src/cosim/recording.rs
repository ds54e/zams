//! Join dense observations at the union of island mesh endpoints, or a uniform grid.
use super::*;
use std::collections::VecDeque;
use zams_solve::CommittedSegment;

// A single temp coordinate has the same meaning as in a sim recording.
// Keep distinct island temperatures separate when no run-wide value exists.
pub(super) fn temperatures(
    decks: &[(&str, &LoadedDeck, zams_solve::Config)],
) -> Result<Vec<(String, f64)>> {
    let temps = decks
        .iter()
        .map(|(_, deck, _)| deck.wave_temperature())
        .collect::<Result<Vec<_>>>()?;
    let Some(&temp) = temps.iter().flatten().next() else {
        return Ok(vec![]);
    };
    if temps.iter().all(|t| t.unwrap_or(27.) == temp) {
        return Ok(vec![("temp".into(), temp)]);
    }
    Ok(decks
        .iter()
        .zip(temps)
        .map(|((name, _, _), t)| (format!("temp({name})"), t.unwrap_or(27.)))
        .collect())
}

struct Sample {
    at: PhysTime,
    time: f64,
    row_at: PhysTime,
    voltages: Vec<f64>,
    settled: Vec<(usize, f64)>,
}

// At worst the first island queues every grid point until the others arrive.
// Budget the full voltage row, allocation overhead, and spare VecDeque slots.
// A single very wide row is the minimum unit of work.
pub(super) fn uniform_window(columns: usize, period: u64) -> u64 {
    const QUEUE_BYTES: usize = 4 * 1024 * 1024;
    let row = columns
        .saturating_mul(size_of::<f64>())
        .saturating_add(2 * size_of::<Sample>() + 2 * size_of::<usize>());
    period.saturating_mul((QUEUE_BYTES / row).max(1) as u64)
}

fn fill_voltages(
    segment: &CommittedSegment<'_>,
    at: PhysTime,
    settled: bool,
    columns: &[(usize, [Node; 2])],
    values: &mut [f64],
) {
    let right = segment.right_limit.filter(|_| settled && at == segment.end);
    let u = segment.fraction(at);
    let voltage = |node| match right {
        Some(x) => zams_solve::voltage(x, node),
        None => segment.step.node_at(node, u),
    };
    for &(col, [p, n]) in columns {
        values[col] = voltage(p) - voltage(n);
    }
}

impl Circuit<'_> {
    // An idle exchange can sample a step before a subsequent DRIVE shortens
    // it. Resample only the replaced part of that island's mesh. The digital
    // latches and the other islands already have their final values.
    pub(super) fn revise_uniform(&self, wave: &mut xwf2::Writer<File>, period: u64) -> Result<()> {
        let mut result = Ok(());
        let solver = self.bridge.solver();
        solver.visit_replaced_prefix(|group, segment| {
            let after = |at: PhysTime| (at.0 >> 64) as u64 / period + 1;
            let rows = after(segment.start)..after(segment.end);
            if rows.is_empty() || result.is_err() {
                return;
            }
            let columns: Vec<_> = self
                .voltages
                .iter()
                .enumerate()
                .filter_map(|(i, &(_, (owner, pair)))| (group == owner).then_some((i, pair)))
                .collect();
            if columns.is_empty() {
                return;
            }
            let mut scratch = None;
            result = wave.revise_samples(
                rows,
                self.voltage_columns(),
                |index, values| {
                    let at = PhysTime::at(SvTick(index * period));
                    fill_voltages(&segment, at, true, &columns, values);
                },
                || {
                    let dir = scratch
                        .insert(Scratch::new().map_err(|e| std::io::Error::other(e.to_string()))?);
                    File::create_new(dir.0.join("tail"))
                },
            );
        })?;
        Ok(result?)
    }

    /// Return the adaptive left limit for comparison with the settled exchange.
    pub(super) fn commit_interval(
        &mut self,
        tick: SvTick,
        events: &[AmsBoundaryEvent],
        mut row: Vec<f64>,
        wave: Option<&mut xwf2::Writer<File>>,
        uniform: Option<u64>,
    ) -> Result<Option<Vec<f64>>> {
        let quantum = self.quantum;
        let voltage_columns = self.voltage_columns();
        let time_column = self.wave_temperatures.len();
        let mut observe = |group: usize, segment: &CommittedSegment<'_>| -> Result<()> {
            for meter in &mut self.rnm.meters {
                meter.sample(group, segment, events)?;
            }
            self.resistances[group].check_segment(segment)?;
            self.scalars.sample_segment(group, segment, quantum);
            Ok(())
        };
        let end = PhysTime::at(tick);
        let groups = self.resistances.len();
        let solver = self.bridge.solver_mut();
        let Some(wave) = wave else {
            visit_dense(solver, groups, end, |i, s| observe(i, &s))?;
            return Ok(None);
        };
        let count = self.voltages.len();
        let mut columns = vec![Vec::new(); groups];
        for (column, &(_, (group, node))) in self.voltages.iter().enumerate() {
            columns[group].push((column, node));
        }
        let sense_offset = voltage_columns.end + self.drives.len();
        let mut changes = events.iter().peekable();
        let mut advance = |row: &mut [f64], row_at, settled: bool| -> Result<()> {
            // Coincident publications belong to the settled row, even when
            // earlier fractional crossings were delivered in the same OPEN.
            while let Some(event) =
                changes.next_if(|e| e.at < row_at || (settled && e.at == row_at))
            {
                if self.power.isolated(event.slot as usize) {
                    continue; // Only the effective value at OPEN reaches the peer.
                }
                // RNM slots follow the analog senses. Host latches exist only in the row.
                let mut index = event.slot as usize - self.drives.len();
                if index >= self.senses.len() {
                    index += self.host.bits.len();
                }
                row[sense_offset + index] = match &event.drive.value {
                    AmsValue::Norton { j, .. } => *j,
                    v => logic_number(
                        self.transfers[event.slot as usize].apply(Logic::from_value(v)?),
                    ),
                };
            }
            Ok(())
        };
        let mut emit = |time, row_at, values: &[f64], settled: &[(usize, f64)]| -> Result<()> {
            row[time_column] = time;
            row[voltage_columns.clone()].copy_from_slice(values);
            if !settled.is_empty() {
                advance(&mut row, row_at, false)?;
                wave.row(&row)?;
                for &(col, value) in settled {
                    row[voltage_columns.start + col] = value;
                }
            }
            advance(&mut row, row_at, true)?;
            Ok(wave.row(&row)?)
        };

        let start = self.sealed.0;
        let mut grid =
            uniform.map(|period| (period, (start - start % period).saturating_add(period)));
        let mut last_at = PhysTime::at(self.sealed);
        let mut pending = VecDeque::<Sample>::new();
        // Absolute row numbers prevent rescanning the backlog of a slower island.
        let mut first = 0;
        let mut next_row = vec![0; groups];
        let mut values = vec![0.; count];
        let mut settled = Vec::new();
        let visit = |group: usize, segment: CommittedSegment<'_>| -> Result<()> {
            observe(group, &segment)?;
            // Merge coincident island jumps into one pair. Other islands use
            // the same interpolated values on both sides. The exchange itself
            // is paired by record() after the digital latches settle.
            let right = segment.right_limit.filter(|x| {
                uniform.is_none() && segment.end < end && !std::ptr::eq(*x, &*segment.step.last)
            });
            let fill = |at, values: &mut [f64], settled: &mut Vec<(usize, f64)>| {
                fill_voltages(&segment, at, uniform.is_some(), &columns[group], values);
                if let Some(x) = right.filter(|_| at == segment.end) {
                    for &(col, [p, n]) in &columns[group] {
                        let value = zams_solve::voltage(x, p) - zams_solve::voltage(x, n);
                        if value != values[col] {
                            settled.push((col, value));
                        }
                    }
                }
            };
            // Segments arrive in end-time order. All pending observations fit
            // in this group's current segment or were already filled by it.
            for sample in pending.range_mut(next_row[group] - first..) {
                fill(sample.at, &mut sample.voltages, &mut sample.settled);
            }
            let mut add = |at, time, row_at| -> Result<()> {
                settled.clear();
                fill(at, &mut values, &mut settled);
                if groups == 1 {
                    return emit(time, row_at, &values, &settled);
                }
                pending.push_back(Sample {
                    at,
                    time,
                    row_at,
                    voltages: values.clone(),
                    settled: std::mem::take(&mut settled),
                });
                Ok(())
            };
            if let Some((period, next)) = &mut grid {
                while *next < tick.0 {
                    let at = PhysTime::at(SvTick(*next));
                    if at > segment.end {
                        break;
                    }
                    add(at, wave_seconds(*next, self.quantum)?, at)?;
                    *next = next.saturating_add(*period);
                }
            } else if segment.end < end {
                let time = segment.end.diff_sec(PhysTime(0), self.quantum.seconds());
                let row_at = crate::wave::vcd::sample_time(time, self.quantum)?;
                if last_at < row_at && row_at < end {
                    add(segment.end, time, row_at)?;
                    last_at = row_at;
                }
            } else {
                // The final segments arrive together in group order. Retain
                // each island's incoming polynomial, including clipped steps.
                fill_voltages(&segment, end, false, &columns[group], &mut values);
            }
            next_row[group] = first + pending.len();
            let complete = *next_row.iter().min().unwrap();
            while first < complete {
                let sample = pending.pop_front().unwrap();
                emit(
                    sample.time,
                    sample.row_at,
                    &sample.voltages,
                    &sample.settled,
                )?;
                first += 1;
            }
            Ok(())
        };
        visit_dense(solver, groups, end, visit)?;
        if !pending.is_empty() {
            return Err("incomplete island waveform interval".into());
        }
        if uniform.is_some() {
            return Ok(None);
        }
        advance(&mut row, end, false)?;
        row[voltage_columns].copy_from_slice(&values);
        Ok(Some(row))
    }
}

fn visit_dense(
    solver: &mut AnalogSolverBridge,
    groups: usize,
    end: PhysTime,
    mut visit: impl FnMut(usize, CommittedSegment<'_>) -> Result<()>,
) -> Result<()> {
    let mut result = Ok(());
    let mut consume = |i, segment: CommittedSegment<'_>| {
        if result.is_ok() {
            result = visit(i, segment);
        }
    };
    if groups == 1 {
        solver.seal_with_dense(end, 0, |s| consume(0, s))?;
    } else {
        solver.seal_with_dense_groups(end, consume)?;
    }
    result
}
