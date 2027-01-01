use super::*;

// Two chains with different lower patterns. The staging frontier cuts the
// second chain, and the targets store the shared tail in different slots.
const CHAIN: usize = 33;
const LEVEL: usize = CHAIN + 5;
const TARGETS: usize = 8 * WIDTH;
const TAIL: usize = LEVEL + TARGETS;
const N: usize = TAIL + 71;

struct Fixture {
    previous: Vec<Vec<Panel>>,
    position: Vec<(usize, usize)>,
    targets: Vec<Arc<PanelPattern>>,
    input: Vec<f64>,
}

impl Fixture {
    fn new() -> Self {
        let mut position: Vec<_> = (0..N).map(|i| (i, 0)).collect();
        let indices: Vec<_> = (0..N).collect();
        let mut patterns = Vec::new();
        for k in 0..LEVEL {
            let mut pat = PanelPattern::default();
            let start = if k < CHAIN { 0 } else { CHAIN };
            let rows: Vec<_> = (k..LEVEL)
                .chain((TAIL..N).step_by(if start == 0 { 2 } else { 4 }))
                .collect();
            pat.push(&rows, 0, k, &indices, N, None, k - start + 1);
            patterns.push(vec![pat]);
        }
        let mut targets = Vec::new();
        let mut input = vec![0.; N * TARGETS + 1];
        for t in 0..TARGETS {
            if t % WIDTH == 0 {
                targets.push(PanelPattern::default());
            }
            let k = LEVEL + t;
            position[k] = (LEVEL, t);
            let rows: Vec<_> = (0..LEVEL)
                .chain([k])
                .chain(
                    (TAIL..N).filter(|r| (r - TAIL).is_multiple_of(2) || (r + t).is_multiple_of(3)),
                )
                .collect();
            let mut local = vec![0; N];
            let mut sources = vec![N * TARGETS; N];
            for (i, &r) in rows.iter().enumerate() {
                local[r] = i as u16;
                if t % 2 == 0 || r == k || i % 7 == 0 {
                    sources[r] = t * N + r;
                    input[t * N + r] = if r == k {
                        8.
                    } else if i % 9 == 0 {
                        -0.
                    } else {
                        ((t * 13 + r * 7) % 89) as f64 / 151. - 0.3
                    };
                }
            }
            let p = targets.last_mut().unwrap();
            p.push(&rows, LEVEL, k, &sources, N * TARGETS, None, 1);
            p.cache_runs(&patterns, &position, &local, 1024).unwrap();
        }
        let previous = patterns
            .into_iter()
            .enumerate()
            .map(|(k, mut level)| {
                let mut p = Panel::new(&Arc::new(level.pop().unwrap()));
                for (i, v) in p.values.iter_mut().enumerate() {
                    *v = ((k * 11 + i * 17) % 47) as f64 / 1733. - 0.013;
                }
                vec![p]
            })
            .collect();
        Self {
            previous,
            position,
            targets: targets.into_iter().map(Arc::new).collect(),
            input,
        }
    }

    fn reference(&self, pattern: &Arc<PanelPattern>, dirty: &[bool]) -> Panel {
        let mut panel = Panel::new(pattern);
        for p in 0..pattern.len() {
            panel.numeric::<true>(
                p,
                &self.previous,
                &self.position,
                &self.input,
                dirty[pattern.pivot(p)],
                None,
            );
        }
        panel.minimum();
        panel
    }
}

fn compare(actual: &Panel, reference: &Panel) {
    for (i, (x, y)) in actual.values.iter().zip(&reference.values).enumerate() {
        assert_eq!(x.to_bits(), y.to_bits(), "slot {i}");
    }
    for (a, b) in actual.state.iter().zip(&reference.state) {
        assert_eq!(a.upper_max.to_bits(), b.upper_max.to_bits());
        assert_eq!(a.pivot_abs.to_bits(), b.pivot_abs.to_bits());
        assert_eq!(a.ratio.to_bits(), b.ratio.to_bits());
        assert_eq!(a.changed, b.changed);
    }
    assert_eq!(actual.ratio.to_bits(), reference.ratio.to_bits());
}

#[test]
fn shared_runs_resume_at_target_level_and_split_at_clean_columns() {
    let f = Fixture::new();
    let pattern = &f.targets[0];
    assert_eq!(pattern.groups.count_ones() as usize, WIDTH - 3);
    let mut dirty = vec![true; N];
    dirty[LEVEL + 3] = false;
    dirty[LEVEL + 9] = false;
    let reference = f.reference(pattern, &dirty);
    let mut groups = Scatter::default();
    groups.prepare_groups(pattern, &f.previous, &f.position, &f.input, Some(&dirty));
    for (p, prefix) in groups.prefix.iter().enumerate() {
        let grouped = (4..8).contains(&p) || (10..30).contains(&p);
        assert_eq!(prefix.pivots, if grouped { CHAIN } else { 0 });
    }
    for cut in [CHAIN - 1, CHAIN + 2, LEVEL] {
        let mut panel = Panel::new(pattern);
        let mut work = Scatter::default();
        work.prepare(
            &panel,
            &f.previous[..cut],
            &f.position,
            &f.input,
            Some(&dirty),
        );
        for (p, prefix) in work.prefix.iter().enumerate() {
            let ready = if !dirty[LEVEL + p] || cut < CHAIN {
                0
            } else if cut < LEVEL {
                CHAIN
            } else {
                LEVEL
            };
            assert_eq!(prefix.pivots, ready);
            if ready == CHAIN {
                assert_eq!(prefix.offset, pattern.cols[p].runs + 2 + 3 * CHAIN + 5 + 36);
            }
        }
        panel.update(
            &f.previous,
            &f.position,
            &f.input,
            Some(&dirty),
            &(LEVEL..TAIL),
            Some(&mut work),
        );
        assert!(work.prefix.iter().all(|s| s.pivots == 0));
        assert_eq!((panel.updated, panel.root_updated), (WIDTH - 2, WIDTH - 2));
        compare(&panel, &reference);
    }
}

#[test]
fn staged_panel_runs_match_individual_columns_at_one_four_and_eight_threads() {
    let f = Fixture::new();
    for len in [1, 2, 3, 4, 5, 7, 8, 16, 32, 33, 64] {
        let mut dirty = vec![false; N];
        for chunk in dirty[LEVEL..TAIL].chunks_mut(len + 1) {
            let n = len.min(chunk.len());
            chunk[..n].fill(true);
        }
        let want: Vec<_> = f.targets.iter().map(|p| f.reference(p, &dirty)).collect();
        for workers in [1, 4, 8] {
            let mut panels: Vec<_> = f.targets.iter().map(Panel::new).collect();
            let update = |batch: &mut [Panel]| {
                for panel in batch {
                    panel.update(
                        &f.previous,
                        &f.position,
                        &f.input,
                        Some(&dirty),
                        &(LEVEL..TAIL),
                        None,
                    );
                }
            };
            std::thread::scope(|scope| {
                for batch in panels.chunks_mut(8 / workers) {
                    scope.spawn(|| update(batch));
                }
            });
            for (a, b) in panels.iter().zip(&want) {
                compare(a, b);
            }
        }
    }
}

#[test]
fn staged_runs_preserve_growth_and_nonfinite_rejection() {
    let mut f = Fixture::new();
    for level in &mut f.previous {
        level[0].values.fill(-1.);
    }
    for t in 0..4 {
        f.input[t * N..(t + 1) * N].fill(1.);
    }
    f.input[N] = f64::INFINITY;
    f.input[2 * N] = f64::from_bits(0x7ff8_0000_0000_00ab);
    let pattern = &f.targets[0];
    let mut dirty = vec![false; N];
    dirty[LEVEL..LEVEL + 4].fill(true);
    let mut panel = Panel::new(pattern);
    panel.update(
        &f.previous,
        &f.position,
        &f.input,
        Some(&dirty),
        &(LEVEL..TAIL),
        None,
    );
    compare(&panel, &f.reference(pattern, &dirty));
    // Wilkinson growth in the first target with a finite unit diagonal.
    assert_eq!(panel.column(0).values[CHAIN - 1], 2_f64.powi(32));
    assert_eq!(panel.column(0).values[LEVEL], 1.);
    assert!(panel.state[..4].iter().all(|s| s.ratio == 0.));
}
