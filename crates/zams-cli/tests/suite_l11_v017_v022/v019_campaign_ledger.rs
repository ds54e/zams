#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    collections::BTreeMap,
    fs::{self, File, OpenOptions},
    io::{self, BufRead, BufReader, Write},
    path::{Path, PathBuf},
    process::{Command, Stdio},
};
use zams_cli::{
    campaign::*,
    pdk_install::{hex, sha256_bytes},
};

struct Fixture {
    dir: PathBuf,
    fp: CampaignFingerprint,
    points: Vec<PointFingerprint>,
}

impl Fixture {
    fn new() -> Self {
        let root = test_dir::create("campaign");
        for corner in ["tt", "ss"] {
            fs::write(root.join(corner), corner).unwrap();
        }
        let dir = root.join("run");
        let (fp, points) = Self::inputs(&root);
        Self { dir, fp, points }
    }

    fn inputs(root: &Path) -> (CampaignFingerprint, Vec<PointFingerprint>) {
        let fp = CampaignFingerprint {
            binary_identity: binary_identity().unwrap().into(),
            analysis_kind: "tran".into(),
            solver_flags: BTreeMap::from([("method".into(), "gear".into())]),
            settings: BTreeMap::from([("setting".into(), "quoted\"\nλ".into())]),
            base_seed: u64::MAX,
            variation_mode: "process".into(),
            metric_names: vec!["gain".into(), "phase".into()],
            start_mode: StartMode::Cold,
        };
        let points = ["tt", "ss"]
            .map(|corner| point(&root.join(corner), corner))
            .to_vec();
        (fp, points)
    }

    fn open(&self, resume: bool) -> Campaign {
        Campaign::open(&self.dir, &self.fp, &self.points, resume).unwrap()
    }

    fn ledger(&self) -> PathBuf {
        self.dir.join("trials.zlg")
    }

    fn len(&self) -> usize {
        fs::metadata(self.ledger()).unwrap().len() as usize
    }

    fn expect_corruption(&self, bytes: &[u8]) {
        fs::write(self.ledger(), bytes).unwrap();
        assert!(matches!(
            Campaign::open(&self.dir, &self.fp, &self.points, true),
            Err(CampaignError::Corrupt { .. })
        ));
        assert_eq!(fs::read(self.ledger()).unwrap(), bytes);
    }
}

impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(self.dir.parent().unwrap()).unwrap();
    }
}

fn point(path: &Path, corner: &str) -> PointFingerprint {
    PointFingerprint::compute(&[path.into()], &[], corner, 27.0, &BTreeMap::new()).unwrap()
}

fn trials(seed: u64) -> Vec<Trial> {
    let mut trials = (0..CHUNK_TRIALS)
        .map(|i| Trial {
            status: TrialStatus::Ok,
            metric_bits: vec![(1.0_f64).to_bits() + seed + i as u64, (-0.0_f64).to_bits()],
        })
        .collect::<Vec<_>>();
    trials[1].metric_bits[1] = 0x7ff8_0000_0000_0001;
    trials[4] = Trial {
        status: TrialStatus::SolverFailed {
            code: -42,
            message: "no convergence Δ".into(),
        },
        metric_bits: vec![],
    };
    trials
}

#[test]
fn c2_every_byte_of_torn_last_record_recovers_only_the_tail() {
    let f = Fixture::new();
    let mut campaign = f.open(false);
    campaign.append(0, 0, &trials(0)).unwrap();
    campaign.append(1, 0, &trials(1)).unwrap();
    campaign.flush().unwrap();
    let boundary = f.len();
    campaign.append(0, 1, &trials(2)).unwrap();
    campaign.close().unwrap();
    let full = fs::read(f.ledger()).unwrap();
    for cut in boundary..full.len() {
        fs::write(f.ledger(), &full[..cut]).unwrap();
        let recovered = f.open(true);
        assert_eq!(
            recovered.recovered_bytes(),
            (cut - boundary) as u64,
            "cut {cut}"
        );
        assert_eq!(fs::read(f.ledger()).unwrap(), &full[..boundary]);
        assert_eq!(recovered.reader().chunk(0, 0).unwrap(), trials(0));
        assert_eq!(recovered.reader().chunk(1, 0).unwrap(), trials(1));
        assert_eq!(recovered.reader().collect_ordered().len(), 2 * CHUNK_TRIALS);
    }
    let mut recovered = f.open(true);
    recovered.append(0, 1, &trials(2)).unwrap();
    recovered.close().unwrap();
    assert_eq!(fs::read(f.ledger()).unwrap(), full);
    let complete = f.open(true);
    assert_eq!(complete.recovered_bytes(), 0);
    assert_eq!(complete.reader().chunk(0, 1).unwrap(), trials(2));
}

#[test]
fn c2_only_an_entirely_zero_suffix_is_recovered_as_padding() {
    let f = Fixture::new();
    let mut c = f.open(false);
    let start = f.len();
    c.append(0, 0, &trials(0)).unwrap();
    c.close().unwrap();
    let original = fs::read(f.ledger()).unwrap();
    for len in [4, 4096, 32769] {
        let mut bytes = original.clone();
        bytes.resize(original.len() + len, 0);
        fs::write(f.ledger(), &bytes).unwrap();
        let recovered = f.open(true);
        assert_eq!(recovered.recovered_bytes(), len as u64);
        assert_eq!(recovered.reader().chunk(0, 0).unwrap(), trials(0));
        assert_eq!(fs::read(f.ledger()).unwrap(), original);
        recovered.close().unwrap();

        *bytes.last_mut().unwrap() = 1;
        f.expect_corruption(&bytes);
        *bytes.last_mut().unwrap() = 0;
        bytes[start + 51] ^= 1;
        f.expect_corruption(&bytes);
    }
    let mut gap = original[..start].to_vec();
    gap.extend([0; 4096]);
    gap.extend_from_slice(&original[start..]);
    f.expect_corruption(&gap);
}

#[test]
fn c2_corruption_of_header_framing_payload_or_checksum_never_discards_history() {
    let f = Fixture::new();
    let mut c = f.open(false);
    let start = f.len();
    c.append(0, 0, &trials(0)).unwrap();
    let boundary = f.len();
    c.append(1, 0, &trials(1)).unwrap();
    c.close().unwrap();
    let original = fs::read(f.ledger()).unwrap();
    for pos in [
        0,
        4,
        start + 46,
        start + 51,
        boundary - 1,
        original.len() - 1,
    ] {
        let mut bytes = original.clone();
        bytes[pos] ^= 1;
        f.expect_corruption(&bytes);
    }
    // Includes plausible lengths extending beyond EOF.
    for bit in 0..32 {
        let mut bytes = original.clone();
        bytes[start + bit / 8] ^= 1 << (bit % 8);
        f.expect_corruption(&bytes);
    }
    // Even an otherwise valid checksum cannot legitimize impossible framing.
    let mut bytes = original;
    bytes[start + 44..start + 46].copy_from_slice(&17u16.to_le_bytes());
    let digest = sha256_bytes(&bytes[start..boundary - 32]);
    bytes[boundary - 32..boundary].copy_from_slice(&digest);
    f.expect_corruption(&bytes);
}

#[test]
fn c2_incomplete_middle_record_cannot_hide_a_later_valid_chunk() {
    let f = Fixture::new();
    let mut c = f.open(false);
    c.append(0, 0, &trials(0)).unwrap();
    let start = f.len();
    let mut values = trials(1);
    values[0].status = TrialStatus::SolverFailed {
        code: 3,
        message: "x".repeat(4096),
    };
    c.append(0, 1, &values).unwrap();
    let next = f.len();
    c.append(0, 2, &trials(2)).unwrap();
    c.close().unwrap();
    let mut bytes = fs::read(f.ledger()).unwrap();
    // Break the message mid-write, but retain the following valid frame.
    bytes.drain(start + 100..next);
    f.expect_corruption(&bytes);
}

#[test]
fn duplicate_must_match_each_metric_bit_and_status_or_stop_writer() {
    for index in [0, 1, 4] {
        let f = Fixture::new();
        let mut c = f.open(false);
        let mut values = trials(0);
        c.append(0, 9, &values).unwrap();
        c.append(0, 9, &values).unwrap();
        assert_eq!(c.reader().collect_ordered().len(), CHUNK_TRIALS);
        let original = fs::read(f.ledger()).unwrap();
        if index == 4 {
            values[index].status = TrialStatus::SolverFailed {
                code: -42,
                message: "different".into(),
            };
        } else {
            values[index].metric_bits[index] ^= 1;
        }
        assert!(matches!(
            c.append(0, 9, &values),
            Err(CampaignError::Nondeterminism {
                point_index: 0,
                chunk_id: 9
            })
        ));
        assert!(matches!(
            c.append(0, 10, &values),
            Err(CampaignError::WriterStopped)
        ));
        drop(c);
        assert_eq!(fs::read(f.ledger()).unwrap(), original);
    }
}

#[test]
fn replay_validates_duplicates_even_for_stale_points() {
    let mut f = Fixture::new();
    let mut c = f.open(false);
    let start = f.len();
    c.append(0, 0, &trials(0)).unwrap();
    c.close().unwrap();
    let mut record = fs::read(f.ledger()).unwrap().split_off(start);
    let mut file = OpenOptions::new().append(true).open(f.ledger()).unwrap();
    file.write_all(&record).unwrap();
    assert_eq!(f.open(true).reader().collect_ordered().len(), CHUNK_TRIALS);
    record[46 + 3] ^= 1;
    let end = record.len() - 32;
    let digest = sha256_bytes(&record[..end]);
    record[end..].copy_from_slice(&digest);
    file.write_all(&record).unwrap();
    drop(file);
    for _ in 0..2 {
        assert!(matches!(
            Campaign::open(&f.dir, &f.fp, &f.points, true),
            Err(CampaignError::Nondeterminism {
                point_index: 0,
                chunk_id: 0
            })
        ));
        f.points[0] = f.points[1].clone();
    }
}

#[test]
fn c3_each_campaign_field_refuses_resume_by_name() {
    let f = Fixture::new();
    f.open(false).close().unwrap();
    macro_rules! change {
        ($field:ident, $value:expr) => {
            change!($field, $value, stringify!($field))
        };
        ($field:ident, $value:expr, $expected:expr) => {{
            let mut fp = f.fp.clone();
            fp.$field = $value;
            assert_ne!(fp.digest(), f.fp.digest());
            match Campaign::open(&f.dir, &fp, &f.points, true) {
                Err(CampaignError::FingerprintChanged(name)) => {
                    assert_eq!(name, $expected)
                }
                _ => panic!("missing diagnostic for {}", stringify!($field)),
            }
        }};
    }
    change!(binary_identity, "new build".into());
    change!(analysis_kind, "dc".into());
    change!(solver_flags, BTreeMap::new(), "solver_flags.method");
    change!(settings, BTreeMap::new(), "settings.setting");
    change!(base_seed, 0);
    change!(variation_mode, "local".into());
    change!(metric_names, vec!["phase".into(), "gain".into()]);
    change!(start_mode, StartMode::Anchor);
    f.open(true).close().unwrap();
}

#[test]
fn c3_resume_reports_all_changed_fields_keys_and_point_counts() {
    let mut f = Fixture::new();
    f.fp.settings.insert("removed".into(), "old".into());
    f.fp.settings.insert("unchanged".into(), "same".into());
    f.open(false).close().unwrap();
    f.fp.settings.remove("removed");
    f.fp.settings.insert("setting".into(), "new".into());
    f.fp.settings.insert("added".into(), "new".into());
    f.fp.solver_flags.clear();
    f.fp.base_seed = 1;
    f.fp.analysis_kind = "dc".into();
    let error = Campaign::open(&f.dir, &f.fp, &f.points[..1], true)
        .err()
        .unwrap()
        .to_string();
    for field in [
        "analysis_kind",
        "solver_flags.method",
        "settings.removed",
        "settings.setting",
        "settings.added",
        "base_seed",
        "point count (stored 2, requested 1)",
    ] {
        assert!(error.contains(field), "{field} missing from {error}");
    }
    assert!(!error.contains("unchanged"));
}

#[test]
fn c3_same_size_restored_mtime_edit_invalidates_only_one_point() {
    let mut f = Fixture::new();
    let mut c = f.open(false);
    c.append(0, 0, &trials(0)).unwrap();
    c.append(1, 0, &trials(1)).unwrap();
    c.verify_inputs_unchanged().unwrap();
    let input = f.dir.parent().unwrap().join("tt");
    let time = fs::metadata(&input).unwrap().modified().unwrap();
    fs::write(&input, "ff").unwrap();
    File::options()
        .write(true)
        .open(&input)
        .unwrap()
        .set_modified(time)
        .unwrap();
    assert!(
        matches!(c.verify_inputs_unchanged(), Err(CampaignError::InputChanged(path)) if path == input)
    );
    c.close().unwrap();
    f.points[0] = point(&input, "tt");
    let mut c = f.open(true);
    assert_eq!(c.invalidated_points(), &[0]);
    assert!(c.reader().chunk(0, 0).is_none());
    assert_eq!(c.reader().collect_ordered().len(), CHUNK_TRIALS);
    assert_eq!(c.reader().chunk(1, 0).unwrap(), trials(1));
    c.append(0, 0, &trials(2)).unwrap();
    c.close().unwrap();
    let c = f.open(true);
    assert!(c.invalidated_points().is_empty());
    assert_eq!(c.reader().chunk(0, 0).unwrap(), trials(2));
    assert_eq!(c.reader().collect_ordered().len(), CHUNK_TRIALS * 2);
    c.verify_inputs_unchanged().unwrap();
}

#[test]
fn c3_point_identity_covers_all_decks_osdi_corner_temperature_bits_and_sorted_sets() {
    let f = Fixture::new();
    let root = f.dir.parent().unwrap();
    let inputs = [root.join("tt"), root.join("ss")];
    let libraries = [root.join("example.osdi")];
    fs::write(&libraries[0], b"model").unwrap();
    let make = |corner: &str, temp: f64, sets: &[(&str, &str)]| {
        let overrides = sets
            .iter()
            .map(|(k, v)| (k.to_string(), v.to_string()))
            .collect();
        PointFingerprint::compute(&inputs, &libraries, corner, temp, &overrides).unwrap()
    };
    let sets = [("w", "1"), ("l", "2")];
    let old = make("tt", 0.0, &sets);
    let digest = old.digest();
    assert_eq!(digest, make("tt", 0.0, &[sets[1], sets[0]]).digest());
    assert_ne!(digest, make("tt", -0.0, &sets).digest());
    assert_ne!(digest, make("ff", 0.0, &sets).digest());
    assert_ne!(digest, make("tt", 0.0, &[("w", "1"), ("l", "3")]).digest());
    for path in inputs.iter().chain(&libraries) {
        let bytes = fs::read(path).unwrap();
        fs::write(path, "changed").unwrap();
        assert_ne!(digest, make("tt", 0.0, &sets).digest());
        assert!(
            matches!(old.verify_inputs_unchanged(), Err(CampaignError::InputChanged(p)) if &p == path)
        );
        fs::write(path, bytes).unwrap();
        old.verify_inputs_unchanged().unwrap();
    }
}

#[test]
fn c3_threads_spec_outputs_and_run_extension_reuse_completed_chunks() {
    let f = Fixture::new();
    // Model a runner scheduling whole chunks and applying limits at report time.
    let run = |resume, threads: usize, runs: usize, limit: f64, output: &str| {
        let mut c = f.open(resume);
        assert!(c.invalidated_points().is_empty());
        let mut solved = 0;
        for worker in 0..threads {
            for id in (worker..runs.div_ceil(CHUNK_TRIALS)).step_by(threads) {
                if c.reader().chunk(0, id as u32).is_none() {
                    c.append(0, id as u32, &trials(id as u64)).unwrap();
                    solved += 1;
                }
            }
        }
        let passing = c
            .reader()
            .collect_ordered()
            .iter()
            .take(runs)
            .filter_map(|t| t.trial.metric_bits.first())
            .filter(|bits| f64::from_bits(**bits) <= limit)
            .count();
        fs::write(f.dir.join(output), passing.to_string()).unwrap();
        c.close().unwrap();
        solved
    };
    assert_eq!(CHUNK_TRIALS, 16);
    assert_eq!(run(false, 1, 1000, 0.0, "a"), 63);
    let initial = fs::read(f.ledger()).unwrap();
    let manifest = fs::read_to_string(f.dir.join("campaign.json")).unwrap();
    assert!(manifest.contains(r#""schema_version":1,"chunk_trials":16"#));
    for p in &f.points {
        assert!(manifest.contains(&hex(&p.digest())));
    }
    assert_eq!(run(true, 7, 1000, 2.0, "b"), 0);
    assert_ne!(
        fs::read(f.dir.join("a")).unwrap(),
        fs::read(f.dir.join("b")).unwrap()
    );
    assert_eq!(fs::read(f.ledger()).unwrap(), initial);
    assert_eq!(run(true, 4, 5000, 2.0, "c"), 313 - 63);
    assert!(fs::read(f.ledger()).unwrap().starts_with(&initial));
    assert_eq!(
        fs::read_to_string(f.dir.join("campaign.json")).unwrap(),
        manifest
    );
}

#[test]
fn four_completion_orders_reduce_in_identical_point_and_trial_order() {
    let orders = [
        [5, 0, 3, 1, 4, 2],
        [4, 1, 5, 2, 0, 3],
        [3, 2, 1, 0, 5, 4],
        [2, 0, 4, 3, 5, 1],
    ];
    let mut baseline = None;
    for order in orders {
        let f = Fixture::new();
        let mut c = f.open(false);
        for n in order {
            c.append(n / 3, n % 3, &trials(n as u64 * 16)).unwrap();
        }
        c.close().unwrap();
        let c = f.open(true);
        let ordered = c.reader().collect_ordered();
        assert_eq!(ordered.len(), 6 * CHUNK_TRIALS);
        let mut bits = vec![];
        for (i, t) in ordered.iter().enumerate() {
            assert_eq!(t.point_index as usize, i / 48);
            assert_eq!(t.trial_index as usize, i % 48);
            assert_eq!(t.trial, &trials((i / 16 * 16) as u64)[i % 16]);
            for word in &t.trial.metric_bits {
                bits.extend(word.to_le_bytes());
            }
        }
        assert_eq!(&bits, baseline.get_or_insert_with(|| bits.clone()));
    }
}

#[test]
fn sparse_spot_check_is_stable_and_recomputation_checks_bits() {
    let f = Fixture::new();
    let mut c = f.open(false);
    for id in [42, 17, 91] {
        c.append(1, id, &trials(id.into())).unwrap();
    }
    c.close().unwrap();
    let mut c = f.open(true);
    assert_eq!(select_spot_check_chunk(c.reader().point_chunks(0)), None);
    let id = select_spot_check_chunk(c.reader().point_chunks(1)).unwrap();
    assert_eq!(select_spot_check_chunk([91, 42, 17]), Some(id));
    c.append(1, id, &trials(id.into())).unwrap();
    assert!(matches!(
        c.append(1, id, &trials(0)),
        Err(CampaignError::Nondeterminism { .. })
    ));
}

#[test]
fn existing_directory_requires_resume_and_lock_excludes_writers_until_drop() {
    const CHILD_DIR: &str = "CAMPAIGN_LOCK_TEST_CHILD_DIR";
    if let Some(dir) = std::env::var_os(CHILD_DIR) {
        let dir = PathBuf::from(dir);
        let (fp, points) = Fixture::inputs(dir.parent().unwrap());
        let mut holder = Campaign::open(&dir, &fp, &points, true).unwrap();
        holder.append(0, 0, &trials(0)).unwrap();
        holder.flush().unwrap();
        println!("lock acquired");
        // The parent kills us, or closes stdin on test failure.
        io::stdin().read_line(&mut String::new()).unwrap();
        return;
    }

    let f = Fixture::new();
    let c = f.open(false);
    let lock = f.dir.join(".campaign.lock");
    assert!(matches!(
        Campaign::open(&f.dir, &f.fp, &f.points, false),
        Err(CampaignError::AlreadyExists(_))
    ));
    assert!(matches!(
        Campaign::open(&f.dir, &f.fp, &f.points, true),
        Err(CampaignError::Locked(_))
    ));
    assert!(lock.exists());
    drop(c);
    let metadata = fs::read_to_string(&lock).unwrap();
    assert!(metadata.contains(&format!("pid={}", std::process::id())));
    assert!(metadata.contains("host="));
    let mut child = Command::new(std::env::current_exe().unwrap())
        .args([
            "--exact",
            "v019_campaign_ledger::existing_directory_requires_resume_and_lock_excludes_writers_until_drop",
            "--nocapture",
        ])
        .env(CHILD_DIR, &f.dir)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let stdout = BufReader::new(child.stdout.take().unwrap());
    assert!(stdout
        .lines()
        .any(|line| line.unwrap().ends_with("lock acquired")));
    let contention = Campaign::open(&f.dir, &f.fp, &f.points, true);
    child.kill().unwrap();
    let status = child.wait().unwrap();
    #[cfg(unix)]
    assert_eq!(
        std::os::unix::process::ExitStatusExt::signal(&status),
        Some(9)
    );
    assert!(!status.success());
    assert!(matches!(contention, Err(CampaignError::Locked(_))));
    assert!(lock.exists());
    let resumed = f.open(true);
    assert_eq!(resumed.reader().chunk(0, 0).unwrap(), trials(0));
    resumed.close().unwrap();
    assert!(lock.exists());
}

#[test]
fn interrupted_creation_can_restart_only_in_a_lock_only_directory() {
    let f = Fixture::new();
    fs::create_dir(&f.dir).unwrap();
    fs::write(f.dir.join(".campaign.lock"), "pid=0 host=old").unwrap();
    let error = Campaign::open(&f.dir, &f.fp, &f.points, true)
        .err()
        .unwrap()
        .to_string();
    assert!(error.contains("campaign.json") && error.contains("without --resume"));
    f.open(false).close().unwrap();
    fs::remove_file(f.dir.join("campaign.json")).unwrap();
    let original = fs::read(f.ledger()).unwrap();
    assert!(matches!(
        Campaign::open(&f.dir, &f.fp, &f.points, false),
        Err(CampaignError::AlreadyExists(_))
    ));
    assert!(matches!(
        Campaign::open(&f.dir, &f.fp, &f.points, true),
        Err(CampaignError::Manifest(_))
    ));
    assert_eq!(fs::read(f.ledger()).unwrap(), original);
}

#[test]
fn invalid_trial_submissions_and_input_io_failures_leave_no_result() {
    let f = Fixture::new();
    let mut c = f.open(false);
    let header = f.len();
    let mut invalid = trials(0);
    invalid[3].metric_bits.clear();
    for values in [
        invalid,
        vec![],
        trials(1)[..CHUNK_TRIALS - 1].to_vec(),
        vec![trials(1)[0].clone(); CHUNK_TRIALS + 1],
    ] {
        assert!(matches!(
            c.append(0, 0, &values),
            Err(CampaignError::InvalidChunk(_))
        ));
    }
    fs::remove_file(f.dir.parent().unwrap().join("tt")).unwrap();
    assert!(matches!(
        c.verify_inputs_unchanged(),
        Err(CampaignError::Io(_))
    ));
    assert!(c.reader().collect_ordered().is_empty());
    assert_eq!(f.len(), header);
}
