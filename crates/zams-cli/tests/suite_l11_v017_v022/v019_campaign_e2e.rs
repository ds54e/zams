//! Ship gates exercise the installed CLI protocol and the raw v1 ledger.
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;
#[cfg(target_os = "linux")]
#[path = "../support/write_lease.rs"]
mod write_lease;

use std::{fs, path::PathBuf, process::Command};
use zams_cli::{campaign::CHUNK_TRIALS, pdk_install::sha256_bytes};

const ZAMS: &str = env!("CARGO_BIN_EXE_zams");
const DECK: &str = "divider
.param vdd=1.8
V1 in 0 DC {vdd} AC 1
Rtop in out {agauss(rtop,20,1)}
Rbot out 0 {agauss(1000,10,1)}
C1 out 0 1n
.ac lin 1 1k 1k
.tran 1n 5n
.end
";

struct Fixture(PathBuf);
impl Drop for Fixture {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}
impl Fixture {
    fn new() -> Self {
        let dir = test_dir::create("campaign-e2e");
        fs::write(dir.join("deck.sp"), DECK).unwrap();
        fs::write(dir.join("tt.sp"), ".param rtop=1000\n").unwrap();
        fs::write(dir.join("ss.sp"), ".param rtop=1100\n").unwrap();
        Self(dir)
    }
    fn command(&self, dir: &str, runs: usize, threads: usize) -> Command {
        let mut cmd = Command::new(ZAMS);
        cmd.current_dir(&self.0).args([
            "study",
            "mc",
            "--campaign",
            dir,
            "--netlist",
            "deck.sp",
            "--runs",
            &runs.to_string(),
            "--seed",
            "7",
            "--threads",
            &threads.to_string(),
        ]);
        cmd
    }
    fn grid(&self, dir: &str, runs: usize, threads: usize) -> Command {
        let mut cmd = self.command(dir, runs, threads);
        cmd.args([
            "--corner",
            "TT=tt.sp",
            "--corner",
            "SS=ss.sp",
            "--temp",
            "-40,125",
            "--set",
            "vdd=1.62,1.8",
            "--analysis",
            "dc",
            "--probe",
            "v(out)",
            "--variation",
            "mismatch",
            "--rank-top-k",
            "1",
        ]);
        cmd
    }
    fn read(&self, dir: &str, file: &str) -> Vec<u8> {
        fs::read(self.0.join(dir).join(file)).unwrap()
    }
    fn json(&self, dir: &str) -> json::Json {
        json::parse(std::str::from_utf8(&self.read(dir, "report.json")).unwrap())
    }
    fn compare(&self, a: &str, b: &str) {
        for file in ["report.json", "report.csv"] {
            assert!(
                self.read(a, file) == self.read(b, file),
                "{a} vs {b}: {file}"
            );
        }
    }
    fn wait_for_chunks(&self, dir: &str, child: &mut std::process::Child) {
        use std::{
            thread,
            time::{Duration, Instant},
        };
        let path = self.0.join(dir).join("trials.zlg");
        let deadline = Instant::now() + Duration::from_secs(60);
        while fs::metadata(&path).map_or(0, |m| m.len()) < 1024 {
            assert!(
                child.try_wait().unwrap().is_none(),
                "campaign exited before ledger progress"
            );
            assert!(Instant::now() < deadline, "no ledger progress");
            thread::sleep(Duration::from_millis(1));
        }
    }
    fn ledger(&self, dir: &str) -> Vec<u8> {
        self.read(dir, "trials.zlg")
    }
}

fn success(cmd: &mut Command) -> String {
    expect_exit(cmd, 0)
}

// At least one corner of this grid has zero joint yield under SPEC.
fn zero_yield_corner(cmd: &mut Command) -> String {
    expect_exit(cmd, 1)
}

fn expect_exit(cmd: &mut Command, code: i32) -> String {
    let output = cmd.output().unwrap();
    let err = String::from_utf8(output.stderr).unwrap();
    assert_eq!(output.status.code(), Some(code), "{cmd:?}: {err}");
    err
}

const HEADER: usize = 40;
const FRAME: usize = 46;
fn word(buf: &[u8]) -> usize {
    u32::from_le_bytes(buf[..4].try_into().unwrap()) as usize
}

// Compare complete records including point digests, status, raw binary64
// words, and checksums. Only physical append order may differ.
fn sorted(bytes: &[u8]) -> Vec<&[u8]> {
    assert_eq!(&bytes[..4], b"ZLG\0");
    let mut rest = &bytes[HEADER..];
    let mut chunks = Vec::new();
    while !rest.is_empty() {
        let (chunk, tail) = rest.split_at(word(rest));
        let (body, hash) = chunk.split_at(chunk.len() - 32);
        assert_eq!(sha256_bytes(body), hash);
        chunks.push(chunk);
        rest = tail;
    }
    chunks.sort_by_key(|c| (word(&c[36..]), word(&c[40..])));
    chunks
}

const SPEC: [&str; 2] = ["--spec", "v(out) < 850m"];

#[test]
fn c1_byte_identical_at_one_four_and_eight_threads() {
    let f = Fixture::new();
    for workers in [1, 4, 8] {
        let dir = workers.to_string();
        zero_yield_corner(f.grid(&dir, 1024, workers).args(SPEC));
        f.compare("1", &dir);
        let ledger = f.ledger(&dir);
        let chunks = sorted(&ledger);
        assert_eq!(chunks.len(), 8 * 1024 / CHUNK_TRIALS);
        assert!(chunks == sorted(&f.ledger("1")));
    }
    let report = f.json("1");
    assert_eq!(report["overall"]["trials"].number(), 8192.);
    assert_eq!(report["points"].array().len(), 8);
    assert!(report["points"]
        .array()
        .iter()
        .any(|point| point["yield"].number() == 0.));
    assert!(report["overall"]["yield"].number() > 0.);
    let mut coords = std::collections::BTreeSet::new();
    for p in report["points"].array() {
        let metric = &p["metrics"].array()[0];
        assert_eq!(metric["count"].number(), 1024.);
        assert!(metric["sigma"].number() > 0.);
        let rank = &metric["ranking"];
        assert_eq!(rank["status"].string(), "ranked");
        assert_eq!(rank["devices"].array().len(), 1);
        assert_eq!(rank["devices"].array()[0]["device_path"].string(), "rtop");
        coords.insert((
            p["corner"].string(),
            p["temperature"].number().to_bits(),
            p["overrides"]["vdd"].number().to_bits(),
        ));
    }
    assert_eq!(coords.len(), 8);
    assert_eq!(report["worst_point"].number(), 1.);
    let y = report["overall"]["yield"].number();
    assert!(y > 0. && y < 1.);
}

#[cfg(unix)]
#[test]
fn c2_sigkill_during_append_and_resume_with_different_workers() {
    use std::os::unix::process::ExitStatusExt;
    let f = Fixture::new();
    let mut child = f.grid("crash", 1024, 1).args(SPEC).spawn().unwrap();
    f.wait_for_chunks("crash", &mut child);
    child.kill().unwrap();
    assert_eq!(child.wait().unwrap().signal(), Some(9));
    assert!(!f.0.join("crash/report.json").exists());
    let partial = f.ledger("crash");
    zero_yield_corner(f.grid("clean", 1024, 4).args(SPEC));
    assert!(partial.len() < f.ledger("clean").len());
    let log = zero_yield_corner(f.grid("crash", 1024, 8).args(SPEC).arg("--resume"));
    eprintln!("SIGKILL resume {log}");
    assert!(log.contains("reused_chunks=") && !log.contains("reused_chunks=0 "));
    f.compare("clean", "crash");
    assert!(sorted(&f.ledger("crash")) == sorted(&f.ledger("clean")));
}

#[test]
fn c3_extend_rescore_and_invalidate_a_single_corner() {
    let f = Fixture::new();
    zero_yield_corner(f.grid("out", 64, 4).args(SPEC));
    let before = f.ledger("out");
    let log = zero_yield_corner(f.grid("out", 128, 1).args(SPEC).arg("--resume"));
    assert!(
        log.contains("solved_chunks=32 reused_chunks=32 spot_checks=8"),
        "{log}"
    );
    let extended = f.ledger("out");
    assert!(extended.starts_with(&before));
    zero_yield_corner(f.grid("fresh", 128, 8).args(SPEC));
    f.compare("out", "fresh");
    let tighter = ["--spec", "v(out) < 790m"];
    let log = zero_yield_corner(f.grid("out", 128, 8).args(tighter).arg("--resume"));
    assert!(
        log.contains("solved_chunks=0 reused_chunks=64 spot_checks=8"),
        "{log}"
    );
    assert!(extended == f.ledger("out"));
    assert!(
        f.json("out")["overall"]["yield"].number() < f.json("fresh")["overall"]["yield"].number()
    );
    fs::write(f.0.join("ss.sp"), ".param rtop=1200\n").unwrap();
    let log = zero_yield_corner(f.grid("out", 128, 4).args(tighter).arg("--resume"));
    assert!(
        log.contains(
            "solved_chunks=32 reused_chunks=32 spot_checks=4 invalidated_points=[4, 5, 6, 7]"
        ),
        "{log}"
    );
    let edited = f.ledger("out");
    assert!(edited.starts_with(&extended));
    let records = sorted(&edited);
    assert_eq!(records.len(), 96);
    for chunk in &records[32..] {
        assert!(word(&chunk[36..]) >= 4);
    }
    zero_yield_corner(f.grid("edited", 128, 1).args(tighter));
    f.compare("out", "edited");
}

#[cfg(unix)]
fn c3_edit_before_fingerprint(deck: &str, name: &str, original: &str, edited: &str) {
    let f = Fixture::new();
    let target = f.0.join(name);
    let gate = f.0.join("gate.pwl");
    let mut samples = String::from("0 0\n1n 0\n");
    if !cfg!(target_os = "linux") {
        // Allow time to observe the read while the parser hashes a comment.
        samples.push('#');
        samples.push_str(&"x".repeat(4 << 20));
    }
    fs::write(f.0.join("deck.sp"), deck).unwrap();
    fs::write(&target, original).unwrap();
    fs::write(&gate, samples).unwrap();
    let args = ["--analysis", "tran", "--probe", "v(out)"];
    success(f.command("clean", 1, 1).args(args));

    // Both parsers open the second waveform only after consuming the target.
    // Change only the target, atomically, before the point is fingerprinted.
    let edit = f.0.join("edit");
    fs::write(&edit, edited).unwrap();
    let mut command = f.command("out", 1, 1);
    command.args(args);
    #[cfg(target_os = "linux")]
    let out = write_lease::with_lease(&gate, Some((&edit, &target)), || command.output().unwrap());
    #[cfg(not(target_os = "linux"))]
    let out = edit_on_read(command, gate, edit, target);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && err.contains("campaign input changed") && err.contains(name),
        "{out:?}"
    );
    for file in ["trials.zlg", "report.csv", "report.json"] {
        assert!(!f.0.join("out").join(file).exists());
    }
}

// Other Unix systems lack Linux write leases. Rearm the access timestamp
// after the clean run and wait for the first read of the padded waveform.
#[cfg(all(unix, not(target_os = "linux")))]
fn edit_on_read(
    mut command: Command,
    gate: PathBuf,
    edit: PathBuf,
    target: PathBuf,
) -> std::process::Output {
    use std::{
        process::Stdio,
        time::{Duration, Instant, UNIX_EPOCH},
    };

    let gate = fs::File::open(gate).unwrap();
    gate.set_times(fs::FileTimes::new().set_accessed(UNIX_EPOCH))
        .unwrap();
    let mut child = command
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let deadline = Instant::now() + Duration::from_secs(30);
    while gate.metadata().unwrap().accessed().unwrap() == UNIX_EPOCH {
        assert!(
            child.try_wait().unwrap().is_none(),
            "campaign exited before reading gate.pwl"
        );
        if Instant::now() >= deadline {
            child.kill().unwrap();
            child.wait().unwrap();
            panic!("no read of gate.pwl");
        }
        std::thread::sleep(Duration::from_millis(1));
    }
    fs::rename(edit, target).unwrap();
    child.wait_with_output().unwrap()
}

#[cfg(unix)]
#[test]
fn c3_mid_run_spectre_include_edit_before_fingerprint() {
    c3_edit_before_fingerprint(
        r#"simulator lang=spectre
include "drive.scs"
gate (aux 0) vsource type=pwl file="gate.pwl"
load (out 0) resistor r=1k
t tran stop=1n
"#,
        "drive.scs",
        "\u{feff}drive (out 0) vsource dc=1\r\n",
        "\u{feff}drive (out 0) vsource dc=3\r\n",
    );
}

#[cfg(unix)]
#[test]
fn c3_mid_run_pwl_edit_before_fingerprint() {
    for deck in [
        "waveform\nV1 out 0 PWL FILE=drive.pwl\nV2 aux 0 PWL FILE=gate.pwl\nR1 out 0 1k\n.tran 0.1n 1n\n.end\n",
        r#"simulator lang=spectre
drive (out 0) vsource type=pwl file="drive.pwl"
gate (aux 0) vsource type=pwl file="gate.pwl"
load (out 0) resistor r=1k
t tran stop=1n
"#,
    ] {
        c3_edit_before_fingerprint(
            deck,
            "drive.pwl",
            "\u{feff}0 0\r\n1n 1\r\n",
            "\u{feff}0 0\r\n1n 3\r\n",
        );
    }
}

#[test]
fn c4_trial_after_solver_failure_matches_individually_solved_draw() {
    let f = Fixture::new();
    fs::write(
        f.0.join("deck.sp"),
        "quarter
Vdraw draw 0 {agauss(0.5,1,1)}
Rcheck draw draw r='1k*(v(draw)-0.25)'
Rtop draw out 1k
Rbot out 0 2k
.end
",
    )
    .unwrap();
    let args = ["--analysis", "dc", "--probe", "v(out)"];
    expect_exit(f.command("out", 16, 1).args(args), 4);
    expect_exit(f.command("out", 16, 4).args(args).arg("--resume"), 4);
    // The standalone MC engine assigns one independent range per draw.
    let isolated = Command::new(ZAMS)
        .current_dir(&f.0)
        .args([
            "mc",
            "--netlist",
            "deck.sp",
            "--runs",
            "16",
            "--seed",
            "7",
            "--threads",
            "16",
        ])
        .args(["--analysis", "dc", "--probe", "v(draw),v(out)"])
        .output()
        .unwrap();
    assert!(!isolated.status.success());
    let ledger = f.ledger("out");
    let mut row = &ledger[HEADER + FRAME..];
    let (mut failed, mut recovered) = (0, 0);
    let mut last_failed = false;
    for line in std::str::from_utf8(&isolated.stdout)
        .unwrap()
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = line.split(',').collect();
        if fields[1] == "failed" {
            assert_eq!(row[0], 1);
            let len = u16::from_le_bytes(row[5..7].try_into().unwrap()) as usize;
            row = &row[7 + len + 2..];
            failed += 1;
            last_failed = true;
        } else {
            assert_eq!(fields[1], "ok");
            assert_eq!(&row[..3], &[0, 1, 0]);
            let bits = fields[3].parse::<f64>().unwrap().to_le_bytes();
            assert_eq!(&row[3..11], &bits);
            // Replay just this draw as a cold DC solve in its own process.
            let source = fs::read_to_string(f.0.join("deck.sp")).unwrap();
            fs::write(
                f.0.join("alone.sp"),
                source.replace("{agauss(0.5,1,1)}", fields[2]),
            )
            .unwrap();
            let one = Command::new(ZAMS)
                .current_dir(&f.0)
                .args([
                    "dc",
                    "--netlist",
                    "alone.sp",
                    "--threads",
                    "1",
                    "--probe",
                    "v(out)",
                ])
                .output()
                .unwrap();
            assert!(one.status.success(), "{one:?}");
            let value = std::str::from_utf8(&one.stdout)
                .unwrap()
                .lines()
                .nth(1)
                .unwrap();
            assert_eq!(value.parse::<f64>().unwrap().to_le_bytes(), bits);
            row = &row[11..];
            recovered += usize::from(last_failed);
            last_failed = false;
        }
    }
    assert_eq!(row.len(), 32);
    assert_eq!((failed, recovered), (9, 3));
    assert_eq!(
        f.json("out")["overall"]["solver_failures"].number(),
        f64::from(failed)
    );
}

#[test]
fn spot_check_detects_one_ulp_even_with_a_valid_checksum() {
    let f = Fixture::new();
    zero_yield_corner(f.grid("out", 32, 1).args(SPEC));
    let mut ledger = f.ledger("out");
    let record = &mut ledger[HEADER..];
    record[FRAME + 3] ^= 1;
    let end = word(record) - 32;
    let digest = sha256_bytes(&record[..end]);
    record[end..end + 32].copy_from_slice(&digest);
    fs::write(f.0.join("out/trials.zlg"), ledger).unwrap();
    for (resume, reason) in [
        (false, "already exists"),
        (true, "nondeterminism at point 0, chunk 0"),
    ] {
        let mut cmd = f.grid("out", 32, 4);
        if resume {
            cmd.arg("--resume");
        }
        let out = cmd.output().unwrap();
        assert!(!out.status.success());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(reason),
            "{out:?}"
        );
    }
}

#[test]
fn ac_and_transient_clip_padded_trials_and_rank_only_supported_scalars() {
    let f = Fixture::new();
    fs::write(
        f.0.join("deck.sp"),
        DECK.replace(".tran", ".meas tran final find v(out) at=5n\n.tran"),
    )
    .unwrap();
    for (analysis, readout, status) in [
        ("ac", ["--probe", "v(out)"], "ranked"),
        ("tran", ["--spec", "final > 800m"], "unranked"),
    ] {
        let run = |n| {
            let mut cmd = f.command(analysis, n, 4);
            cmd.args([
                "--corner",
                "TT=tt.sp",
                "--analysis",
                analysis,
                "--rank-top-k",
                "2",
            ])
            .args(readout);
            cmd
        };
        success(&mut run(17));
        let ledger = f.ledger(analysis);
        assert_eq!(sorted(&ledger).len(), 2);
        let report = f.json(analysis);
        let metric = &report["points"].array()[0]["metrics"].array()[0];
        assert_eq!(metric["ranking"]["status"].string(), status);
        assert_eq!(metric["count"].number(), 17.);
        let log = success(run(31).arg("--resume"));
        assert!(log.contains("solved_chunks=0 reused_chunks=2 spot_checks=1"));
        assert!(ledger == f.ledger(analysis));
        assert_eq!(f.json(analysis)["overall"]["trials"].number(), 31.);
        success(run(5).arg("--resume"));
        assert_eq!(f.json(analysis)["overall"]["trials"].number(), 5.);
    }
}

#[test]
fn spectre_process_and_mismatch_keep_distinct_draw_families() {
    let f = Fixture::new();
    fs::write(
        f.0.join("deck.sp"),
        "simulator lang=spectre
parameters x=1
statistics {
 process { vary x dist=gauss std=.1 }
 mismatch { vary r dist=gauss std=1 }
}
subckt cell (p n) r=0 gain=1
load (p n) resistor r=1000+gain*r
ends
drive (in 0) vsource dc=x
top (in out) cell gain=10
bot (out 0) cell gain=20
",
    )
    .unwrap();
    for mode in ["process", "all", "mismatch"] {
        success(f.command(mode, 128, 4).args([
            "--analysis",
            "dc",
            "--probe",
            "v(out)",
            "--variation",
            mode,
            "--rank-top-k",
            "2",
        ]));
        let report = f.json(mode);
        let metric = &report["points"].array()[0]["metrics"].array()[0];
        let sigma = metric["sigma"].number();
        let rank = metric["ranking"]["status"].string();
        if mode == "mismatch" {
            assert!(sigma > 0. && sigma < 0.01);
            assert_eq!(rank, "ranked");
        } else {
            assert!(sigma > 0.04);
            assert_eq!(rank, "unranked");
        }
    }
    assert!(f.ledger("all")[HEADER..] != f.ledger("process")[HEADER..]);
}

#[test]
fn changed_input_blocks_publication_and_missing_file_never_becomes_a_trial() {
    use std::process::Stdio;
    let f = Fixture::new();
    let mut child = f
        .grid("out", 1024, 1)
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    f.wait_for_chunks("out", &mut child);
    fs::write(f.0.join("ss.sp"), ".param rtop=1120\n").unwrap();
    let out = child.wait_with_output().unwrap();
    assert!(!out.status.success());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("campaign input changed"),
        "{out:?}"
    );
    for file in ["report.csv", "report.json"] {
        assert!(!f.0.join("out").join(file).exists());
    }
    let ledger = f.ledger("out");
    fs::remove_file(f.0.join("ss.sp")).unwrap();
    assert!(!f
        .grid("out", 1024, 4)
        .arg("--resume")
        .output()
        .unwrap()
        .status
        .success());
    assert!(ledger == f.ledger("out"));
}

#[test]
fn ranking_uses_empirical_sigma_and_requested_sample_count_on_resume() {
    let f = Fixture::new();
    fs::write(
        f.0.join("deck.sp"),
        "quadratic draw\nV1 out 0 {agauss(0,1,1)^2}\nR1 out 0 1k\n.end",
    )
    .unwrap();
    let mut cmd = f.command("out", 127, 4);
    cmd.args(["--analysis", "dc", "--probe", "v(out)"]);
    success(&mut cmd);
    let log = success(cmd.args(["--resume", "--rank-top-k", "5"]));
    assert!(log.contains("solved_chunks=0 reused_chunks=8 spot_checks=1"));
    let report = f.json("out");
    let metric = &report["points"].array()[0]["metrics"].array()[0];
    let rank = &metric["ranking"];
    assert_eq!(rank["status"].string(), "nonlinear");
    assert_eq!(rank["campaign_sigma"].number(), metric["sigma"].number());
    assert_eq!(rank["adjoint_sigma"].number(), 0.);
    assert_eq!(rank["threshold"].number(), 3. / 254_f64.sqrt() + 0.10);
}

#[test]
fn mid_run_input_edits_leave_only_clean_chunks() {
    use std::process::Stdio;
    let f = Fixture::new();
    fs::write(
        f.0.join("deck.sp"),
        r#"network
V1 in 0 1 AC 1
Rtop in out {agauss(100,5,1)}
.include "load.inc"
.ac lin 1 1k 1k
.end
"#,
    )
    .unwrap();
    let include = ".if (1)\n.lib \"model.lib\" tt\n.endif\n";
    let library = ".lib tt\nY1 out 0 nport file=\"load.s1p\" m=1\n.endl tt\n";
    let network = "# Hz S RI\n0 .25 0\n";
    fs::write(f.0.join("load.inc"), include).unwrap();
    fs::write(f.0.join("model.lib"), library).unwrap();
    fs::write(f.0.join("load.s1p"), network).unwrap();
    let args = ["--analysis", "ac", "--probe", "v(out)"];
    for (name, original, edited) in [
        ("load.s1p", network, network.replace(".25", ".75")),
        ("model.lib", library, library.replace("m=1", "m=2")),
        ("load.inc", include, format!("{include}Rextra out 0 1k\n")),
    ] {
        let dir = format!("{name}-run");
        let mut child = f
            .command(&dir, 8192, 1)
            .args(args)
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        f.wait_for_chunks(&dir, &mut child);
        let path = f.0.join(name);
        fs::write(f.0.join("edit"), edited).unwrap();
        fs::rename(f.0.join("edit"), &path).unwrap();
        let at_edit = f.ledger(&dir).len();
        let out = child.wait_with_output().unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && err.contains("campaign input changed") && err.contains(name),
            "{out:?}"
        );
        assert!(!f.0.join(&dir).join("report.json").exists());

        // Only a write already past its input check could still be in flight.
        let ledger = f.ledger(&dir);
        let chunks = sorted(&ledger);
        assert!(ledger.len() <= at_edit + chunks[0].len());
        assert!(chunks.len() < 8192 / CHUNK_TRIALS);
        fs::write(&path, original).unwrap();
        let clean = format!("{name}-clean");
        success(f.command(&clean, chunks.len() * CHUNK_TRIALS, 1).args(args));
        assert!(
            ledger == f.ledger(&clean),
            "dirty chunk after editing {name}"
        );
    }
}

#[test]
fn resume_identifies_each_changed_solver_override() {
    let f = Fixture::new();
    let overrides = [
        ("ZAMS_FAST_SOLVE", "0", "1"),
        ("ZAMS_OSDI_BATCH", "0", "1"),
        ("ZAMS_PROBE_RADIUS", "5e-5", "7.5e-5"),
        ("ZAMS_PROBE_THETA", "0.1", "0.2"),
        ("ZAMS_MX_RADIUS_UV", "50", "75"),
        ("ZAMS_MX_MAX_STEP", "5", "6"),
        ("ZAMS_MX_GEAR_LTE", "strict", "spice"),
        ("ZAMS_AX_HISTORY_FREE", "1", "0"),
        ("ZAMS_AX_FROZEN_GATE", "1", "0"),
        ("ZAMS_TRAL_LOCAL_WAKE", "0", "1"),
        ("ZAMS_OSDI_BYPASS", "0", "1"),
        ("ZAMS_EXPERIMENTAL_ANCHOR", "0", "1"),
    ];
    let mut cmd = f.command("out", 16, 1);
    cmd.args([
        "--corner",
        "TT=tt.sp",
        "--analysis",
        "dc",
        "--probe",
        "v(out)",
    ]);
    success(&mut cmd);
    let ledger = f.ledger("out");
    cmd.arg("--resume");
    for (key, initial, changed) in overrides {
        for value in [initial, changed] {
            let out = cmd.env(key, value).output().unwrap();
            let err = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(2), "{err}");
            assert!(
                err.contains(key) && err.lines().count() == 1 && out.stdout.is_empty(),
                "{out:?}"
            );
        }
        cmd.env_remove(key);
    }
    assert!(success(&mut cmd).contains("reused_chunks=1"));
    assert_eq!(f.ledger("out"), ledger);
    let invalid = cmd.env("ZAMS_FAST_SOLVE", "2").output().unwrap();
    assert_eq!(invalid.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("ZAMS_FAST_SOLVE"));
}

#[test]
fn draw_dependent_topology_preserves_solved_reports_with_unranked_reason() {
    let f = Fixture::new();
    fs::write(
        f.0.join("deck.sp"),
        "draw-dependent topology
.param x=agauss(0,1,1)
V1 in 0 1 AC 1
Rtop in out 1k
Rbot out 0 1k
.if (x > 0)
Rextra out 0 2k
.endif
.ac lin 1 1k 1k
.end
",
    )
    .unwrap();
    for analysis in ["dc", "ac"] {
        success(f.command(analysis, 32, 2).args([
            "--analysis",
            analysis,
            "--probe",
            "v(out)",
            "--rank-top-k",
            "3",
        ]));
        let report = f.json(analysis);
        let metric = &report["points"].array()[0]["metrics"].array()[0];
        assert_eq!(metric["count"].number(), 32.);
        assert!(metric["sigma"].number() > 0.);
        let rank = &metric["ranking"];
        assert_eq!(rank["status"].string(), "unranked");
        let reason = rank["reason"].string();
        assert!(reason.contains("draw changes deck topology"), "{reason}");
        let csv = String::from_utf8(f.read(analysis, "report.csv")).unwrap();
        assert!(csv.contains("unranked") && csv.contains(reason), "{csv}");
    }
}

#[test]
fn fresh_run_recovers_only_a_lock_only_directory() {
    let f = Fixture::new();
    let dir = f.0.join("out");
    fs::create_dir(&dir).unwrap();
    fs::write(dir.join(".campaign.lock"), "pid=1 host=stale\n").unwrap();
    let mut cmd = f.grid("out", 16, 1);
    for file in ["campaign.json", "trials.zlg"] {
        fs::write(dir.join(file), "preserve").unwrap();
        let out = cmd.output().unwrap();
        assert!(
            !out.status.success()
                && String::from_utf8_lossy(&out.stderr).contains("already exists"),
            "{out:?}"
        );
        assert_eq!(f.read("out", file), b"preserve");
        fs::remove_file(dir.join(file)).unwrap();
    }
    success(&mut cmd);
    assert_eq!(sorted(&f.ledger("out")).len(), 8);
    assert_eq!(f.json("out")["overall"]["trials"].number(), 128.);
}

#[test]
fn ranking_io_error_still_aborts_publication() {
    let f = Fixture::new();
    // Only the positive adjoint half-step selects this missing network.
    fs::write(
        f.0.join("deck.sp"),
        r#"ranking I/O
.param x=agauss(0,1,1)
V1 out 0 1
R1 out 0 1k
.if (x > 0 && x < .002)
Y1 out 0 nport file="absent.s1p"
.endif
.end
"#,
    )
    .unwrap();
    let out = f
        .command("out", 16, 1)
        .args(["--analysis", "dc", "--probe", "v(out)", "--rank-top-k", "3"])
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && err.contains("mismatch draw") && err.contains("absent.s1p"),
        "{out:?}"
    );
    assert_eq!(sorted(&f.ledger("out")).len(), 1);
    for file in ["report.csv", "report.json"] {
        assert!(!f.0.join("out").join(file).exists());
    }
}

#[test]
fn transient_resume_binds_the_resolved_solver_policy() {
    let f = Fixture::new();
    let run = |dir: &str, extra: &[&str]| {
        let mut cmd = f.command(dir, 1, 1);
        cmd.args([
            "--corner",
            "TT=tt.sp",
            "--analysis",
            "tran",
            "--probe",
            "v(out)",
        ])
        .args(extra);
        cmd
    };
    let digest = |dir: &str| {
        let doc = json::parse(std::str::from_utf8(&f.read(dir, "campaign.json")).unwrap());
        let hash = doc["campaign"]["settings"]["solver_policy"].string();
        assert_eq!(hash.len(), 64);
        assert!(hash.bytes().all(|b| b.is_ascii_hexdigit()));
        hash.to_owned()
    };
    success(&mut run("out", &[]));
    let before = f.ledger("out");
    success(&mut run("out", &["--preset", "cx", "--resume"]));
    let err = expect_exit(&mut run("out", &["--preset", "ax", "--resume"]), 3);
    assert!(err.contains("settings.solver_policy"), "{err}");
    assert_eq!(before, f.ledger("out"));
    success(&mut run("ax", &["--preset", "ax"]));
    assert_ne!(digest("out"), digest("ax"));
}
