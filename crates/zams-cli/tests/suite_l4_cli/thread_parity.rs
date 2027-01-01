//! Compare binary artifacts and round-trip scalar words across worker counts.
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

struct Case {
    dir: PathBuf,
    threads: &'static str,
}

impl Case {
    fn run(&self, args: &[&str], code: i32) -> Output {
        let mut command = Command::new(env!("CARGO_BIN_EXE_zams"));
        command
            .current_dir(&self.dir)
            .args(args)
            .env("RAYON_NUM_THREADS", self.threads);
        // Conversion is serial. Exercise the worker flag on the producer.
        if args[0] != "wave" {
            command.args(["--threads", self.threads]);
        }
        let output = command.output().unwrap();
        assert_eq!(output.status.code(), Some(code), "{command:?} {output:?}");
        output
    }

    fn put(&self, name: &str, body: &str) {
        fs::write(self.dir.join(name), body).unwrap();
    }

    fn read(&self, name: &str) -> Vec<u8> {
        fs::read(self.dir.join(name)).unwrap()
    }
}

impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

fn parity<T: Eq + std::fmt::Debug>(test: impl Fn(&Case) -> T) {
    let run = |threads| {
        test(&Case {
            dir: super::scratch("parity"),
            threads,
        })
    };
    let serial = run("1");
    assert_eq!(serial, run("4"));
    assert_eq!(serial, run("8"));
}

#[test]
fn issue_2299_raw_round_trips_real_complex_and_axisless_plots() {
    fn plot(raw: &[u8]) -> (Vec<&str>, &[u8]) {
        let marker = b"Binary:\n";
        let end = raw.windows(marker.len()).position(|s| s == marker).unwrap();
        let header = std::str::from_utf8(&raw[..end]).unwrap();
        let fields = header
            .lines()
            .skip_while(|s| !s.starts_with("Plotname:"))
            .map(str::trim_end)
            .collect();
        (fields, &raw[end + marker.len()..])
    }

    parity(|case| {
        let rc = "* RC low-pass\nV1 in 0 DC 1 AC 1\nR1 in out 1k\nC1 out 0 1n\n";
        case.put(
            "rc.sp",
            &format!(
                "{rc}.control
tran 1u 5u
write tran.raw v(out)
write diff.raw v(in)-v(out) v(out)
ac lin 2 1k 2k
write ac.raw v(out)
write ratio.raw v(out)/v(in)
op
write op.raw v(in) v(out)
.endc
.end"
            ),
        );
        case.put(
            "noise.sp",
            &format!("{rc}.noise v(out) V1 dec 1 1k 10k\n.end"),
        );
        case.put(
            "current.sp",
            &format!("{rc}.control\nop\nwrite current.raw i(v1)*2 v(out)\n.endc\n.end"),
        );
        case.run(&["rc.sp"], 0);
        case.run(&["noise", "noise.sp", "--raw-out", "noise.raw"], 0);
        case.run(&["current.sp"], 0);
        let mut plots = Vec::new();
        for name in ["tran", "ac", "noise", "op", "diff", "ratio", "current"] {
            let path = format!("{name}.raw");
            case.run(&["wave", "import", &path, "--out", "a.zwf"], 0);
            let args = ["wave", "export", "a.zwf", "--format", "raw"];
            let raw = case.run(&args, 0).stdout;
            assert_eq!(plot(&raw), plot(&case.read(&path)), "{name}");
            if name == "op" || name == "noise" {
                let probe = if name == "op" {
                    "v(out)"
                } else {
                    "inoise_spectrum"
                };
                let selected = case
                    .run(&[&args[..], &["--probe", probe]].concat(), 0)
                    .stdout;
                let (header, bytes) = plot(&selected);
                assert!(header.last().unwrap().contains(probe));
                let payload = plot(&raw).1;
                if name == "op" {
                    assert_eq!(bytes, &payload[8..]);
                } else {
                    assert_eq!(
                        bytes,
                        [&payload[..8], &payload[16..32], &payload[40..]].concat()
                    );
                }
            }
            plots.push(raw);
        }
        plots
    });
}

#[test]
fn issue_2300_transient_resume_invalidates_circuit_edits_per_point() {
    const DECK: &str = "divider with a random resistor
.param rl=1k rr='agauss(1k,30,3)'
V1 in 0 1
R1 in out {rr}
R2 out 0 {rl}
.tran 10n 1u
.dc V1 0 1 1
.end";
    parity(|case| {
        let run = |dir: &str, extra: &[&str], code| {
            let args = [
                "study",
                "mc",
                "--netlist",
                "d.sp",
                "--analysis",
                "tran",
                "--probe",
                "v(out)",
                "--runs",
                "16",
                "--seed",
                "1",
                "--campaign",
                dir,
            ];
            let out = case.run(&[&args[..], extra].concat(), code);
            String::from_utf8(out.stderr).unwrap()
        };
        let mut ledgers = Vec::new();
        for (dir, deck, flags) in [
            ("edit", DECK.replace("rl=1k", "rl=2k"), &[][..]),
            ("set", DECK.into(), &["--set", "rl=2k"]),
            ("temp", DECK.into(), &["--temp", "50"]),
            ("source", DECK.replace("V1 in 0 1", "V1 in 0 2"), &[]),
        ] {
            case.put("d.sp", DECK);
            run(dir, &[], 0);
            case.put("d.sp", &deck);
            let resume = [&["--resume"][..], flags].concat();
            let log = run(dir, &resume, 0);
            assert!(
                log.contains("solved_chunks=1 reused_chunks=0")
                    && log.contains("invalidated_points=[0]"),
                "{log}"
            );
            let cold = format!("{dir}_cold");
            run(&cold, flags, 0);
            assert_eq!(
                case.read(&format!("{dir}/report.json")),
                case.read(&format!("{cold}/report.json"))
            );
            let log = run(dir, &resume, 0);
            assert!(log.contains("solved_chunks=0 reused_chunks=1"), "{log}");
            ledgers.push(case.read(&format!("{dir}/trials.zlg")));
        }
        let error = run("source", &["--resume", "--preset", "ax"], 3);
        assert!(error.contains("settings.solver_policy"), "{error}");
        ledgers
    });
}
