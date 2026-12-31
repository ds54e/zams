//! Exercise the public study boundary, including the actual stored f64 words.
#[allow(dead_code)]
#[path = "../../../zams-solve/tests/support/json.rs"]
mod json;
#[path = "../support/test_dir.rs"]
mod test_dir;
use json::Json;
use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};
use zams_cli::xwf2::Reader;

struct Case(PathBuf);
impl Drop for Case {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
impl Case {
    fn new() -> Self {
        Self(test_dir::create("m46"))
    }
    fn write(&self, file: &str, data: impl AsRef<[u8]>) {
        fs::write(self.0.join(file), data).unwrap()
    }
    fn bytes(&self, file: &str) -> Vec<u8> {
        fs::read(self.0.join(file)).unwrap()
    }
    fn invoke(&self, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap()
    }
    fn check(&self, args: &[&str], code: i32) -> Output {
        let result = self.invoke(args);
        assert_eq!(
            result.status.code(),
            Some(code),
            "{args:?}: {} {}",
            String::from_utf8_lossy(&result.stderr),
            String::from_utf8_lossy(&result.stdout)
        );
        result
    }
    fn run(&self, manifest: &str, dir: &str, code: i32) -> Json {
        self.write("study.json", manifest);
        let out = self.check(&["study", "run", "study.json", "--out", dir], code);
        json::parse(std::str::from_utf8(&out.stdout).unwrap())
    }
    fn ledgers(&self, dir: &str, name: &str) -> [Vec<u8>; 2] {
        ["campaign.json", "trials.zlg"]
            .map(|file| self.bytes(&format!("{dir}/tests/{name}/{file}")))
    }
}
const DECK: &str = "study
.subckt cell in out
Ra in out {agauss(1000,10,1)}
Rb out 0 {agauss(1000,20,1)}
.ends
Vin in 0 DC 1 AC 1
Xdut in out cell
Vdd vdd 0 1
Rpad pad 0 1k
C1 out 0 1p
.ac lin 2 100 200
.noise V(out) Vin lin 2 100 200
.tran 10p 100p
.end
";

fn manifest(tests: &str, specs: &str, runs: usize) -> String {
    format!(
        r#"{{"schema":"zams.study/1","seed":7,"runs":{runs},"variation":"all","dut":"xdut","corners":[],"temps":[],"sets":{{}},"tests":[{tests}],"specs":[{specs}]}}"#
    )
}
fn records(mut ledger: &[u8]) -> Vec<Vec<u8>> {
    assert_eq!(&ledger[..4], b"ZLG\0");
    ledger = &ledger[40..];
    let mut frames = vec![];
    while !ledger.is_empty() {
        let n = u32::from_le_bytes(ledger[..4].try_into().unwrap()) as usize;
        frames.push(ledger[..n].to_vec());
        ledger = &ledger[n..];
    }
    frames.sort_by_key(|r| r[36..44].to_vec());
    frames
}

#[cfg(unix)]
#[test]
fn linked_deck_uses_the_corner_include() {
    let f = Case::new();
    fs::create_dir(f.0.join("ss")).unwrap();
    f.write(
        "tb.sp",
        "divider\n.include params.inc\nV1 in 0 1\nR1 in out {rx}\nR2 out 0 1k\n.op\n.end",
    );
    f.write("params.inc", ".param rx=1k");
    f.write("ss/params.inc", ".param rx=3k");
    std::os::unix::fs::symlink("../tb.sp", f.0.join("ss/tb.sp")).unwrap();
    let out = f.check(&["op", "--netlist", "ss/tb.sp"], 0);
    let text = String::from_utf8(out.stdout).unwrap();
    assert_eq!(text.lines().nth(1), Some("1,0.25,-0.00025"));
    f.write("ss/params.inc", ".include tb.sp");
    let cycle = f.check(&["op", "--netlist", "ss/tb.sp"], 3);
    assert!(String::from_utf8_lossy(&cycle.stderr).contains("cyclic include"));
}

#[cfg(unix)]
#[test]
fn linked_study_uses_the_corner_deck() {
    let f = Case::new();
    fs::create_dir(f.0.join("ss")).unwrap();
    let deck = "divider\nV1 in 0 1\nXdut in out cell\n.subckt cell in out\nR1 in out 1k\nR2 out 0 3k\n.ends\n.op\n.end";
    f.write("d.sp", deck);
    f.write("ss/d.sp", deck.replace("3k", "1k"));
    f.write(
        "s.json",
        manifest(
            r#"{"name":"t","netlist":"d.sp","analysis":"dc","capture":["v(out)"],"calc":[]}"#,
            r#"{"name":"lo","test":"t","calc":"v(out)","min":0.7,"max":0.8}"#,
            1,
        ),
    );
    std::os::unix::fs::symlink("../s.json", f.0.join("ss/s.json")).unwrap();
    let out = f.check(&["study", "run", "ss/s.json", "--out", "results"], 1);
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(report["overall"]["specs"].array()[0]["mean"].number(), 0.5);
}

#[test]
fn m46_shared_draws_bit_identical_across_seven_analyses() {
    let f = Case::new();
    f.write("a.sp", DECK);
    f.write("stb.sp",DECK.replace(".end\n","Rp p 0 1k\nRn n 0 1k\nE1 a 0 n 0 1\nR1 a b 1k\nC2 b 0 1u\nGforward p 0 b 0 8m\nVprobe p n 0\n.stb Vprobe lin 4 100 400\n.end\n"));
    f.write(
        "a.sv",
        "`timescale 1ps/1ps\nmodule driver(output wire d); assign d=1'b0; endmodule\n",
    );
    f.write("project.f", "-f child.f\n");
    f.write("child.f", "a.sv\n");
    let backend = sampled_driver(&f);
    let names = ["dc", "ac", "stb", "noise", "tran", "pss", "cosim"];
    let tests=names.map(|name|{
        let deck=if name=="stb"{"stb.sp"}else{"a.sp"};
        let probe=match name{"stb"=>"magnitude","noise"=>"output_psd",_=>"v(out)"};
        let analysis=match name{
            "pss"=>r#"{"kind":"pss","period":"100p"}"#.into(),
            "cosim"=>format!(r#"{{"kind":"cosim","top":"driver","filelist":"project.f","connect":"map.json","mode":"sampled"{backend}}}"#),
            _=>format!(r#""{name}""#)
        };
        format!(r#"{{"name":"{name}","analysis":{analysis},"netlist":"{deck}","capture":[{{"kind":"device","probe":"xdut.ra"}},{{"kind":"device","probe":"xdut.rb"}},"{probe}"],"calc":[]}}"#)
    });
    let study = manifest(
        &tests.join(","),
        r#"{"name":"bias","test":"dc","calc":"v(out)","min":0}"#,
        32,
    );
    f.write("study.json", &study);
    let mut reference = None;
    for threads in ["1", "4", "8", "20"] {
        f.check(
            &[
                "study",
                "run",
                "study.json",
                "--out",
                threads,
                "--threads",
                threads,
            ],
            0,
        );
        let mut draws = vec![];
        let all = names.map(|name| {
            let frames = records(&f.ledgers(threads, name)[1]);
            assert_eq!(frames.len(), 2);
            let mut observed = vec![];
            for frame in &frames {
                let mut row = &frame[46..frame.len() - 32];
                for _ in 0..16 {
                    assert_eq!(&row[..3], &[0, 3, 0]);
                    observed.push(row[3..19].to_vec());
                    row = &row[27..];
                }
                assert!(row.is_empty());
            }
            assert_ne!(observed[0], observed[1]);
            if draws.is_empty() {
                draws = observed
            } else {
                assert_eq!(draws, observed, "{name} {threads}")
            }
            frames
        });
        let result = (
            all,
            f.bytes(&format!("{threads}/report.json")),
            f.bytes(&format!("{threads}/report.csv")),
        );
        assert_eq!(reference.get_or_insert_with(|| result.clone()), &result);
    }
    for file in ["child.f", "a.sv", "map.json", "peer"] {
        if file == "peer" && !cfg!(unix) {
            continue;
        }
        let old = f.bytes(file);
        f.write(file, [&old[..], b" "].concat());
        f.check(&["study", "report", "1"], 3);
        f.write(file, old);
    }
    f.write(
        "stb.sp",
        String::from_utf8(f.bytes("stb.sp"))
            .unwrap()
            .replace("Xdut", "Xtwin"),
    );
    let bad = f.check(&["study", "run", "study.json", "--out", "bad"], 3);
    assert!(String::from_utf8_lossy(&bad.stderr).contains("draw site"));
    assert!(!f.0.join("bad/tests").exists());
}

#[test]
fn study_stb_grades_the_worst_signed_margin_with_its_own_crossing() {
    let f = Case::new();
    // High-pass entrance at +90.75 degrees, then three poles give a
    // descending crossing near 7.2 kHz at -51.41 degrees.
    f.write(
        "loop.sp",
        "loop
.subckt cell p
R1 p 0 1k
.ends
Xdut p cell
Rn n 0 1k
E1 a 0 n 0 1
C0 a b 1u
R0 b 0 1k
E2 x 0 b 0 1
R1 x y 1k
C1 y 0 100n
E3 z 0 y 0 1
R2 z u 1k
C2 u 0 100n
E4 w 0 u 0 1
R3 w v 1k
C3 v 0 100n
Gforward p 0 v 0 200m
Vprobe p n 0
.stb Vprobe dec 15 1 1meg
.end\n",
    );
    let study = manifest(
        r#"{"name":"loop","netlist":"loop.sp","analysis":"stb","capture":["phase_margin_deg","unity_gain_hz"]}"#,
        r#"{"name":"pm","test":"loop","calc":"phase_margin_deg","min":45},
           {"name":"ug","test":"loop","calc":"unity_gain_hz","min":0}"#,
        1,
    );
    f.write("study.json", study);
    let mut reference = None;
    for threads in ["1", "4", "8"] {
        let out = f.check(
            &[
                "study",
                "run",
                "study.json",
                "--out",
                threads,
                "--threads",
                threads,
            ],
            1,
        );
        let result = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        let specs = result["overall"]["specs"].array();
        assert_eq!(result["overall"]["joint_yield"].number(), 0.);
        // Falling root of 100 (s*1ms)/(1+s*1ms)/(1+s*100us)^3.
        assert!((specs[0]["mean"].number() + 51.408298).abs() < 0.001);
        assert!((specs[1]["mean"].number() - 7213.222967).abs() < 0.01);
        let bytes = (out.stdout, f.ledgers(threads, "loop"));
        assert_eq!(reference.get_or_insert_with(|| bytes.clone()), &bytes);
    }
}

#[test]
fn study_pss_counts_growing_orbits_as_failed_trials() {
    let f = Case::new();
    let deck = "driven
.subckt cell p
R1 p 0 1k
.ends
Xdut out cell
I1 0 out SIN(0 1m 1meg)
C1 out 0 1n
G1 out 0 out 0 -1.05m
.tran 5n 1u
.end\n";
    let study = manifest(
        r#"{"name":"p","netlist":"p.sp","analysis":{"kind":"pss","period":"1u"},"capture":["v(out)"]}"#,
        r#"{"name":"out","test":"p","calc":"v(out)","max":2}"#,
        1,
    );
    f.write("p.sp", deck);
    let result = f.run(&study, "growing", 5);
    assert_eq!(result["overall"]["joint_yield"].number(), 0.);
    assert_eq!(result["points"].array()[0]["solver_failed"].number(), 1.);
    assert!(String::from_utf8_lossy(&f.ledgers("growing", "p")[1]).contains("unstable orbit"));
    let device = study
        .replace(r#"["v(out)"]"#, r#"[{"kind":"device","probe":"xdut.r1"}]"#)
        .replace(
            r#""calc":"v(out)","max":2"#,
            r#""calc":"xdut.r1","max":2000"#,
        );
    let result = f.run(&device, "device", 5);
    assert_eq!(result["points"].array()[0]["solver_failed"].number(), 1.);
    f.write("p.sp", deck.replace("-1.05m", "-0.5m"));
    let result = f.run(&study, "stable", 0);
    assert_eq!(result["overall"]["joint_yield"].number(), 1.);
}

#[test]
fn study_complex_reductions_require_a_real_scalar_or_magnitude() {
    let f = Case::new();
    f.write(
        "amp.sp",
        "inverting gain
.subckt cell p
R1 p 0 1k
.ends
Xdut out cell
Vp p 0 DC 0 AC 1
Vn n 0 0
Vdd dd 0 1
Eamp out 0 p 0 -10
.ac lin 2 100 200
.end\n",
    );
    let spec = r#"{"name":"gain","test":"ac","calc":"g","max":1}"#;
    for (kind, drives) in [("complex", ""), ("cmrr", "Vp,Vn"), ("psrr", "Vdd,Vp,Vn")] {
        let test = format!(
            r#"{{"name":"ac","netlist":"amp.sp","analysis":"ac",
            "capture":[{{"name":"h","kind":"{kind}","drives":"{drives}","probe":"v(out)"}}],
            "calc":[{{"name":"g","op":"magnitude"}}]}}"#
        );
        let study = manifest(&test, spec, 1);
        if kind == "complex" {
            let result = f.run(&study, "out", 1);
            assert_eq!(result["overall"]["specs"].array()[0]["mean"].number(), 10.);
        }
        for op in ["max", "min", "mean"] {
            f.write("study.json", study.replace("magnitude", op));
            let out = f.check(&["study", "run", "study.json", "--out", "bad"], 3);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(err.contains("scalar") && err.contains("magnitude"), "{err}");
            assert!(!f.0.join("bad").exists());
            if kind == "complex" {
                f.check(
                    &["study", "run", "study.json", "--out", "out", "--resume"],
                    3,
                );
                f.check(&["study", "report", "out"], 3);
            }
        }
    }
}

#[test]
fn icarus_fatal_at_clock_edge_fails_only_the_bad_die() {
    let f = Case::new();
    f.write(
        "short.sp",
        r#"supply level varies from die to die; the DUT stops on a bad die
.param lvl=agauss(0.7,0.3,3)
.subckt load a b
R1 a b 10k
.ends
Vdd vdd 0 1
Vclk clk 0 PULSE(0 1 5p 1p 1p 4p 10p)
Vm mon 0 {lvl}
Rm mon 0 1k
Xdut q 0 load
.tran 1p 30p
.meas tran qend FIND v(q) AT=29p
.end
"#,
    );
    f.write(
        "fatal.sv",
        r#"`timescale 1ps/1fs
module dut(input wire clk, good, output reg q);
  initial q = 0;
  always @(posedge clk) begin
    q <= 1;
    if (!good) $fatal(1, "bad die");
  end
endmodule
"#,
    );
    f.write(
        "map.json",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},
        "ports":{"a2d":[{"port":"clk","node":"clk"},
            {"port":"good","node":"mon","low_ratio":0.5,"high_ratio":0.51}],
            "d2a":[{"port":"q","node":"q"}]}}}"#,
    );
    let study = r#"{"schema":"zams.study/1","seed":1,"runs":8,"dut":"xdut",
        "tests":[{"name":"t","netlist":"short.sp","analysis":{"kind":"cosim","top":"dut",
            "connect":"map.json","sv":"fatal.sv","digital_backend":"icarus"},
            "capture":[{"name":"q","kind":"measure","probe":"qend"}]}],
        "specs":[{"name":"q high","test":"t","calc":"q","min":0.5}]}"#;
    let report = f.run(study, "out", 5);
    assert_eq!(report["points"].array()[0]["solver_failed"].number(), 1.);
    assert!(f.bytes("out/report.csv").ends_with(b"0,8,7,0.875,1,0\n"));
    let replay = f.check(
        &[
            "study", "replay", "out", "--test", "t", "--point", "0", "--run", "5",
        ],
        0,
    );
    assert!(String::from_utf8_lossy(&replay.stdout).contains("Icarus stopped"));
}

#[test]
fn study_run_binds_digital_probes_to_declared_packed_indices() {
    let f = Case::new();
    f.write("pad.sp", DECK.replace("Rpad", "Rq q 0 1k\nRpad"));
    f.write(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":50,
        "ports":{"d2a":[{"port":"d","nodes":["pad","q"]}]}}}"#,
    );
    for (left, right) in [(5, 4), (4, 5)] {
        f.write(
            "driver.sv",
            format!("`timescale 1ps/1ps\nmodule driver(output wire [{left}:{right}] d);\nassign d=2'b10;\nendmodule\n"),
        );
        let study = manifest(
            r#"{"name":"pad","netlist":"pad.sp","analysis":{"kind":"cosim","top":"driver",
                "sv":"driver.sv","connect":"map.json","mode":"sampled","digital_backend":"icarus"},
                "capture":["d(d[4])","d(d[5])"]}"#,
            &format!(
                r#"{{"name":"high","test":"pad","calc":"d(d[{left}])","min":1}},
                        {{"name":"low","test":"pad","calc":"d(d[{right}])","max":0}}"#
            ),
            1,
        );
        f.write("study.json", &study);
        let mut reference = None;
        for n in ["1", "4", "8"] {
            let dir = format!("packed-{left}-{n}");
            let report = f.check(
                &["study", "run", "study.json", "--out", &dir, "--threads", n],
                0,
            );
            let result = (report.stdout, records(&f.ledgers(&dir, "pad")[1]));
            assert_eq!(reference.get_or_insert_with(|| result.clone()), &result);
        }
        for index in [0, 3, 6] {
            let probe = format!("d(d[{index}])");
            f.write("study.json", study.replace("d(d[4])", &probe));
            let err = f.check(&["study", "run", "study.json", "--out", "bad"], 3);
            assert!(String::from_utf8_lossy(&err.stderr).contains(&probe));
            assert!(!f.0.join("bad").exists());
        }
    }
}

fn island_study(f: &Case, bias: &str) -> String {
    f.write(
        "a.sp",
        format!("load\n.param {bias}=9k\n.subckt cell p\nR1 p 0 1k\n.ends\nXdut out cell\nVdd vdd 0 1\nR2 vdd x 1k\nR3 x 0 {{{bias}}}\n.tran 1p 20p\n.end\n"),
    );
    f.write(
        "b.sp",
        "divider\n.param rl=1k\nVdd vdd 0 1\nR1 vdd in 1k\nR2 in 0 {rl}\n.tran 1p 20p\n.end\n",
    );
    f.write(
        "dut.sv",
        "`timescale 1ps/1ps\nmodule dut(input a, output q); assign q=a; endmodule\n",
    );
    f.write(
        "map.json",
        r#"{"schema_version":3,"structure":{"islands":{"ia":"a.sp","ib":"b.sp"},
        "ports":{"a2d":[{"port":"a","node":"ib.in"}],"d2a":[{"port":"q","node":"ia.out"}]}}}"#,
    );
    manifest(
        r#"{"name":"t","netlist":"a.sp","analysis":{"kind":"cosim","top":"dut",
        "connect":"map.json","sv":"dut.sv","digital_backend":"icarus"},
        "capture":["v(ia.out)","v(ia.x)"]}"#,
        r#"{"name":"high","test":"t","calc":"v(ia.out)","min":0.8},
        {"name":"bias","test":"t","calc":"v(ia.x)","min":0.8}"#,
        1,
    )
}

#[test]
fn issue_1533_from_test_binds_only_declaring_islands() {
    let f = Case::new();
    f.write("pre.sp", "bias\n.subckt cell p\nR1 p 0 1k\n.ends\nXdut b cell\nV1 a 0 5000\n.dc V1 5000 5000 1\n.end");
    for bias in ["ra", "rl"] {
        island_study(&f, bias);
        let study = manifest(
            r#"{"name":"p","netlist":"pre.sp","analysis":"dc","capture":["v(a)"],
                "calc":[{"name":"r","op":"value","input":"v(a)"}]},
               {"name":"t","netlist":"a.sp","params":{"rl":{"from_test":"p","calc":"r"}},
                "analysis":{"kind":"cosim","top":"dut","connect":"map.json","sv":"dut.sv","digital_backend":"icarus"},
                "capture":["v(ib.in)","v(ia.x)"]}"#,
            r#"{"name":"in","test":"t","calc":"v(ib.in)","min":0.8},
               {"name":"x","test":"t","calc":"v(ia.x)","min":0.8}"#,
            2,
        );
        let report = f.run(&study, bias, 0);
        let specs = report["overall"]["specs"].array();
        assert!((specs[0]["mean"].number() - 5. / 6.).abs() < 1e-10);
        let expected = if bias == "ra" { 0.9 } else { 5. / 6. };
        assert!((specs[1]["mean"].number() - expected).abs() < 1e-10);
    }
}

#[test]
fn study_cosim_sweeps_the_product_of_island_points() {
    let f = Case::new();
    let study = island_study(&f, "ra").replace(r#""sets":{}"#, r#""sets":{"rl":["10k","100"]}"#);
    let report = f.run(&study, "second", 1);
    assert_eq!(report["points"].array().len(), 2);
    assert_eq!(report["overall"]["joint_yield"].number(), 0.5);

    let product = study.replace(r#""rl":"#, r#""ra":["9k","1k"],"rl":"#);
    let report = f.run(&product, "both", 1);
    assert_eq!(report["points"].array().len(), 4);
    assert_eq!(report["overall"]["joint_yield"].number(), 0.25);
    f.check(
        &[
            "study", "replay", "both", "--test", "t", "--point", "3", "--run", "0",
        ],
        0,
    );
}

#[test]
fn study_cosim_keeps_same_named_island_overrides_on_resume_and_sweep() {
    let f = Case::new();
    let study =
        island_study(&f, "rl").replace(r#""sets":{}"#, r#""sets":{"ia.rl":"9k","ib.rl":"10k"}"#);
    f.run(&study, "out", 0);
    let resume = ["study", "run", "study.json", "--out", "out", "--resume"];
    let unchanged = f.check(&resume, 0);
    assert!(String::from_utf8_lossy(&unchanged.stderr).contains("solved_chunks=0"));
    f.write("study.json", study.replace("9k", "1k"));
    let changed = f.check(&resume, 1);
    assert!(String::from_utf8_lossy(&changed.stderr).contains("solved_chunks=1"));
    let report = json::parse(std::str::from_utf8(&changed.stdout).unwrap());
    assert_eq!(report["overall"]["specs"].array()[1]["mean"].number(), 0.5);

    let sweep = study.replace(r#""9k""#, r#"["9k","1k"]"#);
    let report = f.run(&sweep, "sweep", 1);
    assert_eq!(report["overall"]["joint_yield"].number(), 0.5);
    for (point, expected) in report["points"].array().iter().zip(["9000", "1000"]) {
        let sets = &point["coordinate"]["sets"];
        assert_eq!(sets["ia.rl"].string(), expected);
        assert_eq!(sets["ib.rl"].string(), "10000");
    }
}

fn digital_study(f: &Case, level: char) -> String {
    f.write(
        "pad.sp",
        "loads\nVdd vdd 0 1\n.subckt cell a b\nR1 a 0 1k\nR2 b 0 1k\n.ends\nXdut x y cell\n.tran 1p 20p\n.end\n",
    );
    f.write(
        "dut.sv",
        format!("`timescale 1ps/1ps\nmodule dut(output q, output logic Q); assign q=1; initial Q=1'b{level}; endmodule\n"),
    );
    f.write(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"q","node":"x"},{"port":"Q","node":"y"}]}}}"#,
    );
    manifest(
        r#"{"name":"t","netlist":"pad.sp","analysis":{"kind":"cosim","top":"dut",
        "connect":"map.json","sv":"dut.sv","digital_backend":"icarus"},
        "capture":["d(q)","d(Q)"]}"#,
        r#"{"name":"high","test":"t","calc":"d(Q)","min":0.5}"#,
        1,
    )
}

fn digital_mc(f: &Case, probes: &str, code: i32) -> Output {
    f.check(
        &[
            "mc",
            "--analysis",
            "cosim",
            "--digital-backend",
            "icarus",
            "--netlist",
            "pad.sp",
            "--sv",
            "dut.sv",
            "--top",
            "dut",
            "--connect",
            "map.json",
            "--runs",
            "1",
            "--min-yield",
            "100",
            "--probe",
            probes,
            "--spec",
            "d(Q) > 0.5",
        ],
        code,
    )
}

#[test]
fn cosim_limits_distinguish_hdl_port_case_in_mc_and_study() {
    let f = Case::new();
    let study = digital_study(&f, '0');
    let report = f.run(&study, "out", 1);
    assert_eq!(report["overall"]["specs"].array()[0]["mean"].number(), 0.);
    digital_mc(&f, "d(q),d(Q)", 1);
    let unknown = digital_mc(&f, "d(q)", 2);
    assert!(String::from_utf8_lossy(&unknown.stderr).contains("unknown --spec measurement"));
}

#[test]
fn cosim_limits_reject_unknown_and_high_impedance_logic_in_mc_and_study() {
    let f = Case::new();
    for level in ['x', 'z'] {
        let study = digital_study(&f, level);
        let mc = digital_mc(&f, "d(Q)", 1);
        let csv = std::str::from_utf8(&mc.stdout).unwrap();
        let mut lines = csv.lines();
        let row: std::collections::BTreeMap<_, _> = lines
            .next()
            .unwrap()
            .split(',')
            .zip(lines.next().unwrap().split(','))
            .collect();
        assert_eq!(row["d(Q)_count"], "0");
        assert_eq!(row["unresolved"], "1");
        assert_eq!(row["yield"], "0");

        let report = f.run(&study, &level.to_string(), 5);
        let overall = &report["overall"];
        assert_eq!(overall["joint_yield"].number(), 0.);
        let spec = &overall["specs"].array()[0];
        assert_eq!(spec["unresolved"].number(), 1.);
        assert!(matches!(spec["worst_margin"], Json::Null));
    }
    let high = digital_study(&f, '1');
    digital_mc(&f, "d(Q)", 0);
    assert_eq!(
        f.run(&high, "high", 0)["overall"]["joint_yield"].number(),
        1.
    );
}

#[test]
fn study_cosim_device_uses_the_test_netlist_or_explicit_island() {
    let f = Case::new();
    island_study(&f, "ra");
    f.write(
        "b.sp",
        "other load\n.subckt cell p\nR1 p 0 2k\n.ends\nVdd vdd 0 1\nXdut vdd cell\nVin in 0 1\n.tran 1p 20p\n.end\n",
    );
    for (probe, value, code) in [
        ("xdut.r1", 2000., 1),
        ("ib.xdut.r1", 2000., 1),
        ("ia.xdut.r1", 1000., 0),
    ] {
        let study = manifest(
            &format!(
                r#"{{"name":"t","netlist":"b.sp","analysis":{{"kind":"cosim","top":"dut",
            "connect":"map.json","sv":"dut.sv","digital_backend":"icarus"}},
            "capture":[{{"name":"r","kind":"device","probe":"{probe}"}}]}}"#
            ),
            r#"{"name":"max","test":"t","calc":"r","max":1500}"#,
            1,
        );
        let report = f.run(&study, probe, code);
        assert_eq!(
            report["overall"]["specs"].array()[0]["mean"].number(),
            value
        );
    }
}

fn fopen_study(f: &Case) -> String {
    f.write(
        "pad.sp",
        "pad\nVdd vdd 0 1\n.subckt cell p\nR1 p 0 1k\n.ends\nXdut pad cell\n.tran 1p 10p\n.end\n",
    );
    f.write(
        "map.json",
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"d","node":"pad"}]}}}"#,
    );
    manifest(
        r#"{"name":"pad","netlist":"pad.sp","analysis":{"kind":"cosim","top":"driver",
        "sv":"driver.sv","connect":"map.json","digital_backend":"icarus"},"capture":["v(pad)"]}"#,
        r#"{"name":"high","test":"pad","calc":"v(pad)","min":0.8}"#,
        1,
    )
}

#[test]
fn study_run_allows_computed_fopen_outputs() {
    let f = Case::new();
    let study = fopen_study(&f);
    f.write(
        "driver.sv",
        r#"`timescale 1ps/1ps
module driver(output wire d);
    localparam NAME = "test", ID = 7;
    integer fd;
    initial begin
        fd = $fopen({"run_", NAME, ".log"}, "w");
        $fclose(fd);
        fd = $fopen($sformatf("trace_%0d.log", ID), "w");
        $fclose(fd);
        fd = $fopen({NAME, ".log"});
        $fclose(fd);
    end
    assign d = 1'b1;
endmodule
"#,
    );
    f.run(&study, "out", 0);
    for path in ["run_test.log", "trace_7.log", "test.log"] {
        assert!(f.0.join(path).is_file(), "{path}");
    }
}

#[test]
fn study_run_requires_resolved_fopen_inputs() {
    let f = Case::new();
    f.write("study.json", fopen_study(&f));
    for mode in ["r", "rb", "r+", "a+"] {
        f.write(
            "driver.sv",
            format!(
                r#"module driver(output wire d);
                    integer fd;
                    initial fd = $fopen($sformatf("stim_%0d.txt", 1), "{mode}");
                    assign d = 1'b1;
                endmodule"#
            ),
        );
        let out = f.check(&["study", "run", "study.json", "--out", "bad"], 3);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            err.contains("statically resolved $fopen file path"),
            "{err}"
        );
        assert!(!f.0.join("bad").exists());
    }
}

#[test]
fn study_resume_tracks_indirect_fopen_and_macro_include_inputs() {
    let f = Case::new();
    let study = fopen_study(&f);
    let read = r#"`timescale 1ps/1ps
module driver(output reg d);
    parameter F="stim.txt";
    integer f, n, k;
    initial begin
        f = $fopen(F, "r");
        n = $fscanf(f, "%d", k);
        $fclose(f);
        d = k[0];
    end
endmodule
"#;
    let mac = read
        .replace("parameter F=\"stim.txt\";", "`define F \"stim.txt\"")
        .replace("$fopen(F", "$fopen(`F");
    let inc = r#"`define H "val.vh"
module driver(output wire d);
    `include `H
    assign d = K;
endmodule
"#;
    for (name, source) in [("param", read), ("macro", &mac), ("include", inc)] {
        f.write("driver.sv", source);
        f.write("stim.txt", "1\n");
        f.write("val.vh", "localparam K = 1'b1;\n");
        f.run(&study, name, 0);
        f.check(&["study", "report", name], 0);
        let resume = ["study", "run", "study.json", "--out", name, "--resume"];
        let unchanged = f.check(&resume, 0);
        assert!(String::from_utf8_lossy(&unchanged.stderr).contains("solved_chunks=0"));
        if name == "include" {
            f.write("val.vh", "localparam K = 1'b0;\n");
        } else {
            f.write("stim.txt", "0\n");
        }
        let resumed = f.check(&resume, 1);
        assert!(String::from_utf8_lossy(&resumed.stderr).contains("solved_chunks=1"));
        let cold = format!("{name}-cold");
        let fresh = f.check(&["study", "run", "study.json", "--out", &cold], 1);
        assert_eq!(resumed.stdout, fresh.stdout);
    }
    f.write("driver.sv", read.replace("parameter F", "string F"));
    let error = f.check(
        &["study", "run", "study.json", "--out", "param", "--resume"],
        3,
    );
    assert!(String::from_utf8_lossy(&error.stderr).contains("$fopen"));
}

#[test]
fn study_resume_rediscovers_map_and_parameterized_memory_inputs() {
    let f = Case::new();
    f.write(
        "pad.sp",
        "pad\n.subckt cell p\nR1 p 0 1k\n.ends\nXdut pad cell\n.tran 1p 100p\n.end\n",
    );
    fs::create_dir(f.0.join("cfg")).unwrap();
    let tx = "connectmodule tx(input logic d, output electrical a);
        parameter real slew = 1e-12;
        parameter real vsup = 1.8;
        parameter real rout = 80;
        analog V(a) <+ transition(d ? vsup : 0, 0, slew);
        endconnectmodule\n";
    f.write("cfg/tx.vams", tx);
    f.write("cfg/map.json",r#"{"schema_version":3,"structure":{"sample_ps":50,
        "connectmodules":["tx.vams"],"ports":{"d2a":[{"port":"d","node":"pad","connectmodule":"tx","tr_ps":0}]}}}"#);
    let sv = r#"`timescale 1ps/1ps
module driver(output wire d);
parameter ROM="rom.hex";
reg mem [0:0];
initial $readmemh(ROM,mem);
assign d=mem[0];
endmodule
"#;
    f.write("driver.sv", sv);
    f.write("rom.hex", "1\n");
    let study = manifest(
        r#"{"name":"pad","netlist":"pad.sp","analysis":{"kind":"cosim","top":"driver","sv":"driver.sv",
        "connect":"cfg/map.json","mode":"sampled","digital_backend":"icarus"},"capture":["v(pad)"]}"#,
        r#"{"name":"high","test":"pad","calc":"v(pad)","min":1}"#,
        1,
    );
    f.run(&study, "out", 0);
    let resume = ["study", "run", "study.json", "--out", "out", "--resume"];
    let unchanged = f.check(&resume, 0);
    assert!(String::from_utf8_lossy(&unchanged.stderr).contains("solved_chunks=0"));
    let check_edit = |cold: &str| {
        f.check(&["study", "report", "out"], 3);
        let changed = f.check(&resume, 1);
        assert!(String::from_utf8_lossy(&changed.stderr).contains("solved_chunks=1"));
        let fresh = f.check(&["study", "run", "study.json", "--out", cold], 1);
        assert_eq!(changed.stdout, fresh.stdout);
    };
    f.write("cfg/tx.vams", tx.replace("1.8", "0.3"));
    check_edit("vams");
    f.write("cfg/tx.vams", tx);
    for task in ["readmemh", "readmemb"] {
        f.write("driver.sv", sv.replace("readmemh", task));
        f.write("rom.hex", "1\n");
        f.check(&resume, 0);
        f.write("rom.hex", "0\n");
        check_edit(task);
    }
    // A runtime variable can change after initialization.
    f.write("driver.sv", sv.replace("parameter ROM", "string ROM"));
    let out = f.check(&resume, 3);
    assert!(String::from_utf8_lossy(&out.stderr).contains("$readmemh"));
}

fn sampled_driver(f: &Case) -> &'static str {
    f.write(
        "map.json",
        r#"{"schema_version":3,"structure":{"sample_ps":100,"ports":{"d2a":[{"port":"d","node":"pad"}]}}}"#,
    );
    // A two-tick V4 peer keeps this gate runnable without a system HDL compiler.
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        f.write(
            "peer",
            r#"#!/bin/sh
set -eu
if [ "$1" = "--protocol" ]; then echo ZAMS_COSIM_RUNNER_V4; exit 0; fi
echo 'ZAMS_COSIM_RUNNER_V4 07 1000 0 d:O:L:1:0000000000000000'
read -r digest
echo "$digest"
for tick in 0000000000000000 0000000000000064; do
    read -r senses
    echo "ZAMS_COSIM_RUNNER_V4 44${tick}000000014c0000000100000000000000000000000000000000"
done
"#,
        );
        fs::set_permissions(f.0.join("peer"), fs::Permissions::from_mode(0o700)).unwrap();
        r#","digital_backend":"cmd","digital_bin":"peer""#
    }
    #[cfg(not(unix))]
    {
        ""
    }
}

#[cfg(unix)]
#[test]
fn study_controller_rejects_unexpanded_memory_overrides_before_resume() {
    let f = Case::new();
    let backend = sampled_driver(&f);
    f.write("a.sp", DECK);
    f.write("rom.hex", "0\n");
    let study = manifest(
        &format!(
            r#"{{"name":"pad","netlist":"a.sp","analysis":{{"kind":"cosim","top":"driver",
            "sv":"driver.sv","connect":"map.json","mode":"sampled"{backend}}},"capture":["v(pad)"]}}"#
        ),
        r#"{"name":"low","test":"pad","calc":"v(pad)","max":0.1}"#,
        1,
    );
    let sv = r#"module rom #(parameter W=1, parameter INIT="") (output wire d);
  reg [W-1:0] mem[0:0];
  initial if (INIT != "") $readmemh(INIT, mem);
  assign d = mem[0];
endmodule
module driver(output wire d);
  rom #(`ROM_CFG) u (.d(d));
endmodule
"#;
    let cfg = r#".W(1), .INIT("rom.hex")"#;
    f.write("driver.sv", sv.replace("`ROM_CFG", cfg));
    f.run(&study, "out", 0);
    let before = f.ledgers("out", "pad");

    f.write("driver.sv", format!("`define ROM_CFG {cfg}\n{sv}"));
    f.write("rom.hex", "1\n");
    let out = f.check(
        &["study", "run", "study.json", "--out", "out", "--resume"],
        3,
    );
    assert!(String::from_utf8_lossy(&out.stderr).contains("statically resolved $readmemh"));
    assert_eq!(f.ledgers("out", "pad"), before);
}

#[test]
fn study_resume_tracks_overridden_and_guarded_memory_files() {
    let f = Case::new();
    f.write(
        "d.sp",
        "rom
.subckt cell in
R1 in 0 1meg
.ends
Xdut a cell
Vck ck 0 PULSE(0 1 0.5n 20p 20p 0.48n 1n)
Va a 0 PWL(0 0 5n 1)
Vdd vdd 0 1
R0 q 0 1k
.tran 10p 5n
.end\n",
    );
    f.write(
        "m.json",
        r#"{"schema_version":3,"structure":{"settings":{"vdd":"vdd"},"ports":{
            "d2a":[{"port":"q","node":"q"}],
            "a2d":[{"port":"ck","node":"ck"},{"port":"a","node":"a"}]}}}"#,
    );
    let child = r#"`timescale 1ps/1fs
module rom #(parameter FILE="none.hex") (input logic ck, output logic q);
  reg [0:0] mem[0:7]; reg [2:0] i;
  initial begin q=0; i=0; $readmemh(FILE,mem); end
  always @(posedge ck) begin i<=i+1; q<=mem[i]; end
endmodule
module dut (input logic ck, input logic a, output logic q);
  rom #(.FILE("rom.hex")) u_rom (.ck(ck),.q(q));
endmodule
"#;
    let guard = r#"`timescale 1ps/1fs
module dut #(parameter INIT="") (input logic ck, input logic a, output logic q);
  reg [0:0] mem[0:7]; reg [2:0] i; integer k;
  initial begin
    q=0; i=0;
    for (k=0;k<8;k=k+1) mem[k]=1;
    if (INIT != "") $readmemh(INIT,mem);
  end
  always @(posedge ck) begin i<=i+1; q<=mem[i]; end
endmodule
"#;
    let literal = child
        .replace(r#" #(parameter FILE="none.hex")"#, "")
        .replace("readmemh(FILE,", r#"readmemh("rom.hex","#)
        .replace(r#" #(.FILE("rom.hex"))"#, "");
    let condition = r#"if (INIT != "")"#;
    let truthy = guard.replace(condition, "if (INIT)");
    let otherwise = guard.replace(condition, r#"if (INIT == "") k=0; else"#);
    let generate = guard.replace(
        r#"if (INIT != "") $readmemh(INIT,mem);
  end"#,
        r#"end
  generate if (INIT != "") begin : g
    initial #0 $readmemh(INIT,mem);
  end endgenerate"#,
    );
    assert_ne!(generate, guard);
    let display = child.replace("$readmemh", r#"$display("load %s",FILE); $readmemh"#);
    for (name, sv, active) in [
        ("guard", guard, false),
        ("truthy", &truthy, false),
        ("otherwise", &otherwise, false),
        ("generate", &generate, false),
        ("display", &display, true),
        ("child", child, true),
        ("literal", &literal, true),
    ] {
        f.write(&format!("{name}.sv"), sv);
        let study = manifest(
            &format!(
                r#"{{"name":"t","netlist":"d.sp","analysis":{{"kind":"cosim","top":"dut",
            "connect":"m.json","sv":"{name}.sv","digital_backend":"icarus"}},"capture":["v(q)"]}}"#
            ),
            r#"{"name":"hi","test":"t","calc":"v(q)","min":0.9}"#,
            2,
        );
        if active {
            f.write("rom.hex", "1\n".repeat(8));
        }
        f.write("study.json", &study);
        let run = |n: &str, dir: &str| {
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&f.0)
                .env("RAYON_NUM_THREADS", n)
                .args(["study", "run", "study.json", "--out", dir, "--threads", n])
                .output()
                .unwrap();
            assert!(out.status.success(), "{name}: {out:?}");
            (out.stdout, records(&f.ledgers(dir, "t")[1]))
        };
        assert_eq!(run("1", name), run("4", &format!("{name}-parallel")));
        let resume = ["study", "run", "study.json", "--out", name, "--resume"];
        let unchanged = f.check(&resume, 0);
        assert!(String::from_utf8_lossy(&unchanged.stderr).contains("solved_chunks=0"));

        f.write("rom.hex", "0\n".repeat(8));
        if !active {
            let unchanged = f.check(&resume, 0);
            assert!(String::from_utf8_lossy(&unchanged.stderr).contains("solved_chunks=0"));
        } else {
            f.check(&["study", "report", name], 3);
            let changed = f.check(&resume, 1);
            assert!(String::from_utf8_lossy(&changed.stderr).contains("solved_chunks=1"));
            let cold = format!("{name}-cold");
            let fresh = f.check(&["study", "run", "study.json", "--out", &cold], 1);
            assert_eq!(changed.stdout, fresh.stdout);
        }
    }
}

#[cfg(unix)]
#[test]
fn issue_1361_study_resume_rediscovers_redirected_deck_inputs() {
    use std::os::unix::fs::symlink;
    for (directive, file, contents, source) in [
        (
            ".lib 'current/r.lib' tt",
            "r.lib",
            ".lib tt\n.param rload=1k\n.endl tt\n",
            "1",
        ),
        (
            ".include 'current/load.inc'",
            "load.inc",
            ".param rload=1k\n",
            "1",
        ),
        (
            ".param rload=1k",
            "v.txt",
            "0 1\n1n 1\n",
            "PWL FILE=\"current/v.txt\"",
        ),
    ] {
        let f = Case::new();
        for dir in ["old", "new"] {
            fs::create_dir(f.0.join(dir)).unwrap();
        }
        f.write(&format!("old/{file}"), contents);
        f.write(
            &format!("new/{file}"),
            contents.replace("1k", "3k").replace(" 1\n", " 1.5\n"),
        );
        let link = f.0.join("current");
        symlink("old", &link).unwrap();
        f.write(
            "d.sp",
            format!(
                "divider
{directive}
V1 in 0 {source}
Xdut in out div
.subckt div a b
R1 a b {{agauss(1000,10,1)}}
R2 b 0 {{rload}}
.ends
.tran 10p 1n
.end"
            ),
        );
        let study = manifest(
            r#"{"name":"t","netlist":"d.sp","analysis":"tran","capture":[{"name":"vout","probe":"v(out)"}]}"#,
            r#"{"name":"vout","test":"t","calc":"vout","max":0.6}"#,
            16,
        );
        f.run(&study, "out", 0);
        fs::remove_file(&link).unwrap();
        symlink("new", &link).unwrap();
        let args = ["study", "run", "study.json", "--out", "out", "--resume"];
        let resumed = f.check(&args, 1);
        assert!(!String::from_utf8_lossy(&resumed.stderr).contains("solved_chunks=0"));
        let cached = f.check(&args, 1);
        assert!(String::from_utf8_lossy(&cached.stderr).contains("solved_chunks=0"));
        fs::remove_file(link).unwrap();
        f.check(&args, 3);
    }
}

#[test]
fn study_resume_binds_execution_settings_but_reuses_report_only_edits() {
    let f = Case::new();
    f.write("a.sp", DECK);
    let test = r#"{"name":"p","netlist":"a.sp","analysis":{"kind":"pss","period":"100p"},"capture":["v(out)"]}"#;
    let study = manifest(
        test,
        r#"{"name":"bias","test":"p","calc":"v(out)","min":0}"#,
        1,
    );
    f.run(&study, "out", 0);
    let resume = ["study", "run", "study.json", "--out", "out", "--resume"];
    let mut previous = f.ledgers("out", "p");
    let campaign = json::parse(std::str::from_utf8(&previous[0]).unwrap());
    let identity = &campaign["campaign"];
    assert_eq!(
        identity["settings"]["simulator_version"].string(),
        env!("CARGO_PKG_VERSION")
    );
    assert_eq!(identity["solver_flags"]["--period"].string(), "100p");
    assert!(!identity["binary_identity"].string().is_empty());
    f.write("study.json", study.replace(r#""min":0"#, r#""min":2"#));
    f.check(&resume, 1);
    assert_eq!(previous, f.ledgers("out", "p"));
    let reseeded = study.replace(r#""seed":7"#, r#""seed":8"#);
    for input in [&reseeded, &reseeded.replace("100p", "200p")] {
        f.write("study.json", input);
        let out = f.check(&resume, 0);
        assert!(String::from_utf8_lossy(&out.stderr).contains("solved_chunks=1"));
        let current = f.ledgers("out", "p");
        assert_ne!(&previous[1][..40], &current[1][..40]);
        previous = current;
    }
}

#[test]
fn m46_shared_draws_include_global_parameters() {
    let f = Case::new();
    let deck = DECK
        .replace(".subckt", ".param g1=agauss(1000,10,1)\n.subckt")
        .replace("{agauss(1000,10,1)}", "{g1}");
    f.write("a.sp", &deck);
    f.write("b.sp", &deck);
    let tests = ["a", "b"].map(|name| format!(
        r#"{{"name":"{name}","analysis":"dc","netlist":"{name}.sp","capture":[{{"kind":"device","probe":"xdut.ra"}}],"calc":[]}}"#
    ));
    let src = manifest(
        &tests.join(","),
        r#"{"name":"r","test":"a","calc":"xdut.ra","min":0}"#,
        2,
    );
    f.run(&src, "shared", 0);
    assert_eq!(
        records(&f.ledgers("shared", "a")[1]),
        records(&f.ledgers("shared", "b")[1])
    );
    f.write("b.sp", deck.replace("g1", "g2"));
    let bad = f.check(&["study", "run", "study.json", "--out", "bad"], 3);
    assert!(String::from_utf8_lossy(&bad.stderr).contains("draw site"));
    assert!(!f.0.join("bad/tests").exists());
}

fn tone() -> String {
    let samples = (0..=256)
        .map(|k| {
            let p = std::f64::consts::TAU * f64::from(k) / 256.;
            let v = 1. + (61. * p).sin() + 0.001 * (183. * p).cos();
            format!("{k}n {v:e}")
        })
        .collect::<Vec<_>>()
        .join(" ");
    format!("tone\n.subckt cell in\nR1 in 0 1k\n.ends\nXdut in cell\nV1 in 0 PWL({samples})\n.tran 1n 256n\n.end\n")
}
const SPECTRUM: &str = r#"{"name":"tone","analysis":"tran","netlist":"tone.sp","capture":[{"name":"x","kind":"samples","probe":"v(in)","n":256}],"calc":[{"name":"hd","op":"thd","bin":61,"window":"rect"}]}"#;
const DISTORTION: &str = r#"{"name":"d","test":"tone","calc":"hd","max":-59}"#;

#[test]
fn study_psd_uses_capture_units_before_reduction_and_grading() {
    let c = Case::new();
    c.write(
        "noise.sp",
        "thermal noise
.subckt load a
R1 a 0 1meg
.ends
Xdut out load
I1 0 out DC 0 AC 1
.noise v(out) I1 lin 2 1k 2k
.end\n",
    );
    let test = r#"{"name":"t","analysis":"noise","netlist":"noise.sp",
        "capture":[{"name":"n","kind":"psd","probe":"output_psd","unit":"V/√Hz"}],
        "calc":[{"name":"peak","op":"max","unit":"V/√Hz"}]}"#;
    let limit = r#"{"name":"below_10nV","test":"t","calc":"peak","max":1e-8}"#;
    let study = manifest(test, limit, 1);
    let initial = c.run(&study, "out", 1);
    let saved = c.check(&["study", "report", "out"], 1);
    let saved = json::parse(std::str::from_utf8(&saved.stdout).unwrap());
    for report in [initial, saved] {
        let p = &report["points"].array()[0];
        let metric = &p["metrics"].array()[0];
        let expected = (4.0_f64 * 1.380649e-23 * 300.15 * 1e6).sqrt();
        assert!((metric["mean"].number() / expected - 1.).abs() < 1e-10);
        assert_eq!(metric["unit"].string(), "V/√Hz");
        assert_eq!(p["joint_yield"].number(), 0.);
    }
    for bad in [
        study.replacen("V/√Hz", "V^2/Hz", 1),
        study.replace("V/√Hz", "dBc/Hz"),
    ] {
        c.write("study.json", bad);
        c.check(&["study", "run", "study.json", "--out", "bad"], 3);
        assert!(!c.0.join("bad").exists());
    }
}

#[test]
fn m46_spec_and_calc_edits_never_solve_or_mutate() {
    let f = Case::new();
    f.write("tone.sp", tone());
    f.write("tt.sp", ".param unused=1\n");
    let tests = format!(
        r#"{SPECTRUM},{{"name":"bias","analysis":"dc","netlist":"tone.sp","capture":["v(in)"],"calc":[]}}"#
    );
    let src =
        manifest(&tests, DISTORTION, 2).replace(r#""corners":[]"#, r#""corners":["TT=tt.sp"]"#);
    f.run(&src, "out", 0);
    let bytes = || ["tone", "bias"].map(|name| f.ledgers("out", name));
    let before = bytes();
    let lock = f.bytes("out/study.lock.json");
    f.write(
        "out/study.lock.json",
        String::from_utf8(lock.clone())
            .unwrap()
            .replace(r#""temp":27"#, r#""temp":28"#),
    );
    f.check(&["study", "report", "out"], 3);
    assert_eq!(before, bytes());
    f.write("out/study.lock.json", lock);
    f.write("study.json", src.replace("rect", "hann"));
    f.write(
        "specs.json",
        format!("[{}]", DISTORTION.replace("-59", "-61")),
    );
    let out = f.check(&["study", "report", "out", "--specs", "specs.json"], 1);
    let err = String::from_utf8_lossy(&out.stderr);
    for counter in ["elaborations=0", "solves=0", "spot_checks=0"] {
        assert!(err.contains(counter), "{err}")
    }
    assert_eq!(before, bytes());
    f.write("tt.sp", ".param unused=2\n");
    f.check(&["study", "report", "out"], 3);
    assert_eq!(before, bytes());
    f.write("tt.sp", ".param unused=1\n");
    let resume = ["study", "run", "study.json", "--out", "out", "--resume"];
    let result = f.check(&resume, 0);
    assert_eq!(
        String::from_utf8_lossy(&result.stderr)
            .matches("solved_chunks=0")
            .count(),
        2
    );
    assert_eq!(before, bytes());
    f.write(
        "study.json",
        src.replace(r#""n":256"#, r#""n":256,"step":"1n""#),
    );
    let result = f.check(&resume, 0);
    assert_eq!(
        String::from_utf8_lossy(&result.stderr)
            .matches("solved_chunks=1")
            .count(),
        1
    );
    assert_eq!(before[1], bytes()[1]);
    let ledger = "out/tests/tone/trials.zlg";
    let mut torn = f.bytes(ledger);
    torn.push(0);
    f.write(ledger, &torn);
    f.check(&["study", "report", "out"], 3);
    assert_eq!(torn, f.bytes(ledger));
    f.check(&resume, 0);
    torn.pop();
    assert_eq!(torn, f.bytes(ledger));
    // A clean truncation at a chunk boundary also needs a real resume.
    f.write(ledger, &torn[..40]);
    f.check(&resume, 0);
    assert_eq!(torn, f.bytes(ledger));
}

#[test]
fn m46_oversized_lock_is_refused_before_any_campaign_opens() {
    let f = Case::new();
    f.write("divider.sp", DECK);
    f.write("tt.sp", ".param unused=1\n");
    // Every point repeats the corner name, so a 1 MiB name at 257
    // temperatures exceeds the 256 MiB limit from a small manifest.
    let temps = (0..257).map(|t| t.to_string()).collect::<Vec<_>>();
    let src = manifest(
        r#"{"name":"bias","analysis":"dc","netlist":"divider.sp","capture":["v(out)"],"calc":[]}"#,
        "",
        1,
    )
    .replace(
        r#""corners":[]"#,
        &format!(r#""corners":["{}=tt.sp"]"#, "c".repeat(1 << 20)),
    )
    .replace(
        r#""temps":[]"#,
        &format!(r#""temps":[{}]"#, temps.join(",")),
    );
    f.write("study.json", src);
    let result = f.invoke(&["study", "run", "study.json", "--out", "out"]);
    let err = String::from_utf8_lossy(&result.stderr);
    assert!(!result.status.success());
    assert!(
        err.contains("study.lock.json: serialized size") && err.contains("exceeds 268435456 bytes"),
        "{}",
        err.chars().take(2000).collect::<String>()
    );
    assert!(!f.0.join("out").exists());
}

#[test]
fn differential_dc_scalar_matches_last_level_and_replays() {
    let f = Case::new();
    f.write(
        "bridge.sp",
        include_str!("../../../../tests/fixtures/issues/1037/bridge.sp"),
    );
    let test = r#"{"name":"bridge","analysis":"dc","netlist":"bridge.sp",
        "capture":[{"name":"x","probe":"v(out,ref)"},{"kind":"levels","name":"wave","probe":"v(out,ref)"}],
        "calc":[{"name":"bias","op":"last","input":"x"},{"name":"end","op":"last","input":"wave"}]}"#;
    let spec = r#"{"name":"delta","test":"bridge","calc":"bias","min":-0.1,"max":0.1}"#;
    let report = f.run(&manifest(test, spec, 20), "out", 0);
    let point = &report["points"].array()[0];
    assert_eq!(point["passed"].number(), 20.);
    assert_eq!(point["solver_failed"].number(), 0.);
    let metrics = point["metrics"].array();
    assert!(metrics[0]["sigma"].number() > 0.);
    for field in ["mean", "sigma"] {
        assert_eq!(metrics[0][field].number(), metrics[1][field].number());
    }
    let out = f.check(
        &[
            "study", "replay", "out", "--test", "bridge", "--point", "0", "--run", "17",
        ],
        0,
    );
    assert!(String::from_utf8_lossy(&out.stdout).contains("status=Ok"));
}

#[test]
fn mixed_ac_units_follow_the_selected_control_block() {
    let c = Case::new();
    let rc = "simulator lang=spectre
parameters rr=1k
simulator lang=spice
V1 in 0 AC 1
R1 in out {rr}
C1 out 0 1n
.meas ac top find vp(out) at=159.154943k";
    let block = ".control
set units=radians
ac lin 1 159.154943k 159.154943k
meas ac ph find vp(out) at=159.154943k
.endc";
    let degrees = block.replace("radians", "degrees");
    let stepped =
        format!(".step param sel list 0 1 2\n.if (sel == 1)\n{degrees}\n.else\n{block}\n.endif");
    for (control, expected) in [(block, &[0.][..]), (stepped.as_str(), &[0., 1., 0.][..])] {
        c.write("rc.scs", format!("{rc}\n{control}\n"));
        let mc = c.check(
            &[
                "mc",
                "rc.scs",
                "--analysis",
                "ac",
                "--runs",
                "1",
                "--spec",
                "ph <= -1",
            ],
            0,
        );
        let csv = std::str::from_utf8(&mc.stdout).unwrap();
        let yields: Vec<f64> = csv
            .lines()
            .skip(1)
            .map(|row| row.rsplit(',').next().unwrap().parse().unwrap())
            .collect();
        assert_eq!(yields, expected);
        for args in [
            ["ac", "rc.scs", "--probe", "v(out)"],
            ["check", "rc.scs", "--analysis", "ac"],
        ] {
            let out = c.check(&args, 0);
            let log = std::str::from_utf8(&out.stderr).unwrap();
            for name in ["top", "ph"] {
                let values: Vec<f64> = log
                    .lines()
                    .filter_map(|s| s.strip_prefix(&format!("{name} = ")))
                    .map(|s| s.parse().unwrap())
                    .collect();
                assert_eq!(values.len(), expected.len(), "{log}");
                for (value, &pass) in values.iter().zip(expected) {
                    let phase = if pass == 1. {
                        -45.
                    } else {
                        -std::f64::consts::FRAC_PI_4
                    };
                    assert!((value - phase).abs() < 2e-8, "{log}");
                }
            }
        }
    }
}

#[test]
fn issue_2098_phase_units_follow_each_ac_measurement() {
    let c = Case::new();
    let deck = "phase in radians, later plots in degrees
V1 in 0 DC 1 AC 1
R1 in o 1k
C1 o 0 1n
.meas ac top find vp(o) at=100k
.control
set units=radians
ac dec 5 1k 1meg
meas ac ph find vp(o) at=100k
meas ac f45 when vp(o)=-0.785398 fall=1
set units=degrees
measure ac phdeg find vp(o) at=100k
meas ac fdeg when vp(o)=-45 fall=1
.endc
.end";
    for src in [
        deck.to_owned(),
        deck.replace(
            "phase in radians, later plots in degrees",
            "simulator lang=spice",
        ),
        deck.replace(".endc", "set units=radians\n.endc"),
        deck.replace("measure ac", ".endc\n.control\nmeasure ac"),
    ] {
        c.write("rc.sp", src);
        let ac = c.check(&["ac", "rc.sp", "--probe", "v(o)", "--json"], 0);
        let doc = json::parse(std::str::from_utf8(&ac.stdout).unwrap());
        let metrics = doc["runs"].array()[0]["metrics"].array();
        let mc = super::deterministic_cli(
            &c.0,
            &[
                "mc",
                "rc.sp",
                "--analysis",
                "ac",
                "--runs",
                "1",
                "--spec",
                "f45 < 10k",
                "--min-yield",
                "100",
            ],
            1,
        );
        let mut lines = std::str::from_utf8(&mc).unwrap().lines();
        let mut fields = lines
            .next()
            .unwrap()
            .split(',')
            .zip(lines.next().unwrap().split(','));
        let phase = -(std::f64::consts::TAU * 0.1).atan();
        for (name, expected) in [
            ("top", phase),
            ("ph", phase),
            ("phdeg", phase.to_degrees()),
            ("f45", 159361.4),
            ("fdeg", 159361.4),
        ] {
            let value =
                metrics.iter().find(|m| m["name"].string() == name).unwrap()["value"].number();
            // The dec-5 grid interpolates the two thresholds within 0.1 Hz.
            assert!((value / expected - 1.).abs() < 1e-6, "{name} {value}");
            let key = format!("{name}_mean");
            let mean = fields.clone().find(|(k, _)| *k == key).unwrap().1;
            assert_eq!(mean.parse::<f64>().unwrap(), value);
        }
        assert_eq!(fields.find(|(k, _)| *k == "yield").unwrap().1, "0");
    }
}

#[test]
fn ac_phase_units_apply_to_mc_crossings_campaigns_and_extracted_corners() {
    let c = Case::new();
    let rc = "RC low-pass
V1 in 0 DC 0 AC 1
R1 in out 1k
C1 out 0 159.15494309p
.ac lin 3 0.5meg 1.5meg
.meas ac ph FIND vp(out) AT=1meg
.meas ac fc WHEN vp(out)=-0.785398163
.control
set units=radians
run
.endc
.end\n";
    c.write("rc.sp", rc);
    let args = ["--netlist", "rc.sp", "--analysis", "ac"];
    let result = c.check(
        &[
            &["mc"][..],
            &args,
            &["--runs", "1", "--spec", "ph <= -1", "--min-yield", "100"],
        ]
        .concat(),
        1,
    );
    let output = std::str::from_utf8(&result.stdout).unwrap();
    let mut lines = output.lines();
    let names = lines.next().unwrap();
    let row = lines.next().unwrap();
    let column = |key| {
        let i = names.split(',').position(|name| name == key).unwrap();
        row.split(',').nth(i).unwrap().parse::<f64>().unwrap()
    };
    assert!((column("ph_mean") + std::f64::consts::FRAC_PI_4).abs() < 1e-10);
    assert!((column("fc_mean") - 1e6).abs() < 0.01);
    assert_eq!(column("spec_1_passed"), 0.);
    assert_eq!(column("yield"), 0.);

    c.write(
        "rc.sp",
        rc.replace("R1 in out 1k", ".param rr=agauss(1k,30,3)\nR1 in out {rr}"),
    );
    c.check(
        &[
            &["study", "mc"][..],
            &args,
            &[
                "--campaign",
                "mc",
                "--runs",
                "3",
                "--seed",
                "1",
                "--threads",
                "1",
            ],
        ]
        .concat(),
        0,
    );
    let campaign = json::parse(std::str::from_utf8(&c.bytes("mc/report.json")).unwrap());
    let mean = campaign["points"].array()[0]["metrics"].array()[0]["mean"].number();
    assert!((mean + std::f64::consts::FRAC_PI_4).abs() < 0.03);
    let out = c.check(
        &[
            &["study", "corner"][..],
            &args,
            &["--extract", "wcc", "--spec", "ph < -1"],
        ]
        .concat(),
        0,
    );
    let corner = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let worst = &corner["results"].array()[0];
    assert!((worst["value"].number() + 0.97_f64.atan()).abs() < 1e-10);
    assert!(worst["g"].number() > 0.);
}

#[test]
fn dc_temp_reports_final_probe_bias_and_preserves_the_study_join() {
    let f = Case::new();
    let deck = include_str!("../../../../tests/fixtures/issues/1060/dctemp.sp");
    f.write("curve.sp", deck);
    f.write("bias.sp", deck.replace(".dc temp -40 125 55", ".op"));
    let expected = |temp: f64| 1. / (2. + 0.001 * (temp - 27.));
    f.check(
        &[
            "study",
            "mc",
            "--analysis",
            "dc",
            "--netlist",
            "curve.sp",
            "--probe",
            "v(out)",
            "--runs",
            "1",
            "--seed",
            "1",
            "--campaign",
            "mc",
        ],
        0,
    );
    let mc = json::parse(std::str::from_utf8(&f.bytes("mc/report.json")).unwrap());
    let p = &mc["points"].array()[0];
    assert_eq!(p["temperature"].number(), 125.);
    assert!((p["metrics"].array()[0]["mean"].number() - expected(125.)).abs() < 1e-12);
    assert!(String::from_utf8_lossy(&f.bytes("mc/report.csv")).contains("0,\"default\",125,"));

    let tests = ["curve", "bias"].map(|name| {
        format!(
            r#"{{"name":"{name}","netlist":"{name}.sp","analysis":"dc",
        "capture":["v(out)"],"calc":[{{"name":"bias","op":"last","input":"v(out)"}}]}}"#
        )
    });
    let specs = r#"{"name":"hot","test":"curve","calc":"v(out)","min":0},
        {"name":"cold","test":"bias","calc":"bias","min":0}"#;
    let study = manifest(&tests.join(","), specs, 1).replace(r#""temps":[]"#, r#""temps":[-40]"#);
    let initial = f.run(&study, "out", 0);
    let again = f.check(&["study", "report", "out", "--json"], 0);
    let doc = json::parse(std::str::from_utf8(&again.stdout).unwrap());
    for report in [&initial, &doc["summary"]] {
        let p = &report["points"].array()[0];
        assert_eq!(p["coordinate"]["temp"].number(), -40.);
        assert_eq!(p["specs"].array()[0]["sample_temp"].number(), 125.);
        let metrics = p["metrics"].array();
        assert_eq!(metrics[0]["sample_temp"].number(), 125.);
        assert!((metrics[0]["mean"].number() - expected(125.)).abs() < 1e-12);
        assert!((metrics[1]["mean"].number() - expected(-40.)).abs() < 1e-12);
    }
    let rows = doc["runs"].array()[0]["table"]["rows"].array();
    assert_eq!(rows[0].at(2), 125.);
    assert_eq!(rows[1].at(2), -40.);
}

#[test]
fn optional_crossing_counts_as_unresolved_without_reducing_joint_yield() {
    let f = Case::new();
    let deck = include_str!("../../../../tests/fixtures/issues/1062/div.sp");
    f.write("div.sp", deck);
    let test = r#"{"name":"div","analysis":"tran","netlist":"div.sp",
        "capture":[{"name":"pk","kind":"measure"},{"name":"t5","kind":"measure"}],
        "calc":[{"name":"delay","op":"value","input":"t5"}]}"#;
    let limit = r#"{"name":"peak","test":"div","calc":"pk","min":0.4}"#;
    let study = manifest(test, limit, 100).replace(r#""seed":7"#, r#""seed":1"#);
    let initial = f.run(&study, "out", 5);
    let p = &initial["points"].array()[0];
    assert_eq!(p["unresolved"].number(), 44.);
    assert_eq!(p["passed"].number(), 100.);
    assert_eq!(p["joint_yield"].number(), 1.);
    assert_eq!(initial["overall"]["joint_yield"].number(), 1.);
    f.write(
        "limits.json",
        r#"[{"name":"edge","test":"div","calc":"delay","min":0}]"#,
    );
    let rescore = f.check(&["study", "report", "out", "--specs", "limits.json"], 5);
    let report = json::parse(std::str::from_utf8(&rescore.stdout).unwrap());
    assert_eq!(report["overall"]["passed"].number(), 56.);
    assert_eq!(
        report["overall"]["specs"].array()[0]["unresolved"].number(),
        44.
    );

    // At 27 C more crossings are absent, but all peaks pass. Only the
    // colder point violates the upper limit.
    f.write("div.sp", deck.replace("0.05*z)}", "0.05*z)} tc1=1m"));
    let grid = study
        .replace(r#""temps":[]"#, r#""temps":[-40,27]"#)
        .replace(r#""min":0.4"#, r#""min":0.4,"max":0.53"#);
    let report = f.run(&grid, "grid", 1);
    assert_eq!(report["overall"]["worst_point"].number(), 0.);
    assert_eq!(report["points"].array()[0]["passed"].number(), 86.);
    assert_eq!(report["points"].array()[1]["passed"].number(), 100.);
}

#[test]
fn study_preserves_marginal_results_when_another_calculator_is_unresolved() {
    let f = Case::new();
    f.write("a.sp", DECK.replace(".end\n", "Vnull off 0 0\n.end\n"));
    let test = r#"{"name":"bias","analysis":"dc","netlist":"a.sp","capture":["v(out)","v(off)"],"calc":[{"name":"gain","op":"db","input":"v(off)"}]}"#;
    let limits = r#"{"name":"band","test":"bias","calc":"v(out)","min":0.1},
        {"name":"low","test":"bias","calc":"v(out)","max":0.1},
        {"name":"gain","test":"bias","calc":"gain","min":0}"#;
    f.write("study.json", manifest(test, limits, 5));
    for args in [
        &["study", "run", "study.json", "--out", "out", "--json"][..],
        &["study", "report", "out", "--json"],
    ] {
        let output = f.check(args, 1);
        let doc = json::parse(std::str::from_utf8(&output.stdout).unwrap());
        let rows = doc["runs"].array()[0]["table"]["rows"].array();
        assert_eq!(rows[0].array()[7].number(), 5.);
        assert_eq!(rows[0].array()[17].number(), 1.);
        assert_eq!(rows[0].array()[20].string(), "PASS");
        assert_eq!(rows[1].array()[20].string(), "FAIL");
        assert_eq!(rows[2].array()[20].string(), "INCONCLUSIVE");
        assert_eq!(doc["summary"]["overall"]["joint_yield"].number(), 0.);
    }
}

#[test]
fn m46_failed_trials_never_inflate_cpk_or_yield() {
    let f = Case::new();
    let deck = "quarter
Vdraw draw 0 {agauss(0.5,1,1)}
Rcheck draw draw r='1k*(v(draw)+1.5)'
.subckt cell in out
Ra in out 1k
Rb out 0 2k
.ends
Xdut draw out cell
.end
";
    f.write("a.sp", deck);
    let test = r#"{"name":"bias","analysis":"dc","netlist":"a.sp","capture":["v(out)"],"calc":[]}"#;
    let limit = r#"{"name":"x","test":"bias","calc":"v(out)","min":-10}"#;
    let initial = f.run(&manifest(test, limit, 16), "out", 5);
    assert_eq!(initial["overall"]["passed"].number(), 15.);
    assert_eq!(initial["points"].array()[0]["solver_failed"].number(), 1.);
    let replay = f.check(
        &[
            "study", "replay", "out", "--test", "bias", "--point", "0", "--run", "1",
        ],
        0,
    );
    assert!(String::from_utf8_lossy(&replay.stdout).contains("SolverFailed"));
    // Inject an unresolved binary64 in the otherwise good run 0, preserving
    // valid framing and checksum. Run 1 remains a real solver failure.
    let path = "out/tests/bias/trials.zlg";
    let mut ledger = f.bytes(path);
    let start = 40 + 46 + 3;
    ledger[start..start + 8].copy_from_slice(&f64::NAN.to_le_bytes());
    let end = ledger.len() - 32;
    let digest = zams_cli::pdk_install::sha256_bytes(&ledger[40..end]);
    ledger[end..].copy_from_slice(&digest);
    f.write(path, &ledger);
    let result = f.check(&["study", "report", "out"], 5);
    let report = json::parse(std::str::from_utf8(&result.stdout).unwrap());
    assert_eq!(report["overall"]["joint_yield"].number(), 14. / 16.);
    let spec = &report["overall"]["specs"].array()[0];
    assert_eq!(spec["trials"].number(), 16.);
    assert_eq!(spec["unresolved"].number(), 2.);
    assert!(matches!(spec["cpk"], Json::Null));
    assert!(spec["cpk_reason"].string().contains("failed"));
    let mismatch = f.check(
        &[
            "study", "replay", "out", "--test", "bias", "--point", "0", "--run", "0",
        ],
        1,
    );
    assert!(String::from_utf8_lossy(&mismatch.stderr).contains("trial mismatch"));
    f.write("a.sp", deck.replace("v(draw)+1.5", "v(draw)+10"));
    let clean = f.run(&manifest(test, limit, 16), "clean", 0);
    let st = &clean["overall"]["specs"].array()[0];
    let expected = (st["mean"].number() + 10.) / (3. * st["sigma"].number() * (16f64 / 15.).sqrt());
    assert!((st["cpk"].number() - expected).abs() < 1e-12);
    f.write("a.sp", deck.replace("{agauss(0.5,1,1)}", "1"));
    for (n, reason) in [(1, "n < 2"), (3, "zero variance")] {
        let r = f.run(&manifest(test, limit, n), &n.to_string(), 0);
        let spec = &r["overall"]["specs"].array()[0];
        assert!(matches!(spec["cpk"], Json::Null));
        assert_eq!(spec["cpk_reason"].string(), reason);
    }
}

#[test]
fn issue_1176_gain_index_selects_a_complex_sample_on_run_and_report() {
    let f = Case::new();
    f.write(
        "rc.sp",
        include_str!("../../../../tests/fixtures/issues/1176/rc.sp"),
    );
    let study = include_str!("../../../../tests/fixtures/issues/1176/study.json");
    let initial = f.run(study, "out", 1);
    let report = f.check(&["study", "report", "out"], 1);
    for doc in [
        initial,
        json::parse(std::str::from_utf8(&report.stdout).unwrap()),
    ] {
        let metrics = doc["points"].array()[0]["metrics"].array();
        assert!((metrics[1]["mean"].number() + 0.00017).abs() < 0.00001);
        assert!((metrics[2]["mean"].number() - 0.99998).abs() < 0.00001);
        assert!(metrics[3]["mean"].number() < -35.);
    }

    // At index 1, value selects the first imaginary word. Gain uses the
    // second pair, which is neither the first nor the last sample.
    let three = study
        .replace(
            r#""probe":"v(out)""#,
            r#""probe":"v(out)","grid":[1000,100000,10000000]"#,
        )
        .replace(r#""index":0"#, r#""index":1"#);
    let doc = f.run(&three, "middle", 1);
    let metrics = doc["points"].array()[0]["metrics"].array();
    assert!((metrics[0]["mean"].number() + 0.00628).abs() < 0.0001);
    assert!((metrics[1]["mean"].number() + 1.445).abs() < 0.02);
    assert!((metrics[2]["mean"].number() - 0.847).abs() < 0.003);
    for op in ["db", "magnitude", "mean", "max", "min", "last"] {
        let index = if matches!(op, "db" | "magnitude") {
            3
        } else {
            1
        };
        let bad = three.replace(
            r#""op":"db","input":"h","index":1"#,
            &format!(r#""op":"{op}","input":"h","index":{index}"#),
        );
        f.write("study.json", bad);
        let err = f.check(&["study", "run", "study.json", "--out", "bad"], 3);
        assert!(String::from_utf8_lossy(&err.stderr).contains("index"));
        assert!(!f.0.join("bad").exists());
    }
}

#[test]
fn issue_1176_real_gain_uses_the_absolute_value_at_the_index() {
    let f = Case::new();
    let deck = include_str!("../../../../tests/fixtures/issues/1190/d.sp")
        .replace("Vin 0 1 0.5 V2 0 10 5", "Vin -1 2 1");
    f.write("d.sp", deck);
    for (op, expected) in [("magnitude", 0.5), ("db", 20. * 0.5_f64.log10())] {
        let study = include_str!("../../../../tests/fixtures/issues/1190/s.json")
            .replace(r#""op":"max""#, &format!(r#""op":"{op}","index":0"#));
        let doc = f.run(&study, op, 0);
        let metric = &doc["points"].array()[0]["metrics"].array()[0];
        assert!((metric["mean"].number() - expected).abs() < 1e-12);
    }
}

#[test]
fn issue_1190_nested_dc_requires_an_explicit_outer_step() {
    let f = Case::new();
    let deck = include_str!("../../../../tests/fixtures/issues/1190/d.sp");
    let study = include_str!("../../../../tests/fixtures/issues/1190/s.json");
    f.write("d.sp", deck);
    for kind in ["levels", "scalar"] {
        f.write("s.json", study.replace("levels", kind));
        let err = f.check(&["study", "run", "s.json", "--out", "out"], 3);
        let message = String::from_utf8(err.stderr).unwrap();
        assert!(
            message.contains("single sweep axis") && message.contains(".step"),
            "{message}"
        );
        assert!(!f.0.join("out").exists());
    }
    f.write("d.sp", deck.replace(" V2 0 10 5", "\n.step V2 0 10 5"));
    let report = f.run(study, "out", 1);
    let peaks: Vec<_> = report["points"]
        .array()
        .iter()
        .map(|p| p["metrics"].array()[0]["mean"].number())
        .collect();
    assert_eq!(peaks, [0.5, 3., 5.5]);
}

#[test]
fn settling_uses_the_last_band_entry_on_both_sides_of_a_jump() {
    let f = Case::new();
    let plan = manifest(
        r#"{"name":"t","netlist":"step.sp","analysis":"tran",
            "capture":[{"name":"s","kind":"settling","probe":"v(out)","initial":0,"final":1,"bits":3}],
            "calc":[{"name":"ts","input":"s","op":"settling"}]}"#,
        r#"{"name":"ts","test":"t","calc":"ts","max":1e-7}"#,
        1,
    );
    for (name, edge, expected_ns) in [
        ("jump", "600n 0.93 600n 1", 600.),
        ("deep", "600n 0.90 600n 1", 600.),
        ("ramp", "600n 0.93 601n 1", 600. + (0.9375 - 0.93) / 0.07),
    ] {
        f.write(
            "step.sp",
            format!(
                "sag
V1 out 0 PWL(0 0 10n 1 500n 1 {edge})
Xdut out cell
.subckt cell o
Rl o 0 1meg
.ends
.tran 20n 1u
.end"
            ),
        );
        let report = f.run(&plan, name, 1);
        let spec = &report["overall"]["specs"].array()[0];
        assert_eq!(spec["yield"].number(), 0.);
        assert!(
            (spec["mean"].number() * 1e9 - expected_ns).abs() < 1e-8,
            "{spec:?}"
        );
    }
}

#[test]
fn m46_calculator_oracles_and_refusals() {
    let f = Case::new();
    f.write("tone.sp", tone());
    let spectrum=SPECTRUM.replace(r#""window":"rect"}"#,r#""window":"rect"},{"name":"noise","op":"sndr","bin":61},{"name":"spur","op":"sfdr","bin":61},{"name":"bits","op":"enob","bin":61}"#);
    let specs = ["hd", "noise", "spur", "bits"]
        .map(|calc| format!(r#"{{"name":"{calc}","test":"tone","calc":"{calc}","min":-100}}"#));
    let s = manifest(&spectrum, &specs.join(","), 1);
    let r = f.run(&s, "tones", 0);
    for (spec, expected) in
        r["overall"]["specs"]
            .array()
            .iter()
            .zip([-60., 60., 60., (60. - 1.76) / 6.02])
    {
        assert!((spec["mean"].number() - expected).abs() < 1e-6, "{spec:?}");
    }
    for bad in [
        s.replace(":61", ":60"),
        s.replace(":61", ":61.125"),
        s.replace(":61", ":3").replace("rect", "bh4"),
    ] {
        f.write("study.json", bad);
        f.check(&["study", "run", "study.json", "--out", "invalid"], 3);
    }
    f.write(
        "a.sp",
        "bow
.subckt cell in out
Ra in out 1k
.ends
Xdut in z cell
Rz z 0 1k
Vin in 0 0
Blevel out 0 V=v(in)+0.1*v(in)*(3-v(in))
.dc Vin 0 3 1
.end
",
    );
    let ladder = r#"{"name":"dac","analysis":"dc","netlist":"a.sp","capture":[{"kind":"levels","probe":"v(out)"}],"calc":[{"name":"ep","op":"inl","bits":2},{"name":"bf","op":"inl","bits":2,"fit":"best-fit"},{"name":"dn","op":"dnl","bits":2}]}"#;
    let limits = ["ep", "bf", "dn"]
        .map(|c| format!(r#"{{"name":"{c}","test":"dac","calc":"{c}","max":1}}"#));
    let r = f.run(&manifest(ladder, &limits.join(","), 1), "ladder", 0);
    for (spec, expected) in r["overall"]["specs"].array().iter().zip([0.2, 0.1, 0.2]) {
        assert!((spec["mean"].number() - expected).abs() < 1e-9, "{spec:?}");
    }
    f.write(
        "gain.sp",
        "gain
.subckt cell out
Ra out 0 1k
.ends
Xdut out cell
Vp p 0 DC 0 AC 1
Vn n 0 0
Vdd dd 0 1
E1 a 0 p 0 1.005
E2 b a n 0 -0.995
E3 out b dd 0 0.001
.ac lin 2 100 200
.end
",
    );
    for (op, drives, db) in [("cmrr", "Vp,Vn", 40.), ("psrr", "Vdd,Vp,Vn", 60.)] {
        let test = format!(
            r#"{{"name":"amp","analysis":"ac","netlist":"gain.sp","capture":[{{"kind":"{op}","probe":"v(out)","drives":"{drives}"}}],"calc":[{{"op":"{op}","name":"db"}}]}}"#
        );
        let spec = r#"{"name":"rejection","test":"amp","calc":"db","min":1}"#;
        let r = f.run(&manifest(&test, spec, 1), op, 0);
        assert!((r["overall"]["specs"].array()[0]["mean"].number() - db).abs() < 1e-9);
    }
    f.write(
        "step.sp",
        "step
.subckt cell in
R1 in 0 1k
.ends
Xdut in cell
V1 in 0 PWL(0 0 10n 1 92n 1 94n 0.8 98n 1)
.tran 1n 100n
.end
",
    );
    let settling = r#"{"name":"step","analysis":"tran","netlist":"step.sp","capture":[{"kind":"settling","probe":"v(in)","bits":3,"initial":0,"final":1}],"calc":[]}"#;
    let r = f.run(
        &manifest(
            settling,
            r#"{"name":"time","test":"step","calc":"v(in)","max":1}"#,
            1,
        ),
        "late",
        5,
    );
    assert_eq!(r["points"].array()[0]["unresolved"].number(), 1.);
    f.write("a.sp", DECK);
    let mask = r#"{"name":"psd","analysis":"noise","netlist":"a.sp","capture":[{"kind":"psd","probe":"output_psd","unit":"V^2/Hz"}],"calc":[{"name":"margin","op":"mask","unit":"V^2/Hz","mask":[[100,-150],[150,-160],[200,-150]]}]}"#;
    let src = manifest(
        mask,
        r#"{"name":"noise","test":"psd","calc":"margin","min":0}"#,
        1,
    );
    f.run(&src, "mask", 0);
    assert_eq!(records(&f.ledgers("mask", "psd")[1])[0][47], 3);
    let before = f.ledgers("mask", "psd");
    f.write("study.json", src.replace("[150,-160],", ""));
    for _ in 0..2 {
        let out = f.check(
            &["study", "run", "study.json", "--out", "mask", "--resume"],
            0,
        );
        assert!(String::from_utf8_lossy(&out.stderr).contains("solved_chunks=0 spot_checks=0"));
        assert_eq!(before, f.ledgers("mask", "psd"));
    }
    f.write("study.json", src.replace("[100,", "[101,"));
    f.check(&["study", "run", "study.json", "--out", "gap"], 3);
}

#[test]
fn m46_psf_keywords_in_labels_and_titles_round_trip() {
    let f = Case::new();
    let psf = r#"HEADER
"title" "tb_STRUCTURE PSF-XL"
TYPE
"real" FLOAT DOUBLE
SWEEP
"time" "real"
TRACE
"v(xSTRUCT.a)" "real"
"v(PSF-XL)" "real"
"PSFXL" "real"
VALUE
"time" 0
"v(xSTRUCT.a)" 1
"v(PSF-XL)" 2
"PSFXL" 3
END
"#;
    f.write("in.psf", psf);
    f.check(&["wave", "import", "in.psf", "--out", "in.zwf"], 0);
    f.check(
        &[
            "wave", "export", "in.zwf", "--format", "psfascii", "--out", "out.psf",
        ],
        0,
    );
    f.check(&["wave", "import", "out.psf", "--out", "out.zwf"], 0);
    assert_eq!(f.bytes("in.zwf"), f.bytes("out.zwf"));
    for keyword in ["PSF-XL", "PSFXL", r#""PSFversion" "PSF-XL""#] {
        f.write(
            "in.psf",
            psf.replace("HEADER", &format!("HEADER\n{keyword}")),
        );
        let bad = f.invoke(&["wave", "import", "in.psf", "--out", "bad.zwf"]);
        assert!(!bad.status.success() && String::from_utf8_lossy(&bad.stderr).contains("PSF-XL"));
    }
}

#[test]
fn m46_raw_psf_hostile_round_trip() {
    let f = Case::new();
    let header=b"Title: words\nPlotname: AC\nFlags: complex\nNo. Variables: 2\nNo. Points: 2\nVariables:\n0 frequency frequency\n1 v(out) voltage\nBinary:\n";
    let words = [
        0.,
        -0.,
        f64::from_bits(1),
        -f64::from_bits(1),
        1.,
        0.,
        f64::from_le_bytes(*b"Binary:\n"),
        f64::from_le_bytes(*b"Title: x"),
    ];
    let mut raw = header.to_vec();
    raw.extend(words.iter().flat_map(|x| x.to_le_bytes()));
    let import = ["wave", "import", "a.raw", "--out", "a.zwf"];
    for n in 0..raw.len() {
        f.write("a.raw", &raw[..n]);
        assert!(!f.invoke(&import).status.success(), "prefix {n}");
        assert!(!f.0.join("a.zwf").exists());
    }
    let ascii=b"Title: tran\nFlags: real\nNo. Variables: 2\nNo. Points: 2\nVariables:\n0 time time\n1 x voltage\nValues:\n0 0\n -0\n1 1\n 5e-324\n";
    raw.extend(ascii);
    f.write("a.raw", raw);
    f.check(&import, 3);
    assert!(!f.0.join("a.zwf").exists());
    f.check(&[&import[..], &["--plot", "0"]].concat(), 0);
    f.check(
        &[
            "wave", "export", "a.zwf", "--format", "psfascii", "--out", "a.psf",
        ],
        0,
    );
    f.check(&["wave", "import", "a.psf", "--out", "b.zwf"], 0);
    assert_eq!(f.bytes("a.zwf"), f.bytes("b.zwf"));
    let mut r = Reader::open(fs::File::open(f.0.join("b.zwf")).unwrap()).unwrap();
    assert_eq!(&r.labels()[2..], ["real(v(out))", "imag(v(out))"]);
    for i in 0..4 {
        for (j, v) in r.samples(i, 0..2).unwrap().iter().enumerate() {
            assert_eq!(v.to_bits(), words[4 * j + i].to_bits())
        }
    }
    f.check(
        &["wave", "import", "a.raw", "--out", "b.zwf", "--plot", "1"],
        0,
    );
    let mut r = Reader::open(fs::File::open(f.0.join("b.zwf")).unwrap()).unwrap();
    assert_eq!(r.labels(), ["time_s", "x"]);
    assert_eq!(
        r.samples(1, 0..2)
            .unwrap()
            .iter()
            .map(|x| x.to_bits())
            .collect::<Vec<_>>(),
        [(-0.0f64).to_bits(), 1]
    );
    let grouped = b"HEADER\nTYPE\n\"s\" FLOAT DOUBLE PROP(\n\"units\" \"s\"\n)\n\"z\" COMPLEX DOUBLE\nSWEEP\n\"time\" \"s\"\nTRACE\n\"V\" GROUP 2\n\"a\" \"s\"\n\"b\" \"z\"\nVALUE\n\"time\" 0\n\"V\"\n-0\n(5e-324 -0)\nEND\n";
    f.write("a.raw", grouped);
    f.check(&import, 0);
    let mut group = Reader::open(fs::File::open(f.0.join("a.zwf")).unwrap()).unwrap();
    assert_eq!(group.labels(), ["time_s", "a", "real(b)", "imag(b)"]);
    assert_eq!(group.samples(2, 0..1).unwrap()[0].to_bits(), 1);
    let valid = f.bytes("a.zwf");
    for bytes in [ascii.as_slice(), grouped.as_slice()] {
        for n in 0..bytes.len() {
            f.write("a.raw", &bytes[..n]);
            assert!(!f.invoke(&import).status.success(), "prefix {n}");
        }
        assert_eq!(f.bytes("a.zwf"), valid);
    }
    for (data, reason) in [
        ("PSF-XL\n".into(), "PSF-XL"),
        ("HEADER\nTYPE\n\"t\" STRUCT (\n".into(), "STRUCT"),
        ("\0\u{1}\u{2}".into(), "binary PSF"),
        (
            String::from_utf8_lossy(ascii).replace("real", "real fastaccess"),
            "fastaccess",
        ),
        (
            String::from_utf8_lossy(ascii).replace("Points: 2", "Points: 18446744073709551615"),
            "256 MiB",
        ),
    ] {
        f.write("a.raw", data);
        let result = f.invoke(&import);
        assert!(
            !result.status.success() && String::from_utf8_lossy(&result.stderr).contains(reason),
            "{result:?}"
        );
        assert_eq!(valid, f.bytes("a.zwf"));
    }
}

#[test]
fn study_assertions_reduce_joint_yield_on_run_resume_and_report() {
    let f = Case::new();
    f.write(
        "a.sp",
        DECK.replace(".end\n", ".assert v(in) max=0.5\n.end\n"),
    );
    let test = r#"{"name":"bias","analysis":"dc","netlist":"a.sp","capture":["v(out)"],"calc":[]}"#;
    let limit = r#"{"name":"x","test":"bias","calc":"v(out)","min":-10}"#;
    let initial = f.run(&manifest(test, limit, 4), "out", 1);
    let resumed = f.check(
        &["study", "run", "study.json", "--out", "out", "--resume"],
        1,
    );
    let replay = f.check(&["study", "report", "out"], 1);
    for doc in [
        initial,
        json::parse(std::str::from_utf8(&resumed.stdout).unwrap()),
        json::parse(std::str::from_utf8(&replay.stdout).unwrap()),
    ] {
        assert_eq!(doc["overall"]["joint_yield"].number(), 0.);
        assert_eq!(doc["points"].array()[0]["solver_failed"].number(), 0.);
    }
}

#[test]
fn transient_assertions_match_across_study_workers() {
    let f = Case::new();
    f.write(
        "a.sp",
        DECK.replace(".end\n", ".assert v(out) max=0.5\n.end\n"),
    );
    let test =
        r#"{"name":"swing","analysis":"tran","netlist":"a.sp","capture":["v(out)"],"calc":[]}"#;
    let limit = r#"{"name":"positive","test":"swing","calc":"v(out)","min":0}"#;
    // Exercise twelve chunks and a partial final chunk. Padding must never
    // enter the checks or the joint yield denominator.
    const RUNS: usize = 193;
    f.write("study.json", manifest(test, limit, RUNS));
    let mut baseline = None;
    for threads in ["1", "4", "12"] {
        let out = f.check(
            &[
                "study",
                "run",
                "study.json",
                "--out",
                threads,
                "--threads",
                threads,
                "--json",
            ],
            1,
        );
        let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(doc["status"].string(), "FAIL");
        let checks = doc["checks"].array();
        let mut failed = Vec::new();
        for check in checks {
            assert_eq!(check["status"].string(), "FAIL");
            if check["kind"].string() == "assert" {
                assert!(check["name"].string().contains("swing"));
                failed.push(check["point"].number() as usize);
            }
        }
        assert_eq!(checks.len(), failed.len() + 1);
        assert!(!failed.is_empty() && failed.len() < RUNS);
        assert!(failed.windows(2).all(|p| p[0] < p[1]));
        assert!(failed.last().unwrap() < &RUNS);
        let overall = &doc["summary"]["overall"];
        assert_eq!(
            overall["joint_yield"].number(),
            (RUNS - failed.len()) as f64 / RUNS as f64
        );
        let result = (failed, f.bytes(&format!("{threads}/report.json")));
        assert_eq!(&result, baseline.get_or_insert_with(|| result.clone()));
    }
}

const CHAIN: &str = r#"
{"name":"load","analysis":"dc","netlist":"load.sp",
 "params":{"Vref":{"from_test":"bias","calc":"v_bias"}},
 "capture":["v(copy)"],"calc":[{"name":"output","op":"value"}]},
{"name":"bias","analysis":"dc","netlist":"bias.sp",
 "capture":["v(out)"],"calc":[{"name":"v_bias","op":"value"}]}"#;

fn chain_decks(f: &Case, deck: &str) {
    f.write("bias.sp", deck);
    f.write(
        "load.sp",
        deck.replace("Vdd vdd 0 1", ".param vref=9\nVcopy copy 0 {2*vref}"),
    );
}

#[test]
fn from_test_joins_corners_and_temperatures_and_invalidates_resume() {
    let f = Case::new();
    let divider = DECK
        .replace("{agauss(1000,10,1)}", "1k")
        .replace("{agauss(1000,20,1)}", "1k")
        .replace("DC 1 AC", "DC {supply+temp} AC");
    chain_decks(&f, &divider);
    f.write("lo.sp", ".param supply=2\n");
    f.write("hi.sp", ".param supply=4\n");
    let study = manifest(CHAIN, "", 1)
        .replace(r#""corners":[]"#, r#""corners":["lo=lo.sp","hi=hi.sp"]"#)
        .replace(r#""temps":[]"#, r#""temps":[10,20]"#);
    let report = f.run(&study, "out", 0);
    assert_eq!(report["dependencies"].array()[0]["param"].string(), "vref");
    assert_eq!(report["points"].array().len(), 4);
    for point in report["points"].array() {
        let c = &point["coordinate"];
        let supply = if c["corner"].string() == "lo" { 2. } else { 4. };
        let expected = supply + c["temp"].number();
        let metrics = point["metrics"].array();
        assert_eq!(metrics[0]["mean"].number(), expected / 2.);
        assert_eq!(metrics[1]["mean"].number(), expected);
    }
    let old = f.ledgers("out", "load");
    let resume = ["study", "run", "study.json", "--out", "out", "--resume"];
    f.check(&resume, 0);
    assert_eq!(old, f.ledgers("out", "load"));
    f.write(
        "study.json",
        study.replace(r#""v_bias","op":"value""#, r#""v_bias","op":"db""#),
    );
    f.check(&["study", "report", "out"], 3);
    f.check(&resume, 0);
    assert_ne!(old[1], f.ledgers("out", "load")[1]);
    f.check(
        &[
            "study", "replay", "out", "--test", "load", "--point", "2", "--run", "0",
        ],
        0,
    );
}

#[test]
fn from_test_uses_each_monte_carlo_draw_across_chunks() {
    let f = Case::new();
    chain_decks(&f, DECK);
    f.write("study.json", manifest(CHAIN, "", 19));
    f.check(
        &[
            "study",
            "run",
            "study.json",
            "--out",
            "out",
            "--threads",
            "2",
        ],
        0,
    );
    let words = |name| {
        records(&f.ledgers("out", name)[1])
            .into_iter()
            .flat_map(|frame| {
                frame[46..frame.len() - 32]
                    .as_chunks::<11>()
                    .0
                    .iter()
                    .map(|row| {
                        assert_eq!(&row[..3], &[0, 1, 0]);
                        f64::from_le_bytes(row[3..].try_into().unwrap())
                    })
                    .collect::<Vec<_>>()
            })
            .take(19)
            .collect::<Vec<_>>()
    };
    let bias = words("bias");
    assert_eq!(bias.len(), 19);
    assert_ne!(bias[0], bias[1]);
    assert_eq!(
        words("load"),
        bias.iter().map(|x| 2. * x).collect::<Vec<_>>()
    );
    f.check(
        &[
            "study", "replay", "out", "--test", "load", "--point", "0", "--run", "17",
        ],
        0,
    );
}

#[test]
fn from_test_unresolved_scalar_blocks_downstream() {
    let f = Case::new();
    chain_decks(&f, &DECK.replace("DC 1 AC", "DC 0 AC"));
    let study = manifest(
        &CHAIN.replace(r#""v_bias","op":"value""#, r#""v_bias","op":"db""#),
        "",
        2,
    );
    let report = f.run(&study, "out", 5);
    assert_eq!(report["points"].array()[0]["solver_failed"].number(), 2.);
    let replay = f.check(
        &[
            "study", "replay", "out", "--test", "load", "--point", "0", "--run", "1",
        ],
        0,
    );
    assert!(String::from_utf8_lossy(&replay.stdout).contains("unresolved from_test"));
}

#[test]
fn from_test_invalid_graph_and_schema_fail_before_campaign_creation() {
    let f = Case::new();
    chain_decks(&f, DECK);
    for invalid in [
        CHAIN.replace(
            r#""name":"bias""#,
            r#""name":"bias","params":{"x":{"from_test":"load","calc":"output"}}"#,
        ),
        CHAIN.replace(r#""from_test":"bias""#, r#""from_test":"load""#),
        CHAIN.replace(r#""from_test":"bias""#, r#""from_test":"missing""#),
        CHAIN.replace(r#""calc":"v_bias""#, r#""calc":"missing""#),
        CHAIN.replace("Vref", "1bad"),
        CHAIN.replace("Vref", "bad-name"),
        CHAIN.replace("Vref", ""),
        CHAIN.replace("Vref", &"x".repeat(129)),
        CHAIN.replace(
            r#""Vref":"#,
            r#""vref":{"from_test":"bias","calc":"v_bias"},"Vref":"#,
        ),
        CHAIN.replace(
            r#""Vref":"#,
            r#""Vref":{"from_test":"bias","calc":"v_bias"},"Vref":"#,
        ),
        CHAIN.replace(r#""calc":"v_bias""#, r#""calc":"v_bias","extra":1"#),
        CHAIN.replace(r#","calc":"v_bias""#, ""),
    ] {
        f.write("study.json", manifest(&invalid, "", 2));
        f.check(&["study", "run", "study.json", "--out", "out"], 3);
        assert!(!f.0.join("out").exists());
    }
}

fn chained(analysis: &str, capture: &str, binding: &str) -> String {
    let calc = if capture == r#""v(out)""# {
        r#","calc":[{"name":"y","op":"value"}]"#
    } else {
        ""
    };
    manifest(
        &format!(
            r#"{{"name":"bias","analysis":"dc","netlist":"bias.sp",
 "capture":["v(out)"],"calc":[{{"name":"v_bias","op":"value"}}]}},
{{"name":"load","analysis":"{analysis}","netlist":"load.sp",
 "params":{{{binding}}},"capture":[{capture}]{calc}}}"#
        ),
        "",
        1,
    )
}

// A 4 V supply across equal resistors makes the upstream result exactly 2 V.
const BIAS: &str = "bias
.subckt cell in out
Ra in out 1k
Rb out 0 1k
.ends
Vin in 0 4
Xdut in out cell
.end
";
const CELL: &str = ".subckt cell a
Rz a 0 1k
.ends
Vz z 0 1
Xdut z cell
";
const VREF: &str = r#""vref":{"from_test":"bias","calc":"v_bias"}"#;
const REPLAY: [&str; 9] = [
    "study", "replay", "out", "--test", "load", "--point", "0", "--run", "0",
];

fn load_mean(report: &Json) -> f64 {
    let points = report["points"].array();
    assert_eq!(points[0]["solver_failed"].number(), 0.);
    points[0]["metrics"].array().last().unwrap()["mean"].number()
}

fn assert_grid_changed(f: &Case, study: &str) {
    let report = f.run(study, "out", 5);
    assert_eq!(report["points"].array()[0]["solver_failed"].number(), 1.);
    let replay = f.check(&REPLAY, 0);
    let text = String::from_utf8_lossy(&replay.stdout);
    assert!(text.contains("from_test changed capture grid"), "{text}");
}

#[test]
fn from_test_reaches_every_point_of_a_rebuilt_dc_sweep() {
    let deck = |sweep: &str| {
        format!(
            "load\n.param vref=1\n{CELL}Vin in 0 {{vref}}\nR1 in out 1k\nR2 out 0 1k\n{sweep}\n.end\n"
        )
    };
    let study = chained("dc", r#""v(out)""#, VREF);
    // The last sample has R1=3k, hence 2/4 V. The deck default gives 1/4 V.
    // A temperature sweep joins the upstream point at its first value.
    for (sweep, expected) in [(".dc R1 1k 3k 1k", 0.5), (".dc temp 27 77 25", 1.)] {
        let f = Case::new();
        f.write("bias.sp", BIAS);
        f.write("load.sp", deck(sweep));
        let got = load_mean(&f.run(&study, "out", 0));
        assert!((got - expected).abs() < 1e-9, "{sweep}: {got}");
        f.check(&REPLAY, 0);
    }
    // Moving values, length or a source axis must not reuse nominal points.
    for sweep in [
        ".dc R1 1k {2k+vref*1k} 1k",
        ".dc R1 {vref*1k} {vref*1k+1k} 1k",
        ".dc Vin 0 {vref} 1",
        ".if (vref > 1.5)\n.dc R1 1k 5k 2k\n.else\n.dc R1 1k 3k 1k\n.endif",
    ] {
        let f = Case::new();
        f.write("bias.sp", BIAS);
        f.write("load.sp", deck(sweep));
        assert_grid_changed(&f, &study);
    }
}

#[test]
fn from_test_rejects_a_changed_capture_grid() {
    let deck = |cards: &str| {
        format!("load\n.param f0=1\n{CELL}Vin in 0 DC 0 AC 1\nR1 in out 1k\nC1 out 0 1u\n{cards}\n.end\n")
    };
    let binding = r#""f0":{"from_test":"bias","calc":"v_bias"}"#;
    let ac = ".ac lin 1 {f0} {f0}";
    let noise = ".noise V(out) Vin lin 1 {f0} {f0}";
    let samples = r#"{"name":"w","kind":"samples","probe":"v(out)","n":2}"#;
    for (analysis, cards, capture) in [
        ("ac", ac, r#""v(out)""#),
        (
            "ac",
            ac,
            r#"{"name":"z","kind":"complex","probe":"v(out)"}"#,
        ),
        ("noise", noise, r#""output_psd""#),
        ("tran", ".tran {f0*1u} 10u", samples),
    ] {
        let f = Case::new();
        f.write("bias.sp", BIAS);
        f.write("load.sp", deck(cards));
        assert_grid_changed(&f, &chained(analysis, capture, binding));
    }
    // An explicit capture grid does not depend on the card.
    let f = Case::new();
    f.write("bias.sp", BIAS);
    f.write("load.sp", deck(ac));
    let fixed = r#"{"name":"z","probe":"v(out)","grid":[100]}"#;
    f.run(&chained("ac", fixed, binding), "out", 0);
    f.check(&REPLAY, 0);
    // Mask breakpoints extend the solved grid, not the card sweep.
    let f = Case::new();
    f.write("bias.sp", BIAS);
    f.write("load.sp", deck(".noise V(out) Vin lin 2 100 300"));
    let psd = r#"{"name":"p","kind":"psd","probe":"output_psd","unit":"V^2/Hz"}"#;
    let study = chained("noise", psd, binding).replace(
        &format!("[{psd}]"),
        &format!(
            r#"[{psd}],"calc":[{{"name":"m","op":"mask","unit":"V^2/Hz","mask":[[100,0],[150,0],[300,0]]}}]"#
        ),
    );
    f.run(&study, "out", 0);
    f.check(&REPLAY, 0);
}

#[test]
fn from_test_preflight_uses_the_declared_default_or_nominal() {
    let deck = |default: &str| {
        format!("load\n{default}\n{CELL}Vin in 0 1\nR1 in out {{1k/(vref-1)}}\nR2 out 0 1k\n.end\n")
    };
    let nominal = VREF.replace(r#""v_bias""#, r#""v_bias","nominal":3"#);
    // R1 is infinite at 1 and equals R2 at the upstream value of 2.
    for (default, binding) in [
        (".param vref=9", VREF),
        (".param base=4\n.param vref={2*base+1}", VREF),
        (".param vref=1", nominal.as_str()),
        ("", nominal.as_str()),
    ] {
        let f = Case::new();
        f.write("bias.sp", BIAS);
        f.write("load.sp", deck(default));
        let got = load_mean(&f.run(&chained("dc", r#""v(out)""#, binding), "out", 0));
        assert!((got - 0.5).abs() < 1e-9, "{default}: {got}");
        f.check(&REPLAY, 0);
    }
    // Without a default or nominal the preflight still falls back to 1.
    let f = Case::new();
    f.write("bias.sp", BIAS);
    f.write("load.sp", deck(""));
    f.write("study.json", chained("dc", r#""v(out)""#, VREF));
    f.check(&["study", "run", "study.json", "--out", "out"], 3);
    assert!(!f.0.join("out").exists());
}

#[test]
fn from_test_rejects_a_changed_ac_measurement_sweep() {
    let peak = r#"{"name":"pk","kind":"measure","probe":"peak"}"#;
    let binding = r#""fmax":{"from_test":"bias","calc":"v_bias"}"#;
    let run = |sweep: &str| {
        let f = Case::new();
        f.write("bias.sp", BIAS);
        f.write(
            "load.sp",
            format!(
                "load\n.param fmax=4\n{CELL}Vin in 0 DC 0 AC 1\nR1 in out 1k\nC1 out 0 1u\n{sweep}\n.meas ac peak MAX vm(out)\n.end\n"
            ),
        );
        f
    };
    // The upstream result moves the stop frequency or the point count from 4 to 2.
    for sweep in [".ac lin 2 1 {fmax}", ".ac dec {fmax} 1 1k"] {
        assert_grid_changed(&run(sweep), &chained("ac", peak, binding));
    }
    // A value that reproduces the scheduled sweep is not a change.
    let f = run(".ac lin 2 1k {fmax*0+2k}");
    f.run(&chained("ac", peak, binding), "out", 0);
    f.check(&REPLAY, 0);
}

#[test]
fn from_test_preflight_resolves_the_default_at_each_point() {
    let step = ".step param scale list 2 3\n";
    // R1 is infinite when the default of one point is used at the other.
    // The upstream result is twice the scale, so R1 is 1k/(scale+1).
    for default in [
        ".param vref={scale}",
        ".param base={2*scale}\n.param vref={base/2}",
        ".if (scale > 2)\n.param vref=3\n.else\n.param vref=2\n.endif",
        // The unused draw must not add a site missing from the bias deck.
        ".param vref={agauss(scale,0.1,1)}",
    ] {
        let f = Case::new();
        f.write(
            "bias.sp",
            BIAS.replace("Vin in 0 4", &format!("{step}Vin in 0 {{4*scale}}")),
        );
        f.write(
            "load.sp",
            format!("load\n{step}{default}\n{CELL}Vin in 0 1\nR1 in out {{1k/(vref-scale+1)}}\nR2 out 0 1k\n.end\n"),
        );
        let report = f.run(&chained("dc", r#""v(out)""#, VREF), "out", 0);
        let points = report["points"].array();
        assert_eq!(points.len(), 2, "{default}");
        for (point, expected) in points.iter().zip([0.75, 0.8]) {
            assert_eq!(point["solver_failed"].number(), 0., "{default}");
            let got = point["metrics"].array().last().unwrap()["mean"].number();
            assert!((got - expected).abs() < 1e-9, "{default}: {got}");
        }
        f.check(&REPLAY, 0);
    }
}

const TRIM_DAC: &str = "programmable divider
.param trim_code=0 rscale=1
Vdd in 0 2
Rtop in vref {1000*rscale}
Rbot vref 0 {100*(1+trim_code)}
.end
";
const TRIM_PLAN: &str = r#"{"deck":"dac.sp","analysis":"op","probe":"v(vref)",
"code_param":"trim_code","code_min":0,"code_max":31,"code_step":1,
"target":1,"tol":0.01,"search":"binary","corners":[
{"name":"tt","temp_c":27,"params":{"rscale":1}},
{"name":"ss","temp_c":85,"params":{"rscale":1.2}},
{"name":"ff","temp_c":-40,"params":{"rscale":0.8}}]}"#;

#[test]
fn trim_binary_matches_exhaustive_across_corners() {
    let c = Case::new();
    fs::create_dir(c.0.join("plans")).unwrap();
    c.write("plans/dac.sp", TRIM_DAC);
    let run = |search| {
        c.write("plans/p.json", TRIM_PLAN.replace("binary", search));
        let out = c.check(&["study", "trim", "plans/p.json", "--json"], 0);
        json::parse(std::str::from_utf8(&out.stdout).unwrap())
    };
    let binary = run("binary");
    let full = run("exhaustive");
    assert_eq!(binary["schema"].string(), "zams.result/2");
    assert_eq!(binary["status"].string(), "PASS");
    let summary = &binary["summary"]["trim_summary"];
    assert_eq!(summary["total_corners"].number(), 3.);
    assert_eq!(summary["passed_corners"].number(), 3.);
    assert!(summary["worst_abs_error"].number() < 1e-8);
    for (i, (name, code)) in [("tt", 9.), ("ss", 11.), ("ff", 7.)]
        .into_iter()
        .enumerate()
    {
        let a = &binary["summary"]["corners"].array()[i];
        let b = &full["summary"]["corners"].array()[i];
        assert_eq!(a["name"].string(), name);
        assert_eq!(a["best_code"].number(), code);
        assert_eq!(b["best_code"].number(), code);
        assert_eq!(a["measured"].number(), b["measured"].number());
        assert!(matches!(a["within_tol"], Json::True));
        assert!(matches!(a["saturated"], Json::False));
        assert!(a["evals"].number() <= 7.);
        assert_eq!(b["evals"].number(), 32.);
    }
}

#[test]
fn trim_dc_saturates_at_maximum() {
    let c = Case::new();
    c.write("dac.sp", TRIM_DAC.replace(".end", ".dc Vdd 1 2 0.1\n.end"));
    c.write(
        "p.json",
        r#"{"deck":"dac.sp","analysis":"dc","probe":"v(vref)",
    "code_param":"trim_code","code_min":0,"code_max":31,"target":1,"tol":0.01}"#,
    );
    let out = c.check(&["study", "trim", "p.json", "--json"], 1);
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(report["status"].string(), "FAIL");
    let row = &report["summary"]["corners"].array()[0];
    assert_eq!(row["name"].string(), "nominal");
    assert_eq!(row["best_code"].number(), 31.);
    assert!((row["error"].number() + 10. / 42.).abs() < 1e-8);
    assert!(matches!(row["within_tol"], Json::False));
    assert!(matches!(row["saturated"], Json::True));
    let summary = &report["summary"]["trim_summary"];
    assert_eq!(summary["failed_corners"].number(), 1.);
    assert_eq!(summary["saturated_corners"].number(), 1.);
}

#[test]
fn trim_rejects_bad_plans_and_usage() {
    let c = Case::new();
    c.write("dac.sp", TRIM_DAC);
    for (from, to) in [
        ("{", r#"{"unknown":0,"#),
        ("{", r#"{"tol":1,"#),
        ("trim_code", "bad-name"),
        ("code_min\":0", "code_min\":32"),
        ("code_step\":1", "code_step\":0"),
        ("code_max\":31", "code_max\":4096"),
        ("ss\",", "tt\","),
        ("rscale", "TRIM_CODE"),
        ("rscale", "bad-key"),
        ("vref", "missing"),
        ("dac.sp", "missing.sp"),
    ] {
        c.write("p.json", TRIM_PLAN.replacen(from, to, 1));
        c.check(&["study", "trim", "p.json", "--json"], 3);
    }
    c.check(&["study", "trim"], 2);
    c.check(&["study", "trim", "--json"], 2);
    c.check(&["study", "trim", "--oops"], 2);
    c.check(&["study", "trim", "p.json", "--oops"], 2);
    c.check(&["study", "trim", "."], 3);
    fs::File::create(c.0.join("big"))
        .unwrap()
        .set_len((16 << 20) + 1)
        .unwrap();
    c.check(&["study", "trim", "big"], 3);
    #[cfg(unix)]
    {
        assert!(Command::new("mkfifo")
            .arg(c.0.join("pipe"))
            .status()
            .unwrap()
            .success());
        c.check(&["study", "trim", "pipe"], 3);
    }
}

#[test]
fn trim_mixed_result_keeps_later_corners_and_is_repeatable() {
    let c = Case::new();
    c.write("dac.sp", TRIM_DAC);
    c.write(
        "p.json",
        TRIM_PLAN.replace(r#""code_max":31"#, r#""code_max":10"#),
    );
    let args = ["study", "trim", "p.json", "--json"];
    let out = c.check(&args, 1);
    assert_eq!(out.stdout, c.check(&args, 1).stdout);
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let summary = &report["summary"]["trim_summary"];
    assert_eq!(summary["passed_corners"].number(), 2.);
    assert_eq!(summary["failed_corners"].number(), 1.);
    assert_eq!(summary["saturated_corners"].number(), 1.);
    assert!((summary["worst_abs_error"].number() - 1. / 23.).abs() < 1e-8);
    let table = c.check(&["study", "trim", "p.json"], 1);
    let text = std::str::from_utf8(&table.stdout).unwrap();
    assert!(text.contains("ss\t10\t") && text.contains("ff\t7\t"));
}

#[test]
fn trim_saturates_at_last_reachable_code() {
    let c = Case::new();
    c.write("dac.sp", TRIM_DAC);
    c.write(
        "p.json",
        r#"{"deck":"dac.sp","analysis":"op","probe":"v(vref)","code_param":"trim_code",
    "code_min":0,"code_max":8,"code_step":3,"target":1.5,"tol":0.01}"#,
    );
    let out = c.check(&["study", "trim", "p.json", "--json"], 1);
    let report = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let row = &report["summary"]["corners"].array()[0];
    assert_eq!(row["best_code"].number(), 6.);
    assert!(matches!(row["saturated"], Json::True));
}

#[test]
fn trim_reports_failed_operating_point_as_execution_error() {
    let c = Case::new();
    // The current out of vref is always positive, so no DC solution exists.
    c.write(
        "dac.sp",
        "no solution\n.param trim_code=0\nB1 vref 0 I=1+exp(v(vref))+trim_code\n.end\n",
    );
    c.write(
        "p.json",
        r#"{"deck":"dac.sp","analysis":"op","probe":"v(vref)","code_param":"trim_code",
    "code_min":0,"code_max":3,"target":1,"tol":0.01}"#,
    );
    let out = c.check(&["study", "trim", "p.json"], 4);
    let error = String::from_utf8_lossy(&out.stderr);
    assert!(
        error.contains("trim corner \"nominal\": code 0: "),
        "{error}"
    );
}

const SRAM_PLAN: &str = r#"{"vdd":1,"runs":8,"seed":7,"sweep_points":41,
"hold":{"deck":"hold.sp","sweep_source":"Vqb","probe_q":"v(q)","probe_qb":"v(qb)","min_snm_v":0.15},
"read":{"deck":"read.sp","sweep_source":"Vqb","probe_q":"v(q)","probe_qb":"v(qb)","min_snm_v":0.10},
"write":{"deck":"write.sp","sweep_source":"Vbl","probe_q":"v(q)","probe_qb":"v(qb)","min_margin_v":0.10}}"#;

#[test]
fn sram_seeded_butterfly_and_write_yield() {
    let c = Case::new();
    let hold = "6T cell
.model n nmos level=1 vto=0.3 kp=200u lambda=0.04
.model p pmos level=1 vto=-0.3 kp=100u lambda=0.04
Vdd dd 0 1
Vwl wl 0 0
Vbl bl 0 1
Vbr br 0 1
Vqb qb 0 0
M1 q qb 0 0 n w={agauss(2u,0.12u,1)} l=1u
M2 q qb dd dd p w=2u l=1u
M3 qb q 0 0 n w=2u l=1u
M4 qb q dd dd p w=2u l=1u
M5 q wl bl 0 n w=1.5u l=1u
M6 qb wl br 0 n w=1.5u l=1u
.end
";
    // Clamp QB for the mirrored half-cell. Release it for the write and
    // select the stored one. Otherwise DC can settle on the metastable root.
    let read = hold.replace("Vwl wl 0 0", "Vwl wl 0 1");
    c.write("hold.sp", hold);
    c.write("read.sp", &read);
    let write = read.replace("Vqb qb 0 0\n", "");
    c.write(
        "write.sp",
        write.replace(".end", ".nodeset v(q)=1 v(qb)=0\n.end"),
    );
    let args = ["study", "sram", "sram.json", "--json"];
    c.write("sram.json", SRAM_PLAN);
    let output = c.check(&args, 0).stdout;
    assert_eq!(output, c.check(&args, 0).stdout);
    let doc = json::parse(std::str::from_utf8(&output).unwrap());
    assert_eq!(doc["schema"].string(), "zams.result/2");
    assert_eq!(doc["checks"].array().len(), 3);
    let s = &doc["summary"]["sram_yield"];
    assert_eq!(s["joint_yield"].number(), 1.);
    assert!(s["hold_snm_v"]["mean"].number() > s["read_snm_v"]["mean"].number());
    for name in ["hold_snm_v", "read_snm_v", "write_margin_v"] {
        let m = &s[name];
        assert_eq!(m["passed"].number(), 8.);
        assert!(m["min"].number() > 0.);
        let sigma = m["sigma"].number();
        assert!(sigma.is_finite() && sigma > 0.);
        let cpk = (m["mean"].number() - m["limit"].number()) / (3. * sigma);
        assert!((m["cpk"].number() - cpk).abs() < 1e-10);
    }
    let margin = s["write_margin_v"]["mean"].number();
    assert!((margin - 0.365).abs() < 0.01, "{margin}");
    // These limits pass five hold and four read trials. Only one
    // trial passes both, so neither marginal yield is the joint yield.
    c.write(
        "sram.json",
        SRAM_PLAN
            .replace("0.15", "0.394")
            .replacen("0.10", "0.183", 1),
    );
    let mixed = c.check(&args, 1);
    let doc = json::parse(std::str::from_utf8(&mixed.stdout).unwrap());
    let s = &doc["summary"]["sram_yield"];
    assert_eq!(s["hold_snm_v"]["passed"].number(), 5.);
    assert_eq!(s["read_snm_v"]["passed"].number(), 4.);
    assert_eq!(s["joint_yield"].number(), 1. / 8.);
    c.write("sram.json", SRAM_PLAN.replace("0.15", "0.99"));
    let failed = c.check(&args, 1);
    let doc = json::parse(std::str::from_utf8(&failed.stdout).unwrap());
    let s = &doc["summary"]["sram_yield"];
    assert_eq!(s["joint_yield"].number(), 0.);
    assert_eq!(s["hold_snm_v"]["failed"].number(), 8.);
    assert_eq!(s["read_snm_v"]["passed"].number(), 8.);
    // Without the nodeset, the write starts from the metastable root.
    c.write("write.sp", write);
    c.write("sram.json", SRAM_PLAN);
    let start = c.check(&args, 1);
    let doc = json::parse(std::str::from_utf8(&start.stdout).unwrap());
    let m = &doc["summary"]["sram_yield"]["write_margin_v"];
    assert_eq!(m["unresolved"].number(), 8.);
    assert_eq!(m["passed"].number(), 0.);
}

#[test]
fn sram_write_sweeps_file_and_port_voltage_sources() {
    let c = Case::new();
    let plan = r#"{"vdd":1,"sweep_points":101,"write":{"deck":"write.sp","sweep_source":"Vbl",
        "probe_q":"v(q)","probe_qb":"v(qb)","min_margin_v":0.1}}"#;
    c.write("plan", plan);
    c.write("bl.txt", "0 1\n1n 1\n2n 0\n");
    let deck = |source: &str| {
        c.write(
            "write.sp",
            format!(
                "6T write
.model n nmos vto=0.35 kp=250u
.model p pmos vto=-0.38 kp=90u
Mn1 q qb 0 0 n w=0.2u l=0.1u
Mp1 q qb vdd vdd p w=0.1u l=0.1u
Ma1 bl wl q 0 n w=0.12u l=0.1u
Mn2 qb q 0 0 n w=0.2u l=0.1u
Mp2 qb q vdd vdd p w=0.1u l=0.1u
Ma2 blb wl qb 0 n w=0.12u l=0.1u
Vdd vdd 0 1
Vblb blb 0 1
Vwl wl 0 1
{source}
.nodeset v(q)=1 v(qb)=0
.end\n"
            ),
        );
    };
    let args = ["study", "sram", "plan", "--json"];
    let margin = |source| {
        deck(source);
        // SRAM uses serial DC continuation and has no --threads option.
        let [one, four] = ["1", "4"].map(|workers| {
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&c.0)
                .env("RAYON_NUM_THREADS", workers)
                .args(args)
                .output()
                .unwrap();
            assert!(out.status.success(), "{source}: {out:?}");
            out.stdout
        });
        assert_eq!(one, four);
        let doc = json::parse(std::str::from_utf8(&one).unwrap());
        doc["summary"]["sram_yield"]["write_margin_v"]["mean"].number()
    };
    let inline = margin("Vbl bl 0 PWL(0 1 1n 1 2n 0)");
    assert!((inline - 0.436180).abs() < 1e-6);
    assert_eq!(margin("Vbl bl 0 PWL FILE='bl.txt'"), inline);
    let series = margin("Vbl src 0 1\nRport src bl 1");
    let port = margin("Vbl bl 0 DC 1 portnum=1 z0=1");
    assert!((port - series).abs() < 1e-10, "{port} vs {series}");

    deck("Ibl bl 0 PWL FILE='bl.txt'");
    c.write("plan", plan.replace("Vbl", "Ibl"));
    let bad = c.check(&args, 3);
    assert!(
        String::from_utf8_lossy(&bad.stderr).contains("expected independent voltage source Ibl")
    );
}

#[test]
fn sram_clamped_qb_accepts_a_milliohm_shunt_in_hold_and_read() {
    let c = Case::new();
    let cell = "loaded inverter
Vqb s 0 0
Rw s qb 1m
Rload qb 0 6k
Bq q 0 V=0.6*(1-tanh(18*(v(qb)-0.6)))
.end";
    let mode = r#"{"deck":"cell.sp","sweep_source":"Vqb","probe_q":"v(q)","probe_qb":"v(qb)","min_snm_v":0.15}"#;
    c.write(
        "plan",
        format!(r#"{{"vdd":1.2,"sweep_points":201,"hold":{mode},"read":{mode}}}"#),
    );
    let margins = |deck: &str, exit| {
        c.write("cell.sp", deck);
        let run = c.check(&["study", "sram", "plan", "--json"], exit);
        let doc = json::parse(std::str::from_utf8(&run.stdout).unwrap());
        let summary = &doc["summary"]["sram_yield"];
        ["hold_snm_v", "read_snm_v"].map(|name| summary[name]["mean"].number())
    };
    let direct = margins(&cell.replace("Vqb s 0 0\nRw s qb 1m", "Vqb qb 0 0"), 0);
    for (actual, expected) in margins(cell, 0).into_iter().zip(direct) {
        assert!((actual - expected).abs() < 1e-6);
    }
    // A real voltage divider still has to supply its own second curve.
    assert_eq!(margins(&cell.replace("qb 1m", "qb 1k"), 1), [0., 0.]);
}

#[test]
fn sram_coincident_butterfly_has_no_margin_at_nonbinary_supply() {
    let c = Case::new();
    c.write(
        "hold.sp",
        "unity gain\nVqb qb 0 0\nBq q 0 V=1.2-v(qb)\n.end\n",
    );
    c.write("plan", r#"{"vdd":1.2,"hold":{"deck":"hold.sp","sweep_source":"Vqb","probe_q":"v(q)","probe_qb":"v(qb)"}}"#);
    let output = c.check(&["study", "sram", "plan", "--json"], 1);
    let doc = json::parse(std::str::from_utf8(&output.stdout).unwrap());
    let s = &doc["summary"]["sram_yield"];
    assert_eq!(s["hold_snm_v"]["mean"].number(), 0.);
    assert_eq!(s["joint_yield"].number(), 0.);
}

#[test]
fn sram_collapsed_cell_fails_without_a_limit() {
    let c = Case::new();
    let args = ["study", "sram", "p", "--json"];
    c.write(
        "hold.sp",
        "Weak\nVqb qb 0 0\nBq q 0 V=0.75-0.5*v(qb)\n.end\n",
    );
    c.write(
        "write.sp",
        "Stuck\nVbl bl 0 1\nRbl bl 0 1k\nVq q 0 1\nVr qb 0 0\n.end\n",
    );
    let plan = r#"{"vdd":1,"hold":{"deck":"hold.sp","sweep_source":"Vqb","probe_q":"v(q)","probe_qb":"v(qb)"},
"write":{"deck":"write.sp","sweep_source":"Vbl","probe_q":"v(q)","probe_qb":"v(qb)"}}"#;
    c.write("p", plan);
    let output = c.check(&args, 1);
    let doc = json::parse(std::str::from_utf8(&output.stdout).unwrap());
    let s = &doc["summary"]["sram_yield"];
    assert_eq!(s["joint_yield"].number(), 0.);
    for name in ["hold_snm_v", "write_margin_v"] {
        assert_eq!(s[name]["max"].number(), 0.);
        assert_eq!(s[name]["failed"].number(), 1.);
        assert_eq!(s[name]["unresolved"].number(), 0.);
    }
    // SPICE random expressions have no process component to draw.
    c.write(
        "p",
        plan.replacen("{", r#"{"variation":"process","runs":2,"#, 1),
    );
    let output = c.check(&args, 3);
    let text = String::from_utf8_lossy(&output.stdout) + String::from_utf8_lossy(&output.stderr);
    assert!(
        text.contains("requires a deck with a statistics block"),
        "{text}"
    );
}

#[test]
fn sram_unresolved_trials_suppress_cpk() {
    let c = Case::new();
    // The z node has no real root for about half the draws. The others
    // resolve with nonzero sigma.
    c.write(
        "hold.sp",
        "Partial\n.param d={agauss(0,1,1)}\nVqb qb 0 0\nBq q 0 V=0.5*(1-tanh((18+d)*(v(qb)-0.5)))\nBz z 0 I=v(z)*v(z)+{d}\nRz z 0 1meg\n.end\n",
    );
    c.write("p",r#"{"vdd":1,"runs":16,"hold":{"deck":"hold.sp","sweep_source":"Vqb","probe_q":"v(q)","probe_qb":"v(qb)"}}"#);
    let output = c.check(&["study", "sram", "p", "--json"], 1);
    let doc = json::parse(std::str::from_utf8(&output.stdout).unwrap());
    let m = &doc["summary"]["sram_yield"]["hold_snm_v"];
    let missing = m["unresolved"].number();
    assert!(missing > 0. && missing < 15., "{missing}");
    assert!(m["sigma"].number() > 0.);
    assert!(matches!(m["cpk"], Json::Null));
}

#[test]
fn sram_input_and_usage_errors() {
    let c = Case::new();
    for args in [
        &["study", "sram"][..],
        &["study", "sram", "--json"],
        &["study", "sram", "p", "--bad"],
    ] {
        c.check(args, 2);
    }
    let args = ["study", "sram", "p", "--json"];
    c.write(
        "hold.sp",
        "Half\nVqb qb 0 0\nBq q 0 V=0.5*(1-tanh(18*(v(qb)-0.5)))\n.end\n",
    );
    let valid = r#"{"vdd":1,"hold":{"deck":"hold.sp","sweep_source":"Vqb","probe_q":"v(q)","probe_qb":"v(qb)"}}"#;
    c.write("p", valid);
    let nominal = c.check(&args, 0);
    let doc = json::parse(std::str::from_utf8(&nominal.stdout).unwrap());
    let s = &doc["summary"]["sram_yield"];
    assert_eq!(s["variation"].string(), "none");
    assert_eq!(s["sweep_points"].number(), 51.);
    assert_eq!(s["hold_snm_v"]["sigma"].number(), 0.);
    assert!(matches!(s["hold_snm_v"]["cpk"], Json::Null));
    for plan in [
        r#"{"vdd":1}"#.into(),
        valid.replace("\"vdd\"", "\"vdd\":1,\"vdd\""),
        valid.replace("\"hold\"", "\"unknown\":1,\"hold\""),
        valid.replace("\"hold\"", "\"runs\":0,\"hold\""),
        valid.replace("Vqb", "Vmissing"),
        valid.replace("v(q)", "i(Vqb)"),
        valid.replace(r#""deck""#, r#""deck":"hold.sp","deck""#),
        valid.replace(r#""hold""#, r#""sweep_points":1002,"hold""#),
        valid.replace(r#""deck""#, r#""min_snm_v":-1,"deck""#),
        valid.replace("hold.sp", "missing.sp"),
    ] {
        c.write("p", plan);
        c.check(&args, 3);
    }
    fs::File::create(c.0.join("p"))
        .unwrap()
        .set_len((16 << 20) + 1)
        .unwrap();
    c.check(&args, 3);
    #[cfg(unix)]
    {
        fs::remove_file(c.0.join("p")).unwrap();
        assert!(Command::new("mkfifo")
            .arg(c.0.join("p"))
            .status()
            .unwrap()
            .success());
        c.check(&args, 3);
    }
}

#[test]
fn sram_unresolved_dc_fails_even_at_zero_limit() {
    let c = Case::new();
    c.write(
        "bad.sp",
        "No DC root\nVqb qb 0 0\nBq q 0 I=1+v(q)*v(q)\nRq q 0 1k\n.end\n",
    );
    c.write("p",r#"{"vdd":1,"runs":2,"hold":{"deck":"bad.sp","sweep_source":"Vqb","probe_q":"v(q)","probe_qb":"v(qb)"}}"#);
    let output = c.check(&["study", "sram", "p", "--json"], 1);
    let doc = json::parse(std::str::from_utf8(&output.stdout).unwrap());
    let s = &doc["summary"]["sram_yield"];
    assert_eq!(s["joint_yield"].number(), 0.);
    assert_eq!(s["hold_snm_v"]["unresolved"].number(), 2.);
    assert_eq!(s["hold_snm_v"]["failed"].number(), 2.);
    assert!(matches!(s["hold_snm_v"]["mean"], Json::Null));
}

const MONITOR: &str = "Divider with window monitor
.param r1_val=1k
Vin in 0 1
R1 in out {r1_val}
R2 out 0 1k
Bflag flag 0 v=if(v(out)<0.4,1,if(v(out)>0.6,1,0))
.op
.end
";
const FAULT_PLAN: &str = r#"{
  "deck":"monitor.sp","analysis":"op","probe":"v(out)",
  "detect_probe":"v(flag)","detect_threshold":0.5,"detect_polarity":"high",
  "min_coverage":0.6,"r_short_ohm":0.001,"r_open_ohm":1e9,
  "faults":[
    {"name":"short","kind":"short_to_gnd","node":"out"},
    {"name":"bridge","kind":"bridge","node_a":"in","node_b":"out"},
    {"name":"drift","kind":"param","param":"r1_val","value":1200}
  ]
}
"#;

#[test]
fn faults_window_coverage_and_gate() {
    let c = Case::new();
    fs::create_dir(c.0.join("bench")).unwrap();
    c.write("bench/monitor.sp", MONITOR);
    let args = ["study", "faults", "bench/plan.json", "--json"];
    for (minimum, code) in [("0.6", 0), ("0.9", 1)] {
        c.write("bench/plan.json", FAULT_PLAN.replace("0.6", minimum));
        let out = c.check(&args, code);
        assert_eq!(out.stdout, c.check(&args, code).stdout);
        let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(doc["schema"].string(), "zams.result/2");
        assert_eq!(doc["exit_code"].number(), f64::from(code));
        let s = &doc["summary"]["fault_summary"];
        assert_eq!(s["total"].number(), 3.);
        assert_eq!(s["detected"].number(), 2.);
        assert_eq!(s["undetected"].number(), 1.);
        assert_eq!(s["solve_errors"].number(), 0.);
        assert_eq!(s["coverage"].number(), 2. / 3.);
        assert_eq!(s["min_coverage"].number(), minimum.parse::<f64>().unwrap());
        assert!((s["golden_value"].number() - 0.5).abs() < 1e-8);
        let rows = doc["summary"]["faults"].array();
        assert_eq!(
            rows.iter()
                .map(|r| (r["name"].string(), r["status"].string()))
                .collect::<Vec<_>>(),
            [
                ("short", "detected"),
                ("bridge", "detected"),
                ("drift", "undetected")
            ]
        );
        assert!((rows[2]["value"].number() - 1. / 2.2).abs() < 1e-8);
    }
    let out = c.check(&args[..3], 1);
    assert!(String::from_utf8(out.stdout).unwrap().contains("2/3"));
}

#[test]
fn faults_reject_invalid_plans_and_usage() {
    let c = Case::new();
    c.write("monitor.sp", MONITOR);
    for args in [
        vec![],
        vec!["--json"],
        vec!["--bad"],
        vec!["-x"],
        vec!["plan.json", "--bad"],
    ] {
        c.check(&[&["study", "faults"][..], &args].concat(), 2);
    }
    let args = ["study", "faults", "plan.json", "--json"];
    for invalid in [
        FAULT_PLAN.replace(r#""node":"out""#, r#""node":"out\nVbad x 0 1""#),
        FAULT_PLAN.replace("r1_val", "r1_val;bad"),
        FAULT_PLAN.replace("r1_val", "absent_param"),
        FAULT_PLAN.replace("v(out)", "v( out)"),
        FAULT_PLAN.replace("drift", "short"),
        FAULT_PLAN.replace(r#""probe":"#, r#""unknown":1,"probe":"#),
        FAULT_PLAN.replace(r#""value":"#, r#""value":1,"value":"#),
        FAULT_PLAN.replace(r#""probe":"#, r#""probe":"v(in)","probe":"#),
        FAULT_PLAN.replace("0.6", "1.1"),
        FAULT_PLAN.replace("monitor.sp", "missing.sp"),
        format!("{}[]}}", FAULT_PLAN.split_once('[').unwrap().0),
    ] {
        c.write("plan.json", invalid);
        let out = c.check(&args, 3);
        assert!(!String::from_utf8(out.stdout)
            .unwrap()
            .contains("fault_summary"));
    }
    fs::File::create(c.0.join("plan.json"))
        .unwrap()
        .set_len(16 * 1024 * 1024 + 1)
        .unwrap();
    c.check(&args, 3);
    c.check(&["study", "faults", "."], 3);
}

#[cfg(unix)]
#[test]
fn faults_reject_fifo_inputs() {
    let c = Case::new();
    assert!(Command::new("mkfifo")
        .arg(c.0.join("monitor.sp"))
        .status()
        .unwrap()
        .success());
    c.check(&["study", "faults", "monitor.sp"], 3);
    c.write("plan.json", FAULT_PLAN);
    c.check(&["study", "faults", "plan.json"], 3);
}

#[test]
fn faults_failed_bias_is_a_miss_and_failed_golden_has_no_coverage() {
    let c = Case::new();
    let deck = "Feedback\n.param fail=0\nB1 out 0 v=if(fail,if(v(out)>0.5,0,1),1)\n.op\n.end\n";
    c.write("monitor.sp", deck);
    c.write(
        "plan.json",
        r#"{
        "deck":"monitor.sp","analysis":"op","probe":"v(out)",
        "detect_delta":0.1,"min_coverage":1,
        "faults":[{"name":"bad","kind":"param","param":"fail","value":1},
                  {"name":"same","kind":"param","param":"fail","value":0}]
    }"#,
    );
    let args = ["study", "faults", "plan.json", "--json"];
    let out = c.check(&args, 1);
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let summary = &doc["summary"];
    assert_eq!(summary["fault_summary"]["solve_errors"].number(), 1.);
    assert_eq!(summary["fault_summary"]["coverage"].number(), 0.);
    assert_eq!(
        summary["faults"].array()[0]["status"].string(),
        "solve_error"
    );
    assert_eq!(
        summary["faults"].array()[1]["status"].string(),
        "undetected"
    );
    c.write("monitor.sp", deck.replace("fail=0", "fail=1"));
    let out = c.check(&args, 4);
    assert!(!String::from_utf8(out.stdout)
        .unwrap()
        .contains("fault_summary"));
}

#[test]
fn faults_dc_uses_final_bias_and_absolute_delta_without_gate() {
    let c = Case::new();
    c.write("monitor.sp", MONITOR.replace(".op", ".dc Vin 0 2 1"));
    c.write(
        "plan.json",
        r#"{
        "deck":"monitor.sp","analysis":"dc","probe":"v(out)","detect_delta":0.75,
        "faults":[{"name":"short","kind":"short_to_gnd","node":"out"},
                  {"name":"drift","kind":"param","param":"r1_val","value":1200}]
    }"#,
    );
    let out = c.check(&["study", "faults", "plan.json", "--json"], 0);
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let s = &doc["summary"]["fault_summary"];
    assert_eq!(s["golden_value"].number(), 1.);
    assert_eq!(s["coverage"].number(), 0.5);
    assert!(matches!(s["min_coverage"], Json::Null));
}

#[test]
fn faults_rebuild_each_dc_temperature_and_resistance_before_sampling() {
    let c = Case::new();
    let plan = r#"{"deck":"monitor.sp","analysis":"dc","probe":"v(out)","detect_delta":0.1,
        "faults":[{"name":"short","kind":"short_to_gnd","node":"out"},
                  {"name":"drift","kind":"param","param":"r1_val","value":2000}]}"#;
    c.write("plan.json", plan);
    for (axis, ratio) in [
        ("temp -40 125 55", 1.98),
        ("temp 125 125 1", 1.98),
        ("R2 1k 2k 1k", 0.5),
        ("R2 list 1k 2k 500", 2.),
    ] {
        c.write(
            "monitor.sp",
            MONITOR
                .replace(".op", &format!(".dc {axis}"))
                .replace("{r1_val}", "{r1_val} tc1=0.01"),
        );
        let out = c.check(&["study", "faults", "plan.json", "--json"], 0);
        let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        let summary = &doc["summary"];
        let golden = summary["fault_summary"]["golden_value"].number();
        assert!(
            (golden - 1. / (1. + ratio)).abs() < 1e-10,
            "{axis}: {golden}"
        );
        let faults = summary["faults"].array();
        assert_eq!(faults[0]["status"].string(), "detected");
        assert!((faults[1]["value"].number() - 1. / (1. + 2. * ratio)).abs() < 1e-10);
    }
    c.write(
        "monitor.sp",
        MONITOR.replace(".op", ".step param r1_val list 1k 2k\n.dc temp 0 100 50"),
    );
    reject_fault_plan(&c, plan, "one deck point");
}

fn reject_fault_plan(c: &Case, plan: impl AsRef<[u8]>, message: &str) {
    c.write("plan.json", plan);
    let out = c.check(&["study", "faults", "plan.json", "--json"], 3);
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert!(!stdout.contains("fault_summary"), "{stdout}");
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(
        stdout.contains(message) || stderr.contains(message),
        "expected {message:?}: {stderr} {stdout}"
    );
}

#[test]
fn faults_reject_rule_already_met_by_golden() {
    let c = Case::new();
    c.write("monitor.sp", MONITOR);
    let message = "golden circuit already satisfies the detection rule";
    // The nominal flag is 0, so a low alarm would count every quiet fault.
    let low = FAULT_PLAN.replace(r#""high""#, r#""low""#);
    reject_fault_plan(&c, &low, message);
    // Both comparisons are inclusive, so equality trips the alarm too.
    for plan in [FAULT_PLAN, low.as_str()] {
        let plan = plan.replace(r#""detect_threshold":0.5"#, r#""detect_threshold":0"#);
        reject_fault_plan(&c, plan, message);
    }
}

#[test]
fn faults_reject_nonpositive_detect_delta() {
    let c = Case::new();
    c.write("monitor.sp", MONITOR);
    for delta in ["0.0", "-0.0", "-1", "1e-999"] {
        let plan = FAULT_PLAN.replace(
            r#""detect_probe":"v(flag)","detect_threshold":0.5,"detect_polarity":"high""#,
            &format!(r#""detect_delta":{delta}"#),
        );
        assert!(plan.contains("detect_delta"));
        reject_fault_plan(&c, plan, "detect_delta must be positive");
    }
}

#[test]
fn faults_dc_requires_a_dc_card() {
    let c = Case::new();
    let plan = FAULT_PLAN.replace(r#""analysis":"op""#, r#""analysis":"dc""#);
    for deck in [MONITOR.into(), MONITOR.replace(".op\n", "")] {
        c.write("monitor.sp", deck);
        reject_fault_plan(&c, &plan, "requires a .dc card");
    }
    c.write("monitor.sp", MONITOR.replace(".op", ".dc Vin 0 1 1"));
    c.write("plan.json", plan);
    c.check(&["study", "faults", "plan.json", "--json"], 0);
}

#[test]
fn issue_1457_faults_restore_data_columns_between_injections() {
    let c = Case::new();
    c.write(
        "d.sp",
        "one data row
.param r=1k g=1
V1 in 0 1
R1 in out {r}
R2 out 0 1k
R3 out 0 {1meg*g}
.data d r
1k
.enddata
.dc V1 0 1 0.5 sweep data=d
.end\n",
    );
    c.write(
        "plan.json",
        r#"{"deck":"d.sp","analysis":"dc","probe":"v(out)",
        "detect_delta":0.1,"min_coverage":0.6,"faults":[
        {"name":"before","kind":"param","param":"g","value":2},
        {"name":"r3k","kind":"param","param":"r","value":3000},
        {"name":"after","kind":"param","param":"g","value":2}]}"#,
    );
    let out = c.check(&["study", "faults", "plan.json", "--json"], 1);
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    let summary = &doc["summary"];
    let rows = summary["faults"].array();
    assert_eq!(rows[0]["value"].number(), rows[2]["value"].number());
    assert_eq!(rows[1]["status"].string(), "detected");
    assert_eq!(summary["fault_summary"]["coverage"].number(), 1. / 3.);
}

#[test]
fn issue_1463_noise_mask_does_not_change_other_calculations() {
    let c = Case::new();
    c.write(
        "n.sp",
        "rising noise
.subckt dut in out
R1 in out 1k
L1 out 0 100u
.ends
V1 in 0 DC 0 AC 1
Xdut in out dut
.noise v(out) V1 dec 2 1k 100meg
.end\n",
    );
    let test = r#"{"name":"n","analysis":"noise","netlist":"n.sp",
        "capture":[{"name":"p","kind":"psd","probe":"output_psd","unit":"V^2/Hz","grid":[1e3,1e5,1e6,1e7]}],
        "calc":[{"name":"at1meg","op":"value","input":"p","index":2},
                {"name":"avg","op":"mean","input":"p"}]}"#;
    let specs = r#"{"name":"at1meg","test":"n","calc":"at1meg","max":1e-18},
                   {"name":"avg","test":"n","calc":"avg","max":1}"#;
    let mask = r#",{"name":"m","op":"mask","input":"p","unit":"V^2/Hz","mask":[[1e3,-100],[1e4,-100],[2e4,-100],[1e7,-100]]}"#;
    let masked = test.strip_suffix("]}").unwrap().to_owned() + mask + "]}";
    let before = c.run(&manifest(test, specs, 1), "before", 1);
    let after = c.run(&manifest(&masked, specs, 1), "after", 1);
    for i in 0..2 {
        let mean = |report: &Json| report["overall"]["specs"].array()[i]["mean"].number();
        assert_eq!(mean(&before), mean(&after));
    }
    // A breakpoint cannot make an out-of-range capture index valid.
    c.write(
        "study.json",
        manifest(&masked.replace(r#""index":2"#, r#""index":4"#), specs, 1),
    );
    c.check(&["study", "run", "study.json", "--out", "invalid"], 3);
}

#[test]
fn issue_1463_deck_noise_grid_survives_report_and_mask_removal() {
    let c = Case::new();
    // Put the pole inside the 100–200 Hz sweep so a 125 Hz sample changes
    // both the second value and the mean if it leaks into the capture.
    c.write("n.sp", DECK.replace("C1 out 0 1p", "C1 out 0 2u"));
    let study = |mask| {
        let test = format!(
            r#"{{"name":"n","analysis":"noise","netlist":"n.sp",
                "capture":[{{"name":"p","kind":"psd","probe":"output_psd","unit":"V^2/Hz"}}],
                "calc":[{{"name":"at200","op":"value","input":"p","index":1}},
                        {{"name":"avg","op":"mean","input":"p"}}{mask}]}}"#
        );
        manifest(
            &test,
            r#"{"name":"at200","test":"n","calc":"at200","min":0},
               {"name":"avg","test":"n","calc":"avg","min":0}"#,
            1,
        )
    };
    let results =
        |report: &Json| [0, 1].map(|i| report["overall"]["specs"].array()[i]["mean"].number());
    let check_lock = |dir: &str, solved: &[f64]| {
        let lock = c.bytes(&format!("{dir}/study.lock.json"));
        let lock = json::parse(std::str::from_utf8(&lock).unwrap());
        let test = &lock["tests"].array()[0];
        let grid = |g: &Json| g.array().iter().map(Json::number).collect::<Vec<_>>();
        assert_eq!(grid(&test["noise_grid"]), [100., 200.]);
        assert_eq!(grid(&test["grids"].array()[0]), solved);
    };
    let expected = results(&c.run(&study(""), "plain", 0));
    assert!(expected[0] > 0. && expected[0] < expected[1]);
    check_lock("plain", &[100., 200.]);

    let mask = r#",{"name":"m","op":"mask","input":"p","unit":"V^2/Hz","mask":[[100,-100],[125,-100],[200,-100]]}"#;
    assert_eq!(results(&c.run(&study(mask), "out", 0)), expected);
    check_lock("out", &[100., 125., 200.]);
    let ledgers = c.ledgers("out", "n");
    let check_report = |args: &[&str]| {
        let output = c.check(args, 0);
        let report = json::parse(std::str::from_utf8(&output.stdout).unwrap());
        assert_eq!(results(&report), expected);
    };
    check_report(&["study", "report", "out"]);
    c.write("study.json", study(""));
    check_report(&["study", "run", "study.json", "--out", "out", "--resume"]);
    check_lock("out", &[100., 125., 200.]);
    assert_eq!(c.ledgers("out", "n"), ledgers);
    check_report(&["study", "report", "out"]);
}

#[test]
fn lossy_pair_noise_matches_frequency_domain_in_study_and_design() {
    let c = Case::new();
    let test = r#"{"name":"n","netlist":"pair.sp","analysis":"noise",
        "capture":[{"name":"y","kind":"psd","unit":"V^2/Hz","probe":"output_psd"}],
        "calc":[{"name":"f1meg","op":"value","input":"y","index":0}]}"#;
    let limit = r#"{"name":"lim","test":"n","calc":"f1meg","max":4.2e-19}"#;
    for (out, skin) in [("ohmic", ""), ("skin", " Rs=1u 0 1u")] {
        c.write(
            "pair.sp",
            format!(
                "unequal lossy pair
V1 in 0 DC 0 AC 1
Rs in a0 {{rs}}
.param rs=50
W1 N=2 a0 a1 0 b0 b1 0 RLGCMODEL=wm L=0.2
R1 a1 0 50
R2 b0 0 50
R3 b1 0 50
.model wm W MODELTYPE=RLGC N=2 Lo=280n 40n 320n Co=120p -10p 120p Ro=30 0 30{skin}
.subckt dut a
Ra a 0 {{agauss(1k,10,1)}}
.ends
Xdut x dut
Vx x 0 0
.noise v(b0) V1 dec 1 1meg 1g
.end
"
            ),
        );
        let noise = c.check(&["noise", "pair.sp"], 0);
        let psd: f64 = std::str::from_utf8(&noise.stdout)
            .unwrap()
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(1)
            .unwrap()
            .parse()
            .unwrap();
        // Nyquist noise for the measured 26.415 ohm output resistance.
        assert!((psd / (4. * 1.380649e-23 * 300.15 * 26.415) - 1.).abs() < 1e-4);
        let sens = c.check(
            &[
                "sens",
                "pair.sp",
                "--design",
                "rs",
                "--probe",
                "v(b0)",
                "--analysis",
                "noise",
                "--source",
                "V1",
                "--start",
                "1meg",
            ],
            0,
        );
        let design = json::parse(std::str::from_utf8(&sens.stdout).unwrap());
        let report = c.run(&manifest(test, limit, 1), out, 1);
        assert_eq!(report["overall"]["specs"].array()[0]["mean"].number(), psd);
        assert_eq!(design["payload"]["values"].at(0), psd);
    }
}

#[test]
fn issue_1532_study_set_preserves_island_case_and_folds_the_parameter() {
    let f = Case::new();
    let study = island_study(&f, "rl")
        .replace("ia.", "IA.")
        .replace(r#""sets":{}"#, r#""sets":{"IA.RL":"3k","ia.rl":"10k"}"#);
    let map = fs::read_to_string(f.0.join("map.json")).unwrap();
    f.write("map.json", map.replace("ia", "IA").replace("ib", "ia"));
    let report = f.run(&study, "out", 1);
    let sets = &report["points"].array()[0]["coordinate"]["sets"];
    assert_eq!(sets["IA.rl"].string(), "3000");
    assert_eq!(sets["ia.rl"].string(), "10000");
    assert_eq!(report["overall"]["specs"].array()[1]["mean"].number(), 0.75);
}
