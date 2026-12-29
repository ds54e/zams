//! Run optional HBT checks with cargo test -p zams-cli --test v016_hbt_cert -- --nocapture.
//! Require all model assets with tests/real_circuits/sg13g2_lna/certify.sh --teeth.
//! Each tooth repeats the same measurement with one changed input. The test
//! filter "teeth" selects the clean/mutated pairs. Pins below are ngspice 47
//! OSDI results. Native level 9 uses a different VBIC revision and Cth.
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../support/test_dir.rs"]
mod test_dir;
use std::{
    env, fs,
    path::{Path, PathBuf},
    process::Command,
    sync::OnceLock,
};
use zams_cli::pdk_install::sha256_file;

const VB: &str = "vbic_1p3";
const HI: &str = "hicumL2";
const CORE: &str = include_str!("../../../../tests/real_circuits/sg13g2_lna/npn13g2.inc");
const LNA: &str = include_str!("../../../../tests/real_circuits/sg13g2_lna/circuit.sp");
const VCO: &str = include_str!("../../../../tests/real_circuits/sg13g2_hbt_vco/circuit.sp");
type Rows = Vec<Vec<f64>>;

fn find(files: &[&str]) -> Option<PathBuf> {
    let mut roots = Vec::new();
    if let Some(root) = env::var_os("ZAMS_OSDI_DIR").filter(|p| !p.is_empty()) {
        let path = PathBuf::from(root);
        roots.push(path.clone());
        if path.ends_with("osdi") {
            roots.push(path.join(".."));
        }
    }
    roots.push(Path::new(env!("CARGO_MANIFEST_DIR")).join("../../third_party/osdi"));
    if let Ok(p) = zams_cli::env_compat::osdi_dir(None) {
        roots.push(p);
    }
    if let Some(root) = env::var_os("PDK_ROOT") {
        roots.push(root.into());
    }
    roots.extend(
        [
            "/usr/local/share/pdk",
            "/usr/share/pdk",
            "/opt/pdk",
            "/opt/ihp-sg13g2",
        ]
        .map(PathBuf::from),
    );
    for root in roots {
        for sub in [
            "",
            "osdi",
            "ihp-sg13g2/libs.tech/ngspice",
            "libs.tech/ngspice",
            "ihp-sg13g2/libs.tech/ngspice/osdi",
            "libs.tech/ngspice/osdi",
        ] {
            for file in files {
                let p = root.join(sub).join(file);
                if p.is_file() {
                    return Some(std::path::absolute(&p).unwrap_or(p));
                }
            }
        }
    }
    eprintln!(
        "SKIPPING optional HBT model {} (checked ZAMS_OSDI_DIR, third_party/osdi and PDK locations)",
        files[0]
    );
    None
}
struct Bench {
    dir: PathBuf,
    dso: PathBuf,
    ng_osdi: OnceLock<bool>,
}
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}
impl Bench {
    fn new(name: &str) -> Option<Self> {
        let dso = find(&[&format!("{name}.osdi")])?;
        eprintln!(
            "{name} DSO SHA-256 {} {}",
            sha256_file(&dso).unwrap(),
            dso.display()
        );
        Some(Self {
            dir: test_dir::create("hbt-cert"),
            dso,
            ng_osdi: OnceLock::new(),
        })
    }
    fn z(&self, deck: &str, args: &[&str], replay: bool) -> Rows {
        self.table(deck, args, replay, |header, rows| {
            if args[0] == "sp" {
                check_rf_grid(header, rows).unwrap();
            }
        })
    }
    fn table(&self, deck: &str, args: &[&str], replay: bool, check: impl Fn(&str, &Rows)) -> Rows {
        fs::write(self.dir.join("dut.sp"), format!("{deck}\n.end\n")).unwrap();
        let run = |threads: &str| {
            let out = Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&self.dir)
                .env_remove("ZAMS_NGSPICE_COMPAT")
                .args(args)
                .args(["--threads", threads, "--netlist", "dut.sp", "--osdi"])
                .arg(&self.dso)
                .output()
                .unwrap();
            assert!(
                out.status.success(),
                "{args:?} {}\n{deck}",
                String::from_utf8_lossy(&out.stderr)
            );
            if args[0] == "tran" {
                let raw = fs::read_to_string(self.dir.join("accepted.raw")).unwrap();
                fs::remove_file(self.dir.join("accepted.raw")).unwrap();
                let numbers = raw
                    .split_once("Values:")
                    .unwrap()
                    .1
                    .split_whitespace()
                    .map(number)
                    .collect::<Vec<_>>();
                assert_eq!(numbers.len() % 3, 0);
                let rows = numbers
                    .as_chunks::<3>()
                    .0
                    .iter()
                    .map(|p| p[1..].to_vec())
                    .collect::<Rows>();
                let log = String::from_utf8(out.stderr).unwrap();
                let count = log
                    .split_once("profile accepted=")
                    .unwrap()
                    .1
                    .split_whitespace()
                    .next()
                    .unwrap()
                    .parse::<usize>()
                    .unwrap();
                assert_eq!(rows.len(), count + 1);
                return rows;
            }
            let csv = String::from_utf8(out.stdout).unwrap();
            let mut lines = csv.lines();
            let header = lines.next().expect("missing CSV header");
            let rows = lines
                .map(|line| {
                    // The HB probe label precedes the numeric fields.
                    line.split(',')
                        .skip(usize::from(args[0] == "hb"))
                        .map(number)
                        .collect()
                })
                .collect::<Rows>();
            check(header, &rows);
            assert!(!rows.is_empty(), "{args:?} {csv}");
            rows
        };
        let rows = run("1");
        if replay {
            let bits = |rows: &Rows| {
                rows.iter()
                    .map(|r| r.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
                    .collect::<Vec<_>>()
            };
            for workers in ["4", "8"] {
                assert_eq!(bits(&rows), bits(&run(workers)), "{args:?} {workers}T");
            }
            eprintln!("{args:?} 1T/4T/8T 0 ULP");
        }
        rows
    }
    fn tran(&self, deck: &str, probe: &str, replay: bool) -> Rows {
        self.z(
            deck,
            &[
                "tran",
                "--probe",
                probe,
                "--wave-grid",
                "accepted",
                "--raw-out",
                "accepted.raw",
                "--raw-ascii",
                "--profile",
            ],
            replay,
        )
    }
    // Probe the same library used by the oracle. Even an OSDI-enabled build
    // can reject a library compiled for a different OSDI version.
    fn probe_ng_osdi(&self) -> bool {
        fs::copy(&self.dso, self.dir.join("model.osdi")).unwrap();
        fs::write(
            self.dir.join("probe.sp"),
            "probe\n.control\npre_osdi model.osdi\ndevhelp\nquit\n.endc\n.end\n",
        )
        .unwrap();
        let out = Command::new("ngspice")
            .current_dir(&self.dir)
            .args(["-n", "-b", "probe.sp"])
            .output();
        match out {
            Ok(out)
                if out.status.success()
                    && String::from_utf8_lossy(&out.stdout).contains("loaded with OSDI") =>
            {
                true
            }
            Ok(out) => {
                eprintln!(
                    "ngspice could not confirm OSDI support for {}. Using pinned values and local checks. {}",
                    self.dso.display(),
                    String::from_utf8_lossy(&out.stderr).trim()
                );
                false
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                eprintln!("ngspice absent from PATH. Using pinned ngspice values and local consistency checks.");
                false
            }
            Err(e) => panic!("{e}"),
        }
    }
    fn ng(&self, deck: &str, analysis: &str, probes: &str) -> Option<Rows> {
        if !self.ng_osdi.get_or_init(|| self.probe_ng_osdi()) {
            return None;
        }
        let file = self.dir.join("oracle.sp");
        let tol = if analysis.starts_with("tran") {
            "1e-6"
        } else {
            "1e-10"
        };
        fs::write(
            &file,
            format!(
                "{deck}\n.options reltol={tol} abstol=1e-16 vntol=1e-12 itl1=500 itl2=500\n.end\n"
            ),
        )
        .unwrap();
        let data = self.dir.join("values");
        let script = format!(
            "same OSDI oracle
.control
pre_osdi model.osdi
source oracle.sp
set wr_singlescale
set numdgt=17
{analysis}
wrdata values {probes}
quit
.endc
.end
"
        );
        fs::write(self.dir.join("run.sp"), script).unwrap();
        let out = Command::new("ngspice")
            .args(["-n", "-b", "run.sp"])
            .current_dir(&self.dir)
            .output()
            .unwrap();
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            out.status.success() && data.is_file() && !err.to_lowercase().contains("error:"),
            "{analysis} {err} {}",
            String::from_utf8_lossy(&out.stdout)
        );
        let rows = fs::read_to_string(&data)
            .unwrap()
            .lines()
            .map(|line| line.split_whitespace().map(number).collect())
            .collect::<Rows>();
        fs::remove_file(data).unwrap();
        assert!(!rows.is_empty());
        Some(rows)
    }
    fn record(&self, label: &str, card: &str) {
        let path = self.dir.join("flat.inc");
        fs::write(&path, card).unwrap();
        eprintln!("{label} card SHA-256 {}", sha256_file(&path).unwrap());
    }
}
fn number(s: &str) -> f64 {
    let x = s
        .trim()
        .parse::<f64>()
        .unwrap_or_else(|_| panic!("non-numeric sample {s}"));
    assert!(x.is_finite(), "{s}");
    x
}
fn rel(x: f64, y: f64) -> f64 {
    (x - y).abs() / y.abs()
}
fn near(metric: &str, x: f64, y: f64, tol: f64) {
    assert!(
        x.is_finite() && (x - y).abs() <= tol * y.abs(),
        "{metric}: {x:e} vs {y:e} (limit {tol:e} relative)"
    );
}
fn tooth(name: &str, clean: f64, changed: f64, expected: f64, tol: f64) {
    near(name, clean, expected, tol);
    let err = rel(changed, expected);
    assert!(
        err.is_finite() && err > tol,
        "{name} survived: {changed:e} vs {expected:e}"
    );
    eprintln!("teeth {name}: clean PASS, mutant FAIL ({err:e} > {tol:e})");
}
fn change(deck: &str, old: &str, new: &str) -> String {
    assert_eq!(deck.matches(old).count(), 1, "expected one {old}");
    deck.replace(old, new)
}
fn hicum() -> Option<String> {
    let path = find(&[
        "models/hicum2/examples_va.lib",
        "pdk_models/hicum2/Modelcards/examples_va.lib",
        "hicum2/Modelcards/examples_va.lib",
    ])?;
    let text = fs::read_to_string(path).unwrap();
    let mut card = String::from(".model dut hicumL2va\n");
    for line in text.lines().filter(|l| l.starts_with('+')) {
        card.push_str(&line.replace(" = ", "="));
        card.push('\n');
    }
    assert!(card.contains("c10="));
    Some(card)
}
fn stage(source: &str) -> String {
    source
        .lines()
        .filter(|line| !line.starts_with(".tran") && *line != ".end")
        .map(|line| {
            if line.starts_with(".include") {
                CORE
            } else {
                line
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
}
const DC: &str = "HBT\nVc c 0 dc 1.2 ac 0\nVb b 0 dc 0.8 ac 1";
fn bias(card: &str, pins: &str) -> String {
    format!("{DC}\nN1 c b 0 0 {pins}\n{card}")
}
fn op(b: &Bench, deck: &str, probe: &str) -> f64 {
    b.z(deck, &["dc", "--probe", probe], false)[0][0]
}

// Route the SG13G2 level-9 card through Q, but compare to the very same
// equations in ngspice via N. Its native level 9 is a different revision.
fn vbic_q(heating: bool) -> String {
    let card = change(CORE, "vbic13_4t", "npn level=9");
    format!(
        "{DC}\nQ1 c b 0 0 dt dut selft={}\n{card}",
        u8::from(heating)
    )
}

#[test]
fn sg13g2_vbic_four_pins_and_folded_dummy_on_five_terminal_library() {
    let Some(b) = Bench::new("vbic13_5t") else {
        return;
    };
    for kind in ["npn level=9", "vbic"] {
        let card = change(CORE, "vbic13_4t", kind);
        // A four-pin Q defaults to isothermal. The wrapper's private dt
        // and 1 Gohm shunt fold away, leaving self-heating internal.
        for (device, expected) in [
            ("Q1 c b 0 0 dut", -1.33501007241656e-4),
            (
                ".subckt cell c b e s
Q1 c b e s dt dut selft=1
Rt dt 0 1e9
.ends
X1 c b 0 0 cell",
                -1.41432001511356e-4,
            ),
        ] {
            let deck = format!("{DC}\n{device}\n{card}");
            let rows = b.z(&deck, &["dc", "--probe", "i(vc)"], true);
            near(kind, rows[0][0], expected, 1e-9);
        }
    }
}

#[test]
fn sg13g2_vbic_dc_thermal_balance_and_slopes() {
    let Some(b) = Bench::new(VB) else { return };
    for (heating, ic) in [(false, -1.33501007241656e-4), (true, -1.41432001511356e-4)] {
        let deck = vbic_q(heating);
        let raw = bias(
            CORE,
            if heating {
                "dut sw_et=1"
            } else {
                "dut sw_et=0"
            },
        );
        for sweep in ["dc Vb 0.76 0.84 0.02", "dc Vc 0.6 1.4 0.2"] {
            let reference = b.ng(&raw, sweep, "i(vc) i(vb)");
            for (j, probe) in [(1, "i(vc)"), (2, "i(vb)")] {
                let rows = b.z(
                    &format!("{deck}\n.{sweep}"),
                    &["dc", "--probe", probe],
                    true,
                );
                assert_eq!(rows.len(), 5);
                if let Some(ref oracle) = reference {
                    assert_eq!(rows.len(), oracle.len());
                    for (p, q) in rows.iter().zip(oracle) {
                        near(sweep, p[0], q[0], 1e-12);
                        near(probe, p[1], q[j], 1e-7);
                    }
                }
            }
        }
        near("Ic", op(&b, &deck, "i(vc)"), ic, 1e-9);
        near("private dt", op(&b, &raw, "i(vc)"), ic, 1e-9);
        let rise = op(&b, &deck, "v(dt)");
        let power = -1.2 * ic - 0.8 * op(&b, &deck, "i(vb)");
        near(
            "delta T",
            rise,
            if heating {
                power * 11351.979345381458
            } else {
                0.
            },
            1e-6,
        );
        // Terminal slopes include the series resistors and thermal feedback.
        for (drive, bias, probe) in [
            ("Vb", 0.8, "i(vc)"),
            ("Vb", 0.8, "i(vb)"),
            ("Vc", 1.2, "i(vc)"),
        ] {
            let step = 1e-5;
            let dc = b.z(
                &format!("{deck}\n.dc {drive} {} {} {step}", bias - step, bias + step),
                &["dc", "--probe", probe],
                false,
            );
            assert_eq!(dc.len(), 3);
            let ac = b.z(
                &deck,
                &["ac", "--source", drive, "--probe", probe, "--start", "1"],
                false,
            );
            near(probe, ac[0][1], (dc[2][1] - dc[0][1]) / (2. * step), 1e-6);
        }
    }
}

#[test]
fn sg13g2_vbic_ac_ft_fmax_and_thermal_pole() {
    let Some(b) = Bench::new(VB) else { return };
    let deck = vbic_q(true);
    let grid = "dec 10 1meg 1t";
    let forward = ac_grid(&b, &deck, grid, true);
    let reverse = ac_grid(
        &b,
        &deck
            .replace("1.2 ac 0", "1.2 ac 1")
            .replace("0.8 ac 1", "0.8 ac 0"),
        grid,
        true,
    );
    assert_eq!((forward.len(), reverse.len()), (61, 61));
    // ngspice-47, log interpolation on this same grid. Files contain
    // source currents, i.e. [-Y21, -Y11] and [-Y22, -Y12].
    near("fT", ft(&forward), 144918679920.654, 1e-9);
    let y: Rows = forward
        .iter()
        .zip(&reverse)
        .map(|(f, r)| {
            assert_eq!(f[0], r[0]);
            [f.as_slice(), &r[1..]].concat()
        })
        .collect();
    // Mason's unilateral power gain U crosses one at fmax.
    let fmax = unity_crossing(&y, |r| {
        ((r[1] - r[7]).powi(2) + (r[2] - r[8]).powi(2)) / (4. * (r[3] * r[5] - r[7] * r[1]))
    });
    near("fmax", fmax, 204537686162.129, 1e-9);
    let response = |extra: &str| {
        b.z(
            &format!("{deck}\n{extra}\n.ac dec 1 1meg 1g"),
            &["ac", "--probe", "v(dt)"],
            true,
        )
    };
    let dt = response("");
    assert_eq!(dt.len(), 4);
    near("10 MHz thermal gain", dt[1][3], 60.680003197613, 1e-9);
    assert!(dt[3][3] < 0.04 * dt[0][3]);
    // An external shunt should be equivalent to adding the same C to Cth.
    let shunt = response("Ct dt 0 1p");
    let larger = change(
        &deck,
        "cth=4.287093850145173e-13",
        "cth=1.4287093850145173e-12",
    );
    let internal = b.z(
        &format!("{larger}\n.ac dec 1 1meg 1g"),
        &["ac", "--probe", "v(dt)"],
        false,
    );
    assert!(shunt[1][3] < 0.8 * dt[1][3]);
    for (p, q) in shunt.iter().zip(internal) {
        assert!(complex_error(&p[1..], &q[1..]) < 1e-9);
    }
}

#[test]
fn sg13g2_vbic_sp_matches_ngspice_across_thermal_pole() {
    let Some(b) = Bench::new(VB) else { return };
    let ports = |deck: &str| {
        deck.replace("ac 0", "ac 0 portnum 2 z0 50")
            .replace("ac 1", "ac 1 portnum 1 z0 50")
    };
    let grid = "sp dec 1 1meg 1t 0";
    let deck = format!("{}\n.{grid}", ports(&vbic_q(true)));
    let rows = b.table(&deck, &["sp"], true, |header, rows| {
        assert!(header
            .starts_with("frequency_hz,s11_re,s11_im,s12_re,s12_im,s21_re,s21_im,s22_re,s22_im,"));
        assert_eq!(rows.len(), 7);
    });
    // Keep an independent check when only the DSO is installed.
    let at_100_mhz = [
        0.9994397953993434,
        -3.694397670845072e-4,
        4.003062464378513e-6,
        1.1243690321297481e-4,
        -0.4430451153842871,
        7.843125583216124e-3,
        0.9998826823786706,
        -2.135921794709116e-5,
    ];
    for (x, y) in rows[2][1..9].iter().zip(at_100_mhz) {
        near("S at 100 MHz", *x, y, 1e-8);
    }
    near("S21 below pole", rows[0][5], -0.4671031132742187, 1e-9);
    if let Some(oracle) = b.ng(
        &ports(&bias(CORE, "dut sw_et=1")),
        grid,
        "s_1_1 s_1_2 s_2_1 s_2_2",
    ) {
        assert_eq!(rows.len(), oracle.len());
        for (p, q) in rows.iter().zip(oracle) {
            near("frequency", p[0], q[0], 1e-12);
            for j in [1, 3, 5, 7] {
                assert!(complex_error(&p[j..], &q[j..]) < 1e-8, "{p:?} vs {q:?}");
            }
        }
    }
}

#[test]
fn sg13g2_vbic_periodic_thermal_response_tracks_ac() {
    let Some(b) = Bench::new(VB) else { return };
    let deck = vbic_q(true);
    let ac = b.z(
        &deck,
        &["ac", "--probe", "v(dt)", "--start", "10meg"],
        false,
    );
    let driven = change(&deck, "0.8 ac 1", "0.8 sin(0.8 100u 10meg) ac 1");
    let driven = format!("{driven}\n.tran .25n 300n 0 .25n");
    let hb = b.z(
        &driven,
        &[
            "hb",
            "--fund",
            "10meg",
            "--harmonics",
            "5",
            "--probe",
            "v(dt)",
        ],
        true,
    );
    let pss = b.z(
        &driven,
        &["pss", "--period", "100n", "--probe", "v(dt)"],
        true,
    );
    // At 100 uV the fundamental is linear to a few ppm. Shooting samples
    // the peaks on a finite mesh, so allow a larger error on its swing.
    near("HB thermal fundamental", hb[1][3], 1e-4 * ac[0][3], 1e-5);
    near("HB thermal phase", hb[1][4], ac[0][4] - 90., 1e-5);
    near("PSS thermal swing", span(&pss), 2. * hb[1][3], 1e-3);
}

#[test]
fn sg13g2_vbic_temperature_and_noise() {
    let Some(b) = Bench::new(VB) else { return };
    let raw = bias(CORE, "dut sw_et=1 temp=310.15 dtemp=15");
    let q = change(&vbic_q(true), "selft=1", "selft=1 dtemp=15 temp=37");
    let generic = change(&raw, "vbic13_4t", "vbic");
    let ambient = format!("{}\n.temp 52", vbic_q(true));
    for deck in [&q, &raw, &generic, &ambient] {
        near("52 C Ic", op(&b, deck, "i(vc)"), -2.8578531034579e-4, 1e-9);
    }
    let load = |deck: &str| deck.replace("Vc c 0", "Rload dd c 1k\nVc dd 0");
    let grid = "noise v(c) Vb dec 1 1 1g";
    let rows = b.z(&format!("{}\n.{grid}", load(&q)), &["noise"], true);
    assert_eq!(rows.len(), 10);
    near("1 Hz output PSD", rows[0][1], 6.980965298978559e-14, 1e-6);
    near("1 GHz input PSD", rows[9][2], 3.762131631558621e-18, 1e-6);
    if let Some(oracle) = b.ng(
        &load(&raw),
        &format!("{grid}\nsetplot noise1"),
        "onoise_spectrum inoise_spectrum",
    ) {
        assert_eq!(rows.len(), oracle.len());
        for (p, q) in rows.iter().zip(oracle) {
            near("frequency", p[0], q[0], 1e-12);
            for j in [1, 2] {
                near("PSD", p[j], q[j].powi(2), 1e-6);
            }
        }
    }
}

// Evaluate just the products in the typical corner. El=2.5 um for l/v,
// mismatch disabled. Reject unfamiliar expressions instead of silently
// dropping a new geometry dependence from the oracle.
fn flatten(model: &str, nx: f64, temp: i32) -> String {
    let mut card = String::from(".model dut vbic13_4t\n");
    for line in model.lines().skip(1).take_while(|l| l.starts_with('+')) {
        let (key, expr) = line[1..].trim().split_once(" = ").unwrap();
        if key == "level" || key.ends_with("_max") {
            continue;
        }
        let expr = expr
            .trim_matches('\'')
            .replace("(Nx*0.25)", "size")
            .replace("**", "^");
        let value = expr
            .split('*')
            .map(|term| {
                let (base, pow) = term.split_once('^').unwrap_or((term, "1"));
                let x = match base {
                    "size" => nx / 4.,
                    "(4.0/Nx)" => 4. / nx,
                    "((temper+273)/300)" => f64::from(temp + 273) / 300.,
                    "sw_nqs" => 0.,
                    "(El/2.5)" | "(2.5/El)" | "selft" => 1.,
                    s if s.starts_with("vbic_") || s.ends_with("_fac_mm") => 1.,
                    s => number(s),
                };
                x.powf(number(pow))
            })
            .product::<f64>();
        card.push_str(&format!("+ {key}={value:e}\n"));
    }
    assert!(card.contains("kfn="));
    card
}

// [Ic, Ib] at Vbe=0.8 V and Vce=1.2 V, variant/temperature/Nx order.
const H1_PINS: [[f64; 2]; 18] = [
    [-8.21563387133975e-06, -5.700397924524037e-09],
    [-3.2862478425113584e-05, -2.2800355298224773e-08],
    [-0.00013350100724165634, -1.6183107366674054e-07],
    [-0.0005339857370692674, -6.47300487904845e-07],
    [-0.0009192053949299978, -2.3439123272885054e-06],
    [-0.0036759114680429, -9.372785812117312e-06],
    [-2.1227980780302858e-05, -1.0071961334401358e-08],
    [-8.471986211838756e-05, -4.020067412291439e-08],
    [-0.0003258226100766731, -4.1158276671560134e-07],
    [-0.0012768366392177932, -1.612852431109868e-06],
    [-0.0022832337738958597, -8.094449910317492e-06],
    [-0.008610087351126339, -3.01996173225072e-05],
    [-2.6307576557135087e-05, -1.801002194601331e-08],
    [-0.00010493568301522815, -7.18438810665134e-08],
    [-0.00035469115664118686, -4.945620707685894e-07],
    [-0.0013876994228137207, -1.933691851752073e-06],
    [-0.0019003102382312738, -1.1432508700739974e-05],
    [-0.007349500219094432, -4.096796038677297e-05],
];
#[test]
fn h1_gummel_output_teeth() {
    gummel_output();
}
fn gummel_output() -> Option<()> {
    let b = Bench::new(VB)?;
    let path = find(&[
        "pdk_models/ihp-sg13g2-models/models/sg13g2_hbt_mod.lib",
        "models/sg13g2_hbt_mod.lib",
        "sg13g2_hbt_mod.lib",
    ])?;
    let corner = path.with_file_name("cornerHBT.lib");
    let mut complete = corner.is_file();
    if !complete {
        eprintln!("SKIPPING optional HBT model cornerHBT.lib wrapper. Running flattened cores.");
    }
    let bytes = fs::read(path).unwrap();
    let lib = String::from_utf8_lossy(&bytes);
    for (v, name) in ["npn13G2", "npn13G2l", "npn13G2v"].iter().enumerate() {
        let Some((_, body)) = lib.split_once(&format!(".subckt {name} ")) else {
            assert_ne!(v, 0);
            complete = false;
            eprintln!("SKIPPING optional HBT model {name} absent in library");
            continue;
        };
        let model = body.split_once(".model ").unwrap().1;
        for (i, temp) in [-40, 27, 125].into_iter().enumerate() {
            for (j, nx) in [1., 4.].into_iter().enumerate() {
                let label = format!("{name} Nx={nx} T={temp}");
                let card = flatten(model, nx, temp);
                b.record(&label, &card);
                let deck = format!("{}\n.temp {temp}", bias(&card, "dut sw_et=0"));
                let pins = H1_PINS[6 * v + 2 * i + j];
                // Exercise the real X-card path as well as the independently
                // flattened N-card. At DC the substrate network is idle.
                if corner.is_file() {
                    let wrapper = format!(
                        "{DC}\n.temp {temp}\n.lib \"{}\" hbt_typ\nX1 c b 0 0 {name} Nx={nx} selft=0",
                        corner.display()
                    );
                    near(&label, op(&b, &wrapper, "i(vc)"), pins[0], 1e-9);
                    near(&label, op(&b, &wrapper, "i(vb)"), pins[1], 1e-7);
                    if v == 0 && temp == 27 && nx == 4. {
                        let mutant = change(&wrapper, "Nx=4", "Nx=5");
                        tooth(
                            "H1 wrapper Nx 4->5 Ic",
                            op(&b, &wrapper, "i(vc)"),
                            op(&b, &mutant, "i(vc)"),
                            pins[0],
                            1e-9,
                        );
                    }
                }
                for (sweep, index) in [("dc Vb 0.76 0.84 0.02", 2), ("dc Vc 0.6 1.4 0.2", 3)] {
                    let ng = b.ng(&deck, sweep, "i(vc) i(vb)");
                    for (col, probe, tol) in [(0, "i(vc)", 1e-9), (1, "i(vb)", 1e-7)] {
                        let rows = b.z(
                            &format!("{deck}\n.{sweep}"),
                            &["dc", "--probe", probe],
                            false,
                        );
                        assert_eq!(rows.len(), 5);
                        assert!(rows.iter().all(|p| p[1] < 0.));
                        if index == 2 {
                            assert!(
                                rows.windows(2).all(|p| p[0][1] > p[1][1]),
                                "{label} {probe} Gummel"
                            );
                        }
                        near(&label, rows[index][1], pins[col], tol);
                        if let Some(ref oracle) = ng {
                            assert_eq!(rows.len(), oracle.len());
                            for (p, q) in rows.iter().zip(oracle) {
                                near(sweep, p[0], q[0], 1e-12);
                                near(&format!("{label} {probe} {sweep}"), p[1], q[col + 1], tol);
                            }
                        }
                    }
                }
                if v == 0 && temp == 27 {
                    let clean = op(&b, &deck, "i(vc)");
                    if nx == 1. {
                        let mutant = change(&deck, "+ is=1.2025e-17", "+ is=1.2037025e-17");
                        tooth(
                            "H1 is +0.1% Ic",
                            clean,
                            op(&b, &mutant, "i(vc)"),
                            pins[0],
                            1e-9,
                        );
                    } else {
                        let mutant = bias(&flatten(model, 5., temp), "dut sw_et=0");
                        tooth(
                            "H1 Nx 4->5 Ic",
                            clean,
                            op(&b, &mutant, "i(vc)"),
                            pins[0],
                            1e-9,
                        );
                    }
                }
            }
            // The PDK fits Rbx and Re with non-unit exponents. Exact 4x is
            // the independent parallel-finger invariant at fixed geometry.
            let unit = flatten(model, 1., temp);
            let four_card = flatten(model, 4., temp);
            let saturation =
                |card: &str| number(card.split_once("+ is=").unwrap().1.lines().next().unwrap());
            assert_eq!(
                saturation(&four_card),
                4. * saturation(&unit),
                "{name} Nx scaling of Is"
            );
            let single = format!("{}\n.temp {temp}", bias(&unit, "dut sw_et=0"));
            for probe in ["i(vc)", "i(vb)"] {
                let one = op(&b, &single, probe);
                let four = op(&b, &single.replace("sw_et=0", "sw_et=0 m=4"), probe);
                near("four parallel unit fingers", four, 4. * one, 1e-9);
            }
        }
    }
    complete.then_some(())
}
#[test]
fn h2_thermal_ports_teeth() {
    thermal_ports();
}
fn thermal_ports() -> Option<()> {
    let b = Bench::new(HI)?;
    let card = hicum()?;
    let cold = [-0.0016141038718607281, 0.];
    let pins = [
        [cold, cold, cold],
        [
            cold,
            [-0.0017114986648977882, 2.2847787790319387],
            [-0.0016747227717460937, 1.4322791231725347],
        ],
        [
            cold,
            [-0.0017122203023944712, 2.301387617245183],
            [-0.0016751477089387648, 1.4421987096300057],
        ],
    ];
    for (flsh, refs) in pins.iter().enumerate() {
        let model = change(&card, "flsh=0", &format!("flsh={flsh}"));
        b.record(&format!("HiCUM flsh={flsh}"), &model);
        for (port, pins) in ["0 dut", "t dut", "t dut\nRt t 0 2000"].iter().enumerate() {
            let deck = bias(&model, pins);
            let ic = op(&b, &deck, "i(vc)");
            let dt = if port == 0 { 0. } else { op(&b, &deck, "v(t)") };
            near("H2 Ic", ic, refs[port][0], 1e-9);
            near("H2 delta-T", dt, refs[port][1], 1e-9);
            // ngspice itself has a floating row for the idle open terminal.
            if !(flsh == 0 && port == 1) {
                if let Some(r) = b.ng(&deck, "op", if port == 0 { "i(vc)" } else { "i(vc) v(t)" }) {
                    near("H2 Ic", ic, r[0][1], 1e-9);
                    if port > 0 {
                        near("H2 delta-T", dt, r[0][2], 1e-9);
                    }
                }
            }
            if flsh > 0 && port == 1 {
                let power = -1.2 * ic - 0.8 * op(&b, &deck, "i(vb)");
                near("H2 power balance", dt, power * 1113.4, 0.02);
                let bad = change(&deck, "rth=1113.4", "rth=1124.534");
                tooth(
                    "H2 rth +1% delta-T",
                    dt,
                    op(&b, &bad, "v(t)"),
                    refs[port][1],
                    1e-9,
                );
            }
        }
    }
    Some(())
}

fn complex_error(a: &[f64], b: &[f64]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1]) / b[0].hypot(b[1])
}
fn ft(y: &Rows) -> f64 {
    unity_crossing(y, |r| r[1].hypot(r[2]) / r[3].hypot(r[4]))
}
fn unity_crossing(y: &Rows, ratio: impl Fn(&[f64]) -> f64) -> f64 {
    let gain = |r: &[f64]| ratio(r).ln();
    let pair = y
        .windows(2)
        .find(|p| gain(&p[0]) >= 0. && gain(&p[1]) < 0.)
        .expect("no unity gain crossing");
    let u = gain(&pair[0]) / (gain(&pair[0]) - gain(&pair[1]));
    pair[0][0] * (pair[1][0] / pair[0][0]).powf(u)
}
fn ac(b: &Bench, deck: &str, replay: bool) -> Rows {
    let rows = ac_grid(b, deck, "dec 10 1meg 100g", replay);
    assert_eq!(rows.len(), 51);
    rows
}
fn ac_grid(b: &Bench, deck: &str, grid: &str, replay: bool) -> Rows {
    let run = |probe: &str| {
        b.z(
            &format!("{deck}\n.ac {grid}"),
            &["ac", "--probe", probe],
            replay,
        )
    };
    let ic = run("i(vc)");
    let ib = run("i(vb)");
    assert_eq!(ic.len(), ib.len());
    ic.iter()
        .zip(ib)
        .map(|(c, b)| vec![c[0], c[1], c[2], b[1], b[2]])
        .collect()
}
fn admittance(nqs: bool) -> Option<()> {
    // ngspice Ic and complex -Y21 at 100 GHz with Vbe=750 mV.
    let pins = [
        [
            [
                -2.3693901890761704e-5,
                -0.0006425624956233789,
                0.0013601668014986375,
            ],
            [
                -2.3693901890761704e-5,
                -0.0005805462997212704,
                0.001489130232796303,
            ],
        ],
        [
            [
                -0.00028381557721385287,
                -0.00844547944863541,
                0.017874015367371397,
            ],
            [
                -0.00028381557721385287,
                -0.008333956365371285,
                0.018303261962076676,
            ],
        ],
    ];
    let mut complete = true;
    for (i, name) in [VB, HI].iter().enumerate() {
        let Some(b) = Bench::new(name) else {
            complete = false;
            continue;
        };
        let card = if i == 0 {
            if nqs {
                change(CORE, "td=0.0", "td=2.8e-13")
            } else {
                CORE.into()
            }
        } else {
            let h = hicum()?;
            if nqs {
                change(&h, "flnqs=0", "flnqs=1")
            } else {
                h
            }
        };
        b.record(&format!("{name} NQS={nqs}"), &card);
        let deck =
            bias(&card, if i == 0 { "dut sw_et=0" } else { "0 dut" }).replace("0.8 ac", "0.75 ac");
        let pin = pins[i][usize::from(nqs)];
        let ic = op(&b, &deck, "i(vc)");
        near("Ic", ic, pin[0], 1e-9);
        if let Some(r) = b.ng(&deck, "op", "i(vc)") {
            near("Ic", ic, r[0][1], 1e-9);
        }
        for forward in [true, false] {
            let drive = if forward {
                deck.clone()
            } else {
                deck.replace("1.2 ac 0", "1.2 ac 1")
                    .replace("0.75 ac 1", "0.75 ac 0")
            };
            let rows = ac(&b, &drive, forward);
            let reference = b.ng(&drive, "ac dec 10 1meg 100g", "i(vc) i(vb)");
            if let Some(ref oracle) = reference {
                assert_eq!(oracle.len(), rows.len());
                for (a, q) in rows.iter().zip(oracle) {
                    near("AC frequency", a[0], q[0], 1e-12);
                    for j in [1, 3] {
                        assert!(
                            complex_error(&a[j..], &q[j..]) < 1e-9,
                            "{name} forward={forward} Y {a:?} vs {q:?}"
                        );
                    }
                }
            }
            if forward {
                assert!(complex_error(&rows[50][1..], &pin[1..]) < 1e-9);
                let frequency = ft(&rows);
                let ft_pins = [
                    [31419696830.28611, 32128490714.198704],
                    [24822672094.792976, 24920962982.2219],
                ];
                near("fT pin", frequency, ft_pins[i][usize::from(nqs)], 1e-9);
                eprintln!("{name} NQS={nqs} fT={frequency:e}");
                if let Some(oracle) = reference {
                    near("fT", frequency, ft(&oracle), 1e-9);
                }
                if !nqs && i == 0 {
                    let bad = ac(&b, &change(&drive, "tf=2.08e-13", "tf=2.1008e-13"), false);
                    tooth(
                        "H3 tf +1% fT",
                        frequency,
                        ft(&bad),
                        ft_pins[i][usize::from(nqs)],
                        1e-9,
                    );
                    tooth("H3 tf +1% Re Y21", rows[50][1], bad[50][1], pin[1], 1e-9);
                }
            }
        }
    }
    complete.then_some(())
}
#[test]
fn h3_ce_y_ft_teeth() {
    admittance(false);
}
#[test]
fn h6_nqs_dc_ac() {
    admittance(true);
}
#[test]
fn h6_real_terminal_teeth() {
    use zams_osdi::{OsdiError, OsdiLibrary, ParamScope, SlotClass};
    let dir = native::build_dir();
    let lib = dir.join("domains.osdi");
    native::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_domains.c"),
        &lib,
        &[],
    );
    // SAFETY: this is the repository's audited, locally built scalar fixture.
    let library = unsafe { OsdiLibrary::load(lib) }.unwrap();
    let qualify = |fault| {
        let mut device = library.instance("domains").unwrap();
        device
            .set_int_param(ParamScope::Instance, "fault", fault)
            .unwrap();
        let arena = device.setup(300.15, &[0, 1, 2], 3).unwrap();
        assert_eq!(arena.scatter().slot_class[0], SlotClass::Terminal);
        arena.purity_report().require_charge_conservation()
    };
    qualify(0).unwrap();
    // Mode 5 adds dQ[terminal 0]/dV[gi] in limited evaluation only.
    assert_eq!(
        qualify(5),
        Err(OsdiError::ChargeNotConserved { max_col_sum: 1e-13 })
    );
    eprintln!("teeth H6 terminal leak: clean PASS, mutant FAIL ChargeNotConserved");
}

#[test]
fn h4_psd_teeth() {
    psd();
}
fn psd() -> Option<()> {
    let pins = [
        [
            2.100229048752038e-16,
            3.640485699021949e-17,
            1.904305220172104e-17,
            1.7306871722869087e-17,
            1.7133253674806115e-17,
            1.7115891852223217e-17,
            1.7114153892442876e-17,
            1.7113802347772468e-17,
            1.7096011004365237e-17,
            1.548751541740792e-17,
        ],
        [
            2.7256838032874945e-15,
            3.2420803883189126e-16,
            8.406046238633071e-17,
            6.00457047417668e-17,
            5.764422897656098e-17,
            5.740408132548427e-17,
            5.738005910728486e-17,
            5.737691161422636e-17,
            5.730216784848413e-17,
            5.0716502594543484e-17,
        ],
        [
            1.0026087758501437e-15,
            3.3753584933675564e-16,
            2.7102855668541567e-16,
            2.6437782742017957e-16,
            2.6371275448341024e-16,
            2.6364624616797157e-16,
            2.636394931611795e-16,
            2.636286007619995e-16,
            2.6260983386413947e-16,
            1.8961266424692688e-16,
        ],
        [
            1.002608775850608e-15,
            3.3753584933685973e-16,
            2.7102855668548347e-16,
            2.6437782742024317e-16,
            2.6371275448347256e-16,
            2.636462461680093e-16,
            2.6363949315871263e-16,
            2.6362860050910855e-16,
            2.6260980866657315e-16,
            1.896108454737487e-16,
        ],
    ];
    let mut complete = true;
    for (i, name) in [VB, HI].iter().enumerate() {
        let Some(b) = Bench::new(name) else {
            complete = false;
            continue;
        };
        for flag in 0..2 {
            let mut deck = stage(LNA);
            if i == 0 {
                deck = change(
                    &deck,
                    "sw_et=0",
                    if flag == 0 {
                        "sw_et=0 m=1"
                    } else {
                        "sw_et=0 m=4"
                    },
                );
            } else {
                let h = hicum()?;
                let card = change(&h, "flcono=0", &format!("flcono={flag}"));
                b.record(&format!("HiCUM flcono={flag}"), &card);
                deck = change(&deck, CORE, &card).replace("dut sw_et=0", "0 dut");
            }
            let noise = |src: &str| {
                b.z(
                    &format!("{src}\n.noise v(c) Vin dec 1 1 1g"),
                    &["noise"],
                    false,
                )
            };
            let rows = noise(&deck);
            // SPICE M counts independent copies. Native VBIC m also multiplies
            // shot noise after scaling the branch currents.
            let oracle = if i == 0 && flag == 1 {
                let copies = (1..=4)
                    .map(|n| format!("N{n} c b 0 0 dut sw_et=0 m=1"))
                    .collect::<Vec<_>>()
                    .join("\n");
                change(&deck, "N1 c b 0 0 dut sw_et=0 m=4", &copies)
            } else {
                deck.clone()
            };
            let reference = b.ng(
                &oracle,
                "noise v(c) Vin dec 1 1 1g\nsetplot noise1",
                "onoise_spectrum inoise_spectrum",
            );
            let pin = pins[2 * i + flag];
            assert_eq!(rows.len(), pin.len());
            for (k, row) in rows.iter().enumerate() {
                near("output PSD", row[1], pin[k], 1e-6);
                if let Some(ref oracle) = reference {
                    assert_eq!(rows.len(), oracle.len());
                    near("frequency", row[0], oracle[k][0], 1e-12);
                    for j in [1, 2] {
                        near("PSD", row[j], oracle[k][j].powi(2), 1e-6);
                    }
                }
            }
            if i == 0 {
                let (name, bad) = if flag == 0 {
                    (
                        "H4 kfn x1.01 PSD",
                        change(&deck, "kfn=2.4e-08", "kfn=2.424e-08"),
                    )
                } else {
                    ("H4 m dropped PSD", change(&deck, " m=4", ""))
                };
                tooth(name, rows[0][1], noise(&bad)[0][1], pin[0], 1e-6);
            }
        }
    }
    complete.then_some(())
}

fn sample(wave: &Rows, time: f64) -> f64 {
    let i = wave.partition_point(|p| p[0] < time);
    if i == 0 {
        return wave[0][1];
    }
    if i == wave.len() {
        return wave[i - 1][1];
    }
    let (a, b) = (&wave[i - 1], &wave[i]);
    a[1] + (b[1] - a[1]) * (time - a[0]) / (b[0] - a[0])
}
fn span(rows: &[Vec<f64>]) -> f64 {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for p in rows {
        lo = lo.min(p[1]);
        hi = hi.max(p[1]);
    }
    assert!(hi > lo);
    hi - lo
}
fn waveform_error(rows: &Rows, oracle: &Rows) -> f64 {
    near(
        "stop",
        rows.last().unwrap()[0],
        oracle.last().unwrap()[0],
        1e-10,
    );
    assert_eq!(rows[0][0], 0.);
    assert_eq!(oracle[0][0], 0.);
    rows.iter()
        .map(|p| (p[1] - sample(oracle, p[0])).abs())
        .fold(0., f64::max)
}
fn tight_reference(b: &Bench, deck: &str, step: &str, stop: &str, probe: &str) -> Rows {
    let command = format!("tran {step} {stop} 0 {step}");
    b.ng(deck, &command, probe).unwrap_or_else(|| {
        b.tran(
            &format!("{deck}\n.options reltol=1e-8\n.{command}"),
            probe,
            false,
        )
    })
}
#[test]
fn h5_thermal_pulse_teeth() {
    thermal_pulse();
}
fn thermal_pulse() -> Option<()> {
    let b = Bench::new(VB)?;
    // VBIC 4t keeps delta-T internal. Observe the resulting collector current
    // throughout heating and cooldown, including both edges, on accepted steps.
    let card = change(CORE, "cth=4.287093850145173e-13", "cth=4.29e-13");
    b.record("thermal pulse", &card);
    let deck = format!(
        "pulse
Vc c 0 1.2
Vb b 0 pulse(0.7 0.9 5n 1n 1n 80n 200n)
N1 c b 0 0 dut sw_et=1
{card}"
    );
    let oracle = tight_reference(&b, &deck, "5p", "150n", "i(vc)");
    let swing = span(&oracle);
    assert!(swing > 0.0015);
    for step in ["0.1n", "50n"] {
        let error = |s: &str| {
            let wave = b.tran(&format!("{s}\n.tran {step} 150n"), "i(vc)", false);
            waveform_error(&wave, &oracle) / swing
        };
        let clean = error(&deck);
        let mutant = error(&change(&deck, "cth=4.29e-13", "cth=1e-12"));
        eprintln!("H5 {step} max |dIc|/swing={clean:e}");
        assert!(
            clean <= 1e-3 && mutant > 1e-3 && mutant.is_finite(),
            "{step}: {clean} {mutant}"
        );
        eprintln!("teeth H5 cth thermal swing {step}: clean PASS, mutant FAIL ({mutant:e})");
    }
    Some(())
}

// The first ten columns are the pinned RF data. Check the additional noise
// and stability columns too, so replay still compares the entire CLI output.
const RF_HEADER: &str = "frequency_hz,s11_re,s11_im,s12_re,s12_im,s21_re,s21_im,s22_re,s22_im,nf_db,nfmin_db,rn_ohm,gamma_opt_re,gamma_opt_im,k,delta_mag,mu,mu_prime";
fn check_rf_grid(header: &str, rows: &[Vec<f64>]) -> Result<(), String> {
    if header != RF_HEADER {
        return Err(format!("unexpected S-parameter CSV header {header}"));
    }
    if rows.len() != 9 {
        return Err(format!("expected 1–9 GHz sweep, got {} rows", rows.len()));
    }
    for (i, row) in rows.iter().enumerate() {
        if row.len() != 18 {
            return Err(format!("expected 18 fields at row {i}, got {}", row.len()));
        }
        if row[0] != (i + 1) as f64 * 1e9 {
            return Err(format!("unexpected frequency {} at row {i}", row[0]));
        }
    }
    Ok(())
}

#[test]
fn rf_csv_rejects_missing_noise_figure_and_wrong_grid_without_models() {
    let mut rows: Rows = (1..=9)
        .map(|ghz| {
            let mut row = vec![0.; 18];
            row[0] = f64::from(ghz) * 1e9;
            row
        })
        .collect();
    check_rf_grid(RF_HEADER, &rows).unwrap();
    assert!(check_rf_grid(&RF_HEADER.replace(",nf_db", ""), &rows).is_err());
    assert!(check_rf_grid(RF_HEADER, &rows[..8]).is_err());
    rows.swap(0, 1);
    assert!(check_rf_grid(RF_HEADER, &rows).is_err());
    rows.swap(0, 1);
    rows[4].remove(9);
    assert!(check_rf_grid(RF_HEADER, &rows).is_err());
}

#[test]
fn r1_s_parameters_nf_teeth() {
    s_parameters_nf();
}
fn s_parameters_nf() -> Option<()> {
    let b = Bench::new(VB)?;
    let ce = stage(LNA);
    let source = "Vin in 0 dc 0.78 ac 1 sin(0.78 0.05 5g)\nRs in b 50";
    let ports = change(
        &ce,
        source,
        "P1 b bias port=1 z0=50\nVbias bias 0 0.78\nP2 c dd port=2 z0=50",
    );
    let grid = "lin 9 1g 9g";
    let deck = format!("{ports}\n.sp {grid}");
    let rows = b.z(&deck, &["sp"], true);
    // A 2 V Thevenin excitation launches a unit incident voltage wave.
    // Subtract it at the driven port to recover the reflected wave.
    for j in 0..2 {
        let drive = change(
            &ce,
            source,
            &format!(
                "Vin in 0 dc 0.78 ac {}\nRs in b 50\nVo load 0 dc 1.5 ac {}\nRl load c 50 noisy=0",
                2 - 2 * j,
                2 * j
            ),
        );
        if let Some(oracle) = b.ng(&drive, &format!("ac {grid}"), "v(b) v(c)") {
            assert_eq!(rows.len(), oracle.len());
            for (p, q) in rows.iter().zip(oracle) {
                near("S frequency", p[0], q[0], 1e-12);
                for i in 0..2 {
                    let k = 1 + 4 * i + 2 * j;
                    let expected = [q[1 + 2 * i] - f64::from(i == j), q[2 + 2 * i]];
                    assert!(
                        complex_error(&p[k..], &expected) < 1e-6,
                        "S{}{} {p:?} vs {expected:?}",
                        i + 1,
                        j + 1
                    );
                }
            }
        }
        if j == 0 {
            if let Some(noise) = b.ng(
                &drive,
                &format!("noise v(c) Vin {grid}\nsetplot noise1"),
                "inoise_spectrum",
            ) {
                assert_eq!(rows.len(), noise.len());
                for (p, q) in rows.iter().zip(noise) {
                    near("noise frequency", p[0], q[0], 1e-12);
                    // Remove the source noise at circuit temperature before referring
                    // the added noise to the standard 290 K source.
                    let te = q[1].powi(2) / (4. * 1.380649e-23 * 50.) - 300.15;
                    near("NF dB", p[9], 10. * (1. + te / 290.).log10(), 1e-6);
                }
            }
        }
    }
    let pin: [f64; 10] = [
        5e9,
        0.999_369_617_929_097,
        -0.016760950869592634,
        0.0008107794130039289,
        0.004854995276691514,
        -0.20895032553684967,
        0.0413618131369901,
        0.7794599009333512,
        -0.2621058071338503,
        11.822685,
    ];
    for (i, expected) in pin.into_iter().enumerate() {
        near("5 GHz S/NF", rows[4][i], expected, 1e-6);
    }
    let bad = b.z(&change(&deck, "Cl c 0 100f", "Cl c 0 101f"), &["sp"], false);
    tooth("R1 Cl +1% Im S21", rows[4][6], bad[4][6], pin[6], 1e-6);
    Some(())
}

// Resample a complete period aligned to the source, excluding the duplicate
// right endpoint. The factor of two converts positive-frequency DFT to peak.
fn dft(wave: &Rows, k: usize) -> [f64; 2] {
    assert!(wave[0][0] < 11.6e-9 && wave.last().unwrap()[0] >= 11.8e-9);
    const N: usize = 4096;
    let mut z = [0., 0.];
    for i in 0..N {
        let u = i as f64 / N as f64;
        let x = sample(wave, (58. + u) / 5e9) * 2. / N as f64;
        let (s, c) = (std::f64::consts::TAU * k as f64 * u).sin_cos();
        z[0] += x * c;
        z[1] -= x * s;
    }
    z
}
#[test]
fn r1_driven_hb() {
    let Some(b) = Bench::new(VB) else { return };
    b.record("LNA", CORE);
    let deck = stage(LNA);
    let hb = b.z(
        &deck,
        &["hb", "--fund", "5g", "--harmonics", "9", "--probe", "v(c)"],
        true,
    );
    assert_eq!(hb.len(), 10);
    // ngspice exact-period DFT (peak volts, degrees) for offline runs.
    let pins = [
        (
            "0.2p",
            [
                (0.03800376048902, 28.9877810105),
                (0.0070063135159, -76.479621025),
                (0.00084101079841, -174.9739646),
            ],
        ),
        (
            "0.1p",
            [
                (0.03800392231463, 28.9878512307),
                (0.00700644599061, -76.479446377),
                (0.00084104748232, -174.97366767),
            ],
        ),
    ];
    let rectangular = |amp: f64, phase: f64| {
        let (s, c) = phase.to_radians().sin_cos();
        [amp * c, amp * s]
    };
    let mut previous = [f64::INFINITY; 3];
    for (step, pinned) in pins {
        let wave = b.ng(&deck, &format!("tran {step} 12n 10n {step}"), "v(c)");
        for k in 1..=3 {
            let p = &hb[k];
            assert_eq!(p[1], k as f64);
            let (amp, phase) = pinned[k - 1];
            let pin = rectangular(amp, phase);
            let expected = wave.as_ref().map_or(pin, |w| dft(w, k));
            assert!(complex_error(&expected, &pin) < 1e-4);
            let err = complex_error(&rectangular(p[3], p[4]), &expected);
            eprintln!("R1 H{k} {step} complex relative error {err:e}");
            assert!(err < previous[k - 1] && (step != "0.1p" || err <= 1e-4));
            previous[k - 1] = err;
        }
    }
}
#[test]
fn r2_sine_transient() {
    let Some(b) = Bench::new(VB) else { return };
    let deck = stage(LNA);
    let tran = LNA.lines().find(|line| line.starts_with(".tran ")).unwrap();
    let actual = b.tran(&format!("{deck}\n{tran}"), "v(c)", true);
    let oracle = tight_reference(&b, &deck, "0.05p", "0.4n", "v(c)");
    let err = waveform_error(&actual, &oracle);
    let steps = actual.len() - 1;
    eprintln!("R2 {steps} accepted steps, max error {err:e} V");
    assert!(steps <= 400 && err <= 0.0005);
}
fn oscillation(wave: &Rows) -> [f64; 2] {
    let tail = &wave[wave.partition_point(|p| p[0] < 10e-9)..];
    let crossings = tail
        .windows(2)
        .filter(|p| p[0][1] < 0. && p[1][1] >= 0.)
        .map(|p| {
            let (a, b) = (&p[0], &p[1]);
            a[0] - a[1] * (b[0] - a[0]) / (b[1] - a[1])
        })
        .collect::<Vec<_>>();
    assert!(
        crossings.len() >= 8,
        "no sustained differential oscillation"
    );
    [
        (crossings.len() - 1) as f64 / (crossings.last().unwrap() - crossings[0]),
        span(tail) / 2.,
    ]
}
#[test]
fn r3_autonomous_hb_teeth() {
    autonomous_hb();
}
fn autonomous_hb() -> Option<()> {
    let b = Bench::new(VB)?;
    let deck = stage(VCO);
    let run = |s: &str, replay| {
        let wave = b.z(
            &format!("{s}\n.tran 1p 12n 0 1p"),
            &[
                "pss",
                "--autonomous",
                "--engine",
                "hb",
                "--probe",
                "v(p,n)",
                "--fund",
                "5g",
                "--harmonics",
                "13",
            ],
            replay,
        );
        [wave.last().unwrap()[0].recip(), span(&wave) / 2.]
    };
    let hb = run(&deck, true);
    let mut last = [f64::INFINITY; 2];
    let mut f0 = 0.;
    for (step, pin) in [
        ("0.5p", [4991734845.5774145, 0.07563543732999312]),
        ("0.2p", [4991820681.455527, 0.07563550392055207]),
    ] {
        let reference = b
            .ng(&deck, &format!("tran {step} 12n 10n {step}"), "v(p,n)")
            .as_ref()
            .map_or(pin, oscillation);
        near("f0 pin", reference[0], pin[0], 1e-4);
        near("amplitude pin", reference[1], pin[1], 1e-3);
        let errors = [rel(hb[0], reference[0]), rel(hb[1], reference[1])];
        eprintln!("R3 {step} HB {hb:?}, transient {reference:?}, relative {errors:?}");
        assert!(errors[0] < last[0] && errors[1] < last[1]);
        last = errors;
        f0 = reference[0];
    }
    assert!(last[0] <= 1e-4 && last[1] <= 1e-3);
    let mutant = change(&deck, "Lp dd p 1n", "Lp dd p 1.001n");
    let bad = run(&change(&mutant, "Ln dd n 1n", "Ln dd n 1.001n"), false);
    tooth("R3 tank L +0.1% f0", hb[0], bad[0], f0, 1e-4);
    Some(())
}

// Each group returns None if any required model, card or variant was skipped.
// Count the local terminal fixture separately from real model coverage.
#[test]
#[ignore = "requires the complete HBT model bundle"]
fn certify_all_mutations() -> Result<(), &'static str> {
    h6_real_terminal_teeth();
    let groups = [
        ("H1", gummel_output()),
        ("H2", thermal_ports()),
        ("H3", admittance(false)),
        ("H4", psd()),
        ("H5", thermal_pulse()),
        ("R1", s_parameters_nf()),
        ("R3", autonomous_hb()),
    ];
    let mut skipped = 0;
    for (name, result) in groups {
        if result.is_none() {
            eprintln!("{name} skipped or incomplete");
            skipped += 1;
        }
    }
    eprintln!("HBT/RF mutation groups: executed={} skipped={skipped} (local terminal fixture passed separately)", groups.len() - skipped);
    if skipped > 0 {
        return Err("HBT/RF certification requires all model assets");
    }
    Ok(())
}
