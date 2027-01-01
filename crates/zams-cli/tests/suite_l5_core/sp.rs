#[path = "../support/analysis_command.rs"]
mod analysis_command;
#[path = "../support/json.rs"]
mod json;
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{
    fs,
    path::PathBuf,
    process::{Command, Output},
};

const PYTHON: &str = if cfg!(windows) { "python" } else { "python3" };

struct Bench(PathBuf);
impl Bench {
    fn new() -> Self {
        Self(test_dir::create("zams-rf"))
    }
    fn run(&self, file: &str, deck: &str, args: &[&str]) -> Output {
        self.analysis("sp", file, deck, args)
    }
    fn analysis(&self, analysis: &str, file: &str, deck: &str, args: &[&str]) -> Output {
        fs::write(self.0.join(file), deck).unwrap();
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
        if let Some(pair) = args.windows(2).find(|pair| pair[0] == "--threads") {
            cmd.env("RAYON_NUM_THREADS", pair[1]);
        }
        cmd.current_dir(&self.0)
            .args(analysis_command::args(analysis))
            .args(["--netlist", file])
            .args(args)
            .output()
            .unwrap()
    }
    fn read(&self, file: &str) -> String {
        fs::read_to_string(self.0.join(file)).unwrap()
    }
}
impl Drop for Bench {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
fn success(out: Output) -> String {
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}
fn csv(text: &str) -> Vec<Vec<f64>> {
    text.lines()
        .skip(1)
        .map(|l| l.split(',').map(|x| x.parse().unwrap()).collect())
        .collect()
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 2e-12, "{a} != {b}");
}

#[test]
fn touchstone_v2_ignores_later_option_lines_in_header_and_network_data() {
    let bench = Bench::new();
    let deck = r#"simulator lang=spectre
P1 (p1 0) port r=50 num=1
N1 (p1 0) nport file="load.s1p"
sp1 sp ports=[P1] start=1G stop=2G lin=2"#;
    let network = "[Version] 2.0
# GHz S RI R 50
[Number of Ports] 1
[Number of Frequencies] 2
[Network Data]
1 -0.25 0
2 -0.25 0
[End]";
    for before in ["[Number of Ports]", "1 -0.25 0"] {
        let text = network.replace(before, &format!("# Hz S MA R 75\n{before}"));
        fs::write(bench.0.join("load.s1p"), text).unwrap();
        let rows = csv(&success(bench.run("host.scs", deck, &[])));
        assert_eq!(rows.len(), 3);
        for (row, hz) in rows.iter().zip([1e9, 1.5e9, 2e9]) {
            assert_eq!(row[0], hz);
            close(row[1], -0.25);
            close(row[2], 0.);
        }
    }
}

#[test]
fn comma_separated_nport_terminals_connect_both_ports_in_dc() {
    // #426: a comma attached to a terminal must not create a new node.
    let bench = Bench::new();
    fs::write(
        bench.0.join("pad.s2p"),
        "[Version] 2.0
# GHZ S RI R 50
[Number of Ports] 2
[Two-Port Data Order] 21_12
[Number of Frequencies] 2
[Network Data]
1 0 0 0.5 0 0.5 0 0 0
2 0 0 0.5 0 0.5 0 0 0
[End]",
    )
    .unwrap();
    let deck = "matched pad
V1 in 0 1
Y1 in, 0, out, 0 nport file=\"pad.s2p\"
Rload out 0 50
.op";
    let result = success(bench.analysis("dc", "pad.sp", deck, &["--probe", "v(out)"]));
    close(cell(&result, 0, "v(out)"), 0.5);
}

#[test]
fn cascaded_nport_and_w_terminals_appear_in_default_and_save_all_outputs() {
    let b = Bench::new();
    // Two 20-ohm series networks or two 1-ohm lines, terminated in 50 ohms.
    let s = "0.1666666667 0 0.8333333333 0 0.8333333333 0 0.1666666667 0";
    fs::write(
        b.0.join("ser.s2p"),
        format!("# HZ S RI R 50\n0 {s}\n1e9 {s}\n1e11 {s}\n"),
    )
    .unwrap();
    let nport = "Y1 a 0 b 0 nport file=\"ser.s2p\"\nY2 b 0 c 0 nport file=\"ser.s2p\"";
    let lines = "W1 a 0 b 0 RLGCMODEL=ln N=1 L=0.2
W2 b 0 c 0 RLGCMODEL=ln N=1 L=0.2
.model ln W MODELTYPE=RLGC N=1 Lo=350n Co=140p Ro=5 Go=0 Rs=0 Gd=0";
    for (channel, expected) in [(nport, 70. / 90.), (lines, 51. / 52.)] {
        for (cmd, cards, header) in [
            ("op", ".op", "v(a),v(b),v(c),i(v1)"),
            ("op", ".save all\n.op", "v(a),v(b),v(c),i(v1)"),
            ("op", ".save v(b)\n.op", "v(b)"),
            (
                "sim",
                ".save all\n.tran 1n 1n",
                "time_s,v(a),v(b),v(c),i(v1)",
            ),
        ] {
            let deck = format!("cascade\nV1 a 0 1\n{channel}\nR1 c 0 50\n{cards}\n.end\n");
            let run = |n| success(b.analysis(cmd, "cascade.sp", &deck, &["--threads", n]));
            let one = run("1");
            assert_eq!(one, run("4"));
            assert_eq!(one.lines().next(), Some(header));
            assert!((cell(&one, 0, "v(b)") - expected).abs() < 1e-10, "{one}");
        }
    }
}

#[test]
fn port_input_uses_open_circuit_voltage_and_series_termination() {
    let b = Bench::new();
    let spice = "port input
P1 in 0 port=1 z0=50 dc=0.2
R1 in out 100
P2 out 0 port=2 z0=50";
    let scs = "simulator lang=spectre
P1 (in 0) port num=1 r=50 dc=0.2
R1 (in out) resistor r=100
P2 (out 0) port num=2 r=50";
    // The input port and R1 have gain 1/4, the output port has gain 3/4.
    // Only R1 follows the circuit temperature.
    let thermal = 4. * 1.380649e-23 * (290. * 50. * (1. + 9.) + 300.15 * 100.) / 16.;
    for (file, circuit, noise, dc, tf) in [
        (
            "port.sp",
            spice,
            ".noise v(out) P1 lin 1 1k 1k",
            ".dc P1 0 1 0.5",
            ".tf v(out) P1",
        ),
        (
            "port.scs",
            scs,
            "n1 (out 0) noise freq=1k iprobe=P1",
            "scan dc dev=P1 param=dc start=0 stop=1 step=0.5",
            "gain (out 0) tf iprobe=P1",
        ),
    ] {
        let run = |cmd, card, args: &[&str]| {
            csv(&success(b.analysis(
                cmd,
                file,
                &format!("{circuit}\n{card}"),
                args,
            )))
        };
        let rows = run("noise", noise, &[]);
        assert_eq!(rows.len(), 1);
        close(rows[0][1] / thermal, 1.);
        close(rows[0][2] / thermal, 16.);

        let rows = run("dc", dc, &["--probe", "v(out)"]);
        assert_eq!(rows.len(), 3);
        for (row, bias) in rows.iter().zip([0., 0.5, 1.]) {
            close(row[0], bias);
            close(row[1], bias * 0.25);
        }

        let rows = run("tf", tf, &[]);
        close(rows[0][0], 0.25);
        close(rows[0][1], 200.);
        close(rows[0][2], 37.5);
    }
}

#[test]
fn port_thermal_noise_defaults_overrides_and_kelvin() {
    let b = Bench::new();
    // A noiseless current drive measures the port even when the input
    // reference is an independent source. Circuit temperature is unrelated.
    let run = |port: &str, options: &str, args: &[&str]| {
        let deck = format!(
            "termination\n{port}\nIin 0 x ac 1\n.temp 80\n{options}\n.noise v(x) Iin lin 1 1k 1k"
        );
        success(b.analysis("noise", "port.sp", &deck, args))
    };
    let psd = |setting: &str, options: &str, args: &[&str]| {
        let text = run(&format!("P1 x 0 z0=50 {setting}"), options, args);
        cell(&text, 0, "output_psd")
    };
    let compat = ["--ngspice-compat"];
    let expected = 4. * 1.380649e-23 * 290. * 50.;
    close(psd("", "", &[]) / expected, 1.);
    assert_eq!(psd("", "", &compat), 0.);
    assert_eq!(psd("", ".options portnoise=off", &[]), 0.);
    close(psd("", ".option portnoise=on", &compat) / expected, 1.);
    for off in ["noise=off", "noisy=0", "noise=0", "noisetemp_k=0"] {
        assert_eq!(psd(off, ".options portnoise=on", &[]), 0.);
    }
    for on in ["noise=on", "noisy=1", "noise=1"] {
        close(psd(on, ".options portnoise=off", &compat) / expected, 1.);
    }
    close(
        psd("noisetemp_k={2*290}", "", &["--modal-cert"]) / expected,
        2.,
    );
    let ranked = run("P1 x 0 75 NOISE=on", "", &["--top-k", "1"]);
    assert!(ranked.contains("\"p1\""), "{ranked}");
    close(cell(&ranked, 0, "output_psd") / expected, 1.5);
    for (card, ratio) in [
        ("V1 x 0 portnum 1 z0 50 noise=off", 0.),
        ("V1 x 0 noise=1 portnum=1 noisetemp_k=145", 0.5),
        ("V1 x 0 noise=on z0=75", 1.5),
        ("V1 x 0 z0 50 noisy=0", 0.),
    ] {
        close(cell(&run(card, "", &[]), 0, "output_psd") / expected, ratio);
    }
    let spectre = "simulator lang=spectre
parameters t=145
p1 (x 0) port r=50 noise=on noisetemp_k=t
n (x 0) noise iprobe=p1 freq=1k";
    let text = success(b.analysis("noise", "port.scs", spectre, &compat));
    close(cell(&text, 0, "output_psd") / expected, 0.5);
    let quiet = spectre.replace("noise=on", "noisy=0");
    let text = success(b.analysis("noise", "port.scs", &quiet, &[]));
    assert_eq!(cell(&text, 0, "output_psd"), 0.);
}

#[test]
fn port_noise_matches_hb_and_is_independent_of_the_input_reference() {
    let b = Bench::new();
    let deck = "two 50 ohm ports
V1 a 0 dc 0 ac 1 portnum 1 z0=50
V7 o 0 dc 0 portnum 2 z0=50
R9 a o 50
Iref 0 a dc 0
V3 lo 0 SIN(0 1m 1meg)
R3 lo 0 1k
.end";
    // The open-circuit noise voltages of V1, V7 and R9 reach o with
    // gains of magnitude 1/3, 2/3 and 1/3 respectively.
    for (ports, temp) in [("", 290.), (" noise=off", 0.), (" noisetemp_k=150", 150.)] {
        let src = deck.replace("z0=50", &format!("z0=50{ports}"));
        let expected = 4. * 1.380649e-23 * 50. * (5. * temp + 300.15) / 9.;
        let run = |cmd, args: &[&str]| success(b.analysis(cmd, "port.sp", &src, args));
        for source in ["V1", "Iref"] {
            let out = run(
                "noise",
                &["--probe", "v(o)", "--source", source, "--start", "1k"],
            );
            close(cell(&out, 0, "output_psd") / expected, 1.);
        }
        for extra in [&["--top-k", "3"][..], &["--flicker"][..]] {
            let mut args = vec![
                "--probe",
                "v(o)",
                "--fund",
                "1meg",
                "--harmonics",
                "3",
                "--pnoise",
                "1k",
            ];
            args.extend(extra);
            let out = run("hb", &args);
            close(cell(&out, 0, "output_psd") / expected, 1.);
            if extra[0] == "--top-k" {
                for name in ["\"v1\"", "\"v7\""] {
                    assert_eq!(out.contains(name), temp > 0., "{out}");
                }
            }
        }
    }
}

#[test]
fn hb_pnoise_ranks_mixed_ports_by_name_in_both_orders() {
    let b = Bench::new();
    // The 50 ohm link gives the port at a a voltage gain of 1/3 and
    // the port at o a gain of 2/3, independent of the port syntax.
    let unit = 4. * 1.380649e-23 * 290. * 50. / 9.;
    for (ports, input, output) in [
        (
            "V1 a 0 dc 0 ac 1 portnum 1 z0=50\nP2 o 0 port=2 z0=50",
            "v1",
            "p2",
        ),
        (
            "P1 a 0 port=1 z0=50\nV2 o 0 dc 0 portnum 2 z0=50",
            "p1",
            "v2",
        ),
    ] {
        let deck = format!(
            "mixed 50 ohm ports
{ports}
R9 a o 50
Iref 0 a dc 0
V3 lo 0 SIN(0 1m 1meg)
R3 lo 0 1k
.end"
        );
        let ranked = success(b.analysis(
            "hb",
            "mixed.sp",
            &deck,
            &[
                "--fund",
                "1meg",
                "--harmonics",
                "3",
                "--pnoise",
                "1k",
                "--probe",
                "v(o)",
                "--top-k",
                "3",
            ],
        ));
        for (name, expected) in [(input, unit), (output, 4. * unit)] {
            let row = ranked
                .lines()
                .skip(1)
                .position(|line| line.contains(&format!("\"{name}\",0,")))
                .unwrap_or_else(|| panic!("missing {name} in {ranked}"));
            close(cell(&ranked, row, "contributor_psd") / expected, 1.);
        }
    }
}

#[test]
fn transient_port_noise_matches_a_single_thermal_resistor() {
    let b = Bench::new();
    let run = |card: &str| {
        let deck = format!("thermal\n{card}\nC1 o 0 10p\n.tran 20p 2n 0 20p\n.end");
        success(b.analysis(
            "sim",
            "port.sp",
            &deck,
            &["--probe", "v(o)", "--noise-fmax", "5g", "--noise-seed", "1"],
        ))
    };
    let reference = run("R1 o 0 50 temp=16.85");
    assert_ne!(reference, run("P1 o 0 z0=50 noise=off"));
    assert_eq!(reference, run("P1 o 0 z0=50"));
}

#[test]
fn port_noise_equivalent_to_series_resistor_at_290k() {
    let b = Bench::new();
    let open_circuit = |drive: &str| {
        let deck = format!("open circuit\n{drive}\n.noise v(out) P1 lin 1 1k 1k");
        let text = success(b.analysis("noise", "open.sp", &deck, &[]));
        cell(&text, 0, "output_psd")
    };
    let port = open_circuit("P1 out 0 z0=50 noise=on noisetemp_k=290");
    let resistor = open_circuit("P1 x 0 z0=50 noise=off\nRseries x out 50 temp=16.85");
    close(port / resistor, 1.);
    close(port / (4. * 1.380649e-23 * 290. * 50.), 1.);

    // Hold total series resistance constant while moving the only thermal
    // generator between the 50 ohm port and the explicit 50 ohm resistor.
    let run = |state: &str, resistor: u8, workers: &str| {
        let deck = format!(
            "series noise
P1 x 0 z0=50 noise={state} noisetemp_k=290
Rseries x out 50 temp=16.85 noisy={resistor}
P2 out 0 z0=75 noise=off
Cload out 0 23p
.noise v(out) P1 lin 53 1meg 1g"
        );
        success(b.analysis("noise", "series.sp", &deck, &["--threads", workers]))
    };
    let thermal = run("on", 0, "1");
    for workers in ["4", "8"] {
        assert_eq!(thermal, run("on", 0, workers));
    }
    let reference = csv(&run("off", 1, "1"));
    assert_eq!(reference.len(), 53);
    let actual = csv(&thermal);
    assert_eq!(actual.len(), reference.len());
    for (row, other) in actual.iter().zip(reference) {
        assert_eq!(row[0], other[0]);
        close(row[1] / other[1], 1.);
        close(row[2] / (4. * 1.380649e-23 * 290. * 50.), 1.);
    }
}

#[test]
fn batch_port_noise_uses_the_invocation_default() {
    let b = Bench::new();
    let run = |options: &str, args: &[&str]| {
        let deck = format!("port\nP1 x 0 z0=50\n{options}\n.noise v(x) P1 lin 1 1k 1k\n.end");
        fs::write(b.0.join("batch.sp"), deck).unwrap();
        let out = success(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&b.0)
                .args(args)
                .args(["batch.sp", "-o", "result.csv"])
                .output()
                .unwrap(),
        );
        let csv = b.read("result.csv");
        assert!(csv.contains("output_psd"), "{out} {csv}");
        cell(&csv, 0, "output_psd")
    };
    let expected = 4. * 1.380649e-23 * 290. * 50.;
    close(run("", &[]) / expected, 1.);
    assert_eq!(run("", &["--ngspice-compat"]), 0.);
    #[cfg(unix)]
    {
        use std::os::unix::process::CommandExt;
        // Compatibility is explicit even if the executable is named ngspice.
        for args in [
            &["-b", "--ngspice-compat"][..],
            &["--batch", "--ngspice-compat"],
        ] {
            success(
                Command::new(env!("CARGO_BIN_EXE_zams"))
                    .arg0("ngspice")
                    .current_dir(&b.0)
                    .args(args)
                    .args(["-r", "compat.raw", "batch.sp"])
                    .output()
                    .unwrap(),
            );
            let raw = fs::read(b.0.join("compat.raw")).unwrap();
            // The final binary sample holds frequency and the two ASDs.
            let sample = raw.last_chunk::<24>().unwrap().as_chunks::<8>().0;
            assert_eq!(f64::from_le_bytes(sample[0]), 1000.);
            for &asd in &sample[1..] {
                assert_eq!(f64::from_le_bytes(asd), 0.);
            }
        }
    }
    close(
        run(".options portnoise=on", &["--ngspice-compat"]) / expected,
        1.,
    );
}

#[test]
fn matched_290k_pad_noise_factor_is_loss_independent_of_port_noise() {
    let b = Bench::new();
    let run = |mode: &str, state: &str, workers: &str| {
        let deck = format!(
            "matched 2:1 pi pad
P1 a 0 port=1 z0=50 noise={state} noisetemp_k=580
P2 b 0 port=2 z0=50 noise={state} noisetemp_k=120
Ra a 0 150
Rb b 0 150
Rs a b 37.5
.temp 16.85
.sp lin 31 1meg 1g 1
.noise v(b) P1 lin 31 1meg 1g"
        );
        let args = ["--threads", workers, "--sens"];
        let n = if mode == "noise" { 3 } else { 2 };
        success(b.analysis(mode, "pad.sp", &deck, &args[..n]))
    };
    let sp = run("sp", "on", "1");
    assert_eq!(sp, run("sp", "off", "1"));
    let on = run("noise", "on", "1");
    let off = run("noise", "off", "1");
    for workers in ["4", "8"] {
        assert_eq!(sp, run("sp", "on", workers));
        assert_eq!(on, run("noise", "on", workers));
    }
    let rows = csv(&sp);
    assert_eq!(rows.len(), 31);
    for row in rows {
        let gain = row[5].powi(2) + row[6].powi(2);
        close(gain, 0.25);
        close(row[9], -10. * gain.log10());
        close(10_f64.powf(row[9] / 10.), gain.recip());
    }
    let nf = cell(&sp, 0, "nf_db");
    for data in [&on, &off] {
        close(cell(data, 0, "nf_db"), nf);
    }
    assert!(cell(&on, 0, "output_psd") > cell(&off, 0, "output_psd"));
    let figures = |text: &str| {
        text.lines()
            .skip(1)
            .map(|row| {
                let fields: Vec<_> = row.split(',').collect();
                (
                    fields[4].to_string(),
                    fields[2].parse::<f64>().unwrap().to_bits(),
                    fields[7].parse::<f64>().unwrap().to_bits(),
                )
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(figures(&on), figures(&off));
}

#[test]
fn matched_star_splitter_counts_the_third_termination_in_sp_and_noise_sens() {
    let b = Bench::new();
    for (state, factor) in [("on", 4_f64), ("off", 3.)] {
        let deck = format!(
            "simulator lang=spectre
P1 (in 0) port num=1 r=50
P2 (out 0) port num=2 r=50
P3 (term 0) port num=3 r=50 noise={state} noisetemp_k=290
R1 (in hub) resistor r=50/3
R2 (out hub) resistor r=50/3
R3 (term hub) resistor r=50/3
s sp ports=[P1 P2] start=1M stop=17M lin=16 donoise=yes
n (out 0) noise iprobe=P1 start=1M stop=17M lin=16
simulator lang=spice
.temp 16.85"
        );
        let run = |cmd, workers, flags: &[&str]| {
            let args = [&["--threads", workers, "-o", "star.json"][..], flags].concat();
            success(b.analysis(cmd, "star.scs", &deck, &args));
            fs::read_to_string(b.0.join("star.json")).unwrap()
        };
        let sp = run("sp", "1", &[]);
        let sens = run("noise", "1", &["--sens"]);
        for workers in ["4", "8"] {
            assert_eq!(
                sp,
                crate::result::serial_provenance(&run("sp", workers, &[]))
            );
            assert_eq!(
                sens,
                crate::result::serial_provenance(&run("noise", workers, &["--sens"]))
            );
        }
        // S21 = S23 = 1/2. SP stamps P3 as an internal 290 K or 0 K
        // resistor. Its thermal noise adds exactly one to the noise factor.
        let sp = json::sweep_table(&sp);
        let sens = json::sweep_table(&sens);
        let points = sp["rows"].array();
        assert_eq!(points.len(), 17);
        let rows = sens["rows"].array();
        let z3: Vec<_> = rows
            .iter()
            .filter(|row| row.array()[4].string() == "p3.z0")
            .collect();
        assert_eq!(z3.len(), points.len());
        for (point, row) in points.iter().zip(z3) {
            assert_eq!(row.at(0), point.at(0));
            close(point.at(1), 0.);
            close(point.at(5), 0.5);
            close(point.at(7), 0.);
            close(point.at(9), 10. * factor.log10());
            close(row.at(2), point.at(9));
            // At the match d ln(F) / dZ3 = -1/(2 Z0) for both temperatures.
            close(row.at(7), -0.1 / std::f64::consts::LN_10);
            close(row.at(6) / (1.380649e-23 * 290.), 0.25);
        }
    }
}

#[test]
fn port_noise_rejects_ambiguous_units_and_invalid_settings_at_the_card() {
    let b = Bench::new();
    for (file, title, port, card) in [
        ("bad.sp", "SPICE", "P1 a 0", ".sp lin 1 1k 1k 0"),
        ("bad.sp", "SPICE", "V1 a 0 portnum 1", ".sp lin 1 1k 1k 0"),
        (
            "bad.scs",
            "simulator lang=spectre",
            "p1 (a 0) port",
            "s sp freq=1k donoise=no",
        ),
    ] {
        for bad in [
            if file == "bad.scs" {
                "noisetemp=27 noisetemp_k=290"
            } else {
                "noisetemp=27"
            },
            "noisetemp_k=-1",
            "noisetemp_k=NaN",
            "noisetemp_k=inf",
            "noise=2",
            "noise=off noisy=1",
        ] {
            let out = b.run(file, &format!("{title}\n{port} {bad}\n{card}"), &[]);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                !out.status.success() && out.stdout.is_empty(),
                "{bad}: {err}"
            );
            assert!(err.contains(&format!("{file}:2")), "{bad}: {err}");
            if bad.starts_with("noisetemp=27") {
                assert!(
                    err.contains("noisetemp_k") && err.contains("Kelvin"),
                    "{err}"
                );
            }
        }
    }
}

#[test]
fn comma_separated_port_terminals_connect_to_matched_pad() {
    let bench = Bench::new();
    let deck = "matched 2:1 pi pad
P1 a, 0 port=1 z0=50
P2 b 0 port=2 z0=50
Ra a 0 150
Rb b 0 150
Rs a b 37.5
.sp lin 1 1k 1k";
    let rows = csv(&success(bench.run("pad.sp", deck, &[])));
    assert_eq!(rows.len(), 1);
    close(rows[0][1], 0.);
    close(rows[0][5], 0.5);
    assert_eq!(
        csv(&success(bench.run(
            "pad.sp",
            &deck.replace("b 0 port", "b,0 port"),
            &[]
        ))),
        rows
    );
}

#[test]
fn matched_lattice_filter_noise_and_touchstone_round_trip() {
    let bench = Bench::new();
    let deck = include_str!("../sp/lattice.sp");
    for encoding in ["RI", "MA", "DB"] {
        let result = csv(&success(bench.run(
            "filter.sp",
            deck,
            &[
                "--touchstone",
                "filter.s2p",
                "--touchstone-format",
                encoding,
            ],
        )));
        let file = bench.read("filter.s2p");
        let mut lines = file.lines();
        assert_eq!(lines.next().unwrap(), format!("# HZ S {encoding} R 50"));
        assert_eq!(result.len(), 3);
        for p in &result {
            let x = std::f64::consts::TAU * p[0] * 1e-8;
            // Z_a = 10 + jwL, Z_b = 50²/Z_a; S21 = (50-Z_a)/(50+Z_a).
            close(p[5], (2400. - x * x) / (3600. + x * x));
            close(p[6], -100. * x / (3600. + x * x));
            let gain = p[5].hypot(p[6]);
            for v in [p[1], p[2], p[7], p[8], p[12], p[13]] {
                close(v, 0.);
            }
            close(p[9], -20. * gain.log10());
            close(p[10], p[9]);
            close(p[11], 12.5 * (1. / gain.powi(2) - gain.powi(2)));
            close(p[14], (1. + gain.powi(4)) / (2. * gain.powi(2)));
            close(p[15], gain * gain);
            close(p[16], 1. / (gain * gain));
            close(p[17], p[16]);

            let record: Vec<f64> = lines
                .next()
                .unwrap()
                .split_whitespace()
                .map(|n| n.parse().unwrap())
                .collect();
            assert_eq!(record.len(), 9);
            assert_eq!(record[0].to_bits(), p[0].to_bits());
            for (pair, idx) in record[1..].as_chunks::<2>().0.iter().zip([1, 5, 3, 7]) {
                let [a, b] = *pair;
                if encoding == "RI" {
                    assert_eq!(
                        [a.to_bits(), b.to_bits()],
                        [p[idx].to_bits(), p[idx + 1].to_bits()]
                    );
                } else {
                    let mag = if encoding == "DB" {
                        10f64.powf(a / 20.)
                    } else {
                        a
                    };
                    close(mag * b.to_radians().cos(), p[idx]);
                    close(mag * b.to_radians().sin(), p[idx + 1]);
                }
            }
        }
        assert!(lines.next().is_none());
    }
}

#[test]
fn issue_1964_mixed_spice_voltage_ports_match_p_cards_and_keep_ac_drive() {
    let bench = Bench::new();
    let deck = "simulator lang=spectre
r1 (a b) resistor r=50
simulator lang=spice
V1 a 0 DC 0 AC 1 portnum 1 z0 50
V2 b 0 DC 0 portnum 2 z0 50
.sp lin 1 1meg 1meg";
    let reference = deck
        .replace("V1 a 0 DC 0 AC 1 portnum 1 z0 50", "P1 a 0 port=1 z0=50")
        .replace("V2 b 0 DC 0 portnum 2 z0 50", "P2 b 0 port=2 z0=50");
    let expected = success(bench.run("ref.scs", &reference, &[]));
    close(cell(&expected, 0, "s11_re"), 1. / 3.);
    close(cell(&expected, 0, "s21_re"), 2. / 3.);
    for input in [
        deck.to_owned(),
        deck.replace("portnum ", "portnum=").replace("z0 ", "z0="),
        deck.replace("r1 (a b)", "parameters ref=50\nr1 (a b)")
            .replace("z0 50", "z0={ref}"),
    ] {
        fs::write(bench.0.join("port.scs"), &input).unwrap();
        let actual = super::deterministic_cli(&bench.0, &["sp", "port.scs", "--format", "csv"], 0);
        assert_eq!(actual, expected.as_bytes());
        super::deterministic_cli(&bench.0, &["compat", "port.scs"], 0);
        let ac = success(bench.analysis(
            "ac",
            "port.scs",
            &input,
            &["--probe", "v(b)", "--start", "1meg"],
        ));
        close(csv(&ac)[0][1], 1. / 3.);
    }
    // A pin named portnum still belongs to an ordinary source.
    let plain = deck
        .replace("(a b)", "(portnum b)")
        .replace("V1 a 0 DC 0 AC 1 portnum 1 z0 50", "V1 portnum 0 DC 0 AC 1");
    let ac = success(bench.analysis(
        "ac",
        "plain.scs",
        &plain,
        &["--probe", "v(b)", "--start", "1meg"],
    ));
    close(csv(&ac)[0][1], 0.5);
}

#[test]
fn sp_port_current_controls_match_series_ammeters() {
    let bench = Bench::new();
    for law in [
        "F1 0 b v1 2",
        "B1 0 b i=2*i(v1)",
        "H1 h 0 v1 20\nR3 h b 100",
    ] {
        let deck = format!(
            "port current
V1 a 0 dc 0 ac 2 30 portnum 1 z0 50
R1 a b 100
R2 b 0 200
{law}
V2 b 0 dc 0 portnum 2 z0 50
.sp lin 1 1meg 1meg
.end"
        );
        let reference = deck
            .replace("V1 a 0", "Vm a src 0\nP1 src 0")
            .replace("dc 0 ac 2 30 portnum 1 z0 50", "port=1 z0=50")
            .replace("v1", "vm");
        let expected = success(bench.run("meter.sp", &reference, &[]));
        let measured = success(bench.run("port.sp", &deck, &[]));
        for column in ["s11_re", "s12_re", "s21_re", "s22_re"] {
            close(cell(&measured, 0, column), cell(&expected, 0, column));
        }
    }
}

#[test]
fn ngspice_voltage_ports_share_bias_grid_and_scattering_with_named_ports() {
    let bench = Bench::new();
    let deck = include_str!("../fixtures/issues/997/ports.sp");
    let run = |cmd, deck: &str, args: &[&str]| success(bench.analysis(cmd, "two.sp", deck, args));
    let reference = |z0| {
        let named = deck
            .replace(
                "V1 a 0 DC 0 AC 1 portnum 1 z0 100",
                &format!("P1 a 0 port=1 z0={z0}"),
            )
            .replace("V2 b 0 DC 0 AC 0 portnum 2 z0 25", "P2 b 0 port=2 z0=25");
        run("sp", &named, &[])
    };
    let standard = reference(100);
    close(cell(&standard, 0, "s11_re"), -0.142857488148799);
    for spec in [
        "DC 0 AC 1 portnum 1 z0 100",
        "AC 1 portnum 1 z0 100",
        "0 portnum 1 z0 100",
        "DC 0 portnum 1 z0 100",
        "DC 0 AC 1 z0 100 portnum 1",
        "DC=0 AC=1 PORTNUM=1 Z0=100",
        "AC 2 30 portnum={1} z0={50*2}",
    ] {
        let variant = deck.replace("DC 0 AC 1 portnum 1 z0 100", spec);
        assert_eq!(run("sp", &variant, &[]), standard, "{spec}");
    }
    assert_eq!(run("sp", &deck.replace(" z0 100", ""), &[]), reference(50));
    let ac = csv(&run("ac", deck, &["--probe", "v(b)"]));
    assert_eq!(ac.len(), 7);
    close(ac[0][0], 1e6);
    // At 1 MHz the divider is 1 / (7 + j*omega*150*10p).
    let x = std::f64::consts::TAU * 1e6 * 150. * 10e-12;
    close(ac[0][1], 7. / (49. + x * x));
    close(ac[0][2], -x / (49. + x * x));
    let partial = deck.replace("1meg 1g", "1meg 15meg");
    let grid = |cmd, args: &[&str]| {
        csv(&run(cmd, &partial, args))
            .into_iter()
            .map(|row| row[0])
            .collect::<Vec<_>>()
    };
    assert_eq!(grid("ac", &["--probe", "v(b)"]), grid("sp", &[]));

    let phased = deck.replace("AC 1 portnum", "AC 2 90 portnum");
    let drive = csv(&run("ac", &phased, &["--probe", "v(b)", "--start", "1meg"]));
    close(drive[0][1], -2. * ac[0][2]);
    close(drive[0][2], 2. * ac[0][1]);
    let swept = deck.replace(".sp dec 2 1meg 1g", ".dc V1 0 7 3.5");
    let dc = csv(&run("dc", &swept, &["--probe", "v(b)"]));
    assert_eq!(dc.len(), 3);
    close(dc[1][1], 0.5);
    close(dc[2][1], 1.);
    let biased = deck.replace("DC 0 AC 1", "DC 7 AC 1");
    close(cell(&run("op", &biased, &[]), 0, "v(b)"), 1.);
    close(
        cell(&run("dc", &biased, &["--probe", "v(b)"]), 0, "v(b)"),
        1.,
    );
    let mixed = biased.replace(".end", ".op\n.ac lin 2 1meg 2meg\n.end");
    assert_eq!(csv(&run("ac", &mixed, &["--probe", "v(b)"])).len(), 2);
    let direct = |args: &[&str]| {
        success(
            Command::new(env!("CARGO_BIN_EXE_zams"))
                .current_dir(&bench.0)
                .args(args)
                .output()
                .unwrap(),
        )
    };
    assert!(direct(&["compat", "two.sp"]).contains("0 unsupported"));
    let report = json::parse(&direct(&["two.sp", "--json"]));
    let runs = report["runs"].array();
    assert_eq!(runs.len(), 3);
    assert_eq!(runs[0]["points"].number(), 7.);
    assert_eq!(runs[2]["points"].number(), 2.);
}

#[test]
fn voltage_port_options_are_checked_and_do_not_capture_ordinary_parameters() {
    let bench = Bench::new();
    for option in ["noise=off", "noisy=1", "noisetemp_k=290", "NOISE on"] {
        let deck = format!("ordinary source\nV1 in 0 1 {option}\nR1 in 0 50\n.op");
        let out = bench.analysis("op", "plain.sp", &deck, &[]);
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            err.contains("plain.sp:2") && err.contains("portnum or z0"),
            "{err}"
        );
    }
    for bad in [
        "portnum 1 portnum=1",
        "portnum 1 z0=0",
        "portnum 0",
        "portnum 1 z0",
    ] {
        let out = bench.run(
            "bad.sp",
            &format!("bad port\nV1 x 0 AC 1 {bad}\nR1 x 0 50\n.sp lin 1 1meg 1meg\n.end"),
            &[],
        );
        assert_eq!(out.status.code(), Some(3), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("bad.sp:2"),
            "{out:?}"
        );
    }
    let ordinary = "voltage\n.param portnum=3\nV1 portnum 0 DC {portnum}\nR1 portnum 0 10\n.end";
    let op = success(bench.analysis("op", "plain.sp", ordinary, &[]));
    close(cell(&op, 0, "v(portnum)"), 3.);
}

#[test]
fn spectre_and_spice_match_with_different_ac_and_sp_sweeps() {
    let bench = Bench::new();
    let spice="pad\n.param r=50\n.include ports.inc\nR1 a mid {r/3}\nR2 mid b {r/3}\nR3 mid 0 {4*r/3}\n.ac lin 1 400 400\n.sp lin 3 1meg 3meg";
    fs::write(
        bench.0.join("ports.inc"),
        "Pout b 0 port=2 z0={r}\nPin a 0 port=1 z0={r}",
    )
    .unwrap();
    let spec = "simulator lang=spectre
parameters ref=50
out (b 0) port r=ref num=2
in (a 0) port r=ref num=1
R1 (a mid) resistor r=ref/3
R2 (mid b) resistor r=ref/3
R3 (mid 0) resistor r=4*ref/3
ac1 ac freq=400
sp1 sp values=[3M 1M 2M] ports=[in out] donoise=yes";
    let s = success(bench.run("pad.sp", spice, &[]));
    assert_eq!(s, success(bench.run("pad.scs", spec, &[])));
    let at290 = csv(&success(bench.run(
        "pad.sp",
        &format!("{spice}\n.temp 16.85"),
        &[],
    )));
    for row in at290 {
        close(row[9], 20. * 2f64.log10());
        close(row[5], 0.5);
    }
}

#[test]
fn isolation_and_noiseless_gain_are_well_defined() {
    let bench = Bench::new();
    let deck="unilateral\nP2 b 0\nP1 a 0\nGain b 0 a 0 -0.08\nGin a 0 a 0 0.02\nGout b 0 b 0 0.02\n.sp lin 1 1k 1k";
    let out = success(bench.run("gain.sp", deck, &["--touchstone", "gain.s2p"]));
    let row = &csv(&out)[0];
    close(row[5], 2.);
    close(row[3], 0.);
    assert_eq!(&row[9..14], &[0.; 5]);
    assert_eq!(row[14], f64::INFINITY);
    let file = bench.read("gain.s2p");
    let fields: Vec<f64> = file
        .lines()
        .nth(1)
        .unwrap()
        .split_whitespace()
        .map(|s| s.parse().unwrap())
        .collect();
    assert_eq!(fields[3], row[5]);
    assert_eq!(fields[5], row[3]);
    let json = success(bench.run("gain.sp", &deck.replace("-0.08", "0"), &["--json"]));
    assert!(
        json.contains("null,null,null,null,null") && !json.contains("NaN") && !json.contains("inf")
    );
}

#[test]
fn five_port_touchstone_wraps_each_matrix_row_after_four_pairs() {
    let bench = Bench::new();
    let mut deck = String::from("five ports\n.sp lin 1 1k 1k\nG51 n5 0 n1 0 -0.01\n");
    for n in 1..=5 {
        deck.push_str(&format!("P{n} n{n} 0\nR{n} n{n} 0 {}\n", 50 * n));
    }
    let rows = csv(&success(bench.run(
        "five.sp",
        &deck,
        &["--touchstone", "five.s5p"],
    )));
    let file = bench.read("five.s5p");
    let numbers: Vec<Vec<f64>> = file
        .lines()
        .skip(1)
        .map(|l| l.split_whitespace().map(|n| n.parse().unwrap()).collect())
        .collect();
    assert_eq!(
        numbers.iter().map(Vec::len).collect::<Vec<_>>(),
        [9, 2, 8, 2, 8, 2, 8, 2, 8, 2]
    );
    assert_eq!(numbers.concat(), rows[0]);
    let mut readback = String::from("Five ports\n.sp lin 1 1k 1k 0\nYdut");
    for n in 1..=5 {
        readback.push_str(&format!(" n{n} 0"));
    }
    readback.push_str(" nport file=\"five.s5p\"\n");
    for n in 1..=5 {
        readback.push_str(&format!("P{n} n{n} 0\n"));
    }
    let imported = csv(&success(bench.run("import.sp", &readback, &[])));
    assert!(rms_db(&imported, &rows, 1..51) <= -60.);
}

#[test]
fn wide_touchstone_exports_parse_independently_and_read_back_within_the_fit_width() {
    for n in [8, 64] {
        let bench = Bench::new();
        let mut deck = format!("{n} ports\n.sp lin 1 1k 1k\nGx n{n} 0 n1 0 -0.001\n");
        for k in 1..=n {
            deck.push_str(&format!("P{k} n{k} 0\nR{k} n{k} 0 {}\n", 40 + k));
        }
        let file = format!("dut.s{n}p");
        let rows = csv(&success(bench.run(
            "dut.sp",
            &deck,
            &["--touchstone", &file],
        )));
        let data = zams_solve::passive::touchstone64::parse_touchstone(&bench.read(&file), Some(n))
            .unwrap();
        assert_eq!(data.references(), vec![50.; n]);
        let [sample] = data.samples() else {
            panic!("expected one frequency")
        };
        assert_eq!(sample.freq_hz, rows[0][0]);
        let pairs: Vec<f64> = sample.s.iter().flat_map(|z| [z.re, z.im]).collect();
        assert_eq!(pairs, rows[0][1..1 + 2 * n * n]);
        assert!(sample.s[(n - 1) * n].abs() > 1e-3);

        let mut readback = format!("{n} port readback\n.sp lin 1 1k 1k 0\nYdut");
        for k in 1..=n {
            readback.push_str(&format!(" n{k} 0"));
        }
        readback.push_str(&format!(" nport file=\"{file}\"\n"));
        for k in 1..=n {
            readback.push_str(&format!("P{k} n{k} 0\n"));
        }
        let imported = csv(&success(bench.run("import.sp", &readback, &[])));
        assert!(rms_db(&imported, &rows, 1..1 + 2 * n * n) <= -60.);
    }
}

#[test]
fn invalid_ports_and_conflicting_touchstone_outputs_fail_before_writing() {
    let bench = Bench::new();
    let deck = "test\nP1 a 0 z0=50\nP2 b 0 z0=75\nR1 a b 10\n.sp lin 1 1k 1k";
    for (source, args, reason) in [
        (
            deck.to_string(),
            vec!["--touchstone", "dut.s2p"],
            "common reference",
        ),
        (
            deck.replace("P2", "Pout").replace("z0=75", "port=1"),
            vec![],
            "unique",
        ),
        (
            deck.replace("z0=75", "z0=-1"),
            vec![],
            "invalid RF reference",
        ),
        (deck.replace("P1 a 0", "P1 a a"), vec![], "distinct"),
        (deck.to_string(), vec!["--touchstone", "dut.s3p"], ".s2p"),
        (
            format!("{deck}\n.param a=1\n.step param a list 1 2"),
            vec!["--touchstone", "dut.s2p"],
            "single deck point",
        ),
    ] {
        let out = bench.run("test.sp", &source, &args);
        assert!(
            !out.status.success() && String::from_utf8_lossy(&out.stderr).contains(reason),
            "{out:?}"
        );
        assert!(!bench.0.join("dut.s2p").exists());
    }
}

#[test]
fn three_port_osdi_absdelay_matches_ac_drives() {
    let b = Bench::new();
    native::compile(
        &PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../zams-osdi/tests/osdi_mock/mock_compat.c"),
        &b.0.join("delay.osdi"),
        &[
            "-DSTRIDE=400",
            "-DCONTRACT",
            "-DCONTRACT_DELAY",
            "-DAC_DELAY",
        ],
    );
    let deck = "OSDI delay\nP1 a 0\nP2 b 0\nP3 c 0\nR1 a b 41\nR2 b c 89\n\
                .model delayed resistor_2\nN1 b 0 delayed\n\
                I1 0 a AC 1\nI2 0 b AC 1\nI3 0 c AC 1\n\
                .ac lin 3 1G 3G\n.sp lin 3 1G 3G";
    let sp = csv(&success(b.run("delay.sp", deck, &["--osdi", "delay.osdi"])));
    assert_eq!(sp.len(), 3);
    // The mock's 250 ps delay reverses the sign of Im(S11) from 1 to 3 GHz.
    assert!(sp[0][2] < -1e-3 && sp[2][2] > 1e-3);
    for (j, drive) in ["I1", "I2", "I3"].iter().enumerate() {
        let ac = csv(&success(b.analysis(
            "ac",
            "delay.sp",
            deck,
            &[
                "--osdi",
                "delay.osdi",
                "--source",
                drive,
                "--probe",
                "v(a),v(b),v(c)",
            ],
        )));
        assert_eq!(ac.len(), sp.len());
        for (s, v) in sp.iter().zip(ac) {
            assert_eq!(s[0], v[0]);
            // Unit current into each 50 ohm termination gives Sij = 2 Vi / 50 - δij.
            for i in 0..3 {
                let k = 1 + 2 * (3 * i + j);
                let re = 2. * v[1 + 4 * i] / 50. - f64::from(i == j);
                let im = 2. * v[2 + 4 * i] / 50.;
                let error = (s[k] - re).hypot(s[k + 1] - im);
                assert!(error <= 1e-12, "S[{i},{j}] error {error} at {} Hz", s[0]);
            }
        }
    }
}

#[test]
fn four_port_sp_matches_batch_raw_bits_and_rejects_noise() {
    let b = Bench::new();
    let deck = "four ports\nP1 a 0 z0=37\nP2 b 0\nP3 c 0 z0=75\nP4 d 0 z0=60\n\
                Ra a b 41\nRb b c 89\nRc c d 17\nRd d 0 57\nG1 c 0 a 0 0.02\nC1 a d 1p\n\
                .sp lin 3 1meg 3meg";
    let sp = csv(&success(b.run("four.sp", deck, &[])));
    success(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .args(["-b", "-r", "four.raw", "four.sp"])
            .output()
            .unwrap(),
    );
    let raw = fs::read(b.0.join("four.raw")).unwrap();
    let start = raw.windows(8).position(|s| s == b"Binary:\n").unwrap() + 8;
    let header = std::str::from_utf8(&raw[..start]).unwrap();
    assert!(header.contains("y_4_4") && header.contains("z_4_4"));
    // Complex frequency followed by row-major S, Y and Z.
    assert_eq!(raw.len() - start, sp.len() * 49 * 16);
    for (row, words) in sp.iter().zip(raw[start..].as_chunks::<8>().0.chunks(98)) {
        assert_eq!(row.len(), 33);
        assert_eq!(row[0].to_le_bytes(), words[0]);
        for (x, y) in row[1..].iter().zip(&words[2..34]) {
            assert_eq!(x.to_le_bytes(), *y);
        }
    }
    let out = b.run("four.sp", &format!("{deck} 1"), &[]);
    assert!(
        !out.status.success()
            && String::from_utf8_lossy(&out.stderr).contains("exactly two analyzed RF ports")
    );
    assert!(!b.run("four.sp", deck, &["--noise"]).status.success());
}

#[test]
fn spectre_port_list_selects_and_orders_a_terminated_subnetwork() {
    let bench = Bench::new();
    let network = "simulator lang=spectre
left (a 0) port num=1
right (b 0) port num=2
load (c 0) port num=3
Ra (a c) resistor r=25
Rb (b c) resistor r=100";
    let sweep = |args: &str| {
        success(bench.run("three.scs", &format!("{network}\ns sp freq=1G {args}"), &[]))
    };
    let all = csv(&sweep(""));
    let selected = sweep("ports=[right left] donoise=no");
    assert!(!selected.contains("nf_db"));
    let two = csv(&selected);
    for (dst, src) in [(1, 9), (3, 7), (5, 3), (7, 1)] {
        assert_eq!(two[0][dst..dst + 2], all[0][src..src + 2]);
    }
}

#[test]
fn spectre_sp_port_list_does_not_change_hb_pxf_or_rf_load_pull() {
    let bench = Bench::new();
    let network = "simulator lang=spectre
p2 (out 0) port num=2
p1 (in 0) port num=1
rin (in 0) resistor r=50
rs (in out) resistor r=100";
    let pxf = |card: &str| {
        let deck = format!("{network}\npump (in 0) isource type=sine ampl=1m freq=1M\n{card}");
        success(bench.analysis(
            "hb",
            "ports.scs",
            &deck,
            &[
                "--fund",
                "1meg",
                "--harmonics",
                "1",
                "--pxf",
                "37123",
                "--probe",
                "v(out)",
                "--sideband",
                "0",
            ],
        ))
    };
    let load_pull = |card: &str| {
        success(bench.analysis(
            "rf",
            "ports.scs",
            &format!("{network}\n{card}"),
            &[
                "--engine",
                "hb",
                "--f1",
                "1meg",
                "--pin-dbm",
                "-10",
                "--load-pull",
                "0.3,-0.2",
            ],
        ))
    };
    let all = pxf("");
    assert!(all.contains("\"p1\"") && all.contains("\"p2\""));
    assert_eq!(pxf("s sp freq=1M ports=[p2]"), all);
    assert_eq!(load_pull("s sp freq=1M ports=[p2 p1]"), load_pull(""));
}

#[test]
fn behavioral_series_resistor_has_the_expected_two_port_noise_figure() {
    let bench = Bench::new();
    let deck = "series resistor\nP1 in 0 port=1\nP2 out 0 port=2\nVbias bias 0 1\nR1 in out r='50*(1+v(bias))'\n.temp 16.85\n.sp lin 1 1k 1k\n.end";
    let row = &csv(&success(bench.run("series.sp", deck, &[])))[0];
    // At the reference temperature, the 100 Ω resistor adds twice the
    // noise power of the 50 Ω input termination at the output.
    close(row[9], 10. * 3_f64.log10());
}

#[test]
fn unselected_port_supplies_thermal_noise_and_dc_bias() {
    let bench = Bench::new();
    // Lossless three-way junction. P2 sees 100 || 100 = 50 ohms, so the
    // other two ports contribute equal power and P2 has zero reflection.
    let deck = "simulator lang=spectre
third (tap 0) port num=3 r=100 dc=4
first (tap 0) port num=1 r=100
second (tap 0) port num=2 r=50
s sp freq=1M ports=[first second] donoise=yes
simulator lang=spice
.temp 16.85";
    let row = &csv(&success(bench.run("split.scs", deck, &[])))[0];
    close(row[5], 0.5_f64.sqrt());
    close(row[7], 0.);
    close(row[9], 10. * 2_f64.log10());
    let dc = success(
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&bench.0)
            .args(["dc", "--netlist", "split.scs", "--probe", "v(tap)"])
            .output()
            .unwrap(),
    );
    close(csv(&dc)[0][0], 1.);
}

#[test]
fn noiseless_mutual_inductor_response_matches_impedance_matrix() {
    use zams_solve::Complex64 as Z;
    let bench = Bench::new();
    let deck = "coupled coils\nP1 a 0\nP2 b 0\nL1 a 0 1u\nL2 b 0 1u\nK12 L1 L2 0.5\nIunused a 0 dc 0 ac 42\n.sp lin 1 1meg 1meg 0";
    let out = success(bench.run("k.sp", deck, &[]));
    assert!(!out.contains("nf_db"));
    let row = &csv(&out)[0];
    let diagonal = Z::new(50., std::f64::consts::TAU);
    let mutual = Z::new(0., std::f64::consts::PI);
    let expected = mutual * 100. / (diagonal * diagonal - mutual * mutual);
    close(row[5], expected.re);
    close(row[6], expected.im);
}

#[test]
fn extracted_rf_port_pin_moves_the_reference_plane() {
    let bench = Bench::new();
    let deck = "port pin\nP1 a 0\nR1 a 0 50\n.sp lin 1 1meg 1meg 0";
    fs::write(bench.0.join("pin.spef"), "*SPEF \"IEEE 1481-1998\"\n*DELIMITER :\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET a 0\n*CONN\n*P a I\n*I P1:p I\n*RES\n1 a P1:p 50\n*END\n").unwrap();
    let row = &csv(&success(bench.run(
        "p.sp",
        deck,
        &["--parasitics", "pin.spef"],
    )))[0];
    close(row[1], 1. / 3.);
}

#[test]
fn extracted_nport_pin_uses_its_numbered_terminal() {
    let bench = Bench::new();
    fs::write(
        bench.0.join("matched loads.s2p"),
        "# Hz S RI\n0 0 0 0 0 0 0 0 0",
    )
    .unwrap();
    fs::write(bench.0.join("pin.spef"), "*SPEF \"IEEE 1481-1998\"\n*DELIMITER :\n*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET b 0\n*CONN\n*P b I\n*I Ynet:3 I\n*RES\n1 b Ynet:3 50\n*END\n").unwrap();
    let deck = "two matched loads\nYnet a 0 b 0 nport file=\"matched loads.s2p\"\nP1 a 0\nP2 b 0\n.sp lin 1 1meg 1meg 0";
    let row = &csv(&success(bench.run(
        "loads.sp",
        deck,
        &["--parasitics", "pin.spef"],
    )))[0];
    close(row[1], 0.);
    close(row[7], 1. / 3.);
}

#[test]
fn deep_isolation_reports_finite_noise_figures() {
    let bench = Bench::new();
    let deck = "isolation\n.temp 16.85\nP1 a 0\nP2 b 0\nGin a 0 a 0 0.02\nRout b 0 50\nGain b 0 a 0 -4e-202\n.sp lin 1 1meg 1meg";
    let row = &csv(&success(bench.run("tiny.sp", deck, &[])))[0];
    close(row[5] / 1e-200, 1.);
    close(row[9], 4000.);
    close(row[10], 4000.);
}

fn rms_db(actual: &[Vec<f64>], reference: &[Vec<f64>], columns: std::ops::Range<usize>) -> f64 {
    assert_eq!(actual.len(), reference.len());
    assert!(!reference.is_empty());
    let (mut error, mut energy) = (0., 0.);
    for (a, b) in actual.iter().zip(reference) {
        if columns.start != 0 {
            assert_eq!(a[0], b[0]);
        }
        for i in columns.clone() {
            error += (a[i] - b[i]).powi(2);
            energy += b[i].powi(2);
        }
    }
    assert!(energy > 0.);
    10. * (error / energy).log10()
}

#[test]
fn measured_rc_network_round_trips_through_all_five_analyses() {
    let bench = Bench::new();
    let native = "Rlink a b 75\nCout b 0 1n\nRsh b 0 80";
    let imported = "Yrc a 0 b 0 nport file=\"Channel RC.s2p\"";
    let deck = |dut: &str, bench: &str| format!("RC network\n.temp 16.85\n{dut}\n{bench}\n.end");
    let ports = "P1 a 0\nP2 b 0";
    success(bench.run(
        "original.sp",
        &deck(native, &format!("{ports}\n.sp dec 8 1 1g")),
        &["--touchstone", "Channel RC.s2p"],
    ));
    let drive = "Vin in 0 SIN(1 0.5 1meg) AC 1\nRsource in a 50\nRload b 0 50";
    let ac = format!("{drive}\n.ac dec 3 10 100meg");
    let transient = format!("{drive}\n.tran 2n 2u 0 100p");
    let sp = format!("{ports}\n.sp dec 3 10 100meg");
    for (cmd, setup, args, cols) in [
        ("sp", sp.as_str(), &[][..], 1..9),
        ("ac", ac.as_str(), &["--probe", "v(b)"], 1..3),
        ("dc", drive, &["--probe", "v(b)"], 0..1),
        ("sim", transient.as_str(), &["--probe", "v(b)"], 1..2),
        (
            "stb",
            "Gloop a 0 b 0 0.04\nVprobe a b 0\n.stb Vprobe dec 3 10 100meg",
            &[],
            1..3,
        ),
    ] {
        let run = |dut| {
            let output = success(bench.analysis(cmd, "test.sp", &deck(dut, setup), args));
            output
                .lines()
                .skip(1)
                .map(|line| {
                    line.split(',')
                        .map(|x| x.parse().unwrap_or(f64::NAN))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>()
        };
        let (got, want) = (run(imported), run(native));
        let db = rms_db(&got, &want, cols);
        assert!(db <= -60., "{cmd} relative RMS {db} dB");
        if cmd == "sp" {
            for (a, b) in got.iter().zip(&want) {
                assert!((a[9] - b[9]).abs() <= 0.02, "NF {} vs {} dB", a[9], b[9]);
            }
        }
    }
}

#[test]
fn spectre_tline_export_import_preserves_delay_and_hierarchy() {
    let bench = Bench::new();
    let deck = |dut| {
        format!("simulator lang=spectre\nparameters delay=1n\n{dut}\nleft (in 0) port num=1\nright (out 0) port num=2\ns sp start=1M stop=800M lin=48 donoise=no")
    };
    let line = "wire (in 0 out 0) tline z0=50 td=delay";
    let reference = csv(&success(bench.run(
        "wire.scs",
        &deck(line),
        &["--touchstone", "Wire.s2p", "--touchstone-format", "MA"],
    )));
    let imported = csv(&success(bench.run("wire.scs",&deck("subckt link (a b)\nmodelled (a 0 b 0) nport file=\"Wire.s2p\"\nends link\ninstance (in out) link"),&[])));
    assert!(rms_db(&imported, &reference, 1..9) <= -60.);
    for row in &reference {
        let phase = -std::f64::consts::TAU * row[0] * 1e-9;
        close(row[5], phase.cos());
        close(row[6], phase.sin());
    }
}

#[test]
fn reference_impedances_and_differential_returns_survive_includes() {
    let bench = Bench::new();
    let dir = bench.0.join("models");
    fs::create_dir(&dir).unwrap();
    fs::write(dir.join("Unequal.S2P"), "[Version] 2.0\n# Hz S DB R 50\n[Number of Ports] 2\n[Two-Port Data Order] 12_21\n[Number of Frequencies] 1\n[Reference]\n25\n100\n[Network Data]\n0 -8000 0 -20 0 -6 0 -8000 0\n[End]").unwrap();
    fs::write(
        dir.join("sub.inc"),
        ".subckt link p n q m\nYch p n q m nport file=\"Unequal.S2P\"\n.ends",
    )
    .unwrap();
    let deck = "Differential channel\n.include models/sub.inc\nXin a aret b bret link\nP1 a aret z0=25\nP2 b bret z0=100\nVa aret 0 1\nVb bret 0 2\n.sp lin 1 1k 1k";
    let rows = csv(&success(bench.run("d.sp", deck, &[])));
    close(rows[0][3], 0.1);
    close(rows[0][5], 10f64.powf(-0.3));
    let original = bench.read("models/Unequal.S2P");
    let out = bench.run(
        "d.sp",
        &deck.replace("z0=25", "z0=100"),
        &["--touchstone", "models/Unequal.S2P"],
    );
    assert!(String::from_utf8_lossy(&out.stderr).contains("also a deck input"));
    assert!(!out.status.success());
    assert_eq!(original, bench.read("models/Unequal.S2P"));
}

#[test]
fn hb_on_distributed_networks_matches_ac_at_the_drive_frequency() {
    let bench = Bench::new();
    fs::write(
        bench.0.join("load.s1p"),
        "# MHz Y RI R 50\n0 1 0\n600 1 0\n",
    )
    .unwrap();
    for (name, line) in [
        ("Y", "Yload out 0 nport file=\"load.s1p\"\nRin in out 50"),
        ("T", "T1 in 0 out 0 z0=50 td=1n\nRload out 0 50"),
        (
            "O",
            "O1 in 0 out 0 wire\n.model wire LTRA (r=10 l=250n c=100p len=1)\nRload out 0 50",
        ),
    ] {
        let deck = format!("{name} network\nVin src 0 SIN(0 1 120meg) AC 1\nRsrc src in 50\n{line}\n.hb 120meg 5\n.ac lin 1 1meg 1meg");
        let ac = csv(&success(bench.analysis(
            "ac",
            "ref.sp",
            &deck,
            &[
                "--probe", "v(out)", "--start", "120e6", "--stop", "600e6", "--points", "2",
            ],
        )));
        let run = |threads| {
            success(bench.analysis(
                "hb",
                "hb.sp",
                &deck,
                &["--probe", "v(out)", "--threads", threads],
            ))
        };
        let serial = run("1");
        assert_eq!(serial, run("20"));
        let fundamental: Vec<f64> = serial
            .lines()
            .nth(2)
            .unwrap()
            .split(',')
            .skip(1)
            .map(|v| v.parse().unwrap())
            .collect();
        assert!(fundamental[3] > 0.1);
        close(fundamental[3], ac[0][3]);
        close(fundamental[4], ac[0][4] - 90.);
        assert!(fundamental[5] < 1e-8);
    }
}

#[test]
fn spectre_hb_resolves_parameterized_frequency_and_source_current() {
    let bench = Bench::new();
    let deck = "simulator lang=spectre
parameters carrier=1M count=5
stim (in 0) vsource type=sine ampl=1 freq=carrier
load (in 0) resistor r=50
tone hb fundfreqs=[carrier] maxharms=[count]";
    let run = |threads| {
        success(bench.analysis(
            "hb",
            "tone.scs",
            deck,
            &["--probe", "i(stim)", "--threads", threads],
        ))
    };
    let serial = run("1");
    assert_eq!(serial, run("20"));
    assert_eq!(serial.lines().count(), 7);
    let fundamental: Vec<f64> = serial
        .lines()
        .nth(2)
        .unwrap()
        .split(',')
        .skip(1)
        .map(|s| s.parse().unwrap())
        .collect();
    close(fundamental[0], 1e6);
    close(fundamental[3], 0.02);
    close(fundamental[4], 90.);
}

#[test]
fn named_spectre_envlp_binds_parameters_and_matches_cli() {
    let bench = Bench::new();
    let stage = "simulator lang=spectre
parameters carrier=1M span=40u
stim (in 0) vsource type=sine ampl=1 freq=carrier
load (in 0) resistor r=50
stationary hb fund=carrier harms=3";
    let card = "burst envlp fundfreqs=[carrier] maxharms=[2] stop=span step=2u minstep=100n maxstep=8u abstol=1f reltol=1m";
    let deck = format!("{stage}\n{card}");
    let common = [
        "--engine",
        "envlp",
        "--pwl",
        "4.25u,-0.5;12u,1;23.5u,0",
        "--probe",
        "v(in)",
    ];
    let run = |src: &str, args: &[&str]| {
        bench.analysis("rf", "burst.scs", src, &[&common[..], args].concat())
    };
    for (stop, max_step, overrides) in [
        ("40u", "8u", &[][..]),
        ("21u", "4u", &["--stop", "21u", "--max-step", "4u"][..]),
    ] {
        let controls = [
            "--adaptive",
            "--stop",
            stop,
            "--harmonics",
            "2",
            "--dtau",
            "2u",
            "--min-step",
            "100n",
            "--max-step",
            max_step,
            "--atol",
            "1f",
            "--rtol",
            "1m",
        ];
        assert_eq!(
            success(run(&deck, overrides)),
            success(run(stage, &controls))
        );
    }

    for (bad, msg) in [
        (
            format!("{card} unknown=5"),
            "unsupported Spectre parameter unknown",
        ),
        (card.replace("stop=span ", ""), "missing parameter stop"),
        (
            card.replace("[carrier]", "[carrier carrier]"),
            "one driven carrier",
        ),
        (
            format!("{card}\nsecond {}", card.split_once(' ').unwrap().1),
            "multiple envlp",
        ),
    ] {
        let out = run(&format!("{stage}\n{bad}"), &[]);
        assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(msg),
            "{out:?}"
        );
    }
}

#[test]
fn spectre_hbac_converts_a_phased_probe_on_the_signed_frequency_grid() {
    let bench = Bench::new();
    let deck = r#"simulator lang=spectre
parameters carrier=1M fp=1.25M
subckt pump (x ref)
parameters probe=1
stim (x ref) vsource type=sine ampl=0.2 freq=carrier mag=7 pacmag=probe pacphase=90
ends pump
src (out ref) pump probe=2
common (ref 0) vsource dc=0.8
tone hb fund=carrier harms=3
convert hbac values=[fp 1.75M] maxsideband=2"#;
    let probe = ["--probe", "v(out,ref)"];
    let run = |threads| {
        success(bench.analysis(
            "hb",
            "convert.scs",
            deck,
            &[probe[0], probe[1], "--threads", threads],
        ))
    };
    let serial = run("1");
    assert_eq!(serial, run("20"));
    let rows = csv(&serial);
    assert_eq!(rows.len(), 10);
    for (i, row) in rows.iter().enumerate() {
        let hz = if i < 5 { 1.25e6 } else { 1.75e6 };
        let h = (i % 5) as i32 - 2;
        let gain = if h == 0 { 1. } else { 0. };
        assert_eq!(
            &row[..3],
            &[hz, f64::from(h), f64::from(h).mul_add(1e6, hz)]
        );
        close(row[3], 0.);
        close(row[4], 2. * gain);
        close(row[5], 2. * gain);
        if gain != 0. {
            close(row[6], 20. * gain.log10());
            close(row[7], 90.);
        }
    }
    let spectrum = success(bench.analysis(
        "hb",
        "convert.scs",
        deck,
        &["--probe", "v(out,ref)", "--spectrum"],
    ));
    let hb_only = deck
        .lines()
        .filter(|line| !line.starts_with("convert "))
        .collect::<Vec<_>>()
        .join("\n");
    assert_eq!(
        spectrum,
        success(bench.analysis("hb", "pump.scs", &hb_only, &probe))
    );
    assert!(spectrum.lines().next().unwrap().ends_with("thd_percent"));
    let conflict = bench.analysis(
        "hb",
        "convert.scs",
        deck,
        &["--probe", "v(out,ref)", "--spectrum", "--pac"],
    );
    assert!(!conflict.status.success() && conflict.stdout.is_empty());
    assert!(String::from_utf8_lossy(&conflict.stderr).contains("choose either --spectrum or --pac"));
    let named = csv(&success(bench.analysis(
        "hb",
        "convert.scs",
        deck,
        &[
            "--pac",
            "1.1meg",
            "--source",
            "src.stim",
            "--sideband",
            "0",
            probe[0],
            probe[1],
        ],
    )));
    assert_eq!(named.len(), 1);
    close(named[0][3], 1.);
    close(named[0][4], 0.);
}

#[test]
fn hb_pac_cli_reports_zero_conversion_and_rejects_a_late_alias_atomically() {
    let bench = Bench::new();
    let deck = "linear load\nVin in 0 SIN(0 1 1meg) AC 1\nR1 in 0 50\n.hb 1meg 2";
    let run = |args: &[&str]| {
        let mut options = vec!["--pac", "--probe", "i(vin)"];
        options.extend_from_slice(args);
        bench.analysis("hb", "linear.sp", deck, &options)
    };
    let result = success(run(&["--frequency", "1.25meg", "--json"]));
    assert!(result.contains("1250000,-2,-750000,0,0,0,null,0"));
    let out = run(&[
        "--start", "1.25e6", "--stop", "1.5e6", "--scale", "lin", "--points", "2",
    ]);
    assert!(!out.status.success() && out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains("alias"));
}

#[test]
fn hb_ip3_decimal_sweep_cannot_infer_cubic_slope_from_roundoff() {
    let bench = Bench::new();
    let deck = "Cubic and fifth-order amplifier
P1 in 0 port=1
Rin in 0 50
P2 out 0 port=2
Bamp internal 0 V=v(in)+0.001*v(in)*v(in)*v(in)+v(in)*v(in)*v(in)*v(in)*v(in)
Rout internal out 50
.end";
    let run = |start| {
        bench.analysis(
            "rf",
            "mix.sp",
            deck,
            &[
                "--engine",
                "hb",
                "--rs",
                "50",
                "--rl",
                "50",
                "--f1",
                "1meg",
                "--ip3",
                "1.25meg",
                "--start-dbm",
                start,
                "--stop-dbm",
                "-1",
                "--step-db",
                "0.6",
            ],
        )
    };
    // The fifth-order term dominates throughout this range.
    let out = run("-13");
    assert!(!out.status.success() && out.stdout.is_empty(), "{out:?}");
    assert!(String::from_utf8_lossy(&out.stderr).contains("no resolved small-signal cubic"));
    // At low drive, 3/4 * 0.001 * Vpeak² = 1 at the extrapolated intercept.
    let iip3 = csv(&success(run("-50")))[0][3];
    assert!((iip3 - 41.25).abs() < 0.05, "{iip3}");
}

#[test]
fn hb_ip3_accounts_for_the_output_network_at_the_im3_frequency() {
    let bench = Bench::new();
    let f1 = 16_777_216.;
    let mut touchstone = String::from("# Hz S RI R 50\n");
    for i in 0..=32 {
        let ratio = f64::from(i) / 4.;
        let re = 0.7 / (1. + ratio * ratio);
        let im = -ratio * re;
        touchstone.push_str(&format!("{} 0 0 {re} {im} {re} {im} 0 0\n", ratio * f1));
    }
    fs::write(bench.0.join("low.s2p"), touchstone).unwrap();
    for line in [
        "Y1 near 0 out 0 nport file=\"low.s2p\"",
        "T1 near 0 out 0 z0=20 td=12n",
        "O1 near 0 out 0 cable\n.model cable LTRA (r=5 l=90n g=0.001 c=225p len=3)",
    ] {
        let network = format!("Rout internal near 80\n{line}");
        let dut = format!("Filtered cubic DUT\nP1 in 0 port=1\nRin in 0 40\nP2 out 0 port=2\nBamp internal 0 V=4*v(in)-12*v(in)*v(in)*v(in)\n{network}");
        let run = |threads| {
            success(bench.analysis(
                "rf",
                "mix.sp",
                &dut,
                &[
                    "--rs",
                    "40",
                    "--rl",
                    "80",
                    "--f1",
                    "16777216",
                    "--ip3",
                    "20971520",
                    "--engine",
                    "hb",
                    "--harmonics",
                    "5",
                    "--threads",
                    threads,
                    "--start-dbm",
                    "-35",
                    "--stop-dbm",
                    "-32",
                ],
            ))
        };
        let serial = run("1");
        assert_eq!(serial, run("20"));
        let rows = csv(&serial);
        let ac = format!("Output transfer\nVin internal 0 AC 1\n{network}\nRload out 0 80\n.ac lin 2 12582912 16777216");
        let gains = csv(&success(bench.analysis(
            "ac",
            "link.sp",
            &ac,
            &["--probe", "v(out)"],
        )));
        // The loaded linear carrier is 4*x*H(F1), and IM3 is 9*x³*H(2F1-F2).
        let (hm, h1) = (gains[0][3], gains[1][3]);
        let expected = 10. * (1000. * 4. * h1 / (80. * 9. * hm)).log10();
        let gain = 10. * (8. * h1 * h1).log10();
        for (measured, exact) in [(rows[0][3], expected), (rows[0][4], expected + gain)] {
            assert!(
                (measured - exact).abs() <= 0.15,
                "{line}: {measured} vs {exact}"
            );
        }
    }
}

#[cfg(unix)]
#[test]
fn osdi_nonlinear_charge_ip3_matches_shooting_and_closed_form() {
    let bench = Bench::new();
    let src =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_diode.c");
    assert!(Command::new("cc")
        .args(["-shared", "-fPIC", "-O2"])
        .arg(src)
        .args(["-lm", "-o"])
        .arg(bench.0.join("diode.osdi"))
        .status()
        .unwrap()
        .success());
    let deck = "Charge mixer\nP1 in 0 port=1\nRin in 0 40\nP2 out 0 port=2\nEcopy a 0 in 0 1\nVsense a b 0\nNdiode b 0 pd\n.model pd diode\nFout 0 out Vsense 1";
    let run = |engine, threads, mesh: &[&str]| {
        let mut args = vec![
            "--rs",
            "40",
            "--rl",
            "80",
            "--f1",
            "16777216",
            "--ip3",
            "20971520",
            "--osdi",
            "diode.osdi",
            "--start-dbm",
            "-35",
            "--stop-dbm",
            "-32",
            "--engine",
            engine,
            "--threads",
            threads,
        ];
        args.extend_from_slice(mesh);
        success(bench.analysis("rf", "charge.sp", deck, &args))
    };
    let hb = run("hb", "1", &["--harmonics", "5"]);
    assert_eq!(hb, run("hb", "20", &["--harmonics", "5"]));
    let (hb, shooting) = (csv(&hb), csv(&run("shooting", "1", &["--samples", "256"])));
    // q=0.01*(x+x³/3) dominates. Differentiation weights IM3 by 0.75*F1.
    let expected = 10. * (1000.0_f64 * 4. / (0.75 * 80.)).log10();
    assert!((hb[0][3] - expected).abs() <= 0.15);
    for i in [3, 4] {
        assert!((hb[0][i] - shooting[0][i]).abs() <= 0.2);
    }
}

#[test]
fn hb_ip3_rejects_a_fifth_order_mixing_product() {
    let bench = Bench::new();
    let quintic = include_str!("../sp/cubic.sp").replace("12*v(in)*v(in)*v(in)", "200*v(in)^5");
    let out = bench.analysis(
        "rf",
        "quintic.sp",
        &quintic,
        &[
            "--engine",
            "hb",
            "--harmonics",
            "5",
            "--rs",
            "40",
            "--rl",
            "80",
            "--f1",
            "1meg",
            "--ip3",
            "1.25meg",
            "--start-dbm",
            "-20",
            "--stop-dbm",
            "-17",
        ],
    );
    assert!(!out.status.success() && out.stdout.is_empty());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("no resolved small-signal cubic"),
        "{out:?}"
    );
}

#[test]
fn hb_pac_preserves_complex_conversion_at_negative_output_frequency() {
    let bench = Bench::new();
    let deck = "Cubic converter\nVin x 0 SIN(0 0.2 1meg 0 0 30) AC 2 90\nVref ref 0 0.8\nBamp out ref V=2*v(x)-4*v(x)*v(x)*v(x)\n.hb 1meg 3";
    let rows = csv(&success(bench.analysis(
        "hb",
        "signed.sp",
        deck,
        &["--pac", "1.25meg", "--probe", "v(out,ref)"],
    )));
    assert_eq!(rows.len(), 7);
    // d(2x - 4x³)/dx at h=±2 is 3 A² exp(±j 60°). The input phasor is 2j.
    for h in [-2, 2] {
        let row = &rows[(3 + h) as usize];
        let angle = f64::from(90 + 30 * h).to_radians();
        assert_eq!(row[2], 1.25e6 + f64::from(h) * 1e6);
        close(row[3], 0.24 * angle.cos());
        close(row[4], 0.24 * angle.sin());
        close(row[6], 20. * 0.12_f64.log10());
    }
}

#[test]
fn opposing_pac_currents_cancel_on_the_ac_card_grid() {
    let bench = Bench::new();
    let deck = "Differential current probes\nI1 p n SIN(0 1m 1meg) AC 1\nI2 n p DC 0 AC 1\nRp p 0 40\nRn n 0 80\n.hb 1meg 2\n.ac lin 1 1.25meg 1.25meg";
    let run = |extra: &[&str]| {
        let mut flags = vec!["--pac", "--probe", "v(p,n)", "--sideband", "0"];
        flags.extend_from_slice(extra);
        success(bench.analysis("hb", "current.sp", deck, &flags))
    };
    let cancelled = run(&[]);
    assert_eq!(cancelled.lines().nth(1), Some("1250000,0,1250000,0,0,0,,0"));
    let named = csv(&run(&["--source", "i1"]));
    close(named[0][3], -120.);
    close(named[0][6], 20. * 120_f64.log10());
}

#[cfg(unix)]
#[test]
fn hb_pac_and_hbac_resolve_the_high_harmonic_mixer_jacobian() {
    let bench = Bench::new();
    // T_2n(x) = 2*T_n(x)^2 - 1. On the orbit p=0, the output is
    // identically zero but its probe derivative is cos(16*w*t).
    let mut t16 = String::from("v(lo)");
    for _ in 0..4 {
        t16 = format!("(2*({t16})^2-1)");
    }
    let mixer = format!("Vlo lo 0 SIN(0 1 1meg 0 0 90)\nVp p 0 DC 0 AC 1\nBout out 0 V=v(p)*{t16}");
    // Spectre accepts the same law as a native model.
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    assert!(Command::new("cc")
        .args(["-shared", "-fPIC", "-O2", "-I"])
        .arg(root.join("../zams-osdi/tests/osdi_mock"))
        .arg(root.join("tests/sp/chebyshev_mixer.c"))
        .arg("-o")
        .arg(bench.0.join("mixer.osdi"))
        .status()
        .unwrap()
        .success());
    for spectre in [false, true] {
        let (file, deck, mut options) = if spectre {
            (
                "mix.scs",
                String::from(
                    "simulator lang=spectre
lo (pump 0) vsource type=sine ampl=1 freq=1M sinephase=90 mag=0
stim (p 0) vsource dc=0 pacmag=1
load (out 0) resistor r=1
pump_analysis hb fund=1M harms=4
probe hbac values=[1.25M]
simulator lang=spice
Nmix out p pump 0 dut
.model dut chebyshev",
                ),
                vec!["--osdi", "mixer.osdi"],
            )
        } else {
            (
                "mix.sp",
                format!("Mixer\n{mixer}\n.hb 1meg 4"),
                vec!["--pac", "1.25meg"],
            )
        };
        options.extend(["--probe", "v(out)", "--sideband", "0"]);
        let run = |k, threads| {
            bench.analysis(
                "hb",
                file,
                &deck,
                &[&options[..], &["--harmonics", k, "--threads", threads]].concat(),
            )
        };
        let coarse = run("2", "1");
        assert!(!coarse.status.success() && coarse.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&coarse.stderr)
                .contains("unresolved HB PAC Jacobian harmonic 0"),
            "{coarse:?}"
        );
        // K=4 avoids the sampling alias but still omits harmonic 16.
        let truncated = run("4", "1");
        assert!(!truncated.status.success() && truncated.stdout.is_empty());
        assert!(String::from_utf8_lossy(&truncated.stderr).contains("conversion energy"));
        let resolved = success(run("16", "1"));
        assert_eq!(resolved, success(run("16", "20")));
        let rows = csv(&resolved);
        assert_eq!(rows.len(), 1);
        assert_eq!(&rows[0][..3], &[1.25e6, 0., 1.25e6]);
        assert!(rows[0][5].abs() < 1e-12, "{resolved}");
    }
}

#[test]
fn hb_pac_and_hbac_reject_rounded_half_harmonics_but_accept_detuning() {
    let bench = Bench::new();
    let linear = "Vin in 0 SIN(0 1 1000000.2) AC 1\nRin in 0 1";
    for spectre in [false, true] {
        let run = |hz| {
            let mut options = vec!["--probe", "v(in)", "--sideband", "0"];
            if spectre {
                let deck = format!("simulator lang=spectre\npump hb fund=1000000.2 harms=2\nprobe hbac values=[{hz}]\nsimulator lang=spice\n{linear}");
                bench.analysis("hb", "rounded.scs", &deck, &options)
            } else {
                options.extend(["--pac", hz]);
                bench.analysis(
                    "hb",
                    "rounded.sp",
                    &format!("Rounded half harmonic\n{linear}\n.hb 1000000.2 2"),
                    &options,
                )
            }
        };
        let aliased = run("1500000.3");
        assert!(!aliased.status.success() && aliased.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&aliased.stderr).contains("half-integer aliasing"),
            "{aliased:?}"
        );
        let rows = csv(&success(run("1500000.3001")));
        assert_eq!(rows.len(), 1);
        close(rows[0][3], 1.);
        close(rows[0][4], 0.);
    }
}

#[test]
fn hb_ip3_rejects_drifting_intercepts_within_the_slope_tolerance() {
    let bench = Bench::new();
    // At -30 and -27 dBm the quintic adds 2% and 4% to the cubic
    // product. The slope is 3.056 dB/dB but the intercept moves 0.084 dB.
    let deck =
        include_str!("../sp/cubic.sp").replace("12*v(in)*v(in)*v(in)", "12*v(in)^3-1800*v(in)^5");
    let out = bench.analysis(
        "rf",
        "quintic.sp",
        &deck,
        &[
            "--engine",
            "hb",
            "--f1",
            "1meg",
            "--ip3",
            "1.25meg",
            "--rs",
            "40",
            "--rl",
            "80",
            "--start-dbm",
            "-30",
            "--stop-dbm",
            "-27",
        ],
    );
    assert!(!out.status.success() && out.stdout.is_empty());
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("no resolved small-signal cubic"),
        "{out:?}"
    );
}

// Run the original .tran and .meas cards without forcing stops at the
// measurement times. Compare both the accepted trajectory and the readout.
fn line_measurements<const N: usize>(
    deck: &str,
    method: &str,
    names: [&str; N],
) -> ([f64; N], String, usize) {
    line_measurements_with_restart(deck, method, names, None)
}

fn line_measurements_with_restart<const N: usize>(
    deck: &str,
    method: &str,
    names: [&str; N],
    save_at: Option<&str>,
) -> ([f64; N], String, usize) {
    let bench = Bench::new();
    fs::write(bench.0.join("line.sp"), deck).unwrap();
    let run = |threads, flags: &[&str]| {
        let mut args = vec!["--profile", "--threads", threads, "--probe", "v(b)"];
        if method != "trap" {
            args.extend(["--method", method]);
        }
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&bench.0)
            .env("RAYON_NUM_THREADS", threads)
            .args(["sim", "line.sp"])
            .args(args)
            .args(flags)
            .output()
            .unwrap();
        let log = String::from_utf8(out.stderr).unwrap();
        assert!(out.status.success(), "{method} {deck}\n{log}");
        let field = |key| {
            log.split_whitespace()
                .find_map(|word| word.strip_prefix(key))
                .unwrap_or_else(|| panic!("{log}"))
        };
        let hash = u64::from_str_radix(field("trajectory_hash="), 16).unwrap();
        let steps = field("accepted=").parse::<usize>().unwrap();
        let values = names.map(|name| {
            let prefix = format!("{name} = ");
            log.lines()
                .find_map(|line| line.strip_prefix(&prefix))
                .unwrap_or_else(|| panic!("{log}"))
                .parse::<f64>()
                .unwrap()
                .to_bits()
        });
        ((hash, values, steps), out.stdout)
    };
    let (serial, wave) = match save_at {
        Some(t) => run("1", &["--save-state", "state", "--save-at", t]),
        None => run("1", &[]),
    };
    let (parallel, trace) = run("4", &[]);
    assert_eq!(serial, parallel, "{method} {deck}");
    assert!(wave == trace, "{method} {deck}");
    let wave = String::from_utf8(wave).unwrap();
    let (hash, values, steps) = serial;
    if save_at.is_some() {
        let ((resumed, measures, _), trace) = run("4", &["--restart", "state"]);
        assert_eq!((hash, values), (resumed, measures), "{method} {deck}");
        let trace = String::from_utf8(trace).unwrap();
        let suffix = trace.split_once('\n').unwrap().1;
        assert!(
            !suffix.is_empty() && wave.ends_with(suffix),
            "{method} {deck}"
        );
    }
    (values.map(f64::from_bits), wave, steps)
}

#[test]
fn tline_switch_steps_survive_cascaded_reflections() {
    // #1589. Check both sides of the coincident arrivals at 22.7 ns
    // against the reflection lattice (100 ps ticks). ngspice-47 with
    // TMAX=10 ps and 5 ps gives 1.08395 V at 29 ns.
    let deck = "two ideal lines, clocked switch at the driver
V1 in 0 1
R1 in n1 10
S0 n1 0 c 0 sm
T1 n1 0 n2 0 z0=75 td=0.7n
T3 n2 0 b 0 z0=50 td=1.3n
R3 b 0 1k
Vc c 0 PULSE(0 1 5n 1n 1n 9n 40n)
.model sm sw vt=0.5 vh=0 ron=20 roff=1meg
.tran 0.1n 30n
.meas tran before FIND v(b) AT=22.65n
.meas tran after FIND v(b) AT=22.75n
.meas tran v29 FIND v(b) AT=29n
.end";
    for method in ["trap", "gear", "trbdf2", "be"] {
        let (values, _, _) = line_measurements(deck, method, ["before", "after", "v29"]);
        for (v, expected) in values
            .into_iter()
            .zip([1.086273875, 1.101054506, 1.083946876])
        {
            assert!((v - expected).abs() < 1e-6, "{method} {values:?}");
        }
    }
}

#[test]
fn tline_switch_steps_cross_ideal_and_low_loss_lines_in_cascade() {
    // #2120. Continue past switch opening and the returning echoes at
    // 17.1 and 17.7 ns. Check v8 against LTRA at a 2 ps step and the
    // nearly settled return against Trap and Gear with reltol=1e-5.
    for line in [
        "O2 b 0 q 0 lm\n.model lm ltra r=1 l=250n g=0 c=100p len=0.32",
        "W2 b 0 q 0 rlgcmodel=lm n=1 l=0.32\n.model lm w modeltype=rlgc n=1 lo=250n co=100p ro=1 go=0",
    ] {
        let deck = format!("Cascaded lines
Vs s 0 1
S1 s a c 0 sm
Vc c 0 PULSE(0 1 2n 0.1n 0.1n 9n 22n)
R1 a 0 50
T1 a 0 b 0 z0=50 td=0.6n
{line}
R2 q 0 10k
.model sm sw vt=0.5 vh=0 ron=26 roff=1meg
.tran 0.5n 22n
.meas tran v8 find v(q) at=8n
.meas tran v20 find v(q) at=20n
.end");
        for method in ["trap", "gear"] {
            // Save before switch opening so the restored tolerance
            // governs the returning echoes.
            let ([v8, v20], _, steps) =
                line_measurements_with_restart(&deck, method, ["v8", "v20"], Some("10n"));
            assert!((v8 - 0.97425).abs() < 1e-5, "{method} {line} {v8}");
            assert!((v20 - 4.97226e-5).abs() < 1e-6, "{method} {line} {v20}");
            assert!(steps < 4000, "{method} {line} {steps} steps");
        }
    }
}

#[test]
fn tline_switch_steps_resolve_weak_lossy_echoes() {
    // #1589. A 0.5 ohm line drives 50 || 20 ohms after the switch closes.
    let dc = 1. / (1. + 300.5 * (1. / 50. + 1. / 20.));
    for deck in [
        include_str!("../../../../tests/fixtures/issues/1589/w.sp"),
        include_str!("../../../../tests/fixtures/issues/1589/o.sp"),
    ] {
        // Both reflection coefficients exceed 0.95 in magnitude.
        let strong = deck.replace("n1 300", "n1 2k").replace("ron=20", "ron=1");
        for method in ["trap", "gear", "trbdf2", "be"] {
            let (values, _, steps) = line_measurements(deck, method, ["v7", "v9", "v29"]);
            // ngspice-47 LTRA with TMAX=10, 5 and 2 ps agrees at 7 and 9 ns.
            for (v, expected) in values.into_iter().zip([0.0383423, 0.0442970, dc]) {
                assert!((v - expected).abs() < 1e-6, "{method} {deck} {values:?}");
            }
            // TR-BDF2 takes about 1200 steps here and 2200 on the strong line.
            assert!(steps < 2000, "{method} {deck} {steps} steps");
            let ([v], _, steps) = line_measurements(&strong, method, ["v29"]);
            // The strong line is still ringing at 29 ns (ngspice-47, TMAX=5 ps).
            assert!((v - 0.000444343).abs() < 1e-6, "{method} {strong} {v}");
            assert!(steps < 3000, "{method} {strong} {steps} steps");
        }
    }
}

#[test]
fn tline_feedback_oscillation_grows_on_the_default_mesh() {
    // #1358. Zams Trap and ngspice-47 with TMAX=10 ps agree to 10 uV.
    // In ngspice the pole is a -100 VCVS, 1k / 1n RC and unity buffer.
    let deck = "feedback loop, gain 100, pole 1 us, 7.1 ns line
E1 x 0 LAPLACE b 0 -100 / 1 1e-06
Vp x y PULSE(0 1 1n 1n 1n 1 2)
R1 y a 10
T1 a 0 b 0 Z0=50 TD=7.1e-09
R2 b 0 200
.tran 5n 4u
.meas tran pp1 PP v(b) FROM=0.3u TO=0.6u
.meas tran pp2 PP v(b) FROM=1u TO=1.3u
.meas tran pp3 PP v(b) FROM=2u TO=2.3u
.meas tran pp4 PP v(b) FROM=3.6u TO=3.9u
.end";
    let windows = ["pp1", "pp2", "pp3", "pp4"];
    for method in ["trap", "gear", "be", "trbdf2"] {
        let (pp, trace, _) = line_measurements(deck, method, windows);
        assert!(pp.windows(2).all(|w| w[1] > w[0]), "{method} {pp:?}");
        // Backward Euler has appreciable first-order damping over 4 us.
        // Require growth for all methods and check the second-order envelope.
        if method == "be" {
            assert!(pp[3] > 3., "{method} {pp:?}");
            continue;
        }
        for (v, reference) in pp.iter().zip([2.58140, 2.92239, 3.49796, 4.65668]) {
            assert!((v / reference - 1.).abs() < 0.02, "{method} {pp:?}");
        }
        // Check phase too, at fixed 5 ns print points in the same windows.
        for (ns, reference) in [
            (420, 0.37448),
            (1170, 0.02142),
            (2210, 1.49838),
            (3760, -2.02691),
        ] {
            let v = cell(&trace, ns / 5 - 1, "v(b)");
            assert!((v - reference).abs() < 0.04, "{method} at {ns} ns: {v}");
        }
    }
    // The same flight with distributed loss uses the passive channel's
    // launch history. Compare to its own 10 ps reference.
    let lossy = deck.replace(
        "T1 a 0 b 0 Z0=50 TD=7.1e-09",
        "O1 a 0 b 0 lm\n.model lm ltra r=1e-3 g=0 l=250n c=100p len=1.42",
    );
    for method in ["trap", "gear"] {
        let (pp, _, _) = line_measurements(&lossy, method, windows);
        for (v, reference) in pp.iter().zip([2.57858, 2.91541, 3.48303, 4.62292]) {
            assert!((v / reference - 1.).abs() < 0.02, "{method} {pp:?}");
        }
    }
}

#[test]
fn tline_smooth_arrivals_resolve_both_exponential_edges() {
    let t = "Rs s a 50\nT1 a 0 b 0 Z0=50 TD=500n";
    let o = "Rs s a 50\nO1 a 0 b 0 lm\n.model lm ltra r=0 g=0 l=250n c=100p len=100";
    let w = "Rs s a 50\nW1 N=1 a 0 b 0 RLGCMODEL=wire L=100
.model wire W MODELTYPE=RLGC N=1 Ro=1e-3 Lo=250n Co=100p";
    let e = "E1 b 0 s 0 0.5 TD=500n";
    let lossy = o.replace("r=0", "r=1e-3");
    // Sample each edge one time constant after arrival. Use the exact
    // matched response and the 25 ps Trap and Gear grid for 0.1 ohm loss.
    let decay = (-1_f64).exp();
    let matched = [0.5 * (1. - decay), 0.5 * decay];
    let attenuated = [0.315730, 0.1837595];
    for (line, reference) in [
        (t, matched),
        (o, matched),
        (e, matched),
        (&lossy, attenuated),
        (w, attenuated),
    ] {
        let deck = format!(
            "EXP edge through a matched 500 ns line
Vs s 0 EXP(0 1 10n 1n 60n 2n)
{line}
Rb b 0 50
.tran 20n 1u
.meas tran v1 FIND v(b) AT=511n
.meas tran v2 FIND v(b) AT=562n
.end"
        );
        for method in ["trap", "gear", "be", "trbdf2"] {
            let (v, _, _) = line_measurements(&deck, method, ["v1", "v2"]);
            // Allow 0.02% of the swing for launch and receiver interpolation.
            for (sample, expected) in v.iter().zip(reference) {
                assert!((sample - expected).abs() < 1e-4, "{method} {line} {v:?}");
            }
        }
    }
}

#[test]
fn tline_short_flight_can_retry_with_the_newest_launch() {
    // The accepted endpoint can supply a third sample for interpolation
    // at the receiver. This must not create a jump at the start of a retry.
    let deck = "short flight on a nonuniform mesh
Vs s 0 SIN(0 1 100meg)
Rs s a 50
T1 a 0 b 0 Z0=50 TD=32p
Rb b 0 50
.options reltol=1e-5
.tran 0.56n 5n
.meas tran v1 FIND v(b) AT=2n
.end";
    let reference = 0.5 * (std::f64::consts::TAU * 100e6 * (2e-9 - 32e-12)).sin();
    for method in ["trap", "gear"] {
        let ([v], _, _) = line_measurements(deck, method, ["v1"]);
        assert!((v - reference).abs() < 1e-5, "{method} {v}");
    }
}

const PAIR: &str = "W1 N=2 a b 0 c d 0 RLGCMODEL=pair L=0.1
.model pair W MODELTYPE=RLGC N=2
+ Lo=250n 40n 250n Co=100p -10p 100p";

#[test]
fn rlgc_assertion_uses_transient_lines_without_changing_the_analysis() {
    let b = Bench::new();
    let deck = "terminated W line
V1 a 0 DC 0 AC 1 SIN(0 1 1meg)
R1 a b 50
W1 b 0 c 0 RLGCMODEL=wm N=1 L=.2
.model wm W MODELTYPE=RLGC N=1 Lo=250n Co=100p Ro=10
R2 c 0 50
.ac lin 1 1meg 1meg
.noise v(c) V1 lin 1 1meg 1meg
.dc V1 0 1 1
.tran 10n 300n
.assert v(c) max=5
.end";
    let control = deck.replace(".assert v(c) max=5\n", "");
    for cmd in ["op", "ac", "dc", "noise", "hb"] {
        let args: &[&str] = match cmd {
            "ac" | "dc" => &["--probe", "v(c)"],
            "hb" => &["--fund", "1meg", "--harmonics", "3", "--probe", "v(c)"],
            _ => &[],
        };
        let run = |src| b.analysis(cmd, "w.sp", src, args);
        let result = success(run(deck));
        assert!(!result.is_empty(), "{cmd}");
        assert_eq!(result, success(run(&control)), "{cmd}");
        let bad = run(&deck.replace("max=5", "max=0.1"));
        assert_eq!(bad.status.code(), Some(1), "{cmd} {bad:?}");
        assert!(String::from_utf8_lossy(&bad.stderr).contains(r#""violated":true"#));
    }
}

#[test]
fn mtline_reflections_and_checkpoint() {
    let bench = Bench::new();
    let deck = format!(
        "W reflections
{PAIR}
Vin src 0 PWL(0 0 100p 0 200p 1)
Ra src a 50
Rb b 0 50
Rc c 0 50
Rd d 0 50
.tran 5p 2n 0 2p"
    );
    let simulate = |threads, flags: &[&str]| {
        success(bench.analysis(
            "sim",
            "w.sp",
            &deck,
            &[&["--probe", "v(b),v(d)", "--threads", threads][..], flags].concat(),
        ))
    };
    let save = |workers| simulate(workers, &["--save-state", "state", "--save-at", "3.5e-10s"]);
    let resume = |workers| simulate(workers, &["--restart", "state"]);
    let serial = save("1");
    let suffix = resume("1");
    assert_eq!(serial, save("20"));
    assert_eq!(suffix, resume("20"));
    assert!(fs::read(bench.0.join("state"))
        .unwrap()
        .starts_with(b"ZAMSCKP\0"));
    assert!(suffix.lines().count() > 300);
    assert!(serial.ends_with(suffix.split_once('\n').unwrap().1));
    let mut worst = [0_f64; 2];
    for row in csv(&serial) {
        // Independent reflection series in the even/odd basis. Each returning
        // wave makes one round trip and sees the same reflection at each end.
        let mode = |l: f64, c: f64| {
            let z = (l / c).sqrt();
            let delay = 0.1 * (l * c).sqrt();
            let r = (50. - z) / (50. + z);
            let launch = |t: f64| {
                z / (50. + z)
                    * (0..4)
                        .map(|k| {
                            r.powi(2 * k)
                                * ((t - 2. * f64::from(k) * delay - 100e-12) / 100e-12)
                                    .clamp(0., 1.)
                        })
                        .sum::<f64>()
            };
            [
                launch(row[0]) + r * launch(row[0] - 2. * delay),
                (1. + r) * launch(row[0] - delay),
            ]
        };
        let even = mode(290e-9, 90e-12);
        let odd = mode(210e-9, 110e-12);
        for j in 0..2 {
            worst[j] = worst[j].max((row[j + 1] - (even[j] - odd[j]) / 2.).abs());
        }
    }
    eprintln!("maximum NEXT/FEXT errors {worst:?} V");
    assert!(worst.iter().all(|&err| err <= 1e-9));
}

#[test]
fn mtline_spice_and_spectre_mixed_modes() {
    let b = Bench::new();
    let ports = "P1 a 0 port=1\nP2 b 0 port=2\nP3 c 0 port=3\nP4 d 0 port=4";
    let deck = format!("W network\n{ports}\n{PAIR}\n.sp lin 5 1meg 1g 0");
    let spice = success(b.run("w.sp", &deck, &["--mixed-mode"]));
    let scs = "simulator lang=spectre
p1 (a 0) port num=1
p2 (b 0) port num=2
p3 (c 0) port num=3
p4 (d 0) port num=4
subckt link (a b c d)
parameters length=0.2
tl (a c b d 0 0) pair len=length
ends link
model pair mtline n=2 l=[250n 40n 40n 250n] c=[100p -10p 100p]
dut (a b c d) link length=0.1
sweep sp start=1M stop=1G lin=4 mode=mm";
    assert_eq!(spice, success(b.run("mt.scs", scs, &["--threads", "20"])));
    let header: Vec<_> = spice.lines().next().unwrap().split(',').collect();
    let col = |name: &str| header.iter().position(|&s| s == name).unwrap();
    assert_eq!(
        spice,
        success(b.run("w.sp", &format!("{deck} mode=mm"), &["--threads", "1"]))
    );
    let mut worst = 0_f64;
    for values in csv(&spice) {
        worst = worst.max(values[col("scd21_re")].hypot(values[col("scd21_im")]));
        for part in ["re", "im"] {
            let s = |name: &str| values[col(&format!("{name}_{part}"))];
            close(s("sdd21"), (s("s31") - s("s32") - s("s41") + s("s42")) / 2.);
        }
    }
    eprintln!("maximum symmetric |Scd21| {worst:e}");
    assert!(worst <= 1e-9);
    let inline = scs.replace(
        "pair len=length",
        "mtline len=length l=[250n 40n 250n] c=[100p -10p 100p]",
    );
    assert_eq!(spice, success(b.run("inline.scs", &inline, &[])));
}

#[test]
fn resistive_ltra_and_w_lines_match_distributed_rc_delay_and_settling() {
    let b = Bench::new();
    // ngspice-47, 300 pi sections with the same total R and C and 5 fF load.
    // L/R is at most 4 fs, negligible on the 100 ps edge.
    for (r, len, crossing) in [("100meg", "500u", 3.13181e-9), ("1g", "150u", 3.30954e-9)] {
        for line in [
            format!("O1 in 0 b 0 m\n.model m ltra r={r} l=400n g=0 c=200p len={len}"),
            format!("W1 N=1 in 0 b 0 RLGCMODEL=m L={len}\n.model m W MODELTYPE=RLGC N=1 Lo=400n Co=200p Ro={r}"),
        ] {
            let deck = format!("resistive wire
V1 in 0 PULSE(0 1 1n 0.1n 0.1n 200n 400n)
{line}
C2 b 0 5f
.tran 20p 40n
.meas tran d50 WHEN v(b)=0.5 RISE=1
.meas tran vend FIND v(b) AT=40n
.end");
            let report = success(b.analysis("sim", "wire.sp", &deck, &["--json"]));
            let doc = json::parse(&report);
            let values = &doc["runs"].array()[0]["measurements"];
            assert!((values["d50"].number() - crossing).abs() < 1e-12, "{line}\n{report}");
            assert!((values["vend"].number() - 1.).abs() < 1e-6, "{line}\n{report}");
        }
    }
}

#[test]
fn bare_ltra_flags_leave_the_transient_unchanged() {
    let b = Bench::new();
    let simulate = |line: &str| {
        let deck = format!(
            "lossy line
V1 s 0 PULSE(0 1 0 1n 1n 20n 50n)
Rs s a 50
{line}
RL b 0 100
.tran 0.1n 30n
.end"
        );
        b.analysis("sim", "line.sp", &deck, &["--probe", "v(b)"])
    };
    let run = |params: &str| simulate(&format!("O1 a 0 b 0 lo\n.model lo LTRA {params}"));
    let plain = "r=5 l=250n g=0 c=100p len=1";
    let expected = success(run(plain));
    let local = format!(
        ".subckt line a b\nO1 a 0 b 0 lo\n.model lo LTRA {plain} nocontrol\n.ends\nX1 a b line"
    );
    assert_eq!(success(simulate(&local)), expected);
    for params in [
        format!("{plain} steplimit"),
        format!("{plain} NoControl"),
        "(NoStepLimit, r=5 l=250n lininterp g=0 c=100p len=1 truncnr)".into(),
        format!("quadinterp {plain}\n+ truncdontcut mixedinterp"),
    ] {
        assert_eq!(success(run(&params)), expected);
    }
    for bad in [
        "steplimit=1",
        "steplimits",
        "nocontrol=1",
        "nocontrols",
        "r",
    ] {
        assert!(!run(&format!("{plain} {bad}")).status.success(), "{bad}");
    }
}

#[test]
fn scalar_lossy_mtline_transient_matches_automatic_ltra_fit() {
    let b = Bench::new();
    // Skin loss requires a rational fit. LTRA uses the solver's automatic
    // order selection for these same per-unit-length parameters.
    let drive = "Vin src 0 SIN(0 1 100meg)\nRs src a 50\nRl b 0 50\n.tran 20p 3n";
    let w = format!("scalar mtline\nW1 N=1 a 0 b 0 RLGCMODEL=cable L=0.1\n.model cable W MODELTYPE=RLGC N=1 Lo=250n Co=100p Ro=20 Go=4m Rs=1m\n{drive}");
    let o = format!("scalar ltra\nO1 a 0 b 0 cable\n.model cable LTRA(len=0.1 l=250n c=100p r=20 g=4m rs=1m)\n{drive}");
    let run = |deck| {
        csv(&success(b.analysis(
            "sim",
            "scalar.sp",
            deck,
            &["--probe", "v(b)"],
        )))
    };
    let expected = run(&o);
    let actual = run(&w);
    assert_eq!(actual.len(), expected.len());
    assert!(expected.last().unwrap()[1] > 0.1);
    for (w, o) in actual.iter().zip(expected) {
        assert_eq!(w[0], o[0]);
        close(w[1], o[1]);
    }
}

#[test]
fn mtline_loss_and_w_switch_disambiguation() {
    let b = Bench::new();
    let passive = "R1 a 0 50\nR2 b 0 50\nR3 c 0 50\nR4 d 0 50";
    for loss in ["Ro=1 0 1", "Go=1m 0 1m", "Rs=1m 0 1m", "Gd=1p 0 1p"] {
        let deck = format!(
            "lossy W
{PAIR} {loss}
{passive}
Vin src 0 SIN(0 1 1meg) AC 1
Rsrc src sense 50
Vprobe sense a 0
.stb Vprobe lin 1 1meg 1meg
.op
.tran 10p 2n
.ac lin 1 1meg 1meg
.hb 1meg 3
.xf V(c) lin 1 1meg 1meg
.noise V(c) Vin lin 1 1meg 1meg"
        );
        for (analysis, flags) in [
            ("ac", &["--probe", "v(c)"][..]),
            ("hb", &["--probe", "v(c)"]),
            ("xf", &[]),
            ("stb", &[]),
            ("dc", &["--probe", "v(c)"]),
            ("noise", &[]),
        ] {
            success(b.analysis(analysis, "loss.sp", &deck, flags));
        }
        // Include DC loss for the dispersive cases so the rational fit has a
        // passivity margin. The frequency-domain checks above also cover pure Rs/Gd.
        let transient = if loss.starts_with("Rs") || loss.starts_with("Gd") {
            deck.replace(loss, &format!("Ro=20 0 20 Go=4m 0 4m {loss}"))
        } else {
            deck
        };
        let rows = csv(&success(b.analysis(
            "sim",
            "loss.sp",
            &transient,
            &["--probe", "v(c)"],
        )));
        assert!(rows.last().unwrap()[1] > 0.);
    }
    let nonmodal = format!("Nonmodal loss\n{PAIR} Ro=1 0 2\n{passive}\n.tran 10p 2n");
    success(b.analysis("sim", "nonmodal.sp", &nonmodal, &["--probe", "v(c)"]));
    let deck = format!(
        "W switch and transmission line
{PAIR}
{passive}
Ictrl 0 ctrl 1m
Vctrl ctrl 0 0
Iload 0 load 1m
Wgate load 0 Vctrl gate
.model gate CSW(it=0.5m ih=0 ron=10 roff=1meg)
.op"
    );
    close(
        csv(&success(b.analysis(
            "dc",
            "csw.sp",
            &deck,
            &["--probe", "v(load)"],
        )))[0][0],
        0.01,
    );
    for bad in [
        deck.replace("RLGCMODEL=pair", "RLGCMODEL=gate"),
        deck.replace("Vctrl gate", "Vctrl pair"),
        deck.replace("MODELTYPE=RLGC", "MODELTYPE=TABLE"),
        deck.replace("W1 N=2", "W1 N=1"),
        deck.replace("W1 N=2", "P1 N=2"),
    ] {
        assert!(!b
            .analysis("dc", "bad.sp", &bad, &["--probe", "v(load)"])
            .status
            .success());
    }
}

fn cell(text: &str, row: usize, column: &str) -> f64 {
    let mut lines = text.lines();
    let header = lines.next().unwrap();
    let i = header.split(',').position(|name| name == column).unwrap();
    let record = lines.nth(row).unwrap();
    record.split(',').nth(i).unwrap().parse().unwrap()
}

#[test]
fn hb_noise_detects_conversion_above_both_folds() {
    let b = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/1050/mix.sp");
    let run = |extra: &[&str]| {
        let mut args = vec!["--fund", "100meg", "--probe", "v(out)", "--pnoise", "1meg"];
        args.extend(extra);
        b.analysis("hb", "mix.sp", deck, &args)
    };
    for options in [
        &[][..],
        &["--harmonics", "14"],
        &["--top-k", "3"],
        &["--group-by", "instance"],
        &["--flicker"],
        &["--noise-truncation-tol", "1e-9"],
    ] {
        let out = run(options);
        assert_eq!(out.status.code(), Some(5), "{options:?} {out:?}");
        assert!(out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr).contains("HB noise sideband truncation"));
    }
    let out = run(&["--json"]);
    let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
    assert_eq!(doc["summary"]["reason_code"].string(), "NoiseTruncation");
    assert!(doc["runs"].array()[0]["table"]["rows"].array().is_empty());

    // The gain from the resistor voltage is 1 + sin(15 wt), with mean square 3/2.
    let expected = 1.5 * 4. * 1.380649e-23 * 300.15 * 1000.;
    let fine = success(run(&["--harmonics", "31"]));
    for column in ["output_psd", "half_band_psd"] {
        close(cell(&fine, 0, column) / expected, 1.);
    }

    // One third of the conversion energy lies outside K. The explicit
    // diagnostic tolerance applies before any sideband filtering.
    let relaxed = success(run(&["--noise-truncation-tol", "0.34"]));
    close(cell(&relaxed, 0, "output_psd") / expected, 2. / 3.);
    let charge = deck
        .replace("B1 out 0 V=", "Cmix out 0 Q='1n*")
        .replace("\n.tran", "'\nRout out 0 1k\n.tran");
    let out = b.analysis(
        "hb",
        "charge.sp",
        &charge,
        &["--fund", "100meg", "--probe", "v(out)", "--pnoise", "1meg"],
    );
    assert_eq!(out.status.code(), Some(5), "{out:?}");
    assert!(String::from_utf8_lossy(&out.stderr).contains("HB noise sideband truncation"));
}

#[test]
fn hb_noise_figure_checks_the_fifth_conversion_harmonic() {
    let b = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/1050/nf.sp");
    let run = |k| {
        b.analysis(
            "rf",
            "nf.sp",
            deck,
            &[
                "--nf",
                "--engine",
                "hb",
                "--fund",
                "100meg",
                "--harmonics",
                k,
                "--ref-sideband",
                "0",
                "--frequency",
                "1meg",
            ],
        )
    };
    for k in ["3", "4", "9"] {
        let out = run(k);
        assert_eq!(out.status.code(), Some(5), "{k} {out:?}");
        assert!(out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr).contains("HB noise sideband truncation"));
    }
    let resolved = success(run("10"));
    let factor = 1.5_f64 + 2.5 * 300.15 / 290.;
    close(cell(&resolved, 0, "nf_db"), 10. * factor.log10());
}

#[test]
fn trap_integrates_exponential_b_source_with_an_osdi_load() {
    // Exercise the CLI's actual behavioral adapter with the base-current
    // law from trap_integrates_bjt_base_charge_with_an_osdi_load.
    let b = Bench::new();
    native::compile(
        &PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../zams-solve/tests/support/mock_offmos.c"),
        &b.0.join("offmos.osdi"),
        &[],
    );
    let vt = 300.15 * (1.380649e-23 / 1.602176634e-19);
    let peak = 0.9_f64;
    let rise = 0.7e-6;
    let expected = -1e-18 * ((peak / vt).exp_m1() * (0.2e-6 + 2. * rise * vt / peak) - 2. * rise);
    for rtol in [1e-4, 1e-6] {
        let deck = format!(
            "base charge
V1 a 0 PULSE(0 0.9 0.2u 0.7u 0.7u 0.2u 2.4u)
Vdd vdd 0 1.8
Vm vdd x 0
B1 a 0 I='1e-18*(exp(v(a)/{vt})-1)'
N9 x 0 0 0 nz
.model nz offmos
.option reltol={rtol}
.tran 0.1u 2.4u
.meas tran charge integ i(v1) from=0 to=2.4u
.end"
        );
        let run = |threads| {
            let out = b.analysis(
                "sim",
                "base.sp",
                &deck,
                &["--osdi", "offmos.osdi", "--threads", threads, "--json"],
            );
            let text = success(out);
            let charge = json::parse(&text)["runs"].array()[0]["measurements"]["charge"].number();
            assert!((charge / expected - 1.).abs() < rtol, "{text}");
            charge.to_bits()
        };
        assert_eq!(run("1"), run("4"));
    }
}

#[test]
fn issue_2108_dc_tuned_storage_matches_linear_admittance() {
    let b = Bench::new();
    let cap = 1e-12 + 2e-12 / (1. + 1. / 0.7_f64).sqrt();
    for (load, c, inverse_l) in [
        ("C2 o 0 C='2p/sqrt(1+v(t)/0.7)'", cap, 0.),
        ("B2 o 0 I=2p/sqrt(1+v(t)/0.7)*ddt(v(o))", cap, 0.),
        ("L2 o 0 L='1u*v(t)'", 1e-12, 1e6),
        ("L2 o 0 flux='1u*v(t)*x'", 1e-12, 1e6),
    ] {
        let gain = |hz| {
            let omega = std::f64::consts::TAU * hz;
            1. / 1_f64.hypot(1e3 * (omega * c - inverse_l / omega))
        };
        let deck = format!(
            "tunable RC low-pass, DC tuning voltage
V1 in 0 DC 0 SIN(0 0.5 50meg)
Vt t 0 1
R1 in o 1k
C1 o 0 1p
{load}
.tran 0.05n 200n
.end"
        );
        let run = |cmd, extra: &[&str]| {
            let mut args = vec!["--probe", "v(o)"];
            if cmd == "hb" {
                args.extend(["--fund", "50meg", "--harmonics", "5"]);
            } else {
                args.extend(["--period", "20n"]);
            }
            args.extend(extra);
            success(b.analysis(cmd, "tuned.sp", &deck, &args))
        };
        let amplitude = 0.5 * gain(50e6);
        let spectrum = run("hb", &["--report", "summary"]);
        close(cell(&spectrum, 0, "amplitude") / amplitude, 1.);
        let peak = csv(&run("pss", &[]))
            .iter()
            .map(|r| r[1])
            .fold(0., f64::max);
        // Allow for shooting integration error and a peak between mesh samples.
        assert!((peak / amplitude - 1.).abs() < 2e-4, "{load} {peak}");
        for cmd in ["hb", "pss"] {
            let pac = run(
                cmd,
                &[
                    "--pac",
                    "--frequency",
                    "1k",
                    "--source",
                    "V1",
                    "--sideband",
                    "0",
                ],
            );
            let actual = cell(&pac, 0, "real").hypot(cell(&pac, 0, "imag"));
            let noise = run(cmd, &["--pnoise", "--frequency", "1k"]);
            let expected = 4. * 1.380649e-23 * 300.15 * 1e3 * gain(1e3).powi(2);
            assert!((actual / gain(1e3) - 1.).abs() < 1e-6, "{load} {pac}");
            assert!(
                (cell(&noise, 0, "output_psd") / expected - 1.).abs() < 1e-6,
                "{load} {noise}"
            );

            // The tuning source is fixed on the orbit but its PAC column
            // mixes with the positive-frequency half of the 50 MHz drive.
            let tuning = run(
                cmd,
                &[
                    "--pac",
                    "--frequency",
                    "1k",
                    "--source",
                    "Vt",
                    "--sideband",
                    "1",
                ],
            );
            let actual = cell(&tuning, 0, "real").hypot(cell(&tuning, 0, "imag"));
            let tau = std::f64::consts::TAU;
            let sideband = 50e6 + 1e3;
            let slope = if inverse_l == 0. {
                tau * 50e6 * (c - 1e-12) / (2. * (0.7 + 1.))
            } else {
                // d(LI)/dt differentiates the whole product, L*dI/dt
                // differentiates only the current.
                let hz = if load.contains("flux") {
                    50e6
                } else {
                    sideband
                };
                inverse_l / (tau * hz)
            };
            let expected = amplitude / 2. * slope * 1e3 * gain(sideband);
            assert!(
                (actual / expected - 1.).abs() < 1e-4,
                "{load} {expected} {tuning}"
            );
        }
    }
}

#[test]
fn shooting_rf_resolves_ammeter_and_fixed_load_controls() {
    let b = Bench::new();
    let write_deck = |body: &str| {
        let deck = format!(
            "two-port
V1 p1 0 DC 0 AC 1 portnum 1 z0 50
V2 p2 0 DC 0 AC 0 portnum 2 z0 50
{body}
.end\n"
        );
        fs::write(b.0.join("rf.sp"), deck).unwrap();
    };
    let base = [
        "rf",
        "--netlist",
        "rf.sp",
        "--f1",
        "1g",
        "--rs",
        "50",
        "--rl",
        "50",
    ];
    let run = |body: &str, mode: &[&str]| {
        write_deck(body);
        let report = super::deterministic_cli(&b.0, &[&base[..], mode].concat(), 0);
        String::from_utf8(report).unwrap()
    };
    let lna = "Vdd vdd 0 1.8
Vb vb 0 0.8
Rb vb g 5k
C1 p1 g 100p
M1 d g s 0 nm w=100u l=0.5u
Rs s 0 5
RL vdd d 100
C2 d p2 100p
Vx d x 0
Cd x 0 0.2p
.model nm nmos level=1 vto=0.5 kp=200u lambda=0.05 cbd=20f cbs=20f";
    // The series ammeter imposes the same small-signal voltage on d and x.
    let controlled = lna.replace("RL vdd d 100", "Vt t 0 1\nRL vdd d R='100/v(t)'");
    // Keep 0.2 pF total while placing the shared node last, with and
    // without its own charge row.
    let shared = lna.replace(
        "Vx d x 0\nCd x 0 0.2p",
        "Cx x 0 0.1p\nVs1 d t 0\nVs2 x t 0\nCt t 0 0.1p",
    );
    let series = lna.replace("Vx d x 0", "Vs1 d t 0\nVs2 x t 0");
    assert_ne!(shared, lna);
    assert_ne!(series, lna);
    for stage in [lna, &controlled, &shared, &series] {
        let report = run(stage, &["--p1db", "--ip3", "1.1g"]);
        assert!(
            (cell(&report, 0, "input_p1db_dbm") - 4.650).abs() < 0.002,
            "{report}"
        );
        assert!(
            (cell(&report, 0, "iip3_dbm") - 9.919).abs() < 0.002,
            "{report}"
        );
    }

    let clip = "Vt t 0 1
C1 p1 0 1p
R1 p1 p2 10
D1 p1 0 dm
.model dm d is=1e-14";
    for load in ["Rb p1 0 R='1k/v(t)'", "B1 p1 0 I='1m*v(p1)*v(t)'"] {
        let report = run(&format!("{clip}\n{load}"), &["--p1db"]);
        assert!(
            (cell(&report, 0, "input_p1db_dbm") - 10.041).abs() < 0.002,
            "{load} {report}"
        );
    }

    // Start near zero to stay on the unstable small-signal orbit. The
    // negative shunt exceeds both port terminations by about 13 mS.
    write_deck(&format!("{clip}\nB1 p1 0 I='-50m*v(p1)*v(t)'"));
    for workers in ["1", "4"] {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&b.0)
            .env("RAYON_NUM_THREADS", workers)
            .args(base)
            .args(["--p1db", "--start-dbm", "-120", "--threads", workers])
            .output()
            .unwrap();
        assert_eq!(out.status.code(), Some(4), "{out:?}");
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("unstable orbit in forced shooting"),
            "{out:?}"
        );
        assert!(out.stdout.is_empty());
    }
}

#[test]
fn issue_2108_driven_capacitance_converts_to_the_upper_sideband() {
    let b = Bench::new();
    let deck = "modulated capacitance
V1 in 0 DC 0 SIN(0 0.5 50meg)
Vt t 0 DC 1 SIN(1 0.1 50meg)
R1 in o 1k
C1 o 0 1p
C2 o 0 C='1p*v(t)'
.tran 0.05n 200n
.end";
    let run = |cmd, grid: &[&str]| {
        let args = [
            "--probe",
            "v(o)",
            "--pac",
            "--frequency",
            "10meg",
            "--source",
            "V1",
            "--sideband",
            "1",
        ];
        let result = success(b.analysis(cmd, "pump.sp", deck, &[grid, &args].concat()));
        cell(&result, 0, "real").hypot(cell(&result, 0, "imag"))
    };
    let hb = run("hb", &["--fund", "50meg", "--harmonics", "5"]);
    let pss = run("pss", &["--period", "20n"]);
    // Freezing Vt at its DC value would remove this 60 MHz component.
    assert!(hb > 0.002 && (pss / hb - 1.).abs() < 1e-4, "{pss} {hb}");
}

#[test]
fn driven_affine_loads_preserve_rc_poles_and_conversion() {
    let b = Bench::new();
    let rc = include_str!("../../../../tests/fixtures/issues/1053/rc.sp");
    let tau = std::f64::consts::TAU;
    for (load, g, cap, noise_g) in [
        ("B1 o 0 I=v(o)/1k", 0.006, 10e-12, 0.005),
        ("B1 o 0 I=v(o)*1m", 0.006, 10e-12, 0.005),
        ("B1 o 0 I=v(o)", 1.005, 10e-12, 0.005),
        ("B1 o 0 I=1m*(v(o)-0.1)", 0.006, 10e-12, 0.005),
        (".param g=1.04\nB1 o 0 I=1m*g*v(o)", 0.00604, 10e-12, 0.005),
        ("C2 o 0 Q='10p*v(o)'", 0.005, 20e-12, 0.005),
        (
            "Vt t 0 0.3\nB1 o 0 I=1m*(1+v(t))*v(o)",
            0.0063,
            10e-12,
            0.005,
        ),
        (
            "Vt t 0 0.3\nRb o 0 R='1k*(1+v(t))'",
            0.005 + 1. / 1300.,
            10e-12,
            0.005 + 1. / 1300.,
        ),
        (
            "Vt t 0 0.3\nC2 o 0 Q='10p*(1+0.1*v(t))*v(o)'",
            0.005,
            20.3e-12,
            0.005,
        ),
    ] {
        let deck = rc.replace("B1 o 0 I=v(o)/1k", load);
        let run = |cmd, extra: &[&str]| {
            let mut args = vec!["--probe", "v(o)", "--threads", "1"];
            args.extend(if cmd == "hb" {
                ["--fund", "50meg"]
            } else {
                ["--period", "20n"]
            });
            args.extend(extra);
            success(b.analysis(cmd, "rc.sp", &deck, &args))
        };
        let amplitude = 0.004 / f64::hypot(g, tau * 50e6 * cap);
        let spectrum = run("hb", &["--report", "summary"]);
        close(cell(&spectrum, 0, "amplitude") / amplitude, 1.);
        let waveform = csv(&run("pss", &[]));
        let max = waveform
            .iter()
            .map(|r| r[1])
            .fold(f64::NEG_INFINITY, f64::max);
        let min = waveform.iter().map(|r| r[1]).fold(f64::INFINITY, f64::min);
        // The shooting mesh samples the peak within half of a 50 ps step.
        assert!(((max - min) / (2. * amplitude) - 1.).abs() < 1e-4, "{load}");
        let gain = 1. / g.hypot(tau * 1e6 * cap);
        for cmd in ["hb", "pss"] {
            let pac = run(
                cmd,
                &[
                    "--pac",
                    "--source",
                    "I1",
                    "--frequency",
                    "1meg",
                    "--sideband",
                    "0",
                ],
            );
            let actual = cell(&pac, 0, "real").hypot(cell(&pac, 0, "imag"));
            assert!((actual / gain - 1.).abs() < 1e-6, "{load} {pac}");
            let noise = run(cmd, &["--pnoise", "--frequency", "1meg"]);
            let expected = 4. * 1.380649e-23 * 300.15 * noise_g * gain.powi(2);
            assert!(
                (cell(&noise, 0, "output_psd") / expected - 1.).abs() < 1e-6,
                "{load} {noise}"
            );
        }
    }
    let growing = rc.replace("v(o)/1k", "-v(o)/100");
    for (cmd, grid) in [("hb", ["--fund", "50meg"]), ("pss", ["--period", "20n"])] {
        let out = b.analysis(
            cmd,
            "growing.sp",
            &growing,
            &["--probe", "v(o)", grid[0], grid[1]],
        );
        assert_eq!(out.status.code(), Some(4), "{out:?}");
        assert!(String::from_utf8_lossy(&out.stderr).contains("unstable orbit"));
    }
}

#[test]
fn driven_load_analysis_preserves_live_controls_and_conditional_feedback() {
    let b = Bench::new();
    let rc = include_str!("../../../../tests/fixtures/issues/1053/rc.sp");
    let run = |cmd, load, extra: &[&str]| {
        let deck = rc.replace("B1 o 0 I=v(o)/1k", load);
        let mut args = vec!["--probe", "v(o)"];
        args.extend(if cmd == "hb" {
            ["--fund", "50meg"]
        } else {
            ["--period", "20n"]
        });
        args.extend(extra);
        b.analysis(cmd, "rc.sp", &deck, &args)
    };
    // The control is DC on the orbit but its PAC derivative is 2*0.3 mS.
    let args = ["--pac", "--frequency", "1meg", "--sideband", "0"];
    let expected = 0.0006 / 0.005_f64.hypot(std::f64::consts::TAU * 1e6 * 10e-12);
    for cmd in ["hb", "pss"] {
        let explicit = success(run(
            cmd,
            "Vt t 0 DC 0.3\nB1 o 0 I=1m*v(t)*v(t)",
            &[&args[..], &["--source", "Vt"]].concat(),
        ));
        let implicit = success(run(cmd, "Vt t 0 DC 0.3 AC 1\nB1 o 0 I=1m*v(t)*v(t)", &args));
        let actual = cell(&explicit, 0, "real").hypot(cell(&explicit, 0, "imag"));
        close(actual / expected, 1.);
        assert_eq!(implicit, explicit);
    }

    // The orbit never crosses 0.8 V. Equal samples cannot certify a
    // constant derivative across an inactive conditional arm.
    let out = run("hb", "B1 o 0 I=if(v(o)>0.8,v(o)/500,v(o)/1k)", &[]);
    assert_eq!(out.status.code(), Some(5), "{out:?}");
    assert!(String::from_utf8_lossy(&out.stderr).contains("StabilityUndecidable"));
}

#[test]
fn hb_typed_current_window_is_checked_between_collocation_points() {
    let b = Bench::new();
    fs::write(
        b.0.join("m.va"),
        "module m(inout electrical i,o);
  analog I(o) <+ -(exp(-((V(i)-0.3333)/2e-4)*((V(i)-0.3333)/2e-4)) + 1m*V(i));
endmodule",
    )
    .unwrap();
    let out = b.analysis(
        "hb",
        "typed.sp",
        "typed window
Vs i 0 SIN(0 1 1meg)
Ro o 0 1k
.end",
        &[
            "--typed-vams",
            "m.va",
            "--fund",
            "1meg",
            "--harmonics",
            "7",
            "--probe",
            "v(o)",
        ],
    );
    assert_eq!(out.status.code(), Some(4), "{out:?}");
    assert!(out.stdout.is_empty());
    assert!(String::from_utf8_lossy(&out.stderr).contains("harmonic truncation at K=7"));
}

#[test]
fn hb_meyer_geometry_matches_small_signal_and_large_signal_differences() {
    let b = Bench::new();
    let deck = "common source
VD vdd 0 5
V1 in 0 DC 1.3 AC 1 SIN(1.3 1m 1g)
RG in g 1k
RD vdd out 5k
M1 out g 0 0 nm w=20u l=2u
.model nm nmos(level=1 vto=0.7 kp=100u cgso=3e-10 cgdo=3e-10 tox=20n)
.end";
    let sens = |d, k| {
        success(b.analysis(
            "hb",
            "mos.sp",
            d,
            &[
                "--fund",
                "1g",
                "--harmonics",
                k,
                "--sens",
                "v(out)",
                "--sens-harmonics",
                "1",
            ],
        ))
    };
    let ac = success(b.analysis(
        "sens",
        "mos.sp",
        deck,
        &["--probe", "v(out)", "--start", "1g"],
    ));
    let hb = sens(deck, "5");
    let large = deck.replace(" 1m 1g", " 0.2 1g");
    let driven = sens(&large, "20");
    let value = |d: &str| {
        let out = success(b.analysis(
            "hb",
            "mos.sp",
            d,
            &["--fund", "1g", "--harmonics", "20", "--probe", "v(out)"],
        ));
        let magnitude = cell(&out, 1, "amplitude") * 0.5;
        let (s, c) = cell(&out, 1, "phase_deg").to_radians().sin_cos();
        [c * magnitude, s * magnitude]
    };
    for (axis, nominal, field) in [("w", 20e-6, "w=20u"), ("l", 2e-6, "l=2u")] {
        let deriv = |csv: &str| {
            let i = csv
                .lines()
                .skip(1)
                .position(|line| line.contains(&format!("\"m1.{axis}\"")))
                .unwrap();
            [
                cell(csv, i, "derivative_real"),
                cell(csv, i, "derivative_imag"),
            ]
        };
        let [re, im] = deriv(&ac);
        let step = nominal * 1e-3;
        let shifted = |v| value(&large.replace(field, &format!("{axis}={v}")));
        let plus = shifted(nominal + step);
        let minus = shifted(nominal - step);
        for i in 0..2 {
            // The input sine has normalized coefficient -j*0.5 mV.
            let small = [im, -re][i] * 5e-4;
            assert!((deriv(&hb)[i] / small - 1.).abs() < 2e-6);
            let fd = (plus[i] - minus[i]) / (2. * step);
            assert!((deriv(&driven)[i] / fd - 1.).abs() < 3e-6);
        }
    }
}

#[test]
fn event_multipliers_preserve_small_charge_coordinates() {
    let b = Bench::new();
    // Independent algebraic nodes put the same one-state circuit above
    // the full-spectrum cutoff, exercising both Krylov directions.
    let padding: String = (0..257).map(|i| format!("Rpad{i} x{i} 0 1k\n")).collect();
    for (g, c, expected) in [
        ("", "1n", (-1_f64).exp()),
        ("G1 0 out out 0 1.3m", "3.96n", (0.3_f64 / 3.96).exp()),
    ] {
        let deck = format!(
            "event RC
V1 in 0 SIN(0 1 1meg)
R1 in out 1k
{g}
B1 out 0 I=ddt({c}*v(out))
.tran 5n 1u
.end"
        );
        for circuit in [&deck, &deck.replace(".end", &format!("{padding}.end"))] {
            let out = b.analysis(
                "pss",
                "rc.sp",
                circuit,
                &["--poincare", "--probe", "v(out)", "--period", "1u"],
            );
            assert_eq!(out.status.code(), Some(i32::from(expected > 1.)), "{out:?}");
            let msg = String::from_utf8_lossy(&out.stderr);
            let value = msg
                .split_once("lambda=")
                .unwrap()
                .1
                .split_once('i')
                .unwrap()
                .0;
            let (re, im) = value.split_at(
                value[..value.rfind('e').unwrap()]
                    .rfind(['+', '-'])
                    .unwrap(),
            );
            let error = (re.parse::<f64>().unwrap() - expected).hypot(im.parse::<f64>().unwrap());
            assert!(error < 1e-6, "{msg}");
        }
    }
    let deck = "switched RC
Vin a 0 5 AC 1
Vc c 0 PULSE(0 1 0.1u 1n 1n 0.4u 1u)
S1 a x c 0 sw
.model sw SW(vt=0.5 ron=1 roff=1meg)
Rx x 0 100
R1 x out 1k
R2 out 0 2k
R3 n2 0 5k
B1 out n2 I=ddt(100p*v(out,n2))
.tran 5n 1u
.end";
    let pac = |d: &str| {
        success(b.analysis(
            "pac",
            "sw.sp",
            d,
            &[
                "--source",
                "Vin",
                "--frequency",
                "100k",
                "--probe",
                "v(out)",
                "--period",
                "1u",
            ],
        ))
    };
    let reference = pac(&deck.replace("B1 out n2 I=ddt(100p*v(out,n2))", "C1 out n2 100p"));
    let actual = pac(deck);
    for column in ["real", "imag", "strobe_real", "strobe_imag"] {
        close(cell(&actual, 0, column), cell(&reference, 0, column));
    }
}

#[test]
fn envelope_zero_gain_preserves_the_termination_and_charge_decay() {
    let b = Bench::new();
    let deck = "terminated amplifier
V1 in 0 SIN(0 1 1meg)
Ri in 0 50
B1 0 out I=0.02*v(in)-0.006*v(in)^3
Ro out 0 100
Co out 0 1p
.end";
    let run = |extra: &[&str]| {
        let mut args = vec![
            "--engine",
            "envlp",
            "--fund",
            "1meg",
            "--harmonics",
            "5",
            "--dtau",
            "4u",
            "--probe",
            "v(out)",
        ];
        args.extend(extra);
        success(b.analysis("rf", "env.sp", deck, &args))
    };
    let iq = run(&["--iq", "1,0;0,0;1,0"]);
    // The off symbol still has the BDF2 history of the previous charge.
    assert!((cell(&iq, 1, "amplitude") - 1.55).abs() < 1e-6);
    assert!((cell(&iq, 7, "amplitude") - 1.55 * 1.5 * 1e-10 / 4e-6).abs() < 3e-9);
    assert!((cell(&iq, 13, "amplitude") - 1.55).abs() < 1e-4);
    run(&["--points", "40", "--am", "1,62500"]);
    run(&["--points", "40", "--pulse", "20u,4u,4u,40u,80u"]);
    run(&[
        "--adaptive",
        "--stop",
        "160u",
        "--pulse",
        "20u,4u,4u,40u,80u",
    ]);
}

#[test]
fn envelope_biased_stage_keeps_its_dc_charge_during_turn_off() {
    let b = Bench::new();
    let deck = "common-emitter stage
V1 in 0 SIN(0 5m 1meg)
Vcc c 0 3
Vb b0 0 0.68
Rb b0 b 1k
Cb in b 10n
Q1 x b 0 qn
Rc c x 1k
Cc x out 1n
Rl out 0 2k
.model qn npn(is=1e-16 bf=100 cje=1p cjc=.5p tf=.1n)
.end";
    for off in ["0", "1e-4"] {
        let out = success(b.analysis(
            "rf",
            "biased.sp",
            deck,
            &[
                "--engine",
                "envlp",
                "--fund",
                "1meg",
                "--harmonics",
                "9",
                "--dtau",
                "4u",
                "--probe",
                "v(out)",
                "--report",
                "am",
                "--iq",
                &format!("1,0;{off},0;{off},0;{off},0;1,0"),
            ],
        ));
        let last = out.lines().count() - 2;
        assert_eq!(cell(&out, last, "time_s"), 16e-6);
        assert!((cell(&out, last, "output") / cell(&out, 0, "output") - 1.).abs() < 0.01);
    }
}

#[test]
fn autonomous_phase_noise_tracks_baseband_filter_and_damper() {
    let b = Bench::new();
    let rc = include_str!("../../../../tests/fixtures/issues/883/vco.sp");
    let choke = include_str!("../../../../tests/fixtures/issues/883/choke.sp");
    let run = |cmd, deck, extra: &[&str]| {
        let mut args = vec!["--autonomous", "--probe", "v(a)"];
        if cmd == "hb" {
            args.extend(["--fund-band", "3meg,8meg", "--harmonics", "15"]);
        } else {
            args.extend(["--pnoise", "--frequency", "10k"]);
        }
        args.extend(extra);
        success(b.analysis(cmd, "vco.sp", deck, &args))
    };
    let sweep = run("hb", rc, &["--pnoise", "10,100,1k,10k,100k"]);
    // Kvco² 4 kT R / (2 f² (1 + (2 pi f R C)²)) plus the tank.
    // The simple estimate omits the varactor loading the tuning line.
    for (i, db) in [-71.07, -92.5, -126.4, -154.3, -174.5]
        .into_iter()
        .enumerate()
    {
        assert!((cell(&sweep, i, "l_dbc_per_hz") - db).abs() < 0.35);
    }
    assert!((cell(&sweep, 0, "integrated_rms_jitter_s") / 3.73e-11 - 1.).abs() < 0.005);
    let shooting = run("pss", rc, &[]);
    for table in [&sweep, &shooting] {
        assert!((cell(table, 0, "sigma_dT_s") / 1.67e-14 - 1.).abs() < 0.02);
    }
    // The slow tuning voltage has variance kT/C, and dT/dV = -Kvco/f0².
    let rx = shooting
        .lines()
        .skip(1)
        .position(|r| r.contains("\"rx\""))
        .unwrap();
    let dt = 97.08e3 / cell(&shooting, 0, "f0_hz").powi(2);
    let variance = dt.powi(2) * 1.380649e-23 * 300.15 / 10e-9;
    assert!((cell(&shooting, rx, "period_variance_s2") / variance - 1.).abs() < 0.05);
    // Compare each baseband contributor with an independent modulation
    // solve using a parallel current or a series voltage test source.
    for (deck, source, name, scale) in [(rc, "In", "rx", 1e-5), (choke, "Vn", "rz", 1e4)] {
        let pxf = run("hb", deck, &["--pxf", "10k", "--source", source]);
        let expected = 4. * 1.380649e-23 * 300.15 * scale * cell(&pxf, 0, "pm_mag").powi(2);
        let ranked = run("hb", deck, &["--pnoise", "10k", "--top-k", "4"]);
        let i = ranked
            .lines()
            .skip(1)
            .position(|line| line.contains(&format!("\"{name}\",\"white\",0,")))
            .unwrap();
        assert!((cell(&ranked, i, "phase_psd_part") / expected - 1.).abs() < 0.001);
        let db = cell(&ranked, 0, "l_dbc_per_hz");
        assert!(2. * 10_f64.powf(db / 10.) > expected);
        for table in [
            run("hb", deck, &["--pnoise", "10k", "--flicker"]),
            run("pss", deck, &["--flicker"]),
            run("pss", deck, &["--top-k", "0"]),
        ] {
            assert!((cell(&table, 0, "l_dbc_per_hz") - db).abs() < 0.03);
        }
    }
}

#[test]
fn autonomous_phase_noise_filters_flicker_on_both_orbits() {
    let b = Bench::new();
    let deck = include_str!("../../../../tests/fixtures/issues/883/vco.sp")
        .replace("cjo=600p", "cjo=600p kf=1e-10 af=1");
    for cmd in ["hb", "pss"] {
        let run = |threads| {
            let mut args = vec![
                "--autonomous",
                "--probe",
                "v(a)",
                "--flicker",
                "--threads",
                threads,
            ];
            if cmd == "hb" {
                args.extend([
                    "--fund-band",
                    "3meg,8meg",
                    "--harmonics",
                    "15",
                    "--pnoise",
                    "10,1k",
                ]);
            } else {
                args.extend(["--pnoise", "--frequency", "10,1k"]);
            }
            success(b.analysis(cmd, "varactor.sp", &deck, &args))
        };
        let spectrum = run("1");
        assert_eq!(spectrum, run("4"));
        // The 1/f³ phase spectrum also rolls off at the tuning pole.
        let ratio =
            cell(&spectrum, 1, "flicker_phase_psd") / cell(&spectrum, 0, "flicker_phase_psd");
        let expected = 1e-6 * (155_f64.powi(2) + 10_f64.powi(2)) / (155_f64.powi(2) + 1e6);
        assert!((ratio / expected - 1.).abs() < 0.05);
    }
}

#[test]
fn autonomous_phase_noise_warns_beyond_tuning_line_decay() {
    let b = Bench::new();
    let rc = include_str!("../../../../tests/fixtures/issues/883/vco.sp");
    let choke = include_str!("../../../../tests/fixtures/issues/883/choke.sp");
    let check = |cmd, deck, grid, extra: &[&str], warn| {
        let mut args = vec!["--autonomous", "--probe", "v(a)", "--threads", "1"];
        if cmd == "hb" {
            args.extend([
                "--fund-band",
                "3meg,8meg",
                "--harmonics",
                "15",
                "--pnoise",
                grid,
            ]);
        } else {
            args.extend(["--pnoise", "--frequency", grid]);
        }
        args.extend(extra);
        let out = b.analysis(cmd, "vco.sp", deck, &args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{err}");
        assert_eq!(
            err.contains("slowest transverse Floquet decay rate"),
            warn,
            "{cmd} {err}"
        );
        if warn {
            assert!(err.contains("zero-offset") && err.contains("jitter") && err.contains("--pxf"));
        }
        if extra.contains(&"--json") {
            let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
            assert!(doc["diagnostics"].array().iter().any(|d| {
                d["code"].string() == "PHASE_NOISE_BAND" && d["severity"].string() == "warning"
            }));
        }
    };
    for engine in ["hb", "pss"] {
        // The tuning line pole is near 159 Hz. Test unsorted offsets and
        // both possible directions of bias-noise error.
        check(engine, rc, "10,150", &[], false);
        check(engine, rc, "160", &[], true);
        check(engine, rc, "10k,10", &["--json"], true);
        check(engine, choke, "10k", &["--flicker"], true);
    }
    check("hb", rc, "10", &["--jitter-band", "10,10k"], true);
}

#[test]
fn data_rows_stay_with_the_analysis_that_requests_them() {
    let bench = Bench::new();
    let deck = include_str!("../fixtures/issues/1051/divider.sp");
    let run = |cmd, deck: &str, args: &[&str]| {
        let text = success(bench.analysis(cmd, "table.sp", deck, args));
        assert!(!text.contains("cases,"), "{text}");
        text
    };
    // The DC table still selects 3k. All other analyses see the nominal 1k.
    let dc = success(bench.analysis("dc", "table.sp", deck, &["--probe", "v(out)"]));
    close(cell(&dc, 0, "v(out)"), 0.25);
    let tran = deck
        .replace(".dc data=cases\n", "")
        .replace("10n 2u", "10n 2u sweep data=cases");
    for input in [
        deck,
        &tran,
        &deck.replace(".dc data=", ".ac lin 1 1k 1k sweep data="),
    ] {
        let hb = run("hb", input, &["--probe", "v(out)", "--report", "summary"]);
        close(cell(&hb, 0, "dc"), 0.5);
        close(
            cell(&hb, 0, "amplitude"),
            0.05 / (1. + (std::f64::consts::PI * 1e-3).powi(2)).sqrt(),
        );
    }
    let temperature = deck
        .replace(".param rr=1k", ".temp 27")
        .replace("{rr}", "1k tc1=0.01")
        .replace("cases rr\n3k", "cases temp\n127");
    let noise = run("hb", &temperature, &["--probe", "v(out)", "--pnoise", "1k"]);
    let thermal = 4. * 1.380649e-23 * 300.15 * 500.;
    assert!((cell(&noise, 0, "output_psd") / thermal - 1.).abs() < 1e-9);
    let mc = run(
        "mc",
        deck,
        &[
            "--analysis",
            "hb",
            "--runs",
            "2",
            "--probe",
            "v(out)",
            "--harmonic",
            "0",
        ],
    );
    close(cell(&mc, 1, "h0_real"), 0.5);
    let spread = run(
        "hbmatch",
        &deck.replace("{rr}", "{rr+agauss(0,10,1)}"),
        &["--probe", "v(out)", "--harmonic", "0"],
    );
    close(cell(&spread, 0, "sigma_re"), 0.0025);
    let pz = run("pz", deck, &["--probe", "v(out)", "--source", "V1"]);
    close(cell(&pz, 0, "real_rad_s") / -2e9, 1.);
    let tf = run("tf", &tran.replace(".hb", ".tf v(out) V1\n.hb"), &[]);
    close(cell(&tf, 0, "gain"), 0.5);
}

#[test]
fn rf_gain_ignores_a_dc_only_table() {
    let bench = Bench::new();
    let deck = include_str!("../sp/cubic.sp")
        .replace("4*v(in)", "gain*v(in)")
        .replace(
            ".end",
            ".param gain=4\n.data cases gain\n8\n.enddata\n.dc data=cases\n.end",
        );
    let text = success(bench.analysis(
        "rf",
        "amp.sp",
        &deck,
        &[
            "--p1db",
            "--engine",
            "hb",
            "--f1",
            "1meg",
            "--rs",
            "40",
            "--rl",
            "80",
            "--start-dbm",
            "-12",
            "--stop-dbm",
            "2",
            "--threads",
            "1",
        ],
    ));
    assert!(!text.contains("cases,"), "{text}");
    close(cell(&text, 0, "gain_db"), 10. * 2_f64.log10());
}

#[test]
fn hb_readouts_match_rc_xf_noise_and_integrated_kt_over_c() {
    let bench = Bench::new();
    let deck="thermal RC\nVin in 0 SIN(0 0.01 1meg)\nR1 in out 1k\nC1 out 0 1n\n.hb 1meg 1\n.noise v(out) Vin lin 1 37123 37123\n.xf v(out) lin 1 37123 37123";
    let run = |cmd, args: &[&str]| success(bench.analysis(cmd, "rc.sp", deck, args));
    let x = run("xf", &[]);
    let h = run(
        "hb",
        &["--pxf", "37123", "--probe", "v(out)", "--sideband", "0"],
    );
    for key in ["real", "imag"] {
        close(cell(&h, 0, key), cell(&x, 0, key))
    }
    let n = run("noise", &[]);
    let h = run(
        "hb",
        &[
            "--pnoise", "37123", "--probe", "v(out)", "--source", "vin", "--top-k", "2",
        ],
    );
    for key in ["output_psd", "input_psd"] {
        close(cell(&h, 0, key) / cell(&n, 0, key), 1.)
    }
    close(
        cell(&h, 0, "contributor_psd") / cell(&h, 0, "output_psd"),
        1.,
    );
    assert!(h.contains("\"r1\",0,") && h.contains("\"V^2/Hz\""));
    let i = run("hb", &["--pnoise", "37123", "--probe", "i(vin)"]);
    assert!(i.contains("\"A^2/Hz\""));
    let omega_c = std::f64::consts::TAU * 37123. * 1e-9;
    close(
        cell(&i, 0, "output_psd") / (omega_c.powi(2) * cell(&n, 0, "output_psd")),
        1.,
    );
    let h = run(
        "hb",
        &[
            "--pnoise", "--probe", "v(out)", "--start", "1", "--stop", "1e10", "--points", "321",
        ],
    );
    let rows: Vec<_> = h
        .lines()
        .skip(1)
        .map(|l| {
            let mut c = l.split(',');
            [c.next().unwrap(), c.next().unwrap()].map(|v| v.parse::<f64>().unwrap())
        })
        .collect();
    let variance = rows
        .windows(2)
        .map(|p| 0.5 * (p[1][1] + p[0][1]) * (p[1][0] - p[0][0]))
        .sum::<f64>();
    let relative = variance / (1.380649e-23 * 300.15 / 1e-9) - 1.;
    eprintln!("RC kT/C relative error {relative:.6}");
    assert!(relative.abs() <= 0.005);
}

#[test]
fn hb_noise_ranking_filters_signed_fft_bins_beyond_the_transfer_order() {
    let b = Bench::new();
    let deck = "modulated resistor
Vlo lo 0 SIN(0 1 1meg)
R1 out 0 r='1k*(1+0.1*v(lo)^2)'
C1 out 0 100n
.hb 1meg 1";
    let run = |extra: &[&str]| {
        let mut args = vec!["--pnoise", "100k", "--probe", "v(out)", "--top-k", "3"];
        args.extend(extra);
        b.analysis("hb", "mod.sp", deck, &args)
    };
    let all = success(run(&[]));
    let total = cell(&all, 0, "output_psd");
    assert_eq!(all.lines().count(), 4);
    for h in ["2", "-2"] {
        let signed: f64 = h.parse().unwrap();
        let i = (0..3)
            .find(|&i| cell(&all, i, "sideband") == signed)
            .unwrap();
        let power = cell(&all, i, "contributor_psd");
        assert!(power > 0.);
        let selected = success(run(&["--sideband", h]));
        assert_eq!(selected.lines().count(), 2);
        assert!(selected.contains(&format!(",1,\"r1\",{h},")));
        assert_eq!(cell(&selected, 0, "contributor_psd"), power);
        assert_eq!(cell(&selected, 0, "output_psd"), total);
        close(cell(&selected, 0, "others_psd") / (total - power), 1.);

        let invalid = run(&["--source", "vlo", "--sideband", h]);
        assert!(!invalid.status.success());
        assert!(String::from_utf8_lossy(&invalid.stderr).contains("reference sideband must be in"));
    }
    let empty = success(run(&["--sideband", "32"]));
    assert_eq!(empty.lines().count(), 2);
    assert!(empty.contains(",,,,,"));
    assert_eq!(cell(&empty, 0, "output_psd"), total);
    close(cell(&empty, 0, "others_psd") / total, 1.);
}

#[test]
fn hb_readouts_spectre_and_ideal_mixer_reference_sidebands() {
    let bench = Bench::new();
    let scs="simulator lang=spectre\nsource (in 0) vsource type=sine ampl=0.2 freq=1M\nr (in out) resistor r=1k\nc (out 0) capacitor c=1n\ntone hb fund=1M harms=2";
    let run = |analysis: &str, flags: &[&str]| {
        success(bench.analysis("hb", "rc.scs", &format!("{scs}\n{analysis}"), flags))
    };
    let x = run("xf1 (out 0) hbxf values=[37123] maxsideband=0", &[]);
    let n = run(
        "n1 (out 0) hbnoise freq=37123 iprobe=source refsideband=0",
        &[],
    );
    assert!(x.contains("\"source\",\"V/V\""));
    let invalid = bench.analysis(
        "hb",
        "invalid.scs",
        &format!("{scs}\nn1 (out 0) hbnoise freq=37123 iprobe=source"),
        &["--sideband", "-3"],
    );
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("reference sideband must be in"));
    close(
        cell(&n, 0, "output_psd") / cell(&n, 0, "input_psd"),
        cell(&x, 0, "magnitude").powi(2),
    );
    let deck="ideal multiplier\nP1 in 0 port=1\nP2 out 0 port=2\nVlo lo 0 SIN(0 1 1meg)\nBmix out 0 V=v(in)*v(lo)\n.hb 1meg 2";
    let rf = |args: &[&str]| {
        let mut f = vec!["--engine", "hb", "--nf", "--frequency", "100k"];
        f.extend(args);
        bench.analysis("rf", "mixer.sp", deck, &f)
    };
    let invalid = rf(&[]);
    assert!(
        !invalid.status.success()
            && String::from_utf8_lossy(&invalid.stderr).contains("reference sideband")
    );
    let invalid = rf(&["--sideband", "3"]);
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("reference sideband must be in"));
    for tone in ["1.2g", "banana"] {
        let invalid = rf(&["--ref-sideband", "1", "--fund2", tone]);
        assert_eq!(invalid.status.code(), Some(3));
        assert!(invalid.stdout.is_empty());
        assert!(String::from_utf8_lossy(&invalid.stderr)
            .contains("--fund2 requires --engine qphb --p1db"));
    }
    let one = success(rf(&["--sideband", "-1", "--threads", "1"]));
    assert_eq!(one, success(rf(&["--sideband", "-1", "--threads", "20"])));
    assert_eq!(one, success(rf(&["--sideband", "-1", "--ngspice-compat"])));
    assert!(one.contains("\"ssb\",290") && one.contains("\"dsb\",290"));
    close(cell(&one, 0, "nf_db"), 10. * 2f64.log10());
    close(cell(&one, 1, "nf_db"), 0.);
}

#[test]
fn hb_readouts_psp103_s2p_vs_ngspice47_and_shooting() {
    let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
    if zams_cli::env_compat::OSDI_DIR.get().is_none() && !bundle.exists() {
        return;
    }
    let bench = Bench::new();
    let script = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/sp/hb_mixer.py");
    let output = Command::new(PYTHON)
        .current_dir(&bench.0)
        .arg(script)
        .arg(env!("CARGO_BIN_EXE_zams"))
        .arg(zams_api::clean_canonicalize(&bundle).unwrap())
        .output()
        .unwrap();
    eprint!("{}", success(output));
}

#[test]
fn hb_noise_truncation_rejects_underresolved_wideband_sampler_and_nf() {
    let b = Bench::new();
    // A lossless variable-ratio transformer switches the thermal resistor
    // onto a hold capacitance. Its bandwidth greatly exceeds the pump.
    let deck = "wideband sampler
Vgate gate 0 SIN(0.5 0.5 1 0 0 -90)
Bsense r 0 V=v(gate)*v(out)
Bload out 0 I=-v(gate)*i(bsense)
Rheat r 0 1k
Chold out 0 1u
P1 in 0 port=1
P2 out 0 port=2 z0=1meg
Rsig in out 50k
.hb 1 1";
    for (command, args) in [
        ("hb", &["--pnoise", "0.123", "--probe", "v(out)"][..]),
        (
            "rf",
            &[
                "--nf",
                "--engine",
                "hb",
                "--sideband",
                "0",
                "--frequency",
                "0.123",
            ],
        ),
    ] {
        let out = b.analysis(command, "sampler.sp", deck, args);
        assert!(!out.status.success() && out.stdout.is_empty());
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            err.contains("sideband truncation") && err.contains("half_band_psd="),
            "{err}"
        );
    }
    let diagnostic = success(b.analysis(
        "hb",
        "sampler.sp",
        deck,
        &[
            "--pnoise",
            "0.123",
            "--probe",
            "v(out)",
            "--noise-truncation-tol",
            "1",
        ],
    ));
    assert!(cell(&diagnostic, 0, "half_band_psd") < 0.8 * cell(&diagnostic, 0, "output_psd"));
}

#[test]
fn hb_noise_maxsideband_at_dc_and_half_the_pump_matches_thermal_rc() {
    let bench = Bench::new();
    let run = |limit, workers| {
        let deck = format!(
            "simulator lang=spectre
drive (in 0) vsource type=sine ampl=0.2 freq=1M
res (in out) resistor r=1k
cap (out 0) capacitor c=10p
tone hb fund=1M harms=3
n1 (out 0) hbnoise values=[0 500k] {limit}"
        );
        success(bench.analysis("hb", "rc.scs", &deck, &["--threads", workers]))
    };
    let reference = run("", "1");
    for limit in ["maxsideband=0", "maxsideband=1"] {
        let csv = run(limit, "1");
        assert_eq!(csv, run(limit, "20"));
        for (row, hz) in [0., 5e5].into_iter().enumerate() {
            let psd = cell(&csv, row, "output_psd");
            assert_eq!(cell(&csv, row, "frequency_hz"), hz);
            close(psd / cell(&reference, row, "output_psd"), 1.);
            let rc = std::f64::consts::TAU * hz * 1e3 * 10e-12;
            close(
                psd * (1. + rc * rc) / (4. * 1.380649e-23 * 300.15 * 1e3),
                1.,
            );
        }
    }
}

#[test]
fn hb_noise_linear_sweep_includes_dc_and_rejects_logarithmic_zero() {
    let b = Bench::new();
    let deck = "RC\nVin in 0 SIN(0 0.01 1meg)\nR1 in out 1k\nC1 out 0 1n\n.hb 1meg 1";
    let grid = [
        "--pnoise", "--probe", "v(out)", "--start", "0", "--stop", "1e6", "--points", "3",
    ];
    let run = |scale| {
        b.analysis(
            "hb",
            "rc.sp",
            deck,
            &[&grid[..], &["--scale", scale]].concat(),
        )
    };
    let sweep = success(run("lin"));
    for (i, hz) in [0., 5e5, 1e6].into_iter().enumerate() {
        assert_eq!(cell(&sweep, i, "frequency_hz"), hz);
        assert_eq!(
            cell(&sweep, i, "output_psd"),
            cell(&sweep, i, "half_band_psd")
        );
    }
    close(
        cell(&sweep, 0, "output_psd") / (4. * 1.380649e-23 * 300.15 * 1000.),
        1.,
    );
    let invalid = run("log");
    assert!(!invalid.status.success() && invalid.stdout.is_empty());
}

#[test]
fn native_line_noise_matches_bosma_loss_in_hb_rf_and_periodic_readouts() {
    let b = Bench::new();
    let fixture = |model| {
        format!(
            "matched lossy line and ideal delay
P1 a 0 port=1
P2 y 0 port=2
Vlo lo 0 SIN(0 1 1meg)
.subckt link a y
O1 (a 0 x 0) cable
T1 x 0 y 0 z0=50 td=1n
.model cable {model}
.ends
Xlink a y link
.hb 1meg 2"
        )
    };
    // Matched propagation amplitude exp(-R*length/Z0), followed by a noiseless T.
    let gain2 = (-0.4_f64).exp();
    let expected = 1.380649e-23 * 300.15 * 50. * (1. - gain2);
    for model in [
        "LTRA(len=1 r=10 l=250n g=0.004 c=100p)",
        "MTL(len=1 r11=10 l11=250n g11=0.004 c11=100p)",
    ] {
        let deck = fixture(model);
        // The receiving termination contributes kT Z0 directly. The sending
        // termination contributes the same power attenuated by the line.
        let total = success(b.analysis(
            "hb",
            "lines.sp",
            &deck,
            &["--pnoise", "37123", "--probe", "v(y)", "--top-k", "3"],
        ));
        let ports = 1.380649e-23 * 290. * 50. * (1. + gain2);
        close(cell(&total, 0, "output_psd") / (expected + ports), 1.);
        // Isolate the line's own emission for the attribution checks.
        let line_only = format!("{deck}\n.options portnoise=off");
        for (command, mode) in [
            ("hb", &["--pnoise", "37123"][..]),
            (
                "pnoise",
                &["--period", "1u", "--start", "0", "--frequency", "37123"],
            ),
        ] {
            let args = [mode, &["--probe", "v(y)", "--top-k", "2"]].concat();
            let result = success(b.analysis(command, "lines.sp", &line_only, &args));
            assert_eq!(result.lines().count(), 2);
            assert!(result.contains("\"xlink.o1\",0,"));
            for field in ["output_psd", "half_band_psd", "contributor_psd"] {
                close(cell(&result, 0, field) / expected, 1.);
            }
        }
        let nf = success(b.analysis(
            "rf",
            "lines.sp",
            &deck,
            &[
                "--nf",
                "ssb",
                "--engine",
                "hb",
                "--sideband",
                "0",
                "--frequency",
                "37123",
                "--top-k",
                "2",
            ],
        ));
        assert!(nf.contains("\"p1\",0,") && nf.contains("\"xlink.o1\",0,"));
        close(cell(&nf, 1, "contributor_psd") / expected, 1.);
        close(
            cell(&nf, 0, "nf_db"),
            10. * (1. + 300.15 / 290. * (1. / gain2 - 1.)).log10(),
        );
    }
    let short = fixture("LTRA(len=1 r=10 l=250n g=0.004 c=100p)")
        .replace("O1 (a 0 x 0)", "O1 (a y x 0)")
        .replace("Xlink a y", "Xlink a a");
    let invalid = b.analysis(
        "hb",
        "short.sp",
        &short,
        &["--pnoise", "37123", "--top-k", "1", "--probe", "v(a)"],
    );
    assert!(!invalid.status.success() && invalid.stdout.is_empty());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("distinct"));

    let scs = "simulator lang=spectre
simulator lang=spice
O1 a 0 x 0 cable
.model cable LTRA(len=1 r=10 l=250n g=0.004 c=100p)
simulator lang=spectre
pa (a 0) port num=1 r=50 noisy=0
py (y 0) port num=2 r=50 noisy=0
delay (x 0 y 0) tline z0=50 td=1n
pump (pump 0) vsource type=sine ampl=1 freq=1M
tone hb fund=1M harms=2
n1 (y 0) hbnoise freq=37123 maxsideband=1";
    let result = success(b.analysis("hb", "lines.scs", scs, &["--top-k", "1"]));
    close(cell(&result, 0, "contributor_psd") / expected, 1.);
    assert!(result.contains("\"o1\",0,"));
}

#[test]
fn native_mtl_noise_matches_w_at_both_mixer_sidebands() {
    let b = Bench::new();
    let run = |line| {
        let deck = format!(
            "coupled line and multiplier
.options portnoise=off
P1 a 0 port=1
P2 b 0 port=2
P3 c 0 port=3
P4 d 0 port=4
Vlo lo 0 SIN(0 1 1meg)
Bmix mix 0 V=v(lo)*(v(c)-v(d))
{line}
.hb 1meg 3"
        );
        success(b.analysis(
            "hb",
            "mixer.sp",
            &deck,
            &["--pnoise", "371231", "--probe", "v(mix)", "--top-k", "2"],
        ))
    };
    let native = run("O1 a 0 b 0 c 0 d 0 m
.model m MTL(len=0.1 r11=3 r12=1 r22=4 l11=250n l12=40n l22=250n c11=100p c12=-10p c22=100p)");
    let w = run(&format!("{PAIR} Ro=3 1 4"));
    for (i, h) in [1., -1.].into_iter().enumerate() {
        assert_eq!(cell(&native, i, "sideband"), h);
        assert_eq!(cell(&w, i, "sideband"), h);
        for field in ["output_psd", "contributor_psd"] {
            close(cell(&native, i, field) / cell(&w, i, field), 1.);
        }
    }
}

#[test]
fn forced_pnoise_uses_the_hb_noise_channel_for_w_lines() {
    let b = Bench::new();
    let deck = format!(
        "coupled lossy line\n{PAIR} Ro=3 1 4
.options portnoise=off
P1 a 0 port=1
P2 b 0 port=2
P3 c 0 port=3
P4 d 0 port=4
Vlo lo 0 SIN(0 1 1meg)
.hb 1meg 2
.pnoise V(c) LIN 2 10k 20k"
    );
    // Isolate the coupled line in both dialects for the top contributor check.
    let spectre = "simulator lang=spectre
p1 (a 0) port num=1 noisy=0
p2 (b 0) port num=2 noisy=0
p3 (c 0) port num=3 noisy=0
p4 (d 0) port num=4 noisy=0
vlo (lo 0) vsource type=sine ampl=1 freq=1M
w1 (a c b d 0 0) mtline len=0.1 r=[3 1 4] l=[250n 40n 250n] c=[100p -10p 100p]
tone hb fund=1M harms=2
pn (c 0) pnoise start=10k stop=20k lin=1";
    let run = |file, src, args: &[&str]| {
        b.analysis(
            "pnoise",
            file,
            src,
            &[&["--period", "1u", "--top-k", "1"][..], args].concat(),
        )
    };
    for (file, src) in [("w.sp", deck.as_str()), ("mt.scs", spectre)] {
        let hb = success(run(file, src, &["--engine", "hb", "--threads", "1"]));
        assert!(hb.contains("\"w1\",0,") && !hb.contains("n__w1"), "{hb}");
        assert_eq!(hb.lines().count(), 3);
        for threads in ["1", "20"] {
            let args = ["--readout", "average", "--threads", threads];
            assert_eq!(success(run(file, src, &args)), hb);
        }
    }
    for (args, reason) in [
        (["--readout", "sampled"], "time-average HB readout"),
        (["--method", "be"], "cannot apply shooting options"),
    ] {
        let out = run("w.sp", &deck, &args);
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&out.stderr).contains(reason),
            "{out:?}"
        );
    }
}

#[test]
fn hb_noise_accepts_thermal_roundoff_for_a_lossless_coupled_channel() {
    let b = Bench::new();
    let deck = format!(
        "lossless coupled line\n{PAIR}
.options portnoise=off
P1 a 0 port=1
P2 c 0 port=2
P3 b 0 port=3
P4 d 0 port=4
Vlo lo 0 SIN(0 1 1meg)
.hb 1meg 2"
    );
    let result = success(b.analysis(
        "hb",
        "lossless.sp",
        &deck,
        &["--pnoise", "1.2345", "--probe", "v(c)", "--top-k", "4"],
    ));
    assert!(cell(&result, 0, "output_psd") <= 64. * f64::EPSILON * 1.380649e-23 * 300.15);
}

#[test]
fn csw_branch_accepts_an_ideal_contact_and_exposes_its_signed_current() {
    let b = Bench::new();
    let deck = "branch CSW
Ictrl 0 ctrl 1m
Vctrl ctrl 0 0
Iload load 0 1m
Fmonitor 0 out Wgate 2
Rcheck out 0 1k
Wgate load 0 Vctrl gate
.model gate CSW(it=0.5m ih=0 ron=0 roff=1meg)
.option switch=branch
.op";
    for (probe, expected) in [("i(wgate)", -0.001), ("v(out)", -2.)] {
        let result = success(b.analysis("dc", "csw.sp", deck, &["--probe", probe]));
        close(csv(&result)[0][0], expected);
    }
}

#[test]
fn qphb_tone_aliases_and_signed_mixing_spectrum() {
    let bench = Bench::new();
    let deck = "Two phases\nVa a 0 SIN(0 2 1meg 0 0 90)\nVb b 0 SIN(0 3 1.025meg)\nBmix out ref V=-1+v(a)*v(b)\nVref ref 0 2\n.hb 1meg 3";
    let run = |args: &[&str]| {
        let mut out = bench.analysis(
            "hb",
            "mix.sp",
            deck,
            &[&["--probe", "v(out,ref)", "-o", "spectrum.json"][..], args].concat(),
        );
        if out.status.success() {
            out.stdout = fs::read(bench.0.join("spectrum.json")).unwrap();
        }
        out
    };
    let spectrum = success(run(&["--tones", "1meg,1.025meg", "--threads", "1"]));
    assert_eq!(
        spectrum,
        crate::result::serial_provenance(&success(run(&[
            "--fund2",
            "1.025meg",
            "--threads",
            "20"
        ])))
    );
    assert_eq!(
        spectrum,
        success(run(&["--fund", "1meg", "--fund2", "1.025meg"]))
    );
    let boxed = success(run(&["--tones", "1meg,1.025meg", "--harmonics", "2,1"]));
    assert_eq!(
        boxed,
        success(run(&["--fund2", "1.025meg", "--harmonics", "2,1"]))
    );
    let boxed = json::sweep_table(&boxed);
    let indices: Vec<_> = boxed["rows"]
        .array()
        .iter()
        .map(|r| (r.at(1) as i32, r.at(2) as i32))
        .collect();
    assert_eq!(
        indices,
        [
            (0, 0),
            (0, 1),
            (1, -1),
            (1, 0),
            (1, 1),
            (2, -1),
            (2, 0),
            (2, 1)
        ]
    );

    success(bench.analysis(
        "hb",
        "card.sp",
        &deck.replace(".hb 1meg 3", ".hb 1meg 9"),
        &[
            "--fund2",
            "1.025meg",
            "--probe",
            "v(out,ref)",
            "-o",
            "spectrum.json",
        ],
    ));
    let capped = bench.read("spectrum.json");
    assert_eq!(
        capped,
        success(run(&["--fund2", "1.025meg", "--harmonics", "7"]))
    );
    let data = json::sweep_table(&spectrum);
    assert_eq!(data["columns"].array()[6].string(), "amplitude");
    let rows = data["rows"].array();
    assert_eq!(rows.len(), 13);
    let bin = |a, b| rows.iter().find(|r| r.at(1) == a && r.at(2) == b).unwrap();
    close(bin(0., 0.).at(6), -1.);
    for (b, hz, im) in [(-1., -25000., 3.), (1., 2025000., -3.)] {
        let r = bin(1., b);
        assert!((r.at(3) - hz).abs() < 1e-8);
        close(r.at(4), 0.);
        close(r.at(5), im);
        close(r.at(6), 3.);
        close(r.at(7), im.signum() * 90.);
    }
    for (args, err) in [
        (&["--tones", "1meg"][..], "F1,F2"),
        (
            &["--tones", "1meg,1.025meg", "--fund2", "1meg"],
            "or --fund",
        ),
        (&["--tones", "1meg,2meg"], "overlap"),
        (
            &["--tones", "1meg,1.025meg", "--pac", "1k"],
            "requires a nonzero AC drive",
        ),
        (
            &["--tones", "1meg,1.025meg", "--harmonics", "8"],
            "1024 samples",
        ),
    ] {
        let out = run(args);
        assert!(
            !out.status.success()
                && out.stdout.is_empty()
                && String::from_utf8_lossy(&out.stderr).contains(err),
            "{out:?}"
        );
    }
}

#[test]
fn qphb_checks_resistance_on_collocation_and_shifted_verification_grids() {
    let bench = Bench::new();
    // Order 1 uses 8 x 8 collocation points. Each source peaks at exactly
    // one selected grid's phase. Both tones must peak together to make R < 0.
    let shifted =
        [std::f64::consts::FRAC_1_SQRT_2, 1. / 3_f64.sqrt()].map(|offset| 360. * offset / 17.);
    for phases in [[45., 90.], shifted] {
        let [a, b] = phases.map(|theta| 90. - theta);
        let deck = format!(
            "narrow negative resistance
Va a 0 SIN(0 1 1meg 0 0 {a})
Vb b 0 SIN(0 1 1.025meg 0 0 {b})
Rbad pad 0 r='1.99999-v(a)-v(b)'
Rshunt pad 0 2
.hb 1meg 1"
        );
        let out = bench.analysis(
            "hb",
            "bad.sp",
            &deck,
            &["--fund2", "1.025meg", "--probe", "v(pad)"],
        );
        assert!(
            !out.status.success()
                && String::from_utf8_lossy(&out.stderr)
                    .contains("rbad: behavioral resistance must be finite and positive"),
            "{out:?}"
        );
    }
}

#[path = "../sp/auto_hb.rs"]
mod auto_hb;
#[path = "../sp/hb_sensitivity.rs"]
mod hb_sensitivity;

#[test]
fn qpac_qpxf_spectre_cards_and_cli_share_the_signed_lattice() {
    let b = Bench::new();
    let circuit = "simulator lang=spectre
parameters fa=1M fb=1025k fc=1234
lo1 (a 0) vsource type=sine ampl=2 freq=fa
lo2 (b 0) vsource type=sine ampl=3 freq=fb
signal (src 0) vsource dc=0 pacmag=2 pacphase=90
rload (out 0) resistor r=50
rs (src out) resistor r=50";
    let hb = "tone hb fundfreqs=[fa fb] maxharms=[2 1]";
    let run = |cards: &str, args: &[&str]| {
        b.analysis("hb", "qp.scs", &format!("{circuit}\n{cards}"), args)
    };
    let grid = [
        "--tones",
        "1meg,1025k",
        "--harmonics",
        "2,1",
        "--probe",
        "v(out)",
    ];
    let cli =
        |mode, extra: &[&str]| success(run("", &[&grid[..], &[mode, "1234"], extra].concat()));
    let pac = cli("--pac", &[]);
    assert_eq!(
        pac,
        success(run(&format!("{hb}\nx (out 0) qpac freq=fc"), &[]))
    );
    assert_eq!(
        pac.lines().next().unwrap(),
        "input_hz,k1,k2,output_hz,real,imag,magnitude,gain_db,phase_deg"
    );
    let rows = csv(&pac);
    assert_eq!(rows.len(), 15);
    for (i, row) in rows.iter().enumerate() {
        let (a, b) = (i as i32 / 3 - 2, i as i32 % 3 - 1);
        assert_eq!(
            &row[..4],
            &[
                1234.,
                a.into(),
                b.into(),
                (1234 + a * 1_000_000 + b * 1_025_000).into()
            ]
        );
        close(row[4], 0.);
        close(row[5], if (a, b) == (0, 0) { 1. } else { 0. });
    }
    let xf = cli("--pxf", &["--source", "signal", "--sideband", "-1,1"]);
    let cards = format!("{hb}\nx (out 0) qpxf freq=fc iprobe=signal refsideband=[-1 1]");
    assert_eq!(xf, success(run(&cards, &[])));
    assert!(xf.contains("1234,-1,1,26234,\"signal\",\"V/V\""));
    close(cell(&xf, 0, "real"), 0.);
    close(
        cell(&success(run(&cards, &["--sideband", "0,0"])), 0, "real"),
        0.5,
    );
    let ranged = format!("{hb}\nx (out 0) qpxf values=[fc 1567] maxsideband=[1 0] iprobe=signal");
    let data = success(run(&ranged, &["--json"]));
    let data = json::sweep_table(&data);
    let rows = data["rows"].array();
    assert_eq!(rows.len(), 6);
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(
            (row.at(0), row.at(1), row.at(2)),
            ([1234., 1567.][i / 3], (i % 3) as f64 - 1., 0.)
        );
    }
    for (args, error) in [
        (&["--pac", "1234", "--sideband", "1"][..], "K1,K2"),
        (
            &["--pxf", "1234", "--sideband", "2,2"],
            "outside HB lattice",
        ),
        (
            &[
                "--pac", "--start", "1234", "--stop", "12500", "--points", "2",
            ],
            "overlapping",
        ),
    ] {
        let result = run("", &[&grid[..], args].concat());
        assert!(!result.status.success() && result.stdout.is_empty());
        assert!(
            String::from_utf8_lossy(&result.stderr).contains(error),
            "{result:?}"
        );
    }
}
#[path = "../sp/hbsp.rs"]
mod hbsp;

#[test]
fn native_line_pxf_shows_only_user_sources_and_preserves_noise_ranking() {
    let b = Bench::new();
    let line = "simulator lang=spectre
tone hb fund=1M harms=3
read (out 0) hbxf freq=200k maxsideband=0
simulator lang=spice
Vin src 0 SIN(0 1 1meg)
Rs src a 50
O1 a 0 out 0 cable
.model cable LTRA(len=1 r=10 l=250n g=0.004 c=100p)
Rl out 0 50";
    let run = |deck: &str, args: &[&str]| b.analysis("hb", "readout.scs", deck, args);
    let compare = |deck: &str, names: &[&str]| {
        let read = |args: &[&str]| {
            let output = |threads| success(run(deck, &[args, &["--threads", threads]].concat()));
            let serial = output("1");
            assert_eq!(serial, output("20"));
            assert_eq!(serial.lines().count(), names.len() + 1, "{serial}");
            for (row, name) in serial.lines().skip(1).zip(names) {
                assert!(row.contains(&format!(",\"{name}\",\"V/V\",")), "{row}");
            }
            serial
        };
        let implicit = read(&[]);
        let explicit = read(&["--pxf"]);
        for i in 0..names.len() {
            for key in ["real", "imag"] {
                close(cell(&implicit, i, key), cell(&explicit, i, key));
            }
        }
        // Matched divider and distortionless line, exp(-R*length/Z0)/2.
        close(cell(&implicit, 0, "magnitude"), 0.5 * (-0.2_f64).exp());
        implicit
    };
    let data = compare(line, &["vin"]);
    assert_eq!(data, success(run(line, &["--source", "VIN"])));
    for name in ["vzams_line_meter_4_0", "missing"] {
        let out = run(line, &["--source", name]);
        assert!(!out.status.success() && out.stdout.is_empty());
        assert!(String::from_utf8_lossy(&out.stderr).contains("unknown HB PXF source"));
    }
    let user = line.replace("Rl out 0 50", "Rl out ref 50\nVzams_line_meter_4_0 ref 0 0");
    let data = compare(&user, &["vin", "vzams_line_meter_4_0"]);
    let selected = success(run(&user, &["--source", "vzams_line_meter_4_0"]));
    assert_eq!(selected.lines().count(), 2);
    assert_eq!(selected.lines().nth(1), data.lines().nth(2));
    close(cell(&selected, 0, "real"), 0.5);

    let nested = line
        .replace("O1 a", ".subckt link a out\nO1 a")
        .replace("Rl out", ".ends\nXlink a out link\nRl out");
    compare(&nested, &["vin"]);
    let noise = success(run(
        &nested,
        &["--pnoise", "200k", "--probe", "v(out)", "--top-k", "3"],
    ));
    assert!(
        noise.lines().nth(3).unwrap().contains("\"xlink.o1\",0,"),
        "{noise}"
    );
    let loss = 1. - (-0.4_f64).exp();
    close(
        cell(&noise, 2, "contributor_psd") / (1.380649e-23 * 300.15 * 50. * loss),
        1.,
    );

    let qp = line
        .replace("fund=1M harms=3", "fundfreqs=[1M 1.025M] maxharms=[3 1]")
        .replace(
            "hbxf freq=200k maxsideband=0",
            "qpxf freq=200k maxsideband=[0 0]",
        )
        .replace("Vin src 0 SIN", "Vin src 0 0\nVlo lo 0 SIN");
    compare(&qp, &["vin", "vlo"]);
}

#[test]
fn inherited_current_multiplier_balances_shooting_and_hb_pac() {
    // #424: the two copies of the 1 mA PAC drive cancel the 2 mA bypass.
    // Different AC magnitudes keep accidental fallback from cancelling too.
    let bench = Bench::new();
    let deck = "simulator lang=spectre
subckt gen (o)
inj (0 o) isource type=sine ampl=1m freq=1k mag=3m pacmag=1m
ends gen
x1 (out) gen m=2
bypass (out 0) isource dc=0 mag=2m pacmag=2m
r (out 0) resistor r=1k
c (out 0) capacitor c=100n
tone hb fund=1k harms=3
t tran step=1u stop=10m";
    for (cmd, args) in [
        ("pac", &["--period", "1m", "--frequency", "370"][..]),
        ("hb", &["--pac", "370"]),
    ] {
        let flags = [args, &["--sideband", "0", "--probe", "v(out)"]].concat();
        let run = |text| success(bench.analysis(cmd, "cancel.scs", text, &flags));
        let result = run(deck);
        assert_eq!(result.lines().count(), 2);
        close(cell(&result, 0, "output_hz"), 370.);
        close(cell(&result, 0, "real"), 0.);
        close(cell(&result, 0, "imag"), 0.);

        // With one copy, the remaining -1 mA drives the parallel RC load.
        let single = run(&deck.replace("gen m=2", "gen m=1"));
        let wrc = std::f64::consts::TAU * 370. * 100e-6;
        close(cell(&single, 0, "real"), -1. / (1. + wrc * wrc));
        close(cell(&single, 0, "imag"), wrc / (1. + wrc * wrc));
    }
}

#[test]
fn shooting_and_hb_pac_share_excitation_precedence() {
    let b = Bench::new();
    let ac = "simulator lang=spectre
LO (pump 0) vsource type=sine ampl=1 freq=1M
Vin (src 0) vsource dc=0 mag=1
R1 (src out) resistor r=1k
R2 (out 0) resistor r=1k
tone hb fund=1M harms=3
simulator lang=spice
.tran 10n 2u";
    let inactive = ac.replace("freq=1M", "freq=1M pacmag=0");
    let phased = ac.replace("mag=1", "mag=1 pacmag=2 pacphase=90");
    let absent = ac.replace(" mag=1", "");
    for (cmd, args) in [
        ("pac", &["--period", "1u", "--frequency", "1.1meg"][..]),
        ("hb", &["--pac", "1.1meg"]),
    ] {
        let run = |deck, source: &[&str], threads| {
            b.analysis(
                cmd,
                "divider.scs",
                deck,
                &[
                    args,
                    &["--probe", "v(out)", "--sideband", "0", "--threads", threads],
                    source,
                ]
                .concat(),
            )
        };
        for (deck, source, message) in [
            (&inactive, &[][..], "requires a nonzero AC drive"),
            (&absent, &[], "requires a nonzero AC drive"),
            (
                &inactive,
                &["--source", "missing"],
                "unknown independent PAC source",
            ),
        ] {
            let out = run(deck, source, "1");
            assert!(
                !out.status.success()
                    && out.stdout.is_empty()
                    && String::from_utf8_lossy(&out.stderr).contains(message),
                "{cmd}: {out:?}"
            );
        }
        for (deck, source, real, imag) in [
            (ac, &[][..], 0.5, 0.),
            (&phased, &[], 0., 1.),
            (&inactive, &["--source", "Vin"], 0.5, 0.),
            (&phased, &["--source", "Vin"], 0.5, 0.),
            // An active source on an isolated node has a valid zero transfer.
            (&inactive, &["--source", "LO"], 0., 0.),
        ] {
            let result = success(run(deck, source, "1"));
            assert_eq!(result, success(run(deck, source, "20")));
            assert_eq!(result.lines().count(), 2);
            close(cell(&result, 0, "real"), real);
            close(cell(&result, 0, "imag"), imag);
        }
    }
}

#[test]
fn mixed_language_spice_rf_cards_match_native_spice() {
    let bench = Bench::new();
    let rf = "P2 b 0 50 DC 0
Pin a 0 PORT=1 Z0={ref} DC=0
.SP LIN 3 1meg {last} {enable} mode=ss";
    let pure = format!("pad\n.param ref=50 last=3meg enable=0\nR1 a b 100\n{rf}");
    let mixed = format!(
        "simulator lang=spectre
parameters ref=50 last=3M enable=0
R1 (a b) resistor r=100
simulator lang=spice
{rf}"
    );
    let expected = success(bench.run("pad.sp", &pure, &[]));
    for threads in ["1", "20"] {
        assert_eq!(
            success(bench.run("pad.scs", &mixed, &["--threads", threads])),
            expected
        );
    }
}

#[test]
fn logarithmic_grid_merges_explicit_samples_for_touchstone_import() {
    let bench = Bench::new();
    for scale in ["log=4", "dec=1"] {
        let deck = format!(
            "simulator lang=spectre
input (a 0) port num=1
load (a 0) resistor r=100
scan sp start=1k stop=10M {scale} values=[10k 100k 1M 1000001]"
        );
        let result = csv(&success(bench.run(
            "load.scs",
            &deck,
            &["--touchstone", "load.s1p"],
        )));
        assert_eq!(
            result.iter().map(|r| r[0]).collect::<Vec<_>>(),
            [1e3, 1e4, 1e5, 1e6, 1000001., 1e7]
        );
        let readback = "readback\nP1 a 0\nYload a 0 nport file=\"load.s1p\"\n.sp lin 1 100k 100k";
        let imported = csv(&success(bench.run("readback.sp", readback, &[])));
        close(imported[0][1], result[2][1]);
    }
}

#[test]
fn parenthesized_rf_port_terminals_connect_to_matched_load() {
    let bench = Bench::new();
    for pins in ["(in 0)", "(in, 0)"] {
        let deck = format!("matched load\nP1 {pins} port=1 z0=50\nR1 in 0 50\n.sp lin 1 1k 1k");
        let rows = csv(&success(bench.run("port.sp", &deck, &[])));
        assert_eq!(rows.len(), 1);
        close(rows[0][1], 0.);
        close(rows[0][2], 0.);
    }
}

#[test]
fn subcircuit_multiplier_scales_rf_port_impedance_once() {
    let bench = Bench::new();
    for card in [
        "P1 a 0 port=1 z0=50 dc=1",
        "V1 a 0 DC 1 AC 1 portnum 1 z0 50",
    ] {
        let deck = format!(
            "parallel ports
.subckt term a
{card}
.ends
.subckt pair a
Xterm a term m=2
.ends
X1 out pair m=3
R1 out 0 50
.end"
        );
        let bias = success(bench.analysis("op", "term.sp", &deck, &[]));
        close(cell(&bias, 0, "v(out)"), 6. / 7.);
        let matched = deck.replace("m=3", "m=1").replace("out 0 50", "out 0 25");
        let sp = success(bench.run("term.sp", &matched, &["--start", "1meg"]));
        close(cell(&sp, 0, "s11_re"), 0.);
        close(cell(&sp, 0, "s11_im"), 0.);
        if card.starts_with('V') {
            let ac = success(bench.analysis(
                "ac",
                "term.sp",
                &matched,
                &["--probe", "v(out)", "--start", "1meg"],
            ));
            close(csv(&ac)[0][1], 0.5);
        }
    }
}

#[test]
fn nport_local_and_inherited_m_scale_each_reference_once() {
    let bench = Bench::new();
    fs::write(
        bench.0.join("Two Loads.s2p"),
        "# Hz S RI R 50 100\n0 0 0 0 0 0 0 0 0\n",
    )
    .unwrap();
    let spice = r#".subckt pair a b params: copies=1
Yload (a,0) (b,0) nport M={copies + 1} file="Two Loads.s2p"
.ends
X1 a b pair copies=2 m=2
Yref a2,0,b2,0 nport file="Two Loads.s2p"
P1 a 0
P2 b 0
P3 a2 0
P4 b2 0
.sp lin 1 1k 1k"#;
    let spectre = r#"simulator lang=spectre
subckt pair (a b)
parameters copies=1
load (a 0 b 0) nport file="Two Loads.s2p" m=copies + 1
ends pair
x1 (a b) pair copies=2 m=2
ref (a2 0 b2 0) nport file="Two Loads.s2p"
p1 (a 0) port
p2 (b 0) port
p3 (a2 0) port
p4 (b2 0) port
s sp freq=1k"#;
    for (file, deck) in [
        ("loads.sp", format!("loads\n{spice}")),
        (
            "mixed.scs",
            format!("simulator lang=spectre\nparameters unused=1\nsimulator lang=spice\n{spice}"),
        ),
        ("loads.scs", spectre.to_owned()),
    ] {
        let rows = csv(&success(bench.run(file, &deck, &[])));
        assert_eq!(rows.len(), 1);
        for (i, r) in [50. / 6., 100. / 6., 50., 100.].into_iter().enumerate() {
            close(rows[0][1 + 10 * i], (r - 50.) / (r + 50.));
        }
    }
}

#[test]
fn rf_port_aliases_bind_scoped_values_and_preserve_order() {
    let bench = Bench::new();
    let spice = "ports
.param ref=25
Pout (b,0) 0 PORTNUM=2 R={ref*2}
Pin a,0 num=1 Z0={ref} DC 0
Ra a 0 50
Rb b 0 25
.sp LIN 1 1k 1k 0";
    let spectre = "simulator lang=spectre
parameters ref=25
out (b,0) port portnum=2 z0=ref*2
in a 0 port port=1 r=ref dc=0
ra (a 0) resistor r=50
rb (b 0) resistor r=25
s sp freq=1k donoise=no";
    let expected = success(bench.run("ports.sp", spice, &[]));
    let row = &csv(&expected)[0];
    close(row[1], 1. / 3.);
    close(row[7], -1. / 3.);
    assert_eq!(success(bench.run("ports.scs", spectre, &[])), expected);
}

#[test]
fn malformed_rf_ports_report_the_card_before_output() {
    let bench = Bench::new();
    for (file, header, sweep, cards) in [
        (
            "bad.sp",
            "ports",
            ".sp lin 1 1k 1k",
            &[
                ("P1 in port=1", "two port terminals"),
                ("P1 (in 0 extra)", "two port terminals"),
                ("P1 in 0 z0= dc=1", "missing RF port parameter"),
                ("P1 in 0 r=50 Z0=25", "duplicate port parameter"),
                ("P1 in 0 port=1 num=1", "duplicate port parameter"),
                ("P1 in 0 1 50 0 dc=1", "duplicate port parameter"),
                ("P1 in 0 port=1.5", "RF port number"),
                ("P1 in 0 z0=0", "invalid RF reference"),
            ][..],
        ),
        (
            "bad.scs",
            "simulator lang=spectre",
            "s sp freq=1k",
            &[
                ("input (in 0) port r=50 z0=25", "duplicate parameter"),
                ("input (in 0) port portnum=1 num=1", "duplicate parameter"),
                ("input (in 0) port num=0", "RF port number"),
                ("input (in 0) port r=-1", "invalid RF reference"),
                ("input (in in) port", "distinct terminals"),
            ][..],
        ),
    ] {
        for (card, reason) in cards {
            let out = bench.run(file, &format!("{header}\n{card}\n{sweep}"), &[]);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                !out.status.success()
                    && out.stdout.is_empty()
                    && err.contains(reason)
                    && err.contains(&format!("{file}:2")),
                "{card}: {out:?}"
            );
        }
    }
}

#[test]
fn invalid_nport_m_and_scaled_impedance_are_located() {
    let bench = Bench::new();
    fs::write(bench.0.join("load.s1p"), "# Hz S RI R 0.1\n0 0 0\n").unwrap();
    for (file, header, device, sweep) in [
        ("bad.sp", "loads\nP1 a 0", "Ydut a 0", ".sp lin 1 1k 1k"),
        (
            "bad.scs",
            "simulator lang=spectre\np (a 0) port",
            "dut (a 0)",
            "s sp freq=1k",
        ),
    ] {
        for (option, reason) in [
            ("m=0", "multiplier"),
            ("m=-1", "multiplier"),
            ("m=2 M=3", "duplicate"),
            ("m=1e308", "invalid scaled nport impedance"),
            ("m=1e-311", "invalid scaled nport impedance"),
        ] {
            let deck = format!("{header}\n{device} nport file=\"load.s1p\" {option}\n{sweep}");
            let out = bench.run(file, &deck, &[]);
            let err = String::from_utf8_lossy(&out.stderr);
            assert!(
                !out.status.success()
                    && out.stdout.is_empty()
                    && err.contains(reason)
                    && err.contains(&format!("{file}:3")),
                "{deck}: {out:?}"
            );
        }
    }
}

#[test]
fn spice_sp_accepts_noise_and_mode_in_either_order() {
    let bench = Bench::new();
    let run = |options: &str| {
        let deck = format!(
            "test\nP1 p1 0 port=1 z0=50\nP2 p2 0 port=2 z0=50\nR1 p1 p2 100\n.sp LIN 1 1G 1G {options}\n.end"
        );
        success(bench.run("pad.sp", &deck, &[]))
    };
    for mode in ["mm", "ss"] {
        for noise in [0, 1] {
            let expected = run(&format!("{noise} mode={mode}"));
            assert_eq!(run(&format!("mode={mode} {noise}")), expected);
            let header = expected.lines().next().unwrap();
            assert_eq!(header.contains("sdd11_re"), mode == "mm");
            assert_eq!(header.contains("nf_db"), noise == 1);
        }
    }
    assert_eq!(run(""), run("mode=ss 1"));
    assert_eq!(run("mode=mm"), run("1 mode=mm"));
}

#[test]
fn sp_grid_errors_precede_noise_and_touchstone_output() {
    let bench = Bench::new();
    fs::write(bench.0.join("keep.s2p"), "original").unwrap();
    let spice = "test\nP1 a 0\nP2 b 0\nR1 a b 50";
    let spectre = "simulator lang=spectre\np1 (a 0) port\np2 (b 0) port\nr (a b) resistor r=50";
    let reject = |file: &str, circuit: &str, card: &str, reason: &str| {
        let deck = format!("{circuit}\n{card}");
        let out = bench.run(file, &deck, &["--touchstone", "keep.s2p"]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success()
                && out.stdout.is_empty()
                && err.contains(reason)
                && err.contains("SP")
                && err.contains(&format!("{file}:5")),
            "{deck}: {out:?}"
        );
        assert_eq!(bench.read("keep.s2p"), "original");
    };
    for (card, reason) in [
        (".sp lin 1 0 0 0", "positive finite"),
        (".sp lin 1 0 0 1", "positive finite"),
        (".sp dec 1 2k 1k", "stop frequency"),
        (".sp oct 0 1k 2k", "positive integer"),
        (".sp lin 1 1e308 1e308", "angular frequency"),
        (".sp lin 1e17 1k 2k", "representable"),
        (".sp xyz 1 1k 2k", "LIN, DEC or OCT"),
        (".sp lin 2 1k 2k 2", "noise selector"),
        (".sp lin 2 1k 2k mode=bad", "mode"),
        (".sp lin 2 1k 2k mode=mm mode=mm", "duplicate SP mode"),
        (".sp lin 2 1k 2k mode=ss 0 MODE=mm", "duplicate SP mode"),
        (".sp lin 2 1k 2k 0 0", "duplicate SP noise selector"),
        (".sp lin 2 1k 2k 1 mode=mm 0", "duplicate SP noise selector"),
        (".sp lin 2 1k 2k mode=mm 0 extra", "noise selector"),
    ] {
        reject("bad.sp", spice, card, reason);
    }
    for (card, reason) in [
        ("s sp values=[1k 0 2k]", "positive finite"),
        ("s sp freq=0 donoise=no", "positive finite"),
        ("s sp start=2k stop=1k lin=2", "stop frequency"),
        ("s sp start=1k stop=2k dec=0", "positive integer"),
        ("s sp start=1k stop=2k log=0", "positive integer"),
        ("s sp start=1k", "stop"),
        ("s sp freq=1k freq=2k", "duplicate parameter"),
        ("s sp freq=1k ports=[p1] mode=mm", "p1 is unpaired"),
        ("s sp freq=1k ports=[p1 p1]", "duplicate port p1"),
        ("s sp freq=1k ports=[absent]", "unknown port absent"),
        (
            "s sp freq=1k ports=[p2] donoise=yes",
            "two analyzed RF ports",
        ),
    ] {
        reject("bad.scs", spectre, card, reason);
    }
    let deck = format!("{spice}\n.sp lin 1 0 0");
    let out = bench.run("bad.sp", &deck, &["--start", "0"]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success()
            && out.stdout.is_empty()
            && err.contains("SP")
            && !err.contains("AC")
            && !err.contains("bad.sp:5"),
        "{out:?}"
    );
    let rows = csv(&success(bench.run("bad.sp", &deck, &["--start", "1k"])));
    assert_eq!(rows[0][0], 1e3);
}

#[test]
fn m40_qphb_noise_and_refusals() {
    let bench = Bench::new();
    let deck = "two current sources\nI1 0 out SIN(0 1u 1meg)\nI2 0 out SIN(0 1u 1.1meg)\nR1 out 0 100\n.end";
    let out = success(bench.analysis(
        "hb",
        "qp.sp",
        deck,
        &[
            "--tones",
            "1meg,1.1meg",
            "--probe",
            "v(out)",
            "--pnoise",
            "1003,2003",
        ],
    ));
    assert_eq!(out.lines().count(), 3);
    for line in out.lines().skip(1) {
        let psd = line.split(',').nth(1).unwrap().parse::<f64>().unwrap();
        assert!((psd / (4. * 1.380649e-23 * 300.15 * 100.) - 1.).abs() < 1e-8);
    }
    let spectre = "simulator lang=spectre\nr (out 0) resistor r=1k\nh hb fundfreqs=[1M 1.1M 1.2M] harms=[3 3 3]";
    let envelope = "simulator lang=spectre
stim (in 0) vsource type=sine ampl=1 freq=1M
load (in 0) resistor r=50
stationary hb fundfreqs=[1M 1.1M] maxharms=[3 3]
burst envlp fundfreqs=[1M] maxharms=[2] stop=40u step=2u minstep=100n maxstep=8u abstol=1f reltol=1m";
    for (result, needle) in [
        (
            bench.analysis("rf", "burst.scs", envelope, &["--engine", "envlp"]),
            "single driven carrier",
        ),
        (
            bench.analysis(
                "hb",
                "qp.sp",
                deck,
                &["--tones", "1meg,1.1meg", "--fractional-n"],
            ),
            "fractional-N",
        ),
        (
            bench.analysis("hb", "qp.sp", deck, &["--tones", "1meg,1.1meg,1.2meg"]),
            "exactly two tones",
        ),
        (
            bench.analysis("hb", "qp.scs", spectre, &["--probe", "v(out)"]),
            "exactly two tones",
        ),
        (
            bench.analysis(
                "hb",
                "qp.sp",
                deck,
                &["--tones", "1meg,1.1meg", "--autonomous"],
            ),
            "autonomous",
        ),
        (
            bench.analysis(
                "rf",
                "qp.sp",
                deck,
                &["--engine", "envlp", "--fund2", "1.1meg"],
            ),
            "single driven carrier",
        ),
    ] {
        assert!(
            !result.status.success()
                && result.stdout.is_empty()
                && String::from_utf8_lossy(&result.stderr).contains(needle),
            "{result:?}"
        );
    }
}

#[test]
fn m40_qphb_saturating_single_tone_matches_hb() {
    let bench = Bench::new();
    let deck =
        include_str!("../sp/cubic.sp").replace("4*v(in)-12*v(in)*v(in)*v(in)", "tanh(4*v(in))");
    // Bracket two-tone compression at -10 and -8 dBm per tone. A 3 dB
    // step overshoots to -6 dBm, where the 7,7 box misses 2.33e-6 AC RMS.
    let run = |engine, extra: &[&str]| {
        let mut args = vec![
            "--engine",
            engine,
            "--p1db",
            "--f1",
            "1meg",
            "--rs",
            "40",
            "--rl",
            "80",
            "--start-dbm",
            "-12",
            "--stop-dbm",
            "-3",
            "--step-db",
            "2",
            "--threads",
            "1",
        ];
        args.extend_from_slice(extra);
        success(bench.analysis("rf", "amp.sp", &deck, &args))
    };
    let hb = run("hb", &[]);
    // The box resolves the two-tone crossing, but the saturated single
    // tone needs more than seven harmonics at its higher crossing.
    let qp = run("qphb", &["--fund2", "1.025meg", "--harmonics", "7,7"]);
    let last = qp.lines().count() - 2;
    // Direct Fourier projection of tanh(4A(sin x + sin y)) on a 128×128
    // grid, with matched peak A = sqrt(2 Rs Pin) and Pin in watts.
    let pair = cell(&qp, last, "two_tone_input_p1db_dbm");
    assert!((pair + 8.71167).abs() < 0.001, "{qp}");
    for column in ["input_p1db_dbm", "output_p1db_dbm"] {
        let diff = cell(&qp, last, &format!("single_{column}")) - cell(&hb, 0, column);
        // The standalone HB sweep bisects to a 0.02 dB bracket.
        assert!(diff.abs() < 0.011, "{hb}\n{qp}");
    }
}

#[test]
fn m40_qphb_separate_compression_points() {
    let bench = Bench::new();
    let csv = success(bench.analysis(
        "rf",
        "amp.sp",
        include_str!("../sp/cubic.sp"),
        &[
            "--engine",
            "qphb",
            "--p1db",
            "--f1",
            "1meg",
            "--fund2",
            "1.025meg",
            "--rs",
            "40",
            "--rl",
            "80",
            "--start-dbm",
            "-12",
            "--stop-dbm",
            "2",
            "--step-db",
            "3",
            "--threads",
            "1",
        ],
    ));
    let read = |name| {
        let i = csv
            .lines()
            .next()
            .unwrap()
            .split(',')
            .position(|s| s == name)
            .unwrap();
        csv.lines()
            .last()
            .unwrap()
            .split(',')
            .nth(i)
            .unwrap()
            .parse::<f64>()
            .unwrap()
    };
    let single = read("single_input_p1db_dbm");
    let pair = read("two_tone_input_p1db_dbm");
    assert!((single - pair - 10. * 3_f64.log10()).abs() < 0.002, "{csv}");
}

// `zams sp step`: a causal single-pole low-pass S21 = 0.5/(1 + jf/fc).
fn low_pass_s2p(bench: &Bench, name: &str) {
    let fc = 1e9;
    let mut text = String::from("# HZ S RI R 50\n");
    for k in 0..201 {
        let f = k as f64 * 1e8;
        let d = 1. + (f / fc).powi(2);
        let (re, im) = (0.5 / d, -0.5 * (f / fc) / d);
        text += &format!("{f} 0 0 {re:e} {im:e} {re:e} {im:e} 0 0\n");
    }
    fs::write(bench.0.join(name), text).unwrap();
}

fn passive_step(bench: &Bench, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&bench.0)
        .args(["sp", "step"])
        .args(args)
        .output()
        .unwrap()
}

fn rc_step(t: f64) -> f64 {
    0.5 * -(-t * std::f64::consts::TAU * 1e9).exp_m1()
}

#[test]
fn sp_step_touchstone_matches_closed_form_step_ramp_and_pulse() {
    let bench = Bench::new();
    low_pass_s2p(&bench, "lp.s2p");
    let out = success(passive_step(
        &bench,
        &["lp.s2p", "--stop", "2n", "--points", "5"],
    ));
    assert!(out.starts_with("time_s,s2_1_step\n"), "{out}");
    let rows = csv(&out);
    assert_eq!(rows.len(), 5);
    assert_eq!(rows[0], [0., 0.]);
    assert_eq!(rows[4][0], 2e-9);
    for row in &rows {
        assert!((row[1] - rc_step(row[0])).abs() < 1e-9, "{row:?}");
    }
    let step = rows;
    // Pulse = step(t) - step(t - w); the ramp of rise tr settles to DC too.
    let pulse = csv(&success(passive_step(
        &bench,
        &[
            "lp.s2p",
            "--stop",
            "2n",
            "--points",
            "5",
            "--response",
            "pulse",
            "--width",
            "1n",
        ],
    )));
    for (p, s) in pulse.iter().zip(&step) {
        let earlier = step.iter().find(|r| (r[0] - (s[0] - 1e-9)).abs() < 1e-21);
        assert!((p[1] - (s[1] - earlier.map_or(0., |r| r[1]))).abs() < 1e-12);
    }
    // A JSON request also writes the CSV artifact and leaves stdout to the document.
    let out = success(passive_step(
        &bench,
        &[
            "lp.s2p",
            "--stop",
            "4n",
            "--points",
            "3",
            "--response",
            "ramp",
            "--rise",
            "0.5n",
            "--out",
            "ramp.csv",
            "--json",
        ],
    ));
    let doc = json::parse(&out);
    assert_eq!(doc["schema"].string(), "zams.result/3");
    assert_eq!(doc["command"].string(), "sp");
    assert_eq!(doc["summary"]["response"].string(), "ramp");
    assert_eq!(doc["summary"]["poles"].number(), 1.);
    assert!((doc["summary"]["dc_gain"].number() - 0.5).abs() < 1e-9);
    let table = &doc["runs"].array()[0]["table"];
    assert_eq!(table["columns"].array()[1]["name"].string(), "s2_1_ramp");
    let file = csv(&bench.read("ramp.csv"));
    assert_eq!(file.len(), 3);
    assert!((file[2][1] - 0.5).abs() < 1e-9, "{file:?}");
    assert_eq!(doc["artifacts"].array().len(), 1);
    // Plain --out writes only the file.
    let out = success(passive_step(
        &bench,
        &[
            "lp.s2p", "--stop", "1n", "--entry", "1,1", "--out", "s11.csv",
        ],
    ));
    assert!(out.is_empty());
    let s11 = csv(&bench.read("s11.csv"));
    assert_eq!(s11.len(), 1001);
    assert!(s11.iter().all(|r| r[1].abs() < 1e-9));
}

// Port k drives port k + 1 through the low pass, and the last drives the first.
fn low_pass_ring(n: usize) -> String {
    let mut text = String::from("# HZ S RI R 50\n");
    for k in 0..41 {
        let x = k as f64 * 0.5;
        let d = 1. + x * x;
        text += &format!("{}", x * 1e9);
        for out in 0..n {
            for input in 0..n {
                if out == (input + 1) % n {
                    text += &format!(" {:e} {:e}", 0.5 / d, -0.5 * x / d);
                } else {
                    text += " 0 0";
                }
            }
            text.push('\n');
        }
    }
    text
}

#[test]
fn wide_dispersive_touchstone_fits_end_to_end_and_65_ports_are_rejected() {
    let bench = Bench::new();
    let n = 33;
    fs::write(bench.0.join("ring.s33p"), low_pass_ring(n)).unwrap();
    for (entry, gain) in [("33,32", 1.), ("1,33", 1.), ("32,33", 0.)] {
        let args = [
            "ring.s33p",
            "--stop",
            "1n",
            "--points",
            "11",
            "--entry",
            entry,
        ];
        let rows = csv(&success(passive_step(&bench, &args)));
        assert_eq!(rows.len(), 11);
        for row in &rows {
            assert!(
                (row[1] - gain * rc_step(row[0])).abs() < 1e-3,
                "{entry}: {row:?}"
            );
        }
    }

    let deck = |n: usize| {
        let mut deck = format!("{n} port ring\n.sp lin 3 0.5g 2.5g 0\nYdut");
        for k in 1..=n {
            deck.push_str(&format!(" n{k} 0"));
        }
        deck.push_str(&format!(" nport file=\"ring.s{n}p\"\n"));
        for k in 1..=n {
            deck.push_str(&format!("P{k} n{k} 0\n"));
        }
        deck
    };
    let rows = csv(&success(bench.run("ring.sp", &deck(n), &[])));
    assert_eq!(rows.len(), 3);
    for row in &rows {
        let x = row[0] / 1e9;
        let d = 1. + x * x;
        for out in 0..n {
            for input in 0..n {
                let at = 1 + 2 * (out * n + input);
                let want = if out == (input + 1) % n {
                    [0.5 / d, -0.5 * x / d]
                } else {
                    [0.; 2]
                };
                for (got, want) in row[at..at + 2].iter().zip(want) {
                    assert!((got - want).abs() < 1e-3, "S{},{}", out + 1, input + 1);
                }
            }
        }
    }

    fs::write(bench.0.join("ring.s65p"), "# HZ S RI R 50\n").unwrap();
    let step = passive_step(&bench, &["ring.s65p", "--stop", "1n"]);
    assert_eq!(step.status.code(), Some(2));
    for out in [step, bench.run("wide.sp", &deck(65), &[])] {
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success());
        assert!(stderr.contains("expected .s1p through .s64p"), "{stderr}");
    }
}

#[test]
fn sp_step_usage_error_preserves_existing_json() {
    let bench = Bench::new();
    low_pass_s2p(&bench, "lp.s2p");
    let path = bench.0.join("existing.json");
    let original = b"{\"keep\":true}\r\n";
    fs::write(&path, original).unwrap();
    for json in [false, true] {
        let mut args = vec!["lp.s2p", "--stop", "1n", "--out", "existing.json"];
        if json {
            args.push("--json");
        }
        let out = passive_step(&bench, &args);
        assert_eq!(out.status.code(), Some(2));
        assert_eq!(fs::read(&path).unwrap(), original);
        if json {
            let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
            assert_eq!(doc["schema"].string(), "zams.result/3");
        } else {
            assert!(out.stdout.is_empty());
        }
    }
}

#[test]
fn sp_step_bounds_preview_and_preserves_exact_csv_stop() {
    let bench = Bench::new();
    low_pass_s2p(&bench, "lp.s2p");
    let rows = csv(&success(passive_step(
        &bench,
        &["lp.s2p", "--stop", "0.7", "--points", "4"],
    )));
    assert_eq!(rows[3][0], 0.7);
    let out = success(passive_step(
        &bench,
        &[
            "lp.s2p", "--stop", "0.7", "--points", "101", "--out", "full.csv", "--json",
        ],
    ));
    let doc = json::parse(&out);
    let table = &doc["runs"].array()[0]["table"];
    assert_eq!(table["total_rows"].number(), 101.);
    assert_eq!(table["rows"].array().len(), 20);
    let rows = csv(&bench.read("full.csv"));
    assert_eq!(rows.len(), 101);
    assert_eq!(rows[100][0], 0.7);
}

#[test]
fn sp_step_rejects_misplaced_or_duplicate_json() {
    let bench = Bench::new();
    low_pass_s2p(&bench, "lp.s2p");
    for args in [
        &["lp.s2p", "--stop", "--json", "1n"][..],
        &["--json", "lp.s2p", "--stop", "1n", "--json"],
    ] {
        assert_eq!(passive_step(&bench, args).status.code(), Some(2));
    }
}

#[test]
fn sp_step_rejects_excess_decoded_matrix_size() {
    let bench = Bench::new();
    fs::write(bench.0.join("big.s32p"), "[Version] 2.0\n# Hz S RI\n[Number of Ports] 32\n[Number of Frequencies] 15626\n[Matrix Format] Lower\n[Network Data]\n[End]\n").unwrap();
    let out = passive_step(&bench, &["big.s32p", "--stop", "1n"]);
    assert_eq!(out.status.code(), Some(3));
    assert!(
        String::from_utf8_lossy(&out.stderr).contains("16,000,000"),
        "{out:?}"
    );
}

#[test]
fn sp_step_rejects_invalid_times_and_options_with_usage_exit() {
    let bench = Bench::new();
    low_pass_s2p(&bench, "lp.s2p");
    for args in [
        &["lp.s2p"][..],
        &["lp.s2p", "--stop", "0"],
        &["lp.s2p", "--stop", "-1n"],
        &["lp.s2p", "--stop", "inf"],
        &["lp.s2p", "--stop", "nan"],
        &["lp.s2p", "--stop", "1n", "--response", "ramp"],
        &[
            "lp.s2p",
            "--stop",
            "1n",
            "--response",
            "ramp",
            "--rise",
            "0",
        ],
        &[
            "lp.s2p",
            "--stop",
            "1n",
            "--response",
            "pulse",
            "--width",
            "nan",
        ],
        &["lp.s2p", "--stop", "1n", "--rise", "1n"],
        &["lp.s2p", "--stop", "1n", "--response", "impulse"],
        &["lp.s2p", "--stop", "1n", "--points", "1"],
        &["lp.s2p", "--stop", "1n", "--entry", "3,1"],
        &["lp.s2p", "--stop", "1n", "--entry", "0,1"],
        &["lp.s2p", "--stop", "1n", "--stop", "2n"],
        &["lp.s2p", "--stop", "1n", "--out", "lp.s2p"],
        &["lp.s2p", "--stop", "1n", "--out", "-x.csv"],
        &["lp.s2p", "--stop", "1n", "--bogus", "1"],
        &["lp.s2p", "other.s2p", "--stop", "1n"],
        &["lp.txt", "--stop", "1n"],
    ] {
        let out = passive_step(&bench, args);
        assert_eq!(
            out.status.code(),
            Some(2),
            "{args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(out.stdout.is_empty(), "{args:?}");
    }
}

#[test]
fn sp_step_rejects_irregular_oversized_and_overwritten_inputs() {
    let bench = Bench::new();
    low_pass_s2p(&bench, "lp.s2p");
    fs::create_dir(bench.0.join("dir.s2p")).unwrap();
    // Sparse, so the cap is checked without writing 256 MiB.
    fs::File::create(bench.0.join("huge.s2p"))
        .unwrap()
        .set_len((256 << 20) + 1)
        .unwrap();
    let cases = vec![
        vec!["dir.s2p", "--stop", "1n"],
        vec!["huge.s2p", "--stop", "1n"],
        vec!["missing.s2p", "--stop", "1n"],
    ];
    #[cfg(unix)]
    let cases = {
        fs::hard_link(bench.0.join("lp.s2p"), bench.0.join("alias.csv")).unwrap();
        std::os::unix::fs::symlink("lp.s2p", bench.0.join("link.csv")).unwrap();
        let mut cases = cases;
        cases.push(vec!["lp.s2p", "--stop", "1n", "--out", "alias.csv"]);
        cases.push(vec!["lp.s2p", "--stop", "1n", "--out", "link.csv"]);
        cases
    };
    let before = bench.read("lp.s2p");
    for args in cases {
        let out = passive_step(&bench, &args);
        assert_eq!(
            out.status.code(),
            Some(3),
            "{args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(out.stdout.is_empty(), "{args:?}");
    }
    assert_eq!(bench.read("lp.s2p"), before);
}

#[test]
fn sp_with_a_regular_deck_named_step_keeps_the_positional_deck() {
    let bench = Bench::new();
    let deck = "unilateral\nP2 b 0\nP1 a 0\nGain b 0 a 0 -0.08\nGin a 0 a 0 0.02\nGout b 0 b 0 0.02\n.sp lin 1 1k 1k";
    fs::write(bench.0.join("step"), deck).unwrap();
    let positional = success(passive_step(&bench, &[]));
    let flagged = success(bench.run("gain.sp", deck, &[]));
    assert_eq!(positional, flagged);
    close(csv(&positional)[0][5], 2.);
}

#[test]
fn mtline_and_w_subcircuit_multiplier_matches_three_parallel_lines() {
    let bench = Bench::new();
    for spectre in [false, true] {
        let file = if spectre { "link.scs" } else { "link.sp" };
        for (analysis, dispersive) in [
            ("ac", true),
            ("noise", true),
            ("sp", true),
            ("sim", false),
            ("sim", true),
        ] {
            let run = |multiplied| {
                let mut deck = if spectre {
                    let loss = if dispersive { " rs=[1m] gd=[1p]" } else { "" };
                    format!(
                        "simulator lang=spectre
subckt link (a b)
wire (a b 0 0) mtline len=0.1 l=[250n] c=[100p] r=[20] g=[4m]{loss}
ends link\n"
                    )
                } else {
                    let loss = if dispersive { " Rs=1m Gd=1p" } else { "" };
                    format!(
                        "W parallel copies
.model cable W MODELTYPE=RLGC N=1 Lo=250n Co=100p Ro=20 Go=4m{loss}
.subckt link a b
W1 a 0 b 0 RLGCMODEL=cable N=1 L=0.1
.ends\n"
                    )
                };
                let pins = if spectre { "(a b)" } else { "a b" };
                let m = if multiplied { " m=3" } else { "" };
                for i in 0..if multiplied { 1 } else { 3 } {
                    deck.push_str(&format!("X{i} {pins} link{m}\n"));
                }
                if spectre {
                    deck.push_str("simulator lang=spice\n");
                }
                if analysis == "sp" {
                    deck.push_str("P1 a 0 port=1\nP2 b 0 port=2\n.sp lin 3 100meg 300meg");
                } else {
                    deck.push_str(
                        "Vin src 0 SIN(0 1 100meg) AC 1
Rs src a 50
Rl b 0 50
.ac lin 3 100meg 300meg
.noise V(b) Vin lin 3 100meg 300meg
.tran 10p 3n 0 5p",
                    );
                }
                let flags = if matches!(analysis, "ac" | "sim") {
                    &["--probe", "v(b)"][..]
                } else {
                    &[]
                };
                csv(&success(bench.analysis(analysis, file, &deck, flags)))
            };
            let (scaled, explicit) = (run(true), run(false));
            assert_eq!(explicit.len(), if analysis == "sim" { 300 } else { 3 });
            assert_eq!(scaled.len(), explicit.len());
            for (a, b) in scaled.iter().zip(explicit) {
                assert_eq!(a[0], b[0]);
                assert_eq!(a.len(), b.len());
                for (&x, y) in a[1..].iter().zip(&b[1..]) {
                    if analysis == "noise" {
                        assert!(*y > 0. && (x / y - 1.).abs() < 2e-12, "{file} {x} vs {y}");
                    } else if analysis == "sim" && dispersive {
                        // The skin-effect fits are synthesized independently
                        // at different reference impedances on a 1 V drive.
                        assert!((x - y).abs() < 1e-8, "{file} {x} vs {y}");
                    } else {
                        close(x, *y);
                    }
                }
            }
        }
    }
}

fn periodic_csv(bench: &Bench, cmd: &str, deck: &str, args: &[&str]) -> String {
    let run = |threads| {
        let options = [args, &["--threads", threads]].concat();
        success(bench.analysis(cmd, "periodic.sp", deck, &options))
    };
    let serial = run("1");
    assert_eq!(serial, run("4"));
    serial
}

// Trapezoidal quadrature includes any shortened final shooting interval.
fn shooting_fundamental(wave: &str, hz: f64) -> f64 {
    let mut re = 0.;
    let mut im = 0.;
    for pair in csv(wave).windows(2) {
        for point in pair {
            let phase = std::f64::consts::TAU * hz * point[0];
            let weight = (pair[1][0] - pair[0][0]) * hz * point[1];
            re += weight * phase.cos();
            im += weight * phase.sin();
        }
    }
    re.hypot(im)
}

#[test]
fn floquet_ignores_pinned_supply_charge_but_keeps_fast_load_poles() {
    let bench = Bench::new();
    let deck = "stiff RC divider
V1 in 0 DC 0 AC 1 SIN(0 1 1meg)
C0 in 0 10p
R1 in out 5m
C1 in out 1f
RL out 0 50
.tran 5n 1u
.end";
    let hb = ["--probe", "v(out)", "--fund", "1meg", "--harmonics", "3"];
    let expected = 50. / 50.005;
    let spectrum = success(bench.analysis("hb", "rc.sp", deck, &hb));
    close(cell(&spectrum, 1, "amplitude"), expected);
    let wave = success(bench.analysis(
        "pss",
        "rc.sp",
        deck,
        &["--probe", "v(out)", "--period", "1u"],
    ));
    assert!((shooting_fundamental(&wave, 1e6) - expected).abs() < 1e-8);

    // Negative load conductance exceeds both resistors' conductances.
    let active = deck.replace(".end", "G1 0 out out 0 300\n.end");
    let rejected = bench.analysis("hb", "active.sp", &active, &hb);
    assert_eq!(rejected.status.code(), Some(4));
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("unstable orbit"));
}

#[test]
fn issue_2145_ac_coupled_follower_keeps_both_charge_plates() {
    let bench = Bench::new();
    for (tf, cap, beta) in [
        (45., 120, 100),
        (45.5, 120, 100),
        (46., 120, 100),
        (45., 120, 200),
        (45., 220, 200),
    ] {
        let deck = format!(
            "AC-coupled emitter follower
V1 in 0 SIN(0 0.33 1meg)
Vdd vdd 0 3
C2 in b {cap}p
R2 vdd b 5k
R3 b 0 7.5k
Q1 vdd b out qn
R4 out 0 3k
.model qn NPN(is=2e-16 bf={beta} tf={tf}p)
.tran 2.5n 20u
.end"
        );
        let hb = periodic_csv(
            &bench,
            "hb",
            &deck,
            &["--probe", "v(out)", "--fund", "1meg", "--harmonics", "15"],
        );
        let peak = cell(&hb, 1, "amplitude");
        if beta == 100 {
            assert!((peak - 0.29400).abs() < 1e-5);
        }
        let wave = periodic_csv(
            &bench,
            "pss",
            &deck,
            &["--probe", "v(out)", "--period", "1u"],
        );
        assert!((shooting_fundamental(&wave, 1e6) - peak).abs() < 1e-5);
    }
}

#[test]
fn issue_2146_distributed_rc_with_a_charged_clamp() {
    let bench = Bench::new();
    for n in [100, 200] {
        let mut deck = String::from("RC wire into a clamp\nV1 w0 0 SIN(0.6 0.1 1g)\n");
        for i in 1..=n {
            deck.push_str(&format!(
                "R{i} w{} w{i} {}\nC{i} w{i} 0 {}f\n",
                i - 1,
                100. / n as f64,
                1000 / n
            ));
        }
        deck.push_str(&format!(
            "D1 w{n} 0 dm\n.model dm d is=1e-14 cjo=50f\n.tran 2p 1n\n.end"
        ));
        let probe = format!("v(w{n})");
        let pss = periodic_csv(&bench, "pss", &deck, &["--probe", &probe, "--period", "1n"]);
        let end = csv(&pss).last().unwrap()[1];
        // Poincare reference at 100 sections, allowing for discretization at 200.
        let tol = if n == 100 { 1e-6 } else { 2e-4 };
        assert!((end - 0.56485418).abs() < tol, "{end}");
        let hb = periodic_csv(
            &bench,
            "hb",
            &deck,
            &["--probe", &probe, "--fund", "1g", "--harmonics", "15"],
        );
        assert!((shooting_fundamental(&pss, 1e9) - cell(&hb, 1, "amplitude")).abs() < 1e-5);
    }
}

#[test]
fn issue_2147_nport_with_mismatched_line_matches_ac() {
    use std::fmt::Write;
    let bench = Bench::new();
    // Two 50 ohm reference planes around a resistive T with a 0.2 pF shunt.
    let mut data = String::from("# HZ S RI R 50\n");
    for i in 0..=200 {
        let f = i as f64 * 1e8;
        let g = 1. / 60. + 1. / 80. + 1. / 90.;
        let b = std::f64::consts::TAU * f * 0.2e-12;
        write!(data, "{f}").unwrap();
        for (r, s) in [(80., 80.), (80., 90.), (90., 80.), (90., 90.)] {
            let k = 100. / (r * s * (g * g + b * b));
            let direct = if r == s { 1. - 100. / r } else { 0. };
            write!(data, " {} {}", direct + k * g, -k * b).unwrap();
        }
        data.push('\n');
    }
    fs::write(bench.0.join("two.s2p"), data).unwrap();
    for r in [25, 50, 75, 100, 1000, 10_000] {
        let deck = format!(
            "Passive line stub
V1 in 0 dc 0.5 sin(0.5 0.3 1g) ac 0.3
R1 in a 50
Y1 a 0 b 0 nport file=\"two.s2p\"
R2 b 0 75
T1 a 0 c 0 z0=50 td=20p
R9 c 0 {r}
.ac lin 1 1g 1g
.end"
        );
        let ac = success(bench.analysis("ac", "ac.sp", &deck, &["--probe", "v(b)"]));
        let hb = periodic_csv(
            &bench,
            "hb",
            &deck,
            &["--probe", "v(b)", "--fund", "1g", "--harmonics", "3"],
        );
        let peak = cell(&hb, 1, "amplitude");
        close(peak, cell(&ac, 0, "magnitude"));
        if r == 100 {
            assert!((peak - 0.0498252).abs() < 1e-7);
        }
    }
}

#[test]
fn issue_2148_idle_high_gain_buffer_keeps_the_driven_rc_solution() {
    let bench = Bench::new();
    let rc = "V1 in 0 sin(0 1 10meg)\nR1 in out 1k\nC1 out 0 10p";
    let deck = |drive, gain| {
        format!(
            "Reference buffer
{drive}
Vref ref 0 1
E1 e 0 ref buf {gain}
Re e buf 1k
Ce buf 0 1n
.tran 0.25n 1u
.end"
        )
    };
    let alone = periodic_csv(
        &bench,
        "pss",
        &deck("", 1e5),
        &["--probe", "v(buf)", "--period", "100n"],
    );
    for row in csv(&alone) {
        close(row[1], 1e5 / (1. + 1e5));
    }
    for method in ["be", "trbdf2"] {
        let opts = ["--probe", "v(out)", "--period", "100n", "--method", method];
        let reference = success(bench.analysis("pss", "control.sp", &deck(rc, 1e4), &opts));
        for gain in [3e4, 1e5, 1e6] {
            let out = periodic_csv(&bench, "pss", &deck(rc, gain), &opts);
            let actual = csv(&out);
            let expected = csv(&reference);
            assert_eq!(actual.len(), expected.len());
            for (a, b) in actual.iter().zip(expected) {
                close(a[1], b[1]);
            }
        }
    }
}

#[test]
fn issue_1510_hb_ranks_series_noise_on_promoted_branch_rows() {
    let bench = Bench::new();
    let deck = "* biased diode with rs = 1 ohm, 50 ohm load through an inductor
Vcc vcc 0 3
Vin in 0 SIN(0 10m 1meg)
R3 vcc a 1k
C2 in a 1n
D2 a 0 dm
L1 a out 1u
R2 out 0 50
.model dm d is=1e-14 rs=1
.tran 5n 5u
.end";
    let run = |extra: &[&str]| {
        let mut args = vec![
            "--fund",
            "1meg",
            "--harmonics",
            "5",
            "--probe",
            "v(out)",
            "--pnoise",
            "100k",
        ];
        args.extend(extra);
        success(bench.analysis("hb", "diode.sp", deck, &args))
    };
    let total = cell(&run(&[]), 0, "output_psd");
    assert!((total / 7.886e-19 - 1.).abs() < 1e-4);
    for (flags, power, rest) in [
        (["--top-k", "3"], "contributor_psd", "others_psd"),
        (["--group-by", "instance"], "group_psd", "residual_psd"),
    ] {
        let text = run(&flags);
        let mut sum = cell(&text, 0, rest);
        for (i, name) in ["r2", "r3", "d2"].iter().enumerate() {
            assert!(text
                .lines()
                .nth(i + 1)
                .unwrap()
                .contains(&format!("\"{name}\"")));
            sum += cell(&text, i, power);
        }
        assert!((sum / total - 1.).abs() < 1e-10);
    }
}

#[test]
fn hb_pnoise_floating_junctions_match_shooting_and_keep_attribution() {
    let bench = Bench::new();
    for (device, model, bias, resistance) in [
        ("q1", "npn(is=1e-14 bf=100 cje=1p cjc=1p)", "0.65", "1k"),
        ("j1", "njf(beta=1m cgs=1p cgd=1p)", "-1", "100"),
    ] {
        let deck = format!(
            "Floating junction charge
Vdd dd 0 5
Vin x 0 SIN({bias} 5m 1meg)
Rb x in 1k
R1 dd out 1k
Re e 0 {resistance}
{device} out in e dut
.model dut {model}
.hb 1meg 5
.tran 10n 1u"
        );
        let run = |cmd, args: &[&str]| success(bench.analysis(cmd, "junction.sp", &deck, args));
        let hb = run(
            "hb",
            &["--probe", "v(out)", "--pnoise", "100k", "--top-k", "4"],
        );
        let shooting = run(
            "pnoise",
            &["--period", "1u", "--frequency", "100k", "--probe", "v(out)"],
        );
        assert!(hb.contains(&format!("\"{device}\",0,")), "{hb}");
        let psd = cell(&hb, 0, "output_psd");
        // Shooting uses a separate integration mesh and noise projection.
        assert!((psd / cell(&shooting, 0, "output_psd") - 1.).abs() < 1e-5);
        // No KF. The solver's model path must give the same total as the
        // explicitly attributed white sources.
        let total = run(
            "hb",
            &["--probe", "v(out)", "--pnoise", "100k", "--flicker"],
        );
        close(psd / cell(&total, 0, "output_psd"), 1.);
    }
}

#[test]
fn white_pnoise_uses_local_resistor_temperature_and_silent_signed_links() {
    let bench = Bench::new();
    for temp in ["temp=47", "dtemp=20"] {
        let deck = format!(
            "Resistor noise
Vin in 0 SIN(0 1 1meg)
Rs in out 50
Rneg out 0 -500
Rshort extra out 0
Rx extra 0 1k
.subckt load a
R1 a 0 300 {temp}
.ends
X1 out load m=3
.tran 10n 1u
.hb 1meg 3"
        );
        let run = |cmd, args: &[&str]| success(bench.analysis(cmd, "resistor.sp", &deck, args));
        let hb = run(
            "hb",
            &["--probe", "v(out)", "--pnoise", "100k", "--top-k", "3"],
        );
        let shooting = run(
            "pnoise",
            &["--period", "1u", "--frequency", "100k", "--probe", "v(out)"],
        );
        // Only positive resistances emit. The negative shunt still loads
        // the circuit and the jumper puts Rx in parallel with the output.
        let g = 1. / 50. + 3. / 300. + 1. / 1000. - 1. / 500.;
        let expected = 4. * 1.380649e-23 * (300.15 * 0.021 + 320.15 * 0.01) / (g * g);
        assert!(hb.contains("\"x1.r1\",0,"));
        for table in [hb, shooting] {
            close(cell(&table, 0, "output_psd") / expected, 1.);
        }
    }
}

#[test]
fn hb_tline_rc_and_rlc_with_voltage_sources_match_linear_noise() {
    let bench = Bench::new();
    for (drive, load) in [
        ("Vin near 0 SIN(0 1 1meg)", "T1 near 0 out 0 z0=50 td=1n"),
        (
            "Vin in 0 SIN(0 1 1meg)\nRs in near 50",
            "T1 near 0 out 0 z0=50 td=1n",
        ),
        (
            "Vin in bias SIN(0 1 1meg)\nRbias bias 0 25\nRs in near 50",
            "T1 near 0 load 0 z0=50 td=1n\nRd load 0 100\nL1 load out 10n",
        ),
    ] {
        let deck = format!(
            "Reactive termination
{drive}
{load}
Cl out 0 10p
Rl out 0 50
.hb 1meg 3
.noise V(out) Vin lin 1 100k 100k"
        );
        let run = |cmd, args: &[&str]| success(bench.analysis(cmd, "line.sp", &deck, args));
        let hb = run("hb", &["--probe", "v(out)", "--pnoise", "100k"]);
        let linear = run("noise", &[]);
        close(
            cell(&hb, 0, "output_psd") / cell(&linear, 0, "output_psd"),
            1.,
        );
    }
}

#[test]
fn hb_constant_output_conductance_inside_a_pumped_behavioral_source() {
    let bench = Bench::new();
    let deck = "Square-law injection and a constant output shunt
Vin in 0 SIN(0 1 1meg)
B1 out 0 I=0.001*v(out)+0.001*v(in)*v(in)
C1 out 0 100p
.hb 1meg 5";
    let run = |deck, flags: &[&str]| bench.analysis("hb", "square.sp", deck, flags);
    let response = success(run(deck, &["--probe", "v(out)"]));
    close(cell(&response, 0, "amplitude"), -0.5);
    close(
        cell(&response, 2, "amplitude"),
        0.5 / 1_f64.hypot(std::f64::consts::TAU * 0.2),
    );
    let noise = success(run(deck, &["--probe", "v(out)", "--pnoise", "100k"]));
    assert_eq!(cell(&noise, 0, "output_psd"), 0.);
    let unstable = deck.replace("I=0.001", "I=-0.001");
    let err = run(&unstable, &["--probe", "v(out)"]);
    assert!(
        !err.status.success() && String::from_utf8_lossy(&err.stderr).contains("unstable orbit"),
        "{err:?}"
    );
}

#[test]
fn hb_native_floating_stiff_and_partly_constant_stamps_match_shooting() {
    let bench = Bench::new();
    for (library, bias, supply, load, model, instance) in [
        (
            "bsim4_ecl",
            0.8,
            1.8,
            "100",
            "bsim4_ecl type=1 rgatemod=2 rbodymod=1",
            "Rs s 0 200\nNmos out g s 0 dut w=1u l=0.5u",
        ),
        (
            "bsim4_ecl",
            0.8,
            1.8,
            "10k",
            "bsim4_ecl type=1 tnoimod=1",
            "Nmos out g 0 0 dut w=1u l=0.5u",
        ),
        (
            "mextram505",
            0.68,
            2.,
            "1k",
            "bjt505_va",
            "Nq out g 0 0 dut",
        ),
    ] {
        let path = crate::osdi_dir::osdi_dir().join(format!("osdi/{library}.osdi"));
        if !path.is_file() {
            eprintln!("skipping optional {model}, missing {}", path.display());
            continue;
        }
        let deck = format!(
            "Compact device
pre_osdi \"{}\"
.model dut {model}
Vdd dd 0 {supply}
Vin g 0 SIN({bias} 1m 1meg)
R1 dd out {load}
{instance}
.tran 10n 1u
.hb 1meg 5",
            path.to_string_lossy().replace('\\', "/")
        );
        let hb = success(bench.analysis("hb", "native.sp", &deck, &["--probe", "v(out)"]));
        let pss = csv(&success(bench.analysis(
            "pss",
            "native.sp",
            &deck,
            &["--probe", "v(out)", "--period", "1u"],
        )));
        // Shooting includes both endpoints. Project a single period onto
        // the first harmonic, comparing peak amplitudes to 1 ppm.
        let n = pss.len() - 1;
        let (mut real, mut imag) = (0., 0.);
        for row in &pss[..n] {
            let (sin, cos) = (std::f64::consts::TAU * 1e6 * row[0]).sin_cos();
            real += row[1] * cos;
            imag += row[1] * sin;
        }
        let reference = 2. * real.hypot(imag) / n as f64;
        let result = cell(&hb, 1, "amplitude");
        assert!(
            reference > 0. && (result / reference - 1.).abs() < 1e-6,
            "{model}: {result} vs {reference}"
        );
    }
}

fn periodic_osdi(b: &Bench) {
    native::compile(
        &PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/suite_l5_core/periodic_resistor.c"),
        &b.0.join("periodic.osdi"),
        &[],
    );
}

#[test]
fn soa_checks_a_narrow_osdi_pulse_between_steps() {
    let b = Bench::new();
    periodic_osdi(&b);
    let deck = "narrow current pulse
V1 s 0 1
Rs s a 1k
N1 a 0 pm
.model pm pulse r=1e12
.assert v(a) 2
.tran 100n 100u
.end";
    let out = b.analysis("soa", "pulse.sp", deck, &["--osdi", "periodic.osdi"]);
    let text = String::from_utf8(out.stdout).unwrap();
    assert_eq!(out.status.code(), Some(1), "{text}");
    assert!(text.contains(r#""violated":true"#), "{text}");
    assert!(json::parse(&text)["peak_abs"].number() > 5.9, "{text}");
}

#[test]
fn hb_checks_an_osdi_voltage_window_off_the_newton_grid() {
    let b = Bench::new();
    periodic_osdi(&b);
    let deck = "narrow voltage window
Vs i 0 SIN(0 1 1meg)
Ro o 0 1k
N1 i o mo
.model mo window r=1k
.end";
    let out = b.analysis(
        "hb",
        "window.sp",
        deck,
        &[
            "--osdi",
            "periodic.osdi",
            "--fund",
            "1meg",
            "--harmonics",
            "7",
            "--probe",
            "v(o)",
        ],
    );
    let msg = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(4), "{msg}");
    assert!(msg.contains("harmonic truncation at K=7"), "{msg}");
}

#[test]
fn fixed_clock_keeps_the_cycle_with_an_osdi_pulse() {
    let b = Bench::new();
    periodic_osdi(&b);
    let deck = "clocked pulse
V1 s 0 1
Vc c 0 PULSE(0 1 0 20n 20n 460n 1u)
Rc c a 1meg
Rs s a 1k
N1 a 0 pm
.model pm pulse r=1e12
.tran 20n 100u
.end";
    let run = |extra: &[&str]| {
        let mut args = vec![
            "--osdi",
            "periodic.osdi",
            "--probe",
            "v(a)",
            "--fixed-clock",
            "1u",
        ];
        args.extend_from_slice(extra);
        success(b.analysis("sim", "clock.sp", deck, &args))
    };
    let exact = run(&["--max-skip-cycles", "1"]);
    assert!(cell(&exact, 66, "max_v") > 4.);
    let normal = run(&[]);
    assert_eq!(normal.lines().count(), exact.lines().count());
    assert_eq!(normal, exact);
}

#[test]
fn pss_checks_osdi_forcing_even_when_the_initial_stamp_is_constant() {
    let b = Bench::new();
    periodic_osdi(&b);
    // The conductance starts oscillating after 100 ns, beyond setup probes.
    let deck = "delayed conductance
V1 s 0 SIN(0 1 2meg)
R1 s a 1k
N1 a 0 mm
.model mm smooth r=1k
.tran 5n 2u
.end";
    let out = b.analysis(
        "pss",
        "late.sp",
        deck,
        &[
            "--osdi",
            "periodic.osdi",
            "--period",
            "0.5u",
            "--probe",
            "v(a)",
        ],
    );
    let msg = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(4), "{msg}");
    assert!(msg.contains("prescribed forcing does not repeat"), "{msg}");
}

#[test]
fn pss_rejects_event_latched_osdi_state() -> zams_cli::test_support::Result<()> {
    let b = Bench::new();
    // The second descriptor latches a transition on accept. Speculative
    // evaluations alone see the same resistor at every probe point.
    native::compile(
        &PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../zams-osdi/tests/osdi_mock/mock_compat.c"),
        &b.0.join("latch.osdi"),
        &["-DSTRIDE=400", "-DNO_NOISE", "-DCONTRACT"],
    );
    let deck = "event-latched resistor
V1 in 0 DC 1 AC 1 SIN(1 0.1 1meg)
R1 in o 1k
C1 o 0 20p
N1 o 0 m
.model m resistor_2
.control
pre_osdi ./latch.osdi
.endc
.tran 5n 2u
.end";
    for mode in ["pss", "pac", "pnoise"] {
        let mut args = vec!["--period", "1u", "--probe", "v(o)"];
        if mode != "pss" {
            args.extend(["--frequency", "10k"]);
        }
        let out = b.analysis(mode, "latch.sp", deck, &args);
        let msg = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(4), "{mode}: {msg}");
        assert!(
            msg.contains("requires smooth deterministic memoryless"),
            "{mode}: {msg}"
        );
    }

    // The circuit also guards callbacks, so check the device verdict itself.
    let loaded =
        zams_cli::test_support::deck::load_deck(&b.0.join("latch.sp"), &Default::default())?;
    let arena = loaded.circuit()?.osdi_probe_arena(0)?;
    assert!(arena.num_states() > 0 && arena.has_events() && arena.has_accept());
    let report = arena.purity_report();
    assert!(report.repeatable && report.snapshot_replays && report.limiter_replays);
    assert!(!report.unlimited_memoryless);
    Ok(())
}

#[test]
fn pss_accepts_a_repeating_osdi_tone() {
    let b = Bench::new();
    periodic_osdi(&b);
    let deck = "periodic current
V1 s 0 1
R1 s a 1k
N1 a 0 mm
.model mm tone r=1k
.tran 5n 2u
.end";
    let text = success(b.analysis(
        "pss",
        "tone.sp",
        deck,
        &[
            "--osdi",
            "periodic.osdi",
            "--period",
            "1u",
            "--probe",
            "v(a)",
        ],
    ));
    let values = csv(&text);
    for row in values {
        close(
            row[1],
            0.5 * (1. - (std::f64::consts::TAU * 1e6 * row[0]).sin()),
        );
    }
}

#[test]
fn hb_delayed_osdi_stamps_require_time_domain_shooting() {
    let b = Bench::new();
    periodic_osdi(&b);
    let deck = "chopper divider
V1 s 0 DC 1 SIN(1 0.1 1meg) AC 1
R1 s a 1k
N1 a 0 mm
.model mm chop r=1000
.tran 5n 2u
.end";
    let common = ["--osdi", "periodic.osdi", "--probe", "v(a)"];
    for model in ["chop", "smooth"] {
        for mode in [
            &[][..],
            &["--pac", "--source", "v1", "--frequency", "1k"],
            &["--pnoise", "--frequency", "1k"],
        ] {
            let mut args = common.to_vec();
            args.extend(["--fund", "1meg", "--harmonics", "9"]);
            args.extend(mode);
            let out = b.analysis(
                "hb",
                "d.sp",
                &deck.replace("mm chop", &format!("mm {model}")),
                &args,
            );
            let msg = String::from_utf8_lossy(&out.stderr);
            assert_eq!(out.status.code(), Some(4), "{msg}");
            assert!(msg.contains("requires memoryless OSDI"), "{msg}");
        }
    }
    // A half-period in each state gives mean gain (1/2 + 1/4)/2.
    let mut args = common.to_vec();
    args.extend(["--period", "1u", "--frequency", "1k"]);
    let mut pac = args.clone();
    pac.extend(["--pac", "--source", "v1"]);
    let gain = success(b.analysis("pss", "d.sp", deck, &pac));
    assert!((cell(&gain, 0, "real") - 0.375).abs() < 0.001);
    args.push("--pnoise");
    let noise = success(b.analysis("pss", "d.sp", deck, &args));
    assert!((cell(&noise, 0, "output_psd") / 2.590e-18 - 1.).abs() < 0.002);
}

#[test]
fn osdi_rankings_keep_hierarchical_devices_noise_sources_and_sidebands() {
    let b = Bench::new();
    periodic_osdi(&b);
    let cells = "parallel cells
.model rb vres r=1k
.model rc vres r=2k
V1 in 0 DC 1 AC 1
X1 in o 0 stage
X2 in o 0 stage
N9 o 0 rc
.subckt stage a b c
Rs a b 3k
N1 b c rb
.ends
.end";
    let noise = success(b.analysis(
        "noise",
        "cells.sp",
        cells,
        &[
            "--osdi",
            "periodic.osdi",
            "--probe",
            "v(o)",
            "--source",
            "V1",
            "--start",
            "1k",
            "--stop",
            "1k",
            "--points",
            "1",
            "--top-k",
            "5",
        ],
    ));
    assert!(!noise.contains("osdi["));
    for (i, label) in [
        "x1.n1.idid[0]",
        "x2.n1.idid[0]",
        "n9.idid[0]",
        "x1.rs",
        "x2.rs",
    ]
    .iter()
    .enumerate()
    {
        assert!(noise.lines().nth(i + 1).unwrap().contains(label), "{noise}");
    }
    let z = 1. / (2. / 3000. + 2. / 1000. + 1. / 2000.);
    let psd = 4. * 1.380649e-23 * 300.15 / 1000. * z * z;
    assert!((cell(&noise, 0, "source_psd") / psd - 1.).abs() < 1e-10);
    let osc = "LC oscillator
Vdd dd 0 1
Lt dd q 10n
Rq q p 0.5
Ct p 0 6.2p
Xneg p dd cell
.subckt cell a b
N1 a b mg
N2 a b mr
.ends
.model mg gneg
.model mr vres r=200
.ic v(p)=1.1
.tran 5p 60n
.end";
    let ranked = success(b.analysis(
        "hb",
        "osc.sp",
        osc,
        &[
            "--osdi",
            "periodic.osdi",
            "--autonomous",
            "--pnoise",
            "1meg",
            "--probe",
            "v(p)",
            "--fund",
            "6.39e8",
            "--harmonics",
            "15",
            "--top-k",
            "4",
        ],
    ));
    for label in ["xneg.n1", "xneg.n2"] {
        for band in [-1, 1] {
            assert!(
                ranked.contains(&format!("\"{label}.idid[0]\",\"white\",{band},")),
                "{ranked}"
            );
        }
    }
}

#[test]
fn hb_off_bsim4_series_switch_preserves_the_small_drive() {
    let b = Bench::new();
    for (gate, drive) in [("0", 0.05), ("0.1m", 0.05), ("0", 1e-6)] {
        let deck = format!(
            "off switch
V1 in 0 SIN(.9 {drive} 1meg)
Vg g 0 {gate}
R1 in d 50
M1 d g s 0 mn w=10u l=.18u
R2 s 0 50
.model mn nmos(level=54 vth0=.5)
.tran 2n 1u 0 2n
.end"
        );
        let run = |n| {
            success(b.analysis(
                "hb",
                "sw.sp",
                &deck,
                &["--fund", "1meg", "--probe", "v(d)", "--threads", n],
            ))
        };
        let one = run("1");
        assert_eq!(one, run("4"));
        assert!((cell(&one, 1, "amplitude") / drive - 1.).abs() < 1e-8);
    }
}

#[test]
fn autonomous_bsim4_ring_with_internal_nodes_converges_across_start_meshes() {
    let b = Bench::new();
    let path = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    for (step, external) in [
        ("0.9p", false),
        ("1p", false),
        ("1.7p", false),
        ("1.2p", true),
    ] {
        let mut args = vec!["--autonomous", "--probe", "v(n0)", "--start", "2n"];
        let nmos = if external {
            if !path.is_file() {
                eprintln!("skipping optional model, missing {}", path.display());
                continue;
            }
            args.extend(["--osdi", path.to_str().unwrap()]);
            "tnoimod=1"
        } else {
            ""
        };
        let deck = format!(
            "ring
.model mn nmos level=54 {nmos}
.model mp pmos level=54 vth0=-1 tnoimod=1
Vdd vdd 0 1.8
.subckt inv a y vdd
Mn y a 0 0 mn w=1u l=.15u
Mp y a vdd vdd mp w=2u l=.15u
C y 0 5f
.ends
X0 n0 n1 vdd inv
X1 n1 n2 vdd inv
X2 n2 n3 vdd inv
X3 n3 n4 vdd inv
X4 n4 n0 vdd inv
.ic v(n0)=0
.tran {step} 6n
.end"
        );
        let out = b.analysis("pss", "ring.sp", &deck, &args);
        let log = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{step}: {log}");
        let period = log
            .split_whitespace()
            .find_map(|s| s.strip_prefix("period_s="))
            .unwrap()
            .parse::<f64>()
            .unwrap();
        // ngspice-47, 0.2 ps transient, reltol=1e-5.
        assert!((period / 6.85901e-10 - 1.).abs() < 1e-4, "{step}: {log}");
    }
}

#[test]
fn stiff_bsim4_stb_sensitivities_agree_with_rebiased_values_and_mismatch() {
    let path = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !path.is_file() {
        eprintln!("skipping optional model, missing {}", path.display());
        return;
    }
    let b = Bench::new();
    let osdi = path.to_str().unwrap();
    let deck = |rf: &str| {
        format!(
            "common source
.param rf={rf}
.model nm nmos level=54 vth0=.5 tnoimod=1
Vdd vdd 0 1.8
RL vdd out 10k
M1 out g 0 0 nm w=10u l=.5u
CL out 0 1p
Vpr out fb 0
RF fb g {{rf}}
CG g 0 100f
.stb Vpr dec 20 10k 10g
.end"
        )
    };
    let sens = |rf, values| {
        let mut args = vec![
            "--design",
            "rf",
            "--analysis",
            "stb",
            "--probe",
            "pm;ugbw",
            "--osdi",
            osdi,
        ];
        if values {
            args.push("--values");
        }
        json::parse(&success(b.analysis("sens", "a.sp", &deck(rf), &args)))
    };
    let report = sens("100k", false);
    let column = &report["payload"]["parameters"].array()[0];
    assert_eq!(column["method"].string(), "adjoint");
    let (minus, plus) = (sens("99.9k", true), sens("100.1k", true));
    let csv = success(b.analysis(
        "stbmatch",
        "m.sp",
        &deck("agauss(100k,1k,1)"),
        &["--osdi", osdi],
    ));
    for (i, reference) in [1.1042e-4, -236.39].into_iter().enumerate() {
        let derivative = column["derivatives"].at(i);
        let fd = (plus["payload"]["values"].at(i) - minus["payload"]["values"].at(i)) / 200.;
        assert!((derivative / reference - 1.).abs() < 1e-4);
        assert!((derivative / fd - 1.).abs() < 1e-4);
        assert!((cell(&csv, 1 - i, "sensitivity") / (1000. * derivative) - 1.).abs() < 1e-10);
    }
}

#[test]
fn stb_mismatch_skips_the_transmission_zero_of_a_lossless_series_lc() {
    let b = Bench::new();
    let deck = "regulator with lossless capacitor ESL
.param rl=agauss(100,3,3)
Vref ref 0 0 ac 0
G1 0 e ref fb 1m
Re e 0 1meg
Ce e 0 1n
Rg e g 1k
Cg g 0 20p
G2 0 out g 0 1m
RL out 0 {rl}
CO out c1 1u
LO c1 0 1n
Vpr out fb 0
.stb Vpr dec 50 100 1g
.end";
    let run = |src: &str, threads: &str| {
        success(b.analysis("stbmatch", "loop.sp", src, &["--threads", threads]))
    };
    let full = run(deck, "1");
    assert_eq!(full, run(deck, "4"));
    // Both physical crossings precede the 5.03 MHz transmission zero.
    assert_eq!(full, run(&deck.replace("1g\n", "1meg\n"), "1"));
    for band in [
        "dec 50 1meg 10meg",
        "lin 3 5032920.210448704 5032922.210448704",
    ] {
        let stop_band = run(&deck.replace("dec 50 100 1g", band), "1");
        assert!(stop_band.contains("\"gain_margin_db\",,,"), "{stop_band}");
    }
    for (row, nominal, sigma) in [
        (0, 4856.59949, 2.47626),
        (1, 19.95030, 0.17915),
        (2, 55.13807, 0.07912),
    ] {
        assert!((cell(&full, row, "nominal") - nominal).abs() < 1e-5);
        assert!((cell(&full, row, "sigma") - sigma).abs() < 1e-5);
    }
}

#[test]
fn stiff_stb_crossing_preserves_the_ideal_transconductor_margins() {
    // All current through the ideal transconductor must pass through Rint.
    // The series resistance changes conditioning but leaves T unchanged.
    let b = Bench::new();
    let deck = "stiff feedback
.param rf=100k
Vdd vdd 0 1.8
RL vdd out 10k
Rint out d .0005
Gm d 0 g 0 .002
CL out 0 1p
Vpr out fb 0
RF fb g {rf}
CG g 0 100f
.stb Vpr dec 20 10k 10g
.end";
    let run = |s| {
        let r = json::parse(&success(b.analysis(
            "sens",
            "amp.sp",
            s,
            &["--design", "rf", "--analysis", "stb", "--probe", "pm;ugbw"],
        )));
        let v = &r["payload"]["values"];
        let d = &r["payload"]["parameters"].array()[0]["derivatives"];
        [v.at(0), v.at(1), d.at(0), d.at(1)]
    };
    let direct = deck.replace("Rint out d .0005\nGm d", "Gm out");
    let ideal = run(&direct);
    for (stiff, reference) in run(deck).into_iter().zip(ideal) {
        assert!((stiff / reference - 1.).abs() < 1e-6);
    }
}

#[test]
fn nport_extrapolation_warns_on_sweeps_and_retained_harmonics() {
    let bench = Bench::new();
    fs::write(bench.0.join("limit.s1p"), "# GHz S RI R 50\n0 0 0\n2 0 0\n").unwrap();
    let load = "measured load\nYlimit a 0 nport file=\"limit.s1p\"";
    let drive = format!("{load}\nV1 s 0 AC 1 SIN(0 1 1g)\nRs s a 50\n.ac lin 2 2g 3g\n.noise v(a) V1 lin 2 2g 3g\n.end");
    let ports = format!("{load}\nP1 a 0\n.sp lin 2 2g 3g\n.end");
    for (mode, deck, flags) in [
        ("ac", &drive, &["--probe", "v(a)"][..]),
        ("sp", &ports, &[]),
        ("noise", &drive, &[]),
        (
            "hb",
            &drive,
            &["--fund", "1g", "--harmonics", "3", "--probe", "v(a)"],
        ),
    ] {
        let run = |extra: &[&str]| bench.analysis(mode, "load.sp", deck, &[flags, extra].concat());
        let out = run(&[]);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(
            out.status.success() && err.contains("warning:"),
            "{mode}: {out:?}"
        );
        let report = json::parse(&success(run(&["--json"])));
        let warnings = report["diagnostics"].array();
        assert_eq!(warnings.len(), 1, "{mode}");
        let w = &warnings[0];
        assert_eq!(w["code"].string(), "NPORT_OUT_OF_BAND");
        assert_eq!(w["severity"].string(), "warning");
        for part in ["ylimit", "limit.s1p", "3e9 Hz", "fmax 2e9 Hz"] {
            assert!(err.contains(part), "{err}");
            assert!(w["message"].string().contains(part));
        }
    }
    // A CLI override can bring a deck's sweep back to the measured edge.
    let out = bench.analysis(
        "ac",
        "load.sp",
        &drive,
        &["--probe", "v(a)", "--start", "2g", "--json"],
    );
    assert!(json::parse(&success(out))["diagnostics"].array().is_empty());
}

#[test]
fn nport_pnoise_checks_the_highest_offset_sideband() {
    let bench = Bench::new();
    fs::write(
        bench.0.join("limit.s1p"),
        "# GHz S RI R 50\n0 0 0\n3.05 0 0\n",
    )
    .unwrap();
    let deck = "measured load
Ylimit a 0 nport file=\"limit.s1p\"
I1 0 a SIN(0 1u 1g)
R1 a 0 50
.end";
    let run = |tones: &[&str], offsets| {
        let args = [
            "--harmonics",
            "3",
            "--probe",
            "v(a)",
            "--pnoise",
            offsets,
            "--json",
        ];
        bench.analysis("hb", "load.sp", deck, &[tones, &args].concat())
    };
    let single = |offsets| json::parse(&success(run(&["--fund", "1g"], offsets)));
    assert!(single("50meg")["diagnostics"].array().is_empty());
    let report = single("100meg,10meg");
    let warnings = report["diagnostics"].array();
    assert_eq!(warnings.len(), 1);
    assert_eq!(warnings[0]["code"].string(), "NPORT_OUT_OF_BAND");
    let message = warnings[0]["message"].string();
    assert!(
        message.contains("3.1e9 Hz") && message.contains("fmax 3.05e9 Hz"),
        "{message}"
    );

    // The QP solver also checks the order-five certification grid. Keep
    // that grid in band so only the translated order-three bin exceeds it.
    fs::write(bench.0.join("limit.s1p"), "# GHz S RI R 50\n0 0 0\n5 0 0\n").unwrap();
    let qp = run(&["--tones", "1g,0.87g"], "2.013g,10meg");
    assert_eq!(qp.status.code(), Some(3));
    let report = json::parse(std::str::from_utf8(&qp.stdout).unwrap());
    assert!(report["diagnostics"]
        .array()
        .iter()
        .any(|d| d["code"].string() == "NPORT_OUT_OF_BAND"
            && d["message"].string().contains("5.013e9 Hz")));
}

#[test]
fn issue_1508_nport_resolves_milliohm_supply_impedance() {
    use zams_solve::Complex64 as Z;
    let bench = Bench::new();
    let impedance = |hz: f64| {
        let w = std::f64::consts::TAU * hz;
        let one = Z::new(1., 0.);
        let mut y = one / Z::new(1e-3, w * 20e-9);
        if w > 0. {
            for (r, l, c) in [
                (10e-3, 3e-9, 330e-6),
                (1.25e-3, 0.125e-9, 40e-6),
                (1e-3, 0.03e-9, 1e-6),
            ] {
                y += one / Z::new(r, w * l - 1. / (w * c));
            }
        }
        one / y
    };
    for reference in [50., 0.1] {
        let mut data = format!("# HZ S RI R {reference}\n");
        let z0 = Z::new(reference, 0.);
        for hz in std::iter::once(0.).chain((0..=150).map(|i| 10f64.powf(3. + i as f64 / 30.))) {
            let z = impedance(hz);
            let s = (z - z0) / (z + z0);
            data.push_str(&format!("{hz} {} {}\n", s.re, s.im));
        }
        fs::write(bench.0.join("supply.s1p"), data).unwrap();
        let deck = "supply\nI1 0 a dc 0 ac 1\nY1 a 0 nport file=\"supply.s1p\"\n.ac dec 1 10k 100meg\n.end";
        let rows = csv(&success(bench.analysis(
            "ac",
            "z.sp",
            deck,
            &["--probe", "v(a)"],
        )));
        assert_eq!(rows.len(), 5);
        for row in rows {
            let expected = impedance(row[0]);
            let error = (Z::new(row[1], row[2]) - expected).abs() / expected.abs();
            assert!(error < 0.01, "Z0={reference} row={row:?} error={error}");
        }
    }
}

#[test]
fn issue_1626_spectre_port_noise_temperature_is_independent_of_ambient() {
    let b = Bench::new();
    for (ambient, setting, kelvin) in [
        (125., "", 290.),
        (-40., "", 290.),
        (125., "noisetemp=16.85", 290.),
        (125., "noisetemp=tc", 233.15),
        (125., "noisetemp=tc noisy=0", 0.),
    ] {
        let circuit = format!(
            "simulator lang=spectre
parameters tc=-40
o options temp={ambient} tnom=27
p1 (a 0) port r=50 num=1 {setting}
r1 (a b) resistor r=50
r2 (b 0) resistor r=1M"
        );
        let t = ambient + 273.15;
        let expected = 4. * 1.380649e-23 * (50. * (kelvin + t) + 100_f64.powi(2) * t / 1e6)
            / 1.0001_f64.powi(2);
        for (cmd, cards) in [
            ("noise", "n1 (b 0) noise freq=1k iprobe=p1"),
            (
                "hb",
                "vlo (l 0) vsource type=sine ampl=1 freq=1M
rl (l 0) resistor r=1k
h1 hb fund=1M harms=2
n1 (b 0) hbnoise start=1k stop=1k lin=1 maxsideband=0",
            ),
        ] {
            let text = success(b.analysis(cmd, "noise.scs", &format!("{circuit}\n{cards}"), &[]));
            close(cell(&text, 0, "output_psd") / expected, 1.);
            if cmd == "hb" {
                close(cell(&text, 0, "half_band_psd") / expected, 1.);
            }
        }
    }
}

#[test]
fn issue_1689_conversion_rejects_unresolved_mixer_harmonics() {
    let bench = Bench::new();
    let single = include_str!("../../../../tests/fixtures/issues/1050/mix.sp")
        .replace("Rn x", "Irf 0 x dc 0 ac 1m\nRn x");
    let two = "two-tone conversion at (3,3)
V1 a 0 sin(0 1 100meg)
V2 b 0 sin(0 1 137meg)
Irf 0 x dc 0 ac 1m
Rn x 0 1k
B1 out 0 V=v(x)*(1+(3*v(a)-4*v(a)^3)*(3*v(b)-4*v(b)^3))
.end";
    for (deck, tones, low, high) in [
        (single.as_str(), ["--fund", "100meg"], "14", "15"),
        (two, ["--tones", "100meg,137meg"], "5", "6"),
    ] {
        for mode in ["--pac", "--pxf"] {
            let run = |order| {
                bench.analysis(
                    "hb",
                    "mix.sp",
                    deck,
                    &[
                        tones[0],
                        tones[1],
                        "--probe",
                        "v(out)",
                        mode,
                        "10meg",
                        "--source",
                        "Irf",
                        "--harmonics",
                        order,
                    ],
                )
            };
            let rejected = run(low);
            let error = String::from_utf8_lossy(&rejected.stderr);
            assert!(
                !rejected.status.success() && rejected.stdout.is_empty(),
                "{mode} K={low} silently dropped conversion"
            );
            assert!(
                error.contains("conversion energy") && error.contains("harmonic"),
                "{error}"
            );
            success(run(high));
        }
    }
}

#[test]
fn issue_1690_measured_tank_jitter_is_independent_of_reference() {
    use zams_solve::Complex64 as Z;
    let bench = Bench::new();
    let deck = "tank with a weakly coupled bias filter
Yt a 0 nport file=\"tank.s1p\"
B1 a 0 I=-3.6m*tanh(v(a))
Rl a 0 4k
Rb b 0 1k
Cb b 0 1p
B2 a 0 I=1e-7*v(b)*v(a)
.end";
    let args = [
        "--autonomous",
        "--fund",
        "1.12g",
        "--harmonics",
        "15",
        "--probe",
        "v(a)",
        "--pnoise",
        "10k,10meg",
    ];
    for z0 in [5., 50., 500.] {
        let mut data = format!("# HZ S RI R {z0}\n");
        let g = Z::new(1. / z0, 0.);
        for k in 0..=800 {
            let f = k as f64 * 50e6;
            let w = std::f64::consts::TAU * f;
            let y = Z::new(1., 0.) / Z::new(3., w * 5e-9) + Z::new(0., w * 4e-12);
            let s = (g - y) / (g + y);
            data.push_str(&format!("{f} {} {}\n", s.re, s.im));
        }
        fs::write(bench.0.join("tank.s1p"), data).unwrap();
        let text = success(bench.analysis("hb", "z.sp", deck, &args));
        let f0 = cell(&text, 0, "f0_hz");
        let c = cell(&text, 0, "diffusion_s");
        let sigma = cell(&text, 0, "sigma_dT_s");
        assert!((sigma / (c / f0).sqrt() - 1.).abs() < 1e-4, "{z0}: {text}");
        assert!((sigma / 2.7909e-15 - 1.).abs() < 1e-4);
        assert!((cell(&text, 1, "l_dbc_per_hz") + 159.594).abs() < 0.002);
    }
}

#[test]
fn issue_1720_filtered_bias_noise_in_osc_and_event_shooting() {
    let b = Bench::new();
    let rc = include_str!("../../../../tests/fixtures/issues/883/vco.sp");
    let choke = include_str!("../../../../tests/fixtures/issues/883/choke.sp");
    for (deck, expected) in [(rc, -154.21), (choke, -145.75)] {
        let text = success(b.analysis(
            "osc",
            "tune.sp",
            deck,
            &[
                "--probe",
                "v(a)",
                "--sens",
                "Vtune",
                "--frequency",
                "10k",
                "--json",
            ],
        ));
        let doc = json::parse(&text);
        let db = doc["summary"]["phase_noise"].array()[0]["l_dbc_per_hz"].number();
        assert!((db - expected).abs() < 0.05, "{text}");
        if deck == rc {
            assert!((doc["summary"]["sigma_dT_s"].number() / 1.674e-14 - 1.).abs() < 0.02);
        }
    }

    // The 1.6 Hz charging-current pole suppresses Rx noise by 76 dB at 10 kHz.
    let deck = "relaxation oscillator with a filtered charging current
Vb t 0 1
Rx t x 1meg
Cx x 0 100n
G1 0 c x 0 1m
Rc c 0 100k
C1 c 0 1n
S1 c 0 c 0 sm
.model sm sw vt=0.5 vh=0.2 ron=50 roff=1e9
.options method=trbdf2
.tran 2n 20u uic
.ic v(x)=1 v(c)=0
.end";
    let level = |deck: &str| {
        let text = success(b.analysis(
            "pnoise",
            "event.sp",
            deck,
            &[
                "--autonomous",
                "--poincare",
                "--period",
                "0.45u",
                "--frequency",
                "10k",
            ],
        ));
        cell(&text, 0, "l_dbc_per_hz")
    };
    let quiet = level(&deck.replace("1meg", "1meg noisy=0"));
    let noisy = level(deck);
    assert!((quiet + 137.17).abs() < 0.05, "{quiet}");
    assert!((noisy - quiet).abs() < 0.01, "{noisy} vs {quiet}");
}

#[test]
fn issue_1722_fast_relaxation_keeps_the_shooting_timing_weights() {
    let b = Bench::new();
    for (trip, capacitance, expected_db) in [
        ("0.15", "1p", -80.47),
        ("0.09", "0.3p", -78.94),
        ("0.3", "1p", -80.39),
    ] {
        let deck = format!(
            "asymmetric relaxation
R1 v w 10k
C1 w 0 1n
Rg w g 100k
Cg g 0 {capacitance}
B1 0 v I=1e-3*0.5*(1-tanh(20*(v(g)-{trip}-0.4*v(v))))
Ro v 0 1k
Cf v 0 50p
.ic v(w)=0
.tran 4n 200u
.end"
        );
        let text = success(b.analysis(
            "pnoise",
            "asym.sp",
            &deck,
            &[
                "--autonomous",
                "--probe",
                "v(v)",
                "--frequency",
                "1,100,1k",
                "--top-k",
                "0",
            ],
        ));
        let f0 = cell(&text, 0, "f0_hz");
        let c = cell(&text, 0, "diffusion_s");
        for (i, offset) in [1., 100., 1e3].into_iter().enumerate() {
            let from_diffusion = 10. * (c * (f0 / offset).powi(2)).log10();
            assert!(
                (cell(&text, i, "l_dbc_per_hz") - from_diffusion).abs() < 0.01,
                "{text}"
            );
        }
        assert!((cell(&text, 2, "l_dbc_per_hz") - expected_db).abs() < 0.03);
        assert!((cell(&text, 0, "sigma_dT_s") / (c / f0).sqrt() - 1.).abs() < 1e-6);
    }
}

#[test]
fn issue_1567_coupled_lc_pi_sections_round_trip_through_touchstone() {
    let b = Bench::new();
    let deck = "coupled LC pair
P1 a0 0 port=1 z0=50 dc=0
P2 b0 0 port=2 z0=50 dc=0
P3 a2 0 port=3 z0=50 dc=0
P4 b2 0 port=4 z0=50 dc=0
Ca0 a0 0 50f
Cb0 b0 0 50f
Cc0 a0 b0 10f
La1 a0 xa1 250p
Ra1 xa1 a1 .5
Lb1 b0 xb1 250p
Rb1 xb1 b1 .5
K1 La1 Lb1 .2
Ca1 a1 0 100f
Cb1 b1 0 100f
Cc1 a1 b1 20f
La2 a1 xa2 250p
Ra2 xa2 a2 .5
Lb2 b1 xb2 250p
Rb2 xb2 b2 .5
K2 La2 Lb2 .2
Ca2 a2 0 50f
Cb2 b2 0 50f
Cc2 a2 b2 10f
.end";
    let sweep = [
        "--start", "0.1g", "--stop", "10g", "--points", "100", "--scale", "lin",
    ];
    let reference = csv(&success(b.run(
        "lc.sp",
        deck,
        &[&sweep[..], &["--touchstone", "lc.s4p"]].concat(),
    )));
    let fitted = format!(
        "fitted pair\n{}\nY1 a0 0 b0 0 a2 0 b2 0 nport file=\"lc.s4p\"\n.end",
        deck.lines().skip(1).take(4).collect::<Vec<_>>().join("\n")
    );
    let actual = csv(&success(b.run("fit.sp", &fitted, &sweep)));
    assert_eq!(actual.len(), 100);
    // Include the weak cross-coupling paths and held-out frequencies.
    for column in (1..33).step_by(2) {
        let mut error = 0.;
        let mut power = 0.;
        for (row, want) in actual.iter().zip(&reference) {
            assert_eq!(row[0], want[0]);
            for i in [column, column + 1] {
                error += (row[i] - want[i]).powi(2);
                power += want[i].powi(2);
            }
        }
        assert!(error < 1e-6 * power, "column {column}: {error} / {power}");
    }
}

#[test]
fn issue_1560_uic_starts_bsim4_with_private_body_or_gate_nodes() {
    let path = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
    if !path.is_file() {
        eprintln!("skipping optional model, missing {}", path.display());
        return;
    }
    let b = Bench::new();
    for network in ["rbodymod=1", "rgatemod=2"] {
        let deck = format!(
            "inverter
.model n nmos level=54 {network}
.model p pmos level=54 {network}
Vd v 0 1.8
Vg g 0 0
M1 o g 0 0 n W=2u L=.18u
M2 o g v v p W=4u L=.18u
C1 o 0 20f
.tran 10p 1n uic
.end"
        );
        let run = |threads| {
            success(b.analysis(
                "sim",
                "inv.sp",
                &deck,
                &[
                    "--osdi",
                    path.to_str().unwrap(),
                    "--probe",
                    "v(o)",
                    "--threads",
                    threads,
                ],
            ))
        };
        let one = run("1");
        for threads in ["4", "8"] {
            assert_eq!(one, run(threads));
        }
        let rows = csv(&one);
        let last = rows.last().unwrap();
        assert_eq!(last[0], 1e-9);
        assert!((last[1] - 1.8).abs() < 1e-6, "{network} {last:?}");
        // A supply step must still transfer charge to a floating plate.
        // Precharging at 1.8 V would leave sense at zero instead of 0.9 V.
        let path = path.to_str().unwrap();
        let args = ["--osdi", path, "--probe", "v(sense)"];
        let coupled = deck.replace(".tran", "Cg sense 0 1p\nRbleed sense 0 1meg\n.tran");
        let plate = coupled.replace(".tran", "Cx v sense 1p\n.tran");
        let expected = 0.9 * (-1e-9_f64 / 2e-6).exp();
        let check = |deck: &str, flags: &[&str]| {
            let trace = success(b.analysis("sim", "coupled.sp", deck, flags));
            let sense = csv(&trace).last().unwrap()[1];
            assert!((sense - expected).abs() < 1e-8, "{network} {sense}");
        };
        check(&plate, &args);
        // A nonzero event slot is a private coefficient, not a node IC.
        fs::write(
            b.0.join("plate.va"),
            "module m(inout electrical sense,v);
real c;
analog begin
  @(initial_step) c=1p;
  I(sense,v)<+ddt(c*V(sense,v));
end
endmodule",
        )
        .unwrap();
        check(
            &coupled,
            &[&args[..], &["--typed-vams", "plate.va"]].concat(),
        );
    }
}

#[test]
fn matched_touchstone_flights_follow_each_line_and_the_exported_pulse() {
    use std::fmt::Write;
    let bench = Bench::new();
    let mut data = String::from("# Hz S RI R 50\n");
    for k in 1..=400 {
        let hz = f64::from(k) * 50e6;
        write!(data, "{hz}").unwrap();
        for i in 0..4 {
            let delay = [0.3e-9, 0.35e-9][i / 2];
            let (im, re) = (-std::f64::consts::TAU * hz * delay).sin_cos();
            for j in 0..4 {
                if j == (i ^ 1) {
                    write!(data, " {re:.14e} {im:.14e}").unwrap();
                } else {
                    data.push_str(" 0 0");
                }
            }
            data.push('\n');
        }
    }
    fs::write(bench.0.join("lines.s4p"), data).unwrap();
    let deck = r#"two independent lines
Y1 p1 0 p2 0 p3 0 p4 0 nport file="lines.s4p"
V1 s 0 sin(0 1 1g)
Rs s p1 50
Rt s p4 50
RL p2 0 200
RR p3 0 200
.tran 100p 20n
.print tran v(p2) v(p3)
.end"#;
    let run = |deck, method, threads| {
        success(bench.analysis(
            "sim",
            "run.sp",
            deck,
            &["--method", method, "--threads", threads],
        ))
    };
    for method in ["trap", "gear", "trbdf2"] {
        let series = run(deck, method, "1");
        assert_eq!(series, run(deck, method, "4"));
        let rows = csv(&series);
        assert_eq!(rows.len(), 200);
        for row in rows {
            for (v, td) in [(row[1], 0.3e-9), (row[2], 0.35e-9)] {
                let expected = 0.8 * (std::f64::consts::TAU * 1e9 * (row[0] - td).max(0.)).sin();
                assert!(
                    (v - expected).abs() < 1e-3,
                    "{method} {row:?} expected {expected}"
                );
            }
        }
    }
    // The exporter can leave roundoff-sized S11 and S22 at a matched port.
    success(bench.run(
        "line.sp",
        "matched
T1 p1 0 p2 0 z0=50 td=0.3n
P1 p1 0 port=1 z0=50
P2 p2 0 port=2 z0=50
.sp lin 400 50meg 20g
.end",
        &["--touchstone", "export.s2p"],
    ));
    let pulse = r#"exported line
Y1 p1 0 p2 0 nport file="export.s2p"
V1 s 0 pulse(0 1 1n 0.3n 0.3n 4n 10n)
Rs s p1 50
RL p2 0 200
.tran 20p 2n
.meas tran v144 find v(p2) at=1.44n
.print tran v(p2)
.end"#;
    let result = bench.analysis("sim", "run.sp", pulse, &["--method", "trbdf2"]);
    let stderr = String::from_utf8_lossy(&result.stderr);
    let measure: f64 = stderr
        .split_once("v144 = ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .parse()
        .unwrap();
    let rows = csv(&success(result));
    assert_eq!(rows.len(), 100);
    assert!((measure - 0.8 * 0.14 / 0.3).abs() < 1e-8);
    assert!((rows[71][1] - measure).abs() < 1e-8);
    for row in rows {
        let ramp = ((row[0] - 1.3e-9) / 0.3e-9).clamp(0., 1.);
        assert!((row[1] - 0.8 * ramp).abs() < 1e-8, "{row:?}");
    }
}
