//! A client waits for each reply before sending its next request.
#![forbid(unsafe_code)]

use crate::json::{self, Json};
use std::{
    io::{BufRead, BufReader, Write},
    process::{ChildStdin, ChildStdout, Command, Stdio},
    sync::mpsc,
    thread,
    time::Duration,
};

const DECK: &str = "* diode clamp
.param bias=1k
V1 in 0 1
R1 in out {bias}
D1 out 0 1e-12 0.026
C1 out 0 0.5p
I1 0 out PWL(0 0 0.1n 0 0.2n 100u 2n 100u)
.option method=trbdf2 reltol=1e-9 abstol=1e-16 vntol=1e-12
.dc V1 0 1 0.25
.tran 20p 2n
.end";

fn rpc() -> Command {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_zams"));
    cmd.arg("rpc");
    cmd
}

struct Client {
    input: ChildStdin,
    output: BufReader<ChildStdout>,
    transcript: String,
}

impl Client {
    fn exchange(&mut self, request: &str) -> Json {
        writeln!(self.input, "{request}").unwrap();
        self.input.flush().unwrap();
        let start = self.transcript.len();
        self.output.read_line(&mut self.transcript).unwrap();
        let line = &self.transcript[start..];
        assert!(line.starts_with('{') && line.ends_with("}\n"), "{line:?}");
        let response = json::parse(line);
        assert_eq!(response["jsonrpc"].string(), "2.0");
        assert!(matches!(&response, Json::Object(fields) if fields.len() == 3));
        response
    }

    fn call(&mut self, id: u32, method: &str, params: &str) -> Json {
        let reply = self.exchange(&format!(
            r#"{{"jsonrpc":"2.0","id":{id},"method":"{method}","params":{{{params}}}}}"#
        ));
        assert_eq!(reply["id"].number(), f64::from(id));
        let Json::Object(mut fields) = reply else {
            unreachable!()
        };
        fields
            .remove("result")
            .unwrap_or_else(|| panic!("{method}: {fields:?}"))
    }

    fn check_recovery(&mut self) {
        let bad = self.exchange("{");
        assert!(matches!(bad["id"], Json::Null));
        assert_eq!(bad["error"]["code"].number(), -32700.);
        let unknown =
            self.exchange(r#"{"jsonrpc":"2.0","id":"missing","method":"no.such.method"}"#);
        assert_eq!(unknown["id"].string(), "missing");
        assert_eq!(unknown["error"]["code"].number(), -32601.);
        let handle = self
            .exchange(r#"{"jsonrpc":"2.0","id":99,"method":"sim.run","params":{"session":42}}"#);
        assert_eq!(handle["id"].number(), 99.);
        assert_eq!(handle["error"]["code"].number(), -32001.);
        // A notification must not insert a line before the next response.
        writeln!(self.input, r#"{{"jsonrpc":"2.0","method":"unknown"}}"#).unwrap();
    }
}

fn conversation(flags: &[&str], inject_errors: bool) -> String {
    let mut child = rpc()
        .arg("--stdio")
        .args(flags)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut client = Client {
        input: child.stdin.take().unwrap(),
        output: BufReader::new(child.stdout.take().unwrap()),
        transcript: String::new(),
    };
    // Bound a regression that waits for EOF before flushing the first reply.
    let (done, deadline) = mpsc::channel();
    let process = thread::spawn(move || {
        if deadline.recv_timeout(Duration::from_secs(120)).is_err() {
            let _ = child.kill();
        }
        child.wait().unwrap()
    });

    assert_eq!(client.call(1, "session.open", "")["session"].number(), 1.);
    let deck = format!(r#""session":1,"deck":{}"#, zams_cli::quote_json(DECK));
    assert!(matches!(
        client.call(2, "session.load_deck", &deck)["loaded"],
        Json::True
    ));
    if inject_errors {
        client.check_recovery();
    }
    exercise_solver(&mut client);
    assert!(matches!(
        client.call(11, "session.close", r#""session":1"#)["closed"],
        Json::True
    ));

    drop(client.input);
    assert!(
        client.output.fill_buf().unwrap().is_empty(),
        "unexpected output after close"
    );
    done.send(()).unwrap();
    assert_eq!(process.join().unwrap().code(), Some(0));
    client.transcript
}

fn near(got: f64, expected: f64, tolerance: f64) {
    assert!(
        (got - expected).abs() < tolerance,
        "{got:e} vs {expected:e}"
    );
}

fn diode_current(v: f64) -> f64 {
    1e-12 * (v / 0.026).exp_m1()
}

fn exercise_solver(client: &mut Client) {
    let dc = client.call(3, "sim.run", r#""session":1,"analysis":"dc""#);
    assert_eq!(dc["analysis"].string(), "dc");
    let waves = &dc["waveforms"];
    assert_eq!(waves["sweep"].array().len(), 5);
    for i in 0..5 {
        let supply = i as f64 / 4.;
        assert_eq!(waves["sweep"].at(i), supply);
        let v = waves["v(out)"].at(i);
        near((supply - v) / 1000., diode_current(v), 1e-11);
    }
    let bias = waves["v(out)"].at(4);
    let tran = r#""session":1,"analysis":"tran","fixed_step":2e-11"#;
    let base = client.call(4, "sim.run", tran);
    let changed = client.call(
        5,
        "sim.run",
        &format!(r#"{tran},"overrides":{{"bias":2000}}"#),
    );
    for (run, r) in [(&base, 1000.), (&changed, 2000.)] {
        assert_eq!(run["analysis"].string(), "tran");
        let w = &run["waveforms"];
        let last = w["time"].array().len() - 1;
        assert_eq!(w["time"].at(last), 2e-9);
        // After the current ramp the clamp settles in well under 2 ns.
        for (i, current) in [(0, 0.), (last, 100e-6)] {
            let v = w["v(out)"].at(i);
            near((1. - v) / r + current, diode_current(v), 1e-11);
        }
    }
    let objective = r#""session":1,"analysis":"op","objective":"v(out)","parameters":["R1"]"#;
    let gradient = client.call(6, "sens.gradient", objective);
    near(gradient["objective"].number(), bias, 1e-10);
    assert_eq!(gradient["nominal"]["R1"].number(), 1000.);
    // Differentiate (1 - V) / R = Is * (exp(V / Vt) - 1).
    let conductance = (diode_current(bias) + 1e-12) / 0.026;
    let dv_dr = -(1. - bias) / (1000. * (1. + 1000. * conductance));
    near(gradient["gradients"]["R1"].number(), dv_dr, 1e-12);

    let port = r#""session":1,"node":"out","time":5e-10,"fixed_step":2e-11"#;
    let snapshot = client.call(7, "snap.capture", port);
    assert_eq!(snapshot["snapshot"].number(), 1.);
    assert_eq!(snapshot["time"].number(), 5e-10);
    assert!(snapshot["prefix_steps"].number() > 0.);
    let load = r#""stimulus":{"resistance":2000}"#;
    let fork = client.call(
        8,
        "snap.fork_eval",
        &format!(r#""session":1,"snapshot":1,{load}"#),
    );
    let cold = client.call(9, "sim.run", &format!("{port},{load}"));
    assert_eq!(
        fork["trajectory_sha256"].string(),
        cold["trajectory_sha256"].string()
    );
    let v = fork["metrics"]["final"]["v(out)"].number();
    near(
        (1. - v) / 1000. + 100e-6,
        diode_current(v) + v / 2000.,
        1e-11,
    );

    let eval = client.call(
        10,
        "evaluate_with_grad_and_culprits",
        &format!(r#"{objective},"sigma":{{"R1":10}},"limit":0.519"#),
    );
    near(eval["objective"].number(), bias, 1e-10);
    near(eval["gradients"]["R1"].number(), dv_dr, 1e-12);
    assert_eq!(eval["culprits"].array()[0]["parameter"].string(), "R1");
    let critical_r = (1. - 0.519) / diode_current(0.519);
    let beta = (critical_r - 1000.) / 10.;
    near(eval["mpp"]["beta"].number(), beta, 1e-6);
    near(eval["mpp"]["u_star"]["R1"].number(), beta, 1e-6);
}

#[test]
fn nonlinear_session_over_live_pipes() {
    conversation(&[], false);
}

#[test]
fn worker_transcripts_match_through_errors_and_recovery() {
    let serial = conversation(&["--threads", "1"], true);
    assert_eq!(serial, conversation(&["--threads", "4"], true));
    assert_eq!(serial, conversation(&["--threads", "4", "--json"], true));
}

#[cfg(unix)]
#[test]
fn socketpair_stdio_preserves_frames_through_eof() {
    use std::os::{fd::OwnedFd, unix::net::UnixStream};
    use std::{io::Read, net::Shutdown};

    // Node can supply sockets for both standard streams. They cannot be
    // reopened by path. Half-close the request side and read through EOF.
    for flags in [&["--threads", "auto"][..], &["--threads", "256", "--json"]] {
        let (mut client, server) = UnixStream::pair().unwrap();
        client
            .set_read_timeout(Some(Duration::from_secs(120)))
            .unwrap();
        let mut child = rpc()
            .arg("--stdio")
            .args(flags)
            .stdin(OwnedFd::from(server.try_clone().unwrap()))
            .stdout(OwnedFd::from(server))
            .spawn()
            .unwrap();
        writeln!(
            client,
            r#"{{"jsonrpc":"2.0","id":1,"method":"session.open"}}"#
        )
        .unwrap();
        client.shutdown(Shutdown::Write).unwrap();
        let mut replies = String::new();
        client.read_to_string(&mut replies).unwrap();
        assert!(child.wait().unwrap().success());
        assert_eq!(replies.lines().count(), 1);
        assert_eq!(json::parse(&replies)["result"]["session"].number(), 1.);
    }
}

#[cfg(target_os = "linux")]
#[test]
fn json_mode_preserves_read_only_stdout() {
    let (reader, mut writer) = std::io::pipe().unwrap();
    writer.write_all(b"{\n").unwrap();
    drop(writer);
    let out = rpc()
        .args(["--stdio", "--json"])
        .stdin(reader)
        .stdout(std::fs::File::open("/dev/null").unwrap())
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(6));
}

#[test]
fn rpc_usage_errors_are_json_and_exit_two() {
    for flags in [
        &["--no-such-option"][..],
        &["--no-such-option", "--json"],
        &[],
        &["--json"],
        &["--stdio", "--threads", "257"],
        &["--stdio", "--threads", "0", "--json"],
    ] {
        let out = rpc().args(flags).output().unwrap();
        assert_eq!(out.status.code(), Some(2), "{flags:?}");
        assert!(out.stderr.starts_with(b"zams: "), "{out:?}");
        if !flags.contains(&"--json") {
            assert!(out.stdout.is_empty(), "{out:?}");
            continue;
        }
        let doc = json::parse(std::str::from_utf8(&out.stdout).unwrap());
        assert_eq!(doc["schema"].string(), "zams.result/2");
        assert_eq!(doc["command"].string(), "rpc");
        assert_eq!(doc["exit_code"].number(), 2.);
        assert_eq!(doc["status"].string(), "ERROR");
        assert_eq!(doc["diagnostics"].array()[0]["code"].string(), "USAGE");
    }
}
