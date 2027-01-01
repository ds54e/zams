use super::{column, success, xezim, Bench};

// The design has no external pins. The left island's threshold crossing
// drives the right island, and its real output feeds the left island back.
fn run(backend: &str, bin: &str) {
    let b = Bench::new();
    b.put("design.f", "top.sv cells.sv\n");
    b.put(
        "top.sv",
        "`timescale 1ps/1fs
        module top;
            wire cmp;
            real voltage;
            channel left(1'b0, cmp, voltage, );
            channel right(~cmp, , 1.5, voltage);
        endmodule",
    );
    b.put(
        "cells.sv",
        "module channel(input d, output q, input real v, output real y);
            analog_cell u(.cmd(d), .sense(q), .vin(v), .vout(y));
        endmodule
        module analog_cell(input cmd, output sense, input real vin, output real vout);
        endmodule",
    );
    b.put(
        "left.sp",
        "left\nVdd vdd 0 1\nVin n 0 PWL(0 0 1p 0 2p 1)\nRload pad 0 10\n.tran 1p 6p\n.end",
    );
    b.put(
        "right.sp",
        "right\nVdd vdd 0 1\nVbias n 0 1.25\nRload pad 0 1k\n.tran 1p 6p\n.end",
    );
    b.put(
        "map.json",
        r#"{"schema_version":3,"structure":{"islands":{"a":"left.sp","b":"right.sp"},"ports":{
            "acmi":[{"port":"left.u.sense","island":"a","node":"n"},
                    {"port":"right.u.cmd","island":"b","node":"pad"},
                    {"port":"right.u.vout","island":"b","node":"n"},
                    {"port":"left.u.vin","island":"a","node":"pad","r_ohm":10}]}}}"#,
    );
    for mode in ["event", "sampled"] {
        let wave = format!("{mode}.zwf");
        success(b.run(&[
            "cosim",
            "-f",
            "design.f",
            "--top",
            "top",
            "--connect",
            "map.json",
            "--digital-backend",
            backend,
            "--digital-bin",
            bin,
            "--mode",
            mode,
            "--wave-grid",
            "uniform",
            "--wave-out",
            &wave,
            "--event-log",
            &format!("{mode}.events"),
        ]));
        let mut wave = b.wave(&wave);
        assert_eq!(
            column(&mut wave, "d(right.u.cmd)"),
            [1., 1., 0., 0., 0., 0., 0.]
        );
        assert_eq!(
            column(&mut wave, "d(left.u.sense)"),
            [0., 0., 1., 1., 1., 1., 1.]
        );
        assert_eq!(column(&mut wave, "r(left.u.vin)")[6], 1.25);
        assert!((column(&mut wave, "v(a.pad)")[6] - 0.625).abs() < 1e-9);
        assert!(column(&mut wave, "v(b.pad)")[6] < 1e-6);
    }
}

#[test]
fn nested_instances_exchange_logic_and_real_on_icarus() {
    run("icarus", "iverilog");
}

#[test]
fn nested_instances_exchange_logic_and_real_on_xezim() {
    if let Some(bin) = xezim::binary() {
        run("xezim", bin.to_str().unwrap());
    }
}

#[test]
fn nested_instances_exchange_logic_and_real_on_verilator_dpi() {
    // The Icarus and Xezim tests above keep the exchange itself covered.
    let b = Bench::new();
    b.put("top.sv", "module top; endmodule");
    super::retired::check(&b.run(&[
        "cosim",
        "--sv",
        "top.sv",
        "--top",
        "top",
        "--digital-backend",
        "verilator",
    ]));
}
