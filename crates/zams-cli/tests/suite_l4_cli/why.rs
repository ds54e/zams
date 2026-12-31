use std::{fs, path::PathBuf, process::Command};

struct Fixture(PathBuf);

impl Fixture {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("n4-{}-{name}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        Self(dir)
    }

    fn write(&self, name: &str, contents: &str) {
        fs::write(self.0.join(name), contents).unwrap();
    }

    fn run(&self, args: &[&str], success: bool) -> String {
        let out = Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .args(["--netlist", "test.sp"])
            .output()
            .unwrap();
        let text = format!(
            "{}{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
        assert_eq!(out.status.success(), success, "{args:?}: {text}");
        text
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[test]
fn issue_1618_behavioral_storage_has_private_state_and_rate_equations() {
    let f = Fixture::new("storage");
    for element in [
        "B1 b 0 i=ddt(1p*v(b))",
        "C1 b 0 c='1p*(1+v(b))'",
        "L1 b 0 l='1u*(1+i(l1))'",
    ] {
        f.write(
            "test.sp",
            &format!("divider\nV1 a 0 1\nR1 a b 1k\nR2 b 0 1k\n{element}\n.op\n.end\n"),
        );
        for analysis in ["dc", "initial-dc", "tran"] {
            let text = f.run(&["why", "--analysis", analysis], true);
            assert!(
                text.contains("No structural or ideal-conflict witness found."),
                "{element}: {text}"
            );
        }
    }
    // With no DC path the same device must still leave b floating.
    f.write(
        "test.sp",
        "floating\nV1 a 0 1\nB1 b 0 i=ddt(1p*v(b))\n.op\n.end",
    );
    let text = f.run(&["why"], true);
    assert!(text.contains("structurally singular matrix"), "{text}");
}

#[test]
fn implicit_dc_uses_the_bias_of_a_combined_source() {
    let f = Fixture::new("combined");
    let deck = "conflict\nV1 in 0 DC 2 AC 3 SIN(0 1 1k)\nV2 in 0 0\n";
    f.write("test.sp", deck);
    let dc = f.run(&["why", "--analysis", "dc"], true);
    assert!(dc.contains("ideal constraint conflict (0 = -2)"), "{dc}");
    assert_eq!(f.run(&["why"], true), dc);
    f.write("test.sp", &format!("{deck}.if 0\n.tran 1u 1m\n.endif\n"));
    assert_eq!(f.run(&["why"], true), dc);

    f.write("test.sp", &format!("{deck}.tran 1u 1m\n"));
    let initial = f.run(&["why"], true);
    assert_eq!(initial, f.run(&["why", "--analysis", "initial-dc"], true));
    assert!(!initial.contains("ideal constraint conflict"), "{initial}");
    assert_eq!(f.run(&["why", "--analysis", "dc"], true), dc);
}

#[test]
fn eight_ideal_clamps_and_eight_finite_resistance_controls() {
    let f = Fixture::new("bits");
    // The selected card is continued, conditionally enabled and instantiated
    // eight times. Its physical line differs from its flattened position.
    f.write(
        "pins.lib",
        ".lib tt\n.subckt clamp p\n.if 1\nVpin p 0\n+ 0\n.endif\n.ends\n.endl\n",
    );
    let mut root = String::from("SAR pins\n.lib pins.lib tt\n");
    for bit in 0..8 {
        root.push_str(&format!("Xb{bit} bit{bit} clamp\n"));
    }
    for (bit, r) in [1e-6, 1e-3, 0.5, 1., 50., 1e3, 1e6, 1e12]
        .into_iter()
        .enumerate()
    {
        for ideal in [true, false] {
            let pad = format!("bit{bit}");
            let pin = if ideal { &pad } else { "driver" };
            f.write("driver.vams", &format!("module drive(output electrical {pin});\n  analog begin\n    V({pin}) <+ transition(1);\n  end\nendmodule\n"));
            let series = if ideal {
                String::new()
            } else {
                format!("Rout driver {pad} {r}\n")
            };
            f.write("test.sp", &format!("{root}{series}.tran 1p 2p\n.end\n"));
            for live in [false, true] {
                let mut args = vec!["why", "--driver-vams", "driver.vams", "--module", "drive"];
                if live {
                    args.push("--live");
                }
                let text = f.run(&args, !live || !ideal);
                if ideal {
                    let witness = text
                        .split_once("ideal constraint conflict (0 = ")
                        .unwrap()
                        .1;
                    for label in ["pins.lib:4", "driver.vams:3", &format!("xb{bit}.vpin")] {
                        assert!(witness.contains(label), "{text}");
                    }
                    for other in (0..8).filter(|b| *b != bit) {
                        assert!(!witness.contains(&format!("xb{other}.vpin")), "{text}");
                    }
                } else {
                    assert!(
                        !text.contains("ideal constraint conflict (0 =")
                            && !text.contains("structurally singular matrix"),
                        "{text}"
                    );
                }
            }
        }
    }
}

#[test]
fn hall_witness_when_drivers_agree_and_conflict_when_they_diverge() {
    let f = Fixture::new("pwl");
    f.write("drivers.inc", "* ramp\nVdrive x 0 PWL(0 0\n+ 1 1)\n");
    f.write(
        "test.sp",
        "waveforms\n.include drivers.inc\nVref x 0 0\nVother unrelated 0 9\n.end\n",
    );
    for (args, success) in [(vec!["why"], true), (vec!["dc", "--probe", "v(x)"], false)] {
        let text = f.run(&args, success);
        for label in [
            "structurally singular matrix",
            "i(vdrive)",
            "drivers.inc:2",
            "i(vref)",
            "test.sp:3",
        ] {
            assert!(text.contains(label), "{text}");
        }
        assert!(
            !text.contains("ideal constraint conflict") && !text.contains("vother"),
            "{text}"
        );
    }
    let text = f.run(&["why", "--live", "--time", "1"], false);
    assert!(
        text.contains("ideal constraint conflict") && text.contains("at t=1"),
        "{text}"
    );
}

#[test]
fn controlled_voltage_loop_and_initial_condition_keep_their_sources() {
    let f = Fixture::new("controlled");
    f.write(
        "test.sp",
        "controlled clamp\nVref p 0 2\nEbuf out 0 p 0 2\n.ic v(out)=1\n.tran 1p 2p\n.end\n",
    );
    for (args, success) in [
        (vec!["why"], true),
        (vec!["sim", "--probe", "v(out)"], false),
    ] {
        let text = f.run(&args, success);
        for label in [
            "ideal constraint conflict",
            "initial condition out",
            "test.sp:4",
            "test.sp:3",
            "test.sp:2",
        ] {
            assert!(text.contains(label), "{text}");
        }
    }
    let text = f.run(&["why", "--analysis", "tran"], true);
    assert!(!text.contains("ideal constraint conflict (0 ="), "{text}");
}

#[test]
fn live_transition_blames_the_effective_assignment_across_rollback() -> zams_solve::Result<()> {
    use std::path::Path;
    use zams_solve::{linear::Backend, parse_spice_str, Config, Simulator};

    let deck = parse_spice_str("driver\nVref ref 0 3\nVclock clk 0 PWL(0 0 1 1)\n", None)?;
    // This test deck uses only independent voltage sources.
    let builder = unsafe { deck.circuit_builder()? };
    let module = r#"module drive(input electrical clk, output electrical pad);
    integer level;
    analog begin
        @(above(1 - V(clk))) level = 1;
        @(cross(V(clk) - 0.5, +1)) level = 2;
        V(pad) <+ transition(level, 0.25, 0.05);
    end
endmodule"#;
    let (builder, guards) =
        zams_cli::vams::bind_module_at(builder, module, Path::new("events.vams"), "drive", 0)?;
    let mut sim = Simulator::new(
        builder.build()?,
        Config {
            max_step: 0.1,
            initial_step: 0.1,
            ..Config::default()
        },
        guards,
        true,
    )?;
    let pad = sim.circuit.node("pad").unwrap();
    let rail = sim.circuit.node("ref").unwrap();
    let failure = |sim: &mut Simulator, line| {
        let msg = sim
            .circuit
            .close_contact_at_jump(sim.time, rail, pad, &sim.x, &Backend::Auto)
            .unwrap_err()
            .to_string();
        assert!(
            msg.contains("ideal constraint conflict")
                && msg.contains("events.vams:6")
                && msg.contains(&format!("target assigned at events.vams:{line})")),
            "{msg}"
        );
    };
    sim.advance(0.6)?;
    let snapshot = sim.snapshot()?;
    failure(&mut sim, 4);
    sim.advance(0.9)?;
    failure(&mut sim, 5);
    sim.restore(&snapshot)?;
    failure(&mut sim, 4);
    Ok(())
}

#[test]
fn driver_cross_direction_preserves_integer_parameter_division() -> zams_solve::Result<()> {
    use zams_solve::{CircuitBuilder, Config, Simulator, Source, GROUND};

    // #550: DIR / 2 must select only the rising edge, just like literal 3 / 2.
    let module = "module drive(input electrical clk, output electrical pad);
        parameter integer DIR = 3;
        real target;
        analog begin
            @(cross(V(clk) - 0.5, DIR / 2)) target = 1.0;
            V(pad) <+ transition(target, 0, 1p, 1p);
        end
    endmodule";
    let mut builder = CircuitBuilder::new();
    let clk = builder.node("clk");
    let pad = builder.node("pad");
    builder.voltage(
        clk,
        GROUND,
        Source::Pwl(vec![(0., 0.), (1e-9, 1.), (2e-9, 0.)]),
    );
    let (builder, guards) = zams_cli::vams::bind_module(builder, module, "drive", 0)?;
    let mut sim = Simulator::new(builder.build()?, Config::default(), guards, true)?;
    let events = sim.advance(2e-9)?;
    assert_eq!(events.len(), 1);
    assert!((events[0].time - 0.5e-9).abs() < 1e-15);
    assert_eq!(sim.voltage(pad), 1.);

    let real = module.replace("integer DIR", "real DIR");
    let error = zams_cli::vams::bind_module(CircuitBuilder::new(), &real, "drive", 0)
        .err()
        .expect("real direction 1.5 must be rejected");
    assert!(error.to_string().contains("cross direction"), "{error}");
    Ok(())
}

#[test]
fn parameterized_cross_on_a_falling_input() -> zams_solve::Result<()> {
    use zams_solve::{parse_spice_str, Config, Simulator};
    let deck = parse_spice_str("falling clock\nVclock clk 0 PWL(0 1 1 0)\n", None)?;
    for (dir, expected) in [("1", 0.), ("-1", 1.), ("0", 1.), ("2", 0.), ("0.5", 0.)] {
        let module = format!(
            "module drive(input electrical clk, output electrical pad);
            parameter real DIR={dir};
            integer level;
            analog begin
                @(cross(V(clk) - 0.5, DIR)) level = 1;
                V(pad) <+ transition(level, 0, 0.05);
            end
        endmodule"
        );
        // The deck contains only an independent source.
        let builder = unsafe { deck.circuit_builder()? };
        let result = zams_cli::vams::bind_module(builder, &module, "drive", 0);
        if matches!(dir, "2" | "0.5") {
            assert!(result
                .err()
                .unwrap()
                .to_string()
                .contains("cross direction"));
            continue;
        }
        let (builder, guards) = result?;
        let mut sim = Simulator::new(
            builder.build()?,
            Config {
                initial_step: 0.1,
                max_step: 0.1,
                ..Default::default()
            },
            guards,
            true,
        )?;
        sim.advance(1.)?;
        assert_eq!(
            sim.x[sim.circuit.node("pad").unwrap().0],
            expected,
            "DIR={dir}"
        );
    }
    Ok(())
}

#[test]
#[ignore = "Tier 2: requires third_party/osdi with the archived KT-5 PSP103 model bundle"]
fn psp103_sar_reports_both_driver_lines_on_eight_bits() {
    let f = Fixture::new("psp103");
    let bundle = zams_cli::env_compat::osdi_dir(None).unwrap();
    let deck =
        zams_api::clean_canonicalize(&bundle.join("oracle/kt5/kt5_psp103_comp_dac.sp")).unwrap();
    let source = fs::read_to_string(&deck).unwrap();
    for bit in 0..8 {
        let card = format!("Vb{bit} ");
        let line = source.lines().position(|s| s.starts_with(&card)).unwrap() + 1;
        for ideal in [true, false] {
            let pad = format!("bit{bit}");
            let pin = if ideal { &pad } else { "test_driver" };
            let resistance = 10_f64.powi(bit - 3);
            let series = if ideal {
                String::new()
            } else {
                format!("Rout {pin} {pad} {resistance}\n")
            };
            f.write(
                "test.sp",
                &format!(
                    "PSP103 SAR\n.include \"{}\"\n{series}.end\n",
                    deck.display()
                ),
            );
            f.write("driver.vams", &format!("module drive(output electrical {pin});\nanalog V({pin}) <+ transition({});\nendmodule\n", (bit + 1) as f64 / 8.));
            for live in [false, true] {
                let mut args = vec![
                    "why",
                    "--driver-vams",
                    "driver.vams",
                    "--module",
                    "drive",
                    "--analysis",
                ];
                if live && ideal {
                    args.extend(["jump", "--live"]);
                } else if live {
                    args.extend(["tran", "--live", "--time", "1e-12"]);
                } else {
                    args.push("tran");
                }
                let text = f.run(&args, !live || !ideal);
                if ideal {
                    let witness = text
                        .split_once("ideal constraint conflict (0 = ")
                        .unwrap()
                        .1;
                    for expected in [
                        format!("vb{bit} [row"),
                        format!("{}:{line}", deck.display()),
                        "driver.vams:2".into(),
                    ] {
                        assert!(witness.contains(&expected), "{text}");
                    }
                } else {
                    assert!(!text.contains("ideal constraint conflict (0 ="), "{text}");
                }
            }
        }
    }
}

#[test]
fn typed_law_can_read_a_node_created_by_the_driver() {
    let f = Fixture::new("shared-port");
    f.write(
        "test.sp",
        "shared node\nVin in 0 1\nRout out 0 1k\n.tran 10p 100p\n.end\n",
    );
    f.write(
        "driver.va",
        "module drv(inout electrical in, ctrl);
  real s;
  analog begin
    @(above(V(in) - 0.5)) s = 1.0;
    V(ctrl) <+ transition(s * 1.8, 0.0, 10p, 10p);
  end
endmodule",
    );
    f.write(
        "law.va",
        "module law(inout electrical ctrl, out);
  analog I(out) <+ 1e-3 * V(ctrl);
endmodule",
    );
    let args = [
        "why",
        "--live",
        "--typed-vams",
        "law.va",
        "--driver-vams",
        "driver.va",
        "--module",
        "drv",
    ];
    assert!(f
        .run(&args, true)
        .contains("Live Transient solve completed"));
    assert!(f
        .run(&args[..4], false)
        .contains("undefined SPICE node for VAMS port ctrl"));
}

#[test]
fn spectre_combined_source_follows_the_active_analysis() {
    let f = Fixture::new("spectre-combined");
    for source in [
        "simulator lang=spice\nV1 in 0 DC 2 AC 3 SIN(0 1 1k)\nsimulator lang=spectre",
        "V1 (in 0) vsource dc=2 type=sine sinedc=0 ampl=1 freq=1k",
        "V1 (in 0) vsource dc=2 type=sine ampl=1 freq=1k",
        "V1 (in 0) vsource dc=pow(2,1) mag=3 type=sine ampl=1 freq=1k",
    ] {
        let deck = format!("simulator lang=spectre\nVref (in 0) vsource dc=0\n{source}\n");
        f.write("test.sp", &deck);
        let dc = f.run(&["why", "--analysis", "dc"], true);
        assert!(dc.contains("ideal constraint conflict"), "{dc}");
        assert_eq!(f.run(&["why"], true), dc);

        f.write("test.sp", &format!("{deck}run tran stop=1m step=1u\n"));
        let initial = f.run(&["why"], true);
        assert_eq!(initial, f.run(&["why", "--analysis", "initial-dc"], true));
        let inherits_dc = source.starts_with("V1 (") && !source.contains("sinedc=");
        assert_eq!(
            initial.contains("ideal constraint conflict"),
            inherits_dc,
            "{initial}"
        );
    }
}

#[test]
fn live_dc_runs_only_the_last_active_temperature_sweep() {
    let f = Fixture::new("selected-temperature");
    let deck = "selected sweep
.param enabled=1
V1 in 0 1
R1 in 0 1k
.if temper > 80
Vhot in 0 2
.endif";
    for sweep in ["temp 25 85 30", "temp list 25 85"] {
        f.write(
            "test.sp",
            &format!("{deck}\n.if enabled\n.dc {sweep}\n.else\n.dc V1 0 1 1\n.endif"),
        );
        let err = f.run(&["why", "--live"], false);
        assert!(
            err.contains("temp=85") && err.contains("ideal constraint conflict"),
            "{err}"
        );
        f.write("test.sp", &format!("{deck}\n.dc {sweep}\n.dc V1 0 1 1"));
        let err = f.run(&["why", "--live"], false);
        assert!(
            err.contains("temp=85") && err.contains("ideal constraint conflict"),
            "{err}"
        );
    }
    // After a successful temperature sweep, reach the second source bias.
    f.write(
        "test.sp",
        &format!("{deck}\nRbad in in r='1k*v(in)'\n.dc temp 25 75 25\n.if enabled\n.dc V1 1 -1 -2\n.endif"),
    );
    let err = f.run(&["why", "--live", "--analysis", "dc"], false);
    assert!(
        err.contains("rbad: behavioral resistance") && !err.contains("temp="),
        "{err}"
    );
}

#[test]
fn library_temperature_sweep_checks_both_axis_orders_and_locates_hot_failure() {
    let f = Fixture::new("temperature");
    f.write("test.sp", "DC sweep\n.lib cells.lib tt\n.end");
    let live = ["why", "--live", "--analysis", "dc"];
    for sweep in [
        "temp list -20 25 85",
        "temp 25 85 30 V1 0 1 1",
        "V1 0 1 1 TEMP 85 25 -30",
    ] {
        f.write(
            "cells.lib",
            &format!(
                ".lib tt
V1 in 0 1
R1 in 0 1k
.if temper > 80
Vhot in 0 2
.endif
.dc {sweep}
.endl tt"
            ),
        );
        let error = f.run(&live, false);
        for label in ["temp=85", "ideal constraint conflict", "cells.lib:5"] {
            assert!(error.contains(label), "{error}");
        }
        assert!(!error.contains("solve completed"));
        assert!(f
            .run(&[&live[..], &["--time", "0"]].concat(), true)
            .contains("Live Dc solve completed"));
    }
    f.write(
        "cells.lib",
        ".lib tt\nV1 in 0 1\nR1 in 0 1k\n.dc temp 0 85 0\n.endl tt",
    );
    let error = f.run(&live, false);
    assert!(
        error.contains("cells.lib:4") && error.contains("invalid DC sweep"),
        "{error}"
    );
    f.write(
        "cells.lib",
        ".lib tt\nV1 in 0 1\nR1 in 0 1k\n.dc temp 0 85 5 TEMP 0 25 5\n.endl tt",
    );
    let error = f.run(&live, false);
    assert!(
        error.contains("cells.lib:4") && error.contains("duplicate .dc temperature axis"),
        "{error}"
    );
}
