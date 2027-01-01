//! Delay precision and startup edges on the remaining SV backends. Zams passes
//! these sources to the simulator unchanged, so check the simulator itself
//! where Icarus can run them and the delay scanner otherwise.
use super::*;

// Return each printed line in order of text. Simulators may run processes
// that wake in the same time slot in any order.
fn simulate(src: &str) -> Result<Vec<String>> {
    let dir = crate::Scratch::new()?;
    std::fs::write(dir.0.join("top.sv"), src)?;
    let build = crate::env_compat::child_command("iverilog")
        .current_dir(&dir.0)
        .args(["-g2012", "-s", "top", "-o", "image", "top.sv"])
        .output()?;
    if !build.status.success() {
        return Err(String::from_utf8(build.stderr)?.into());
    }
    let run = crate::env_compat::child_command("vvp")
        .current_dir(&dir.0)
        .args(["-n", "image"])
        .output()?;
    assert!(run.status.success(), "{run:?}");
    let mut lines: Vec<_> = String::from_utf8(run.stdout)?
        .lines()
        .map(str::to_owned)
        .collect();
    lines.sort();
    Ok(lines)
}

fn untimed<'a>(words: &[&'a str]) -> BTreeSet<&'a str> {
    instance_tree(words, "dut").delayed
}

mod tests {
    use super::*;

    #[test]
    fn dpi_preprocessing_follows_delay_precision_and_falling_edges() -> Result<()> {
        // Neither needs a source rewrite without the DPI compiler.
        let src = "`timescale 1ps/1ps
          module ps; initial #1.5 $display(\"ps %0g\", $realtime); endmodule
          module abs; initial #1500fs $display(\"abs %0g\", $realtime); endmodule
          module fine; timeunit 1ps; timeprecision 1fs;
            initial #1.5 $display(\"fine %0g\", $realtime); endmodule
          module fall(input rst_n);
            always @(negedge rst_n) $display(\"fall %0g\", $realtime); endmodule
          module top; reg s; ps p(); abs a(); fine f(); fall r(s); initial #3 s = 0; endmodule";
        assert_eq!(simulate(src)?, ["abs 2", "fall 3", "fine 1.5", "ps 2"]);
        Ok(())
    }

    #[test]
    fn follows_senses_through_assignments_and_child_connections() -> Result<()> {
        // The harness starts its senses at X, so the first zero is an edge.
        let src = r#"module child(rst_n);
            input rst_n;
            always_ff @(negedge rst_n) $display("%m %0t", $time);
          endmodule
          module dut(input reset);
            wire active;
`line 1 "reset.svh" 1
            wire rst_n = active & 1'b1;
`line 4 "dut.sv" 2
            assign active = reset;
            logic internal = 1;
            function f(input internal); f = internal; endfunction
            child ext(.rst_n(rst_n)), reg_clk(.rst_n(internal));
            child implied(.*);
          endmodule
          module top; reg senses; dut dut(.reset(senses)); initial #1 senses = 0; endmodule"#;
        assert_eq!(simulate(src)?, ["top.dut.ext 1", "top.dut.implied 1"]);
        Ok(())
    }

    #[test]
    fn generated_scopes_do_not_create_module_level_startup_paths() -> Result<()> {
        // Generated and direct instances now see the same first edge.
        let src = "module child(input rst_n);
            always @(negedge rst_n) $display(\"%m %0t\", $time); endmodule
          module dut(input rst_n);
            generate
              for (genvar i = 0; i < 2; i++) begin : g
                child u(rst_n);
              end
            endgenerate
            if (1) begin : local_reset
              logic rst_n = 1;
              child v(rst_n);
            end
            child direct(rst_n);
          endmodule
          module top; reg senses; dut dut(senses); initial #1 senses = 0; endmodule";
        assert_eq!(
            simulate(src)?,
            ["top.dut.direct 1", "top.dut.g[0].u 1", "top.dut.g[1].u 1"]
        );
        Ok(())
    }

    #[test]
    fn only_sense_driven_bits_arm_at_open() -> Result<()> {
        let src = "module stage(input clk, output reg q = 0);
            always @(negedge clk) q <= ~q; endmodule
          module dut(input clk, output div);
            wire [1:0] c;
            assign c[0] = clk;
            stage first(c[0], c[1]);
            stage second(c[1], div);
            wire alias0 = c[0], alias1 = c[1];
            always @(negedge alias0) $display(\"alias0 %0t\", $time);
            always @(negedge alias1) $display(\"alias1 %0t\", $time);
            always @(posedge div) $display(\"div %0t\", $time);
          endmodule
          module top; reg senses; wire div; dut dut(senses, div);
            initial begin #1 senses = 0; #1 senses = 1; #1 senses = 0; end endmodule";
        assert_eq!(
            simulate(src)?,
            ["alias0 1", "alias0 3", "alias1 3", "div 3"]
        );
        Ok(())
    }

    #[test]
    fn member_assignment_does_not_arm_a_local_clock() -> Result<()> {
        let src = "interface clocks; wire clk; endinterface
          module dut(input clk_in);
            clocks bus();
            wire clk;
            assign bus.clk = clk_in;
            always @(negedge clk) $display(\"local\");
            always @(negedge bus.clk) $display(\"member %0t\", $time);
          endmodule
          module top; reg senses; dut dut(senses); initial #1 senses = 0; endmodule";
        assert_eq!(simulate(src)?, ["member 1"]);
        Ok(())
    }

    #[test]
    fn gated_and_delayed_edges_wait_for_transitions() -> Result<()> {
        // Icarus has no delays on net declarations. Use continuous assignments.
        let src = "`timescale 1ps/1ps
          module dut(input clk, rst_n);
            logic en_q = 0;
            wire gclk = clk & en_q;
            wire rst_d, rst_late;
            assign #1 rst_d = rst_n;
            assign #(2) rst_late = rst_n;
            always @(negedge gclk) $display(\"gclk %0t\", $time);
            always @(negedge rst_d) $display(\"rst_d %0t\", $time);
            always @(negedge rst_late) $display(\"rst_late %0t\", $time);
            stage gated(clk & en_q);
            initial #30 en_q = 1;
          endmodule
          module stage(input clk); always @(negedge clk) $display(\"stage %0t\", $time); endmodule
          module top; reg clk, rst_n; dut dut(clk, rst_n);
            initial begin #10 clk = 0; rst_n = 0; #10 clk = 1; #20 clk = 0; end endmodule";
        assert_eq!(
            simulate(src)?,
            ["gclk 40", "rst_d 11", "rst_late 12", "stage 40"]
        );
        Ok(())
    }

    #[test]
    fn header_imports_preserve_parameters_and_body_delays() -> Result<()> {
        let src = "`timescale 1ns/1ps
          package p; endpackage
          module dut import p::*; #(parameter real D = 1.5) (output logic q); initial begin q = 0; #(D) q = 1; end endmodule
          module top; wire q; dut dut(q); always @(posedge q) $display(\"%0g\", $realtime); endmodule";
        assert_eq!(simulate(src)?, ["1.5"]);
        let untimed_src = src.replace("`timescale 1ns/1ps", "");
        assert_eq!(untimed(&tokens(&untimed_src)), BTreeSet::from(["dut"]));
        for (kind, end) in [
            ("module", "endmodule"),
            ("macromodule", "endmodule"),
            ("interface", "endinterface"),
            ("program", "endprogram"),
        ] {
            let src = format!("{kind} automatic dut import p::*; import r::N; #(W = 8) (); {end}");
            assert!(untimed(&tokens(&src)).is_empty(), "{src}");
            let delayed = src.replace("();", "(); initial #(W) run();");
            assert_eq!(untimed(&tokens(&delayed)), BTreeSet::from(["dut"]), "{src}");
        }
        Ok(())
    }

    #[test]
    fn absolute_time_literals_round_half_up_at_scope_precision() -> Result<()> {
        for (delay, ps) in [("20.5ps", "21"), ("20.499ps", "20"), ("0.0205ns", "21")] {
            let src = format!(
                "`timescale 1ns/1ps
                 module top; initial #{delay} $display(\"%0.0f\", $realtime * 1000.0); endmodule"
            );
            assert_eq!(simulate(&src)?, [ps], "{delay}");
        }
        Ok(())
    }

    #[test]
    fn package_delay_and_clocking_skew() {
        // Icarus has no clocking blocks. Their skews need no time unit here.
        let src = "module dut;
            parameter T_SKEW = 1;
            clocking cb @(posedge clk);
              default input #1step output #0;
            endclocking
            clocking cb2 @(posedge clk);
              default input #1ns output #T_SKEW;
              input #0.5 data;
            endclocking
            default clocking cb;
            initial forever #my_pkg::T_HALF clk = ~clk;
          endmodule";
        assert_eq!(untimed(&tokens(src)), BTreeSet::from(["dut"]));
        for timed in [
            src.replace("#my_pkg::T_HALF", "#20ps"),
            format!("`timescale 1ps/1ps\n{src}"),
        ] {
            assert!(untimed(&tokens(&timed)).is_empty(), "{timed}");
        }
    }

    #[test]
    fn shorthand_parameter_overrides_are_not_delays() -> Result<()> {
        let src = "`timescale 1ps/1ps
          module foo #(parameter real D = 1.0) (output logic q);
            initial $display(\"D %0g\", D); endmodule
          primitive my_udp(y, a); output y; input a; table 0:0; 1:1; endtable endprimitive
          module dut(input a);
            wire q, y, y2, y3;
            foo #2.5 u(q);
            and #1.5 g1(y, a, 1'b1);
            my_udp #1.5 g2(y2, a);
            my_udp #(1.5) g3(y3, a);
            always @(posedge y) $display(\"y %0t\", $time);
            always @(posedge y2) $display(\"y2 %0t\", $time);
            always @(posedge y3) $display(\"y3 %0t\", $time);
            task run; $display(\"run %0t\", $time); endtask
            initial begin
              if (a) begin run(); end #2.5 run();
            end
          endmodule
          module top; reg a = 0; dut dut(a); initial #10 a = 1; endmodule";
        // The override stays exact. Each gate and statement delay is rounded.
        assert_eq!(simulate(src)?, ["D 2.5", "run 3", "y 12", "y2 12", "y3 12"]);
        let only_override = "module foo #(parameter real D = 1.0) (output logic q); endmodule
          module dut; foo #2.5 u(q); endmodule";
        assert!(untimed(&tokens(only_override)).is_empty());
        Ok(())
    }

    #[test]
    fn rounds_min_typ_max_without_splitting_packages_or_conditionals() -> Result<()> {
        let src = "`timescale 1ps/1ps
          package pkg; localparam real T = 2.5; endpackage
          module top;
            reg x = 0, sel = 1;
            reg [2:0] d = 5;
            wire y;
            initial #(1:2:3) $display(\"typ %0t\", $time);
            assign #(1.2:pkg::T:3.4, sel ? d[2:0] : 0.5) y = x;
            always @(posedge y) $display(\"rise %0t\", $time);
            always @(negedge y) if ($time > 10) $display(\"fall %0t\", $time);
            initial begin #10 x = 1; #10 x = 0; end
          endmodule";
        assert_eq!(simulate(src)?, ["fall 25", "rise 13", "typ 2"]);
        Ok(())
    }

    #[test]
    fn enclosing_precision_survives_nested_scopes_and_virtual_interfaces() -> Result<()> {
        // Icarus has neither nested modules nor virtual interfaces. Check the
        // scopes it supports here and the scanner on the remaining syntax.
        let src = "`timescale 1ns/100ps
          module outer; timeunit 1ns; timeprecision 1ps;
            initial #1.1114 $display(\"outer %0.0f\", $realtime * 1e6); endmodule
          module fine; timeunit 1ns/1fs;
            initial #3.300004 $display(\"fine %0.0f\", $realtime * 1e6); endmodule
          module sibling; initial #5.56 $display(\"sibling %0.0f\", $realtime * 1e6); endmodule
          module top; outer o(); fine f(); sibling s(); endmodule";
        assert_eq!(
            simulate(src)?,
            ["fine 3300004", "outer 1111000", "sibling 5600000"]
        );
        let scan = "module dut(interface bus, interface bus2);
            virtual interface bus vif;
            initial #1.1 a = 1;
          endmodule";
        assert_eq!(untimed(&tokens(scan)), BTreeSet::from(["dut"]));
        assert!(untimed(&tokens(&format!("timeunit 1ns;\n{scan}"))).is_empty());
        let reset = format!("`timescale 1ns/10ps\n`resetall\n{scan}");
        assert_eq!(untimed(&tokens(&reset)), BTreeSet::from(["dut"]));
        Ok(())
    }

    #[test]
    fn rejects_precision_coarser_than_the_effective_time_unit() {
        for scope in [
            "`timescale 1ps/1ns\nmodule top;",
            "module top; timeunit 10ps / 100ps;",
            "timeprecision 1ns; module top; timeunit 1ps;",
            "`timescale 1ns/10ps\nmodule top; timeunit 1ps;",
        ] {
            let err = simulate(&format!("{scope} initial #1.5 $finish; endmodule"))
                .unwrap_err()
                .to_string();
            assert!(err.contains("precision"), "{scope}: {err}");
        }
    }
}
