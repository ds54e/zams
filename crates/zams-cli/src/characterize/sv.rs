//! Single-transition Thevenin model. The delayed voltage step and resistance
//! are independent fits. The testbench only observes the Norton contribution.
use super::{
    external,
    verify::{Probe, Timing},
    Result, Spec,
};
use std::{fmt::Write, fs};

pub(super) fn model(s: &Spec, probes: &[Probe], grid: &[Timing]) -> Result<String> {
    let c = s.cells[0];
    let inputs = c.pins.join(", ");
    let mask = c.pins.iter().rev().copied().collect::<Vec<_>>().join(",");
    let mut sv = format!(
        r#"`timescale 1ps/1fs
import zams_norton_pkg::*;
module {}(input wire {inputs}, input wire init, input wire real slew_ps, load_ff,
`ifdef __ICARUS__
    output wire [127:0] y
`else
    inout norton_net y
`endif
);
  localparam real vdd = {:.16e}, lo = {:.16e}, hi = {:.16e}, derate = {:.16e};
  real drive, resistance, delay_ps, transition_ps, tau, hold_ps, weight, sum;
  integer old_mask, new_mask;
  assign y = zams_norton_pkg::norton_thv(1'b1, drive, resistance);

  // Linear hat functions on each axis give bilinear interpolation.
  function automatic real hat(input real x, left, center, right);
    if (x == center) hat = 1.0;
    else if (x <= left || x >= right) hat = 0.0;
    else if (x < center) hat = (x-left)/(center-left);
    else hat = (right-x)/(right-center);
  endfunction
  task automatic point(input integer a0, a1, input real ws, wc, d, tr);
    if (old_mask == a0 && new_mask == a1) begin
      weight = ws*wc;
      sum = sum + weight;
      delay_ps = delay_ps + weight*d;
      transition_ps = transition_ps + weight*tr;
    end
  endtask
  always @(init or {}) begin
    new_mask = {{{mask}}};
    if (init) begin
      resistance = 1.0;
      drive = ({}) ? vdd : 0.0;
    end else if (old_mask != new_mask) begin
      delay_ps = 0.0;
      transition_ps = 0.0;
      sum = 0.0;
"#,
        c.name,
        s.rails[0],
        s.lo,
        s.hi,
        s.derate,
        c.pins.join(" or "),
        c.function
    );
    let hat = |name: &str, axis: &[f64], x: f64, unit: f64| {
        let i = axis.iter().position(|v| *v == x).unwrap();
        format!(
            "hat({name}, {:.16e}, {:.16e}, {:.16e})",
            axis[i.saturating_sub(1)] * unit,
            x * unit,
            axis[(i + 1).min(axis.len() - 1)] * unit
        )
    };
    for (p, t) in probes.iter().filter(|p| p.grid).zip(grid) {
        let (a, b) = p.masks();
        writeln!(
            sv,
            "      point({a}, {b}, {}, {}, {:.16e}, {:.16e});",
            hat("slew_ps", &s.slews, p.slew, 1e12),
            hat("load_ff", &s.loads, p.load, 1e15),
            t.delay,
            t.slew
        )?;
    }
    write!(
        sv,
        r#"      if ($abs(sum-1.0) > 1e-8) $fatal(1,"missing arc");
      tau = transition_ps * derate / (({}) ? $ln((1.0-lo)/(1.0-hi)) : $ln(hi/lo));
      hold_ps = slew_ps*derate/(2.0*(hi-lo)) + delay_ps - tau*$ln(2.0);
      if (hold_ps < 0.0 || tau <= 0.0) $fatal(1,"invalid launch");
      #(hold_ps);
      resistance = 1000.0*tau/load_ff;
      drive = ({}) ? vdd : 0.0;
    end
    old_mask = new_mask;
  end
endmodule
"#,
        c.function, c.function
    )?;
    Ok(sv)
}

pub(super) fn measure(s: &Spec, probes: &[Probe], sv: &str) -> Result<Vec<Timing>> {
    let c = s.cells[0];
    let stage = crate::Scratch::new()?;
    let header = sv
        .lines()
        .find(|line| line.starts_with("module "))
        .ok_or("missing SV module")?;
    let inputs = header
        .split_once('(')
        .and_then(|(_, tail)| tail.split_once(", input wire init"))
        .ok_or("missing SV pin list")?
        .0;
    let names = inputs.split_whitespace().skip(2).collect::<String>();
    if names != c.pins.join(",") {
        return Err(format!(
            "pin.name sv {}/{}/{:.9}V",
            c.name,
            c.pins.join(","),
            s.rails[0]
        )
        .into());
    }
    if !inputs.starts_with("input wire ")
        || !sv.lines().any(|l| l.trim() == "output wire [127:0] y")
    {
        return Err(format!(
            "pin.direction sv {}/{}/{:.9}V",
            c.name,
            c.pins.join(","),
            s.rails[0]
        )
        .into());
    }
    let pins = c
        .pins
        .iter()
        .enumerate()
        .map(|(i, p)| format!(".{p}(stim[{i}])"))
        .collect::<Vec<_>>()
        .join(",");
    let mut tb = format!(
        r#"`timescale 1ps/1fs
module bench;
  reg init;
  reg [{}:0] stim;
  real slew_ps, load_ff;
  wire [127:0] pair;
  {} dut({pins},.init(init),.slew_ps(slew_ps),.load_ff(load_ff),.y(pair));
  localparam real vdd = {:.16e}, lo = {:.16e}, hi = {:.16e}, derate = {:.16e};
  integer tick_fs;
  // Solve the loaded Norton step at each threshold, then take the
  // first observable sample. No time stepping through constant intervals.
  function automatic real sample(input real v, target, g, cap, fraction, start, tick);
    real crossing;
    crossing = $realtime-start-cap/(g*1000.0)*$ln((fraction*vdd-target)/(v-target));
    sample = start+tick*$ceil(crossing/tick);
  endfunction
  task probe(input integer id, a0, a1, up, input real slew, cap);
    real start, tick, g, j, v, target, first, mid, last;
    begin
      init = 1; stim = a0; slew_ps = slew; load_ff = cap;
      #1;
      tick = tick_fs / 1000.0;
      v = $bitstoreal(pair[63:0]) / $bitstoreal(pair[127:64]);
      if ($abs(v-(up ? 0.0 : vdd)) > 1e-6) $fatal(1,"pin.function %0d",id);
      init = 0;
      #1;
      start = $realtime;
      stim = a1;
      fork
        @(pair);
        #({:.16e}+slew*derate/(hi-lo)) $fatal(1,"no output event");
      join_any
      disable fork;
      #0;
      g = $bitstoreal(pair[127:64]);
      j = $bitstoreal(pair[63:0]);
      target = j/g;
      first = sample(v,target,g,cap,up ? lo : hi,start,tick);
      mid = sample(v,target,g,cap,0.5,start,tick);
      last = sample(v,target,g,cap,up ? hi : lo,start,tick);
      if (first < 0 || mid < 0 || last <= first || $abs(target-(up ? vdd : 0.0)) > 1e-6)
        $fatal(1,"pin.function or crossing %0d",id);
      $display("TIMING %0d %.9f %.9f",id,mid-start-slew*derate/(2.0*(hi-lo)),(last-first)/derate);
    end
  endtask
  initial begin
    if (!$test$plusargs("tick=10fs")) $fatal;
    tick_fs = 10;
"#,
        c.pins.len() - 1,
        c.name,
        s.rails[0],
        s.lo,
        s.hi,
        s.derate,
        s.settle * 1e12
    );
    for mask in 0..1 << c.pins.len() {
        let value = if (c.logic)(mask) { "vdd" } else { "0.0" };
        writeln!(
            tb,
            r#"    init=1; stim={mask}; #1;
    if ($abs($bitstoreal(pair[63:0])/$bitstoreal(pair[127:64])-{value}) > 1e-6)
      $fatal(1,"pin.function sv {}/y/{:.9}V mask {mask}");"#,
            c.name, s.rails[0]
        )?;
    }
    for (i, p) in probes.iter().enumerate() {
        let (a, b) = p.masks();
        writeln!(
            tb,
            "    probe({i}, {a}, {b}, {}, {:.16e}, {:.16e});",
            u8::from(p.rise),
            p.slew * 1e12,
            p.load * 1e15
        )?;
    }
    tb.push_str("  end\nendmodule\n");
    for (name, text) in [
        (
            "portable_norton.sv",
            include_str!("../cosim/portable_norton.sv"),
        ),
        ("cell.sv", sv),
        ("bench.sv", &tb),
    ] {
        fs::write(stage.0.join(name), text)?;
    }
    external::run(
        &stage,
        "iverilog",
        &[
            "-g2012",
            "-s",
            "bench",
            "-o",
            "sim",
            "portable_norton.sv",
            "cell.sv",
            "bench.sv",
        ],
    )?;
    let log = external::run(&stage, "vvp", &["sim", "+tick=10fs"])?;
    let mut results = Vec::new();
    for line in log.lines().filter(|l| !l.trim().is_empty()) {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        let ["TIMING", id, d, t] = fields[..] else {
            return Err(format!("invalid SV report {line}").into());
        };
        if id.parse::<usize>()? != results.len() {
            return Err("unexpected SV key".into());
        }
        results.push(Timing {
            delay: external::finite(d)?,
            slew: external::finite(t)?,
        });
    }
    Ok(results)
}
