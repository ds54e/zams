`ifndef ZAMS_PORTABLE_NORTON_SV
`define ZAMS_PORTABLE_NORTON_SV
// Fixed-width DUT contributions for simulators without user-defined nettypes.
// The host voltage is a separate input, never a term of either sum.
package zams_norton_pkg;
  // RUNNER_V4 uses {aval,bval} per word, with bit zero in word zero.
  // Keep both planes explicit for two-state simulators. Resolve equal-strength
  // drivers by collecting possible ones and zeros (X contributes to both,
  // Z contributes to neither). The operation is associative and commutative.
  function automatic [127:0] logic_resolve(input [127:0] left, right);
    reg [63:0] ones, zeros;
    ones = left[127:64] | right[127:64];
    zeros = ~(left[127:64] ^ left[63:0]) | ~(right[127:64] ^ right[63:0]);
    return {ones, ~(ones ^ zeros)};
  endfunction

`ifndef VERILATOR
  function automatic [127:0] logic_planes(input [63:0] value);
    reg [63:0] aval, bval;
    integer k;
    for (k = 0; k < 64; k = k + 1) begin
      aval[k] = value[k] === 1'b1 || value[k] === 1'bx;
      bval[k] = value[k] === 1'bz || value[k] === 1'bx;
    end
    return {aval, bval};
  endfunction

  function automatic [63:0] logic_unpack(input [63:0] aval, bval);
    reg [63:0] value;
    integer k;
    // Shift one four-state bit into the high end on each iteration.
    value = '0;
    for (k = 0; k < 64; k = k + 1)
      value = {bval[k] ? (aval[k] ? 1'bx : 1'bz) : aval[k], value[63:1]};
    return value;
  endfunction
`endif

  // Real and wreal ports share binary64 transport, including signed zero.
  function automatic [63:0] real_bits(input real value);
    return $realtobits(value);
  endfunction

  function automatic real real_from_bits(input [63:0] bits);
    return $bitstoreal(bits);
  endfunction

  localparam [63:0] NORTON_NAN = 64'h7ff8000000000000;

  function automatic bit norton_finite(input real x);
    reg [63:0] bits;
    bits = $realtobits(x);
    return bits[62:52] != 11'h7ff;
  endfunction

  // Packed norton_net contribution, conductance above injected current.
  function automatic [127:0] norton_pair(input real g_eq, i_eq);
    if (!norton_finite(g_eq) || g_eq < 0.0 || !norton_finite(i_eq))
      return {NORTON_NAN, NORTON_NAN};
    return {real_bits(g_eq), real_bits(i_eq)};
  endfunction

  function automatic [127:0] norton_thv(input logic en, input real v, r);
    if (en === 1'b0) return 128'b0;
    if (en !== 1'b1 || !norton_finite(v) || !norton_finite(r) || r <= 0.0)
      return {NORTON_NAN, NORTON_NAN};
    return norton_pair(1.0 / r, v / r);
  endfunction

  function automatic [127:0] norton_isrc(input logic en, input real i);
    if (en === 1'b0) return 128'b0;
    if (en !== 1'b1 || !norton_finite(i)) return {NORTON_NAN, NORTON_NAN};
    return norton_pair(0.0, i);
  endfunction

  // Packed in Drive order, with C in the least significant word.
  function automatic [319:0] ee_abs(input logic en, input real v,r,c);
    if (!norton_finite(c) || c < 0.0) return {5{NORTON_NAN}};
    return {128'b0,norton_thv(en,v,r),real_bits(c)};
  endfunction
  function automatic [319:0] ee_supply(input logic en,input real alpha,r,c);
    if (!norton_finite(c) || c < 0.0) return {5{NORTON_NAN}};
    if (en === 1'b0) return {256'b0,real_bits(c)};
    if (en !== 1'b1 || !norton_finite(alpha) || alpha < 0.0 || alpha > 1.0 ||
        !norton_finite(r) || r <= 0.0) return {5{NORTON_NAN}};
    return {real_bits(alpha/r),real_bits((1.0-alpha)/r),128'b0,real_bits(c)};
  endfunction
  function automatic [319:0] electrical_isrc(input logic en,input real i);
    return {128'b0,norton_isrc(en,i),64'b0};
  endfunction
  function automatic [319:0] electrical_thv(input logic en,input real v,r);
    return ee_abs(en,v,r,0.0);
  endfunction
endpackage

module __zams_ee_resolve #(parameter integer N = 1)
    (input wire [320*N-1:0] drivers, output wire [63:0] up, down, g, j, c);
  // Match NortonNet::resolve independently for G and J. Sort by descending
  // magnitude, negative first on ties, then use Neumaier compensation.
  // Xezim 0.12.0 returns zero for real $abs. Keep the comparison in real arithmetic.
  function automatic real magnitude(input real x);
    return x < 0.0 ? -x : x;
  endfunction

  function automatic [63:0] total(input [320*N-1:0] d, input integer offset);
    real terms [0:N-1];
    real x, s, c, t;
    reg [63:0] bits;
    integer k, i;
    for (k = 0; k < N; k = k + 1) terms[k] = 0.0;
    for (k = 0; k < N; k = k + 1) begin
      bits = d[320*k + offset +: 64];
      if (^bits === 1'bx || bits[62:52] == 11'h7ff) return zams_norton_pkg::NORTON_NAN;
      x = $bitstoreal(bits);
      if (offset != 64 && x < 0.0) return zams_norton_pkg::NORTON_NAN;
      i = k;
      while (i > 0 && (magnitude(terms[i-1]) < magnitude(x) ||
             (magnitude(terms[i-1]) == magnitude(x) && terms[i-1] > x))) begin
        terms[i] = terms[i-1];
        i = i - 1;
      end
      terms[i] = x;
    end
    s = 0.0;
    c = 0.0;
    for (k = 0; k < N; k = k + 1) begin
      x = terms[k];
      t = s + x;
      if (magnitude(s) >= magnitude(x)) c = c + ((s - t) + x);
      else c = c + ((x - t) + s);
      s = t;
    end
    if (!zams_norton_pkg::norton_finite(s + c)) return zams_norton_pkg::NORTON_NAN;
    return $realtobits(s + c);
  endfunction
  assign up = total(drivers, 256);
  assign down = total(drivers, 192);
  assign g = total(drivers, 128);
  assign j = total(drivers, 64);
  assign c = total(drivers, 0);
endmodule

module __zams_norton_resolve #(parameter integer N = 1)
    (input wire [128*N-1:0] drivers, output wire [63:0] g, j);
  wire [320*N-1:0] terms;
  for (genvar i=0; i<N; i=i+1)
    assign terms[320*i +: 320] = {128'b0,drivers[128*i +: 128],64'b0};
  __zams_ee_resolve #(N) sum(terms,,,g,j,);
endmodule
`endif
