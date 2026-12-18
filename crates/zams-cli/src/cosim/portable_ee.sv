// Fixed-width DUT contributions for simulators without user-defined nettypes.
// The host voltage is a separate input, never a term of either sum.
package zams_ee_pkg;
  localparam [63:0] INVALID = 64'h7ff8000000000000;

  function automatic bit ee_finite(input real x);
    reg [63:0] bits;
    bits = $realtobits(x);
    return bits[62:52] != 11'h7ff;
  endfunction

  function automatic [127:0] ee_thv(input logic en, input real v, r);
    if (en === 1'b0) return 128'b0;
    if (en !== 1'b1 || !ee_finite(v) || !ee_finite(r) || r <= 0.0)
      return {INVALID, INVALID};
    return {$realtobits(1.0 / r), $realtobits(v / r)};
  endfunction

  function automatic [127:0] ee_isrc(input logic en, input real i);
    if (en === 1'b0) return 128'b0;
    if (en !== 1'b1 || !ee_finite(i)) return {INVALID, INVALID};
    return {64'b0, $realtobits(i)};
  endfunction
endpackage

module __zams_ee_resolve #(parameter integer N = 1)
    (input wire [128*N-1:0] drivers, output wire [63:0] g, j);
  // Match EEnet::resolve independently for G and J. Sort by descending
  // magnitude, negative first on ties, then use Neumaier compensation.
  // Xezim 0.11.7 ignores $abs. Keep the comparison in real arithmetic.
  function automatic real magnitude(input real x);
    return x < 0.0 ? -x : x;
  endfunction

  function automatic [63:0] total(input [128*N-1:0] d, input integer offset);
    real terms [0:N-1];
    real x, s, c, t;
    reg [63:0] bits;
    integer k, i;
    for (k = 0; k < N; k = k + 1) begin
      bits = d[128*k + offset +: 64];
      if (^bits === 1'bx || bits[62:52] == 11'h7ff) return zams_ee_pkg::INVALID;
      x = $bitstoreal(bits);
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
    return $realtobits(s + c);
  endfunction
  assign g = total(drivers, 64);
  assign j = total(drivers, 0);
endmodule
