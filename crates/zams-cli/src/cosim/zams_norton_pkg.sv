// For standalone builds add this directory to the simulator include path.
// The CLI stages the selected implementation directly in its build directory.
`ifdef __ICARUS__
`include "portable_norton.sv"
`elsif VERILATOR
`include "portable_norton.sv"
`else
// Scalar electrical net. Positive current flows into the mapped node.
package zams_norton_pkg;
  // RUNNER_V3 uses {aval,bval} per word, with bit zero in word zero.
  // Keep both planes explicit for two-state simulators. Resolve equal-strength
  // drivers by collecting possible ones and zeros (X contributes to both,
  // Z contributes to neither). The operation is associative and commutative.
  function automatic [127:0] logic_resolve(input [127:0] left, right);
    reg [63:0] ones, zeros;
    ones = left[127:64] | right[127:64];
    zeros = ~(left[127:64] ^ left[63:0]) | ~(right[127:64] ^ right[63:0]);
    return {ones, ~(ones ^ zeros)};
  endfunction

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
    // Xezim 0.11.8 turns Z into X on indexed writes to a local vector.
    value = '0;
    for (k = 0; k < 64; k = k + 1)
      value = {bval[k] ? (aval[k] ? 1'bx : 1'bz) : aval[k], value[63:1]};
    return value;
  endfunction

  // Real and wreal ports share binary64 transport, including signed zero.
  function automatic [63:0] real_bits(input real value);
    return $realtobits(value);
  endfunction

  function automatic real real_from_bits(input [63:0] bits);
    return $bitstoreal(bits);
  endfunction

  localparam int NORTON_HIZ=0, NORTON_THV=1, NORTON_ISRC=2, NORTON_HOST=3, NORTON_PAIR=4, NORTON_INVALID=-1;
  typedef struct {
    real V, I, R;
    int role;
    real G, J, up, down, C; // resolved DUT Norton pair, excluding the host
  } norton_t;

  // Keep enable inside the function. Xezim 0.11.7 can silently zero a
  // conditional expression with unpacked struct operands.
  function automatic norton_t norton_thv(input logic en, input real v, r);
    if (en === 1'b0) return '{0.0,0.0,0.0,NORTON_HIZ,0.0,0.0,0.0,0.0,0.0};
    if (en !== 1'b1) return '{0.0,0.0,0.0,NORTON_INVALID,0.0,0.0,0.0,0.0,0.0};
    return '{v,0.0,r,NORTON_THV,0.0,0.0,0.0,0.0,0.0};
  endfunction

  function automatic norton_t norton_isrc(input logic en, input real i);
    if (en === 1'b0) return '{0.0,0.0,0.0,NORTON_HIZ,0.0,0.0,0.0,0.0,0.0};
    if (en !== 1'b1) return '{0.0,0.0,0.0,NORTON_INVALID,0.0,0.0,0.0,0.0,0.0};
    return '{0.0,i,0.0,NORTON_ISRC,0.0,0.0,0.0,0.0,0.0};
  endfunction

  function automatic norton_t norton_host(input real v);
    return '{v,0.0,0.0,NORTON_HOST,0.0,0.0,0.0,0.0,0.0};
  endfunction

  function automatic bit norton_finite(input real x);
    logic [63:0] bits;
    bits = $realtobits(x);
    return bits[62:52] != 11'h7ff;
  endfunction

  // A resolved DUT contribution can cross another boundary directly,
  // without reconstructing a voltage and resistance (G_eq may be zero).
  function automatic norton_t norton_pair(input real g_eq, i_eq);
    return '{0.0,0.0,0.0,NORTON_PAIR,g_eq,i_eq,0.0,0.0,0.0};
  endfunction

  function automatic norton_t ee_abs(input logic en,input real v,r,c);
    norton_t d;
    d = norton_thv(en,v,r);
    d.C = c;
    return d;
  endfunction

  function automatic norton_t ee_supply(input logic en,input real alpha,r,c);
    norton_t d;
    d = norton_pair(0.0,0.0);
    d.C = c;
    if (en === 1'b0) return d;
    if (en !== 1'b1 || !norton_finite(alpha) || alpha < 0.0 || alpha > 1.0 ||
        !norton_finite(r) || r <= 0.0) d.role=NORTON_INVALID;
    else begin
      d.up = alpha/r;
      d.down = (1.0-alpha)/r;
    end
    return d;
  endfunction

  // Canonical order for each coordinate, then Neumaier compensation.
  function automatic real norton_sum(input real terms[]);
    real s, c, x, t;
    int lo, hi;
    lo = 0;
    hi = terms.size() - 1;
    s = 0.0;
    c = 0.0;
    foreach (terms[k]) begin
      // Take the larger magnitude end first (negative first on ties).
      // Cancel opposing rails before accumulating smaller residuals.
      if (-terms[lo] >= terms[hi]) begin
        x = terms[lo];
        lo++;
      end else begin
        x = terms[hi];
        hi--;
      end
      t = s + x;
      if ((s >= x && s >= -x) || (s <= x && s <= -x)) c += (s - t) + x;
      else c += (x - t) + s;
      s = t;
    end
    return s + c;
  endfunction

  function automatic norton_t norton_resolve(input norton_t d[]);
    norton_t a;
    real g[], j[], up[], down[], cap[];
    bit bad;
    a = '{0.0,0.0,0.0,NORTON_HIZ,0.0,0.0,0.0,0.0,0.0};
    bad = 0;
    up = new[d.size()];
    down = new[d.size()];
    cap = new[d.size()];
    g = new[d.size()];
    j = new[d.size()];
    foreach (d[k]) begin
      if (!norton_finite(d[k].C) || d[k].C < 0.0 ||
          !norton_finite(d[k].up) || d[k].up < 0.0 ||
          !norton_finite(d[k].down) || d[k].down < 0.0) bad = 1;
      cap[k]=d[k].C;
      up[k]=d[k].up;
      down[k]=d[k].down;
      case (d[k].role)
        NORTON_HIZ: ;
        NORTON_HOST: begin
          if (a.role == NORTON_HOST || !norton_finite(d[k].V)) bad = 1;
          a.role = NORTON_HOST;
          a.V = d[k].V;
        end
        NORTON_THV: begin
          if (!norton_finite(d[k].R) || d[k].R <= 0.0 || !norton_finite(d[k].V)) bad = 1;
          else begin
            g[k] = 1.0 / d[k].R;
            j[k] = d[k].V / d[k].R;
          end
        end
        NORTON_PAIR: begin
          if (!norton_finite(d[k].G) || d[k].G < 0.0 || !norton_finite(d[k].J)) bad = 1;
          else begin
            g[k] = d[k].G;
            j[k] = d[k].J;
          end
        end
        NORTON_ISRC: begin
          if (!norton_finite(d[k].I)) bad = 1;
          else j[k] = d[k].I;
        end
        default: bad = 1;
      endcase
    end
    cap.sort();
    up.sort();
    down.sort();
    a.C=norton_sum(cap);
    a.up=norton_sum(up);
    a.down=norton_sum(down);
    if (!norton_finite(a.C) || !norton_finite(a.up) || !norton_finite(a.down)) bad=1;
    g.sort();
    j.sort();
    a.G = norton_sum(g);
    a.J = norton_sum(j);
    if (bad || !norton_finite(a.G) || !norton_finite(a.J)) a.role = NORTON_INVALID;
    return a;
  endfunction
  nettype norton_t EEnet with norton_resolve;
  nettype norton_t norton_net with norton_resolve;
endpackage
`endif
