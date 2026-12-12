// Scalar electrical net. Positive current flows into the mapped node.
package zams_ee_pkg;
  localparam int EE_HIZ=0, EE_THV=1, EE_ISRC=2, EE_HOST=3, EE_INVALID=-1;
  typedef struct {
    real V, I, R;
    int role;
    real G, J; // resolved DUT Norton pair, excluding the host
  } EEstruct;

  // Keep enable inside the function. Xezim 0.11.7 can silently zero a
  // conditional expression with unpacked struct operands.
  function automatic EEstruct ee_thv(input logic en, input real v, r);
    if (en === 1'b0) return '{0.0,0.0,0.0,EE_HIZ,0.0,0.0};
    if (en !== 1'b1) return '{0.0,0.0,0.0,EE_INVALID,0.0,0.0};
    return '{v,0.0,r,EE_THV,0.0,0.0};
  endfunction

  function automatic EEstruct ee_isrc(input logic en, input real i);
    if (en === 1'b0) return '{0.0,0.0,0.0,EE_HIZ,0.0,0.0};
    if (en !== 1'b1) return '{0.0,0.0,0.0,EE_INVALID,0.0,0.0};
    return '{0.0,i,0.0,EE_ISRC,0.0,0.0};
  endfunction

  function automatic EEstruct ee_host(input real v);
    return '{v,0.0,0.0,EE_HOST,0.0,0.0};
  endfunction

  function automatic bit ee_finite(input real x);
    logic [63:0] bits;
    bits = $realtobits(x);
    return bits[62:52] != 11'h7ff;
  endfunction

  // Canonical order for each coordinate, then Neumaier compensation.
  function automatic real ee_sum(input real terms[]);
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

  function automatic EEstruct EEresolv(input EEstruct d[]);
    EEstruct a;
    real g[], j[];
    bit bad;
    a = '{0.0,0.0,0.0,EE_HIZ,0.0,0.0};
    bad = 0;
    g = new[d.size()];
    j = new[d.size()];
    foreach (d[k]) begin
      case (d[k].role)
        EE_HIZ: ;
        EE_HOST: begin
          if (a.role == EE_HOST || !ee_finite(d[k].V)) bad = 1;
          a.role = EE_HOST;
          a.V = d[k].V;
        end
        EE_THV: begin
          if (!ee_finite(d[k].R) || d[k].R <= 0.0 || !ee_finite(d[k].V)) bad = 1;
          else begin
            g[k] = 1.0 / d[k].R;
            j[k] = d[k].V / d[k].R;
          end
        end
        EE_ISRC: begin
          if (!ee_finite(d[k].I)) bad = 1;
          else j[k] = d[k].I;
        end
        default: bad = 1;
      endcase
    end
    g.sort();
    j.sort();
    a.G = ee_sum(g);
    a.J = ee_sum(j);
    if (bad || !ee_finite(a.G) || !ee_finite(a.J)) a.role = EE_INVALID;
    return a;
  endfunction
  nettype EEstruct EEnet with EEresolv;
endpackage
