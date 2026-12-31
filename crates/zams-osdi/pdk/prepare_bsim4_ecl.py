#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0 OR MIT
"""Build the UC Berkeley BSIM Research Group's BSIM4 4.8.3 offline.

    python3 crates/zams-osdi/pdk/prepare_bsim4_ecl.py "$ZAMS_OSDI_DIR" target/bsim4_ecl.osdi
    python3 crates/zams-osdi/pdk/prepare_bsim4_ecl.py --provenance-check "$ZAMS_OSDI_DIR"

Requires the pinned osdi.h and tarballs/ngspice-47.tar.gz, Python 3.9+
and either a C11 compiler with an ELF linker or an x64 MSVC developer prompt.
Linux x86-64 builds also require GNU objdump and as. The default on this
platform is a portable x86-64-v2 library with a .x86-64-v3.osdi companion.
Keep both files together for CPU dispatch in Zams. A SHA-256 or lifecycle
sidecar on the named library pins v2. Use --march for a single target.
Load bsim4_ecl for quasi-static level 54/14 MOS cards. VERSION=4.5 enables
legacy access noise for SKY130.
TNOIMOD=2 exports the coherent pair as noise opvars. NQS is unsupported. See bsim4_ecl.sha256 for
the individual ECL-2.0 inputs. Generated objects contain Berkeley code.
"""
import argparse
import ast
import hashlib
import os
from pathlib import Path
import platform
import re
import shlex
import subprocess
import sys
import tarfile
import tempfile

HERE = Path(__file__).resolve().parent
ARCHIVE = "894e649651f1838a14095e5a5439e7d3aa63e87ede14d283173fda4fcdef675f"
ABI = "0f3eeb9ef3c9f0bea9b3c59f34c632555e2367f6e28722e219d8c3f1d655a16f"


def checked(data, digest):
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch, expected {digest}")
    return data


def sources(root):
    from io import BytesIO
    archive = checked((root / "tarballs/ngspice-47.tar.gz").read_bytes(), ARCHIVE)
    src = {}
    with tarfile.open(fileobj=BytesIO(archive), mode="r:gz") as tar:
        for line in (HERE / "bsim4_ecl.sha256").read_text().splitlines():
            if line.startswith("#"):
                continue
            digest, license_id, name = line.split()
            member = tar.getmember("ngspice-47/src/spicelib/devices/bsim4/" + name)
            if not member.isfile() or license_id != "ECL-2.0":
                raise ValueError(name)
            data = checked(tar.extractfile(member).read(), digest).decode()
            if "ECL-2.0" not in data or "BSIM4 4.8.3" not in data:
                raise ValueError(name)
            src[name] = re.sub(r'^\s*#include "ngspice/.*$', '', data, flags=re.M)
    return src


def parameters(table):
    # Preserve separate model and instance IDs for names valid at both scopes.
    inst, model = table.split("IFparm BSIM4mPTable")
    def inputs(text):
        return {n: (code, ty) for n, code, ty in re.findall(
            r'IOP[U]?\(\s*"(\w+)"\s*,\s*(\w+)\s*,\s*IF_(\w+)', text)}
    i, m = inputs(inst), inputs(model)
    m.update(type=("0", "INTEGER"), level=("0", "INTEGER"), version=("0", "REAL"))
    native = dict(re.findall(r'^OP\(\s*"(\w+)"\s*,\s*(\w+)', inst, re.M))
    op = {n: v for n, v in native.items() if n not in m}
    op.update(corl_d="0", corl_g="0", corl_tau="0", corl_mode="0")
    # Append after every existing slot. The instance selectors for cgso and
    # cgdo are distinct from the model parameters with those same names.
    for name in ("id", "vgs", "vds", "vbs", "cgg", "cgso", "cgdo"):
        op["ng_" + name] = native[name]
    params = i | m
    names = list(params) + list(op)
    yield f"enum {{ NI={len(i)}, NP={len(params)}, NO={len(op)} }};"
    yield "static OsdiParamOpvar params[] = {"
    for n in names:
        kind = "INST" if n in i else "MODEL" if n in m else "OPVAR"
        ty = params.get(n, (0, "REAL"))[1]
        yield f'{{(char*[]){{"{n}"}},0,"","",PARA_KIND_{kind}|PARA_TY_{"REAL" if ty=="REAL" else "INT"},0}},'
    yield "};"
    for key, ids in [("iid", i), ("mid", m)]:
        codes = ",".join(ids.get(n, ("0",))[0] for n in params)
        yield f"static const int {key}[] = {{{codes}}};"
    yield "static const int oid[] = {" + ",".join(op.values()) + "};"
    yield "enum {" + ",".join(f"P_{n}={j}" for j, n in enumerate(names)) + "};"


def matrix_bindings(bind):
    # CKTmkVolt assigns these node numbers before any OSDI collapses.
    nodes = "dNode gNodeExt sNode bNode dNodePrime sNodePrime gNodePrime gNodeMid bNodePrime sbNode dbNode".split()
    pattern = r"TSTALLOC\(BSIM4(\w+)Ptr,\s*BSIM4(\w+),\s*BSIM4(\w+)\)"
    return {ptr: (nodes.index(r), nodes.index(c))
            for ptr, r, c in re.findall(pattern, bind) if "qNode" not in (r, c)}


def jacobian(bindings):
    pairs = sorted(set(bindings.values()))
    # The 49 core slots include the junction cross terms. RBODYMOD
    # additionally stamps a 13-entry body network (including SB/SB, DB/DB
    # capacitances). The ABI descriptor must cover their union.
    bulk = {3, 8, 9, 10}
    body = [(r in bulk and c in bulk and (r, c) != (8, 8)) for r, c in pairs]
    if body.count(False) != 49 or body.count(True) != 13:
        raise ValueError("unexpected quasi-static BSIM4 sparsity")
    return pairs, [j for j, extra in enumerate(body) if not extra]


def jacobian_table(pairs, core):
    yield "static OsdiJacobianEntry jac[NJ] = {"
    for j, (r, c) in enumerate(pairs):
        yield f"    ENTRY({j},{r},{c}),"
    yield "};"
    yield "static const uint8_t core[] = {" + ",".join(map(str, core)) + "};"


def share_model(src, tmp):
    # The first setup has no instance. Subsequent calls start with a copy
    # of those defaults, and run only the instance portion of b4set.
    setup = src["b4set.c"]
    start = setup.index("/* process defaults of model parameters */")
    end = setup.index("DMCGeff = model->", start)
    src["b4set.c"] = (setup[:start] + "if (!BSIM4instances(model)) {\n" +
                      setup[start:end] + "}\n" + setup[end:])

    # b4temp and b4check write model fields even for a single instance.
    # Keep just the doubles also read during evaluation, beside the shared
    # size parameters. The inputs are pinned to Berkeley 4.8.3.
    loads = ("b4ld.c", "b4acld.c", "b4noi.c")
    writes = set(re.findall(r"model->(BSIM4\w+)\s*=(?!=)", src["b4temp.c"] + src["b4check.c"]))
    writes.add("BSIM4tnom")
    reads = set(re.findall(r"model->(BSIM4\w+)", "".join(src[name] for name in loads)))
    fields = sorted(writes & reads)
    if len(fields) != 52:
        raise ValueError("unexpected temperature-dependent BSIM4 fields")
    (tmp / "thermal.h").write_text("".join(f"THERMAL({field})\n" for field in fields))
    definition = src["bsim4def.h"]
    pos = definition.index("{", definition.index("struct bsim4SizeDependParam\n")) + 1
    src["bsim4def.h"] = (definition[:pos] + """
    struct {
#define THERMAL(field) double field;
#include "thermal.h"
#undef THERMAL
    } thermal;
""" + definition[pos:])
    # Carry const through the Berkeley entry points as well as their local
    # model pointers. Only setup may take a mutable card.
    src["bsim4ext.h"], count = re.subn(
        r"(extern int BSIM4(?:load|acLoad|noise)\([^;]*?)GENmodel", r"\1const GENmodel",
        src["bsim4ext.h"])
    if count != 3:
        raise ValueError("unexpected BSIM4 evaluation prototypes")
    for name in loads:
        # Pass the current instance through the call-local circuit. Never
        # link it into the shared model, even briefly.
        code = src[name].replace("BSIM4instances(model)", "ckt->instance")
        code = code.replace("GENmodel *inModel", "const GENmodel *inModel")
        code = re.sub(r"\bBSIM4model\b", "const BSIM4model", code)
        code = code.replace("struct bsim4SizeDependParam *pParam",
                            "const struct bsim4SizeDependParam *pParam")
        src[name] = re.sub(r"model->(" + "|".join(fields) + r")\b",
                           r"pParam->thermal.\1", code)


def rhs_load(load):
    # Only the 4x4 intrinsic dQ/dV table is private to this call. Redirect
    # reads as well as writes, including chained zero assignments.
    # Native TRAN and NQS still consume some of these values. In the host
    # sweep mode the compiler can drop their entire unused calculation.
    fields = [f"BSIM4c{r}{c}b" for r in "gdsb" for c in "gdsb"]
    cell = r"here->(" + "|".join(fields) + r")\b"
    load, count = re.subn(cell, r"\1", load)
    if count != 272:
        raise ValueError("unexpected intrinsic BSIM4 capacitance references")
    start = load.index("ScalingFactor = 1.0e-9;")
    return load[:start] + "double " + ", ".join(fields) + ";\n" + load[start:]


def specialize_load(load, name, selectors):
    load = load.replace("BSIM4load(", name + "(", 1)
    for selector, value in selectors.items():
        load, count = re.subn(selector + r"\b", value, load)
        if not count:
            raise ValueError(f"missing BSIM4 selector {selector}")
    return "static " + load


def sky130_constants(load):
    # Only setup-owned constants live here. In particular, dioMod=1 uses
    # the forward limits, mobMod=0 skips vtfbphi1, and cgdo/cgso, von and
    # the rest of the operating point remain mutable on the device.
    fields = """
        vjsmFwd IVjsmFwd vjdmFwd IVjdmFwd
        SjctTempRevSatCur SswTempRevSatCur SswgTempRevSatCur
        DjctTempRevSatCur DswTempRevSatCur DswgTempRevSatCur
        vbsc eta0 vth0 k2ox vfb u0temp vsattemp vtfbphi2 toxp coxp vfbzb nf
        sourceConductance drainConductance grbpd grbps grbpb grbdb grbsb m mult_i mult_q
    """.split()
    fields = ["BSIM4" + f for f in fields]
    # Evaluation reads the configured card. b4temp's overrides are
    # already in pParam. Keep model selectors and Given bits integral.
    scalars = """
        ados bdos xpart pditsl epsrox epsrsub epsrgate easub phig
        gidlclamp idovvdsc vtss vtsd vtssws vtsswd vtsswgs vtsswgd
    """.split()
    selectors = """
        type mtrlMod mtrlCompatMod cvchargeMod gidlMod tempMod tnoiMod
        pigcdGiven
    """.split()
    scalars = ["BSIM4" + f for f in scalars]
    selectors = ["BSIM4" + f for f in selectors]
    # Move the original bias-independent diode and junction C-V initializers
    # intact, including the zero-area branches and left-to-right products.
    setup = []
    derived = []
    for first, last, targets in [
        ("Nvtms = pParam", "if (SourceSatCurrent <=", "Nvtms SourceSatCurrent"),
        ("Nvtmd = pParam", "if (DrainSatCurrent <=", "Nvtmd DrainSatCurrent"),
        ("Nvtmrssws = pParam", "if ((model->BSIM4vtss -",
         "Nvtmrssws Nvtmrsswgs Nvtmrss Nvtmrsswd Nvtmrsswgd Nvtmrsd"),
        ("czbd = pParam", "MJS = pParam", "czbd czbs czbdsw czbdswg czbssw czbsswg"),
    ]:
        start = load.index(first)
        end = load.index(last, start)
        names = targets.split()
        derived.extend(names)
        block = load[start:end]
        setup.append(re.sub(r"\b(" + "|".join(names) + r")\b", r"hot->\1", block))
        load = load[:start] + "".join(f"{n} = hot->{n};\n" for n in names) + load[end:]
    load = re.sub(r"here->(" + "|".join(fields) + r")\b", r"hot->\1", load)
    setup.extend(f"hot->{field} = here->{field};\n" for field in fields)
    setup.extend(f"hot->{field} = model->{field};\n" for field in scalars + selectors)
    # Lambda and vtl on the card are only enable tests. The equations
    # use the size-dependent values. Cache the two invariant
    # square roots here too, retaining the original division roundings.
    setup.append("""
    hot->overshoot = model->BSIM4lambdaGiven && model->BSIM4lambda > 0.0;
    hot->velocity_limit = model->BSIM4vtlGiven && model->BSIM4vtl > 0.0;
    hot->no_gidl = pParam->BSIM4agidl <= 0.0 && pParam->BSIM4agisl <= 0.0;
    hot->lpe0_factor = sqrt(1.0 + pParam->BSIM4lpe0 / pParam->BSIM4leff);
    hot->lpeb_factor = sqrt(1.0 + pParam->BSIM4lpeb / pParam->BSIM4leff);
    """)
    # Copy the two sums verbatim. Keep cz*M/Phi left associated, and
    # cache the reverse-bias denominators without taking reciprocals.
    grading = dict(re.findall(r"\b(MJ\w+) = (pParam->thermal\.BSIM4\w+);", load))
    if len(grading) != 6:
        raise ValueError("unexpected SKY130 grading coefficients")
    for name, field in grading.items():
        setup.append(f"hot->den_{name} = 1.0 - {field};\n")
    for pin in ("s", "d"):
        expr = re.search(rf"T1 = vb{pin}_jct \* \((czb[^;]+)\);", load)[1]
        expr = re.sub(r"\bMJ\w+", lambda m: grading[m[0]], expr)
        expr = re.sub(r"\bczb\w+", r"hot->\g<0>", expr)
        setup.append(f"hot->slope_{pin} = {expr};\n")
    # Keep all 18 tunneling constants together at the end. The common
    # no-TAT residual path can leave the last two cache lines untouched.
    doubles = derived + fields + scalars
    tat = [f for f in doubles if f.startswith(("Nvtmr", "BSIM4vts")) or f.endswith("TempRevSatCur")]
    if len(tat) != 18:
        raise ValueError("unexpected SKY130 tunneling constants")
    helper = f"""
#ifdef _MSC_VER
#define SKY130_ALIGN __declspec(align(64))
#else
#define SKY130_ALIGN __attribute__((aligned(64), may_alias))
#endif
typedef struct SKY130_ALIGN {{
    double {", ".join(f for f in doubles if f not in tat)};
    double lpe0_factor, lpeb_factor;
    double slope_s, slope_d, {", ".join("den_" + name for name in grading)};
    int {", ".join(selectors)};
    bool overshoot, velocity_limit, no_gidl;
    double {", ".join(tat)};
}} HotSky130;
#undef SKY130_ALIGN
typedef char sky130_size_limit[sizeof(HotSky130)==10*64 ? 1 : -1];
static void setup_sky130(HotSky130 *hot, const BSIM4instance *here,
                         const struct bsim4SizeDependParam *pParam, const BSIM4model *model) {{
    {"".join(setup)}
}}
"""
    return helper, load, set(derived + fields), scalars + selectors


def sky130_nodes(layout):
    # Bit 2 selects the single bulk node. The four distributed-body
    # layouts retain their original indices in the host's Taylor mirror.
    body = [3, 3, 3] if layout & 4 else [8, 9, 10]
    return [0, 1, 2, 3, 4 if layout & 1 else 0, 5 if layout & 2 else 2, 1, 1, *body]


def rust_taylor(pairs):
    """Generate the Rust cells, including the last descriptor slot of each alias."""
    yield "// Generated by prepare_bsim4_ecl.py --rust-taylor. Keep native row order."
    for layout, count in enumerate((33, 39, 39, 45)):
        nodes = sky130_nodes(layout)
        slots = {(nodes[r], nodes[c]): j for j, (r, c) in enumerate(pairs)}
        if len(slots) != count:
            raise ValueError("unexpected SKY130 Taylor layout")
        yield "layout!("
        yield f"    layout_{layout},"
        cells = sorted(slots.items())
        for row in sorted({r for r, _ in slots}):
            terms = (f"({i}, {c}, {slot})" for i, ((r, c), slot) in enumerate(cells) if r == row)
            yield f"    {row} => [{', '.join(terms)}],"
        yield ");"


def sky130_rows(pairs, *, taylor):
    # The Newton current and Taylor prediction use the same compact cells.
    # Preserve setup's row-major order, including zero coefficients and the
    # source column. Even a zero product can change a zero sign.
    for layout, count in enumerate((33, 39, 39, 45)):
        nodes = sky130_nodes(layout)
        cells = sorted({(nodes[r], nodes[c]) for r, c in pairs})
        if len(cells) != count:
            raise ValueError("unexpected SKY130 row layout")
        yield f"case {layout}: {{"
        for r in range(len(nodes)):
            if taylor:
                yield f"    double f{r}=ref->f[{r}], q{r}=ref->q[{r}];"
            else:
                yield f"    double f{r}=-rhs[{r}];"
            for j, (row, c) in enumerate(cells):
                if row != r:
                    continue
                if taylor:
                    yield f"    f{r}+=ref->jr[{j}]*dv[{c}]; q{r}+=ref->jq[{j}]*dv[{c}];"
                else:
                    yield f"    f{r}+=matrix[{j}]*(v[{c}]-v[{r}]);"
            yield f"    f[{r}]=f{r};"
            if taylor:
                yield f"    q[{r}]=q{r};"
        yield "    break;\n}"


def sky130_caps(bindings, pairs, core):
    # The intrinsic four pins and the two junctions stay distinct in all
    # layouts. External aliases select the last descriptor slot, as in setup.
    names = [r+c for r in ("DP", "GP", "SP", "BP") for c in ("dp", "gp", "sp", "bp")]
    body = ["DPdb", "DBdp", "DBdb", "SPsb", "SBsp", "SBsb"]
    for layout in range(8):
        nodes = sky130_nodes(layout)
        def mapped(pair):
            return nodes[pair[0]], nodes[pair[1]]
        indices = core if layout & 4 else range(len(pairs))
        slots = {mapped(pairs[j]): j for j in indices}
        active = names if layout & 4 else names + body
        caps = {mapped(bindings[name]): "caps." + name for name in active}
        if len(caps) != len(active):
            raise ValueError("unexpected SKY130 capacitance alias")
        yield f"case {layout}:"
        for i, (pair, j) in enumerate(sorted(slots.items())):
            yield f"    SKY_CAP({i}, {j}, {caps.get(pair, '0.0')});"
        yield "    break;"


def sky130_overwrite(pairs):
    """Expand a compact five-resistor tangent into both host arrays."""
    for layout in range(4):
        nodes = sky130_nodes(layout)
        # As in setup, the last slot wins when pins collapse. The compact
        # reference is sorted by native row and column, independent of slot.
        slots = {(nodes[r], nodes[c]): j for j, (r, c) in enumerate(pairs)}
        active = {slots[pair]: i for i, pair in enumerate(sorted(slots))}
        yield f"case {layout}:"
        for matrix in ("jr", "jq"):
            for j in range(len(pairs)):
                expr = f"0.0 + ref->{matrix}[{active[j]}]" if j in active else "0.0"
                yield f"    {matrix}[{j}] = {expr};"
        yield "    break;"


def sky130_stamps(load, bindings, mode):
    """Fold the pinned scalar stamps into native row order at build time."""
    # RGATEMOD=0 selects the last gate arm. Skip the RDSMOD and NQS
    # blocks, retaining both leakage sums and the optional body network.
    start = load.index("#ifdef USE_OMP", load.index("*  Loading matrix"))
    end = load.index("line1000:", start)
    gate = load.rindex("(*(here->BSIM4GPgpPtr)", start, end)
    drain = load.index("(*(here->BSIM4DPdpPtr)", gate)
    charge = load.index("(*(here->BSIM4QqPtr)", drain)
    stamps = load[gate:load.index("}", gate)] + load[drain:charge]
    pattern = r"\(\*\(here->BSIM4(\w+)Ptr\) ([+-])= ([^;]+)\);"
    terms = re.findall(pattern, stamps)
    if len(terms) != 56 or stamps.count("Ptr)") != len(terms):
        raise ValueError("unexpected SKY130 scalar stamps")
    core = terms[:next(i for i, t in enumerate(terms) if t[0] == "DPdb")]
    if len(core) != 38:
        raise ValueError("unexpected planar scalar stamps")
    leakage = stamps[stamps.index("ggidld = here->"):stamps.index("/* stamp gidl */")]
    code = [leakage]
    if mode == "interior":
        code.append("""
        const double *v = ckt->CKTrhsOld;
        for (int r=0; r<N; r++) f[r] = -ckt->CKTrhs[r];
""")
    if mode == "rhs":
        code.append("""
        const double *v = ckt->CKTrhsOld;
        double delta[N];
        if (ckt->limited) limiter_delta(pub, v, ckt->CKTstate0, delta);
        for (int r=0; r<N; r++) {
            f[r] = -ckt->CKTrhs[r];
            lr[r] = 0.0;
        }
""")
    # D and S may independently collapse. Merge aliases *before* the
    # multiply, keeping Berkeley's +=/-= order and the initial +0.0.
    # Even empty slots and diagonals can affect the sign of a zero F.
    code.append("switch (pub->layout) {\n")
    for layout in range(4 if mode == "interior" else 8):
        nodes = sky130_nodes(layout)
        pairs = {ptr: (nodes[r], nodes[c]) for ptr, (r, c) in bindings.items()}
        sums = dict.fromkeys(pairs.values(), "0.0")
        for ptr, op, expr in (core if layout & 4 else terms):
            sums[pairs[ptr]] += f" {op} ({expr})"
        code.append(f"case {layout}:\n")
        for i, ((r, c), expr) in enumerate(sorted(sums.items())):
            if mode == "correction":
                code.append(f"lr[{r}] += ({expr}) * delta[{c}];\n")
            elif mode == "rhs":
                code.append(f"sky130_term(f, lr, v, ckt->limited ? delta : NULL, {r}, {c}, {expr});\n")
            else:
                code.append(f"matrix[{i}] = {expr};\n")
                if mode == "interior":
                    code.append(f"f[{r}] += matrix[{i}] * (v[{c}] - v[{r}]);\n")
        code.append("break;\n")
    load = load[:start] + "".join(code) + "}\n" + load[end:]
    if mode == "correction":
        # A fired limiter needs J*delta, even on an F/Q probe. Discard
        # native RHS assembly and contract each merged entry immediately.
        a = load.index("#ifdef USE_OMP", load.index("*  Loading RHS"))
        b = load.rindex("/*", a, load.index("*  Loading matrix"))
        load = load[:a] + load[b:]
        load = load.replace("BSIM4load_sky130(", "sky130_limit_rhs(", 1)
    args = {"matrix": "double *matrix", "interior": "double *matrix", "rhs": "double *f, double *q, double *lr",
            "correction": "const double *delta, double *lr"}[mode]
    return load.replace("const Sky130Bias *input)", f"const Sky130Bias *input, {args})", 1)


def sky130_rhs(full):
    rhs = rhs_load(full).replace("BSIM4load_sky130(", "BSIM4load_sky130_rhs(", 1)
    return direct_charge(rhs)


def direct_charge(rhs):
    # The QS sweep takes line850 immediately after storing charge. Only
    # the first eleven voltage states escape to the host. Keep the two
    # junction charges local and scale the actual terminal charges once.
    start = rhs.index("*(ckt->CKTstate0 + here->BSIM4qg) = qgate;")
    end = rhs.index("line850:", start)
    rhs = rhs[:start] + """
        memset(q, 0, N*sizeof *q);
        q[pub->g] = pub->scale * qgate;
        q[pub->d] = pub->scale * (qdrn - qbd);
        q[pub->s] = pub->scale * (qsrc - qbs);
        if (pub->b == 8) {
            q[pub->b] = pub->scale * qbulk;
            q[pub->sb] = pub->scale * qbs;
            q[pub->db] = pub->scale * qbd;
        } else {
            q[pub->b] = pub->scale * (qbulk + qbd + qbs);
        }
""" + rhs[end:]
    # As with the intrinsic table, keep junction and overlap derivatives
    # private so the fixed DC sweep can eliminate unused arithmetic.
    rhs = re.sub(r"\*\(ckt->CKTstate0 \+ here->BSIM4(qbs|qbd)\)", r"\1", rhs)
    rhs = re.sub(r"here->BSIM4(capbd|capbs)\b", r"\1", rhs)
    rhs = re.sub(r"here->BSIM4(cgdo|cgso) = \1;", "", rhs)
    return rhs.replace("double ceqgstot,", "double qbs, qbd, capbd, capbs;\ndouble ceqgstot,", 1)


def residual_statements(code):
    # A name filter alone is unsafe. Berkeley reuses T0..T14 for values
    # and partials, sometimes on just one arm of a conditional. Parse only
    # blocks, if/else and scalar assignments. Leave expressions opaque.
    code = re.sub(r"/\*.*?\*/|//[^\n]*", " ", code, flags=re.S)
    code = " ".join(code.split())
    pos = 0

    def take(token):
        nonlocal pos
        if not code.startswith(token, pos):
            return False
        pos += len(token)
        while pos < len(code) and code[pos] == " ":
            pos += 1
        return True

    def statement():
        if take("{"):
            block = []
            while not take("}"):
                block.extend(statement())
            return block
        if code.startswith(("if ", "if("), pos):
            take("if")
            start = pos
            if not take("("):
                raise ValueError("expected SKY130 condition")
            depth = 1
            while depth:
                char = code[pos]
                depth += (char == "(") - (char == ")")
                take(char)
            cond = code[start:pos].strip()
            yes = statement()
            no = statement() if take("else") else []
            if cond in ("(0 == 0)", "(2 == 2)", "(ChargeComputationNeeded)"):
                return yes
            if cond in ("(0)", "(calc_noise)", "(0 == 1)", "(0 == 3)", "(2 == 0)", "(2 == 1)"):
                return no
            return [(cond, yes, no)]
        end = code.index(";", pos)
        expr = code[pos:end]
        take(expr + ";")
        if not expr:
            return []
        match = re.fullmatch(r"(\w+)\s*([+*/-]?=)\s*(.+)", expr)
        if not match or "{" in expr or "}" in expr:
            raise ValueError(f"unexpected SKY130 statement: {expr}")
        return [match.groups()]

    block = []
    while pos < len(code):
        block.extend(statement())
    return block


def residual_reads(expr):
    return set(re.findall(r"(?<!->)(?<!\.)\b[A-Za-z_]\w*", expr))


def residual_equations(code, outputs, *, inputs=()):
    """Backward slice of the pinned, loop-free IV and CV assignments."""
    locals_used = set()

    def prune(block, live, indent):
        lines = []
        for name, op, expr in reversed(block):
            if name.startswith("("):
                yes, left = prune(op, live.copy(), indent + "    ")
                no, right = prune(expr, live.copy(), indent + "    ")
                if yes or no:
                    live = left | right | residual_reads(name)
                    branch = f"{indent}if {name} {{\n{yes}{indent}}}"
                    if no:
                        branch += f" else {{\n{no}{indent}}}"
                    lines.append(branch + "\n")
                continue
            # Chained assignments are all simple copies of the same double.
            *chain, value = re.split(r"\s*(?<![!<>=])=(?!=)\s*", expr)
            targets = [v for v in [name, *chain] if v in live]
            if not targets:
                continue
            if op == "=":
                live.difference_update(targets)
            live.update(residual_reads(value))
            locals_used.update(targets)
            lines.append(f"{indent}{' = '.join(targets)} {op} {value};\n")
        return "".join(reversed(lines)), live

    body, required = prune(residual_statements(code), set(outputs), "    ")
    uninitialized = (required & locals_used).difference(inputs)
    if uninitialized:
        raise ValueError(f"uninitialized SKY130 locals: {uninitialized}")
    return body, locals_used


def ax_vectors(code, outputs, inputs, *, prefix=None, carry=()):
    """Lower the pinned straight-line channel slice to masked vector C.

    Keep the expression tree, including reciprocals, intact. A branch can
    overwrite Berkeley scratch (T0 etc.) needed in its sibling or after
    the join. Blend only such live writes, not every temporary assignment.
    """
    binary = {ast.Add: "+", ast.Sub: "-", ast.Mult: "*", ast.Div: "/"}
    compare = {ast.Lt: "LT_OQ", ast.LtE: "LE_OQ", ast.Gt: "GT_OQ", ast.GtE: "GE_OQ",
               ast.Eq: "EQ_OQ", ast.NotEq: "NEQ_UQ"}
    constants = set("EPSSI EPS0 MIN_EXP MAX_EXP EXP_THRESHOLD EXPL_THRESHOLD MIN_EXPL "
                    "MAX_EXPL DELTA_1 DELTA_3 DELTA_4 MM CHARGE".split())

    def expression(text, mask, *, predicate=False):
        # This small subset has the same precedence in C and Python.
        text = text.replace("->", ".").replace("&&", " and ").replace("||", " or ")

        def emit(node):
            if isinstance(node, ast.Name):
                return f"AX_SET({node.id})" if node.id in constants else node.id
            if isinstance(node, ast.Constant):
                return f"AX_SET({node.value!r})"
            if isinstance(node, ast.Attribute):
                field = ast.unparse(node)
                for prefix, root in (("hot.", "hot->"), ("pParam.", "size->"), ("ckt.", "")):
                    if field.startswith(prefix):
                        if field == "ckt.CKTgmin":
                            return "AX_SET(in[0]->CKTgmin)"
                        return f"AX_PARAM({root}{field[len(prefix):]})"
            if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
                return f"(-{emit(node.operand)})"
            if isinstance(node, ast.BinOp):
                right = emit(node.right)
                # Mixed arms must not divide by zero on inactive lanes.
                if (isinstance(node.op, ast.Div) and mask != "AX_ALL" and
                        residual_reads(ast.unparse(node.right)) - constants):
                    right = f"AX_SELECT({mask}, {right}, AX_SET(1))"
                return f"({emit(node.left)} {binary[type(node.op)]} {right})"
            if isinstance(node, ast.Compare) and len(node.ops) == 1:
                return f"AX_CMP({emit(node.left)}, {emit(node.comparators[0])}, _CMP_{compare[type(node.ops[0])]})"
            if isinstance(node, ast.BoolOp):
                op = " & " if isinstance(node.op, ast.And) else " | "
                return "(" + op.join(condition(v) for v in node.values) + ")"
            if isinstance(node, ast.Call) and len(node.args) == 1:
                arg = emit(node.args[0])
                if node.func.id == "sqrt":
                    if mask != "AX_ALL":
                        arg = f"AX_SELECT({mask}, {arg}, AX_SET(0))"
                    return f"AX_SQRT({arg})"
                if node.func.id in ("exp", "log", "sky130_exp"):
                    fn = node.func.id
                    # log(1 + MIN_EXP) has the constant input 1 + 2^-49.
                    if fn == "log" and arg == "(AX_SET(1.0) + AX_SET(MIN_EXP))":
                        return "AX_SET(0x1.ffffffffffff8p-50)"
                    if mask != "AX_ALL":
                        arg = f"AX_SELECT({mask}, {arg}, AX_SET({int(fn == 'log')}))"
                    macro = "AX_FN" if fn == "sky130_exp" else "AX_MATH"
                    return f"{macro}({fn})({arg})"
            raise ValueError(f"unexpected SKY130 vector expression: {text}")

        def condition(node):
            value = emit(node)
            if isinstance(node, ast.Attribute):
                return f"AX_CMP({value}, AX_SET(0), _CMP_NEQ_UQ)"
            return value

        root = ast.parse(text, mode="eval").body
        return condition(root) if predicate else emit(root)

    def arm(lines, mask, save):
        if not lines:
            return []
        # Skip disabled submodels and keep expensive operations off the
        # critical path when no lane takes even a short branch.
        guard = len(lines) > 2 or any(token in line for line in lines
                                      for token in ("AX_FN", "AX_MATH", "AX_SQRT", " / "))
        result = [f"if (AX_ANY({mask})) {{" if guard else "{"]
        result += [f"    const AX_V old_{mask}_{v} = {v};" for v in sorted(save)]
        result += ["    " + line for line in lines]
        result += [f"    {v} = AX_SELECT({mask}, {v}, old_{mask}_{v});" for v in sorted(save)]
        return result + ["}"]

    def block(statements, live, mask):
        lines, writes = [], set()
        for name, op, expr in reversed(statements):
            if name.startswith("("):
                yes, no = f"{mask}_y", f"{mask}_n"
                left, before_l, wl = block(op, live.copy(), yes)
                right, before_r, wr = block(expr, live.copy(), no)
                cond = expression(name, mask, predicate=True)
                group = ["{", f"    const AX_M {yes} = {mask} & {cond};"]
                if right:
                    group.append(f"    const AX_M {no} = {mask} ^ {yes};")
                group += ["    " + line for line in arm(left, yes, wl & before_r)]
                group += ["    " + line for line in arm(right, no, wr & live)]
                lines = group + ["}"] + lines
                live = before_l | before_r | residual_reads(name)
                writes.update(wl | wr)
            else:
                *chain, value = re.split(r"\s*(?<![!<>=])=(?!=)\s*", expr)
                targets = {name, *chain}
                writes.update(targets)
                if op == "=":
                    live.difference_update(targets)
                live.update(residual_reads(value))
                lines.insert(0, f"{' = '.join([name, *chain])} {op} {expression(value, mask)};")
        return lines, live, writes

    lines, live, writes = block(residual_statements(code), set(outputs), "AX_ALL")
    if prefix is not None:
        # The optional IV block consumes these values before C-V reuses
        # them. Keep them live at the split, including on partial writes.
        boundary = [f"iv[{i}] = {v};" for i, v in enumerate(carry)]
        before, live, assigned = block(residual_statements(prefix), live | set(carry) | {"Vgst", "n"}, "AX_ALL")
        writes.update(assigned)
        lines = before + boundary + ["AX_CUTOFF();"] + lines
    required = live - constants - set("hot pParam ckt sqrt exp log sky130_exp".split())
    if required - set(inputs):
        raise ValueError(f"missing SKY130 vector inputs: {required - set(inputs)}")
    variables = sorted(writes - set(inputs))
    declarations = ["AX_V " + ", ".join(f"{v}=AX_SET(0)" for v in variables[i:i+5]) + ";"
                    for i in range(0, len(variables), 5)]
    return "\n".join(declarations + lines) + "\n"


def math_tables(tmp):
    """Split correctly rounded decimal constants for the binary64 kernels."""
    from decimal import Decimal, localcontext
    import struct

    def binary(bits):
        return Decimal(struct.unpack(">d", bits.to_bytes(8, "big"))[0])

    with localcontext() as ctx:
        ctx.prec = 80
        ln2 = Decimal(2).ln()
        tables = {name: [] for name in ("exp_hi", "exp_tail", "log_inv", "log_hi", "log_lo")}
        for i in range(128):
            a = (ln2 * i / 128).exp()
            tables["exp_hi"].append(float(a))
            tables["exp_tail"].append(float(a / Decimal(float(a)) - 1))

        for i in range(256):
            left = 0x3fe6000000000000 + (i << 44)
            lo, hi = binary(left), binary(left + (1 << 44))
            inv = (512 / (lo + hi)).to_integral_value() / 256
            # m*inv is on a 2^-61 (below one) or 2^-60 grid.
            bound = max(abs(lo * inv - 1), abs(hi * inv - 1))
            assert bound <= min(Decimal("0.01"), Decimal(1) / (256 if lo < 1 else 128))
            a = -inv.ln()
            high = (a * 2**42).to_integral_value() / 2**42
            tables["log_inv"].append(float(inv))
            tables["log_hi"].append(float(high))
            tables["log_lo"].append(float(a - high))

        (tmp / "bsim4_math_tables.h").write_text("".join(
            f"static const double det_{name}[{len(table)}] = {{\n" +
            "".join(f"    {v.hex()},\n" for v in table) + "};\n"
            for name, table in tables.items()))


# The intrinsic values have the same ordering as SkyChannel. Retain the
# native source-column capacitances and physical leakage slopes directly.
# Reconstructing them from a different set of partials changes roundoff.
AX_VALUES = "cdrain BSIM4csub BSIM4Igidl BSIM4Igisl qgate qdrn qbulk BSIM4von".split()
AX_SLOPES = ("gm gds gmbs gbgs gbds gbbs ggidld ggidlg ggidlb ggisls ggislg ggislb "
             "cggb cgdb cgsb cdgb cddb cdsb cbgb cbdb cbsb").split()
AX_RESISTIVE = [v for v in AX_SLOPES if v.startswith("g")]
AX_JUNCTION = "BSIM4cbs BSIM4cbd BSIM4gbs BSIM4gbd qbs qbd BSIM4capbs BSIM4capbd qgdo qgso cgdo cgso".split()
AX_JUNCTION_VALUES = "BSIM4cbs BSIM4cbd qbs qbd qgdo qgso".split()


def guard_dits(code):
    # Only the enabled DITS path consumes the bounded exponential.
    start = code.index("T0 = pParam->BSIM4pditsd * Vds;")
    guard = code.index("if (pParam->BSIM4pdits > MIN_EXP)", start)
    then = code.index("{", guard) + 1
    return code[:start] + code[guard:then] + code[start:guard] + code[then:]


def ax_derivatives(load, tmp):
    """Lower the actual analytical partials, with no finite differences."""
    matrix = load[load.index("BSIM4load_sky130("):load.index("BSIM4load_sky130_table(")]

    def span(first, last):
        start = matrix.index(first)
        return matrix[start:matrix.index(last, start)]

    def packed(code, outputs, inputs, targets):
        body, _ = residual_equations(code, outputs)
        kernel = ax_vectors(body, outputs, inputs)
        kernel += "for (int i=0; i<count; ++i) {\n"
        for lhs, rhs in zip(targets, outputs):
            kernel += f"    in[i]->{lhs} = {rhs}[i];\n"
        return kernel + "}\n"

    def dexp(match):
        arg, val, slope = match.groups()
        return f"""
        if ({arg} > EXP_THRESHOLD) {{
            {val} = MAX_EXP*(1.0+{arg}-EXP_THRESHOLD);
            {slope} = MAX_EXP;
        }} else if ({arg} < -EXP_THRESHOLD) {{
            {val} = MIN_EXP;
            {slope} = 0;
        }} else {{
            {val} = exp({arg});
            {slope} = {val};
        }}"""

    def expand(code):
        return re.sub(r"DEXP\((\w+), (\w+), (\w+)\);", dexp, code.replace("here->", ""))

    # Keep both derivative outputs of the two poly-depletion calls.
    poly = load[load.index("int BSIM4polyDepletion(\n"):]
    poly = poly[poly.index("/* Poly Gate Si Depletion Effect */"):poly.index("return(0);")]
    poly = re.sub(r"\bT(\d+)\b", r"poly\1", poly)
    poly = poly.replace("*Vgs_eff =", "Vgs_eff =").replace("*dVgs_eff_dVg =", "dVgs_eff_dVg =")
    iv = span("/* End of diode DC model */", "/* Calculate Rg */")
    for gate in ("vgs", "vgd"):
        args = dict(phi="T0", ngate="pParam->BSIM4ngate", epsgate="T1",
                    coxe="pParam->thermal.BSIM4coxe", Vgs=gate,
                    Vgs_eff=f"{gate}_eff", dVgs_eff_dVg=f"d{gate}_eff_dvg")
        call = f"BSIM4polyDepletion(T0, pParam->BSIM4ngate, T1, pParam->thermal.BSIM4coxe, {gate}, &{gate}_eff, &d{gate}_eff_dvg);"
        if iv.count(call) != 1:
            raise ValueError("unexpected derivative poly call")
        iv = iv.replace(call, re.sub(r"\b(\w+)\b", lambda m: args.get(m[1], m[0]), poly))

    leakage = span("/* GIDL/GISL Models */", "/* Calculate gate tunneling current */")
    cv = span("if (hot->BSIM4nf != 1.0)\n          {   cdrain", "here->BSIM4csgb = - here->BSIM4cggb")
    code = "vbd = vbs - vds; vgd = vgs - vds;" + guard_dits(iv) + leakage + cv
    code = code.replace("goto finished;", "").replace(" || (!ChargeComputationNeeded)", "")
    code = code.replace("double AbovVgst2Vtm =", "AbovVgst2Vtm =")
    for name, slopes in [("jac", AX_SLOPES), ("exact", AX_RESISTIVE)]:
        outputs = AX_VALUES + ["BSIM4" + v for v in slopes]
        targets = [f"out.value[{i}]" for i in range(len(AX_VALUES))] + ["slopes." + v for v in slopes]
        (tmp / f"sky130_ax_{name}.h").write_text(packed(expand(code), outputs, ["vgs", "vds", "vbs"], targets))

    # The same two physical junctions feed either path and never reverse.
    diode = span("/* Source/drain junction diode DC model begins */", "/* End of diode DC model */")
    diode = re.sub(r"switch\(1\).*?case 1:(.*?)break;.*?default: break;\s*}", r"\1", diode, flags=re.S)
    start = diode.index("Nvtmrssws = hot->")
    diode = diode[:start] + "if (no_tat == 0) {" + diode[start:] + "}"
    cv = span("/* Calculate junction C-V */", "/*\n           *  check convergence")
    cv = re.sub(r"\*\(ckt->CKTstate0 \+ here->BSIM4(qbs|qbd)\)", r"\1", cv)
    cv = re.sub(r"/ \(1\.0 - (MJ\w+)\)", r"/ hot->den_\1", cv)
    for pin in ("s", "d"):
        cv = re.sub(rf"T1 = vb{pin}_jct \* \(czb[^;]+\);", f"T1 = vb{pin}_jct * hot->slope_{pin};", cv)
    overlap = span("if (0 == 3)\n      {\n              vgdx", "here->BSIM4cgdo = cgdo;")
    args = ["vgd", "vgs", "vbs_jct", "vbd_jct", "no_tat"]
    targets = ["junction." + v for v in AX_JUNCTION]
    equations = expand(diode + cv + overlap)
    (tmp / "sky130_ax_junction.h").write_text(packed(equations, AX_JUNCTION, args, targets))
    # A probe needs neither diode conductances nor junction/overlap
    # capacitances. Slice away their dependencies before vector lowering.
    equations = re.sub(r"BSIM4gb([sd]) \* vb\1_jct", r"ckt->CKTgmin * vb\1_jct", equations)
    targets = ["junction." + v for v in AX_JUNCTION_VALUES]
    (tmp / "sky130_ax_rhs.h").write_text(packed(equations, AX_JUNCTION_VALUES, args, targets))


def ax_parameters(tmp):
    """Derive a single setup image from all the vector equation inputs."""
    # Keep IV fields first. A group compacted after cutoff only needs this
    # prefix, while a complete tile serves both Jacobians and probes.
    fields = {}

    def index(match):
        source = match[1]
        if not source.startswith(("hot->", "size->")) and source != "CKTtemp":
            raise ValueError(f"non-setup SIMD input {source}")
        return "AX_PARAM(%d)" % fields.setdefault(source, len(fields))

    for name in ("iv", "bias", "rhs", "jac", "junction", "exact"):
        path = tmp / f"sky130_ax_{name}.h"
        path.write_text(re.sub(r"AX_PARAM\(([^)]+)\)", index, path.read_text()))
        if name == "iv":
            iv_count = len(fields)
    (tmp / "sky130_ax_params.h").write_text(f"""
enum {{ AX_IV_FIELDS={iv_count}, AX_FIELDS={len(fields)} }};
typedef struct {{ uint64_t id; double field[AX_FIELDS]; }} AxParams;
static inline void ax_parameters(AxParams *out, const HotSky130 *hot,
                                 const struct bsim4SizeDependParam *size, double CKTtemp) {{
""" + "".join(f"    out->field[{i}] = {field};\n" for field, i in fields.items()) + "}\n")


def ax_publish(matrix, *, exact=False):
    """Resume the native QS current and stamp equations after packed IV/CV."""
    # The physical pin layout, additive row order and inactive slots stay
    # scalar. Only the intrinsic and junction outputs cross the ISA boundary.
    kernel = matrix.replace("BSIM4load_sky130(", "sky130_ax_matrix(", 1)
    kernel = kernel.replace("BSIM4load_sky130_rhs(", "BSIM4load_soa_exact(", 1)
    kernel = kernel.replace("sky130_limit_rhs(", "sky130_ax_limit(", 1)
    kernel = kernel.replace("bool calc_noise,", "const AxLane *row,", 1)
    begin = kernel.index("/* Source/drain junction diode DC model begins */")
    state = kernel.index("*(ckt->CKTstate0 + here->BSIM4vds) = vds;", begin)
    overlap = kernel.index("if (0 == 3)\n      {\n              vgdx", state)
    tail = kernel.index("here->BSIM4qgdo = qgdo;" if exact else "here->BSIM4cgdo = cgdo;", overlap)
    if exact:
        # The packed RHS supplies charge values but no C-V partials. Keep
        # the same forward/reverse charge sums as the direct residual.
        # line850 sets the DC stamp coefficients to zero unconditionally.
        start = kernel.index("ag0 = ckt->CKTag[0];", tail)
        end = kernel.index("if (0)\n          {   *(ckt->CKTstate0 + here->BSIM4qcdump)", start)
        charge, _ = residual_equations(kernel[start:end].replace("here->", ""),
                                       ("qgate", "qdrn", "qbulk", "qsrc"),
                                       inputs=("qgate", "qdrn", "qbulk"))
        kernel = (kernel[:start] + charge.replace("BSIM4mode", "here->BSIM4mode") +
                  kernel[kernel.index("memset(q, 0, N*sizeof *q);", end):])
    assignments = ["here->BSIM4mode = vds >= 0.0 ? 1 : -1;"]
    for i, field in enumerate(AX_VALUES):
        target = "here->" + field if field.startswith("BSIM4") else field
        assignments.append(f"{target} = row->out.value[{i}];")
    assignments.append("here->BSIM4cd = cdrain;")
    for field in (AX_RESISTIVE if exact else AX_SLOPES):
        assignments.append(f"here->BSIM4{field} = row->slopes.{field};")
    for field in AX_JUNCTION:
        if exact and field in ("BSIM4capbs", "BSIM4capbd", "cgdo", "cgso"):
            continue
        if not exact and field in ("qbs", "qbd"):
            target = f"*(ckt->CKTstate0 + here->BSIM4{field})"
        else:
            target = "here->" + field if field.startswith("BSIM4") else field
        assignments.append(f"{target} = row->junction.{field};")
    return kernel[:begin] + "\n".join(assignments) + "\n" + kernel[state:overlap] + kernel[tail:]


def ax_residual(kernel):
    """Reuse the direct state, charge and current sums on packed inputs."""
    body = kernel[kernel.index("static double\nBSIM4load_sky130_res("):]
    body = body.replace("BSIM4load_sky130_res(CKTcircuit *ckt, bool allow_cutoff, const double *table,",
                        "BSIM4load_soa_rhs(CKTcircuit *ckt, const AxLane *row,", 1)
    body = body.replace(", JunctionLookup lookup)", ")", 1)
    start, end = body.index("    Nvtms = hot->Nvtms;"), body.index("    if (BSIM4mode > 0)")
    values = ["BSIM4mode = vds >= 0.0 ? 1 : -1;"]
    values += [f"{field} = row->out.value[{i}];" for i, field in enumerate(AX_VALUES)]
    values += [f"{v} = row->junction.{v};" for v in AX_JUNCTION_VALUES]
    return body[:start] + "\n".join(values) + "\n" + body[end:]


def sky130_ax_headers(load, tmp):
    """Split only the optional IV section out of the exact value equations."""
    start = load.index("    vbd = vbs - vds;", load.index("static SkyChannel sky130_channel"))
    end = load.index("    return (SkyChannel)", start)
    channel = load[start:end]
    # Inline poly depletion in its own scratch namespace, preserving the
    # no-GIDL shortcut for the unused physical gate.
    start = load.index("    /* Poly Gate Si Depletion Effect */", load.index("static inline double sky130_poly"))
    poly = load[start:load.index("static inline double sky130_exp", start)].rsplit("}", 1)[0]
    poly = re.sub(r"\bT(\d+)\b", r"poly\1", poly)
    for gate, inactive in (("vgs", "<"), ("vgd", ">")):
        args = dict(phi="T0", ngate="pParam->BSIM4ngate", epsgate="T1",
                    coxe="pParam->thermal.BSIM4coxe", Vgs=gate)
        call = f"sky130_poly({', '.join(args.values())})"
        old = f"{gate}_eff = hot->no_gidl && BSIM4mode {inactive} 0 ? {gate} : {call};"
        if channel.count(old) != 1:
            raise ValueError("unexpected SKY130 poly call")
        body = re.sub(r"\b(\w+)\b", lambda m: args.get(m[1], m[0]), poly)
        body = body.replace("return ", f"{gate}_eff = ")
        channel = channel.replace(old, f"if ((hot->no_gidl != 0) && (BSIM4mode {inactive} 0)) "
                                       f"{{ {gate}_eff = {gate}; }} else {{ {body} }}")
    start = channel.index("    if (allow_cutoff")
    end = channel.index("    if (hot->no_gidl)", start)
    iv = channel[channel.index("a1 = pParam->BSIM4a1;", start):end].rsplit("}", 1)[0]
    # nf scales both currents after IV. Charge and leakage are mandatory
    # even on lanes for which the current bound proves cutoff.
    rest = channel[end:]
    scale = "        cdrain *= hot->BSIM4nf;\n        BSIM4csub *= hot->BSIM4nf;\n"
    if rest.count(scale) != 1:
        raise ValueError("unexpected SKY130 finger scaling")
    iv += "if (hot->BSIM4nf != 1.0) {\n" + scale + "}\n"
    rest = rest.replace(scale, "")
    carry = "Vgsteff Vtm Vds Vbseff Abulk Weff ueff EsatL WVCoxRds Rds Leff Esat epssub".split()
    output = "BSIM4Igidl BSIM4Igisl qgate qdrn qbulk BSIM4von".split()
    first = ax_vectors(rest, output, ["vgs", "vds", "vbs"], prefix=channel[:start], carry=carry)
    first += "for (int i=0; i<count; ++i) {\n"
    first += "".join(f"    in[i]->out.value[{i}] = {field}[i];\n" for i, field in enumerate(output, 2))
    (tmp / "sky130_ax_bias.h").write_text(first + "}\n")
    second = "\n".join(f"AX_V {v} = iv[{i}];" for i, v in enumerate(carry))
    second += "\n" + ax_vectors(iv, ["cdrain", "BSIM4csub"], carry)
    (tmp / "sky130_ax_iv.h").write_text(second)
    # A single post-cutoff survivor resumes at the same IV boundary.
    # Keep the original scalar expressions and deterministic exp/log.
    inputs = "".join(f"{v} = iv[{i}];\n" for i, v in enumerate(carry))
    scalar, names = residual_equations(inputs + iv, ["cdrain", "BSIM4csub"])
    scalar = re.sub(r"\b(exp|log)\s*\(", r"zams_det_\1_f64(", scalar)
    (tmp / "sky130_ax_iv_scalar.h").write_text("double " + ", ".join(sorted(names)) + ";\n" + scalar)
    (tmp / "sky130_ax_count.h").write_text(f"#define AX_CARRY {len(carry)}\n")


def cutoff_residual(body):
    # Keep the entire C-V computation, diode models, GIDL and resistors.
    # Only the channel from saturation through velocity limiting is optional.
    start = body.index("    a1 = pParam->BSIM4a1;")
    end = body.index("    if (hot->no_gidl)", start)
    return body[:start] + """
    if (allow_cutoff && !ckt->limited && Vgst < -20.0*n*Vtm && Vgsteff < 1e-10 &&
        sky130_cutoff(hot, pParam, Vgsteff, Vtm, Vds, Vbseff, Abulk,
                      Weff, ueff, EsatL, WVCoxRds, Rds)) {
        cdrain = BSIM4csub = 0.0;
        ckt->cutoff = true;
#ifdef BSIM4_ECL_PARITY
        ++sky130_cutoff_calls;
#endif
    } else {
""" + "".join("    " + line for line in body[start:end].splitlines(True)) + "    }\n" + body[end:]


def sky130_residual(rhs, poly):
    """Generate the QS value path from the post-limiter bias."""
    # The only observable states are the eleven voltages and von. Do not
    # enter the model/instance loops, integration or convergence bookkeeping.
    def span(first, last):
        start = rhs.index(first)
        return rhs[start:rhs.index(last, start)]

    state = span("*(ckt->CKTstate0 + here->BSIM4vds) = vds;",
                 "*(ckt->CKTstate0 + here->BSIM4qdef)")
    charge = span("memset(q, 0, N*sizeof *q);", "line850:")
    # Both GIDL models return +0 when the two prefactors are nonpositive.
    # In that case only the intrinsic source needs poly depletion.
    leakage = span("/* GIDL/GISL Models */", "/* Calculate gate tunneling current */")
    code = (span("vds = input->vds;", "/* Calculate Rg */") +
            "if (hot->no_gidl) { BSIM4Igidl = BSIM4Igisl = 0.0; } else {" + leakage + "}" +
            span("if (hot->BSIM4nf != 1.0)\n          {   cdrain", "/* NQS begins */") +
            span("/* Calculate junction C-V */", "/*\n           *  check convergence") +
            span("if (0 == 3)\n      {\n              vgdx", "#ifndef NOBYPASS") +
            span("ag0 = ckt->CKTag[0];", "if (0)\n          {   *(ckt->CKTstate0 + here->BSIM4qcdump)"))
    code = code.replace("goto finished;", "").replace(" || (!ChargeComputationNeeded)", "")
    code = code.replace("double AbovVgst2Vtm =", "AbovVgst2Vtm =")
    code = code.replace("here->", "")
    code = re.sub(r"switch\(1\).*?case 1:(.*?)break;.*?default: break;\s*}", r"\1", code, flags=re.S)
    # These slopes also occur in the value equations. Inline just those
    # uses, keeping the original multiply and reciprocal roundings.
    code = re.sub(r"BSIM4gb([sd]) \* vb\1_jct", r"ckt->CKTgmin * vb\1_jct", code)
    code = code.replace("DIBL_Sft = dDIBL_Sft_dVd * Vds;",
                        "DIBL_Sft = (T3 * pParam->BSIM4theta0vb0) * Vds;")
    code = code.replace("Abulk0 + dAbulk_dVg * Vgsteff", "Abulk0 + (-T1 * T8) * Vgsteff")
    code = code.replace("(Vgsteff + tmp1) * dT0_dVg", "(Vgsteff + tmp1) * (1.0 / tmp2)")
    # The gate voltages survive through GIDL. Drop the round trip
    # through the instance, even for the local copies.
    code = re.sub(r"v(g[sd])_eff = BSIM4v\1_eff;", "", code)
    code = guard_dits(code)
    # All six reverse tunneling prefactors vanish on cards with TAT off.
    start = code.index("Nvtmrssws = hot->")
    end = code.index("/* End of diode DC model */", start)
    code = code[:start] + "if (!pub->no_tat) {\n" + code[start:end] + "}\n" + code[end:]
    code = re.sub(r"DEXP\((\w+), (\w+), T10\);", r"\2 = sky130_exp(\1);", code)
    for gate, inactive in [("vgs", "BSIM4mode < 0"), ("vgd", "BSIM4mode > 0")]:
        code = re.sub(rf"BSIM4polyDepletion\((.*?), &{gate}_eff, &\w+\);",
                      rf"{gate}_eff = hot->no_gidl && {inactive} ? {gate} : sky130_poly(\1);", code)
    outputs = """
        BSIM4von BSIM4mode cdrain BSIM4csub BSIM4Igidl BSIM4Igisl BSIM4cbd BSIM4cbs
        qgate qdrn qbulk qsrc qbd qbs vds vgs vbs vbd vges vgms vdbs vdbd vsbs vses vdes
    """.split()
    body, names = residual_equations(code, outputs)
    # Decide cutoff before capMod=2. Leave the independent charge equations
    # in Berkeley order so even a cutoff still publishes exact charge.
    body = cutoff_residual(body)
    if any("_dV" in name or name.startswith(("BSIM4g", "BSIM4cq")) for name in names):
        raise ValueError("unexpected SKY130 residual partial")
    names.remove("BSIM4mode")
    # Separate the three intrinsic coordinates from the diodes, overlap
    # charges, resistors and state publication. Table knots execute the
    # same equations as the scalar residual, without host callbacks.
    start = body.index("    if (vds >= 0.0)")
    end = body.index("    czbd = hot->czbd;", start)
    channel = body[start:end]
    fields = AX_VALUES
    body = (body[:start] + """
    BSIM4mode = vds >= 0.0 ? 1 : -1;
    SkyChannel exact;
    if (!table) {
        exact = sky130_channel(ckt, hot, pParam, allow_cutoff, vgs, vds, vbs);
        table = exact.value;
    }
""" + "".join(f"    {field} = table[{i}];\n" for i, field in enumerate(fields)) + body[end:])

    def declarations(code, arguments=()):
        used = sorted((names & residual_reads(code)).difference(arguments))
        return "".join("    double " + ", ".join(used[i:i+8]) + ";\n"
                       for i in range(0, len(used), 8))

    channel = "    vbd = vbs - vds;\n    vgd = vgs - vds;\n" + channel
    channel_decl = declarations(channel, ("vgs", "vds", "vbs"))
    decl = declarations(body)
    # Keep poly depletion and the overflow guards of DEXP, omitting
    # their second (derivative) outputs even in non-inlined builds.
    poly = poly[poly.index("int BSIM4polyDepletion("):poly.index("return(0);")]
    poly = poly[:poly.index("double  Vgs,")] + "double Vgs)\n" + poly[poly.index("{"):]
    poly = poly.replace("int BSIM4polyDepletion", "static inline double sky130_poly")
    poly = re.sub(r"\*dVgs_eff_dVg = [^;]+;", "", poly).replace("*Vgs_eff =", "return")
    return poly + """
}
static inline double sky130_exp(double x) {
    if (x > EXP_THRESHOLD) return MAX_EXP*(1.0+x-EXP_THRESHOLD);
    if (x < -EXP_THRESHOLD) return MIN_EXP;
    return exp(x);
}
#ifdef BSIM4_ECL_PARITY
static int sky130_cutoff_calls;
#endif
// Bound the omitted channel and impact-ionization currents in amperes.
// Use the actual BSIM4 smoothed overdrive (including its exponential
// floors), effective mobility, and the full instance/finger multiplier.
static inline bool sky130_cutoff(const HotSky130 *h, const struct bsim4SizeDependParam *p,
                                 double vg, double vt, double vd, double vb, double ab,
                                 double w, double u, double esat_l, double wr, double rds) {
    const double l=p->BSIM4leff, gate=vg+2.0*vt;
    if (!(vg>=0 && vt>0 && vd>=0 && vd<=10 && ab>0 && w>0 && l>0 && u>0 &&
          esat_l>0 && wr>=0 && rds>=0 && h->BSIM4coxp>0 && h->BSIM4ados>=0 &&
          h->BSIM4vtfbphi2>0 && p->BSIM4delta>=0 && p->BSIM4litl>0 &&
          p->BSIM4a1==0 && p->BSIM4a2>0 && p->BSIM4a2<=1 &&
          p->BSIM4pdits<=MIN_EXP && !h->overshoot && !h->velocity_limit)) return false;
    // With constant Lambda in (0,1], the saturation quadratic changes
    // sign between 0 and gate/Abulk. Thus 0 <= Vdseff <= Vdsat <= gate/Abulk,
    // Coxeff <= Coxp, and Idl <= u*Coxp*(W/L)*vg. For CLM use log(1+x)<=x
    // and Vasat >= EsatL/(2/Lambda-1+Abulk*WVCoxRds).
    const double sat=gate/ab, drop=vd<sat ? vd : sat;
    const double clm=1.0+(vd>1 ? vd : 1)*(2.0/p->BSIM4a2-1.0+ab*wr)/esat_l;
    // The smoothed PvagTerm is at least 0.05, and the DIBL numerator
    // is at least gate/2. Both SCBE and impact exponentials reduce gain.
    const double pvag=p->BSIM4pvag>=0 ? 1.0 : 0.05;
    const double dibl=1.0+2.0*vd*fabs(p->BSIM4thetaRout)*
                      (1.0+fabs(p->BSIM4pdiblb*vb))/(gate*pvag);
    const double gain=1.0+vd*(fabs(p->BSIM4pscbe2)+
                      fabs(p->BSIM4alpha0+p->BSIM4alpha1*l))/l;
    const double scale=fabs(h->BSIM4nf*h->BSIM4mult_i*h->BSIM4m);
    const double bound=scale*u*h->BSIM4coxp*(w/l)*vg*drop*clm*dibl*gain;
    // Leave a decade for roundoff and the disabled DITS (1+vd/MAX_EXP).
    return bound < 1e-16;
}
typedef struct { double value[8]; } SkyChannel;
// Private to one call. No ISA-dependent fields in Device or the V1 ABI.
typedef struct { double """ + ", ".join(AX_SLOPES) + """; } AxSlopes;
typedef struct { double """ + ", ".join(AX_JUNCTION) + """; } AxJunction;
#ifdef BSIM4_AX_SIMD
#include "sky130_ax_params.h"
#endif
typedef struct {
#ifdef BSIM4_AX_SIMD
    uint64_t param_id;
#endif
    const HotSky130 *hot;
    const struct bsim4SizeDependParam *size;
    double CKTtemp, CKTgmin, vgs, vds, vbs, vsbs, vdbs;
    bool allow_cutoff, cutoff, jacobian, exact_rhs, no_tat;
    SkyChannel out;
    AxSlopes slopes;
    AxJunction junction;
} AxLane;
static SkyChannel sky130_channel(CKTcircuit *ckt, const HotSky130 *hot,
                                 const struct bsim4SizeDependParam *pParam,
                                 bool allow_cutoff, double vgs, double vds, double vbs) {
    int BSIM4mode;
""" + channel_decl + channel + """
    return (SkyChannel){{""" + ", ".join(fields) + """}};
}
// Value loads are infallible. Return the next threshold directly so a
// probe with identity limiting never needs to modify the working instance.
static double
BSIM4load_sky130_res(CKTcircuit *ckt, bool allow_cutoff, const double *table,
                     const Sky130Bias *input, double *f, double *q) {
    const BSIM4instance *here = ckt->instance;
    const struct bsim4SizeDependParam *pParam = here->pParam;
    const Publication *pub = input->pub;
    const HotSky130 *hot = input->hot;
    int BSIM4mode;
""" + decl + body + """
""" + "".join("    " + line.strip() + "\n" for line in (state + charge).splitlines()) + """
    // In reverse mode the substrate current follows the intrinsic
    // source. GIDL/GISL and junction currents stay on physical pins.
    const bool forward = BSIM4mode >= 0;
    const double ceqdrn = forward ? cdrain : -cdrain;
    const double ceqbd = forward ? BSIM4csub + BSIM4Igidl : BSIM4Igidl;
    const double ceqbs = forward ? BSIM4Igisl : BSIM4csub + BSIM4Igisl;
    const double ceqjd = BSIM4cbd;
    const double ceqjs = BSIM4cbs;
    const double mult_i = hot->BSIM4mult_i * hot->BSIM4m;
    const double scale = pub->sign * mult_i;
    memset(f, 0, N*sizeof *f);
    f[pub->d] = scale * (ceqdrn + (ceqbd - ceqjd));
    f[pub->s] = scale * (ceqbs - ceqdrn - ceqjs);
    if (pub->b != 8)
        f[pub->b] = -scale * (ceqbd + ceqbs - ceqjd - ceqjs);

    // Each linear resistor contributes opposite currents at its pins.
    // Accumulate the body branches in native column order.
    const double *v = ckt->CKTrhsOld;
    double limited[N];
    if (ckt->limited) {
        limiter_delta(pub,v,ckt->CKTstate0,limited);
        for (int j=0; j<N; ++j) limited[j] += v[j];
        v = limited;
    }
    const double gdpr = mult_i * hot->BSIM4drainConductance;
    const double gspr = mult_i * hot->BSIM4sourceConductance;
    const double id = gdpr * (v[0] - v[pub->d]);
    const double i_source = gspr * (v[2] - v[pub->s]);
    f[0] += id;
    f[pub->d] -= id;
    f[2] += i_source;
    f[pub->s] -= i_source;
    if (pub->b != 8) return BSIM4von;
    // The distributed body always uses native BP, SB, DB slots, even
    // when the host aliases external nodes. Fold each junction current
    // into the five-resistor sum before touching the destination.
    enum { bp_pin=8, sb_pin=9, db_pin=10 };
    const double pb = mult_i * hot->BSIM4grbpb * (v[3] - v[bp_pin]);
    const double sb = mult_i * hot->BSIM4grbsb * (v[3] - v[sb_pin]);
    const double db = mult_i * hot->BSIM4grbdb * (v[3] - v[db_pin]);
    const double ps = mult_i * hot->BSIM4grbps * (v[bp_pin] - v[sb_pin]);
    const double pd = mult_i * hot->BSIM4grbpd * (v[bp_pin] - v[db_pin]);
    f[3] = pb + sb + db;
    f[bp_pin] = -scale * (ceqbd + ceqbs) - pb + ps + pd;
    f[sb_pin] = scale * ceqjs - sb - ps;
    f[db_pin] = scale * ceqjd - db - pd;
    return BSIM4von;
}
"""


def identity_prepass(prepass):
    # The signed input must be the signed assignment target. On proof
    # success the entire assignment (including a double negation) is a no-op.
    def proof(match):
        target, sign, name, args = match.groups()
        if args.split(",", 1)[0] != sign + target:
            raise ValueError("unexpected SKY130 limiter assignment")
        return f"if (!identity_{name}({args})) return false;"

    code = re.sub(r"(\w+) = (-?)DEV(fetlim|limvds|pnjlim)\(([^;]+)\);", proof, prepass)
    if "DEV" in code or code.count("identity_") != 20:
        raise ValueError("unexpected SKY130 limiter calls")
    return code


def table_junctions(kernel):
    # The two kernels have identical dioMod=1 branches and junction C-V.
    # Cache only transcendental results. In particular, gmin-dependent
    # conductances and currents are always evaluated at the current gmin.
    kernel = kernel.replace("double *matrix)", "double *matrix, JunctionLookup lookup)", 1)
    kernel = kernel.replace("double *f, double *q)", "double *f, double *q, JunctionLookup lookup)", 1)
    for pin in ("s", "d"):
        kernel, n = re.subn(rf"T1 = vb{pin}_jct \* \(czb[^;]+\);",
                            f"T1 = vb{pin}_jct * hot->slope_{pin};", kernel)
        if n != 1:
            raise ValueError("unexpected forward junction equation")
    kernel, n = re.subn(r"/ \(1\.0 - (MJ\w+)\)", r"/ hot->den_\1", kernel)
    if n != 6:
        raise ValueError("unexpected reverse junction equation")

    def memo(match):
        lhs, expr, grade = match.groups()
        pin = (grade or lhs)[-1].lower()
        field = grade[:-1] if grade else "ev"
        if pin not in ("s", "d") or field not in ("ev", "MJ", "MJSW", "MJSWG"):
            raise ValueError("unexpected junction dependency")
        entry = f"lookup.{pin}.entry"
        return f"{lhs} = lookup.{pin}.hit ? {entry}->{field} : " \
               f"({entry} ? ({entry}->{field} = {expr}) : {expr});"

    kernel, n = re.subn(r"(evbs|evbd|sarg) = (exp\((?:T2|-(MJ\w+) \* log\(arg\))\));",
                        memo, kernel)
    if n != 8:
        raise ValueError("unexpected SKY130 junction exponentials")
    return kernel


def table_residual(kernel):
    # Specialize the same value equations for an unlimited table result.
    body = kernel[kernel.index("static double\nBSIM4load_sky130_res("):]
    body = body.replace("BSIM4load_sky130_res(CKTcircuit *ckt, bool allow_cutoff,",
                        "sky130_table_res(CKTcircuit *ckt,", 1)
    body = body[:body.index("    SkyChannel exact;")] + body[body.index("    cdrain = table[0];"):]
    return body[:body.index("    double limited[N];")] + body[body.index("    const double gdpr ="):]


def interior_table(kernel):
    # The interior kernel owns its entire tangent. Keep the Berkeley
    # scalar equations but supply the intrinsic rows directly from the
    # interpolator and retain just the terms needed by JQ and the budget.
    kernel = direct_charge(kernel)
    kernel = kernel.replace("BSIM4load_sky130_table(", "sky130_interior(", 1)
    kernel = kernel.replace("JunctionLookup lookup)",
                            "JunctionLookup lookup, const MxSample *sample, "
                            "MxTerms *terms, double *f, double *q)", 1)
    fields = {"cd": "value.y[0]", "gm": "dg.y[0]", "gds": "dd.y[0]", "gmbs": "db.y[0]",
              "csub": "value.y[1]", "gbgs": "dg.y[1]", "gbds": "dd.y[1]", "gbbs": "db.y[1]"}
    for i, pin in enumerate(("d", "s"), 2):
        fields[f"Igi{pin}l"] = f"value.y[{i}]"
        fields[f"ggi{pin}lg"] = f"dg.y[{i}]"
        fields[f"ggi{pin}lb"] = f"db.y[{i}]"
    for field, expr in fields.items():
        kernel, n = re.subn(rf"here->BSIM4{field}\b", "sample->" + expr, kernel)
        if not n:
            raise ValueError(f"missing interior input {field}")
    for i, pin in enumerate(("d", "s"), 2):
        dd = f"sample->dd.y[{i}]"
        other = f"-(sample->dg.y[{i}] + {dd} + sample->db.y[{i}])"
        a, b = (other, dd) if pin == "d" else (dd, other)
        kernel = kernel.replace(f"here->BSIM4ggi{pin}l{pin}", f"(vds < 0. ? {a} : {b})")
    for i, name in enumerate(("qgate", "qdrn", "qbulk"), 4):
        kernel = kernel.replace(f"here->BSIM4{name} = {name};", "")
        kernel = kernel.replace(f"here->BSIM4{name}", f"sample->value.y[{i}]")
    kernel = kernel.replace("here->BSIM4qsrc = -(qgate + qdrn + qbulk);", "")
    kernel = re.sub(r"here->BSIM4qg[ds]o = qg[ds]o;", "", kernel)
    private = ["mode", "cbs", "cbd", "gbs", "gbd", "gtau"]
    private += [f"c{r}{c}b" for r in "gdsb" for c in "gdsb"]
    kernel = re.sub(r"here->BSIM4(" + "|".join(private) + r")\b", r"local_\1", kernel)
    init = ["double " + ", ".join("local_" + n for n in private) + ";"]
    for i, pin in enumerate("gdb", 4):
        init += [f"local_c{pin}gb = sample->dg.y[{i}];",
                 f"local_c{pin}db = sample->dd.y[{i}];",
                 f"local_c{pin}sb = -(sample->dg.y[{i}] + sample->dd.y[{i}] + sample->db.y[{i}]);"]
    at = kernel.index("ScalingFactor = 1.0e-9;")
    kernel = kernel[:at] + "\n".join(init) + "\n" + kernel[at:]
    at = kernel.index("line1000: return OK;")
    return kernel[:at] + """
    terms->caps = (CapInputs){local_cggb,local_cgdb,local_cgsb,
        local_cdgb,local_cddb,local_cdsb,local_cbgb,local_cbdb,local_cbsb};
    terms->cgdo = cgdo;
    terms->cgso = cgso;
    terms->capbd = capbd;
    terms->capbs = capbs;
    terms->gbd = local_gbd;
    terms->gbs = local_gbs;
""" + kernel[at:]


def sky130_loads(load, selectors, bindings, poly):
    # Split the pinned sweep at the end of voltage limiting. The previous
    # Vds selects the gate limiter and the reconstructed Vds selects the
    # junction limiters. Keep both roundings even when no limiter fires.
    load = specialize_load(load, "BSIM4load_sky130", selectors)
    start = load.index("Check = Check1")
    end = load.index("/* Calculate DC currents and their derivatives */", start)
    # DC sweep, PREDICTOR, NOBYPASS and NEWCONV discard initialization,
    # voltage prediction and convergence estimates.
    pins = load.index("vds = model->BSIM4type", load.index("#endif /* PREDICTOR */", start))
    history = load.index("vgdo =", pins)
    limit = load.index("von = here->BSIM4von;", history)
    prepass = (load[pins:load.index("#ifndef PREDICTOR", pins)] +
               load[history:load.index("delvbd =", history)] +
               load[limit:load.rindex("}", limit, end)])
    prepass = prepass.replace("ckt->CKTstate0", "previous")
    fields = "vds vgs vbs vges vgms vdbs vsbs vses vdes qdef".split()
    voltages = ", ".join(fields)
    helper = f"""
typedef struct {{
    double BSIM4cggb, BSIM4cgdb, BSIM4cgsb, BSIM4cdgb, BSIM4cddb, BSIM4cdsb;
    double BSIM4cbgb, BSIM4cbdb, BSIM4cbsb;
}} CapInputs;
typedef struct {{
    CapInputs caps;
    double cgdo, cgso, capbd, capbs, gbd, gbs;
}} MxTerms;
typedef struct {{ double y[8]; }} MxKnot;
typedef struct {{ MxKnot value, dg, dd, db; }} MxSample;
typedef struct {{
    double voltage, ev, MJ, MJSW, MJSWG;
}} JunctionEntry;
typedef struct {{ JunctionEntry *entry; bool hit; }} JunctionHit;
typedef struct {{ JunctionHit s, d; }} JunctionLookup;
typedef struct {{
    double scale;
    uint8_t d, g, s, b, mid, sb, db, layout;
    uint8_t qg, qd, qs, qb, qmid, qbs, qbd;
    int8_t sign;
    bool no_tat, finite_vcrit;
}} Publication;
static inline void limiter_delta(const Publication *, const double *, const double *, double *);
static inline void sky130_term(double *f, double *lr, const double *v, const double *delta,
                              int r, int c, double y) {{
    if (delta) {{
        f[r] += y * ((v[c]-v[r]) + (delta[c]-delta[r]));
        lr[r] += y * delta[c];
    }} else {{
        f[r] += y * (v[c]-v[r]);
    }}
}}
typedef struct {{
    double {voltages};
    int check;
    const HotSky130 *hot;
    const Publication *pub;
}} Sky130Bias;
"""
    bias_body = f"""
    double {voltages};
    double vgdo, vgedo, vgmdo, vbd, vdbd, vgd, vged, vgmd, von, vsbdo, vsbd;
    int Check, Check1, Check2;
    {prepass}
    *out=(Sky130Bias){{{voltages}, Check, hot, pub}};
    return {" && ".join(f"isfinite({v})" for v in fields)} &&
           isfinite(vgs-vds) && isfinite(vbs-vds) && isfinite(vdbs-vds);
}}
"""
    bias = """
static inline bool sky130_bias(CKTcircuit *ckt,
                               const HotSky130 *hot, const Publication *pub, Sky130Bias *out) {
    BSIM4instance *here=ckt->instance;
    const struct bsim4SizeDependParam *pParam=here->pParam;
    static const double initial[BSIM4numStates] = {0};
    const double *previous = ckt->limit && !ckt->init ? ckt->CKTstate0 : initial;
""" + bias_body
    # The pre-pass and scalar RHS use the same compact pin offsets as
    # publication. The external pins and unused QS charge node are fixed.
    pins = dict(dNode="0", gNodeExt="1", sNode="2", bNode="3", qNode="0",
                dNodePrime="pub->d", gNodePrime="pub->g", sNodePrime="pub->s",
                bNodePrime="pub->b", gNodeMid="pub->mid", sbNode="pub->sb", dbNode="pub->db")

    def hot_pins(code):
        return re.sub(r"here->BSIM4(\w+Node\w*)\b", lambda m: pins[m[1]], code)

    # The identity proof only reads the restored voltages and threshold.
    # A V1 lane's Berkeley state base is zero, independent of host mapping.
    fast = hot_pins(identity_prepass(prepass))
    fast = fast.replace("ckt->CKTrhsOld", "v").replace("here->BSIM4von", "threshold")
    fast = fast.replace("pParam->thermal.BSIM4vcrit", "pub->finite_vcrit")
    for i, field in enumerate("vbd vbs vgs vds vdbs vdbd vsbs vges vgms vses vdes".split()):
        fast = fast.replace(f"*(previous + here->BSIM4{field})", f"previous[{i}]")
    if "here->" in fast or "ckt->" in fast or "pParam->" in fast:
        raise ValueError("unexpected identity proof input")
    helper += bias + """
// With a finite restored threshold, the nearest fetlim clamp is at
// least 0.5 V away. limvds additionally has a fixed negative floor.
static inline bool identity_fetlim(double v,double old,double threshold) {
    return isfinite(threshold) && fabs(v-old)<=0.01;
}
static inline bool identity_limvds(double v,double old) {
    return v>=-0.5 && fabs(v-old)<=0.01;
}
static inline bool identity_pnjlim(double v,double old,double vt,bool finite_crit,int *check) {
    // DEVpnjlim clears the local check even when the sticky flag is unchanged.
    *check=0;
    return fabs(v-old)<=0.01 && isfinite(vt) && finite_crit && vt+vt>=0.01;
}
static inline bool sky130_identity(const double *v, const double *previous, double threshold,
                                   const HotSky130 *hot, const Publication *pub, Sky130Bias *out) {
""" + bias_body.replace(prepass, fast)
    # A scalar fallback consumes the completed pre-pass too. Never invoke
    # host callbacks a second time on a partially limited group.
    resume = ("const HotSky130 *hot = input->hot;\n"
              "Check = Check1 = Check2 = input->check;\n"
              "ByPass = 0;\npParam = here->pParam;\n" +
              "".join(f"{v} = input->{v};\n" for v in fields))
    full = (load[:start] + resume + load[end:]).replace(
        "bool calc_noise)", "bool calc_noise, const Sky130Bias *input)", 1)
    constants, full, cached, model_fields = sky130_constants(full)
    # Resolve all card reads before lowering the residual equations.
    def hot_model(code):
        code = code.replace("(model->BSIM4lambdaGiven) && (model->BSIM4lambda > 0.0)", "hot->overshoot")
        code = code.replace("(model->BSIM4vtlGiven) && (model->BSIM4vtl > 0.0)", "hot->velocity_limit")
        code = code.replace("sqrt(1.0 + pParam->BSIM4lpe0 / Leff)", "hot->lpe0_factor")
        code = code.replace("sqrt(1.0 + pParam->BSIM4lpeb / Leff)", "hot->lpeb_factor")
        return re.sub(r"model->(" + "|".join(model_fields) + r")\b", r"hot->\1", code)

    helper = hot_pins(helper).replace("model->BSIM4type", "pub->sign")
    full = hot_pins(full).replace(resume, "const Publication *pub = input->pub;\n" + resume)
    rhs = sky130_rhs(full)
    res = sky130_residual(rhs, poly)
    rhs = sky130_stamps(rhs, bindings, "rhs")
    correction = sky130_stamps(full, bindings, "correction")
    interior = sky130_stamps(full, bindings, "interior")
    full = sky130_stamps(full, bindings, "matrix")
    for kernel in (full, rhs, res):
        # Direct charges already include mult_q in Publication.scale.
        expected = (cached - {"BSIM4mult_q"}) | {"no_gidl"} if kernel is res else cached
        if set(re.findall(r"\bhot->(\w+)", kernel)) != expected:
            raise ValueError("unexpected SKY130 constant references")
    # Scalar dispatch always supplies one card and one instance. Following
    # GENnextModel would fetch a cold card line just to read a null link.
    def single_device(kernel):
        start = kernel.index("#ifdef USE_OMP")
        decl = kernel.index("#endif", kernel.index("BSIM4instance *here;", start)) + len("#endif")
        loops = kernel.index("#ifndef USE_OMP", decl)
        body = kernel.index("const Publication *pub = input->pub;", loops)
        end = kernel.index("line1000:", body)
        header = kernel[:start].replace("const GENmodel *inModel,\n", "")
        return (header + "    BSIM4instance *here = ckt->instance;\n" +
                kernel[decl:loops] + kernel[body:end] + "line1000: return OK;\n}\n")

    # Keep Berkeley's diode, overlap, mode reversal and matrix publication
    # unchanged. The table caller supplies the intrinsic rows in the instance.
    matrix = single_device(full)
    start = matrix.index("/* End of diode DC model */")
    end = matrix.index("here->BSIM4csgb = - here->BSIM4cggb", start)
    table = (matrix[:start] + """
          here->BSIM4mode = vds >= 0.0 ? 1 : -1;
          cdrain = here->BSIM4cd;
          qgate = here->BSIM4qgate;
          qdrn = here->BSIM4qdrn;
          qbulk = here->BSIM4qbulk;
          """ + matrix[end:])
    table = table.replace("BSIM4load_sky130(", "BSIM4load_sky130_table(", 1)
    table = table.replace("here->BSIM4qsrc = -(qgate + qbulk + qdrn);",
                          "here->BSIM4qsrc = -(qgate + qdrn + qbulk);")
    start = table.index("Nvtmrssws = hot->")
    end = table.index("here->BSIM4mode = vds >=", start)
    table = table[:start] + "if (!pub->no_tat) {\n" + table[start:end] + "}\n" + table[end:]
    # Only the row-ordered matrix tail differs from the ordinary table load.
    interior = single_device(interior)
    start = interior.rindex("const double *v = ckt->CKTrhsOld;")
    interior = table[:table.rindex("switch (pub->layout)")] + interior[start:]
    interior = interior_table(table_junctions(interior))
    table = table_junctions(table)
    res = table_junctions(res)
    res += ax_residual(res) + table_residual(res)
    correction = single_device(correction)
    rhs = single_device(rhs)
    scalar = hot_model(matrix + table + interior + rhs + correction + res +
                       ax_publish(matrix) + ax_publish(correction) + ax_publish(rhs, exact=True))
    if "model->" in scalar or "model->" in helper:
        raise ValueError("uncached SKY130 scalar model read")
    # Only the intrinsic kernel contributes to a table knot. Derive its
    # key after model substitution so new equation inputs are covered too.
    # The cutoff helper (which reads m and mult_i) is disabled at knots.
    channel = scalar[scalar.index("static SkyChannel sky130_channel"):scalar.index("BSIM4load_sky130_res(")]
    inputs = sorted(set(re.findall(r"\b(?:hot|pParam)->(?:thermal\.)?\w+", channel)))
    key = f"""
typedef struct {{ double values[{len(inputs)+4}]; }} SkyChannelKey;
static SkyChannelKey sky130_channel_key(const HotSky130 *hot,
                                         const struct bsim4SizeDependParam *pParam, double temp) {{
    return (SkyChannelKey){{{{temp, pParam->Width, pParam->Length, pParam->NFinger,
        {", ".join(inputs)}}}}};
}}
"""
    return constants + helper + scalar + key


def trim_load(src, bindings):
    # The shim defines NOBYPASS and NEWCONV. No prediction reads or
    # disabled-RDSMOD cache clears are needed for a solver-only load.
    src["bsim4ext.h"] = src["bsim4ext.h"].replace(
        "BSIM4load(const GENmodel*,CKTcircuit*)", "BSIM4load(const GENmodel*,CKTcircuit*,bool)")
    code = src["b4ld.c"].replace("\nCKTcircuit *ckt)", "\nCKTcircuit *ckt, bool calc_noise)", 1)
    start = code.index("Isestot = here->BSIM4gstot")
    end = code.index("#ifndef NOBYPASS", start)
    code = code[:start].rstrip() + "\n" + code[end:]
    code = code.replace("else /* WDLiu: for bypass */", "else if (calc_noise)")

    # Keep the local IV quantities used by the current and charge equations.
    # Only BSIM4noise and BSIM4ask need their copies in the instance.
    # These locals retain their final values up to the noise block. Abulk
    # changes earlier, so keep its store at the original point.
    copies = ("Vgsteff", "ueff", "EsatL", "Vdseff", "Coxeff")
    for field in copies:
        code = code.replace(f"here->BSIM4{field} = {field} = ", f"{field} = ")
        code = code.replace(f"here->BSIM4{field} = {field};", "")
    code = code.replace("here->BSIM4AbovVgst2Vtm", "AbovVgst2Vtm")
    code = code.replace("AbovVgst2Vtm = Abulk", "double AbovVgst2Vtm = Abulk")
    code = re.sub(r"here->BSIM4(?:nstar|Abulk) = |here->BSIM4IdovVds \*=",
                  r"if (calc_noise) \g<0>", code)

    noise = "/* Calculations for noise analysis */"
    stores = "".join(f"here->BSIM4{field} = {field};\n" for field in (*copies, "AbovVgst2Vtm"))
    code = code.replace(noise, noise + "\n" + stores)
    for first, last in [("if (Rds > 0.0)", "here->BSIM4grdsw = 0.0;"),
                        ("here->BSIM4IdovVds = Ids;", "here->BSIM4IdovVds = model->BSIM4idovvdsc;"),
                        (noise, "Vgsteff / (1.0 + gche * Rds);\n      }")]:
        start = code.index(first)
        end = code.index(last, start) + len(last)
        code = code[:start] + "if (calc_noise) {\n" + code[start:end] + "\n}" + code[end:]
    # Clone only the load function, keeping the generic oracle and the
    # shared poly-depletion helper. Specialize integer selectors only. Even
    # products with zero can carry a sign or propagate a NaN.
    start = code.index("int\nBSIM4load(")
    end = code.index("/* function to compute poly depletion effect */", start)
    load = code[start:end]
    rhs = rhs_load(load)
    # setup rejects both NQS modes. The quasi-static adapter uses DC sweep
    # mode even for transient stamps, with integration handled by the host.
    sweep = {
        "here->BSIM4trnqsMod": "0", "here->BSIM4acnqsMod": "0",
        "ckt->CKTmode": "MODEDCTRANCURVE",
    }
    planar = {
        **sweep,
        "here->BSIM4rgateMod": "0", "here->BSIM4rbodyMod": "0",
        "model->BSIM4igcMod": "0", "model->BSIM4igbMod": "0",
    }
    # SKY130 TT also fixes perMod=1. It is consumed during setup, so
    # only the dispatch guard needs to check it.
    sky130 = {
        **planar,
        "here->BSIM4rbodyMod": "(pub->b == 8)", "model->BSIM4rdsMod": "0",
        "model->BSIM4capMod": "2", "model->BSIM4mobMod": "0",
        "model->BSIM4dioMod": "1",
    }
    sky = sky130_loads(load, sky130, bindings, code[end:])
    # Generic and planar loads have their own limiter prepass. Stop only
    # after it has reconstructed every voltage, including reverse-mode Vbs.
    # On a veto the original load continues without calling a limiter twice.
    def with_bypass(kernel):
        start = kernel.index("/* Calculate DC currents and their derivatives */")
        pos = kernel.index("/* Source/drain junction diode DC model begins */", start)
        first = kernel.index("*(ckt->CKTstate0 + here->BSIM4vds) = vds;", pos)
        last = kernel.index("*(ckt->CKTstate0 + here->BSIM4qdef)", first)
        return kernel[:pos] + """
          if (!ckt->limited) {
              """ + kernel[first:last] + """
              return OK;
          }
""" + kernel[pos:]

    # Test native integration and NQS with the same store transformation
    # before specializing the mode, without disabling DCE in the tested sweep.
    src["b4ld.c"] = (code[:start] + load +
                     specialize_load(with_bypass(load), "BSIM4load_bypass", sweep) +
                     specialize_load(load, "BSIM4load_planar", planar) +
                     specialize_load(rhs, "BSIM4load_rhs", sweep) +
                     specialize_load(rhs, "BSIM4load_rhs_planar", planar) +
                     sky +
                     "#ifdef BSIM4_ECL_PARITY\n" +
                     specialize_load(rhs, "BSIM4load_rhs_native", {}) +
                     "#endif\n" + code[end:])


def host_march():
    # Check every reported CPU, including the v2 prerequisites. A VM can
    # expose AVX2 while masking other instructions enabled by -march.
    required = set("cx16 lahf_lm popcnt pni ssse3 sse4_1 sse4_2 "
                   "avx avx2 bmi1 bmi2 f16c fma abm movbe xsave".split())
    try:
        info = Path("/proc/cpuinfo").read_text(encoding="ascii", errors="replace")
    except OSError:
        return "x86-64"
    flags = re.findall(r"^flags[ \t]*:(.*)$", info, re.M)
    if flags and all(required.issubset(line.split()) for line in flags):
        return "x86-64-v3"
    return "x86-64"


def march_choices():
    if os.name == "nt":
        return ()
    machine = platform.machine().lower()
    if machine in ("x86_64", "amd64"):
        return ("x86-64", "x86-64-v2", "x86-64-v3", "x86-64-v4", "native")
    if machine in ("aarch64", "arm64"):
        return ("armv8-a",)
    return ()


def default_march():
    if "x86-64" in march_choices():
        return "x86-64-v3" if platform.system() == "Linux" else "x86-64"
    return None


def compiler_flags(march, *, simd=None):
    choices = march_choices()
    if march is not None and march not in choices:
        raise ValueError(f"unsupported --march {march} for this target")
    if simd and "x86-64" not in choices:
        raise ValueError("--simd requires an x86-64 GCC or Clang build")
    if os.name == "nt":
        return ["/fp:precise"]
    march = march or default_march()
    flags = ["-O2"]
    if march:
        flags.append(f"-march={march}")
    # Keep the Berkeley multiply and add roundings separate even with FMA available.
    flags.extend(["-fno-fast-math", "-ffp-contract=off"])
    if "x86-64" in choices:
        if march == "x86-64-v2":
            if simd:
                raise ValueError("--simd exceeds the x86-64-v2 baseline")
            return [*flags, "-DBSIM4_AX_SCALAR"]
        if march == "x86-64-v3" and simd is not False:
            return [*flags, "-DBSIM4_AX_AVX2_ONLY"]
        # Only the two target attributes raise the ISA of a portable build.
        # GCC otherwise derives POPCNT from AVX2 in the lane compaction loop.
        if march == "x86-64":
            flags.append("-mno-popcnt")
        flags.append("-DBSIM4_AX_SCALAR" if simd is False else "-DBSIM4_ENABLE_SIMD")
    return flags


def prepare_sources(root, tmp, rust_taylor_path=None):
    (tmp / "osdi.h").write_bytes(checked((root / "osdi.h").read_bytes(), ABI))
    src = sources(root)
    # Keep setup and all physical equations. Replace simulator job lookup,
    # global check cache, diagnostic file IO and integrated noise bookkeeping.
    src["bsim4def.h"] = src["bsim4def.h"].replace("const int BSIM4", "int BSIM4")
    setup = src["b4set.c"]
    setup = setup[:setup.index("JOB   *job")] + "noiseAnalGiven = 1;\n" + setup[setup.index("/*  loop through all"):]
    # Bind once per instance address and derive the descriptor from the same stamps.
    a = setup.index("/* set Sparse Matrix Pointers")
    b = setup.index("\n        }\n    }\n\n#ifdef USE_OMP", a)
    (tmp / "bind.h").write_text(setup[a:b])
    bindings = matrix_bindings(setup[a:b])
    pairs, core = jacobian(bindings)
    if rust_taylor_path:
        rust_taylor_path.write_text("\n".join(rust_taylor(pairs)) + "\n")
    params = [*parameters(src["b4.c"]), f"enum {{ NJ={len(pairs)} }};"]
    (tmp / "params.h").write_text("\n".join(params))
    (tmp / "jac.h").write_text("\n".join(jacobian_table(pairs, core)))
    (tmp / "sky130_overwrite.h").write_text("\n".join(sky130_overwrite(pairs)) + "\n")
    (tmp / "sky130_caps.h").write_text("\n".join(sky130_caps(bindings, pairs, core)) + "\n")
    for header, taylor in (("sky130_taylor.h", True), ("sky130_current.h", False)):
        (tmp / header).write_text("\n".join(sky130_rows(pairs, taylor=taylor)) + "\n")
    src["b4set.c"] = setup[:a] + setup[b:]
    check = src["b4check.c"]
    src["b4check.c"] = (check[:check.index("FILE *fplog")] + "pParam = here->pParam;\n" +
                        check[check.index("if ((here->BSIM4rgateMod"):check.index("if (wlstart->wl_next)")] +
                        "return Fatal_Flag;\n}\n")
    # SKY130 version=4.5 uses reciprocal access-noise partitioning. Retain
    # the 4.8.3 factors and direction selection for the default model.
    noise = re.sub(r"(g[sd]pr) = \1 \* (\(1.0 \+ npart_theta[^;]+);",
                   r"\1 = data->legacy ? \1 / \2 : \1 * \2;", src["b4noi.c"])
    if noise.count("data->legacy") != 2:
        raise ValueError("unexpected TNOIMOD=1 partition")
    src["b4noi.c"] = (noise[:noise.index("    /* define the names")] +
                      "here = BSIM4instances(model); pParam = here->pParam;\n" +
                      noise[noise.index("mult_i = here->"):noise.index("noizDens[BSIM4TOTNOIZ] =")] +
                      "memcpy(OnDens,noizDens,BSIM4CORLNOIZ*sizeof(double)); } return OK; }\n")
    # The default access conductance is normal for zero-square noise nodes.
    src["b4temp.c"] = re.sub(r'printf \("Warning: (Source|Drain) conductance reset[^;]+;', "",
                             src["b4temp.c"])
    share_model(src, tmp)
    trim_load(src, bindings)
    math_tables(tmp)
    sky130_ax_headers(src["b4ld.c"], tmp)
    ax_derivatives(src["b4ld.c"], tmp)
    ax_parameters(tmp)
    for name, text in src.items():
        # Apply the scalar implementation to setup, the independent dense
        # load, specialized loads and the Berkeley DEXP macro alike.
        text = re.sub(r"\b(exp|log)\s*\(", r"zams_det_\1_f64(", text)
        (tmp / name).write_text(text)
    return set(src)


def build(root, output, tmp, *, march=None, simd=None, rust_taylor_path=None):
    prepare_sources(root, tmp, rust_taylor_path)
    build_images(tmp, output, march, simd)


def image_variants(march, simd):
    if march is None and default_march() == "x86-64-v3":
        return [("x86-64-v3", simd), ("x86-64-v2", False)]
    return [(march or default_march(), simd)]


def build_images(tmp, output, march, simd):
    model = tmp / "model.osdi"
    variants = image_variants(march, simd)
    if len(variants) == 2:
        # Generate both images from exactly the same headers. Audit both
        # before publishing either. An ELF trailer binds the optional
        # companion to this build without changing the portable ABI.
        fast = tmp / "model.x86-64-v3.osdi"
        link_model(tmp, fast, *variants[0])
        link_model(tmp, model, *variants[1])
        with model.open("ab") as file:
            file.write(b"\0bsim4-ecl-x86-64-v3:" + hashlib.sha256(fast.read_bytes()).hexdigest().encode())
        fast.replace(output.with_suffix(".x86-64-v3.osdi"))
    else:
        link_model(tmp, model, *variants[0])
    model.replace(output)


def cc_command(flags):
    return [os.getenv("CC", "cc"), "-std=c11", "-pthread", *flags, "-fPIC"]


def model_sources(tmp):
    # The shim includes the transformed Berkeley .c files in this single TU.
    return ["-I", tmp, HERE / "bsim4_ecl_osdi.c"]


def link_model(tmp, target, march, simd):
    flags = compiler_flags(march, simd=simd)
    if os.name == "nt":
        # Export the ABI globals as data, keeping all Berkeley internals private.
        symbols = ("OSDI_VERSION_MAJOR", "OSDI_VERSION_MINOR", "OSDI_NUM_DESCRIPTORS",
                   "OSDI_DESCRIPTOR_SIZE", "OSDI_DESCRIPTORS", "OSDI_LIM_TABLE",
                   "OSDI_LIM_TABLE_LEN", "ZAMS_OSDI_EXPLICIT_RESIDUALS",
                   "ZAMS_OSDI_STATELESS_INSTANCE", "ZAMS_OSDI_BYPASS_WORDS_V2",
                   "ZAMS_OSDI_BYPASS_OFFSET_V2", "ZAMS_OSDI_BSIM4_OVERWRITE_V1", "ZAMS_OSDI_MX_HOT_V1",
                   "ZAMS_OSDI_TIME_INDEPENDENT_CHARGE",
                   "ZAMS_OSDI_TIME_INDEPENDENT_STAMP", "ZAMS_OSDI_SHARED_SIZE_V1")
        (tmp / "model.def").write_text("EXPORTS\n" + "".join(f"  {s} DATA\n" for s in symbols) +
                                       "  ZAMS_OSDI_EVAL_BATCH_V1\n")
        command = [os.getenv("CC", "cl.exe"), "/nologo", "/std:c11", "/MT", "/O2",
                   *flags, "/LD", "/I", tmp, HERE / "bsim4_ecl_osdi.c", "/link", "/Brepro", "/DEF:model.def",
                   "/OUT:model.osdi"]
    else:
        (tmp / "exports").write_text("{ global: OSDI_*; ZAMS_OSDI_EXPLICIT_RESIDUALS; ZAMS_OSDI_STATELESS_INSTANCE; ZAMS_OSDI_BYPASS_WORDS_V2; ZAMS_OSDI_BYPASS_OFFSET_V2; ZAMS_OSDI_BSIM4_OVERWRITE_V1; ZAMS_OSDI_MX_HOT_V1; ZAMS_OSDI_TIME_INDEPENDENT_CHARGE; ZAMS_OSDI_TIME_INDEPENDENT_STAMP; ZAMS_OSDI_EVAL_BATCH_V1; ZAMS_OSDI_SHARED_SIZE_V1; local: *; };")
        linker = ["-shared", "-Wl,-z,defs,--version-script=exports"]
        if platform.system() == "Darwin":
            names = (tmp / "exports").read_text().split("global:")[1].split("local:")[0]
            (tmp / "symbols").write_text("".join(f"_{s.strip()}\n" for s in names.split(";") if s.strip()))
            linker = ["-dynamiclib", "-Wl,-no_uuid,-install_name,@rpath/bsim4_ecl.osdi",
                      "-Wl,-exported_symbols_list,symbols"]
        command = [*cc_command(flags), *linker, *model_sources(tmp), "-lm", "-o", target]
    subprocess.run(command, cwd=tmp, check=True)
    if platform.system() == "Linux":
        if march == "x86-64":
            mode = ["--march", march]
            if simd is not False:
                mode.append("--bsim4")
        elif march in ("x86-64-v2", "x86-64-v3"):
            mode = ["--baseline", march]
        else:
            return
        subprocess.run([sys.executable, "-I", HERE / "check_osdi_isa.py", *mode, target], check=True)


# Hash the sorted "sha256sum" records (names and contents) separately for
# the Apache-2.0 OR MIT adapter and the fresh build tree. The latter covers
# the transformed ECL-2.0 sources with ngspice-47 BSD-3-Clause changes, all
# generated headers and the byte-identical MPL-2.0 osdi_0_4.h as osdi.h.
ADAPTER = {"bsim4_ecl_osdi.c", "bsim4_ecl_shim.h", "bsim4_ecl_math.h", "bsim4_ecl_batch.h"}
AX_ADAPTER = {"bsim4_ecl_ax.h", "bsim4_ecl_soa.h"}
ADAPTER_SHA256 = "58bb2bf6d349728b6681e2139dfcd0405b9fe91523984a2097f0b187aa65141a"
GENERATED = {"bind.h", "jac.h", "params.h", "thermal.h", "bsim4_math_tables.h",
             "sky130_caps.h", "sky130_overwrite.h", "sky130_current.h", "sky130_taylor.h"}
AX_GENERATED = {f"sky130_ax_{name}.h" for name in
                ("bias", "count", "exact", "iv", "iv_scalar", "jac", "junction", "params", "rhs")}
PREPARED_SHA256 = "e4ca10ab38eca165b22b0f00fe2b030a9a0b7ddb948d2fd7f9a519d73ad46e5a"


def check_inventory(directory, names, expected):
    records = []
    for name in sorted(names):
        path = directory / name
        if path.is_symlink() or not path.is_file():
            raise ValueError(f"expected regular file: {path}")
        records.append(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {name}\n")
    digest = hashlib.sha256("".join(records).encode()).hexdigest()
    if digest != expected:
        raise ValueError(f"{directory}: inventory SHA-256 mismatch: {digest}, expected {expected}")


def dependencies(command, tmp, *, stdin=None, env=None):
    output = subprocess.check_output([*command, "-M", "-MT", "model", "-MF", "-"],
                                     cwd=tmp, input=stdin, env=env, text=True)
    rule = output.replace("\\\n", " ").strip()
    if not rule.startswith("model:") or "\n" in rule:
        raise ValueError(f"unexpected cc -M output: {rule!r}")
    # GCC and Clang quote spaces and '#' with backslashes and double '$' for make.
    return {(tmp / name.replace("$$", "$")).resolve(strict=True)
            for name in shlex.split(rule[len("model:"):])}


def system_headers(cc, tmp):
    # Probe just the standard, POSIX and intrinsic headers using the toolchain's
    # own search path. Never grant a blanket exemption to an include directory.
    headers = "stdlib stdatomic pthread stdbool stdint stdio string stddef math".split()
    if "x86-64" in march_choices():
        headers.extend(["emmintrin", "immintrin"])
    probe = "".join(f"#include <{h}.h>\n" for h in headers)
    env = os.environ.copy()
    for key in ("CPATH", "C_INCLUDE_PATH", "DEPENDENCIES_OUTPUT", "SUNPRO_DEPENDENCIES",
                "LIBRARY_PATH", "COMPILER_PATH", "GCC_EXEC_PREFIX"):
        env.pop(key, None)
    paths = dependencies([*cc, "-x", "c", "-"], tmp, stdin=probe, env=env)
    # A compiler wrapper can force a local -include into both invocations.
    # Only trust probe results inside the native C library or compiler SDK.
    roots = {Path("/usr/include")}
    if platform.system() == "Darwin":
        sdk = subprocess.check_output(["xcrun", "--show-sdk-path"], env=env, text=True).strip()
        roots.add(Path(sdk).resolve() / "usr/include")
    for subdir in ("include", "include-fixed"):
        path = Path(subprocess.check_output([cc[0], "-print-file-name=" + subdir],
                                            env=env, text=True).strip())
        if path.is_absolute():
            roots.add(path.resolve())
    return {path for path in paths if any(root in path.parents for root in roots)}


def check_dependencies(cc, tmp, expected):
    system = system_headers(cc, tmp)
    actual = dependencies([*cc, *model_sources(tmp)], tmp)
    unexpected = actual - expected - system
    missing = expected - actual
    if unexpected or missing:
        raise ValueError(f"cc -M unexpected {sorted(map(str, unexpected))}, "
                         f"missing {sorted(map(str, missing))}")
    return len(actual & system)


def provenance_check(root, tmp, march, simd):
    upstream = prepare_sources(root, tmp)
    check_inventory(HERE, ADAPTER | AX_ADAPTER, ADAPTER_SHA256)
    check_inventory(tmp, upstream | GENERATED | AX_GENERATED | {"osdi.h"}, PREPARED_SHA256)
    # b4.c supplies the parameter table and b4acld.c contributes to field
    # selection. Neither is included directly in the model translation unit.
    included = upstream - {"b4.c", "b4acld.c"}
    for target, packed in image_variants(march, simd):
        flags = compiler_flags(target, simd=packed)
        expected = {HERE / name for name in ADAPTER}
        expected.update(tmp / name for name in included | GENERATED | {"osdi.h"})
        if "-DBSIM4_ENABLE_SIMD" in flags or "-DBSIM4_AX_AVX2_ONLY" in flags:
            expected.update(HERE / name for name in AX_ADAPTER)
            expected.update(tmp / name for name in AX_GENERATED)
        count = check_dependencies(cc_command(flags), tmp, expected)
        print(f"{target}: bsim4_ecl_osdi.c cc -M OK: {len(expected)} pinned inputs, "
              f"{count} system headers")


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--march", choices=march_choices(),
                        help="single target (x86-64 includes runtime-dispatched AVX2 and AVX-512F+VL)")
    parser.add_argument("--simd", action=argparse.BooleanOptionalAction,
                        help="enable packed AX kernels where supported (--no-simd for the scalar oracle)")
    parser.add_argument("--provenance-check", action="store_true",
                        help="audit all model dependencies with cc -M without linking or writing output")
    parser.add_argument("bundle", nargs="?", type=Path, help="defaults to ZAMS_OSDI_DIR")
    parser.add_argument("output", nargs="?", type=Path, help="required for builds")
    parser.add_argument("--rust-taylor", type=Path, help="also regenerate src/arena/mx_layout.rs")
    args = parser.parse_args(argv)
    if args.simd and "x86-64" not in march_choices():
        parser.error("--simd requires an x86-64 GCC or Clang build")
    if args.simd and args.march == "x86-64-v2":
        parser.error("--simd exceeds the x86-64-v2 baseline")
    if args.provenance_check:
        if os.name == "nt":
            parser.error("--provenance-check requires GCC or Clang with -M")
        if args.output or args.rust_taylor:
            parser.error("--provenance-check takes no output or --rust-taylor")
    else:
        if args.output is None:
            args.output, args.bundle = args.bundle, None
        if not args.output or args.output.suffix != ".osdi":
            parser.error("expected a .osdi destination")
    if not args.bundle and os.getenv("ZAMS_OSDI_DIR"):
        args.bundle = Path(os.environ["ZAMS_OSDI_DIR"])
    if not args.bundle:
        parser.error("supply bundle or set ZAMS_OSDI_DIR")
    return args


if __name__ == "__main__":
    args = parse_args()
    if args.provenance_check:
        try:
            with tempfile.TemporaryDirectory() as directory:
                provenance_check(args.bundle, Path(directory).resolve(), args.march, args.simd)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            sys.exit(f"BSIM4 provenance check failed: {error}")
        sys.exit(0)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent.resolve()) as directory:
        build(args.bundle, args.output, Path(directory), march=args.march,
              simd=args.simd, rust_taylor_path=args.rust_taylor)
