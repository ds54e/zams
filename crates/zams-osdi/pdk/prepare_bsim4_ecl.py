#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0 OR MIT
"""Build the UC Berkeley BSIM Research Group's BSIM4 4.8.3 offline.

    python3 crates/zams-osdi/pdk/prepare_bsim4_ecl.py "$ZAMS_OSDI_DIR" target/bsim4_ecl.osdi

Requires the pinned osdi.h and tarballs/ngspice-47.tar.gz, Python 3.9+
and either a C99 compiler with an ELF linker or an x64 MSVC developer prompt. Load bsim4_ecl for quasi-static
level 54/14 MOS cards. VERSION=4.5 enables legacy access noise for SKY130.
TNOIMOD=2 exports the coherent pair as noise opvars. NQS is unsupported. See bsim4_ecl.sha256 for
the individual ECL-2.0 inputs. Generated objects contain Berkeley code.
"""
import argparse
import hashlib
import os
from pathlib import Path
import re
import subprocess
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
    op = dict(re.findall(r'^OP\(\s*"(\w+)"\s*,\s*(\w+)', inst, re.M))
    op = {n: v for n, v in op.items() if n not in m}
    op.update(corl_d="0", corl_g="0", corl_tau="0", corl_mode="0")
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


def jacobian(bind):
    # CKTmkVolt assigns these node numbers before any OSDI collapses.
    nodes = "dNode gNodeExt sNode bNode dNodePrime sNodePrime gNodePrime gNodeMid bNodePrime sbNode dbNode".split()
    pairs = sorted({(nodes.index(r), nodes.index(c))
                    for r, c in re.findall(r"TSTALLOC\(\w+,\s*BSIM4(\w+),\s*BSIM4(\w+)\)", bind)
                    if "qNode" not in (r, c)})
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
    # Keep just the doubles also read during evaluation, beside the private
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
        src[name] = re.sub(r"model->(" + "|".join(fields) + r")\b",
                           r"here->pParam->thermal.\1", code)


def build(root, output, tmp, optimize=("-O3", "-fno-math-errno", "-flto")):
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
    pairs, core = jacobian(setup[a:b])
    params = [*parameters(src["b4.c"]), f"enum {{ NJ={len(pairs)} }};"]
    (tmp / "params.h").write_text("\n".join(params))
    (tmp / "jac.h").write_text("\n".join(jacobian_table(pairs, core)))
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
    for name, text in src.items():
        (tmp / name).write_text(text)
    source = HERE / "bsim4_ecl_osdi.c"
    if os.name == "nt":
        # Export the ABI globals as data, keeping all Berkeley internals private.
        symbols = ("OSDI_VERSION_MAJOR", "OSDI_VERSION_MINOR", "OSDI_NUM_DESCRIPTORS",
                   "OSDI_DESCRIPTOR_SIZE", "OSDI_DESCRIPTORS", "OSDI_LIM_TABLE",
                   "OSDI_LIM_TABLE_LEN", "ZAMS_OSDI_EXPLICIT_RESIDUALS",
                   "ZAMS_OSDI_STATELESS_INSTANCE", "ZAMS_OSDI_TIME_INDEPENDENT_CHARGE",
                   "ZAMS_OSDI_TIME_INDEPENDENT_STAMP")
        (tmp / "model.def").write_text("EXPORTS\n" + "".join(f"  {s} DATA\n" for s in symbols) +
                                       "  ZAMS_OSDI_EVAL_BATCH_V1\n")
        command = [os.getenv("CC", "cl.exe"), "/nologo", "/std:c11", "/MD", "/O2",
                   "/fp:precise", "/LD", "/I", tmp, source, "/link", "/DEF:model.def",
                   "/OUT:model.osdi"]
    else:
        (tmp / "exports").write_text("{ global: OSDI_*; ZAMS_OSDI_EXPLICIT_RESIDUALS; ZAMS_OSDI_STATELESS_INSTANCE; ZAMS_OSDI_TIME_INDEPENDENT_CHARGE; ZAMS_OSDI_TIME_INDEPENDENT_STAMP; ZAMS_OSDI_EVAL_BATCH_V1; local: *; };")
        command = [os.getenv("CC", "cc"), "-std=c99", *optimize, "-ffp-contract=off",
                   "-shared", "-fPIC", "-Wl,-z,defs,--version-script=exports", "-I", tmp,
                   source, "-lm", "-o", tmp / "model.osdi"]
    subprocess.run(command, cwd=tmp, check=True)
    (tmp / "model.osdi").replace(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", nargs="?", type=Path, default=os.getenv("ZAMS_OSDI_DIR"))
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if not args.bundle:
        parser.error("supply bundle or set ZAMS_OSDI_DIR")
    if args.output.suffix != ".osdi":
        parser.error("expected a .osdi destination")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent.resolve()) as directory:
        build(args.bundle, args.output, Path(directory))
