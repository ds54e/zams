# SPDX-License-Identifier: Apache-2.0
"""Adapt the two pinned Berkeley trees in private build directories."""
import re


def parameters(table, v32):
    instance, model = table.split("IFparm BSIM3mPTable")

    def inputs(text):
        return {name: (code, ty) for name, code, ty in re.findall(
            r'IOP\(\s*"(\w+)"\s*,\s*(\w+)\s*,\s*IF_(\w+)', text)}

    inst, card = inputs(instance), inputs(model)
    # Zams selects the family. The 3.2 tree still branches on the patch
    # string, including the original "3.2" used by SKY130.
    if not v32:
        del card["version"]
    card["type"] = ("0", "INTEGER")
    params = {**inst, **card}
    op = dict(re.findall(r'^OP\(\s*"(\w+)"\s*,\s*(\w+)', instance, re.M))
    yield f"enum {{ NI={len(inst)}, NP={len(params)}, NO={len(op)} }};"
    yield "static OsdiParamOpvar parameters[] = {"
    for name in [*params, *op]:
        kind = "INST" if name in inst else "MODEL" if name in card else "OPVAR"
        ty = params.get(name, (0, "REAL"))[1]
        if ty not in ("REAL", "INTEGER", "FLAG", "STRING"):
            raise ValueError(f"unsupported type for {name}")
        tag = {"REAL": "REAL", "STRING": "STR"}.get(ty, "INT")
        yield f'{{(char*[]){{"{name}"}},0,"","",PARA_KIND_{kind}|PARA_TY_{tag},0}},'
    for terminal in "dgsb":
        yield (f'{{(char*[]){{"q{terminal}_terminal"}},0,"Signed terminal charge","C",'
               'PARA_KIND_OPVAR|PARA_TY_REAL,0},')
    yield "};"
    for key, ids in (("iid", inst), ("mid", card)):
        values = ",".join(ids.get(n, ("0",))[0] for n in params)
        yield f"static const int {key}[] = {{{values}}};"
    yield "static const int oid[] = {" + ",".join(op.values()) + "};"
    yield "enum {" + ",".join(f"P_{n}={i}" for i, n in enumerate(params)) + "};"


def bindings(setup):
    nodes = "dNode gNode sNode bNode dNodePrime sNodePrime".split()
    entries = re.findall(r"TSTALLOC\(BSIM3(\w+Ptr),\s*BSIM3(\w+),\s*BSIM3(\w+)\)", setup)
    for ptr, row, col in entries:
        if "qNode" not in (row, col):
            yield f"BIND(BSIM3{ptr},{nodes.index(row)},{nodes.index(col)})"


def prepare(files, directory):
    # Both trees use the same simulator interface. Normalize the 3.2 prefix
    # only in scratch space, retaining its defaults, revision tests and noise.
    def normalize(text):
        text = text.replace("BSIM3v32", "BSIM3").replace("bsim3v32", "bsim3")
        return re.sub(r'^\s*#include "ngspice/.*$', '', text, flags=re.M)

    src = {name.replace("v32", ""): normalize(data.decode())
           for name, data in files.items() if name.endswith((".h", ".c"))}
    table = src.pop("b3.c")
    (directory / "parameters.h").write_text("\n".join(parameters(table, "b3v32.c" in files)))
    rows = list(bindings(src["b3set.c"]))
    if len(rows) != 22:
        raise ValueError("unexpected BSIM3 quasi-static stencil")
    (directory / "bindings.h").write_text("\n".join(rows) + "\n")

    # The host owns the node indices and all memory, diagnostics and history.
    src["bsim3def.h"] = src["bsim3def.h"].replace("const int BSIM3", "int BSIM3")
    # Once the forward-body clamp selects Vbs itself, its derivative is 1.
    # Upstream retains the slope of the discarded smooth branch, which
    # violates the host's finite-difference dQ/dV check in reverse mode.
    clamp = "if (Vbseff < Vbs)\n          {   Vbseff = Vbs;"
    if src["b3ld.c"].count(clamp) != 1:
        raise ValueError("unexpected body-bias clamp")
    src["b3ld.c"] = src["b3ld.c"].replace(clamp, clamp + " dVbseff_dVb = 1.0;")
    check = src["b3check.c"]
    start = check.index("    FILE *fplog;")
    end = check.index("    if (", check.index("wl->wl_word ="))
    src["b3check.c"] = (check[:start] + "    pParam = here->pParam;\n"
                        + check[end:check.index("    if (wlstart->wl_next)")]
                        + "    return Fatal_Flag;\n}\n")

    # Extract the instantaneous N_DENS case, before ngspice's integration
    # and output-vector handling. Keep both thermal and 1/f branches verbatim.
    noise = src.pop("b3noi.c")
    functions = noise[:noise.index("\nint\nBSIM3noise")].rstrip()
    start = noise.index("NevalSrc(&noizDens[BSIM3RDNOIZ]")
    end = noise.index("lnNdens[BSIM3FLNOIZ]", start)
    (directory / "strong.h").write_text(functions)
    (directory / "density.h").write_text(noise[start:end])
    for name, source in src.items():
        (directory / name).write_text(source)
