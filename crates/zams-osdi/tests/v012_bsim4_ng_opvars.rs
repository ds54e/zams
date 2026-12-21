// SPDX-License-Identifier: Apache-2.0 OR MIT
//! Compare the public OSDI descriptor with ngspice's native BSIM4 operating point.
#[path = "support/bsim4_ecl.rs"]
mod berkeley;
#[path = "support/native.rs"]
mod native;
#[path = "../../zams-solve/tests/support/osdi_dir.rs"]
mod osdi_dir;

use std::collections::HashMap;
use std::f64::consts::TAU;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::OnceLock;

const NATIVE: [&str; 7] = [
    "ng_id", "ng_vgs", "ng_vds", "ng_vbs", "ng_cgg", "ng_cgso", "ng_cgdo",
];

// Keep dynamic loading in a standalone OSDI host. Read the actual descriptor
// in slot order and independently stamp the drain residual and gate diagonal.
const HOST: &str = r#"
#include "osdi_0_4.h"
#include <assert.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#else
#include <dlfcn.h>
#endif

int main(int argc, char **argv) {
    assert(argc >= 6);
#ifdef _WIN32
    OsdiDescriptor *d = (OsdiDescriptor *)GetProcAddress(LoadLibraryA(argv[1]), "OSDI_DESCRIPTORS");
#else
    OsdiDescriptor *d = dlsym(dlopen(argv[1], RTLD_NOW), "OSDI_DESCRIPTORS");
#endif
    assert(d && !strcmp(d->name, "bsim4_ecl") && d->num_nodes == 11);
    void *model = calloc(1, d->model_size);
    unsigned char *inst = calloc(1, d->instance_size);
    assert(model && inst);
    for (int k = 6; k < argc; k += 2) {
        uint32_t i = 0;
        while (i < d->num_params && strcmp(d->param_opvar[i].name[0], argv[k])) ++i;
        assert(i < d->num_params && k + 1 < argc);
        uint32_t flags = ACCESS_FLAG_SET | (i < d->num_instance_params ? ACCESS_FLAG_INSTANCE : 0);
        void *value = d->access(inst, model, i, flags);
        assert(value);
        if ((d->param_opvar[i].flags & PARA_TY_MASK) == PARA_TY_INT)
            *(int *)value = atoi(argv[k+1]);
        else
            *(double *)value = atof(argv[k+1]);
    }
    double v[4], f[4] = {0}, c[4][4] = {{0}};
    for (int i = 0; i < 4; ++i) v[i] = atof(argv[i+2]);
    OsdiSimInfo sim = {.prev_solve = v, .flags = ANALYSIS_DC | ANALYSIS_STATIC |
        CALC_OP | CALC_RESIST_RESIDUAL | CALC_REACT_JACOBIAN};
    OsdiInitInfo init;
    d->setup_model(NULL, model, &sim.paras, &init);
    assert(!init.flags && !init.num_errors);
    d->setup_instance(NULL, inst, model, 300.15, 4, &sim.paras, &init);
    assert(!init.flags && !init.num_errors);
    const uint32_t map[] = {0,1,2,3,0,2,1,1,3,3,3};
    memcpy(inst + d->node_mapping_offset, map, sizeof map);
    for (uint32_t i = 0; i < d->num_jacobian_entries; ++i) {
        OsdiJacobianEntry j = d->jacobian_entries[i];
        *(double **)(inst + j.react_ptr_off) = &c[map[j.nodes.node_1]][map[j.nodes.node_2]];
    }
    assert(!d->eval(NULL, inst, model, &sim));
    d->load_residual_resist(inst, model, f);
    d->load_jacobian_react(inst, model, 1.);
    printf("drain %.17g\ngate %.17g\n", f[0], c[1][1]);
    for (uint32_t i = d->num_params; i < d->num_params + d->num_opvars; ++i) {
        OsdiParamOpvar p = d->param_opvar[i];
        assert(p.flags == (uint32_t)(PARA_KIND_OPVAR | PARA_TY_REAL) && !p.len);
        printf("%s %.17g\n", p.name[0], *(double *)d->access(inst, model, i, ACCESS_FLAG_READ));
    }
    free(inst);
    free(model);
}
"#;

fn host() -> &'static Path {
    static HOST_PATH: OnceLock<PathBuf> = OnceLock::new();
    HOST_PATH.get_or_init(|| {
        let dir = native::build_dir();
        let source = dir.join("op.c");
        let exe = dir.join(format!("op{}", std::env::consts::EXE_SUFFIX));
        std::fs::write(&source, HOST).unwrap();
        native::compile(&source, &exe, if cfg!(windows) { &[] } else { &["-ldl"] });
        exe
    })
}

type Values = HashMap<String, f64>;

fn run(cmd: &mut Command) -> String {
    let out = cmd.output().unwrap();
    assert!(out.status.success(), "{cmd:?}: {out:?}");
    String::from_utf8(out.stdout).unwrap()
}

fn sample(lib: &Path, sign: i32, m: i32, nf: i32) -> (Values, String) {
    let s = f64::from(sign);
    let [vd, vg, vs, vb] = [0.8 * s, 1.2 * s, 0., -0.15 * s];
    // Asymmetric overlaps catch swapped selectors. Zero gate-bulk overlap
    // makes the terminal Cgg independently reconstructible from the three asks.
    // Exercise both the planar load and the SKY130 body network. In the
    // latter case the host fixes all body nodes at the same bulk bias.
    let body = i32::from(nf > 1);
    let model = format!(
        "rbodymod={body} vth0={} k1=0.53 k2=-0.0186 cgso=2.3e-10 cgdo=1.1e-10 cgbo=0",
        0.55 * s
    );
    let instance = format!("w=2e-6 l=5e-7 m={m} nf={nf}");
    let mut cmd = Command::new(host());
    cmd.arg(lib)
        .args([vd, vg, vs, vb].map(|v| v.to_string()))
        .arg("type")
        .arg(sign.to_string());
    for assignment in model.split_whitespace().chain(instance.split_whitespace()) {
        let (name, value) = assignment.split_once('=').unwrap();
        cmd.args([name, value]);
    }
    let output = run(&mut cmd);
    let mut values = Values::new();
    let mut names = Vec::new();
    for line in output.lines() {
        let (name, value) = line.split_once(' ').unwrap();
        names.push(name);
        assert!(values.insert(name.into(), value.parse().unwrap()).is_none());
    }
    assert!(names.ends_with(&NATIVE));
    let kind = if sign > 0 { "nmos" } else { "pmos" };
    let deck = format!(
        "BSIM4 annotation
.model dut {kind} level=54 version=4.8.3 {model}
Vd d 0 {vd}
Vg g 0 {vg}
Vb b 0 {vb}
M1 d g 0 b dut {instance}
.control
set numdgt=17
op
print @m1[id] @m1[vgs] @m1[vds] @m1[vbs] @m1[cgg] @m1[cgso] @m1[cgdo] @m1[gm]
let ft = @m1[gm] / (2*pi*(@m1[cgg] + @m1[cgdo] + @m1[cgso]))
print ft
quit
.endc
.end
"
    );
    (values, deck)
}

fn ft(v: &Values) -> f64 {
    v["gm"] / (TAU * (v["ng_cgg"] + v["ng_cgdo"] + v["ng_cgso"]))
}

fn close(name: &str, actual: f64, expected: f64, tolerance: f64) {
    assert!(
        expected.is_finite() && (actual - expected).abs() <= tolerance * expected.abs(),
        "{name}: {actual:e} vs {expected:e}"
    );
}

#[test]
fn native_slots_preserve_polarity_multiplicity_and_terminal_reports() {
    let Some(lib) = berkeley::library() else {
        return;
    };
    for sign in [1, -1] {
        for nf in [1, 2] {
            let (unit, _) = sample(&lib, sign, 1, nf);
            let (triple, _) = sample(&lib, sign, 3, nf);
            for v in [&unit, &triple] {
                for name in NATIVE {
                    assert!(v[name].is_finite(), "{name}");
                }
                for (name, voltage) in [("vgs", 1.2), ("vds", 0.8), ("vbs", -0.15)] {
                    close(name, v[&format!("ng_{name}")], voltage, 1e-14);
                    assert_eq!(v[name], f64::from(sign) * voltage);
                }
                // The terminal current also includes reverse junction leakage.
                assert!(v["ng_id"] > 0. && v["id"] * f64::from(sign) > v["ng_id"]);
                assert!(v["ng_cgg"] > 0. && v["ng_cgso"] > v["ng_cgdo"] && v["ng_cgdo"] > 0.);
                assert!(ft(v).is_finite() && ft(v) > 0.);
                assert_eq!(v["id"].to_bits(), v["drain"].to_bits());
                assert_eq!(v["cgg"].to_bits(), v["gate"].to_bits());
                close(
                    "cgg",
                    v["cgg"],
                    v["ng_cgg"] + v["ng_cgdo"] + v["ng_cgso"],
                    1e-14,
                );
            }
            for name in ["ng_id", "ng_cgg", "ng_cgso", "ng_cgdo", "gm"] {
                close(name, triple[name], 3. * unit[name], 1e-14);
            }
        }
    }
}

#[test]
fn native_asks_and_xschem_ft_match_ngspice_47() {
    let oracle = osdi_dir::osdi_dir().join("local/bin/ngspice");
    if !oracle.try_exists().unwrap() {
        eprintln!("ngspice-47 unavailable, skipping native comparison");
        return;
    }
    assert!(run(Command::new(&oracle).arg("--version")).contains("ngspice-47"));
    let lib = berkeley::library().unwrap();
    let dir = lib.parent().unwrap();
    for sign in [1, -1] {
        for (m, nf) in [(1, 1), (3, 2)] {
            let (v, deck) = sample(&lib, sign, m, nf);
            std::fs::write(dir.join("op.cir"), &deck).unwrap();
            let output = run(Command::new(&oracle)
                .current_dir(dir)
                .args(["-n", "-b", "op.cir"]));
            let expected = |key: &str| {
                output
                    .lines()
                    .find_map(|line| {
                        let (name, value) = line.split_once(" = ")?;
                        (name == key).then(|| value.trim().parse::<f64>().unwrap())
                    })
                    .unwrap_or_else(|| panic!("missing {key} in {output} for {deck}"))
            };
            for name in NATIVE {
                close(
                    name,
                    v[name],
                    expected(&format!("@m1[{}]", &name[3..])),
                    1e-4,
                );
            }
            close("gm", v["gm"], expected("@m1[gm]"), 1e-4);
            close("fT", ft(&v), expected("ft"), 1e-4);
        }
    }
}
