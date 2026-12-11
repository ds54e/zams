// SPDX-License-Identifier: Apache-2.0
// OSDI 0.4 adapter for the archived VA-Models bsim4va. The DSO supplies all
// residuals and Jacobians. Add its missing depletion tangent at exactly zero
// junction bias. Build against the pinned binary with prepare_bsim4.py.
#include "osdi_0_4.h"
#include <dlfcn.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

OsdiDescriptor OSDI_DESCRIPTORS[1];
static const OsdiDescriptor *native;
enum { DI = 4, SI = 5, BI = 8, SBULK = 9, DBULK = 10, NODES = 11 };
static const unsigned bulk[] = {SBULK, DBULK}, contact[] = {SI, DI};
static unsigned type_param, slots[2][4];

typedef struct {
    double capacitance[2];
    bool zero_bias[2];
} Junctions;

static Junctions *junctions(void *inst) {
    return (Junctions *)((char *)inst + native->instance_size);
}

static void setup_instance(void *handle, void *inst, void *model, double temp,
                           uint32_t pins, OsdiSimParas *paras, OsdiInitInfo *res) {
    native->setup_instance(handle, inst, model, temp, pins, paras, res);
    if (res->flags || res->num_errors)
        return;

    // In forward bias Q(v) = C0*v + k*v^2. Recover C0 from two values of
    // the installed model's isolated source/drain bulk charge residuals.
    // This includes geometry, temperature, grading and all sidewall terms.
    // Use a private instance image and distinct descriptor nodes, even when
    // the circuit ties the source and bulk. This descriptor has no states.
    unsigned char *probe = malloc(native->instance_size);
    if (!probe) {
        res->flags |= EVAL_RET_FLAG_FATAL;
        return;
    }
    int polarity = *(int *)native->access(inst, model, type_param, ACCESS_FLAG_READ);
    double h = polarity * 1e-3;
    double q[2][2];
    for (unsigned point = 0; point < 2; ++point) {
        memcpy(probe, inst, native->instance_size);
        uint32_t *map = (uint32_t *)(probe + native->node_mapping_offset);
        double volts[NODES] = {0};
        for (unsigned i = 0; i < NODES; ++i)
            map[i] = i;
        volts[BI] = volts[SBULK] = volts[DBULK] = (1 + point) * h;
        OsdiSimInfo info = {.paras = *paras, .prev_solve = volts,
                            .flags = ANALYSIS_TRAN | CALC_REACT_RESIDUAL};
        res->flags |= native->eval(handle, probe, model, &info);
        if (res->flags) {
            free(probe);
            return;
        }
        for (unsigned j = 0; j < 2; ++j)
            memcpy(&q[point][j], probe + native->nodes[bulk[j]].react_residual_off,
                   sizeof(double));
    }
    free(probe);
    for (unsigned j = 0; j < 2; ++j) {
        double c0 = (4 * q[0][j] - q[1][j]) / (2 * h);
        if (!isfinite(c0))
            res->flags |= EVAL_RET_FLAG_FATAL;
        junctions(inst)->capacitance[j] = c0;
    }
}

static uint32_t eval(void *handle, void *inst, void *model, OsdiSimInfo *info) {
    uint32_t flags = native->eval(handle, inst, model, info);
    const uint32_t *map = (uint32_t *)((char *)inst + native->node_mapping_offset);
    const double *v = info->prev_solve;
    // Match vbs_jct and vbd_jct in the VA equations. With RBODYMOD=0
    // sbulk, dbulk and bi collapse together.
    bool dynamic = info->flags & CALC_REACT_JACOBIAN;
    junctions(inst)->zero_bias[0] = dynamic && v[map[SBULK]] == v[map[SI]];
    junctions(inst)->zero_bias[1] =
        dynamic && v[map[DBULK]] - v[map[SI]] == v[map[DI]] - v[map[SI]];
    return flags;
}

static void stamp(void *inst, double scale, bool combined) {
    Junctions *js = junctions(inst);
    double **resist = (double **)((char *)inst + native->jacobian_ptr_resist_offset);
    for (unsigned j = 0; j < 2; ++j) {
        if (!js->zero_bias[j])
            continue;
        for (unsigned k = 0; k < 4; ++k) {
            unsigned index = slots[j][k];
            uint32_t offset = native->jacobian_entries[index].react_ptr_off;
            double *dst = combined ? resist[index] : *(double **)((char *)inst + offset);
            *dst += ((k == 0 || k == 3) ? scale : -scale) * js->capacitance[j];
        }
    }
}

static void load_react(void *inst, void *model, double scale) {
    native->load_jacobian_react(inst, model, scale);
    stamp(inst, scale, false);
}

static void load_tran(void *inst, void *model, double scale) {
    native->load_jacobian_tran(inst, model, scale);
    stamp(inst, scale, true);
}

static void rhs_tran(void *inst, void *model, double *rhs, double *v, double scale) {
    native->load_spice_rhs_tran(inst, model, rhs, v, scale);
    const uint32_t *map = (uint32_t *)((char *)inst + native->node_mapping_offset);
    Junctions *js = junctions(inst);
    for (unsigned j = 0; j < 2; ++j) {
        if (js->zero_bias[j]) {
            unsigned a = map[bulk[j]], b = map[contact[j]];
            double current = scale * js->capacitance[j] * (v[a] - v[b]);
            rhs[a] += current;
            rhs[b] -= current;
        }
    }
}

__attribute__((constructor)) static void initialize(void) {
    // Other exported OSDI data, including the logger, are provided by the
    // DT_NEEDED dependency. A zero descriptor causes the loader to reject
    // an unexpected ABI before invoking any callback.
    void *lib = dlopen(BSIM4_LIBRARY, RTLD_NOW | RTLD_NOLOAD);
    if (!lib)
        return;
    native = dlsym(lib, "OSDI_DESCRIPTORS");
    dlclose(lib); // DT_NEEDED retains the library for the adapter's lifetime.
    if (!native || strcmp(native->name, "bsim4va") || native->num_nodes != NODES ||
        native->num_states || native->instance_size % _Alignof(Junctions))
        return;
    const char *names[] = {"d", "g", "s", "b", "di", "si", "gi", "gm", "bi", "sbulk", "dbulk"};
    for (unsigned i = 0; i < NODES; ++i)
        if (strcmp(native->nodes[i].name, names[i]))
            return;
    for (type_param = 0; type_param < native->num_params; ++type_param)
        if (!strcmp(native->param_opvar[type_param].name[0], "type"))
            break;
    if (type_param == native->num_params)
        return;
    for (unsigned j = 0; j < 2; ++j) {
        unsigned ends[] = {bulk[j], contact[j]};
        for (unsigned k = 0; k < 4; ++k) {
            unsigned i = 0;
            for (; i < native->num_jacobian_entries; ++i) {
                OsdiJacobianEntry entry = native->jacobian_entries[i];
                if (entry.nodes.node_1 == ends[k / 2] && entry.nodes.node_2 == ends[k % 2] &&
                    entry.react_ptr_off != UINT32_MAX)
                    break;
            }
            if (i == native->num_jacobian_entries)
                return;
            slots[j][k] = i;
        }
    }
    OsdiDescriptor *d = OSDI_DESCRIPTORS;
    *d = *native;
    d->instance_size += sizeof(Junctions);
    d->setup_instance = setup_instance;
    d->eval = eval;
    d->load_jacobian_react = load_react;
    d->load_jacobian_tran = load_tran;
    d->load_spice_rhs_tran = rhs_tran;
    // Advertise the pointer-based loaders which carry the corrected stamp.
    d->write_jacobian_array_react = NULL;
    d->load_jacobian_with_offset_react = NULL;
}
