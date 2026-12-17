// SPDX-License-Identifier: Apache-2.0 OR MIT
#include "osdi.h"
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    void *inst, *model;
    double *solve, *prev, *next, *f, *q, *lr, *lq;
    uint32_t ret;
} BatchLane;
extern void ZAMS_OSDI_EVAL_BATCH_V1(BatchLane *, uint32_t, OsdiSimParas *,
                                    double, uint32_t, uint32_t);
extern OsdiDescriptor OSDI_DESCRIPTORS[];
extern OsdiLimFunction OSDI_LIM_TABLE[];
static const OsdiDescriptor *const d = OSDI_DESCRIPTORS;

static void *param(void *model, const char *name, uint32_t type) {
    for (uint32_t i = 0; i < d->num_params; ++i) {
        const OsdiParamOpvar *p = &d->param_opvar[i];
        if (!strcmp(p->name[0], name)) {
            assert((p->flags & PARA_TY_MASK) == type);
            return d->access(NULL, model, i, ACCESS_FLAG_SET);
        }
    }
    abort();
}

// Exercise a host that copies a configured instance and only installs the
// resistive pointers for transient loading. Free the old storage so Memcheck
// also catches a stale Berkeley matrix, size or instance pointer.
static void relocate(unsigned char *old, void *model, OsdiSimInfo sim) {
    unsigned char *inst = malloc(d->instance_size);
    assert(inst);
    memcpy(inst, old, d->instance_size);
    free(old);
    uint32_t n = d->num_jacobian_entries;
    double g[n], c[n], next[12], prev[12] = {0};
    double **jr = (double **)(inst + d->jacobian_ptr_resist_offset);
    uint32_t *state = (uint32_t *)(inst + d->state_idx_off);
    assert(d->num_states == 12);
    for (uint32_t i = 0; i < 12; ++i) state[i] = i;
    sim.prev_state = prev;
    sim.next_state = next;
    sim.flags = ANALYSIS_TRAN | ENABLE_LIM | INIT_LIM | CALC_RESIST_JACOBIAN |
                CALC_REACT_JACOBIAN | CALC_REACT_LIM_RHS;
    assert(d->eval(NULL, inst, model, &sim) == EVAL_RET_FLAG_LIM);
    memcpy(prev, next, sizeof prev);
    sim.flags &= ~INIT_LIM;
    sim.prev_solve[1] = 12;
    assert(d->eval(NULL, inst, model, &sim) == EVAL_RET_FLAG_LIM);
    for (uint32_t i = 0; i < n; ++i) {
        g[i] = c[i] = 0;
        jr[i] = &g[i];
        *(double **)(inst + d->jacobian_entries[i].react_ptr_off) = &c[i];
    }
    d->load_jacobian_resist(inst, model);
    d->load_jacobian_react(inst, model, 1);
    double combined[n];
    bool reactive = false;
    for (uint32_t i = 0; i < n; ++i) {
        reactive |= c[i] != 0;
        combined[i] = 0.125;
        jr[i] = &combined[i];
        *(double **)(inst + d->jacobian_entries[i].react_ptr_off) = NULL;
    }
    assert(reactive);
    d->load_jacobian_tran(inst, model, 1e12);
    for (uint32_t i = 0; i < n; ++i)
        assert(combined[i] == 0.125 + (g[i] + 1e12 * c[i]));
    free(inst);
}

static void check(int thermal, int gate, int body) {
    void *model = calloc(1, d->model_size);
    unsigned char *inst = calloc(1, d->instance_size);
    assert(model && inst);
    *(int *)param(model, "tnoimod", PARA_TY_INT) = thermal;
    *(int *)param(model, "rgatemod", PARA_TY_INT) = gate;
    *(int *)param(model, "rbodymod", PARA_TY_INT) = body;
    if (!thermal && !gate && !body) {
        // Trigger both printf (invalid selector) and fprintf(stdout, ...) (missing k2).
        *(int *)param(model, "mobmod", PARA_TY_INT) = 99;
        *(double *)param(model, "k1", PARA_TY_REAL) = 0.53;
    }
    OsdiInitInfo init;
    memset(&init, 0xff, sizeof init);
    OsdiSimInfo sim = {.flags = ANALYSIS_NOISE | CALC_NOISE | CALC_OP};
    d->setup_model(NULL, model, &sim.paras, &init);
    assert(!init.flags && !init.num_errors && !init.errors);
    unsigned char card[d->model_size];
    memcpy(card, model, sizeof card);
    memset(&init, 0xff, sizeof init);
    d->setup_instance(NULL, inst, model, 300.15, 4, &sim.paras, &init);
    assert(!init.flags && !init.num_errors && !init.errors);

    // Ensure the selectors actually reached setup, including the midgate.
    const bool *collapsed = (const bool *)(inst + d->collapsed_offset);
    assert(d->num_collapsible == 7);
    assert(collapsed[0] == (thermal != 1) && collapsed[1] == (thermal != 1));
    assert(collapsed[2] == (gate == 0) && collapsed[3] == (gate != 3));
    for (int i = 4; i < 7; ++i) assert(collapsed[i] == (body == 0));

    // D G S B DI SI GI GM BI SB DB. Keep internal nodes at their terminal biases.
    double v[] = {0, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0};
    assert(d->num_nodes == sizeof v / sizeof *v);
    uint32_t *map = (uint32_t *)(inst + d->node_mapping_offset);
    for (uint32_t i = 0; i < d->num_nodes; ++i) map[i] = i;
    sim.prev_solve = v;
    const double *cgg = NULL;
    for (uint32_t i = d->num_params; i < d->num_params + d->num_opvars; ++i)
        if (!strcmp(d->param_opvar[i].name[0], "cgg"))
            cgg = d->access(inst, model, i, ACCESS_FLAG_READ);
    assert(cgg);
    double power[d->num_noise_src], reference[d->num_noise_src];
    const double frequencies[] = {0, -1, 1, 1e6};
    for (int on = 0; on <= 1; ++on) {
        v[0] = v[4] = on * 0.8;
        assert(d->eval(NULL, inst, model, &sim) == 0);
        double diagonal = *cgg;
        d->load_noise(inst, model, 1, reference);
        // Compare the OP-only gate capacitance with a fresh AC stamp and
        // its repeat at the same bias. Change the simulator parameter layout.
        OsdiSimInfo ac = sim;
        ac.flags = ANALYSIS_AC | CALC_OP | CALC_REACT_JACOBIAN;
        ac.paras.names = (char *[]){"tnom", "gmin", NULL};
        ac.paras.vals = (double[]){27, 1e-12};
        for (int repeat = 0; repeat < 2; ++repeat) {
            assert(d->eval(NULL, inst, model, &ac) == 0);
            assert(!memcmp(cgg, &diagonal, sizeof diagonal));
        }
        ac.paras.names = (char *[]){NULL};
        assert(d->eval(NULL, inst, model, &ac) == 0);
        assert(!memcmp(cgg, &diagonal, sizeof diagonal));
        for (size_t j = 0; j < sizeof frequencies / sizeof *frequencies; ++j) {
            double hz = frequencies[j];
            d->load_noise(inst, model, hz, power);
            for (uint32_t i = 0; i < d->num_noise_src; ++i) {
                assert(isfinite(power[i]) && power[i] >= 0);
                if (d->noise_source_type[i] == NOISE_TYPE_FLICKER) {
                    if (hz <= 0) assert(power[i] == 0);
                } else {
                    assert(power[i] == reference[i]);
                }
            }
        }
    }
    relocate(inst, model, sim);
    assert(!memcmp(model, card, sizeof card));
    free(model);
}

int main(void) {
    // Empty or incomplete raw batches must return before reading any lane.
    ZAMS_OSDI_EVAL_BATCH_V1(NULL, 0, NULL, 0, 0, 0);
    OsdiSimParas paras = {0};
    BatchLane lane = {.ret = UINT32_MAX};
    ZAMS_OSDI_EVAL_BATCH_V1(&lane, 0, &paras, 0, 0, 0);
    ZAMS_OSDI_EVAL_BATCH_V1(NULL, 1, &paras, 0, 0, 0);
    ZAMS_OSDI_EVAL_BATCH_V1(&lane, 1, NULL, 0, 0, 0);
    assert(lane.ret == UINT32_MAX);
    assert(!strcmp(d->name, "bsim4_ecl"));
    for (int i = 0; i < 3; ++i) assert(!OSDI_LIM_TABLE[i].func_ptr);
    for (uint32_t i = 1; i < d->num_jacobian_entries; ++i) {
        OsdiNodePair a = d->jacobian_entries[i-1].nodes, b = d->jacobian_entries[i].nodes;
        assert(a.node_1 < b.node_1 || (a.node_1 == b.node_1 && a.node_2 < b.node_2));
    }
    for (int t = 0; t <= 2; ++t)
        for (int g = 0; g <= 3; ++g)
            for (int b = 0; b <= 2; ++b)
                check(t, g, b);
}
