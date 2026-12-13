// SPDX-License-Identifier: Apache-2.0 OR MIT
#include "osdi.h"
#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

extern OsdiDescriptor OSDI_DESCRIPTORS[];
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
    OsdiInitInfo init = {0};
    OsdiSimInfo sim = {.flags = ANALYSIS_NOISE | CALC_NOISE | CALC_OP};
    d->setup_model(NULL, model, &sim.paras, &init);
    assert(!init.flags && !init.num_errors);
    d->setup_instance(NULL, inst, model, 300.15, 4, &sim.paras, &init);
    assert(!init.flags && !init.num_errors);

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
    double power[d->num_noise_src], reference[d->num_noise_src];
    const double frequencies[] = {0, -1, 1, 1e6};
    for (int on = 0; on <= 1; ++on) {
        v[0] = v[4] = on * 0.8;
        assert(d->eval(NULL, inst, model, &sim) == 0);
        d->load_noise(inst, model, 1, reference);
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
    free(inst);
    free(model);
}

int main(void) {
    assert(!strcmp(d->name, "bsim4_ecl"));
    for (int t = 0; t <= 2; ++t)
        for (int g = 0; g <= 3; ++g)
            for (int b = 0; b <= 2; ++b)
                check(t, g, b);
}
