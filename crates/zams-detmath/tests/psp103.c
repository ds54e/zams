// Standalone OSDI host so call-count deltas come only from PSP103.
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include "osdi_0_4.h"
#include <assert.h>
#include <dlfcn.h>
#include <inttypes.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

static void *symbol(void *handle, const char *name) {
    void *p = dlsym(handle, name);
    if (!p) {
        fprintf(stderr, "dlsym %s: %s\n", name, dlerror());
        exit(1);
    }
    return p;
}

static void log_message(void *handle, char *message, uint32_t level) {
    (void)handle;
    fprintf(stderr, "PSP103 log (%u): %s\n", level, message);
}

int main(int argc, char **argv) {
    assert(argc == 2);
    uint64_t (*calls)(uint32_t) = symbol(RTLD_DEFAULT, "zams_detmath_calls");
    void *handle = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
    if (!handle) {
        fprintf(stderr, "dlopen %s: %s\n", argv[1], dlerror());
        return 1;
    }
    assert(*(uint32_t *)symbol(handle, "OSDI_VERSION_MAJOR") == 0);
    assert(*(uint32_t *)symbol(handle, "OSDI_VERSION_MINOR") == 4);
    assert(*(uint32_t *)symbol(handle, "OSDI_DESCRIPTOR_SIZE") == sizeof(OsdiDescriptor));
    assert(*(uint32_t *)symbol(handle, "OSDI_NUM_DESCRIPTORS") == 1);
    const OsdiDescriptor *d = symbol(handle, "OSDI_DESCRIPTORS");
    assert(strcmp(d->name, "PSP103VA") == 0 && d->num_terminals == 4 && d->num_states == 0);
    void (**logger)(void *, char *, uint32_t) = symbol(handle, "osdi_log");
    *logger = log_message;

    void *model = calloc(1, d->model_size);
    unsigned char *inst = calloc(1, d->instance_size);
    assert(model && inst);
    uint32_t *map = (uint32_t *)(inst + d->node_mapping_offset);
    for (uint32_t i = 0; i < d->num_nodes; i++)
        map[i] = i;
    char *names[] = {"gmin", "tnom", NULL}, *empty[] = {NULL};
    double values[] = {1e-12, 27.0};
    OsdiSimInfo sim = {.paras = {names, values, empty, NULL},
                       .flags = ANALYSIS_DC | CALC_RESIST_RESIDUAL};
    OsdiInitInfo init = {0};
    uint64_t before[5];
    for (unsigned j = 0; j < 5; j++)
        before[j] = calls(j);

    // With junctions enabled, PSP103 also calls exp2 while setting their voltage limits.
    uint32_t id = 0;
    while (id < d->num_params && strcasecmp(d->param_opvar[id].name[0], "swjuncap") != 0)
        id++;
    assert(id < d->num_params && (d->param_opvar[id].flags & PARA_TY_MASK) == PARA_TY_INT);
    int32_t *swjuncap = d->access(inst, model, id, ACCESS_FLAG_SET);
    assert(swjuncap);
    *swjuncap = 2;
    d->setup_model(NULL, model, &sim.paras, &init);
    assert(!init.flags && !init.num_errors);
    free(init.errors);
    init = (OsdiInitInfo){0};
    d->setup_instance(NULL, inst, model, 300.15, 4, &sim.paras, &init);
    assert(!init.flags && !init.num_errors);
    free(init.errors);

    // Coalesce shorted nodes before driving D and G. Use the extra slot for ground.
    for (uint32_t k = 0; k < d->num_collapsible; k++) {
        if (!inst[d->collapsed_offset + k])
            continue;
        OsdiNodePair pair = d->collapsible[k];
        uint32_t from = map[pair.node_1];
        uint32_t to = pair.node_2 == UINT32_MAX ? d->num_nodes : map[pair.node_2];
        for (uint32_t i = 0; i < d->num_nodes; i++)
            if (map[i] == from)
                map[i] = to;
    }
    double bias[d->num_nodes + 1], residual[d->num_nodes + 1];
    memset(bias, 0, sizeof(bias));
    bias[map[0]] = 1.2;
    sim.prev_solve = bias;
    double current[2];
    for (unsigned k = 0; k < 2; k++) {
        bias[map[1]] = 1.2 * k;
        assert(d->eval(NULL, inst, model, &sim) == 0);
        memset(residual, 0, sizeof(residual));
        d->load_residual_resist(inst, model, residual);
        for (uint32_t i = 0; i <= d->num_nodes; i++)
            assert(isfinite(residual[i]));
        current[k] = residual[map[0]];
    }
    assert(current[1] > 1e-9 && current[1] > fabs(current[0]));
    const char *names_math[] = {"exp", "exp2", "floor", "log", "pow"};
    for (unsigned j = 0; j < 5; j++) {
        uint64_t delta = calls(j) - before[j];
        if (!delta) {
            fprintf(stderr, "PSP103 did not call %s\n", names_math[j]);
            return 1;
        }
        printf("%s=%" PRIu64 " ", names_math[j], delta);
    }
    printf("Id(off,on)=(%g,%g) A\n", current[0], current[1]);
    free(inst);
    free(model);
    assert(dlclose(handle) == 0);
}
