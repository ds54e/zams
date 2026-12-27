// Standalone probe for the pinned SG13G2 LV NMOS. No simulator or noise fold.
// cc -std=c11 -O2 sg13_raw.c -ldl -lm -o /tmp/sg13_raw
// /tmp/sg13_raw "$ROOT/osdi/psp103.osdi" "$ROOT/decks/ihp_sg13g2_lv_flat.mod"
#include "../../../zams-osdi/tests/osdi_mock/osdi_0_4.h"
#include <assert.h>
#include <dlfcn.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

#ifdef NDEBUG
#error "This probe requires assertions"
#endif

static void log_message(void *handle, char *message, uint32_t level) {
    (void)handle;
    fprintf(stderr, "PSP103 (%u) %s\n", level, message);
}

static uint32_t index_of(const OsdiDescriptor *d, const char *name) {
    for (uint32_t i = 0; i < d->num_params + d->num_opvars; i++) {
        const OsdiParamOpvar *p = &d->param_opvar[i];
        for (uint32_t j = 0; j <= p->num_alias; j++)
            if (!strcasecmp(name, p->name[j]))
                return i;
    }
    fprintf(stderr, "Unknown PSP103 parameter %s\n", name);
    exit(3);
}

int main(int argc, char **argv) {
    assert(argc == 3);
    void *lib = dlopen(argv[1], RTLD_NOW | RTLD_LOCAL);
    assert(lib);
    const OsdiDescriptor *d = dlsym(lib, "OSDI_DESCRIPTORS");
    const uint32_t *size = dlsym(lib, "OSDI_DESCRIPTOR_SIZE");
    void (**logger)(void *, char *, uint32_t) = dlsym(lib, "osdi_log");
    const uint32_t *minor = dlsym(lib, "OSDI_VERSION_MINOR");
    assert(d && size && *size == sizeof(*d) && logger && minor && *minor == 4);
    assert(!strcmp(d->name, "PSP103VA") && d->load_noise && d->load_noise_params);
    *logger = log_message;
    unsigned char *inst = calloc(1, d->instance_size);
    void *model = calloc(1, d->model_size);
    assert(inst && model && d->num_states == 0 && d->num_terminals == 4);

    // The first .model in this flattened card has scalar SI assignments.
    FILE *card = fopen(argv[2], "r");
    assert(card);
    char header[1024];
    do {
        assert(fgets(header, sizeof(header), card));
    } while (strncmp(header, ".model ", 7));
    assert(strstr(header, "sg13g2_lv_nmos_psp"));
    char line[1024] = "w=5e-7 l=1.3e-7 nf=1 mult=1 as=1.7e-13 ad=1.7e-13 ps=1.68e-6 pd=1.68e-6";
    do {
        for (char *kv = strtok(line, " \t\r\n"); kv; kv = strtok(NULL, " \t\r\n")) {
            if (!strcmp(kv, "+"))
                continue;
            char name[96];
            double v;
            assert(sscanf(kv, "%95[^=]=%lf", name, &v) == 2);
            uint32_t id = index_of(d, name);
            assert(id < d->num_params);
            uint32_t flags = d->param_opvar[id].flags;
            uint32_t scope = flags & PARA_KIND_INST ? ACCESS_FLAG_INSTANCE : 0;
            void *slot = d->access(inst, model, id, scope | ACCESS_FLAG_SET);
            assert(slot && (flags & PARA_TY_MASK) <= PARA_TY_INT);
            if ((flags & PARA_TY_MASK) == PARA_TY_INT)
                *(int32_t *)slot = (int32_t)v;
            else
                *(double *)slot = v;
        }
    } while (fgets(line, sizeof(line), card) && line[0] == '+');
    fclose(card);

    char *names[] = {"gmin", "tnom", NULL}, *empty[] = {NULL};
    double vals[] = {1e-12, 27.};
    OsdiSimInfo sim = {.paras = {names, vals, empty, NULL}};
    OsdiInitInfo init = {0};
    d->setup_model(NULL, model, &sim.paras, &init);
    assert(!init.num_errors && !init.flags);
    free(init.errors);
    init = (OsdiInitInfo){0};
    d->setup_instance(NULL, inst, model, 300.15, 4, &sim.paras, &init);
    assert(!init.num_errors && !init.flags);
    free(init.errors);

    // Drive the intrinsic contacts at the same voltages as their pins.
    // The auxiliary NOII flow and body contacts stay at zero.
    assert(d->num_nodes == 13 && d->num_noise_src == 16);
    assert(!strcmp(d->noise_sources[1].name, "flicker"));
    assert(!strcmp(d->nodes[5].name, "GP") && !strcmp(d->nodes[6].name, "SI"));
    assert(!strcmp(d->nodes[7].name, "DI"));
    uint32_t *map = (uint32_t *)(inst + d->node_mapping_offset);
    for (uint32_t i = 0; i < d->num_nodes; i++)
        map[i] = i;
    int status = 0;
    for (int reverse = 0; reverse <= 1; reverse++) {
        double vd = reverse ? .347 : .655, vs = reverse ? .655 : .347;
        double bias[13] = {vd, 1.2, vs, 0., 0., 1.2, vs, vd};
        sim.prev_solve = bias;
        sim.flags = ANALYSIS_NOISE | CALC_NOISE;
        assert(d->eval(NULL, inst, model, &sim) == 0);
        double raw[16], power[16], exponent[16];
        for (unsigned i = 0; i < d->num_noise_src; i++)
            raw[i] = power[i] = exponent[i] = NAN;
        d->load_noise(inst, model, 1., raw);
        d->load_noise_params(inst, model, power, exponent);
        // Request operating-point diagnostics only after recording the ABI outputs.
        sim.flags |= CALC_OP;
        assert(d->eval(NULL, inst, model, &sim) == 0);
        double sdint = *(double *)d->access(inst, model, index_of(d, "sdint"), ACCESS_FLAG_READ);
        double sfl = *(double *)d->access(inst, model, index_of(d, "sfl"), ACCESS_FLAG_READ);
        printf("Vds=%+.3f sdint=%+.0f sfl=%.16e raw[1]=%+.16e power[1]=%+.16e EF=%g\n",
               vd - vs, sdint, sfl, raw[1], power[1], exponent[1]);
        fflush(stdout);
        // The TT card disables flickeredge. Only channel flicker can be negative.
        for (unsigned i = 0; i < d->num_noise_src; i++) {
            if (i == 1)
                continue; // Checked against sdint and sfl below.
            if (!isfinite(raw[i]) || raw[i] < 0.) {
                fprintf(stderr, "PSP103 source %u (%s) at 1 Hz has invalid raw PSD %.16e\n",
                        i, d->noise_sources[i].name, raw[i]);
                status = 5;
            }
        }
        // PSP103_module.include:1949 signs the 1 Hz coefficient with sigVds.
        // Both biases are on. Scale the tolerance to SFL, which is about 6e-17.
        const double expected = sdint * sfl;
        const double tol = 1e-12 * sfl;
        if (sdint != (vd < vs ? -1. : 1.) || !isfinite(sfl) || sfl <= 0. ||
            !isfinite(raw[1]) || signbit(raw[1]) != signbit(sdint) ||
            fabs(raw[1] - expected) > tol || fabs(fabs(raw[1]) - sfl) > tol ||
            !isfinite(power[1]) || fabs(power[1] - raw[1]) > tol || !isfinite(exponent[1])) {
            fprintf(stderr, "PSP103 flicker mismatch at Vds=%+.3f, expected sdint * sfl = %+.16e\n",
                    vd - vs, expected);
            status = 5;
        }
    }
    free(inst);
    free(model);
    dlclose(lib);
    if (!status)
        puts("sg13_raw PASS: PSP103 raw[1] = sdint * sfl at 1 Hz for both Vds polarities");
    return status;
}
