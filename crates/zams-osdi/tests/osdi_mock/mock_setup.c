#define CUSTOM_DESCRIPTORS
#include "mock_resistor.c"

MOCK_EXPORT void (*osdi_log)(void *, char *, uint32_t);

// Only explicit fault labels inject setup errors.
static void report_errors(void *h, const char *label, OsdiInitInfo *out) {
    if (!strcmp(label, "fatal")) {
        osdi_log(h, "setup aborted", LOG_LVL_FATAL);
    } else if (!strcmp(label, "null")) {
        out->num_errors = 1;
        out->errors = NULL;
    } else if (!strcmp(label, "misaligned")) {
        static _Alignas(OsdiInitError) unsigned char storage[sizeof(OsdiInitError) + 1];
        unsigned char *bad = storage + 1;
        out->num_errors = 1;
        memcpy(&out->errors, &bad, sizeof(bad));
    } else if (!strcmp(label, "mixed")) {
        out->flags = EVAL_RET_FLAG_FATAL;
        out->num_errors = 2;
        out->errors = malloc(2 * sizeof(*out->errors));
        out->errors[0].code = UINT32_MAX; // Unknown payload is intentionally uninitialized.
        out->errors[1] = (OsdiInitError){INIT_ERR_OUT_OF_BOUNDS, {.parameter_id = 0}};
    }
}

static void model_errors(void *h, void *m, OsdiSimParas *p, OsdiInitInfo *out) {
    setup_model(h, m, p, out);
#ifdef REQUIRED_R
    if (!((Model *)m)->r_given) ((Model *)m)->r = 0.;
#endif
    report_errors(h, ((Model *)m)->label, out);
}

static void instance_errors(void *h, void *i, void *m, double temp, uint32_t nt,
                            OsdiSimParas *p, OsdiInitInfo *out) {
    setup_instance(h, i, m, temp, nt, p, out);
#ifdef REQUIRED_R
    if (!((Model *)m)->r_given) out->flags = EVAL_RET_FLAG_FATAL;
#endif
    Instance *inst = i;
    inst->collapsed = !strcmp(inst->label, "short");
    report_errors(h, inst->label, out);
}

MOCK_EXPORT uint32_t OSDI_VERSION_MAJOR = 0, OSDI_VERSION_MINOR = OSDI_VERSION_MINOR_CURR;
MOCK_EXPORT uint32_t OSDI_DESCRIPTOR_SIZE = sizeof(OsdiDescriptor), OSDI_NUM_DESCRIPTORS = 1;
MOCK_EXPORT OsdiDescriptor OSDI_DESCRIPTORS[3];

MOCK_INIT(descriptor_init) {
    OSDI_DESCRIPTORS[0] = make_descriptor();
    OSDI_DESCRIPTORS[0].num_collapsible = 1;
#ifdef BAD_IS_FLOW
    // Write the wire byte directly. Assignment to C bool would normalize it.
    memset(&nodes[1].is_flow, BAD_IS_FLOW, sizeof(nodes[1].is_flow));
#endif
    OSDI_DESCRIPTORS[0].setup_model = model_errors;
    OSDI_DESCRIPTORS[0].setup_instance = instance_errors;
#ifdef REQUIRED_R
    // Same zero default without the guard, then an independent usable model.
    OSDI_NUM_DESCRIPTORS = 3;
    OSDI_DESCRIPTORS[1] = OSDI_DESCRIPTORS[0];
    OSDI_DESCRIPTORS[1].name = "unguarded";
    OSDI_DESCRIPTORS[1].setup_instance = setup_instance;
    OSDI_DESCRIPTORS[2] = make_descriptor();
    OSDI_DESCRIPTORS[2].name = "good";
#endif
#ifdef CASE_COLLISION
    static char *names[] = {"r", "Resistance", "SIGMA", "amps"};
    params[3].name = names;
    params[3].num_alias = 3;
#endif
}
