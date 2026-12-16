#define CUSTOM_DESCRIPTORS
#include "mock_resistor.c"

// The default label leaves load-time qualification unchanged.
static void report_errors(const char *label, OsdiInitInfo *out) {
    if (!strcmp(label, "null")) {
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
    report_errors(((Model *)m)->label, out);
}

static void instance_errors(void *h, void *i, void *m, double temp, uint32_t nt,
                            OsdiSimParas *p, OsdiInitInfo *out) {
    setup_instance(h, i, m, temp, nt, p, out);
    Instance *inst = i;
    inst->collapsed = !strcmp(inst->label, "short");
    report_errors(inst->label, out);
}

uint32_t OSDI_VERSION_MAJOR = 0, OSDI_VERSION_MINOR = OSDI_VERSION_MINOR_CURR;
uint32_t OSDI_DESCRIPTOR_SIZE = sizeof(OsdiDescriptor), OSDI_NUM_DESCRIPTORS = 1;
OsdiDescriptor OSDI_DESCRIPTORS[1];

__attribute__((constructor)) static void descriptor_init(void) {
    OSDI_DESCRIPTORS[0] = make_descriptor();
    OSDI_DESCRIPTORS[0].num_collapsible = 1;
#ifdef BAD_IS_FLOW
    // Write the wire byte directly. Assignment to C bool would normalize it.
    memset(&nodes[1].is_flow, BAD_IS_FLOW, sizeof(nodes[1].is_flow));
#endif
    OSDI_DESCRIPTORS[0].setup_model = model_errors;
    OSDI_DESCRIPTORS[0].setup_instance = instance_errors;
}
