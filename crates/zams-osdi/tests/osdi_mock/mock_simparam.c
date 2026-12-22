// Scaled conductance with a model-selected $simparam exposed as an opvar.
#define VERSION_04
#define CUSTOM_DESCRIPTORS
#define MOCK_BATCH
#define MODEL_NAME "simparam"
#define N 2
#define T 2
#define HAS_CHARGE 0
#define COLLAPSES 0
#define PARAMS 1
#define INST_PARAMS 0
#define STATES 0
#define BOUND X
#include "device.h"

static char *node_names[] = {"p", "n"};
static OsdiParamOpvar params[] = {
    PARAM("key", PARA_KIND_MODEL, PARA_TY_STR),
    PARAM("value", PARA_KIND_OPVAR, PARA_TY_REAL),
};

static void *access_param(void *inst, void *model, uint32_t id, uint32_t flags) {
    (void)flags;
    switch (id) {
    case 0: return &((Model *)model)->label;
    case 1: return &((Instance *)inst)->op;
    default: return NULL;
    }
}

static double simparam(const OsdiSimParas *p, const char *key, double fallback) {
    for (size_t k = 0; p->names[k]; ++k)
        if (!strcmp(p->names[k], key)) return p->vals[k];
    return fallback;
}

static void configure(Model *m, OsdiInitInfo *out) {
    (void)out;
    if (!m->label) m->label = "gdev";
}
static void initialize(Instance *i, Model *m) { (void)i; (void)m; }

static void model_probe(void *h, void *m, OsdiSimParas *p, OsdiInitInfo *out) {
    setup_model(h, m, p, out);
    Model *model = m;
    model->r = simparam(p, model->label, -42.);
}

static void instance_probe(void *h, void *i, void *m, double temp, uint32_t nt,
                           OsdiSimParas *p, OsdiInitInfo *out) {
    setup_instance(h, i, m, temp, nt, p, out);
    Model *model = m;
    if (simparam(p, model->label, -42.) != model->r ||
        simparam(p, "gdev", -1.) != model->setup_gmin)
        out->flags = EVAL_RET_FLAG_FATAL;
}

static uint32_t evaluate(Instance *i, Model *m, OsdiSimInfo *s) {
    i->op = simparam(&s->paras, m->label, -42.);
    // Conductance and source drive can change between setup and evaluation.
    if (strcmp(m->label, "gdev") && strcmp(m->label, "gmin") &&
        strcmp(m->label, "sourceScaleFactor") && i->op != m->r)
        return EVAL_RET_FLAG_FATAL;
    double v = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
    double g = simparam(&s->paras, "scale", 0.);
    if (!strcmp(m->label, "sourceScaleFactor")) g = i->op;
    branch(i->f, i->g, 0, 1, g * v, g);
    return 0;
}

#include "descriptor.h"

MOCK_EXPORT uint32_t OSDI_VERSION_MAJOR = 0, OSDI_VERSION_MINOR = OSDI_VERSION_MINOR_CURR;
MOCK_EXPORT uint32_t OSDI_DESCRIPTOR_SIZE = sizeof(OsdiDescriptor), OSDI_NUM_DESCRIPTORS = 1;
MOCK_EXPORT OsdiDescriptor OSDI_DESCRIPTORS[1];

MOCK_INIT(descriptor_init) {
    OSDI_DESCRIPTORS[0] = make_descriptor();
    OSDI_DESCRIPTORS[0].setup_model = model_probe;
    OSDI_DESCRIPTORS[0].setup_instance = instance_probe;
}
