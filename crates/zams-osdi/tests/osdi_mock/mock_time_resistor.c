// OSDI 0.3 has no module flags. The conductance and current change long
// after the purity probes, with no charge rows or reactive Jacobian.
#define CUSTOM_DESCRIPTORS
#include "mock_resistor.c"

uint32_t OSDI_VERSION_MAJOR = 0, OSDI_VERSION_MINOR = 3;
uint32_t OSDI_NUM_DESCRIPTORS = 1;
OsdiDescriptor OSDI_DESCRIPTORS[1];

static uint32_t delayed(void *h, void *inst, void *model, OsdiSimInfo *s) {
    uint32_t status = eval(h, inst, model, s);
    if (status) return status;
    Instance *i = inst;
    Model *m = model;
    if (s->abstime > 1.)
        branch(i->f, i->g, 0, 1, i->op, m->scale / m->r);
    if (s->abstime > 2.)
        branch(i->f, i->g, 0, 1, 0x1p-20, 0.);
    return status;
}

__attribute__((constructor)) static void descriptor_init(void) {
    OsdiDescriptor d = make_descriptor();
    for (size_t k = 0; k < N; ++k) d.nodes[k].react_residual_off = X;
    d.eval = delayed;
    OSDI_DESCRIPTORS[0] = d;
}
