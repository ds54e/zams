// Three capacitor pins and an unused grounded pin.
#define CONTRACT_FD
#define CUSTOM_DESCRIPTORS
#include "mock_resistor.c"

static uint32_t storage(void *h, void *inst, void *model, OsdiSimInfo *s) {
    Instance *i = inst;
    Model *m = model;
    eval(h, inst, model, s);
    double a = s->prev_solve[i->mapping[0]];
    double b = s->prev_solve[i->mapping[1]];
    double v = s->prev_solve[i->mapping[2]];
    i->q[0] = 1.5e-12*a;
    i->q[1] = 1.5e-12*b;
    i->c[0] = i->c[N+1] = 1.5e-12;
    branch(i->q, i->c, 0, 1, 0.5e-12*(a-b), 0.5e-12);
#ifdef SMOOTH_STEP
    double t = tanh((v - 0.05) / 0.005);
    i->q[2] = 1e-9*(v + 0.005*t);
    i->c[2*N+2] = (2 - m->scale)*1e-9*(2 - t*t);
#else
    i->q[2] = 1e-12*(v + v*v*v);
    i->c[2*N+2] = (2 - m->scale)*1e-12*(1 + 3*v*v);
#endif
#ifdef GUARDED_COLUMN
    // At 50 mV the h sample is NaN, h/8 has slope 1 instead of 0,
    // and the lower h/64 sample stops. Other biases are valid.
    double x = v - 0.05, step = 1.05e-6;
    if (fabs(x - step) < 1e-12) i->f[2] = NAN;
    if (fabs(fabs(x) - step/8) < 1e-12) i->f[2] = x;
    if (fabs(x + step/64) < 1e-12) return EVAL_RET_FLAG_STOP;
#endif
#ifdef GUARDED_DIAGONAL
    if (v == 0.05) i->c[2*N+2] = 0.;
    if (fabs(v - 0.05 - 1.05e-6/2) < 1e-12) return EVAL_RET_FLAG_STOP;
#endif
    return 0;
}

MOCK_EXPORT uint32_t OSDI_VERSION_MAJOR=0, OSDI_VERSION_MINOR=OSDI_VERSION_MINOR_CURR;
MOCK_EXPORT uint32_t OSDI_DESCRIPTOR_SIZE=sizeof(OsdiDescriptor), OSDI_NUM_DESCRIPTORS=1;
MOCK_EXPORT OsdiDescriptor OSDI_DESCRIPTORS[1];
MOCK_INIT(descriptor_init) {
    OsdiDescriptor d = make_descriptor();
    d.name = "storage";
    d.eval = storage;
    int entries[] = {0, 1, N, N+1, 2*N+2};
    for (size_t j=0; j<sizeof(entries)/sizeof(*entries); ++j) {
        int k = entries[j];
        jac[k].react_ptr_off = OFF(jq)+sizeof(double*)*k;
        jac[k].flags |= JACOBIAN_ENTRY_REACT;
    }
    OSDI_DESCRIPTORS[0] = d;
}
