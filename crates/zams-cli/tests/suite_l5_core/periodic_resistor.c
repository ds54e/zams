// OSDI 0.4 fixtures without module flags. Reuse the ABI, parameter and
// terminal plumbing used by the solver tests.
#define CUSTOM_DESCRIPTORS
#define VERSION_04
#include "mock_resistor.c"

MOCK_EXPORT uint32_t OSDI_VERSION_MAJOR = 0, OSDI_VERSION_MINOR = 4;
MOCK_EXPORT uint32_t OSDI_DESCRIPTOR_SIZE = sizeof(OsdiDescriptor);
MOCK_EXPORT uint32_t OSDI_NUM_DESCRIPTORS = 7;
MOCK_EXPORT OsdiDescriptor OSDI_DESCRIPTORS[7];

static double voltage(Instance *i, OsdiSimInfo *s) {
    return s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
}

static uint32_t chop(void *h, void *inst, void *m, OsdiSimInfo *s) {
    uint32_t status = eval(h, inst, m, s);
    Instance *i = inst;
    double phase = s->abstime / 1e-6;
    if (phase - floor(phase) >= 0.5)
        branch(i->f, i->g, 0, 1, .002 * voltage(i, s), .002);
    return status;
}

static uint32_t smooth(void *h, void *inst, void *m, OsdiSimInfo *s) {
    uint32_t status = eval(h, inst, m, s);
    Instance *i = inst;
    if (s->abstime > 1e-7) {
        double g = .0005 * sin(6.283185307179586e6 * s->abstime);
        branch(i->f, i->g, 0, 1, g * voltage(i, s), g);
    }
    return status;
}

static uint32_t negative(void *h, void *inst, void *m, OsdiSimInfo *s) {
    uint32_t status = eval(h, inst, m, s);
    Instance *i = inst;
    double x = tanh(voltage(i, s) / .3);
    memset(i->f, 0, sizeof(i->f));
    memset(i->g, 0, sizeof(i->g));
    branch(i->f, i->g, 0, 1, -.002 * x, -.002 / .3 * (1. - x * x));
    return status;
}

static uint32_t pulse(void *h, void *inst, void *m, OsdiSimInfo *s) {
    uint32_t status = eval(h, inst, m, s);
    Instance *i = inst;
    double x = (s->abstime - 66.66e-6) / 3e-9;
    branch(i->f, i->g, 0, 1, -0.005 * exp(-x*x), 0.);
    return status;
}

static uint32_t window(void *h, void *inst, void *m, OsdiSimInfo *s) {
    uint32_t status = eval(h, inst, m, s);
    Instance *i = inst;
    double v = s->prev_solve[i->mapping[0]];
    double x = (v - 0.3333) / 2e-4;
    double peak = exp(-x*x);
    i->f[1] -= peak;
    i->g[N] += 2. * x * peak / 2e-4;
    return status;
}

static uint32_t tone(void *h, void *inst, void *m, OsdiSimInfo *s) {
    uint32_t status = eval(h, inst, m, s);
    Instance *i = inst;
    branch(i->f, i->g, 0, 1, .001 * sin(6.283185307179586e6 * s->abstime), 0.);
    return status;
}

static void thermal(void *inst, void *model, double hz, double *dst) {
    (void)inst; (void)hz;
    dst[0] = 4. * 1.380649e-23 * 300.15 / ((Model *)model)->r;
}

static void white(void *inst, void *model, double hz, double *dst) {
    (void)inst; (void)model; (void)hz;
    dst[0] = 1e-22;
}

MOCK_INIT(periodic_init) {
    OsdiDescriptor d = make_descriptor();
    d.num_noise_src = 0;
    d.name = "chop";
    d.eval = chop;
    OSDI_DESCRIPTORS[0] = d;
    d.name = "smooth";
    d.eval = smooth;
    OSDI_DESCRIPTORS[1] = d;
    d.name = "vres";
    d.eval = eval;
    d.num_noise_src = 1;
    d.load_noise = thermal;
    OSDI_DESCRIPTORS[2] = d;
    d.name = "gneg";
    d.eval = negative;
    d.load_noise = white;
    OSDI_DESCRIPTORS[3] = d;
    d.num_noise_src = 0;
    d.name = "pulse";
    d.eval = pulse;
    OSDI_DESCRIPTORS[4] = d;
    d.name = "window";
    d.eval = window;
    OSDI_DESCRIPTORS[5] = d;
    d.name = "tone";
    d.eval = tone;
    OSDI_DESCRIPTORS[6] = d;
}
