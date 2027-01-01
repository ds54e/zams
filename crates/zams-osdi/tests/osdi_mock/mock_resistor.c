#if defined(CONTRACT_FD) || defined(CONTRACT_DELAY)
#define MODEL_NAME "resistor"
#define N 4
#ifdef CONTRACT_FD
#define T 4
static char *node_names[]={"d","g","s","b"};
#else
#define T 2
static char *node_names[]={"p","n","y","z"};
#endif
#elif defined(VBIC_TERMINAL_PROBE)
#define MODEL_NAME "vbic13_4t"
#define N 5
#define T 4
static char *node_names[]={"c","b","e","s","dt"};
#else
#define MODEL_NAME "resistor"
#define N 2
#define T 2
static char *node_names[]={"p","n"};
#endif
#if defined(MISSING_CHARGE_RETURN) || defined(CONSTANT_CHARGE) || defined(PUSHOUT) || defined(REQUIRED_R)
#define HAS_CHARGE 1
#else
#define HAS_CHARGE 0
#endif
#define COLLAPSES 0
#define PARAMS 3
#define INST_PARAMS 1
#define BOUND X
#ifdef LIMVDS_PROBE
#define STATES 1
#else
#define STATES 0
#endif
#include "device.h"

#ifdef LIMVDS_PROBE
MOCK_EXPORT OsdiLimFunction OSDI_LIM_TABLE[] = {{"limvds", 0, NULL}};
MOCK_EXPORT uint32_t OSDI_LIM_TABLE_LEN = 1;
typedef double (*LimVds)(bool, bool *, double, double);
#endif

static OsdiParamOpvar params[]={
#ifdef SIGMA_PROBE
    PARAM("sigma",PARA_KIND_INST,PARA_TY_REAL),
#else
    PARAM("label",PARA_KIND_INST,PARA_TY_STR),
#endif
#ifdef TNOM_NOISE
    PARAM("tnom",PARA_KIND_MODEL,PARA_TY_REAL),
#else
    {.name=(char *[]){"R","resistance"},.num_alias=1,.flags=PARA_TY_REAL},
#endif
    PARAM("scale",PARA_KIND_MODEL,PARA_TY_INT),
    PARAM("current",PARA_KIND_OPVAR,PARA_TY_REAL),
};
static void *access_param(void *inst,void *model,uint32_t id,uint32_t flags) {
    Instance *i=inst; Model *m=model;
    switch(id) {
#ifdef SIGMA_PROBE
    case 0: return flags & ACCESS_FLAG_INSTANCE ? &i->hidden : &m->setup_gmin;
#else
    case 0: return flags & ACCESS_FLAG_INSTANCE ? &i->label : &m->label;
#endif
    case 1: if (flags & ACCESS_FLAG_SET) m->r_given=true; return &m->r;
    case 2: return &m->scale;
    case 3: return &i->op;
    default: return NULL;
    }
}
static void configure(Model *m,OsdiInitInfo *out) {
#ifdef TNOM_NOISE
    // Use the real model input for TNOM. At 77 C the test resistor has
    // R = 1 kohm at nominal and a temperature coefficient of 1%/K.
    double nominal = m->r_given ? m->r : 77.;
    m->r = 1000. * (1. + 0.01 * (77. - nominal));
#else
    if (!m->r_given) m->r=1000.0;
#endif
    if (m->r<=0) {
        out->num_errors=1;
        out->errors=calloc(1,sizeof(*out->errors));
        out->errors[0]=(OsdiInitError){INIT_ERR_OUT_OF_BOUNDS,{.parameter_id=1}};
    }
    if (!m->scale) m->scale=1;
    if (!m->label) m->label="default";
}
static void initialize(Instance *i,Model *m) {if (!i->label) i->label=m->label;}
static uint32_t evaluate(Instance *i,Model *m,OsdiSimInfo *s) {
    double g=m->scale/m->r;
#ifdef INSTANCE_LABEL_PROBE
    if (!strcmp(i->label, "Y")) g *= 10.;
#endif
#ifdef SIGMA_PROBE
    g *= 1. + i->rd;
#endif
#ifdef DC_PREDICTION_PROBE
    // The damped 0, 1 V secant visits 1.99 V. Either fail immediately or
    // poison private state and force a singular tangent before the retry.
    if (i->hidden != 0.) return EVAL_RET_FLAG_FATAL;
    if (fabs(s->prev_solve[i->mapping[0]] - 1.99) < 1e-8) {
        if (m->r != 1.) return EVAL_RET_FLAG_FATAL;
        i->hidden = 1.;
        g = 0.;
    }
#endif
    double voltage = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
    bool limited = false;
#ifdef LIMVDS_PROBE
    double raw = voltage;
    if (s->flags & ENABLE_LIM)
        voltage = ((LimVds)OSDI_LIM_TABLE[0].func_ptr)(
            !!(s->flags & INIT_LIM), &limited, raw, s->prev_state[i->state]);
    // Unlimited noise probes also overwrite the declared state.
    s->next_state[i->state] = voltage;
    i->lr[0] = g * (voltage - raw);
    i->lr[1] = -i->lr[0];
#endif
    i->op = g * voltage;
#ifdef WRONG_RESIDUAL
    if (!(s->flags & CALC_RESIST_JACOBIAN)) i->op *= 2;
#endif
#ifdef TIME_DEPENDENT
    if (s->flags & ANALYSIS_TRAN) i->op+=s->abstime;
#endif
#ifdef TRANSIENT_HISTORY
    if ((s->flags & ANALYSIS_TRAN) && s->abstime>0) {
        i->op+=i->hidden;
        i->hidden+=1e-5;
    }
#endif
#ifdef LIMITED_TRANSIENT_HISTORY
    if ((s->flags & ANALYSIS_TRAN) && (s->flags & ENABLE_LIM)) {
        i->op+=i->hidden;
        i->hidden+=1e-5;
    }
#endif
#ifdef HIGH_BIAS_HISTORY
    if ((s->flags & ANALYSIS_TRAN) && s->prev_solve[i->mapping[0]] > 0.5) {
        i->op+=i->hidden;
        i->hidden+=1e-5;
    }
#endif
#ifdef TIME_STEP_HISTORY
    if (s->flags & ANALYSIS_TRAN) {
        if (i->hidden>0 && s->abstime>i->hidden) i->op+=1e-5;
        i->hidden=s->abstime;
    }
#endif
#ifdef MISSING_CHARGE_RETURN
    i->q[0]=1e-14*s->prev_solve[i->mapping[0]];
    i->c[0]=1e-14;
#endif
#ifdef TIME_ONLY_CHARGE
    double t=fmax(s->abstime-2.0,0.0);
    i->q[0]=1e-6*t*t*t;
    i->q[1]=-i->q[0];
#endif
#ifdef PUSHOUT
    // A reverse-biased junction stores a large offset. Its analytic
    // derivative survives even when adjacent charge values round together.
    double tail = 2.25e-14 * exp(voltage / 0.026);
    double root = sqrt(1. + tail);
    branch(i->q,i->c,0,1,1e-18 * root,1e-18 * tail / (0.052 * root));
#endif
#ifdef CONSTANT_CHARGE
    i->q[0]=1e-14;
#endif
#ifdef VERSION_04
    if ((s->flags & (CALC_NOISE | ANALYSIS_NOISE)) == (CALC_NOISE | ANALYSIS_NOISE)) {
#ifdef TNOM_NOISE
        i->bound = 4. * 1.380649e-23 * 350.15 * g;
#else
        double v = s->prev_solve[i->mapping[0]] - s->prev_solve[i->mapping[1]];
        i->bound = 1.e-18 * (1.0 + v*v);
#endif
    } else {
        i->bound = NAN;
    }
#endif
    branch(i->f,i->g,0,1,i->op,g);
#ifdef REQUIRED_R
    // Both DC and transient qualification must handle an unset divisor.
    branch(i->q,i->c,0,1,1e-12*i->op,1e-12*g);
#endif
#ifdef COLORED_FLOW
    // Negative fixtures replace the physical flow dependence in row 0.
#ifdef WRONG_FLOW_FD
    // A genuine nonzero residual derivative must still be checked against g.
    i->f[0] += g * 0.5 * s->prev_solve[i->mapping[1]];
#elif defined(FLAT_FLOW_FD)
    i->f[0] = g*s->prev_solve[i->mapping[0]];
#endif
#endif
#ifdef WRONG_G
    i->g[1] += 0.125;
#endif
#ifdef CARD_WRONG_G
    if (m->scale == 2) i->g[1] += 0.125;
#endif
#ifdef REPORT_EVAL_FLAGS
    i->op=s->flags;
#endif
    return limited ? EVAL_RET_FLAG_LIM : 0;
}
#ifdef VERSION_04
// The second source is colored. Even a source named igig is an ordinary
// branch current for this model.
static void load_noise(void *inst, void *model, double freq, double *dst) {
    (void)model; (void)freq;
    Instance *i = inst;
    // Retain the analytic branch PSD of 1e-18 * (1 + V^2) in total.
    dst[0] = 0.5 * i->bound;
    dst[1] = 1.e-15 / freq;
#ifdef ZERO_COLORED_PSD
    dst[1] = 0.;
#elif defined(SIGNED_FLICKER_POWER)
    dst[1] = SIGNED_FLICKER_POWER / freq;
#endif
#ifdef BAND_COLORED_PSD
    if (freq != ((Model *)model)->r) dst[1] = 0.;
#endif
#ifdef BAD_COLORED_PSD
    if (freq > 100.) dst[1] = -1.e-20;
#endif
#ifdef NEGATIVE_WHITE_PSD
    if (freq > 100.) dst[0] = -1.e-20;
#endif
#ifdef RUNTIME_BAD_EDGE
    if(freq == 5e8) dst[1] = -1.e-20;
#endif
#ifdef NONPASSIVE_TABLE
    dst[1] = 1.e-20 * freq;
#endif
#ifdef BAD_WHITE_PSD
    dst[0] = NAN;
#endif
    dst[2] = 0.25 * i->bound;
    dst[3] = 0.125 * i->bound;
    dst[4] = 0.125 * i->bound;
}
// Signed models use the same sign in both callbacks. FLICKER_POWER
// alone overrides only the law, leaving the measured 1 Hz PSD intact.
#ifdef SIGNED_FLICKER_POWER
#define FLICKER_POWER SIGNED_FLICKER_POWER
#endif
#if defined(ZERO_COLORED_PSD) || defined(FLICKER_POWER) || defined(FLICKER_EXPONENT)
#define MOCK_NOISE_PARAMS
static void load_noise_params(void *inst, void *model, double *power, double *exponent) {
    load_noise(inst, model, 1., power);
    for (size_t k=0; k<5; k++) exponent[k] = k==1 ? 1. : 0.;
#ifdef FLICKER_POWER
    power[1] = FLICKER_POWER;
#endif
#ifdef FLICKER_EXPONENT
    exponent[1] = FLICKER_EXPONENT;
#endif
}
#endif
static void set_noise(OsdiDescriptor *d) {
    static OsdiNoiseSource src[] = {
        {"idid", {0,1}}, {"igs", {0,1}}, {"flicker", {0,1}},
        {"igig", {1,0}}, {"unlisted", {0,1}}
    };
    static uint32_t types[] = {
        NOISE_TYPE_WHITE, NOISE_TYPE_FLICKER, NOISE_TYPE_WHITE,
        NOISE_TYPE_WHITE, NOISE_TYPE_WHITE
    };
#ifdef TNOM_NOISE
    // Exercise the private white-noise probes, not the flicker model path.
    types[1] = NOISE_TYPE_WHITE;
#elif defined(PASSIVE_TABLE) || defined(NONPASSIVE_TABLE)
    types[1] = NOISE_TYPE_TABLE;
#endif
#ifdef COLORED_FLOW
    nodes[1].is_flow = true;
    for (size_t k=0; k<sizeof(src)/sizeof(src[0]); k++) {
        src[k].nodes = (OsdiNodePair){k==1 ? 1 : 0, X};
    }
#endif
    d->noise_sources = src;
    d->num_noise_src = sizeof(src)/sizeof(src[0]);
    d->noise_source_type = types;
    d->load_noise = load_noise;
#ifdef MOCK_NOISE_PARAMS
    d->load_noise_params = load_noise_params;
#endif
}
#define MOCK_NOISE
#endif
#include "descriptor.h"
