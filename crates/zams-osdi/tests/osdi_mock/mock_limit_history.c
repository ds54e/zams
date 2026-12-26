// Observe the actual limvds input, including a trial whose state is discarded.
#define LIMVDS_PROBE
#define CONTRACT  // Reserve the registered state index array.
#define CUSTOM_DESCRIPTORS
#include "mock_resistor.c"

static uint32_t history_eval(void *h, void *inst, void *model, OsdiSimInfo *s) {
    Instance *i = inst;
    i->state = i->indices[0];
    uint32_t time = i->indices[1], old = i->indices[2];
    // Keep the first limiter input across Newton iterations and the
    // unlimited endpoint sample. The resistor updates the voltage slot.
    if ((s->flags & ANALYSIS_TRAN) && (s->flags & ENABLE_LIM)
        && s->prev_state[time] != s->abstime) {
        s->next_state[time] = s->abstime;
        s->next_state[old] = s->prev_state[i->state];
    }
    uint32_t result = eval(h, inst, model, s);
    // At t=3 expose the captured value as the step bound. The cutback
    // reveals the rejected trial's input even after rollback.
    i->bound = s->abstime == 3. && s->next_state[time] == 3. ? s->next_state[old] : INFINITY;
    return result;
}

MOCK_EXPORT uint32_t OSDI_VERSION_MAJOR = 0, OSDI_VERSION_MINOR = OSDI_VERSION_MINOR_CURR;
MOCK_EXPORT uint32_t OSDI_DESCRIPTOR_SIZE = sizeof(OsdiDescriptor), OSDI_NUM_DESCRIPTORS = 1;
MOCK_EXPORT OsdiDescriptor OSDI_DESCRIPTORS[1];

MOCK_INIT(history_init) {
    OsdiDescriptor d = make_descriptor();
    d.num_states = 3;
    d.state_idx_off = OFF(indices);
    d.bound_step_offset = OFF(bound);
    d.eval = history_eval;
    OSDI_DESCRIPTORS[0] = d;
}
