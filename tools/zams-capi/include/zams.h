#ifndef ZAMS_H_INCLUDED
#define ZAMS_H_INCLUDED

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define ZAMS_ABI_VERSION UINT32_C(2)
#define ZAMS_OK             INT32_C(0)
#define ZAMS_E_INVALID_ARG  INT32_C(1)
#define ZAMS_E_UNSUPPORTED  INT32_C(2)
#define ZAMS_E_PARSE        INT32_C(3)
#define ZAMS_E_SOLVE        INT32_C(4)
#define ZAMS_E_PANIC        INT32_C(5)
#define ZAMS_E_NOT_FOUND    INT32_C(6)

typedef struct ZamsSession ZamsSession;
typedef struct ZamsResult ZamsResult;

uint32_t zams_abi_version(void);

/* Calls on a single session must be serialized, including error access
 * and close. Independent sessions may run concurrently. Use 1..20 workers.
 * Pass live handles and disjoint, aligned output storage. Null arguments
 * are invalid. Failed open/clone/run calls clear the supplied output handle.
 * All strings are UTF-8 and NUL-terminated except the counted text input. */
int32_t zams_session_open(uint32_t threads, ZamsSession **out);
/* Share the loaded immutable deck, copy all current edits and choose a new
 * 1..20 worker budget. Clone updates the source's last error. Close each
 * session independently, in any order. */
int32_t zams_session_clone(const ZamsSession *src, size_t threads, ZamsSession **out);
int32_t zams_session_close(ZamsSession *session);

/* Borrowed until the next mutating session call or close. Empty on success,
 * NULL for a null session. Result-only calls do not change this message. */
const char *zams_last_error(const ZamsSession *session);

/* Source replaces the deck and clears edits on success. len counts bytes,
 * excluding any terminator. Text is self-contained. Files can use eager
 * relative SPICE includes. Control blocks are unsupported. */
int32_t zams_session_source_text(ZamsSession *session, const char *spice_text, size_t len);
int32_t zams_session_source_file(ZamsSession *session, const char *path);
int32_t zams_session_set_param(ZamsSession *session, const char *name, double value);
int32_t zams_session_set_temp(ZamsSession *session, double temp_c);

/* OP can be implicit. Other analyses need one matching card. The caller
 * owns each successful result independently of the session and other runs. */
int32_t zams_session_run_op(ZamsSession *session, ZamsResult **out);
int32_t zams_session_run_dc(ZamsSession *session, ZamsResult **out);
int32_t zams_session_run_tran(ZamsSession *session, ZamsResult **out);
int32_t zams_session_run_ac(ZamsSession *session, ZamsResult **out);
/* SP returns frequency_hz and complex s_1_1_re, s_1_1_im, ... pairs.
 * Y and Z matrices follow when defined on the whole frequency grid.
 * Noise returns frequency_hz, output_psd, input_psd, onoise_total and
 * inoise_total. Totals are cumulative RMS from each sweep's first point. */
int32_t zams_session_run_sp(ZamsSession *session, ZamsResult **out);
int32_t zams_session_run_noise(ZamsSession *session, ZamsResult **out);

/* Names follow the CLI numeric columns, including time_s, source_value,
 * frequency_hz and real(...)/imag(...). Indices start at zero. A null
 * result has count zero. Bad indices return NULL. Failed view lookups
 * clear both outputs. Names and data are immutable borrows until free.
 * Do not free a result while any caller is still accessing its data. */
size_t zams_result_vector_count(const ZamsResult *result);
const char *zams_result_vector_name(const ZamsResult *result, size_t idx);
int32_t zams_result_vector_view(const ZamsResult *result, const char *name,
                               const double **ptr_out, size_t *len_out);
int32_t zams_result_free(ZamsResult *result);

/* ABI 2. Use zero-initialized structs and set each struct_size to sizeof
 * the complete object. Arrays are counted, contiguous and read-only.
 * Supply NULL for an empty array. No input pointer survives the call. */
#define ZAMS_GROUND SIZE_MAX
#define ZAMS_SIZE_NOISE  1
#define ZAMS_SIZE_WATCH  2
#define ZAMS_SIZE_EDIT   3
#define ZAMS_SIZE_MFMC   4
#define ZAMS_SIZE_MPP    5
#define ZAMS_SIZE_GRAPH  6
#define ZAMS_SIZE_DEVICE 7
#define ZAMS_SIZE_PORT   8
size_t zams_ground(void);
size_t zams_abi_sizeof(uint32_t kind); /* 0 for an unknown kind */

/* Borrowed UTF-8 JSON until zams_result_free. NULL for ordinary ABI 1
 * plots or a null result. Reports contain only finite numbers or null. */
const char *zams_result_json(const ZamsResult *result);

typedef struct {
    size_t struct_size;
    double noise_fmax;     /* Hz, positive, at most 1e7 cells */
    uint64_t noise_seed;
    double noise_scale;    /* nonnegative current multiplier, normally 1 */
    uint32_t noise_flicker; /* 0 white only, 1 allow declared KF sources */
} ZamsNoise;

#define ZAMS_NO_RAIL_COLLAPSE 1
#define ZAMS_MUST_CROSS_BY    2
#define ZAMS_SETTLE_WITHIN_BY 3
typedef struct {
    size_t struct_size;
    const char *probe; /* node name, e.g. "out" */
    uint32_t kind, rising;
    double level, after_t, deadline, band, hold_duration;
} ZamsWatch;
/* Unused fields must be zero. All times are seconds from the start of
 * the observed trace (fork right limit for a branch). Use level for the
 * minimum with after_t, threshold with rising (0/1) and deadline, or
 * target with band, positive hold_duration and deadline, respectively.
 * An irreversible failure before the horizon ends the run immediately.
 * JSON abort_time is absolute, violated_clause is zero-based. */

typedef uint64_t ZamsSnapshot; /* opaque ID, zero is invalid */
typedef struct { const char *name; double value; } ZamsEdit;

/* Atomic absolute patches on a loaded deck. Names are case-insensitive
 * root parameters or "temp" in degrees Celsius. Supply at most 1024 unique
 * edits. A failed patch leaves every previous setting in force. */
int32_t zams_session_patch_param(ZamsSession *session, const char *name, double value);
int32_t zams_session_patch_params(ZamsSession *session, const ZamsEdit *edits, size_t count);

#define ZAMS_ANALYSIS_OP    1
#define ZAMS_ANALYSIS_DC    2
#define ZAMS_ANALYSIS_AC    3
#define ZAMS_ANALYSIS_TRAN  4
#define ZAMS_ANALYSIS_SP    5
#define ZAMS_ANALYSIS_NOISE 6
/* Use a ZAMS_ANALYSIS_* code. Pass NULL for noise except for typed TRAN.
 * With verify_cold=1, independently reparse the closed source and compare
 * every output bit before returning. A mismatch returns ZAMS_E_SOLVE and
 * clears *out. With verify_cold=0 this is the ordinary run. */
int32_t zams_session_eval(ZamsSession *session, uint32_t analysis, uint32_t verify_cold,
                          const ZamsNoise *noise, ZamsResult **out);

/* One DC adjoint at the current operating point. Pass a node, "v(node)"
 * or "v(node,ref)" and up to 1024 unique case-insensitive parameter names.
 * NULL, 0 selects every flattened solver parameter in declaration order.
 * An explicit list also accepts supported root .param bindings (see README).
 * Results use the requested spelling and order. Each named vector contains
 * [nominal parameter value, dV/dp, (p/V)*dV/dp]. At V=0 the normalized
 * entry is absent (length 2). Release with zams_result_free. */
int32_t zams_session_op_sens(ZamsSession *session, const char *probe,
                             const char *const *params, size_t count, ZamsResult **out);

/* Session ownership and error rules above apply here too. Supply a
 * self-contained .tran deck. Results include accepted time_s and all
 * named voltages plus a JSON report. Noise is optional except on the
 * explicit noise run. No transient noise cards on these paths. */
int32_t zams_session_run_tran_noise(ZamsSession *session, const ZamsNoise *noise,
                                    ZamsResult **out);
int32_t zams_session_run_watch(ZamsSession *session, const ZamsWatch *watch,
                               const ZamsNoise *noise, ZamsResult **out);

/* editable names simple R or DC I elements to represent as external
 * Norton loads from bias onwards. External R cannot supply thermal noise.
 * The snapshot owns one accepted prefix independent of the session. */
int32_t zams_session_snapshot(ZamsSession *session, double t_fork,
                              const char *const *editable, size_t count,
                              const ZamsNoise *noise, ZamsSnapshot *out);
int32_t zams_snapshot_free(ZamsSnapshot snapshot);

/* All remaining functions require a private, writable error buffer of
 * positive capacity including NUL. Success clears it. Failure clears *out
 * and copies a UTF-8 diagnostic, truncated if needed. Results are owned
 * independently. Concurrent forks pin the snapshot until return. Free
 * invalidates the ID for new calls. Each branch starts from the original
 * prefix. Edits are absolute root .param values affecting declared loads
 * only. watch may be NULL. Repeat for N independent branches. */
int32_t zams_snapshot_fork(ZamsSnapshot snapshot, const ZamsEdit *edits, size_t count,
                           const ZamsWatch *watch, ZamsResult **out,
                           char *error, size_t capacity);

/* Callbacks are synchronous, may run concurrently on up to threads
 * workers, and must never unwind, throw or longjmp through this ABI.
 * Do not retain arguments. Return 0 after writing all outputs, nonzero
 * to fail the analysis. user may be NULL. No failed draw is retried. */
typedef struct {
    size_t struct_size;
    uint64_t seed;
    size_t n_pilot;
    double budget, rho_min;
    const double *sigma;
    size_t dimension;
    uint32_t tiers, threads;
} ZamsMfmc;
/* Tier 0 is the oracle. x is a Gaussian perturbation scaled by sigma.
 * Return a finite value and a positive finite deterministic cost.
 * Both budget and budget/cost must be <= 1e6. Pilot draws are
 * excluded from estimation. rho is in input order. alpha and samples
 * correspond to retained tiers. speedup is null for zero variance. */
typedef int32_t (*ZamsMeasure)(void *user, uint32_t tier, uint64_t sample,
                               const double *x, size_t n, double *value, double *cost);
int32_t zams_mfmc(const ZamsMfmc *config, ZamsMeasure measure, void *user,
                  ZamsResult **out, char *error, size_t capacity);

typedef struct {
    size_t struct_size;
    const double *design;
    size_t design_len, dimension;
    double start_radius, delta_beta_tol; /* typically 6 and 1e-5 */
    uint32_t threads;
} ZamsMpp;
/* g > 0 is safe. Write g and both partial derivatives in input order. */
typedef int32_t (*ZamsMargin)(void *user, const double *u, size_t nu,
                              const double *p, size_t np, double *g,
                              double *grad_u, double *grad_p);
int32_t zams_danskin_mpp(const ZamsMpp *config, ZamsMargin margin, void *user,
                         ZamsResult **out, char *error, size_t capacity);

#define ZAMS_RESISTOR      1
#define ZAMS_CAPACITOR     2
#define ZAMS_DIODE         3
#define ZAMS_CURRENT       4
#define ZAMS_VOLTAGE       5
#define ZAMS_PULSE_CURRENT 6
#define ZAMS_PULSE_VOLTAGE 7
typedef struct {
    size_t block, p, n;
    uint32_t kind;
    double values[7]; /* R, C, (Is, Vt), DC or (lo, hi, delay, rise, fall,
                         width, period) in SI units. Zero unused entries. */
} ZamsDevice;
typedef struct {
    size_t from_block, from_node, to_block, to_node;
    double value;
    uint32_t reciprocal; /* 0 directed gm (S), 1 bidirectional R (ohms) */
} ZamsPort;
typedef struct {
    size_t struct_size;
    const size_t *nodes; /* node count per block, excluding shared ground */
    size_t block_count;
    const ZamsDevice *devices;
    size_t device_count;
    const ZamsPort *ports;
    size_t port_count;
} ZamsGraph;
/* Zero-based block and local node indices. ZAMS_GROUND is valid only on
 * devices. Limit per graph is 2048 joined rows and 16384 total blocks +
 * nodes + devices + ports, with total * (steps+1) <= 2000000.
 * peak_err_v includes a joined cold verification solve of the edited graph.
 * cert_hash is FNV-1a over the root and waveform hashes, KCL, KVL and
 * port error, in that order, as 64-bit little-endian words. */
int32_t zams_delta_eco(const ZamsGraph *original, const ZamsGraph *edited,
                       double step_s, size_t steps, uint32_t threads,
                       ZamsResult **out, char *error, size_t capacity);

#ifdef __cplusplus
}
#endif
#endif
