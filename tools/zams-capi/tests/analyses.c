#include "zams.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static void layouts(void)
{
    assert(zams_abi_version() == 2 && zams_ground() == ZAMS_GROUND);
    assert(zams_abi_sizeof(ZAMS_SIZE_NOISE) == sizeof(ZamsNoise));
    assert(zams_abi_sizeof(ZAMS_SIZE_WATCH) == sizeof(ZamsWatch));
    assert(zams_abi_sizeof(ZAMS_SIZE_EDIT) == sizeof(ZamsEdit));
    assert(zams_abi_sizeof(ZAMS_SIZE_MFMC) == sizeof(ZamsMfmc));
    assert(zams_abi_sizeof(ZAMS_SIZE_MPP) == sizeof(ZamsMpp));
    assert(zams_abi_sizeof(ZAMS_SIZE_GRAPH) == sizeof(ZamsGraph));
    assert(zams_abi_sizeof(ZAMS_SIZE_DEVICE) == sizeof(ZamsDevice));
    assert(zams_abi_sizeof(ZAMS_SIZE_PORT) == sizeof(ZamsPort));
    assert(zams_abi_sizeof(0) == 0);
}

static void transient(void)
{
    const char deck[] =
        "load\n.param r=1000\nV1 in 0 1\nR1 in out 1k\nRload out 0 {r}\n"
        "C1 out 0 1p\n.tran 0.1n 10n\n.end";
    const char *names[] = {"Rload"};
    ZamsWatch watch = { .struct_size=sizeof watch, .probe="out",
                        .kind=ZAMS_NO_RAIL_COLLAPSE, .level=0.6 };
    ZamsNoise noise = {sizeof noise, 1e9, UINT64_MAX, 1.0, 0};
    ZamsSession *s = NULL;
    ZamsSnapshot id = 42;
    ZamsResult *result = NULL;
    const double *v = NULL;
    size_t i, n;
    char error[128];
    ZamsEdit edit = {"r", 1000};

    assert(!zams_result_json(NULL));
    assert(zams_session_snapshot(NULL, 0, NULL, 0, NULL, &id) == ZAMS_E_INVALID_ARG && !id);
    assert(zams_session_open(4, &s) == ZAMS_OK);
    assert(zams_session_source_text(s, deck, sizeof deck - 1) == ZAMS_OK);
    assert(zams_session_run_watch(s, &watch, NULL, &result) == ZAMS_OK);
    assert(strstr(zams_result_json(result), "\"aborted\":true"));
    assert(strstr(zams_result_json(result), "\"abort_time\":0.0"));
    assert(strstr(zams_result_json(result), "\"violated_clause\":0"));
    assert(zams_result_free(result) == ZAMS_OK);
    assert(zams_result_free(result) == ZAMS_E_INVALID_ARG && !zams_result_json(result));
    assert(zams_result_free((ZamsResult *)s) == ZAMS_E_INVALID_ARG);
    watch.struct_size--;
    assert(zams_session_run_watch(s, &watch, NULL, &result) == ZAMS_E_INVALID_ARG && !result);
    watch.struct_size++;
    watch.band = NAN;
    assert(zams_session_run_watch(s, &watch, NULL, &result) == ZAMS_E_INVALID_ARG);
    watch.band = 0;
    assert(zams_session_run_watch(s, NULL, NULL, &result) == ZAMS_E_INVALID_ARG);
    assert(zams_session_run_tran_noise(s, NULL, &result) == ZAMS_E_INVALID_ARG);
    noise.noise_flicker = 2;
    assert(zams_session_run_tran_noise(s, &noise, &result) == ZAMS_E_INVALID_ARG);
    noise.noise_flicker = 0;
    assert(zams_session_run_tran_noise(s, &noise, &result) == ZAMS_OK);
    assert(zams_result_vector_view(result, "v(out)", &v, &n) == ZAMS_OK && n > 10);
    assert(isfinite(v[n-1]) && v[n-1] != v[0]);
    assert(zams_result_free(result) == ZAMS_OK);
    assert(zams_session_snapshot(s, NAN, names, 1, NULL, &id) == ZAMS_E_INVALID_ARG && !id);
    assert(zams_session_snapshot(s, 1e-9, NULL, 1, NULL, &id) == ZAMS_E_INVALID_ARG);
    assert(zams_session_snapshot(s, 1e-9, names, 1, NULL, &id) == ZAMS_OK && id);
    assert(zams_session_close(s) == ZAMS_OK);
    assert(zams_session_close(s) == ZAMS_E_INVALID_ARG);

    for (i = 1; i <= 4; ++i) {
        edit.value = i * 1000.0;
        assert(zams_snapshot_fork(id, &edit, 1, NULL, &result, error, sizeof error) == ZAMS_OK);
        assert(!error[0] && strstr(zams_result_json(result), "\"waveform_hash\":\""));
        assert(zams_result_vector_view(result, "v(out)", &v, &n) == ZAMS_OK && n > 1);
        assert(fabs(v[n-1] - (double)i/(i+1)) < 1e-4);
        assert(zams_result_free(result) == ZAMS_OK);
    }
    assert(zams_snapshot_fork(id, NULL, 0, &watch, &result, error, sizeof error) == ZAMS_OK);
    assert(strstr(zams_result_json(result), "\"aborted\":true"));
    assert(zams_result_free(result) == ZAMS_OK);
    edit.value = INFINITY;
    assert(zams_snapshot_fork(id, &edit, 1, NULL, &result, error, sizeof error) == ZAMS_E_INVALID_ARG);
    assert(!result && strstr(error, "finite"));
    assert(zams_snapshot_fork(id, NULL, 1, NULL, &result, error, 1) == ZAMS_E_INVALID_ARG && !error[0]);
    assert(zams_snapshot_fork(id, NULL, 0, NULL, &result, NULL, 0) == ZAMS_E_INVALID_ARG);
    assert(zams_snapshot_free(id) == ZAMS_OK);
    assert(zams_snapshot_free(id) == ZAMS_E_INVALID_ARG);
    assert(zams_snapshot_fork(id, NULL, 0, NULL, &result, error, sizeof error) == ZAMS_E_INVALID_ARG);
    assert(!result && error[0]);
}

static int32_t measure(void *user, uint32_t tier, uint64_t id, const double *x,
                       size_t n, double *value, double *cost)
{
    (void)id;
    assert(n == 1 && tier < 2);
    *value = *(const double *)user + x[0] * (tier ? -1 : 1);
    *cost = tier ? 1 : 10;
    return 0;
}

static int32_t margin(void *user, const double *u, size_t nu, const double *p,
                      size_t np, double *g, double *du, double *dp)
{
    (void)user;
    assert(nu == 1 && np == 1);
    *g = p[0] - u[0];
    du[0] = -1;
    dp[0] = 1;
    return 0;
}

static void statistics(void)
{
    ZamsResult *a = NULL, *b = NULL;
    char error[128];
    double sigma = 1, p = 6, offset = 0;
    ZamsMfmc mc = {sizeof mc, 42, 8, 512, 0.9, &sigma, 1, 2, 1};
    ZamsMpp mpp = {sizeof mpp, &p, 1, 1, 6, 1e-5, 4};
    assert(zams_mfmc(&mc, measure, &offset, &a, error, sizeof error) == ZAMS_OK);
    assert(strstr(zams_result_json(a), "MultiFidelity"));
    assert(strstr(zams_result_json(a), "\"ci95\":["));
    mc.threads = 4;
    assert(zams_mfmc(&mc, measure, &offset, &b, error, sizeof error) == ZAMS_OK);
    assert(!strcmp(zams_result_json(a), zams_result_json(b)));
    assert(zams_result_free(a) == ZAMS_OK && zams_result_free(b) == ZAMS_OK);
    assert(zams_mfmc(&mc, NULL, NULL, &a, error, sizeof error) == ZAMS_E_INVALID_ARG && !a);
    mc.budget = INFINITY;
    assert(zams_mfmc(&mc, measure, &offset, &a, error, sizeof error) == ZAMS_E_INVALID_ARG);
    assert(zams_danskin_mpp(&mpp, margin, NULL, &a, error, sizeof error) == ZAMS_OK);
    assert(strstr(zams_result_json(a), "\"beta\":6.0"));
    assert(strstr(zams_result_json(a), "\"smoothness\":\"Smooth\""));
    assert(zams_result_free(a) == ZAMS_OK);
    mpp.design = NULL;
    assert(zams_danskin_mpp(&mpp, margin, NULL, &a, error, sizeof error) == ZAMS_E_INVALID_ARG && !a);
}

static void eco(void)
{
    size_t nodes[] = {1, 1};
    ZamsDevice d[] = {
        {0, ZAMS_GROUND, 0, ZAMS_PULSE_CURRENT, {0, 0.001, 1e-9, 1e-9, 1e-9, 2e-9, 8e-9}},
        {0, 0, ZAMS_GROUND, ZAMS_RESISTOR, {1000}},
        {1, 0, ZAMS_GROUND, ZAMS_RESISTOR, {1000}},
        {1, 0, ZAMS_GROUND, ZAMS_CAPACITOR, {1e-12}}
    };
    ZamsDevice changed[4];
    ZamsPort port = {0, 0, 1, 0, 0.001, 0};
    ZamsGraph before = {sizeof before, nodes, 2, d, 4, &port, 1};
    ZamsGraph after = before;
    ZamsResult *a = NULL, *b = NULL;
    char error[128];
    memcpy(changed, d, sizeof d);
    changed[2].values[0] = 1400;
    after.devices = changed;
    assert(zams_delta_eco(&before, &after, 1e-10, 64, 1, &a, error, sizeof error) == ZAMS_OK);
    assert(zams_delta_eco(&before, &after, 1e-10, 64, 4, &b, error, sizeof error) == ZAMS_OK);
    assert(!strcmp(zams_result_json(a), zams_result_json(b)));
    assert(strstr(zams_result_json(a), "\"cone_ratio\":0.5"));
    assert(strstr(zams_result_json(a), "\"cert_hash\":\""));
    assert(zams_result_free(a) == ZAMS_OK && zams_result_free(b) == ZAMS_OK);
    after.block_count = 0;
    assert(zams_delta_eco(&before, &after, 1e-10, 64, 1, &a, error, sizeof error) == ZAMS_E_INVALID_ARG && !a);
    after.block_count = 2;
    after.device_count = SIZE_MAX;
    assert(zams_delta_eco(&before, &after, 1e-10, 64, 1, &a, error, sizeof error) == ZAMS_E_INVALID_ARG);
    after.device_count = 4;
    nodes[0] = nodes[1] = 1500;
    assert(zams_delta_eco(&before, &after, 1e-10, 64, 1, &a, error, sizeof error) == ZAMS_E_INVALID_ARG);
    assert(strstr(error, "size limit"));
}

int main(void)
{
    layouts();
    transient();
    statistics();
    eco();
    puts("libzams C99 ABI 2 analyses passed");
    return 0;
}
