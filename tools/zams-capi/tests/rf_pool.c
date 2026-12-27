#include "zams.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static const double *column(const ZamsResult *result, const char *name)
{
    const double *v = NULL;
    size_t n = 0;
    assert(zams_result_vector_view(result, name, &v, &n) == ZAMS_OK);
    assert(n == 3 && v);
    return v;
}

static void same_bits(const ZamsResult *a, const ZamsResult *b)
{
    size_t i;
    assert(zams_result_vector_count(a) == zams_result_vector_count(b));
    for (i = 0; i < zams_result_vector_count(a); ++i) {
        const char *name = zams_result_vector_name(a, i);
        assert(strcmp(name, zams_result_vector_name(b, i)) == 0);
        assert(memcmp(column(a, name), column(b, name), 3 * sizeof(double)) == 0);
    }
}

static void ports(ZamsSession *parent, unsigned n)
{
    char deck[256], name[32];
    unsigned i, j;
    const char *matrix;
    ZamsSession *a = NULL, *b = NULL;
    ZamsResult *before = NULL, *changed = NULL, *after = NULL;
    int len = snprintf(deck, sizeof deck,
        "matched pad\n.param r=120\nP1 a 0\nP2 b 0\nRa a 0 {r}\nRb b 0 {r}\nRs a b 37.5\n"
        "%s.sp lin 3 1k 3k 0\n.end", n == 4 ? "P3 c 0\nP4 d 0\nRc c 0 50\nRd d 0 50\n" : "");
    assert(len > 0 && (size_t)len < sizeof deck);
    assert(zams_session_source_text(parent, deck, (size_t)len) == ZAMS_OK);
    assert(zams_session_set_param(parent, "r", 150) == ZAMS_OK);
    assert(zams_session_clone(parent, 1, &a) == ZAMS_OK && a != parent);
    assert(zams_session_clone(parent, 4, &b) == ZAMS_OK && b != a);
    assert(zams_session_run_sp(b, &before) == ZAMS_OK);
    assert(zams_result_vector_count(before) == 1 + 6*n*n);
    assert(column(before, "frequency_hz")[1] == 2000);
    for (matrix = "syz"; *matrix; ++matrix) {
        for (i = 1; i <= n; ++i) {
            for (j = 1; j <= n; ++j) {
                snprintf(name, sizeof name, "%c_%u_%u_re", *matrix, i, j);
                assert(isfinite(column(before, name)[0]));
                snprintf(name, sizeof name, "%c_%u_%u_im", *matrix, i, j);
                assert(column(before, name)[2] == 0.);
            }
        }
    }
    assert(fabs(column(before, "s_2_1_re")[0] - 0.5) < 1e-14);
    assert(fabs(column(before, "y_2_1_re")[0] + 1./37.5) < 1e-14);
    assert(fabs(column(before, "z_2_1_re")[0] - 200./3.) < 1e-12);
    assert(zams_session_set_param(a, "r", 200) == ZAMS_OK);
    assert(zams_session_run_sp(a, &changed) == ZAMS_OK);
    assert(column(changed, "s_2_1_re")[0] > 0.54);
    assert(zams_session_close(a) == ZAMS_OK);
    assert(zams_session_run_sp(b, &after) == ZAMS_OK);
    assert(zams_session_close(b) == ZAMS_OK);
    same_bits(before, after);
    assert(zams_result_free(after) == ZAMS_OK);
    assert(zams_session_run_sp(parent, &after) == ZAMS_OK);
    same_bits(before, after);
    assert(zams_result_free(before) == ZAMS_OK);
    assert(zams_result_free(changed) == ZAMS_OK);
    assert(zams_result_free(after) == ZAMS_OK);
}

static void noise(ZamsSession *parent)
{
    const char deck[] = "noise\nV1 in 0 ac 1\nR1 in out 1k\nR2 out 0 1k\n"
                        ".noise V(out) V1 lin 3 1k 3k\n.end";
    ZamsSession *child = NULL;
    ZamsResult *first = NULL, *second = NULL;
    const double *output, *input, *total;
    assert(zams_session_source_text(parent, deck, sizeof deck - 1) == ZAMS_OK);
    assert(zams_session_set_temp(parent, 26.85) == ZAMS_OK);
    assert(zams_session_clone(parent, 2, &child) == ZAMS_OK);
    assert(zams_session_run_noise(parent, &first) == ZAMS_OK);
    assert(zams_session_close(parent) == ZAMS_OK);
    assert(zams_session_run_noise(child, &second) == ZAMS_OK);
    same_bits(first, second);
    assert(zams_result_free(first) == ZAMS_OK);
    assert(zams_session_close(child) == ZAMS_OK);
    assert(zams_result_vector_count(second) == 5);
    output = column(second, "output_psd");
    input = column(second, "input_psd");
    total = column(second, "onoise_total");
    /* Two 1k resistors in parallel at 300 K, signal voltage gain 1/2. */
    assert(fabs(output[0] / (4 * 1.380649e-23 * 300 * 500) - 1) < 1e-12);
    assert(fabs(input[0] / output[0] - 4) < 1e-12);
    assert(total[0] == 0 && fabs(total[2]*total[2] / output[0] - 2000) < 1e-10);
    assert(fabs(column(second, "inoise_total")[2] / total[2] - 2) < 1e-12);
    assert(zams_result_free(second) == ZAMS_OK);
}

int main(void)
{
    const char sp[] = "bad\n.lib missing.lib tt\nP1 a 0\n.sp lin 2 1k 2k\n.end";
    const char ns[] = "bad\n.lib missing.lib tt\nV1 a 0 ac 1\n.noise v(a) V1 lin 2 1k 2k\n.end";
    ZamsSession *s = NULL, *out = NULL;
    ZamsResult *result = NULL;
    assert(zams_session_open(1, &s) == ZAMS_OK);
    out = s;
    assert(zams_session_clone(NULL, 1, &out) == ZAMS_E_INVALID_ARG && !out);
    assert(zams_session_clone(s, 1, &out) == ZAMS_E_INVALID_ARG && !out);
    assert(zams_session_run_sp(NULL, &result) == ZAMS_E_INVALID_ARG && !result);
    assert(zams_session_run_noise(s, NULL) == ZAMS_E_INVALID_ARG);
    assert(zams_session_source_text(s, sp, sizeof sp - 1) == ZAMS_E_UNSUPPORTED);
    assert(zams_session_source_text(s, ns, sizeof ns - 1) == ZAMS_E_UNSUPPORTED);
    ports(s, 2);
    ports(s, 4);
    assert(zams_session_clone(s, 1, NULL) == ZAMS_E_INVALID_ARG);
    assert(zams_session_clone(s, 0, &out) == ZAMS_E_INVALID_ARG && !out);
    assert(zams_session_clone(s, 21, &out) == ZAMS_E_INVALID_ARG && !out);
    assert(zams_session_clone(s, SIZE_MAX, &out) == ZAMS_E_INVALID_ARG && !out);
    assert(zams_session_run_noise(s, &result) == ZAMS_E_NOT_FOUND && !result);
    noise(s);
    assert(zams_session_clone(s, 1, &out) == ZAMS_E_INVALID_ARG && !out);
    puts("libzams C99 clone, SP and noise passed");
    return 0;
}
