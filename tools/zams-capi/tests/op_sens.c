#include "zams.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static const char divider[] =
    "OP sensitivity\n.param top=1k bottom=2k\nV1 in 0 2\n"
    "R1 in out {top}\nR2 out 0 {bottom}\n.op\n.end";
static const char invalid_utf8[] = "\xff";

static void reject(ZamsSession *s, const char *probe, const char *const *names,
                   size_t count, int32_t code)
{
    /* A failed call must overwrite the occupied slot without freeing its value. */
    ZamsResult *out = (ZamsResult *)(void *)s;
    assert(zams_session_op_sens(s, probe, names, count, &out) == code);
    assert(out == NULL);
    if (s) {
        assert(zams_last_error(s)[0] != '\0');
    }
}

static const double *view(ZamsResult *result, const char *name, size_t count)
{
    const double *values = NULL;
    size_t n = 0;
    assert(zams_result_vector_view(result, name, &values, &n) == ZAMS_OK);
    assert(values && n == count);
    return values;
}

int main(void)
{
    const char *names[] = {"bottom", "TOP", "r1", "v1.dc"};
    const char *bad[] = {"top", NULL};
    ZamsSession *s = NULL, *child = NULL;
    ZamsResult *a = NULL, *b = NULL;
    const double *upper, *lower;
    size_t i;

    reject(NULL, "out", names, 4, ZAMS_E_INVALID_ARG);
    assert(zams_session_open(1, &s) == ZAMS_OK);
    reject(s, "out", names, 4, ZAMS_E_INVALID_ARG);
    assert(zams_session_source_text(s, divider, sizeof divider - 1) == ZAMS_OK);
    assert(zams_session_patch_param(s, "top", 2000) == ZAMS_OK);
    assert(zams_session_op_sens(s, "V(OUT)", names, 4, &a) == ZAMS_OK);
    assert(zams_result_vector_count(a) == 4);
    for (i = 0; i < 4; ++i) {
        assert(strcmp(zams_result_vector_name(a, i), names[i]) == 0);
    }
    upper = view(a, "TOP", 3);
    lower = view(a, "bottom", 3);
    assert(upper[0] == 2000 && lower[0] == 2000);
    assert(fabs(upper[1] + 0.00025) < 1e-15 && fabs(lower[1] - 0.00025) < 1e-15);
    assert(fabs(upper[2] + 0.5) < 1e-12 && fabs(lower[2] - 0.5) < 1e-12);
    assert(memcmp(upper, view(a, "r1", 3), 3 * sizeof(double)) == 0);

    assert(zams_session_op_sens(s, "out", names, 4, NULL) == ZAMS_E_INVALID_ARG);
    reject(s, NULL, names, 4, ZAMS_E_INVALID_ARG);
    reject(s, "", names, 4, ZAMS_E_INVALID_ARG);
    reject(s, invalid_utf8, names, 4, ZAMS_E_INVALID_ARG);
    reject(s, "v()", names, 4, ZAMS_E_INVALID_ARG);
    reject(s, "missing", names, 4, ZAMS_E_NOT_FOUND);
    reject(s, "out", names, SIZE_MAX, ZAMS_E_INVALID_ARG);
    reject(s, "out", names, 1025, ZAMS_E_INVALID_ARG);
    reject(s, "out", names, 0, ZAMS_E_INVALID_ARG);
    reject(s, "out", NULL, 1, ZAMS_E_INVALID_ARG);
    reject(s, "out", bad, 2, ZAMS_E_INVALID_ARG);
    bad[1] = invalid_utf8;
    reject(s, "out", bad, 2, ZAMS_E_INVALID_ARG);
    bad[1] = "";
    reject(s, "out", bad, 2, ZAMS_E_INVALID_ARG);
    bad[1] = "TOP";
    reject(s, "out", bad, 2, ZAMS_E_INVALID_ARG);
    bad[1] = "absent";
    reject(s, "out", bad, 2, ZAMS_E_NOT_FOUND);
    assert(strstr(zams_last_error(s), "absent"));
    assert(zams_session_op_sens(s, "out", NULL, 0, &b) == ZAMS_OK);
    assert(zams_last_error(s)[0] == '\0');
    assert(zams_result_vector_count(b) == 3);
    assert(memcmp(upper, view(b, "r1", 3), 3 * sizeof(double)) == 0);
    assert(zams_result_free(b) == ZAMS_OK);

    assert(zams_session_clone(s, 4, &child) == ZAMS_OK);
    assert(zams_session_close(s) == ZAMS_OK);
    reject(NULL, "out", NULL, 0, ZAMS_E_INVALID_ARG);
    assert(zams_session_op_sens(s, "out", NULL, 0, &b) == ZAMS_E_INVALID_ARG && !b);
    assert(zams_session_op_sens(child, "out", names, 4, &b) == ZAMS_OK);
    assert(zams_session_close(child) == ZAMS_OK);
    for (i = 0; i < 4; ++i) {
        assert(memcmp(view(a, names[i], 3), view(b, names[i], 3), 3 * sizeof(double)) == 0);
    }
    assert(zams_result_free(a) == ZAMS_OK);
    assert(zams_result_free(a) == ZAMS_E_INVALID_ARG);
    assert(zams_result_vector_count(a) == 0);
    assert(zams_result_free(b) == ZAMS_OK);
    puts("libzams C99 OP adjoint, validation and ownership passed");
    return 0;
}
