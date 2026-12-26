#include "zams.h"

#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

int main(void)
{
    static const char deck[] =
        "divider\n"
        ".param r=1k\n"
        "V1 in 0 DC 2 AC 1\n"
        "R1 in out {r}\n"
        "R2 out 0 1k\n"
        ".save v(out)\n"
        ".op\n.dc V1 0 2 1\n.tran 1n 2n\n.ac lin 2 10 20\n.end\n";
    static const char control[] = "* control\n.CoNtRoL\nrun\n.endc\n";
    ZamsSession *s = NULL;
    ZamsResult *op = NULL, *run = NULL;
    const double *out = NULL, *other = NULL;
    const char *name;
    size_t len = 0;

    assert(zams_abi_version() == ZAMS_ABI_VERSION);
    assert(zams_session_open(0, &s) == ZAMS_E_INVALID_ARG && !s);
    assert(zams_session_open(1, NULL) == ZAMS_E_INVALID_ARG);
    assert(zams_session_open(4, &s) == ZAMS_OK && s);
    assert(zams_session_source_text(s, deck, sizeof deck - 1) == ZAMS_OK);
    assert(zams_session_run_op(s, &op) == ZAMS_OK);
    assert(zams_result_vector_count(op) == 1);
    name = zams_result_vector_name(op, 0);
    assert(name && strcmp(name, "v(out)") == 0);
    assert(zams_result_vector_name(op, 1) == NULL);
    assert(zams_result_vector_view(op, name, &out, &len) == ZAMS_OK);
    assert(len == 1 && fabs(out[0] - 1.0) < 1e-12);
    assert(zams_result_vector_view(op, name, &other, &len) == ZAMS_OK);
    assert(other == out);
    assert(zams_result_vector_view(op, "absent", &other, &len) == ZAMS_E_NOT_FOUND);
    assert(!other && len == 0);
    assert(zams_session_source_text(s, control, sizeof control - 1) == ZAMS_E_UNSUPPORTED);
    assert(strstr(zams_last_error(s), ".control"));
    assert(zams_session_set_temp(s, 75.0) == ZAMS_OK);
    assert(zams_last_error(s)[0] == '\0');
    assert(zams_session_set_param(s, "R", 3000.0) == ZAMS_OK);
    assert(zams_session_run_dc(s, &run) == ZAMS_OK);
    assert(zams_result_vector_view(run, "v(out)", &other, &len) == ZAMS_OK);
    assert(len == 3 && fabs(other[2] - 0.5) < 1e-12);
    assert(zams_result_free(run) == ZAMS_OK);
    assert(zams_session_run_tran(s, &run) == ZAMS_OK);
    assert(zams_result_vector_view(run, "time_s", &other, &len) == ZAMS_OK && len > 1);
    assert(zams_result_free(run) == ZAMS_OK);
    assert(zams_session_run_ac(s, &run) == ZAMS_OK);
    assert(zams_result_vector_view(run, "real(v(out))", &other, &len) == ZAMS_OK);
    assert(len == 2 && fabs(other[1] - 0.25) < 1e-12);
    assert(zams_result_free(run) == ZAMS_OK);
    assert(zams_session_source_text(s, deck, sizeof deck - 1) == ZAMS_OK);
    assert(zams_session_close(s) == ZAMS_OK);
    assert(strcmp(name, "v(out)") == 0 && fabs(out[0] - 1.0) < 1e-12);
    assert(zams_result_free(op) == ZAMS_OK);
    puts("libzams C99 smoke passed");
    return 0;
}
