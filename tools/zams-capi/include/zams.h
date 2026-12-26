#ifndef ZAMS_H_INCLUDED
#define ZAMS_H_INCLUDED

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define ZAMS_ABI_VERSION UINT32_C(1)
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
 * are invalid. Failed open/run calls clear the supplied output handle.
 * All strings are UTF-8 and NUL-terminated except the counted text input. */
int32_t zams_session_open(uint32_t threads, ZamsSession **out);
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

#ifdef __cplusplus
}
#endif
#endif
