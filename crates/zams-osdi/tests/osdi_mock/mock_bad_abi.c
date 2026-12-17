#include <stdint.h>
#include "exports.h"
#ifdef UNRESOLVED_SYMBOL
extern void missing_runtime_symbol(void);
void call_missing_symbol(void) { missing_runtime_symbol(); }
#endif
#if defined(NONCONSERVING)
#include "mock_diode.c"
#elif defined(BAD_VERSION)
// Deliberately omit even the count to enforce version-first lookup.
MOCK_EXPORT uint32_t OSDI_VERSION_MAJOR=99, OSDI_VERSION_MINOR=0;
#elif defined(MISSING_DESCRIPTOR)
MOCK_EXPORT uint32_t OSDI_VERSION_MAJOR=0, OSDI_VERSION_MINOR=3, OSDI_NUM_DESCRIPTORS=1;
#else
#include "mock_resistor.c"
#endif
