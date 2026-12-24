#include "fstapi.h"
#include <stdio.h>
static void event(void *data, uint64_t time, fstHandle handle, const unsigned char *bits) {
    (void)data;
    printf("%llu %u %s\n", (unsigned long long)time, (unsigned)handle, bits);
}
int main(int argc, char **argv) {
    if (argc != 2) return 1;
    void *reader = fstReaderOpen(argv[1]);
    if (!reader) return 2;
    fstReaderSetFacProcessMaskAll(reader);
    int ok = fstReaderIterBlocks(reader, event, NULL, NULL);
    fstReaderClose(reader);
    return ok ? 0 : 3;
}
