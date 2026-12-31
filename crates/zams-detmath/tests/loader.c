#include <assert.h>
#include <dlfcn.h>
#include <inttypes.h>
#include <math.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *open_library(const char *path, int visibility) {
    void *handle = dlopen(path, RTLD_NOW | visibility);
    if (!handle) {
        fprintf(stderr, "dlopen %s: %s\n", path, dlerror());
        exit(1);
    }
    return handle;
}

static void *symbol(void *handle, const char *name) {
    void *address = dlsym(handle, name);
    if (!address) {
        fprintf(stderr, "dlsym %s: %s\n", name, dlerror());
        exit(1);
    }
    return address;
}

static void (*evaluate)(double, double, double, double *);
static double (*unary[5])(double);
static double (*power)(double, double);
static double (*log1p_ref)(double);
enum { samples = 4096, max_workers = 20, functions = 7 };

static uint64_t bits(double value) {
    uint64_t encoding;
    memcpy(&encoding, &value, sizeof(encoding));
    return encoding;
}

static void *sweep(void *output) {
    uint64_t hash = UINT64_C(14695981039346656037);
    for (int i = 0; i < samples; i++) {
        double x = (i - samples / 2) * 0.375;
        double base = (i + 1) / 73.0;
        double y = (i % 113 - 56) / 9.0;
        double result[functions];
        evaluate(x, base, y, result);
        for (int j = 0; j < functions; j++) {
            double reference;
            switch (j) {
            case 4: reference = power(base, y); break;
            case 5: reference = unary[4](x); break;       /* atan */
            case 6: reference = log1p_ref(base); break;   /* log1p */
            default: reference = unary[j](j == 3 ? base : x);
            }
            uint64_t a = bits(result[j]), b = bits(reference);
            uint64_t distance = a > b ? a - b : b - a;
            // Require exact floor, zero and infinity encodings even when the
            // adjacent bit pattern is within one ULP (e.g. a flushed subnormal).
            int allow_ulp = j != 2 && isfinite(result[j]) && isfinite(reference)
                            && result[j] != 0.0 && reference != 0.0;
            if (distance > (uint64_t)allow_ulp) {
                fprintf(stderr, "sample %d function %d: %a vs %a\n", i, j, result[j], reference);
                abort();
            }
            hash = (hash ^ a) * UINT64_C(1099511628211);
        }
    }
    *(uint64_t *)output = hash;
    return NULL;
}

int main(int argc, char **argv) {
    if (argc == 3 && !strcmp(argv[1], "--plant")) {
        // Delay the unrelated unresolved imports until first use.
        void *model = dlopen(argv[2], RTLD_LAZY | RTLD_LOCAL);
        assert(model);
        double (*probe)(double) = symbol(model, "planted_input");
        printf("%.0f\n", probe(0.));
        assert(dlclose(model) == 0);
        return 0;
    }
    assert(argc == 4);
    void *det = open_library(argv[1], RTLD_GLOBAL);
    void *system = open_library("libm.so.6", RTLD_GLOBAL);
    void *model = open_library(argv[2], RTLD_LOCAL);
    evaluate = symbol(model, "evaluate");
    uint64_t payload = UINT64_C(0xfff0000000000007);
    double nan, result[functions];
    memcpy(&nan, &payload, sizeof(nan));
    evaluate(nan, nan, nan, result);
    for (int j = 0; j < functions; j++)
        assert(bits(result[j]) == UINT64_C(0x7ff8000000000000));

    uint64_t (*calls)(unsigned) = symbol(det, "zams_detmath_calls");
    const char *names[] = {"exp", "exp2", "floor", "log", "atan"};
    for (int i = 0; i < 5; i++)
        unary[i] = symbol(system, names[i]);
    power = symbol(system, "pow");
    log1p_ref = symbol(system, "log1p");

    int workers = atoi(argv[3]);
    assert(workers > 0 && workers <= max_workers);
    pthread_t threads[max_workers];
    uint64_t hashes[max_workers], before[functions];
    for (int j = 0; j < functions; j++)
        before[j] = calls(j);
    for (int i = 0; i < workers; i++)
        assert(pthread_create(&threads[i], NULL, sweep, &hashes[i]) == 0);
    for (int i = 0; i < workers; i++) {
        assert(pthread_join(threads[i], NULL) == 0);
        assert(hashes[i] == hashes[0]);
    }
    for (int j = 0; j < functions; j++)
        assert(calls(j) - before[j] == (uint64_t)workers * samples);
    assert(dlclose(model) == 0);
    assert(dlclose(system) == 0);
    assert(dlclose(det) == 0);
    printf("%016" PRIx64 "\n", hashes[0]);
}
