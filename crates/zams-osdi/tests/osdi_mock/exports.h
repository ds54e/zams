#pragma once

// Each mock is a single translation unit. Windows needs explicit exports
// for data symbols and initializes the descriptor on DLL_PROCESS_ATTACH.
#ifdef _WIN32
#define MOCK_EXPORT __declspec(dllexport)
#define MOCK_INIT(name) \
    static void name(void); \
    int __stdcall DllMain(void *module, unsigned long reason, void *reserved) { \
        (void)module; (void)reserved; \
        if (reason == 1) name(); \
        return 1; \
    } \
    static void name(void)
#else
#define MOCK_EXPORT
#define MOCK_INIT(name) __attribute__((constructor)) static void name(void)
#endif
