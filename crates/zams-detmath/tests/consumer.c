// Same unversioned imports as PSP103 and BSIM4, with no DT_NEEDED on libm.
#include <math.h>

void evaluate(double x, double base, double y, double out[7]) {
    out[0] = exp(x);
    out[1] = exp2(x);
    out[2] = floor(x);
    out[3] = log(base);
    out[4] = pow(base, y);
    out[5] = atan(x);
    out[6] = log1p(base);
}

// Plant an unmistakable competing definition in this DSO. A call through
// its PLT must see this value only in the control run without preloading.
double asinh(double x) { return x + 1234.; }

double planted_input(double x) { return asinh(x); }
