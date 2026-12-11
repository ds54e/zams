// Same five unversioned imports as PSP103, with no DT_NEEDED on libm.
#include <math.h>

void evaluate(double x, double base, double y, double out[5]) {
    out[0] = exp(x);
    out[1] = exp2(x);
    out[2] = floor(x);
    out[3] = log(base);
    out[4] = pow(base, y);
}
