// SPDX-License-Identifier: Apache-2.0 OR MIT
// python3 -c 'from prepare_bsim4_ecl import *; math_tables(Path(os.environ["TMPDIR"]))'
// cc -std=c11 -O3 -ffp-contract=off -I "$TMPDIR" bsim4_ecl_math_test.c -lm -o "$TMPDIR/check-math"
// Add -DUSE_MPFR -lmpfr for fractional ULPs against a 160-bit oracle.
// Without it, also runs under sde64 -skx -- to check the packed machine code.
#include <assert.h>
#include <float.h>
#include <stdio.h>
#ifdef USE_MPFR
#include <mpfr.h>
#endif
#define DET_WIDTH 1
#include "bsim4_ecl_math.h"
#if defined(__x86_64__) && defined(__GNUC__)
#include <immintrin.h>
#define DET_WIDTH 4
#include "bsim4_ecl_math.h"
#define DET_WIDTH 8
#include "bsim4_ecl_math.h"

static __attribute__((target("avx2"))) void four(const double *x,double *y,int ln) {
    for (int j=0;j<8;j+=4) {
        __m256d a=_mm256_loadu_pd(x+j);
        _mm256_storeu_pd(y+j,ln ? zams_det_log_avx2(a) : zams_det_exp_avx2(a));
    }
}
static __attribute__((target("avx512f"))) void eight(const double *x,double *y,int ln) {
    __m512d a=_mm512_loadu_pd(x);
    _mm512_storeu_pd(y,ln ? zams_det_log_avx512(a) : zams_det_exp_avx512(a));
}
#endif

static void check(const double *x,int ln,double *worst) {
    double y[8];
    for (int j=0;j<8;j++) {
        const double a=x[j];
        y[j]=ln ? zams_det_log_f64(a) : zams_det_exp_f64(a);
#ifdef USE_MPFR
        mpfr_t z;
        mpfr_init2(z,160);
        mpfr_set_d(z,a,MPFR_RNDN);
        if (ln) mpfr_log(z,z,MPFR_RNDN);
        else mpfr_exp(z,z,MPFR_RNDN);
        double ref=mpfr_get_d(z,MPFR_RNDN);
#else
        double ref=ln ? log(a) : exp(a);
#endif
        if (isnan(ref)) assert(isnan(y[j]));
        else if (!isfinite(ref) || ref==0. || !isfinite(a))
            assert(det_bits(ref)==det_bits(y[j]));
        else {
            assert(isfinite(y[j]));
#ifdef USE_MPFR
            int power=mpfr_get_exp(z)-53;
            mpfr_sub_d(z,z,y[j],MPFR_RNDN);
            mpfr_mul_2si(z,z,-(power < -1074 ? -1074 : power),MPFR_RNDN);
            double diff=fabs(mpfr_get_d(z,MPFR_RNDN));
#else
            double diff=fabs((y[j]-ref)/scalbn(1.,ilogb(ref)<-1022 ? -1074 : ilogb(ref)-52));
#endif
            if (diff>1.) fprintf(stderr,"%s(%a) = %a vs %a, %.8g ULP\n",ln?"log":"exp",a,y[j],ref,diff);
            assert(diff<=1.);
            *worst=fmax(*worst,diff);
        }
#ifdef USE_MPFR
        mpfr_clear(z);
#endif
    }
#if defined(__x86_64__) && defined(__GNUC__)
    double packed[8];
    if (__builtin_cpu_supports("avx2")) {
        four(x,packed,ln);
        assert(!memcmp(y,packed,sizeof y));
    }
    if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("avx512f") &&
        __builtin_cpu_supports("avx512vl")) {
        eight(x,packed,ln);
        assert(!memcmp(y,packed,sizeof y));
    }
#endif
}

// A fixed sequence keeps bit-pattern coverage independent of the host libc.
static void sample(double *x,int ln,uint64_t *state) {
    for (int k=0;k<8;k++) {
        *state=*state*UINT64_C(6364136223846793005)+UINT64_C(1442695040888963407);
        double u=(*state>>11)*0x1p-53;
        if (ln) {
            if (k<4) x[k]=det_double(*state&INT64_MAX);
            else if (k<6) x[k]=1.+(u-0.5)*0.0625;
            else x[k]=det_double((*state>>12)+(k==6 ? UINT64_C(0x3fe0000000000000) : 0));
        } else {
            if (k<4) x[k]=1400.*u-700.;
            else if (k<6) x[k]=(u-0.5)*80.;
            else x[k]=det_double(*state);
        }
    }
}

int main(void) {
#if defined(__x86_64__) && defined(__GNUC__)
    printf("scalar, AVX2=%d, AVX-512F=%d, AVX-512VL=%d\n",!!__builtin_cpu_supports("avx2"),
           !!__builtin_cpu_supports("avx512f"),!!__builtin_cpu_supports("avx512vl"));
#endif
    double edge[][8]={
        {0.,-0.,-1.,-INFINITY,INFINITY,NAN,-NAN,1.},
        {DBL_TRUE_MIN,-DBL_TRUE_MIN,DBL_MIN,-DBL_MIN,DBL_MAX,-DBL_MAX,1.-0x1p-53,1.+0x1p-52},
        {-745.14,-745.13,-709.,-708.,707.,708.,709.78,709.79},
        {1e-300,1e300,700.,-700.,1.+0x1p-49,det_double(UINT64_C(0xfff8000000000189)),751.,-751.}
    };
    uint64_t state=92411;
    for (int ln=0;ln<2;ln++) {
        double worst=0.;
        for (size_t j=0;j<sizeof edge/sizeof edge[0];j++) check(edge[j],ln,&worst);
        for (int i=0;i<131072;i++) {
            double t=i/131071., r=(i-65536)*0x1p-22;
            // Exercise both adjacent representable inputs at reduction
            // boundaries throughout the exponent range.
            double m=det_double(UINT64_C(0x3fe6000000000000)+((uint64_t)(i%256)<<44));
            double b=ln ? scalbn(m,4*(i/256-256))
                        : ((i*193)%258539-129269+0.5)*0x1.62e42fefa39efp-8;
            double x[]={ln ? exp((2.*t-1.)*690.7755278982137) : 1400.*t-700.,
                        ln ? 1.+r : r, b, nextafter(b,INFINITY), nextafter(b,-INFINITY),
                        ln ? 0.6875+t*0.6875 : 68.*t-34.,
                        ln ? DBL_MIN*t : -746.+t*40.,ln ? DBL_MAX*t : 700.+t*10.};
            check(x,ln,&worst);
            sample(x,ln,&state);
            check(x,ln,&worst);
        }
        printf("%s %zu values, max %.9g ULP\n",ln ? "log" : "exp",131072*16+sizeof edge/sizeof(double),worst);
    }
}
