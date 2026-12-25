// SPDX-License-Identifier: Apache-2.0 OR MIT
// Binary64, round-to-nearest/even, gradual underflow, -ffp-contract=off.
// Instantiate this same expression tree for scalar and packed arithmetic.
// No conversion to integer via a scalar register, even on exceptional lanes.
// Coefficients were fitted to the indicated remainders by Remez exchange
// at 90 decimal digits and rounded once to binary64. The table generator
// in prepare_bsim4_ecl.py needs only the Python standard library.
#if DET_WIDTH == 1
#include <math.h>
#include <stdint.h>
#include <string.h>
#include "bsim4_math_tables.h"
static inline uint64_t det_bits(double x) {
    uint64_t u;
    memcpy(&u,&x,sizeof u);
    return u;
}
static inline double det_double(uint64_t u) {
    double x;
    memcpy(&x,&u,sizeof x);
    return x;
}
#define D_FN(f) zams_det_##f##_f64
#define D_TARGET
#define D_V double
#define D_I uint64_t
#define D_SET(x) ((double)(x))
#define D_INT(x) ((uint64_t)(x))
#define D_BITS det_bits
#define D_FLOAT det_double
#define D_ADD(a,b) ((a)+(b))
#define D_SUB(a,b) ((a)-(b))
#define D_SHR(u,n) ((u)>>(n))
#define D_SHL(u,n) ((u)<<(n))
#define D_TAB(t,i) ((t)[i])
#define D_LT(a,b) ((a)<(b))
#define D_EQ(a,b) ((a)==(b))
#define D_ANY(m) (m)
#define D_ALL(m) (m)
#define D_BLEND(m,y,n) ((m) ? (y) : (n))
#elif DET_WIDTH == 4
#define D_FN(f) zams_det_##f##_avx2
#define D_TARGET __attribute__((target("avx2")))
#define D_V __m256d
#define D_I __m256i
#define D_SET _mm256_set1_pd
#define D_INT _mm256_set1_epi64x
#define D_BITS _mm256_castpd_si256
#define D_FLOAT _mm256_castsi256_pd
#define D_ADD _mm256_add_epi64
#define D_SUB _mm256_sub_epi64
#define D_SHR _mm256_srli_epi64
#define D_SHL _mm256_slli_epi64
#define D_TAB(t,i) _mm256_i64gather_pd(t,i,8)
#define D_LT(a,b) _mm256_cmp_pd(a,b,_CMP_LT_OQ)
#define D_EQ(a,b) _mm256_cmp_pd(a,b,_CMP_EQ_OQ)
#define D_ANY(m) _mm256_movemask_pd(m)
#define D_ALL(m) (D_ANY(m)==15)
#define D_BLEND(m,y,n) _mm256_blendv_pd(n,y,m)
#elif DET_WIDTH == 8
#define D_FN(f) zams_det_##f##_avx512
#define D_TARGET __attribute__((target("avx512f")))
#define D_V __m512d
#define D_I __m512i
#define D_SET _mm512_set1_pd
#define D_INT _mm512_set1_epi64
#define D_BITS _mm512_castpd_si512
#define D_FLOAT _mm512_castsi512_pd
#define D_ADD _mm512_add_epi64
#define D_SUB _mm512_sub_epi64
#define D_SHR _mm512_srli_epi64
#define D_SHL _mm512_slli_epi64
#define D_TAB(t,i) _mm512_i64gather_pd(i,t,8)
#define D_LT(a,b) _mm512_cmp_pd_mask(a,b,_CMP_LT_OQ)
#define D_EQ(a,b) _mm512_cmp_pd_mask(a,b,_CMP_EQ_OQ)
#define D_ANY(m) (m)
#define D_ALL(m) ((m)==255)
#define D_BLEND(m,y,n) _mm512_mask_blend_pd(m,n,y)
#else
#error Unsupported deterministic math width
#endif

static inline D_TARGET D_V D_FN(exp)(D_V x) {
    // Cody-Waite reduction by ln(2)/128. The bias rounds k and also
    // leaves its low 18 bits in the significand. The high product is exact.
    D_V orig=x, ax=D_FLOAT(D_BITS(x)&D_INT(INT64_MAX));
    if (!D_ALL(D_LT(ax,D_SET(751.)))) x=D_BLEND(D_LT(ax,D_SET(751.)),x,D_SET(0));
    const D_V bias=D_SET(0x1.8p52);
    D_V z=x*D_SET(0x1.71547652b82fep+7)+bias;
    D_V k=z-bias;
    D_V r=(x-k*D_SET(0x1.62e42fefcp-8))+k*D_SET(0x1.c610ca86c3899p-44);
    D_I i=D_BITS(z)&D_INT(127);
    D_I scale=D_ADD(D_BITS(D_TAB(det_exp_hi,i)),D_SHL(D_BITS(z)&D_INT(-128),45));
    // Minimax for (exp(r)-1-r)/r^2 on [-ln(2)/256,ln(2)/256].
    D_V s=r*r;
    D_V p=D_SET(0x1.55555555554b9p-5)+r*D_SET(0x1.111114f8a7306p-7);
    D_V q=D_SET(0.5)+r*D_SET(0x1.55555555554ddp-3);
    D_V t=r+(D_TAB(det_exp_tail,i)+s*(q+s*(p+s*D_SET(0x1.6c16c6e38286fp-10))));
    if (!D_ALL(D_LT(ax,D_SET(700.)))) {
        // Keep the intermediate normal, then round to a subnormal or
        // overflow in the last multiply. 2^512 is an exact scale factor.
        D_V factor=D_BLEND(D_LT(x,D_SET(0)),D_SET(0x1p-512),D_SET(0x1p512));
        factor=D_BLEND(D_LT(ax,D_SET(700.)),D_SET(1),factor);
        D_V a=D_FLOAT(D_ADD(D_SUB(scale,D_BITS(factor)),D_INT(0x3ff0000000000000)));
        D_V res=(a+a*t)*factor;
        res=D_BLEND(D_LT(D_SET(750.),orig),D_SET(INFINITY),res);
        res=D_BLEND(D_LT(orig,D_SET(-750.)),D_SET(0),res);
        D_V nan=D_BLEND(D_EQ(orig,orig),D_SET(0),orig);
        return D_BLEND(D_EQ(orig,orig),res,nan+nan);
    }
    D_V a=D_FLOAT(scale);
    return a+a*t;
}

static inline D_TARGET D_V D_FN(log)(D_V x) {
    // x = m * 2^e with 11/16 <= m < 11/8. Normalize subnormals before
    // extracting e. Separate exceptional results from the approximation.
    D_I bits=D_BITS(x);
    D_V adjust=D_SET(0);
    if (D_ANY(D_LT(x,D_SET(0x1p-1022)))) {
        D_V tiny=D_BLEND(D_LT(x,D_SET(0x1p-1022)),x,D_SET(0));
        tiny=D_BLEND(D_LT(D_SET(0),tiny),tiny,D_SET(0));
        bits=D_BITS(D_BLEND(D_LT(D_SET(0),tiny),tiny*D_SET(0x1p54),x));
        adjust=D_BLEND(D_LT(D_SET(0),tiny),D_SET(54),D_SET(0));
    }
    D_I delta=D_SUB(bits,D_INT(0x3fe6000000000000));
    D_I i=D_SHR(delta,44)&D_INT(255);
    D_I power=delta&D_INT(0xfff0000000000000);
    D_V m=D_FLOAT(D_SUB(bits,power));
    D_V e=D_FLOAT(D_SHR(D_ADD(power,D_INT(0x4000000000000000)),52)|D_INT(0x4330000000000000))
              -D_SET(0x1.00000000004p52)-adjust;
    // The reciprocals are multiples of 1/256. Both products are exact
    // after splitting m, and m*inv-1 fits in 53 bits by construction.
    D_V inv=D_TAB(det_log_inv,i);
    D_V mh=D_FLOAT(D_BITS(m)&D_INT(-4096));
    D_V r=(mh*inv-D_SET(1))+(m-mh)*inv;
    // High parts are integral multiples of 2^-42. Add r with FastTwoSum
    // (|base| >= |r| or base == 0) before folding in the low terms.
    D_V base=e*D_SET(0x1.62e42fefa38p-1)+D_TAB(det_log_hi,i);
    D_V tail=e*D_SET(0x1.ef35793c76730p-45)+D_TAB(det_log_lo,i);
    D_V h=base+r;
    D_V l=(r-(h-base))+tail;
    // Minimax for (log(1+r)-r)/r^2 on [-.01,.01].
    D_V s=r*r;
    D_V p=D_SET(-0.5)+r*D_SET(0x1.5555555555555p-2);
    D_V q=D_SET(-0x1.00000000001c2p-2)+r*D_SET(0x1.999999999a266p-3);
    D_V u=D_SET(-0x1.5555552a607f9p-3)+r*D_SET(0x1.249248e22e9e9p-3);
    D_V v=D_SET(-0x1.000a7cab523c1p-3)+r*D_SET(0x1.c7344772c2ad7p-4);
    D_V res=h+(l+s*((p+s*q)+(s*s)*(u+s*v)));
    if (!D_ALL(D_LT(D_SET(0),x)) || !D_ALL(D_LT(x,D_SET(INFINITY)))) {
        res=D_BLEND(D_EQ(x,D_SET(0)),D_SET(-INFINITY),res);
        res=D_BLEND(D_LT(x,D_SET(0)),D_SET(NAN),res);
        res=D_BLEND(D_EQ(x,D_SET(INFINITY)),x,res);
        D_V nan=D_BLEND(D_EQ(x,x),D_SET(0),x);
        return D_BLEND(D_EQ(x,x),res,nan+nan);
    }
    return res;
}
#undef D_FN
#undef D_TARGET
#undef D_V
#undef D_I
#undef D_SET
#undef D_INT
#undef D_BITS
#undef D_FLOAT
#undef D_ADD
#undef D_SUB
#undef D_SHR
#undef D_SHL
#undef D_TAB
#undef D_LT
#undef D_EQ
#undef D_ALL
#undef D_ANY
#undef D_BLEND
#undef DET_WIDTH
