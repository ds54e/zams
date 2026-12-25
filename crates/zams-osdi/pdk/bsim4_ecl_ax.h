// SPDX-License-Identifier: Apache-2.0 OR MIT
// Included once per width. The ABI across the target boundary contains
// only ordinary pointers and counts. All arithmetic is lane-local.
#if AX_WIDTH == 4
#define AX_TARGET __attribute__((target("avx2")))
#define AX_FN(name) ax_##name##4
#define AX_MATH(f) zams_det_##f##_f64x4
#define AX_V __m256d
#define AX_M __m256i
#define AX_ALL _mm256_set1_epi64x(-1)
#define AX_SET _mm256_set1_pd
#define AX_CMP(a,b,op) _mm256_castpd_si256(_mm256_cmp_pd(a,b,op))
#define AX_SELECT(m,y,n) _mm256_blendv_pd(n,y,_mm256_castsi256_pd(m))
#define AX_BITS(m) _mm256_movemask_pd(_mm256_castsi256_pd(m))
#define AX_SQRT _mm256_sqrt_pd
#define AX_PACK(f) ((AX_V){in[0]->f,in[1]->f,in[2]->f,in[3]->f})
#elif AX_WIDTH == 8
#define AX_TARGET __attribute__((target("avx512f")))
#define AX_FN(name) ax_##name##8
#define AX_MATH(f) zams_det_##f##_f64x8
#define AX_V __m512d
#define AX_M __mmask8
#define AX_ALL ((__mmask8)255)
#define AX_SET _mm512_set1_pd
#define AX_CMP(a,b,op) _mm512_cmp_pd_mask(a,b,op)
#define AX_SELECT(m,y,n) _mm512_mask_blend_pd(m,n,y)
#define AX_BITS(m) (m)
#define AX_SQRT _mm512_sqrt_pd
#define AX_PACK(f) ((AX_V){in[0]->f,in[1]->f,in[2]->f,in[3]->f, \
                            in[4]->f,in[5]->f,in[6]->f,in[7]->f})
#else
#error Unsupported AX vector width
#endif
#define AX_ANY(m) (AX_BITS(m)!=0)

// The DEXP continuation belongs to the BSIM equations. Keep it
// separate from the IEEE exponential, including at the endpoints.
static inline AX_TARGET AX_V AX_FN(sky130_exp)(AX_V x) {
    AX_M high=AX_CMP(x,AX_SET(EXP_THRESHOLD),_CMP_GT_OQ);
    AX_M low=AX_CMP(x,AX_SET(-EXP_THRESHOLD),_CMP_LT_OQ);
    AX_V y=AX_MATH(exp)(AX_SELECT(high|low,AX_SET(0),x));
    return AX_SELECT(high,AX_SET(MAX_EXP)*(AX_SET(1)+x-AX_SET(EXP_THRESHOLD)),
                     AX_SELECT(low,AX_SET(MIN_EXP),y));
}

// Only real lanes count towards cutoff statistics. The bound is the
// existing scalar proof and applies after limiting, before C-V.
#define AX_CUTOFF() do { \
    const unsigned possible=AX_BITS(AX_CMP(Vgst,AX_SET(-20.)*n*Vtm,_CMP_LT_OQ) & \
                                    AX_CMP(Vgsteff,AX_SET(1e-10),_CMP_LT_OQ)); \
    for (int i=0;i<count && possible;i++) { \
        AxLane *a=in[i]; \
        if ((possible & (1u<<i)) && a->allow_cutoff && \
            sky130_cutoff(a->hot,a->size,Vgsteff[i],Vtm[i],Vds[i],Vbseff[i],Abulk[i], \
                          Weff[i],ueff[i],EsatL[i],WVCoxRds[i],Rds[i])) { \
            a->cutoff=true; \
            a->out.value[0]=a->out.value[1]=0.; \
            cut |= 1u<<i; \
        } \
    } \
} while (0)

static AX_TARGET unsigned AX_FN(bias)(AxLane *const *in,int count,AX_V *iv) {
    unsigned cut=0;
    AX_V vgs=AX_PACK(vgs), vds=AX_PACK(vds), vbs=AX_PACK(vbs);
#include "sky130_ax_bias.h"
    return cut;
}
#undef AX_CUTOFF

static AX_TARGET void AX_FN(current)(AxLane *const *in,int count,const AX_V *iv) {
#include "sky130_ax_iv.h"
    for (int i=0;i<count;i++) {
        in[i]->out.value[0]=cdrain[i];
        in[i]->out.value[1]=BSIM4csub[i];
    }
}

static AX_TARGET void AX_FN(jacobian)(AxLane *const *in,int count) {
    AX_V vgs=AX_PACK(vgs), vds=AX_PACK(vds), vbs=AX_PACK(vbs);
#include "sky130_ax_jac.h"
}

static AX_TARGET void AX_FN(junctions)(AxLane *const *in,int count) {
    AX_V vgs=AX_PACK(vgs), vds=AX_PACK(vds), vgd=vgs-vds;
    AX_V vbs_jct=AX_PACK(vsbs), vbd_jct=AX_PACK(vdbs)-vds, no_tat=AX_PACK(no_tat);
#include "sky130_ax_junction.h"
}

// Fill both partial stages with copies of lane zero, never evaluating a
// scalar tail. A cutoff still contributes charge, leakage and threshold.
// Carry survivors of a mixed group into the next IV vector.
static AX_TARGET void AX_FN(channel)(AxLane **lanes,int length) {
    AX_V pending[AX_CARRY];
    AxLane *active[AX_WIDTH];
    int used=0;
    for (int j=0;j<length;j+=AX_WIDTH) {
        AxLane *in[AX_WIDTH];
        int count=length-j<AX_WIDTH ? length-j : AX_WIDTH;
        for (int i=0;i<AX_WIDTH;i++) in[i]=lanes[j+(i<count ? i : 0)];
        AX_FN(junctions)(in,count);
        if (in[0]->jacobian) {
            AX_FN(jacobian)(in,count);
            continue;
        }
        AX_V iv[AX_CARRY];
        unsigned cut=AX_FN(bias)(in,count,iv);
        if (!cut && !used) {
            AX_FN(current)(in,count,iv);
            continue;
        }
        for (int i=0;i<count;i++) if (!(cut & (1u<<i))) {
            active[used]=in[i];
            for (int f=0;f<AX_CARRY;f++) pending[f][used]=iv[f][i];
            if (++used==AX_WIDTH) {
                AX_FN(current)(active,used,pending);
                used=0;
            }
        }
    }
    if (used) {
        for (int i=used;i<AX_WIDTH;i++) {
            active[i]=active[0];
            for (int f=0;f<AX_CARRY;f++) pending[f][i]=pending[f][0];
        }
        AX_FN(current)(active,used,pending);
    }
}
#undef AX_MATH
#undef AX_FN
#undef AX_TARGET
#undef AX_V
#undef AX_M
#undef AX_ALL
#undef AX_SET
#undef AX_CMP
#undef AX_SELECT
#undef AX_BITS
#undef AX_ANY
#undef AX_SQRT
#undef AX_PACK
#undef AX_WIDTH
