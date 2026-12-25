// SPDX-License-Identifier: Apache-2.0 OR MIT
// Included once per width. The ABI across the target boundary contains
// only ordinary pointers and counts. All arithmetic is lane-local.
#if AX_WIDTH == 4
#define AX_TARGET __attribute__((target("avx2")))
#define AX_FN(name) ax_##name##_avx2
#define AX_MATH(f) zams_det_##f##_avx2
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
#define AX_FN(name) ax_##name##_avx512
#define AX_MATH(f) zams_det_##f##_avx512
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

// A cutoff still contributes junctions, charge, leakage and threshold.
// Compact only the optional IV inputs, keeping their row pointers in the
// same order. The sum of all unpadded input counts is at most AX_BATCH.
static AX_TARGET void AX_FN(collect)(AxLane *lanes,int count,AxPending *pending,int width) {
    AxLane *in[AX_WIDTH];
    for (int i=0;i<AX_WIDTH;i++) in[i]=lanes+(i<count ? i : 0);
    AX_FN(junctions)(in,count);
    if (lanes->jacobian) {
        AX_FN(jacobian)(in,count);
        return;
    }
    AX_V iv[AX_CARRY];
    unsigned cut=AX_FN(bias)(in,count,iv);
    // A full vector can run immediately even with earlier survivors.
    // Only a short tail can use the space left by those cutoffs.
    if (!cut && (!pending->used || count==width)) {
        AX_FN(current)(in,count,iv);
        return;
    }
    unsigned live=((1u<<count)-1)&~cut;
#if AX_WIDTH == 8
    for (int f=0;f<AX_CARRY;f++)
        _mm512_mask_compressstoreu_pd(pending->iv[f]+pending->used,live,iv[f]);
#endif
    while (live) {
        int i=__builtin_ctz(live);
        live&=live-1;
        int j=pending->used++;
        pending->lanes[j]=in[i];
#if AX_WIDTH == 4
        for (int f=0;f<AX_CARRY;f++) pending->iv[f][j]=iv[f][i];
#endif
    }
}

static AX_TARGET void AX_FN(finish)(AxPending *pending,int start,int count) {
    AxLane **in=pending->lanes+start;
    if (count==1) {
        double iv[AX_CARRY];
        for (int f=0;f<AX_CARRY;f++) iv[f]=pending->iv[f][start];
        ax_current1(*in,iv);
        return;
    }
    AX_V iv[AX_CARRY];
    for (int i=count;i<AX_WIDTH;i++) in[i]=in[0];
    for (int f=0;f<AX_CARRY;f++) {
        double *field=pending->iv[f]+start;
        for (int i=count;i<AX_WIDTH;i++) field[i]=field[0];
        memcpy(iv+f,field,sizeof *iv);
    }
    AX_FN(current)(in,count,iv);
}

// On AVX-512, let two to four remaining rows share an AVX2 vector.
// Both widths feed one queue, so cutoffs in the first eight lanes can
// make room for survivors from the last four. Never pad a lone survivor.
static AX_TARGET __attribute__((noinline)) void AX_FN(channel)(AxLane *lanes,int length) {
    AxPending pending;
    pending.used=0;
    for (int j=0;j<length;j+=AX_WIDTH) {
        int count=length-j<AX_WIDTH ? length-j : AX_WIDTH;
#if AX_WIDTH == 8
        if (count<=4) {
            ax_collect_avx2(lanes+j,count,&pending,AX_WIDTH);
            break;
        }
#endif
        AX_FN(collect)(lanes+j,count,&pending,AX_WIDTH);
    }
    for (int j=0;j<pending.used;j+=AX_WIDTH) {
        int count=pending.used-j<AX_WIDTH ? pending.used-j : AX_WIDTH;
#if AX_WIDTH == 8
        if (count<=4) {
            ax_finish_avx2(&pending,j,count);
            break;
        }
#endif
        AX_FN(finish)(&pending,j,count);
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
