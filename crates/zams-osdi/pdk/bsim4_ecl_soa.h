// SPDX-License-Identifier: Apache-2.0 OR MIT
// Setup is per device. V1 can later compact, permute, or move those devices
// to another worker. Retain values, never host addresses or mutable biases.
// A device carries only a generation. Its hot constants and Size remain
// authoritative even after eviction or relocation.
// Bound the transposed tiles and the per-column dictionary to roughly
// 200 KiB each with the pinned field count.
enum { AX_COLUMNS=128, AX_RECENT=128, AX_MAX_WIDTH=8, AX_STRIDE=(AX_FIELDS+1)&~1 };
typedef struct {
    uint64_t ids[AX_COLUMNS];
    _Alignas(64) double values[AX_COLUMNS*AX_STRIDE];
    AxParams recent[AX_RECENT];
} AxCache;
static _Thread_local AxCache ax_cache;
static atomic_uint_fast64_t ax_sequence;

static inline void ax_transpose(double *restrict tile,const AxParams *const *p,int width,int fields) {
    for (int j=0;j<fields;j++)
        for (int i=0;i<width;i++) tile[width*j+i]=p[i]->field[j];
}

// A tile is live through one collect(). Using an even stride aligns every
// possible group of four to 64 bytes, including overlaid AVX2 tails.
static inline double *ax_slot(const uint64_t *ids,int width,bool *miss) {
    uint64_t key[AX_MAX_WIDTH], hash=0;
    for (int i=0;i<width;i++) {
        key[i]=ids[i]|((uint64_t)(width==8)<<63);
        hash=(hash^key[i])*UINT64_C(0x9e3779b97f4a7c15);
    }
    unsigned first=((hash>>32) & (AX_COLUMNS-1)) & -width;
    uint64_t *tags=ax_cache.ids+first;
    // The width bit invalidates a prior eight-lane tile on either half
    // write. Always compare the complete ordered key after hashing.
    *miss=memcmp(tags,key,width*sizeof *tags)!=0;
    if (*miss) memcpy(tags,key,width*sizeof *tags);
    return ax_cache.values+first*AX_STRIDE;
}

static uint64_t ax_setup(const HotSky130 *hot,const Size *size,double temp) {
    if (!__builtin_cpu_supports("avx2")) return 0;
    static _Thread_local AxParams group[AX_MAX_WIDTH];
    static _Thread_local unsigned used, cursor;
    AxParams *out=group+used++;
    ax_parameters(out,hot,size,temp);
    // Equal geometries and fingers can replace one another in a group.
    // Compare every setup bit before sharing a generation. The low bits
    // locate a candidate column on the setup worker.
    AxParams *recent=ax_cache.recent;
    unsigned i=0;
    while (i<AX_RECENT && recent[i].id && memcmp(recent[i].field,out->field,sizeof out->field)) i++;
    if (i<AX_RECENT && recent[i].id) out->id=recent[i].id;
    else {
        uint64_t gen=1+atomic_fetch_add_explicit(&ax_sequence,1,memory_order_relaxed);
        i=cursor++%AX_RECENT;
        out->id=gen*AX_RECENT+i;
        recent[i]=*out;
    }
    const int width=__builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512vl") ? 8 : 4;
    if (used==width) {
        uint64_t ids[AX_MAX_WIDTH];
        const AxParams *p[AX_MAX_WIDTH];
        for (int j=0;j<width;j++) {
            ids[j]=group[j].id;
            p[j]=group+j;
        }
        bool miss;
        double *tile=ax_slot(ids,width,&miss);
        if (miss) ax_transpose(tile,p,width,AX_FIELDS);
        used=0;
    }
    return out->id;
}

// Setup and evaluation can run on different workers. Warm a worker's
// dictionary on first use so regrouping misses only pay for the transpose.
// A colliding generation must not overwrite an earlier column of this tile.
static void ax_columns(const AxParams **params,AxLane *const *in,int width) {
    static _Thread_local AxParams scratch[AX_MAX_WIDTH];
    for (int i=0;i<width;i++) {
        const AxLane *a=in[i];
        AxParams *p=ax_cache.recent+a->param_id%AX_RECENT;
        if (p->id!=a->param_id) {
            for (int j=0;j<i;j++) if (params[j]==p) {
                p=scratch+i;
                break;
            }
            ax_parameters(p,a->hot,a->size,a->CKTtemp);
            p->id=a->param_id;
        }
        params[i]=p;
    }
}
