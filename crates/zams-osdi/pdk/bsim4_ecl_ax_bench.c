// SPDX-License-Identifier: Apache-2.0 OR MIT
// Compare two locally built adapters through the actual V1 entry point.
// Build the scalar oracle with --march x86-64 --no-simd and the dispatched
// adapter with --march x86-64. Run from this directory.
// cc -O3 -std=c11 -ffp-contract=off -pthread -I "$ZAMS_OSDI_DIR" bsim4_ecl_ax_bench.c -ldl -lm -o "$TMPDIR/ax-bench"
// "$TMPDIR/ax-bench" ./scalar.osdi ./simd.osdi "$ZAMS_OSDI_DIR/pdk_models/sky130-models" [--check] [--glibc] [--pin]
// --glibc allows 1e-13 relative error only against the legacy libm build.
// For that baseline, use GLIBC_TUNABLES=glibc.cpu.hwcaps=-FMA,-FMA4
// to select the original non-FMA scalar reference consistently.
// The thread/grouping comparisons for each binary always require every bit.
// On Linux, --pin uses the first T CPUs in the inherited taskset for both
// builds. Select distinct physical cores when benchmarking a hybrid CPU.
// --planar uses the same TT IV/CV inputs with a single bulk (rbodyMod=0).
// --ordinary compares the original G*V - RHS rounding without AX or bypass.
// Use --timing-only for cross-version timings after checking each version
// against its own --no-simd oracle. --single limits runs to one worker.
#define _POSIX_C_SOURCE 200809L
#ifdef __linux__
#define _GNU_SOURCE
#include <sched.h>
#endif
#include <assert.h>
#include <dlfcn.h>
#include <inttypes.h>
#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "bsim4_ecl_batch.h"

enum { PINS=11, STATES=12, NJ=62, BASE=4*PINS+STATES, MAX_BATCH=19, WIDTH=16, SAMPLES=9, REPEATS=12000 };
static bool ordinary;
static uint32_t request_flags(bool jac) {
    if (ordinary) return ANALYSIS_TRAN|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL|
        (jac ? CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN : 0);
    return ANALYSIS_TRAN|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL|
        (jac ? CALC_RESIST_JACOBIAN|CALC_REACT_JACOBIAN : EVAL_FAST_RESIDUAL)|
        EVAL_BYPASS_AX|EVAL_OVERWRITE|EVAL_REPORT_HITS|EVAL_RESET_BYPASS;
}
typedef struct {
    void *lib, *card[2];
    bool planar;
    const OsdiDescriptor *d;
    void (*batch)(BatchLane *,uint32_t,OsdiSimParas *,double,uint32_t,uint32_t);
} Model;

static void set(const Model *m,void *card,void *dev,const char *name,double value) {
    for (unsigned i=0;i<m->d->num_params;i++) {
        const OsdiParamOpvar *p=m->d->param_opvar+i;
        if (strcmp(name,*p->name)) continue;
        void *slot=m->d->access(dev,card,i,ACCESS_FLAG_SET|(dev ? ACCESS_FLAG_INSTANCE : 0));
        assert(slot);
        if ((p->flags&PARA_TY_MASK)==PARA_TY_INT) *(int *)slot=(int)value;
        else *(double *)slot=value;
        return;
    }
    fprintf(stderr,"Unknown TT parameter %s\n",name);
    abort();
}

// Only the nominal TT bins containing W=1.1 um and L=0.16 um. Mismatch
// slopes are zero. Resolve the PMOS layout offsets from the same PDK.
static double nominal(char *text,FILE *lod) {
    char *end;
    double v=strtod(text+(*text=='{'),&end);
    assert(end!=text+(*text=='{'));
    if (!*end) return v;
    assert(*text=='{' && *end=='+' && end[strlen(end)-1]=='}');
    if (strstr(end,"_slope_spectre*")) return v;
    end[strlen(end)-1]=0;
    rewind(lod);
    char line[512], key[256];
    double offset;
    while (fgets(line,sizeof line,lod))
        if (sscanf(line,"+ %255s = %lf",key,&offset)==2 && !strcmp(key,end+1)) return v+offset;
    fprintf(stderr,"Unknown TT offset %s\n",end+1);
    abort();
}

static Model load(const char *path,const char *root,bool planar) {
    Model m={.lib=dlopen(path,RTLD_NOW|RTLD_LOCAL),.planar=planar};
    if (!m.lib) { fprintf(stderr,"%s\n",dlerror()); exit(1); }
    m.d=dlsym(m.lib,"OSDI_DESCRIPTORS");
    m.batch=dlsym(m.lib,"ZAMS_OSDI_EVAL_BATCH_V1");
    const uint32_t *ax=dlsym(m.lib,"OSDI_ZAMS_AX_RESIDENT_V1");
    assert(m.d && m.batch && ax && *ax==1 && m.d->num_states==STATES && m.d->num_nodes==PINS);
    assert(m.d->num_jacobian_entries==NJ);
    char file[4096], line[4096];
    snprintf(file,sizeof file,"%s/models/parameters/lod.spice",root);
    FILE *lod=fopen(file,"r");
    assert(lod);
    for (int p=0;p<2;p++) {
        char kind=p ? 'p' : 'n', model[128];
        snprintf(file,sizeof file,"%s/cells/%cfet_01v8/sky130_fd_pr__%cfet_01v8__tt.pm3.spice",root,kind,kind);
        snprintf(model,sizeof model,".model sky130_fd_pr__%cfet_01v8__model.%d ",kind,p ? 71 : 62);
        FILE *input=fopen(file,"r");
        assert(input);
        void *card=m.card[p]=calloc(1,m.d->model_size);
        set(&m,card,NULL,"type",p ? -1 : 1);
        int fields=0;
        while (fgets(line,sizeof line,input) && strncmp(line,model,strlen(model))) {}
        while (fgets(line,sizeof line,input) && strncmp(line,".model ",7)) {
            if (*line!='+') continue;
            char name[128], text[512];
            int len;
            for (char *at=line+1;*at;) {
                int n=sscanf(at," %127s = %511s %n",name,text,&len);
                if (n==EOF) break;
                assert(n==2);
                set(&m,card,NULL,name,nominal(text,lod));
                at+=len;
                fields++;
            }
        }
        fclose(input);
        assert(fields==(p ? 337 : 294));
        OsdiInitInfo init;
        OsdiSimParas params={0};
        m.d->setup_model(NULL,card,&params,&init);
        assert(!init.flags);
    }
    fclose(lod);
    return m;
}

static void *device(const Model *m,int p,double temp,int layout) {
    unsigned char *dev=calloc(1,m->d->instance_size);
    void *card=m->card[p];
    set(m,card,dev,"l",0.16e-6);
    set(m,card,dev,"w",1.1e-6);
    set(m,card,dev,"ad",3e-13);
    set(m,card,dev,"as",4e-13);
    set(m,card,dev,"nrd",layout&1 ? 0.3 : 0.);
    set(m,card,dev,"nrs",layout&2 ? 0.4 : 0.);
    if (m->planar) set(m,card,dev,"rbodymod",0);
    OsdiInitInfo init;
    OsdiSimParas params={0};
    m->d->setup_instance(NULL,dev,card,temp,4,&params,&init);
    assert(!init.flags);
    const bool *collapsed=(const bool *)(dev+m->d->collapsed_offset);
    for (int j=4;j<7;j++) assert(collapsed[j]==m->planar);
    uint32_t *map=(uint32_t *)(dev+m->d->node_mapping_offset);
    uint32_t *state=(uint32_t *)(dev+m->d->state_idx_off);
    for (int j=0;j<PINS;j++) map[j]=j;
    for (int j=0;j<STATES;j++) state[j]=j;
    return dev;
}

typedef struct {
    double y[BASE+2*NJ];
    uint32_t ret;
} Result;
static BatchLane lane(const Model *m,int p,void *dev,double *v,Result *r) {
    unsigned char *data=dev;
    double **jr=(double **)(data+m->d->jacobian_ptr_resist_offset);
    for (int j=0;j<NJ;j++) {
        jr[j]=r->y+BASE+j;
        *(double **)(data+m->d->jacobian_entries[j].react_ptr_off)=r->y+BASE+NJ+j;
    }
    return (BatchLane){.inst=dev,.model=m->card[p],.solve=v,.f=r->y,.q=r->y+PINS,
        .lr=r->y+2*PINS,.lq=r->y+3*PINS,.next=r->y+4*PINS};
}

static void bias(double *v,int p,double g,double d,double b) {
    double sign=p ? -1. : 1.;
    v[0]=v[4]=sign*d;
    v[1]=v[6]=v[7]=sign*g;
    v[2]=v[5]=0.;
    v[3]=v[8]=v[9]=v[10]=sign*b;
}

static const double temperatures[]={233.15,300.15,398.15};
static const double drains[]={-1.8,-0.75,-0.05,-1e-12,-0.,0.,1e-12,0.01,0.1,0.45,0.9,1.8};
static const double bodies[]={-1.8,-0.75,-0.2,-0.,0.,0.15,0.4};
enum { TOTAL=2*3*12*7*81 };
typedef struct { const Model *m; int first,last; Result *out; bool limit,jac; } Job;

static void *sweep(void *arg) {
    Job *job=arg;
    const Model *m=job->m;
    OsdiSimParas params={0};
    void *dev[6][MAX_BATCH]={0};
    BatchLane batch[MAX_BATCH];
    double v[MAX_BATCH][PINS], prev[MAX_BATCH][STATES]={0};
    uint32_t request=request_flags(job->jac);
    if (job->limit) request|=ENABLE_LIM|CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS;
    // Change both grouping and padding at each worker boundary.
    for (int i=job->first,n=1;i<job->last;n=n%MAX_BATCH+1) {
        if (n>job->last-i) n=job->last-i;
        for (int j=0;j<n;j++) {
            // A permutation of the grid interleaves polarity, temperature
            // and operating region even within a single vector.
            int k=((i+j)*7919)%TOTAL, key=k%6, p=key%2;
            if (!dev[key][j]) dev[key][j]=device(m,p,temperatures[key/2],key%4);
            double g=((k/6)%81-40)*0.05, d=drains[(k/486)%12], b=bodies[k/(486*12)];
            bias(v[j],p,g,d,b);
            batch[j]=lane(m,p,dev[key][j],v[j],job->out+i+j);
            if (job->limit) {
                // Mix settled histories with large gate changes to exercise
                // the derivative correction and both limiter RHS outputs.
                prev[j][0]=b-d;
                prev[j][1]=b;
                prev[j][2]=k%9==0 ? 6. : g;
                prev[j][3]=d;
                prev[j][STATES-1]=0.5;
                batch[j].prev=prev[j];
            }
        }
        m->batch(batch,n,&params,0.,request,job->jac);
        for (int j=0;j<n;j++) job->out[i+j].ret=batch[j].ret;
        i+=n;
    }
    for (int k=0;k<6;k++) for (int j=0;j<MAX_BATCH;j++) free(dev[k][j]);
    return NULL;
}

static uint64_t ordered(double x) {
    uint64_t bits;
    memcpy(&bits,&x,sizeof bits);
    return (bits>>63) ? ~bits : bits^(UINT64_C(1)<<63);
}

static bool verify(const Model *m,int threads,Result *out,const Result *reference,
                   bool limit,bool jac,bool glibc) {
    pthread_t workers[8];
    Job jobs[8];
    for (int t=0;t<threads;t++) {
        jobs[t]=(Job){m,TOTAL*t/threads,TOTAL*(t+1)/threads,out,limit,jac};
        if (pthread_create(workers+t,NULL,sweep,jobs+t)) abort();
    }
    for (int t=0;t<threads;t++) if (pthread_join(workers[t],NULL)) abort();
    uint64_t ulp=0;
    uint64_t checksum=UINT64_C(14695981039346656037);
    double rel=0;
    int cutoff=0, limited=0, mismatch=0, status_diff=0;
    for (int i=0;i<TOTAL;i++) {
        assert(!(out[i].ret&~(RET_CUTOFF|RET_JAC_RESIDENT|EVAL_RET_FLAG_LIM)));
        if (jac) assert(out[i].ret==(ordinary ? 0 : RET_JAC_RESIDENT) || out[i].ret==EVAL_RET_FLAG_LIM);
        limited+=(out[i].ret&EVAL_RET_FLAG_LIM)!=0;
        cutoff+=(out[i].ret&RET_CUTOFF)!=0;
        if (out[i].ret!=reference[i].ret) status_diff++;
        // FNV-1a over the published bytes, excluding struct tail padding.
        const unsigned char *bytes=(const unsigned char *)(out+i);
        for (size_t j=0;j<sizeof out[i].y+sizeof out[i].ret;j++)
            checksum=(checksum^bytes[j])*UINT64_C(1099511628211);
        for (int j=0;j<(jac ? BASE+2*NJ : BASE);j++) {
            double a=reference[i].y[j], b=out[i].y[j];
            assert(isfinite(a) && isfinite(b));
            uint64_t x=ordered(a), y=ordered(b), diff=x<y ? y-x : x-y;
            if (diff>ulp) ulp=diff;
            if (diff) {
                double error=a==0. ? INFINITY : fabs((b-a)/a);
                if (error>rel && (!glibc || error>1e-13))
                    fprintf(stderr,"point %d field %d expected %a got %a (%.6g)\n",i,j,a,b,error);
                rel=fmax(rel,error);
                mismatch++;
            }
        }
    }
    assert((jac || m->planar || ordinary) ? cutoff==0 : cutoff>0 && cutoff<TOTAL);
    assert(limited==(limit ? (m->planar ? 4382 : 13582) : 0));
    printf("%dT %d points, %d cutoff, %d limited, max ULP %" PRIu64
           ", max relative %.8g, mismatches %d, status differences %d, checksum %016" PRIx64 "\n",
           threads,TOTAL,cutoff,limited,ulp,rel,mismatch,status_diff,checksum);
    return !status_diff && (glibc ? rel<=1e-13 : !mismatch);
}

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC,&t);
    return t.tv_sec+1e-9*t.tv_nsec;
}

// Include the adapter's gather, bypass decision and publication in the
// timing. Exclude instance setup, warmup and thread creation. RESET keeps
// every visit a real miss even when the hot input set is repeated.
typedef struct {
    const Model *model;
    pthread_barrier_t *barrier;
    double start, end;
    int cpu;
    bool jac;
} Trial;

static void *time_worker(void *arg) {
    Trial *trial=arg;
#ifdef __linux__
    if (trial->cpu>=0) {
        cpu_set_t set;
        CPU_ZERO(&set);
        CPU_SET(trial->cpu,&set);
        if (sched_setaffinity(0,sizeof set,&set)) abort();
    }
#endif
    const Model *m=trial->model;
    uint32_t flags=request_flags(trial->jac);
    BatchLane batch[WIDTH];
    OsdiSimParas params={0};
    Result out[WIDTH]={0};
    double v[WIDTH][PINS];
    for (int j=0;j<WIDTH;j++) {
        int p=j&1;
        bias(v[j],p,0.08+j*0.11,0.04+(j*7%16)*0.1,-0.1);
        batch[j]=lane(m,p,device(m,p,300.15,3),v[j],out+j);
    }
    for (int j=0;j<256;j++) m->batch(batch,WIDTH,&params,0.,flags,trial->jac);
    pthread_barrier_wait(trial->barrier);
    trial->start=now();
    for (int j=0;j<REPEATS;j++) m->batch(batch,WIDTH,&params,0.,flags,trial->jac);
    trial->end=now();
    for (int j=0;j<WIDTH;j++) {
        assert(batch[j].ret==(trial->jac && !ordinary ? RET_JAC_RESIDENT : 0) && isfinite(out[j].y[4]));
        free(batch[j].inst);
    }
    return NULL;
}

static double timed(const Model *m,int threads,bool jac,const int *cpus) {
    pthread_barrier_t barrier;
    if (pthread_barrier_init(&barrier,NULL,threads)) abort();
    pthread_t workers[8];
    Trial trials[8];
    for (int t=0;t<threads;t++) {
        trials[t]=(Trial){.model=m,.barrier=&barrier,.jac=jac,.cpu=cpus[t]};
        if (pthread_create(workers+t,NULL,time_worker,trials+t)) abort();
    }
    double start=INFINITY,end=0.;
    for (int t=0;t<threads;t++) {
        if (pthread_join(workers[t],NULL)) abort();
        start=fmin(start,trials[t].start);
        end=fmax(end,trials[t].end);
    }
    pthread_barrier_destroy(&barrier);
    return (end-start)/(REPEATS*WIDTH*threads);
}

static int compare(const void *pa,const void *pb) {
    double a=*(const double *)pa, b=*(const double *)pb;
    return (a>b)-(a<b);
}

int main(int argc,char **argv) {
    bool check=false,glibc=false,ok=true,planar=false,timing_only=false,single_thread=false;
    int cpus[8];
    for (int i=0;i<8;i++) cpus[i]=-1;
    for (int i=4;i<argc;i++) {
        if (!strcmp(argv[i],"--check")) check=true;
        else if (!strcmp(argv[i],"--planar")) planar=true;
        else if (!strcmp(argv[i],"--ordinary")) ordinary=true;
        else if (!strcmp(argv[i],"--timing-only")) timing_only=true;
        else if (!strcmp(argv[i],"--single")) single_thread=true;
        else if (!strcmp(argv[i],"--glibc")) glibc=true;
#ifdef __linux__
        else if (!strcmp(argv[i],"--pin")) {
            cpu_set_t set;
            if (sched_getaffinity(0,sizeof set,&set)) return 2;
            int n=0;
            for (int cpu=0;cpu<CPU_SETSIZE && n<8;cpu++)
                if (CPU_ISSET(cpu,&set)) cpus[n++]=cpu;
            if (n<8) {
                fputs("--pin needs at least eight available CPUs\n",stderr);
                return 2;
            }
        }
#endif
        else return 2;
    }
    if (argc<4 || (timing_only && check) || (ordinary && !check)) {
        fprintf(stderr,"usage: %s reference.osdi candidate.osdi sky130-models [--check [--ordinary]|--timing-only] [--planar] [--single] [--glibc] [--pin]\n",argv[0]);
        return 2;
    }
    Model m[]={load(argv[1],argv[3],planar),load(argv[2],argv[3],planar)};
    printf("rbodyMod=%d\n",!planar);
    for (int jac=0;jac<2;jac++) {
        puts(jac ? "Jacobian" : "Residual");
        for (int limit=0;!timing_only && limit<2;limit++) {
            // Cross-build tolerance only applies to the two 1T runs.
            // Every other run must reproduce its own binary's 1T bytes.
            Result *single[2];
            for (int i=0;i<2;i++) {
                single[i]=calloc(TOTAL,sizeof *single[i]);
                printf("%s ",argv[i+1]);
                ok &= verify(m+i,1,single[i],single[0],limit,jac,glibc && i);
                for (int t=4;!single_thread && t<=8;t*=2) {
                    Result *actual=calloc(TOTAL,sizeof *actual);
                    printf("%s ",argv[i+1]);
                    ok &= verify(m+i,t,actual,single[i],limit,jac,false);
                    free(actual);
                }
            }
            free(single[0]);
            free(single[1]);
        }
        if (check || !ok) continue;
        for (int t=1;t<=(single_thread ? 1 : 8);t=t==1 ? 4 : t*2) {
            double seconds[2][SAMPLES];
            for (int k=0;k<SAMPLES;k++) for (int j=0;j<2;j++) {
                int i=j^(k&1);
                seconds[i][k]=timed(m+i,t,jac,cpus);
            }
            for (int i=0;i<2;i++) {
                qsort(seconds[i],SAMPLES,sizeof(double),compare);
                printf("%s %dT %.2f ns/device, %.3f Mdevice/s\n",argv[i+1],t,
                       1e9*seconds[i][SAMPLES/2],1e-6/seconds[i][SAMPLES/2]);
            }
            printf("median AX speedup %.3fx (%d x %d batches of %d forced misses per thread)\n",
                   seconds[0][SAMPLES/2]/seconds[1][SAMPLES/2],SAMPLES,REPEATS,WIDTH);
        }
    }
    for (int i=0;i<2;i++) {
        free(m[i].card[0]);
        free(m[i].card[1]);
        dlclose(m[i].lib);
    }
    return ok ? 0 : 1;
}
