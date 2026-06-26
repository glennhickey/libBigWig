// 64-bit fork regression test for the paths the bedGraph-only gate (test64.c/test64_deep.c)
// never exercised: multi-chromosome chrom-list read (B1), varStep writers (B2),
// bedGraph append (B3), multi-block fixedStep coordinates (B4), and the zoom blockSum
// zero-but-covered guard (H3). All data is written at >2^32 coordinates.
#include "bigWig.h"
#include <stdio.h>
#include <inttypes.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define ADD_N 500       // chrA bedGraph add region (value 0 -> H3)
#define APP_N 500       // chrA bedGraph append region (value 2)
#define FS_N  12000     // chrC fixedStep: bufSize 32768 / 4B ~= 8183 rec/block, so this spans a block boundary (B4)

static int fail = 0;
#define CHECK(cond, msg) do { if(!(cond)) { printf("  FAIL: %s\n", (msg)); fail=1; } } while(0)

int main() {
    if(bwInit(1<<17) != 0) { fprintf(stderr,"bwInit failed\n"); return 1; }
    bigWigFile_t *fp = bwOpen("/tmp/test64_multi.bw", NULL, "w");
    if(!fp || bwCreateHdr(fp, 10)) { fprintf(stderr,"open/hdr failed\n"); return 1; }

    // 4 chroms (names pre-sorted so chromId == array index); three >2^32, one <2^32.
    const char *chroms[] = {"chrA","chrB","chrC","chrD"};
    uint64_t lens[]      = {60000000000ULL, 55000000000ULL, 50000000000ULL, 250000000ULL};
    fp->cl = bwCreateChromList(chroms, lens, 4);
    if(!fp->cl || bwWriteHdr(fp)) { fprintf(stderr,"chromlist/hdr failed\n"); return 1; }

    // ---- chrA: bedGraph via bwAddIntervals + bwAppendIntervals (B3), at >2^32 ----
    // add region:    500 records value 0.0 over [A, A+50000)            (covered-but-zero -> H3)
    // append region: 500 records value 2.0 over [A+1000000, A+1050000)  (1Mb away so no zoom bin straddles)
    uint64_t A = 40000000000ULL;
    const char **ca = malloc(sizeof(char*)*ADD_N);
    uint64_t *sa = malloc(sizeof(uint64_t)*ADD_N), *ea = malloc(sizeof(uint64_t)*ADD_N);
    float *va = malloc(sizeof(float)*ADD_N);
    for(int i=0;i<ADD_N;i++){ ca[i]="chrA"; sa[i]=A+(uint64_t)i*100; ea[i]=sa[i]+100; va[i]=0.0f; }
    if(bwAddIntervals(fp, ca, sa, ea, va, ADD_N)) { fprintf(stderr,"chrA add failed\n"); return 1; }
    uint64_t *sp = malloc(sizeof(uint64_t)*APP_N), *ep = malloc(sizeof(uint64_t)*APP_N);
    float *vp = malloc(sizeof(float)*APP_N);
    for(int i=0;i<APP_N;i++){ sp[i]=A+1000000+(uint64_t)i*100; ep[i]=sp[i]+100; vp[i]=2.0f; }
    if(bwAppendIntervals(fp, sp, ep, vp, APP_N)) { fprintf(stderr,"chrA append failed\n"); return 1; }

    // ---- chrB: varStep via bwAddIntervalSpans + bwAppendIntervalSpans (B2), at >2^32 ----
    uint64_t B = 30000000000ULL;
    uint64_t bs1[] = {B, B+100, B+200};
    float    bv1[] = {10.0f, 20.0f, 30.0f};
    if(bwAddIntervalSpans(fp, "chrB", bs1, 50, bv1, 3)) { fprintf(stderr,"chrB add failed\n"); return 1; }
    uint64_t bs2[] = {B+300, B+400};
    float    bv2[] = {40.0f, 50.0f};
    if(bwAppendIntervalSpans(fp, bs2, bv2, 2)) { fprintf(stderr,"chrB append failed\n"); return 1; }

    // ---- chrC: fixedStep via bwAddIntervalSpanSteps + bwAppendIntervalSpanSteps (B4), >2^32, multi-block ----
    // span 10, step 10 -> contiguous record i at C+i*10. Add forces a flush near rec 8183.
    uint64_t C = 20000000000ULL;
    float *fv = malloc(sizeof(float)*FS_N);
    for(int i=0;i<FS_N;i++) fv[i]=1.0f;
    if(bwAddIntervalSpanSteps(fp, "chrC", C, 10, 10, fv, 9000)) { fprintf(stderr,"chrC add failed\n"); return 1; }
    if(bwAppendIntervalSpanSteps(fp, fv, FS_N-9000)) { fprintf(stderr,"chrC append failed\n"); return 1; }

    // ---- chrD: small <2^32 bedGraph (4th chrom forces a multi-chrom chrom-list read -> B1) ----
    const char *cd[] = {"chrD","chrD"};
    uint64_t sd[] = {1000, 5000}, ed[] = {2000, 6000};
    float vd[] = {99.0f, 88.0f};
    if(bwAddIntervals(fp, cd, sd, ed, vd, 2)) { fprintf(stderr,"chrD add failed\n"); return 1; }

    bwClose(fp);
    fprintf(stderr, "[multi write OK]\n");
    free(ca); free(sa); free(ea); free(va); free(sp); free(ep); free(vp); free(fv);

    // ================= READ BACK =================
    fp = bwOpen("/tmp/test64_multi.bw", NULL, "r");
    if(!fp) { fprintf(stderr,"reopen failed\n"); return 1; }

    // B1: a 4-chrom list must read back EXACTLY (the under-alloc would corrupt these / overflow the heap).
    printf("chrom list: nKeys=%"PRId64"\n", fp->cl->nKeys);
    CHECK(fp->cl->nKeys==4, "B1: chrom count");
    CHECK(fp->cl->len[0]==60000000000ULL, "B1: chrA len (>2^32)");
    CHECK(fp->cl->len[1]==55000000000ULL, "B1: chrB len (>2^32)");
    CHECK(fp->cl->len[2]==50000000000ULL, "B1: chrC len (>2^32)");
    CHECK(fp->cl->len[3]==250000000ULL,   "B1: chrD len (<2^32)");

    // ---- chrA bedGraph exact round-trip (B3) ----
    bwOverlappingIntervals_t *iv = bwGetOverlappingIntervals(fp, "chrA", A, A+100);
    CHECK(iv && iv->l>=1 && iv->start[0]==A && iv->end[0]==A+100 && iv->value[0]==0.0f,
          "B3: chrA add record 0 (value 0)");
    if(iv) bwDestroyOverlappingIntervals(iv);
    iv = bwGetOverlappingIntervals(fp, "chrA", A+1000000, A+1000100);
    CHECK(iv && iv->l>=1 && iv->start[0]==A+1000000 && iv->end[0]==A+1000100 && iv->value[0]==2.0f,
          "B3: chrA append record 0 (value 2)");
    if(iv) bwDestroyOverlappingIntervals(iv);

    // ---- chrB varStep exact round-trip (B2): all 5 records; start>2^32 must not truncate, 12B stride ----
    iv = bwGetOverlappingIntervals(fp, "chrB", B, B+500);
    int b_ok = (iv && iv->l==5);
    uint64_t bexp[] = {B, B+100, B+200, B+300, B+400};
    float    vexp[] = {10,20,30,40,50};
    for(uint64_t i=0; iv && i<iv->l && i<5; i++)
        if(iv->start[i]!=bexp[i] || iv->end[i]!=bexp[i]+50 || iv->value[i]!=vexp[i]) b_ok=0;
    printf("chrB varStep: l=%"PRIu64" start0=%"PRIu64" (expect %"PRIu64")\n",
           iv?iv->l:0, (iv&&iv->l)?iv->start[0]:0, B);
    CHECK(b_ok, "B2: chrB varStep 5 records exact (>2^32 start, 12B stride)");
    if(iv) bwDestroyOverlappingIntervals(iv);

    // ---- chrC fixedStep multi-block exact coordinates (B4) ----
    // B4 inflates a block's end; the next block then starts too high, shifting every post-flush
    // record. Verify count + first/last record coords are exact (no inflation/shift survives).
    iv = bwGetOverlappingIntervals(fp, "chrC", C, C+(uint64_t)FS_N*10 + 1000);
    uint64_t last = (uint64_t)(FS_N-1)*10;
    int c_ok = (iv && iv->l==FS_N
                && iv->start[0]==C && iv->end[0]==C+10
                && iv->start[iv->l-1]==C+last && iv->end[iv->l-1]==C+last+10);
    printf("chrC fixedStep: l=%"PRIu64" (expect %d)  lastStart=%"PRIu64" (expect %"PRIu64")\n",
           iv?iv->l:0, FS_N, (iv&&iv->l)?iv->start[iv->l-1]:0, C+last);
    CHECK(c_ok, "B4: chrC fixedStep multi-block exact coords (no end inflation / record shift)");
    if(iv) bwDestroyOverlappingIntervals(iv);
    // probe across the ~rec-8183 block boundary: the B4 bug opens a coordinate gap there
    iv = bwGetOverlappingIntervals(fp, "chrC", C+81835, C+81845);
    CHECK(iv && iv->l>=1, "B4: chrC no coordinate gap at block boundary (~rec 8183)");
    if(iv) bwDestroyOverlappingIntervals(iv);

    // ---- chrD <2^32 bedGraph ----
    iv = bwGetOverlappingIntervals(fp, "chrD", 1000, 2000);
    CHECK(iv && iv->l>=1 && iv->start[0]==1000 && iv->end[0]==2000 && iv->value[0]==99.0f,
          "chrD record 0 (<2^32 chrom)");
    if(iv) bwDestroyOverlappingIntervals(iv);

    // ---- H3: covered-but-zero bin must be 0.0 (NOT NaN) via BOTH full and zoom ----
    double *z_full = bwStatsFromFull(fp, "chrA", A, A+50000, 1, sum);
    double *z_zoom = bwStats(fp, "chrA", A, A+50000, 1, sum);   // coarse 50kb bin -> routes to zoom
    printf("H3 value-0 region [A,A+50000): full=%g zoom=%g (expect 0, NOT nan)\n",
           z_full?z_full[0]:NAN, z_zoom?z_zoom[0]:NAN);
    CHECK(z_full && !isnan(z_full[0]) && fabs(z_full[0])<1e-6, "H3: value-0 region full path == 0");
    CHECK(z_zoom && !isnan(z_zoom[0]) && fabs(z_zoom[0])<1e-6, "H3: value-0 region zoom path == 0 (NOT NaN)");
    free(z_full); free(z_zoom);

    // covered non-zero bin == expected (value-2 region: 500 rec * 100 bp * 2.0 = 100000)
    double *nz = bwStats(fp, "chrA", A+1000000, A+1050000, 1, sum);
    printf("value-2 region sum=%g (expect ~100000)\n", nz?nz[0]:NAN);
    CHECK(nz && nz[0]>99000 && nz[0]<101000, "covered non-zero bin sum");
    free(nz);

    bwClose(fp); bwCleanup();
    if(!fail) { printf("PASS: 64-bit multi-chrom / varStep / fixedStep / append / H3 OK\n"); return 0; }
    printf("FAIL: see CHECK lines above\n"); return 1;
}
