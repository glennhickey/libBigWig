#include "bigWig.h"
#include <stdio.h>
#include <inttypes.h>
#include <stdlib.h>
#include <math.h>
#define NC 3
static int feq(double a, double b){ return fabs(a-b) < 1e-3; }
int main(void) {
    if(bwInit(1<<17)){ fprintf(stderr,"bwInit\n"); return 1; }
    bigWigFile_t *fp = bwOpen("/tmp/test64_vec.bw", NULL, "w");
    if(!fp || bwCreateHdrVec(fp, 0, NC)){ fprintf(stderr,"open/hdrVec\n"); return 1; }
    const char *chroms[] = {"uni0"}; uint64_t lens[] = {50000000000ULL};
    fp->cl = bwCreateChromList(chroms, lens, 1);
    if(!fp->cl || bwWriteHdr(fp)){ fprintf(stderr,"chromlist/hdr\n"); return 1; }
    const char *c[] = {"uni0","uni0","uni0"};
    uint64_t s[] = {40000000000ULL, 40000001000ULL, 45000000000ULL};
    uint64_t e[] = {40000001000ULL, 40000002000ULL, 45000001000ULL};
    float v[] = {1,2,3, 4,5,6, 7,8,9};
    if(bwAddIntervalsVec(fp, c, s, e, v, 3)){ fprintf(stderr,"addVec\n"); return 1; }
    bwClose(fp);

    fp = bwOpen("/tmp/test64_vec.bw", NULL, "r");
    if(!fp){ fprintf(stderr,"reopen\n"); return 1; }
    printf("vecN=%u (expect 3)\n", fp->vecN);
    int ok = (fp->vecN == NC);
    bwOverlappingIntervalsVec_t *iv = bwGetOverlappingIntervalsVec(fp, "uni0", 39999999000ULL, 40000003000ULL);
    if(!iv){ fprintf(stderr,"getVec NULL\n"); return 1; }
    printf("read l=%" PRIu64 " N=%u\n", iv->l, iv->N);
    for(uint64_t i=0;i<iv->l;i++)
        printf("  [%" PRIu64 ",%" PRIu64 ") = (%g,%g,%g)\n", iv->start[i], iv->end[i],
               iv->value[i*NC+0], iv->value[i*NC+1], iv->value[i*NC+2]);
    ok = ok && iv->l==2;
    ok = ok && iv->start[0]==40000000000ULL && iv->end[0]==40000001000ULL && iv->value[0]==1 && iv->value[1]==2 && iv->value[2]==3;
    ok = ok && iv->start[1]==40000001000ULL && iv->end[1]==40000002000ULL && iv->value[3]==4 && iv->value[4]==5 && iv->value[5]==6;
    bwDestroyOverlappingIntervalsVec(iv);

    double out[NC]; int ok2 = 1;
    bwStatsVec(fp, "uni0", 40000000000ULL, 40000001000ULL, 1, sum, out);
    printf("sum[40e9,+1000) = (%g,%g,%g) expect (1000,2000,3000)\n", out[0],out[1],out[2]);
    ok2 = ok2 && feq(out[0],1000) && feq(out[1],2000) && feq(out[2],3000);
    bwStatsVec(fp, "uni0", 40000000000ULL, 40000002000ULL, 1, sum, out);
    printf("sum[40e9,+2000) = (%g,%g,%g) expect (5000,7000,9000)\n", out[0],out[1],out[2]);
    ok2 = ok2 && feq(out[0],5000) && feq(out[1],7000) && feq(out[2],9000);
    out[0]=out[1]=out[2]=-1;
    bwStatsVec(fp, "uni0", 10000000000ULL, 10000001000ULL, 1, sum, out);
    printf("sum[10e9,+1000) uncovered = (%g,%g,%g) expect (0,0,0)\n", out[0],out[1],out[2]);
    ok2 = ok2 && feq(out[0],0) && feq(out[1],0) && feq(out[2],0);

    bwClose(fp); bwCleanup();
    if(!(ok && ok2)){ printf("FAIL data path: ok=%d ok2=%d\n", ok, ok2); return 1; }
    printf("[data path OK]\n");

    // ===== ZOOM: contiguous run, 10 zoom levels; coarse query must hit a zoom level =====
    int okz = 1;
    {
        if(bwInit(1<<17)){ fprintf(stderr,"bwInit z\n"); return 1; }
        bigWigFile_t *zf = bwOpen("/tmp/test64_vec_zoom.bw", NULL, "w");
        if(!zf || bwCreateHdrVec(zf, 10, NC)){ fprintf(stderr,"open/hdr z\n"); return 1; }
        const char *zc1[] = {"uni0"}; uint64_t zl[] = {50000000000ULL};
        zf->cl = bwCreateChromList(zc1, zl, 1);
        if(!zf->cl || bwWriteHdr(zf)){ fprintf(stderr,"hdr z\n"); return 1; }
        uint64_t ZBASE=40000000000ULL, ZW=100, ZNI=100000;
        const char **zc=malloc(ZNI*sizeof(char*));
        uint64_t *zs=malloc(ZNI*sizeof(uint64_t)), *ze=malloc(ZNI*sizeof(uint64_t));
        float *zv=malloc(ZNI*NC*sizeof(float));
        for(uint64_t i=0;i<ZNI;i++){ zc[i]="uni0"; zs[i]=ZBASE+i*ZW; ze[i]=zs[i]+ZW; zv[i*NC]=1; zv[i*NC+1]=2; zv[i*NC+2]=3; }
        if(bwAddIntervalsVec(zf, zc, zs, ze, zv, ZNI)){ fprintf(stderr,"addVec z\n"); return 1; }
        bwClose(zf); free(zc); free(zs); free(ze); free(zv);
        zf = bwOpen("/tmp/test64_vec_zoom.bw", NULL, "r");
        if(!zf){ fprintf(stderr,"reopen z\n"); return 1; }
        printf("[zoom] nLevels=%u\n", zf->hdr->nLevels);
        double zo[NC];
        // width-50M margin query contains all data records (scalar=1) -> totals (1e7,2e7,3e7)
        bwStatsVec(zf, "uni0", ZBASE-20000000ULL, ZBASE+30000000ULL, 1, sum, zo);
        printf("[zoom] coarse sum = (%g,%g,%g) expect (1e7,2e7,3e7)\n", zo[0],zo[1],zo[2]);
        okz = okz && fabs(zo[0]-1e7)<1e7*2e-3 && fabs(zo[1]-2e7)<2e7*2e-3 && fabs(zo[2]-3e7)<3e7*2e-3;
        zo[0]=zo[1]=zo[2]=-1;
        bwStatsVec(zf, "uni0", 10000000000ULL, 10050000000ULL, 1, sum, zo);
        printf("[zoom] uncovered = (%g,%g,%g) expect (0,0,0)\n", zo[0],zo[1],zo[2]);
        okz = okz && feq(zo[0],0)&&feq(zo[1],0)&&feq(zo[2],0);
        bwClose(zf); bwCleanup();
    }

    // ===== DEEP: 1,000,000 vector intervals -> multi-level zoom twig tree =====
    int okd = 1;
    {
        if(bwInit(1<<17)){ fprintf(stderr,"bwInit d\n"); return 1; }
        bigWigFile_t *df = bwOpen("/tmp/test64_vec_deep.bw", NULL, "w");
        if(!df || bwCreateHdrVec(df, 10, NC)){ fprintf(stderr,"open/hdr d\n"); return 1; }
        const char *dc1[] = {"uni0"}; uint64_t dl[] = {50000000000ULL};
        df->cl = bwCreateChromList(dc1, dl, 1);
        if(!df->cl || bwWriteHdr(df)){ fprintf(stderr,"hdr d\n"); return 1; }
        uint64_t DBASE=40000000000ULL, DW=64, DNI=1000000;
        const char **dc=malloc(DNI*sizeof(char*));
        uint64_t *ds=malloc(DNI*sizeof(uint64_t)), *de=malloc(DNI*sizeof(uint64_t));
        float *dv=malloc((size_t)DNI*NC*sizeof(float));
        for(uint64_t i=0;i<DNI;i++){ dc[i]="uni0"; ds[i]=DBASE+i*DW; de[i]=ds[i]+DW; dv[i*NC]=1; dv[i*NC+1]=2; dv[i*NC+2]=3; }
        if(bwAddIntervalsVec(df, dc, ds, de, dv, DNI)){ fprintf(stderr,"addVec d\n"); return 1; }
        bwClose(df); free(dc); free(ds); free(de); free(dv);
        df = bwOpen("/tmp/test64_vec_deep.bw", NULL, "r");
        if(!df){ fprintf(stderr,"reopen d\n"); return 1; }
        double donum[NC], t0=(double)DNI*DW*1, t1=(double)DNI*DW*2, t2=(double)DNI*DW*3;
        // coarse query (width 164M, margins contain the edge bins -> scalar=1) -> (64M,128M,192M)
        bwStatsVec(df, "uni0", DBASE-50000000ULL, DBASE+114000000ULL, 1, sum, donum);
        printf("[deep] coarse sum = (%g,%g,%g) expect (%g,%g,%g)\n", donum[0],donum[1],donum[2], t0,t1,t2);
        okd = okd && fabs(donum[0]-t0)<t0*2e-3 && fabs(donum[1]-t1)<t1*2e-3 && fabs(donum[2]-t2)<t2*2e-3;
        // mid-range bin fully inside the contiguous data (uniform -> exact): 10M cols -> (1e7,2e7,3e7)
        bwStatsVec(df, "uni0", DBASE+10000000ULL, DBASE+20000000ULL, 1, sum, donum);
        printf("[deep] mid sum = (%g,%g,%g) expect ~(1e7,2e7,3e7)\n", donum[0],donum[1],donum[2]);
        okd = okd && fabs(donum[0]-1e7)<1e7*3e-3 && fabs(donum[1]-2e7)<2e7*3e-3 && fabs(donum[2]-3e7)<3e7*3e-3;
        bwClose(df); bwCleanup();
    }

    if(ok && ok2 && okz && okd){ printf("PASS: vector data + zoom OK\n"); return 0; }
    printf("FAIL: ok=%d ok2=%d okz=%d okd=%d\n", ok, ok2, okz, okd); return 1;
}
