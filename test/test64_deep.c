#include "bigWig.h"
#include <stdio.h>
#include <inttypes.h>
#include <stdlib.h>
#include <math.h>
#define N 1000000ULL
int main() {
    if(bwInit(1<<17) != 0) return 1;
    bigWigFile_t *fp = bwOpen("/tmp/test64deep.bw", NULL, "w");
    if(!fp || bwCreateHdr(fp, 10)) return 1;
    const char *chroms[] = {"uni"}; uint64_t lens[] = {50000000000ULL};
    fp->cl = bwCreateChromList(chroms, lens, 1);
    if(!fp->cl || bwWriteHdr(fp)) return 1;
    const char **c = malloc(sizeof(char*)*N);
    uint64_t *starts = malloc(sizeof(uint64_t)*N), *ends = malloc(sizeof(uint64_t)*N);
    float *vals = malloc(sizeof(float)*N);
    uint64_t b = 40000000000ULL;
    for(uint64_t i=0;i<N;i++){ c[i]="uni"; starts[i]=b+i*10; ends[i]=b+i*10+10; vals[i]=1.0f; }
    if(bwAddIntervals(fp, c, starts, ends, vals, N)) { fprintf(stderr,"add failed\n"); return 1; }
    bwClose(fp);
    fprintf(stderr,"[deep write OK -- %llu intervals at >2^32]\n",(unsigned long long)N);
    free(c); free(starts); free(ends); free(vals);
    fp = bwOpen("/tmp/test64deep.bw", NULL, "r");
    if(!fp) return 1;
    bwOverlappingIntervals_t *iv = bwGetOverlappingIntervals(fp, "uni", b+1000000ULL, b+1000050ULL);
    printf("data root isLeaf=%d (0=>TWIG)  mid-range base intervals: %"PRIu64"\n", fp->idx?fp->idx->root->isLeaf:-1, iv?(uint64_t)iv->l:0);  //64-bit fork (H2): iv->l is u64
    int ok = (iv && iv->l==5 && iv->value[0]==1.0f && iv->start[0]>=b+1000000ULL); if(iv) bwDestroyOverlappingIntervals(iv);
    double expect = (double)N*10.0;
    double *sf = bwStatsFromFull(fp, "uni", b, b+N*10, 1, sum);
    printf("bwStatsFromFull(sum) full data = %g (expect %g)\n", sf?sf[0]:NAN, expect);
    int okF = (sf && sf[0]>expect*0.999 && sf[0]<expect*1.001); free(sf);
    // zoom leaf-level (coarse): sum over a query coarse enough to pick the top zoom level
    double *s4 = bwStats(fp, "uni", b, b+100000000ULL, 1, sum);
    printf("bwStats(sum) coarse zoom = %g (expect %g), idx-top loaded\n", s4?s4[0]:NAN, expect);
    int ok4 = (s4 && s4[0]>expect*0.99 && s4[0]<expect*1.01); free(s4);
    // zoom twig level-0: sum / mean / coverage over [b,b+64000) (640bp/bin -> level 0, a TWIG tree)
    uint32_t NB=100; double *s3 = bwStats(fp, "uni", b, b+64000ULL, NB, sum);
    double s3sum=0; int s3ok=(s3!=NULL); for(uint32_t k=0;k<NB&&s3;k++){ if(isnan(s3[k]))s3ok=0; else s3sum+=s3[k]; }
    int z0 = fp->hdr->zoomHdrs->idx[0] ? (fp->hdr->zoomHdrs->idx[0]->root->isLeaf==0) : -1;
    printf("zoom L0 sum [b,b+64000)/100 = %g (expect 64000), idx[0] twig=%d\n", s3sum, z0);
    int ok3 = (s3ok && s3sum>63900 && s3sum<64100); free(s3);
    double *sm = bwStats(fp, "uni", b, b+64000ULL, 1, mean);
    double *sc = bwStats(fp, "uni", b, b+64000ULL, 1, coverage);
    printf("zoom L0 mean = %g (expect 1.0)  coverage = %g (expect 1.0)\n", sm?sm[0]:NAN, sc?sc[0]:NAN);
    int okm = (sm && sm[0]>0.99 && sm[0]<1.01); int okc = (sc && sc[0]>0.99 && sc[0]<1.01);
    free(sm); free(sc);
    bwClose(fp); bwCleanup();
    if(ok&&okF&&ok4&&ok3&&okm&&okc){ printf("PASS: deep 64-bit tree (data+zoom twig; sum/mean/cov) OK\n"); return 0; }
    printf("FAIL: ok=%d okF=%d ok4=%d ok3=%d okm=%d okc=%d\n", ok,okF,ok4,ok3,okm,okc); return 1;
}
