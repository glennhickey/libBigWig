#include "bigWig.h"
#include <stdio.h>
#include <inttypes.h>
#include <stdlib.h>
int main() {
    if(bwInit(1<<17) != 0) { fprintf(stderr,"bwInit failed\n"); return 1; }
    bigWigFile_t *fp = bwOpen("/tmp/test64.bw", NULL, "w");
    if(!fp || bwCreateHdr(fp, 0)) { fprintf(stderr,"open/hdr failed\n"); return 1; }
    const char *chroms[] = {"uni"};
    uint64_t lens[] = {50000000000ULL};
    fp->cl = bwCreateChromList(chroms, lens, 1);
    if(!fp->cl || bwWriteHdr(fp)) { fprintf(stderr,"chromlist/hdr failed\n"); return 1; }
    const char *c[] = {"uni","uni","uni"};
    uint64_t starts[] = {40000000000ULL, 40000001000ULL, 45000000000ULL};
    uint64_t ends[]   = {40000001000ULL, 40000002000ULL, 45000001000ULL};
    float vals[]      = {3.5f, 7.0f, 2.0f};
    if(bwAddIntervals(fp, c, starts, ends, vals, 3)) { fprintf(stderr,"add failed\n"); return 1; }
    bwClose(fp);
    fp = bwOpen("/tmp/test64.bw", NULL, "r");
    if(!fp) { fprintf(stderr,"reopen failed\n"); return 1; }
    bwOverlappingIntervals_t *iv = bwGetOverlappingIntervals(fp, "uni", 39999999000ULL, 40000003000ULL);
    if(!iv) { fprintf(stderr,"overlap NULL\n"); return 1; }
    printf("read %"PRIu32" intervals over [39999999000,40000003000):\n", iv->l);
    for(uint32_t i=0;i<iv->l;i++) printf("  [%"PRIu64",%"PRIu64") = %g\n", iv->start[i], iv->end[i], iv->value[i]);
    int ok = (iv->l>=2 && iv->start[0]==40000000000ULL && iv->end[0]==40000001000ULL && iv->value[0]==3.5f
              && iv->start[1]==40000001000ULL && iv->end[1]==40000002000ULL && iv->value[1]==7.0f);
    bwDestroyOverlappingIntervals(iv);
    double *s = bwStatsFromFull(fp, "uni", 40000000000ULL, 40000001000ULL, 1, sum);
    if(!s) { fprintf(stderr,"stats NULL\n"); return 1; }
    printf("bwStats(sum) over [40e9,40e9+1000) = %g (expect ~3500)\n", s[0]);
    int ok2 = (s[0] > 3499.0 && s[0] < 3501.0);
    free(s); bwClose(fp); bwCleanup();
    if(ok && ok2) { printf("PASS: >2^32 round-trip + bwStats(sum) OK\n"); return 0; }
    printf("FAIL: ok=%d ok2=%d\n", ok, ok2); return 1;
}
