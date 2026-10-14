/* Prints x and w = fixpoint_newton_invsqrt_scaled(x) (fp96_76 limbs) for random
   x = ||g||^2 in [(d+2)/4, 2(d+2)]; checked by newton_check.py with exact
   arithmetic. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include "fixpoint.h"
#include "params.h"
#ifdef HAETAE_N
#define DIM ((HAETAE_K + HAETAE_L) * HAETAE_N + 2)
#else
#define DIM ((K + L) * N + 2)
#endif
static uint64_t st = 0x2545F4914F6CDD1DULL;
static uint64_t xr(void) { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return st; }
int main(int argc, char **argv) {
  int n = argc > 1 ? atoi(argv[1]) : 40000;
  printf("%d %d\n", INVSQRT_SHIFT, DIM);
  for (int t = 0; t < n; t++) {
    /* x in [DIM/4, 2 DIM] with 76 fractional bits */
    double u = (double)(xr() >> 11) / 9007199254740992.0;
    double v = DIM / 4.0 + u * (2.0 * DIM - DIM / 4.0);
    fp96_76 x, w;
    uint64_t ip = (uint64_t)v;
    x.limb48[1] = (ip << 28) | (xr() >> 36);       /* integer part and 28 fraction bits */
    x.limb48[0] = xr() & ((1ULL << 48) - 1);
    fixpoint_newton_invsqrt_scaled(&w, &x);
    printf("%llu %llu %llu %llu\n", (unsigned long long)x.limb48[1], (unsigned long long)x.limb48[0],
           (unsigned long long)w.limb48[1], (unsigned long long)w.limb48[0]);
  }
  return 0;
}
