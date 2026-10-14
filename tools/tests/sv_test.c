/* Prints the key-generation singular value for deterministic secrets, including
   out-of-range coefficients that make slots saturate. Built once against the
   reference tree and once against the AVX2 tree; the outputs must be equal. */
#include <stdio.h>
#include <stdint.h>
#include "params.h"
#include "polyvec.h"
#ifdef REF_API
#define SV polyvecmk_sk_singular_value
#define NN HAETAE_N
#define MM HAETAE_M
#define KK HAETAE_K
#else
#define SV polyvecmk_sqsing_value
#define NN N
#define MM M
#define KK K
#endif
static uint64_t st = 88172645463325252ULL;
static uint64_t xr(void) { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return st; }
int main(void) {
  polyvecm s1; polyveck s2;
  for (int t = 0; t < 3000; t++) {
    int amp = t < 1000 ? 1 : (t < 2000 ? 2 : (int)(xr() % 400) + 1);
    for (int i = 0; i < MM; i++) for (int j = 0; j < NN; j++)
      s1.vec[i].coeffs[j] = (int32_t)(xr() % (2 * amp + 1)) - amp;
    for (int i = 0; i < KK; i++) for (int j = 0; j < NN; j++)
      s2.vec[i].coeffs[j] = (int32_t)(xr() % (2 * amp + 1)) - amp;
    printf("%lld\n", (long long)SV(&s1, &s2));
  }
  return 0;
}
