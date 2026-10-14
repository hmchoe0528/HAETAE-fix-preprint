/* Reproduces the tie issue of the key-generation singular value.
   For deterministic secrets drawn as in key generation (polyvecmk_expand_S with
   seed = little-endian t, counter 0), it compares
     lib   = polyvecmk_sk_singular_value(s1, s2)   (library code), and
     fixed = the same computation, but with weight N mod TAU given to exactly one
             minimal entry among the N/TAU+1 largest slot values.
   It prints every key where the two differ, and whether the key passes the
   library check but would be rejected with the fixed selection.
   Build against the reference tree (v1.1.2 or v1.2.0), e.g.
     clang -O2 -DHAETAE_CONFIG_MODE=HAETAE_MODE3 -I<tree>/include <tree>/src/*.c sv_tie_repro.c */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "fft.h"
#include "params.h"
#include "polyvec.h"
#ifndef HAETAE_SV_MARGIN
#define HAETAE_SV_MARGIN 0
#endif

static void cswap_minmax(int32_t *x, int32_t *y) { if (*x > *y) { int32_t t = *x; *x = *y; *y = t; } }

static int64_t sv_fixed(const polyvecm *s1, const polyveck *s2, int *ntie) {
  complex_fp32_16 in[FFT_N];
  int64_t s64[HAETAE_N] = {0};
  int32_t sum[HAETAE_N], best[HAETAE_N / HAETAE_TAU + 1];
  const int T = HAETAE_N / HAETAE_TAU + 1;
  for (int i = 0; i < HAETAE_M + HAETAE_K; i++) {
    memset(in, 0, sizeof in);
    fft_init_and_bitrev(in, i < HAETAE_M ? &s1->vec[i] : &s2->vec[i - HAETAE_M]);
    fft(in);
    for (int j = 0; j < HAETAE_N; j++)
      s64[j] += (((int64_t)in[j].real * in[j].real + (1 << 15)) >> 16) +
                (((int64_t)in[j].imag * in[j].imag + (1 << 15)) >> 16);
  }
  for (int j = 0; j < HAETAE_N; j++) sum[j] = (int32_t)s64[j];
  for (int i = 0; i < T; i++) best[i] = sum[i];
  for (int i = T; i < HAETAE_N; i++) for (int j = 0; j < T; j++) cswap_minmax(&sum[i], &best[j]);
  int32_t mn = best[0];
  for (int i = 1; i < T; i++) if (best[i] < mn) mn = best[i];
  int used = 0; int64_t res = 0; *ntie = 0;
  for (int i = 0; i < T; i++) {
    *ntie += (best[i] == mn);
    int ismin = (best[i] == mn) && !used;
    if (ismin) used = 1;
    res += (int64_t)((best[i] + 0x10200) >> 10) * (ismin ? HAETAE_N % HAETAE_TAU : HAETAE_TAU);
  }
  return (res + (1 << 5)) >> 6;
}

int main(int argc, char **argv) {
  long trials = argc > 1 ? atol(argv[1]) : 200000;
  const double thr = HAETAE_GAMMA * HAETAE_GAMMA * HAETAE_N - HAETAE_SV_MARGIN;
  uint8_t seed[HAETAE_CRHBYTES] = {0};
  polyvecm s1; polyveck s2;
  long ndiff = 0, nflip = 0;
  for (long t = 0; t < trials; t++) {
    memcpy(seed, &t, sizeof t);
    polyvecmk_expand_S(&s1, &s2, seed, 0);
    int ntie;
    int64_t lib = polyvecmk_sk_singular_value(&s1, &s2);
    int64_t fix = sv_fixed(&s1, &s2, &ntie);
    if (lib != fix) {
      ndiff++;
      int flip = (lib <= thr) && (fix > thr);
      nflip += flip;
      if (ndiff <= 10)
        printf("t=%ld: lib=%lld fixed=%lld (entries equal to the minimum: %d)%s\n", t,
               (long long)lib, (long long)fix, ntie,
               flip ? "  <- passes the check only because of the tie" : "");
    }
  }
  printf("TAU=%d, threshold=%.0f: %ld of %ld keys differ, %ld pass only because of the tie\n",
         HAETAE_TAU, thr, ndiff, trials, nflip);
  return 0;
}
