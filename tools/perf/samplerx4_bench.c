// Cost of the AVX2 Gaussian sampler (avx2/src/samplerx4.c, included via
// -DSAMPLERX4): one call of sample_gauss_N_4x (4 x 256 samples), and its CDT
// step alone (NUM_GAUSSIANS vectors of 4 samples). -DORIG for the 16-bit CDT.
// Built by tools/perf/bench_sampler.sh.
#include "cycles.h"
#include SAMPLERX4
#include <stdio.h>

#define REP 2000
int main(void) {
  static ALIGNED_INT64(NUM_GAUSSIANS * 4) r, hi;
  static uint8_t seed[CRHBYTES], signs[4][N / 8 + 8];
#ifdef ORIG
  static uint64_t out[4][N + 8];
#else
  static fp96_76 out[4][N + 8];
#endif
  fp96_76 sqsum;
  uint64_t t, x = 88172645463325252ULL;
  const char *unit = cycles_init();
  for (int i = 0; i < CRHBYTES; i++)
    seed[i] = (uint8_t)(3 * i + 1);

  t = now();
  for (int rep = 0; rep < REP; rep++) {
    sqsum.limb48[0] = sqsum.limb48[1] = 0;
    sample_gauss_N_4x(out[0], out[1], out[2], out[3], signs[0], signs[1], signs[2], signs[3], &sqsum, seed,
                      (uint16_t)(4 * rep), (uint16_t)(4 * rep + 1), (uint16_t)(4 * rep + 2),
                      (uint16_t)(4 * rep + 3), N, N, N, N);
  }
  double call = (double)(now() - t) / REP;

  double cdt = 0;
  for (int rep = 0; rep < REP; rep++) {
    for (int i = 0; i < NUM_GAUSSIANS * 4; i++) {
      x ^= x << 13, x ^= x >> 7, x ^= x << 17;
#ifdef ORIG
      r.coeffs[i] = (int64_t)(((x & 0xffff) << 32) | (x & 0xffff)); // duplicated 16-bit randomness
#else
      r.coeffs[i] = (int64_t)x;
      hi.coeffs[i] = (int64_t)((x * 0x9E3779B97F4A7C15ULL) >> 45);
#endif
    }
    t = now();
#ifdef ORIG
    sample_gauss16_x4(r.vec);
#else
    sample_gauss83_x4(r.vec, hi.vec);
#endif
    cdt += (double)(now() - t);
  }
  cdt /= REP;
  printf("  sample_gauss_N_4x %.0f %s per call (%.1f per output sample); CDT step %.0f per call,"
         " %.1f per vector of 4, %.1f per sample (%d vectors)\n",
         call, unit, call / (4 * N), cdt, cdt / NUM_GAUSSIANS, cdt / (4 * NUM_GAUSSIANS), NUM_GAUSSIANS);
  (void)hi;
  return 0;
}
