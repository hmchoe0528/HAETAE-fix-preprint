/* Checks the AVX2 ceiling product and degree-10 exponential of avx2/src/samplerx4.c
   against exact 128-bit references, on edge cases and random inputs. */
#include "../../avx2/src/samplerx4.c"
#include <stdio.h>
static uint64_t st = 0x9E3779B97F4A7C15ULL;
static uint64_t xr(void) { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return st; }
static int64_t ceil_ref(int64_t a, uint64_t b) {
  __int128 p = (__int128)a * (__int128)b;
  return (int64_t)((p + (((__int128)1 << 48) - 1)) >> 48); /* floor shift = ceil after bias */
}
static uint64_t exp_ref(uint64_t x) {
  int64_t r = exp_coeffs[0];
  for (int k = 1; k < 11; k++) r = ceil_ref(r, x) + exp_coeffs[k];
  return (uint64_t)r;
}
int main(void) {
  long bad = 0, n = 0;
  /* products */
  for (long t = 0; t < 4000000; t++) {
    int64_t a[4]; uint64_t b[4];
    for (int l = 0; l < 4; l++) {
      int64_t mag = (int64_t)(xr() >> (15 + (xr() % 30)));
      a[l] = (xr() & 1) ? -mag : mag;
      b[l] = xr() >> 16;
      if (t < 16) { a[l] = (t & 1 ? -1 : 1) * ((int64_t)1 << (24 + l)) + (t >> 1) - 4; b[l] = ((uint64_t)1 << 48) - 1 - t; }
    }
    __m256i r = smulh48c_avx(_mm256_loadu_si256((__m256i *)a), _mm256_loadu_si256((__m256i *)b));
    int64_t o[4]; _mm256_storeu_si256((__m256i *)o, r);
    for (int l = 0; l < 4; l++, n++) if (o[l] != ceil_ref(a[l], b[l]) || o[l] != smulh48(a[l], b[l])) bad++;
  }
  printf("smulh48c_avx: %ld mismatches of %ld\n", bad, n);
  /* exponential on the input range [0, 333/512 * 2^48] */
  static ALIGNED_INT64(NUM_GAUSSIANS * 4) v;
  const uint64_t zmax = (uint64_t)((333.0 / 512.0) * 281474976710656.0);
  bad = 0; n = 0;
  for (long rep = 0; rep < 2000; rep++) {
    uint64_t in[NUM_GAUSSIANS * 4];
    for (int i = 0; i < NUM_GAUSSIANS * 4; i++) {
      in[i] = (rep == 0 && i < 8) ? (uint64_t[]){0, 1, 2, zmax, zmax - 1, zmax / 2, 1ULL << 47, 3}[i] : xr() % (zmax + 1);
      v.coeffs[i] = (int64_t)in[i];
    }
    approx_exp_4x(v.vec);
    for (int i = 0; i < NUM_GAUSSIANS * 4; i++, n++) if ((uint64_t)v.coeffs[i] != exp_ref(in[i])) bad++;
  }
  printf("approx_exp_4x: %ld mismatches of %ld\n", bad, n);
  return bad != 0;
}
