/* Checks the vectorized Gaussian sampler steps of avx2/src/samplerx4.c against
   scalar references: the 83-bit CDT comparison on all boundaries CDT[k] - 1,
   CDT[k], CDT[k] + 1 and on random inputs, and the candidate (rounded value,
   square, exponential input, full value y and zero-test input) for x = 0..166 with random noise. */
#include "../../avx2/src/samplerx4.c"
#include <stdio.h>
static uint64_t st = 0xD1B54A32D192ED03ULL;
static uint64_t xr(void) { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return st; }
static unsigned __int128 cdt(int k) {
  return ((unsigned __int128)(k < CDTHILEN ? CDT83_HI[k] : 0x7FFFF) << 64) | CDT83_LO[k];
}
static uint64_t gauss83_ref(unsigned __int128 rnd) {
  uint64_t x = 0;
  for (int k = 0; k < CDTLEN; k++) x += cdt(k) <= rnd;
  return x;
}
int main(void) {
  static ALIGNED_INT64(NUM_GAUSSIANS * 4) r, hi, sq2, ex, ylo, yhi;
  static ALIGNED_INT64(NUM_GAUSSIANS * 8) sqr;
  unsigned __int128 in[NUM_GAUSSIANS * 4];
  long bad = 0, n = 0;
  int kb = 0;
  for (int rep = 0; rep < 400; rep++) {
    for (int i = 0; i < NUM_GAUSSIANS * 4; i++) {
      unsigned __int128 v;
      if (kb < 3 * CDTLEN) { v = cdt(kb / 3) + (kb % 3) - 1; kb++; }
      else v = (((unsigned __int128)(xr() & 0x7FFFF)) << 64) | xr();
      in[i] = v; r.coeffs[i] = (int64_t)(uint64_t)v; hi.coeffs[i] = (int64_t)(uint64_t)(v >> 64);
    }
    sample_gauss83_x4(r.vec, hi.vec);
    for (int i = 0; i < NUM_GAUSSIANS * 4; i++, n++) bad += (uint64_t)r.coeffs[i] != gauss83_ref(in[i]);
  }
  printf("sample_gauss83_x4: %ld mismatches of %ld (incl. all CDT boundaries)\n", bad, n);

  bad = 0; n = 0;
  for (int rep = 0; rep < 400; rep++) {
    uint64_t xs[NUM_GAUSSIANS * 4], lo[NUM_GAUSSIANS * 4], h24[NUM_GAUSSIANS * 4];
    for (int i = 0; i < NUM_GAUSSIANS; i++)
      for (int l = 0; l < 4; l++) {
        int j = 4 * i + l;
        xs[j] = (rep * 7 + j) % (CDTLEN + 1);
        lo[j] = xr() >> 16; h24[j] = xr() >> 40;
        r.coeffs[j] = (int64_t)xs[j];
        sqr.coeffs[8 * i + l] = (int64_t)lo[j];
        sqr.coeffs[8 * i + 4 + l] = (int64_t)h24[j];
      }
    sample_candidates_x4(r.vec, sqr.vec, ex.vec, ylo.vec, yhi.vec);
    for (int i = 0; i < NUM_GAUSSIANS; i++)
      for (int l = 0; l < 4; l++, n++) {
        int j = 4 * i + l;
        fp96_76 y, s; y.limb48[0] = lo[j]; y.limb48[1] = h24[j] | (xs[j] << 24);
        uint64_t nz = y.limb48[0] | y.limb48[1];
        fixpoint_square(&s, &y);
        uint64_t e = s.limb48[1] - ((xs[j] * xs[j]) << (68 - 48));
        e = ((e << 20) | (s.limb48[0] >> 28)); e = (e + 1) >> 1;
        bad += (uint64_t)r.coeffs[j] != nz || (uint64_t)ylo.coeffs[j] != y.limb48[0] ||
               (uint64_t)yhi.coeffs[j] != y.limb48[1] || (uint64_t)sqr.coeffs[8 * i + l] != s.limb48[0] ||
               (uint64_t)sqr.coeffs[8 * i + 4 + l] != s.limb48[1] || (uint64_t)ex.coeffs[j] != e;
      }
  }
  printf("sample_candidates_x4: %ld mismatches of %ld (x = 0..166)\n", bad, n);
  return bad != 0;
}
