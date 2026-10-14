// sample_gauss83 of sampler.c (included via -DSAMPLER) against the definition
// x = #{k : CDT[k] <= rnd}, evaluated with 128-bit integers: all boundaries
// CDT[k] - 1, CDT[k], CDT[k] + 1, the extreme inputs, and random inputs.
#include SAMPLER
#include <stdio.h>

typedef unsigned __int128 u128;
static uint64_t s = 88172645463325252ULL;
static uint64_t xr(void) {
  s ^= s << 13;
  s ^= s >> 7;
  s ^= s << 17;
  return s;
}
static u128 entry(unsigned k) {
  return ((u128)(k < CDTHILEN ? CDT83_HI[k] : 0x7ffff) << 64) | CDT83_LO[k];
}
static long n, bad;
static void check(u128 rnd) {
  uint64_t x = 0;
  rnd &= (((u128)1) << 83) - 1;
  for (unsigned k = 0; k < CDTLEN; k++)
    x += entry(k) <= rnd;
  n++;
  bad += sample_gauss83((uint64_t)rnd, (uint32_t)(rnd >> 64)) != x;
}

int main(void) {
  for (unsigned k = 0; k < CDTLEN; k++)
    for (int e = -2; e <= 2; e++)
      check(entry(k) + (u128)(int64_t)e);
  for (unsigned h = 0; h < 4; h++) // extreme words
    for (unsigned l = 0; l < 4; l++)
      check(((u128)(h & 1 ? 0x7ffff : (h & 2 ? 0x7fffe : 0)) << 64) |
            (l & 1 ? ~UINT64_C(0) : (l & 2 ? UINT64_C(1) << 63 : 0)));
  for (int i = 0; i < 4000000; i++) {
    u128 r = ((u128)xr() << 64) | xr();
    if (i & 1) // upper bits all ones: the tail of the table
      r |= (u128)0x7ffff << 64;
    check(r);
  }
  printf("sample_gauss83: %ld mismatches of %ld (incl. all CDT boundaries)\n", bad, n);
  return bad != 0;
}
