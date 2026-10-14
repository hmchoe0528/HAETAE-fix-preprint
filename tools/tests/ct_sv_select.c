#include <stdint.h>
#include <stddef.h>
#define N 256
int32_t sel(int32_t *bestm, int32_t min) {
  int32_t res = 0;
  uint32_t used = 0;
  for (size_t i = 0; i < N / TAU + 1; i++) {
    uint32_t d = (uint32_t)bestm[i] ^ (uint32_t)min;
    uint32_t is_min = 1 ^ ((d | (0u - d)) >> 31);
    uint32_t pick = is_min & (used ^ 1);
    uint32_t mask = 0u - pick;
    used |= is_min;
    int32_t fac = (int32_t)((mask & (N % TAU)) | (~mask & TAU));
    bestm[i] += 0x10200; bestm[i] >>= 10; bestm[i] *= fac; res += bestm[i];
  }
  return res;
}
