/* Prints a hash of the hyperball samples (y1, y2, b) for deterministic seeds.
   Built against ref/ and avx2/; the outputs must be identical. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "params.h"
#include "polyfix.h"
int main(int argc, char **argv) {
  int n = argc > 1 ? atoi(argv[1]) : 2000;
  polyfixvecl y1; polyfixveck y2; uint8_t b, seed[64];
  for (int t = 0; t < n; t++) {
    memset(seed, 0, sizeof seed); memcpy(seed, &t, sizeof t);
    uint16_t ni = polyfixveclk_sample_hyperball(&y1, &y2, &b, seed, (uint16_t)(7 * t));
    uint64_t h = 1469598103934665603ULL;
    const uint8_t *p = (const uint8_t *)&y1;
    for (size_t i = 0; i < sizeof y1; i++) { h ^= p[i]; h *= 1099511628211ULL; }
    p = (const uint8_t *)&y2;
    for (size_t i = 0; i < sizeof y2; i++) { h ^= p[i]; h *= 1099511628211ULL; }
    printf("%d %016llx %u %u\n", t, (unsigned long long)h, b & 1, ni);
  }
  return 0;
}
