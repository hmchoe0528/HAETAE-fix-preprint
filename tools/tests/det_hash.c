/* Deterministic keys and signatures for comparing two implementations:
   prints a hash of the verification key for each of NK seeds, and of the
   signatures of NS messages under the first NKS keys. Built against two
   source trees with the internal (seeded) API; the outputs are compared
   line by line (tools/tests/diff_v120.sh). usage: det_hash NK NKS NS */
#include "api.h"
#include "params.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static uint64_t fnv(const uint8_t *p, size_t n) {
  uint64_t h = 1469598103934665603ULL;
  for (size_t i = 0; i < n; i++) { h ^= p[i]; h *= 1099511628211ULL; }
  return h;
}
int main(int argc, char **argv) {
  int nk = argc > 1 ? atoi(argv[1]) : 1000, nks = argc > 2 ? atoi(argv[2]) : 100, ns = argc > 3 ? atoi(argv[3]) : 10;
  static uint8_t pk[CRYPTO_PUBLICKEYBYTES], sk[CRYPTO_SECRETKEYBYTES], sig[CRYPTO_BYTES];
  uint8_t seed[HAETAE_SEEDBYTES], rnd[HAETAE_SEEDBYTES], m[32], pre[2] = {0, 0};
  size_t siglen;
  for (int k = 0; k < nk; k++) {
    memset(seed, 0x5a, sizeof seed); memcpy(seed, &k, sizeof k);
    crypto_sign_keypair_internal(pk, sk, seed);
    printf("key %d %016llx %016llx\n", k, (unsigned long long)fnv(pk, sizeof pk), (unsigned long long)fnv(sk, sizeof sk));
    for (int s = 0; k < nks && s < ns; s++) {
      memset(m, 0, sizeof m); memcpy(m, &s, sizeof s); memcpy(m + 8, &k, sizeof k);
      memset(rnd, 0xa5, sizeof rnd); memcpy(rnd, &s, sizeof s);
      crypto_sign_signature_internal(sig, &siglen, m, sizeof m, pre, sizeof pre, rnd, sk);
      printf("sig %d %d %zu %016llx\n", k, s, siglen, (unsigned long long)fnv(sig, siglen));
    }
  }
  return 0;
}
