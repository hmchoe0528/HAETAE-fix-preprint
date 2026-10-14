// Constant-time checks of the scalar CDT lookup (tools/tests/ct_cdt.sh).
// Static: cdt_lookup is compiled alone and its conditional branches listed.
// Dynamic (-DCT_VALGRIND, Linux): the random input is marked undefined, so
// that valgrind reports any branch or memory index that depends on it.
#include SAMPLER
#ifdef CT_VALGRIND
#include <stdio.h>
#include <valgrind/memcheck.h>
#endif

uint64_t cdt_lookup(uint64_t lo, uint32_t hi) { return sample_gauss83(lo, hi); }

#ifdef CT_VALGRIND
int main(void) {
  uint64_t acc = 0, lo = 0x0123456789abcdefULL;
  uint32_t hi = 0x7ffff;
  for (int i = 0; i < 1000; i++) {
    lo = lo * 6364136223846793005ULL + 1442695040888963407ULL;
    hi = (i & 1) ? 0x7ffff : (uint32_t)(lo >> 45);
    VALGRIND_MAKE_MEM_UNDEFINED(&lo, sizeof lo);
    VALGRIND_MAKE_MEM_UNDEFINED(&hi, sizeof hi);
    uint64_t x = cdt_lookup(lo, hi);
    VALGRIND_MAKE_MEM_DEFINED(&x, sizeof x);
    VALGRIND_MAKE_MEM_DEFINED(&lo, sizeof lo);
    VALGRIND_MAKE_MEM_DEFINED(&hi, sizeof hi);
    acc += x;
  }
  printf("done (sum %llu)\n", (unsigned long long)acc);
  return 0;
}
#endif
