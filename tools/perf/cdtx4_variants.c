// Candidate implementations of the AVX2 CDT step (sample_gauss83_x4 of
// avx2/src/samplerx4.c, included via -DSAMPLERX4), checked against the library
// function and timed per vector of 4 samples, and throughput probes of the
// instructions involved. Built by tools/perf/bench_cdtx4.sh.
//
// All variants compute x = #{k : CDT[k] <= rnd} for rnd = (rhi, rlo):
//   G1 (k < CDTHILEN):      chi <= rhi - 1 + nb,  nb = [rlo >= clo]
//   G2 (k >= CDTHILEN):     counts only if rhi = 2^19 - 1: nb
//   G3 (k >= K2, optional): upper 32 bits of clo are all ones, so
//                           nb = [upper 32 bits of rlo all ones] and [low 32 bits of rlo >= those of clo]
#include "cycles.h"
#include SAMPLERX4
#include <stdio.h>

#define NV NUM_GAUSSIANS
#define SGN ((uint64_t)1 << 63)
static inline __m256i finish(__m256i n, __m256i e, __m256i rhi) {
  const __m256i allhi = _mm256_set1_epi64x(0x7FFFF), lo32 = _mm256_set1_epi64x(0xFFFFFFFF);
  return _mm256_add_epi64(_mm256_and_si256(n, lo32), _mm256_and_si256(e, _mm256_cmpeq_epi64(allhi, rhi)));
}
// tables: lo1[k] = (clo ^ sign) - 1, hi1[k] = chi - 1 (comparisons "r > table" give "r >= entry")
#define TABLES                                                                                  \
  __m256i lo1[CDTLEN], hi1[CDTHILEN];                                                           \
  for (size_t k = 0; k < CDTLEN; k++) lo1[k] = _mm256_set1_epi64x((int64_t)(CDT83_LO[k] ^ SGN) - 1); \
  for (size_t k = 0; k < CDTHILEN; k++) hi1[k] = _mm256_set1_epi64x((int64_t)CDT83_HI[k] - 1);  \
  const __m256i sgn = _mm256_set1_epi64x((int64_t)SGN), one = _mm256_set1_epi64x(1);            \
  (void)hi1; (void)one
#define G1(n, rlo, rm, k) n = _mm256_sub_epi32(n, _mm256_cmpgt_epi32(_mm256_sub_epi64(rm, _mm256_cmpgt_epi64(rlo, lo1[k])), hi1[k]))
#define G2(e, rlo, k) e = _mm256_sub_epi64(e, _mm256_cmpgt_epi64(rlo, lo1[k]))

// v_old: the version before commit 170bb4f (counts rnd < CDT[k], broadcasts, two loops)
static void v_old(__m256i *r, const __m256i *rhi_v) {
  const __m256i sgn = _mm256_set1_epi64x((int64_t)SGN), allhi = _mm256_set1_epi64x(0x7FFFF);
  const __m256i lo32 = _mm256_set1_epi64x(0xFFFFFFFF), ntail = _mm256_set1_epi64x(CDTLEN - CDTHILEN);
  int64_t lo[CDTLEN], hi[CDTHILEN];
  for (size_t k = 0; k < CDTLEN; k++) lo[k] = (int64_t)(CDT83_LO[k] ^ SGN);
  for (size_t k = 0; k < CDTHILEN; k++) hi[k] = CDT83_HI[k];
  for (size_t i = 0; i < NV; i++) {
    __m256i rlo = _mm256_xor_si256(_mm256_load_si256(&r[i]), sgn), rhi = _mm256_load_si256(&rhi_v[i]);
    __m256i c = _mm256_setzero_si256(), d = _mm256_setzero_si256();
    for (size_t k = 0; k < CDTHILEN; k++) {
      __m256i b = _mm256_cmpgt_epi64(_mm256_set1_epi64x(lo[k]), rlo);
      c = _mm256_sub_epi32(c, _mm256_cmpgt_epi32(_mm256_set1_epi64x(hi[k]), _mm256_add_epi64(rhi, b)));
    }
    for (size_t k = CDTHILEN; k < CDTLEN; k++)
      d = _mm256_sub_epi64(d, _mm256_cmpgt_epi64(_mm256_set1_epi64x(lo[k]), rlo));
    d = _mm256_blendv_epi8(_mm256_and_si256(d, _mm256_cmpeq_epi64(allhi, rhi)), ntail, _mm256_cmpgt_epi64(allhi, rhi));
    c = _mm256_add_epi64(_mm256_and_si256(c, lo32), d);
    _mm256_store_si256(&r[i], _mm256_sub_epi64(_mm256_set1_epi64x(CDTLEN), c));
  }
}

// v_lib: the library function
static void v_lib(__m256i *r, const __m256i *rhi_v) { sample_gauss83_x4(r, rhi_v); }

// v_seq: as the library, but the two groups in separate loops
static void v_seq(__m256i *r, const __m256i *rhi_v) {
  TABLES;
  for (size_t i = 0; i < NV; i++) {
    const __m256i rlo = _mm256_xor_si256(_mm256_load_si256(&r[i]), sgn), rhi = _mm256_load_si256(&rhi_v[i]);
    const __m256i rm = _mm256_sub_epi64(rhi, one);
    __m256i n = _mm256_setzero_si256(), e = _mm256_setzero_si256();
    for (size_t k = 0; k < CDTHILEN; k++) G1(n, rlo, rm, k);
    for (size_t k = CDTHILEN; k < CDTLEN; k++) G2(e, rlo, k);
    _mm256_store_si256(&r[i], finish(n, e, rhi));
  }
}

// v_pair: two vectors per table entry (tables in registers), interleaved groups
static void v_pair(__m256i *r, const __m256i *rhi_v) {
  TABLES;
  for (size_t i = 0; i < NV; i += 2) {
    const __m256i rlo0 = _mm256_xor_si256(_mm256_load_si256(&r[i]), sgn), rlo1 = _mm256_xor_si256(_mm256_load_si256(&r[i + 1]), sgn);
    const __m256i rhi0 = _mm256_load_si256(&rhi_v[i]), rhi1 = _mm256_load_si256(&rhi_v[i + 1]);
    const __m256i rm0 = _mm256_sub_epi64(rhi0, one), rm1 = _mm256_sub_epi64(rhi1, one);
    __m256i n0 = _mm256_setzero_si256(), e0 = n0, n1 = n0, e1 = n0;
    for (size_t k = 0; k < CDTHILEN; k++) {
      const __m256i a = lo1[k], b = hi1[k], c = lo1[CDTHILEN + k];
      n0 = _mm256_sub_epi32(n0, _mm256_cmpgt_epi32(_mm256_sub_epi64(rm0, _mm256_cmpgt_epi64(rlo0, a)), b));
      n1 = _mm256_sub_epi32(n1, _mm256_cmpgt_epi32(_mm256_sub_epi64(rm1, _mm256_cmpgt_epi64(rlo1, a)), b));
      e0 = _mm256_sub_epi64(e0, _mm256_cmpgt_epi64(rlo0, c));
      e1 = _mm256_sub_epi64(e1, _mm256_cmpgt_epi64(rlo1, c));
    }
    for (size_t k = 2 * CDTHILEN; k < CDTLEN; k++) { G2(e0, rlo0, k); G2(e1, rlo1, k); }
    _mm256_store_si256(&r[i], finish(n0, e0, rhi0));
    _mm256_store_si256(&r[i + 1], finish(n1, e1, rhi1));
  }
}

// v_arith: as the library, but the comparison of the upper parts by addition:
// u = (rhi - 1) + (2^31 - chi) + [nb] has bit 31 set iff chi <= rhi - 1 + nb
static void v_arith(__m256i *r, const __m256i *rhi_v) {
  TABLES;
  __m256i cst[CDTHILEN];
  for (size_t k = 0; k < CDTHILEN; k++) cst[k] = _mm256_set1_epi64x((int64_t)(0x80000000u - CDT83_HI[k]));
  for (size_t i = 0; i < NV; i++) {
    const __m256i rlo = _mm256_xor_si256(_mm256_load_si256(&r[i]), sgn), rhi = _mm256_load_si256(&rhi_v[i]);
    const __m256i rm = _mm256_sub_epi64(rhi, one);
    __m256i n = _mm256_setzero_si256(), e = _mm256_setzero_si256();
    for (size_t k = 0; k < CDTHILEN; k++) {
      const __m256i nb = _mm256_cmpgt_epi64(rlo, lo1[k]);
      const __m256i u = _mm256_sub_epi32(_mm256_add_epi32(rm, cst[k]), nb);
      n = _mm256_add_epi32(n, _mm256_srli_epi32(u, 31));
      G2(e, rlo, CDTHILEN + k);
    }
    for (size_t k = 2 * CDTHILEN; k < CDTLEN; k++) G2(e, rlo, k);
    _mm256_store_si256(&r[i], finish(n, e, rhi));
  }
}

// G3 tables: for k >= k2 the upper 32 bits of clo are all ones and its low 32 bits are not zero
static size_t g3_tables(__m256i *lo3) {
  size_t k2 = CDTLEN;
  while (k2 > CDTHILEN && (CDT83_LO[k2 - 1] >> 32) == 0xFFFFFFFFu && (uint32_t)CDT83_LO[k2 - 1] != 0) k2--;
  for (size_t k = k2; k < CDTLEN; k++)
    lo3[k] = _mm256_set1_epi64x((int64_t)(int32_t)((uint32_t)CDT83_LO[k] ^ 0x80000000u) - 1);
  return k2;
}
static inline __m256i finish3(__m256i n, __m256i e, __m256i g, __m256i rorig, __m256i rhi) {
  const __m256i lo32 = _mm256_set1_epi64x(0xFFFFFFFF);
  // g counts only if the upper 32 bits of rlo are all ones
  const __m256i top = _mm256_srli_epi64(_mm256_cmpeq_epi32(rorig, _mm256_set1_epi32(-1)), 32);
  return finish(n, _mm256_add_epi64(e, _mm256_and_si256(_mm256_and_si256(g, lo32), top)), rhi);
}
#define G3(g, rl3, k) g = _mm256_sub_epi32(g, _mm256_cmpgt_epi32(rl3, lo3[k]))

// v_g3seq: three groups, three loops (32-bit comparisons for the last group)
static void v_g3seq(__m256i *r, const __m256i *rhi_v) {
  TABLES;
  __m256i lo3[CDTLEN];
  const size_t k2 = g3_tables(lo3);
  const __m256i f3 = _mm256_set1_epi64x(0x80000000);
  for (size_t i = 0; i < NV; i++) {
    const __m256i ro = _mm256_load_si256(&r[i]);
    const __m256i rlo = _mm256_xor_si256(ro, sgn), rl3 = _mm256_xor_si256(ro, f3), rhi = _mm256_load_si256(&rhi_v[i]);
    const __m256i rm = _mm256_sub_epi64(rhi, one);
    __m256i n = _mm256_setzero_si256(), e = n, g = n;
    for (size_t k = 0; k < CDTHILEN; k++) G1(n, rlo, rm, k);
    for (size_t k = CDTHILEN; k < k2; k++) G2(e, rlo, k);
    for (size_t k = k2; k < CDTLEN; k++) G3(g, rl3, k);
    _mm256_store_si256(&r[i], finish3(n, e, g, ro, rhi));
  }
}

// v_g3mix: three groups, each G1 entry together with one G2 or G3 entry
static void v_g3mix(__m256i *r, const __m256i *rhi_v) {
  TABLES;
  __m256i lo3[CDTLEN];
  const size_t k2 = g3_tables(lo3);
  const size_t na = k2 - CDTHILEN < CDTHILEN ? k2 - CDTHILEN : CDTHILEN; // G1 entries paired with G2
  const __m256i f3 = _mm256_set1_epi64x(0x80000000);
  for (size_t i = 0; i < NV; i++) {
    const __m256i ro = _mm256_load_si256(&r[i]);
    const __m256i rlo = _mm256_xor_si256(ro, sgn), rl3 = _mm256_xor_si256(ro, f3), rhi = _mm256_load_si256(&rhi_v[i]);
    const __m256i rm = _mm256_sub_epi64(rhi, one);
    __m256i n = _mm256_setzero_si256(), e = n, g = n;
    size_t k, p = CDTHILEN;
    for (k = 0; k < na; k++, p++) { G1(n, rlo, rm, k); G2(e, rlo, p); }
    for (; p < k2; p++) G2(e, rlo, p);
    for (; k < CDTHILEN && p < CDTLEN; k++, p++) { G1(n, rlo, rm, k); G3(g, rl3, p); }
    for (; k < CDTHILEN; k++) G1(n, rlo, rm, k);
    for (; p < CDTLEN; p++) G3(g, rl3, p);
    _mm256_store_si256(&r[i], finish3(n, e, g, ro, rhi));
  }
}

// v_g3arith: v_g3mix with the upper parts compared by addition (as v_arith)
static void v_g3arith(__m256i *r, const __m256i *rhi_v) {
  TABLES;
  __m256i lo3[CDTLEN], cst[CDTHILEN];
  const size_t k2 = g3_tables(lo3);
  const size_t na = k2 - CDTHILEN < CDTHILEN ? k2 - CDTHILEN : CDTHILEN;
  const __m256i f3 = _mm256_set1_epi64x(0x80000000);
  for (size_t k = 0; k < CDTHILEN; k++) cst[k] = _mm256_set1_epi64x((int64_t)(0x80000000u - CDT83_HI[k]));
#define G1A(n, rlo, rm, k) n = _mm256_add_epi32(n, _mm256_srli_epi32(_mm256_sub_epi32(_mm256_add_epi32(rm, cst[k]), _mm256_cmpgt_epi64(rlo, lo1[k])), 31))
  for (size_t i = 0; i < NV; i++) {
    const __m256i ro = _mm256_load_si256(&r[i]);
    const __m256i rlo = _mm256_xor_si256(ro, sgn), rl3 = _mm256_xor_si256(ro, f3), rhi = _mm256_load_si256(&rhi_v[i]);
    const __m256i rm = _mm256_sub_epi64(rhi, one);
    __m256i n = _mm256_setzero_si256(), e = n, g = n;
    size_t k, p = CDTHILEN;
    for (k = 0; k < na; k++, p++) { G1A(n, rlo, rm, k); G2(e, rlo, p); }
    for (; p < k2; p++) G2(e, rlo, p);
    for (; k < CDTHILEN && p < CDTLEN; k++, p++) { G1A(n, rlo, rm, k); G3(g, rl3, p); }
    for (; k < CDTHILEN; k++) G1A(n, rlo, rm, k);
    for (; p < CDTLEN; p++) G3(g, rl3, p);
    _mm256_store_si256(&r[i], finish3(n, e, g, ro, rhi));
  }
}

// Variants of v_pair that differ in how t = rhi - 1 + [no borrow] is computed from the mask
// nb (all-ones if no borrow): gcc turns the 64-bit subtraction rm - nb into a blend of rm and rm + 1.
#define PAIR_VARIANT(name, T)                                                                            \
  static void name(__m256i *r, const __m256i *rhi_v) {                                                   \
    TABLES;                                                                                              \
    for (size_t i = 0; i < NV; i += 2) {                                                                 \
      const __m256i rlo0 = _mm256_xor_si256(_mm256_load_si256(&r[i]), sgn), rlo1 = _mm256_xor_si256(_mm256_load_si256(&r[i + 1]), sgn); \
      const __m256i rhi0 = _mm256_load_si256(&rhi_v[i]), rhi1 = _mm256_load_si256(&rhi_v[i + 1]);        \
      const __m256i rm0 = _mm256_sub_epi64(rhi0, one), rm1 = _mm256_sub_epi64(rhi1, one);                \
      __m256i n0 = _mm256_setzero_si256(), e0 = n0, n1 = n0, e1 = n0;                                    \
      for (size_t k = 0; k < CDTHILEN; k++) {                                                            \
        const __m256i a = lo1[k], b = hi1[k], c = lo1[CDTHILEN + k];                                     \
        __m256i nb0 = _mm256_cmpgt_epi64(rlo0, a), nb1 = _mm256_cmpgt_epi64(rlo1, a);                    \
        n0 = _mm256_sub_epi32(n0, _mm256_cmpgt_epi32(T(rm0, nb0), b));                                   \
        n1 = _mm256_sub_epi32(n1, _mm256_cmpgt_epi32(T(rm1, nb1), b));                                   \
        e0 = _mm256_sub_epi64(e0, _mm256_cmpgt_epi64(rlo0, c));                                          \
        e1 = _mm256_sub_epi64(e1, _mm256_cmpgt_epi64(rlo1, c));                                          \
      }                                                                                                  \
      for (size_t k = 2 * CDTHILEN; k < CDTLEN; k++) { G2(e0, rlo0, k); G2(e1, rlo1, k); }               \
      _mm256_store_si256(&r[i], finish(n0, e0, rhi0));                                                   \
      _mm256_store_si256(&r[i + 1], finish(n1, e1, rhi1));                                               \
    }                                                                                                    \
  }
#define T_SUB32(rm, nb) _mm256_sub_epi32(rm, nb)                          /* both 32-bit lanes; the upper one is discarded */
#define T_SRL(rm, nb) _mm256_add_epi64(rm, _mm256_srli_epi64(nb, 63))
#define T_ABS(rm, nb) _mm256_add_epi32(rm, _mm256_abs_epi32(nb))
static inline __m256i t_hide(__m256i rm, __m256i nb) {
  __asm__ volatile("" : "+x"(nb)); // the compiler no longer knows that nb is a mask
  return _mm256_sub_epi64(rm, nb);
}
PAIR_VARIANT(v_pair_sub32, T_SUB32)
PAIR_VARIANT(v_pair_srl, T_SRL)
PAIR_VARIANT(v_pair_abs, T_ABS)
PAIR_VARIANT(v_pair_hide, t_hide)

// v_lib_sub32: the library structure (one vector, memory operands) with the 32-bit subtraction
static void v_lib_sub32(__m256i *r, const __m256i *rhi_v) {
  TABLES;
  for (size_t i = 0; i < NV; i++) {
    const __m256i rlo = _mm256_xor_si256(_mm256_load_si256(&r[i]), sgn), rhi = _mm256_load_si256(&rhi_v[i]);
    const __m256i rm = _mm256_sub_epi64(rhi, one);
    __m256i n = _mm256_setzero_si256(), e = _mm256_setzero_si256();
    for (size_t k = 0; k < CDTHILEN; k++) {
      n = _mm256_sub_epi32(n, _mm256_cmpgt_epi32(_mm256_sub_epi32(rm, _mm256_cmpgt_epi64(rlo, lo1[k])), hi1[k]));
      G2(e, rlo, CDTHILEN + k);
    }
    for (size_t k = 2 * CDTHILEN; k < CDTLEN; k++) G2(e, rlo, k);
    _mm256_store_si256(&r[i], finish(n, e, rhi));
  }
}

// throughput probes: 12 independent chains of one instruction (cycles per instruction);
// HIDE keeps each value in a register and opaque, so that the chains are not simplified
#define HIDE(v) __asm__ volatile("" : "+x"(v))
#define PROBE(name, OPA, OPB)                                                         \
  static __attribute__((noinline)) __m256i name(__m256i x, long iters) {              \
    __m256i a0 = x, a1 = x, a2 = x, a3 = x, a4 = x, a5 = x, b0 = x, b1 = x, b2 = x, b3 = x, b4 = x, b5 = x; \
    for (long i = 0; i < iters; i++) {                                                \
      a0 = OPA(a0, x); a1 = OPA(a1, x); a2 = OPA(a2, x); a3 = OPA(a3, x); a4 = OPA(a4, x); a5 = OPA(a5, x); \
      b0 = OPB(b0, x); b1 = OPB(b1, x); b2 = OPB(b2, x); b3 = OPB(b3, x); b4 = OPB(b4, x); b5 = OPB(b5, x); \
      HIDE(a0); HIDE(a1); HIDE(a2); HIDE(a3); HIDE(a4); HIDE(a5);                     \
      HIDE(b0); HIDE(b1); HIDE(b2); HIDE(b3); HIDE(b4); HIDE(b5);                     \
    }                                                                                 \
    return _mm256_xor_si256(_mm256_xor_si256(_mm256_xor_si256(a0, a1), _mm256_xor_si256(a2, a3)),            \
                            _mm256_xor_si256(_mm256_xor_si256(_mm256_xor_si256(a4, a5), _mm256_xor_si256(b0, b1)), \
                                             _mm256_xor_si256(_mm256_xor_si256(b2, b3), _mm256_xor_si256(b4, b5)))); \
  }
#define SRL31(a, x) _mm256_add_epi32(_mm256_srli_epi32(a, 31), x)
PROBE(p_gtq, _mm256_cmpgt_epi64, _mm256_cmpgt_epi64)
PROBE(p_gtd, _mm256_cmpgt_epi32, _mm256_cmpgt_epi32)
// (x - a instead of a - x, so that the chain has no closed form a compiler could use)
#define RSUBD(a, x) _mm256_sub_epi32(x, a)
#define RSUBQ(a, x) _mm256_sub_epi64(x, a)
PROBE(p_subd, RSUBD, RSUBD)
PROBE(p_subq, RSUBQ, RSUBQ)
PROBE(p_gtq_gtd, _mm256_cmpgt_epi64, _mm256_cmpgt_epi32)
PROBE(p_gtq_subd, _mm256_cmpgt_epi64, RSUBD)
PROBE(p_gtd_subd, _mm256_cmpgt_epi32, RSUBD)
PROBE(p_srl_add, SRL31, SRL31)

int main(void) {
  static ALIGNED_INT64(NV * 4) in_lo, in_hi, a, ref;
  const char *unit = cycles_init();
  uint64_t x = 88172645463325252ULL, t;
  struct { const char *name; void (*f)(__m256i *, const __m256i *); } V[] = {
      {"old (before 170bb4f)", v_old}, {"library", v_lib}, {"seq: two loops", v_seq},
      {"pair: two vectors per entry", v_pair}, {"arith: upper part by addition", v_arith},
      {"g3seq: 32-bit group, three loops", v_g3seq}, {"g3mix: 32-bit group, interleaved", v_g3mix},
      {"g3arith: g3mix + arith", v_g3arith},
      {"pair, t by 32-bit subtraction", v_pair_sub32}, {"pair, t by shift and add", v_pair_srl},
      {"pair, t by abs and add", v_pair_abs}, {"pair, mask hidden (asm barrier)", v_pair_hide},
      {"library form, 32-bit subtraction", v_lib_sub32}};
  const int nv = sizeof V / sizeof V[0];
  long bad[16] = {0};
  double cyc[16] = {0};
  const int REPS = 3000;
  int kb = 0;
  for (int rep = 0; rep < REPS; rep++) {
    for (int i = 0; i < NV * 4; i++) {
      x ^= x << 13, x ^= x >> 7, x ^= x << 17;
      uint64_t lo = x, hi = (x * 0x9E3779B97F4A7C15ULL) >> 45;
      if (kb < 5 * CDTLEN) { // boundaries CDT[k] - 2 .. CDT[k] + 2
        int k = kb / 5;
        unsigned __int128 v = (((unsigned __int128)(k < CDTHILEN ? CDT83_HI[k] : 0x7FFFF)) << 64 | CDT83_LO[k]) + (unsigned __int128)(kb % 5) - 2;
        lo = (uint64_t)v, hi = (uint64_t)(v >> 64) & 0x7FFFF, kb++;
      } else if (i % 7 == 0) hi = 0x7FFFF;       // tail of the table
      else if (i % 7 == 1) hi = 0x7FFFF, lo |= 0xFFFFFFFF00000000ULL; // 32-bit group
      else if (i % 7 == 2) lo = (lo & 0xFFFFFFFF) | 0xFFFFFFFF00000000ULL;
      in_lo.coeffs[i] = (int64_t)lo, in_hi.coeffs[i] = (int64_t)hi;
    }
    for (int j = 0; j < nv; j++) {
      a = in_lo;
      t = now();
      V[j].f(a.vec, in_hi.vec);
      cyc[j] += (double)(now() - t);
      if (j == 1) ref = a;
    }
    for (int j = 0; j < nv; j++) { // recompute for the comparison (the library result is the reference)
      if (j == 1) continue;
      a = in_lo;
      V[j].f(a.vec, in_hi.vec);
      for (int i = 0; i < NV * 4; i++) bad[j] += a.coeffs[i] != ref.coeffs[i];
    }
  }
  printf("  CDT step, %s per vector of 4 samples (mismatches against the library, %ld values):\n", unit, (long)REPS * NV * 4);
  for (int j = 0; j < nv; j++) printf("    %-34s %7.1f   (%ld)\n", V[j].name, cyc[j] / REPS / NV, bad[j]);

  struct { const char *name; __m256i (*f)(__m256i, long); } P[] = {
      {"vpcmpgtq", p_gtq}, {"vpcmpgtd", p_gtd}, {"vpsubd", p_subd}, {"vpsubq", p_subq},
      {"vpcmpgtq + vpcmpgtd (half each)", p_gtq_gtd}, {"vpcmpgtq + vpsubd", p_gtq_subd},
      {"vpcmpgtd + vpsubd", p_gtd_subd}, {"vpsrld + vpaddd (two instr.)", p_srl_add}};
  printf("  throughput probes, %s per instruction (12 independent chains):\n", unit);
  volatile long iters = 2000000;
  for (unsigned j = 0; j < sizeof P / sizeof P[0]; j++) {
    t = now();
    __m256i s = P[j].f(_mm256_set1_epi64x((int64_t)x), iters);
    double c = (double)(now() - t) / ((double)iters * 12 * (j == 7 ? 2 : 1));
    printf("    %-34s %.3f   (%llx)\n", P[j].name, c, (unsigned long long)_mm256_extract_epi64(s, 0) & 0xff);
  }
  return 0;
}
