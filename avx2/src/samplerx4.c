#include "consts.h"
#include "sampler.h"
#include "fixpoint.h"
#include "symmetric.h"
#include "fips202x4.h"
#include <stdint.h>
#include <immintrin.h>

#define GAUSS_RAND (72 + 83 + 48)
#define GAUSS_RAND_BYTES ((GAUSS_RAND + 7) / 8)
#define NUM_GAUSSIANS 278 // ca 80% require up to 272 Gaussian samples
#define POLY_HYPERBALL_BUFLEN_4X (GAUSS_RAND_BYTES * NUM_GAUSSIANS + N / 8)
#define POLY_HYPERBALL_NBLOCKS_4X ((POLY_HYPERBALL_BUFLEN_4X + STREAM256_BLOCKBYTES - 1) / STREAM256_BLOCKBYTES)


#define CDTLEN 166
#define CDTHILEN 76
/* the (83,166)-CDT of sampler.c, split into the upper 19 and lower 64 bits;
   the upper bits of entries CDTHILEN.. are all ones */
static const uint32_t CDT83_HI[CDTHILEN] = {
    UINT32_C(0x063a5), UINT32_C(0x0c718), UINT32_C(0x129f6), UINT32_C(0x18bdf),
    UINT32_C(0x1ec73), UINT32_C(0x24b59), UINT32_C(0x2a83a), UINT32_C(0x302c6),
    UINT32_C(0x35ab6), UINT32_C(0x3afc7), UINT32_C(0x401be), UINT32_C(0x4506a),
    UINT32_C(0x49ba1), UINT32_C(0x4e343), UINT32_C(0x52736), UINT32_C(0x5676c),
    UINT32_C(0x5a3dc), UINT32_C(0x5dc86), UINT32_C(0x61172), UINT32_C(0x642ad),
    UINT32_C(0x6704c), UINT32_C(0x69a68), UINT32_C(0x6c120), UINT32_C(0x6e496),
    UINT32_C(0x704ef), UINT32_C(0x72255), UINT32_C(0x73cf1), UINT32_C(0x754f0),
    UINT32_C(0x76a7c), UINT32_C(0x77dc4), UINT32_C(0x78ef2), UINT32_C(0x79e32),
    UINT32_C(0x7abaf), UINT32_C(0x7b78f), UINT32_C(0x7c1fb), UINT32_C(0x7cb17),
    UINT32_C(0x7d304), UINT32_C(0x7d9e4), UINT32_C(0x7dfd4), UINT32_C(0x7e4f0),
    UINT32_C(0x7e950), UINT32_C(0x7ed0d), UINT32_C(0x7f03b), UINT32_C(0x7f2ec),
    UINT32_C(0x7f531), UINT32_C(0x7f71a), UINT32_C(0x7f8b3), UINT32_C(0x7fa08),
    UINT32_C(0x7fb24), UINT32_C(0x7fc0e), UINT32_C(0x7fccf), UINT32_C(0x7fd6e),
    UINT32_C(0x7fdf0), UINT32_C(0x7fe5a), UINT32_C(0x7feaf), UINT32_C(0x7fef5),
    UINT32_C(0x7ff2c), UINT32_C(0x7ff59), UINT32_C(0x7ff7d), UINT32_C(0x7ff99),
    UINT32_C(0x7ffb0), UINT32_C(0x7ffc2), UINT32_C(0x7ffd0), UINT32_C(0x7ffdb),
    UINT32_C(0x7ffe3), UINT32_C(0x7ffea), UINT32_C(0x7ffef), UINT32_C(0x7fff3),
    UINT32_C(0x7fff6), UINT32_C(0x7fff8), UINT32_C(0x7fffa), UINT32_C(0x7fffb),
    UINT32_C(0x7fffd), UINT32_C(0x7fffd), UINT32_C(0x7fffe), UINT32_C(0x7fffe),
};
static const uint64_t CDT83_LO[CDTLEN] = {
    UINT64_C(0x0aa572bc88db1e28), UINT64_C(0x4f3820e69064b2ee),
    UINT64_C(0xd68dc44dd1418704), UINT64_C(0x6587a04d9b97b1dd),
    UINT64_C(0x9b843ce0a65d0050), UINT64_C(0x02b62cb869003e7d),
    UINT64_C(0x0d44f194f8bf43c6), UINT64_C(0xfaa0c7acb211b4db),
    UINT64_C(0xa11387f7f524be80), UINT64_C(0x18526ca6f2ceb77f),
    UINT64_C(0x42a01a906b7dad17), UINT64_C(0x32e5337a1966b9a7),
    UINT64_C(0x6f00f7ac9735f58a), UINT64_C(0x0e6c48f40642ba60),
    UINT64_C(0xb6192fa1afb5e4ec), UINT64_C(0x7339dba8ffc2fcf5),
    UINT64_C(0x7746cbe1ac90c9eb), UINT64_C(0xb83004341d78466f),
    UINT64_C(0x781dcca572bb3d8a), UINT64_C(0xb880376cc82a5384),
    UINT64_C(0x9c68a5c477dfecb9), UINT64_C(0xbe45ceb02a25fef3),
    UINT64_C(0x7d1a8ccd208dbaa1), UINT64_C(0x452c002b9085e7db),
    UINT64_C(0xd7ef361c5551378d), UINT64_C(0x96b4ff49d9e5a8bb),
    UINT64_C(0xd337c94ede732d83), UINT64_C(0x28c75b8d3fe83c38),
    UINT64_C(0xe05d7bd130fe20e0), UINT64_C(0x6170e60b76d85108),
    UINT64_C(0xb0e59892414901ff), UINT64_C(0xff05cf70b911f3de),
    UINT64_C(0x4501460fdfd508c9), UINT64_C(0xf20b1303a2a54906),
    UINT64_C(0xa7d3badbeb04b20c), UINT64_C(0x05ce666b741b666d),
    UINT64_C(0x826e689fded20430), UINT64_C(0x5155d1354fcf6ff6),
    UINT64_C(0x55469226a1d318f6), UINT64_C(0x1c8d3820cfa9cabc),
    UINT64_C(0xe68d83bbf700fc40), UINT64_C(0xb1152d8944042803),
    UINT64_C(0x4c1e741aabe53700), UINT64_C(0x72b94c56e0f9a967),
    UINT64_C(0xe7e5a80a79e4539c), UINT64_C(0x9641c5d11feb4d12),
    UINT64_C(0xb18b71598b73dde0), UINT64_C(0xd9112fb5a7904d7e),
    UINT64_C(0x3a4f57cbefabc820), UINT64_C(0xb314025fd5022976),
    UINT64_C(0xf2a2b228aab1981b), UINT64_C(0x996ce1e60378cd98),
    UINT64_C(0x570ec64b38e3ca90), UINT64_C(0x0657269615dcd7c6),
    UINT64_C(0xc7360038bdc85312), UINT64_C(0x167fa02a57a8ae1a),
    UINT64_C(0xe380fab2ea9b2bef), UINT64_C(0xa36e6abd6509b5a2),
    UINT64_C(0x62bfcf1d6ba81c37), UINT64_C(0xd4946e8bf96caa93),
    UINT64_C(0x603e6262ea8cda2d), UINT64_C(0x2d18c8b333ae9203),
    UINT64_C(0x2ccdedb5a7718d61), UINT64_C(0x24333ecab8497c0a),
    UINT64_C(0xb2e06eb33bf2b7d9), UINT64_C(0x59a5f6c550dfe7e2),
    UINT64_C(0x800548f3927f906e), UINT64_C(0x78cac146b573bc40),
    UINT64_C(0x85e6dadec4b6aff1), UINT64_C(0xdba17dfa17def8ec),
    UINT64_C(0xa33f84d06ce20a93), UINT64_C(0xfd2fe967c5186746),
    UINT64_C(0x02d37ecd7e9b180f), UINT64_C(0xc7efafa8bd33f0bb),
    UINT64_C(0x5bda826341e791cc), UINT64_C(0xca6c1c6ce045599f),
    UINT64_C(0x1cc02c0faa9a526e), UINT64_C(0x59d002901a4a4e52),
    UINT64_C(0x86ecbd139ce07540), UINT64_C(0xa81f9f15ffb47f4c),
    UINT64_C(0xc075b17481687af0), UINT64_C(0xd23ad13e68301c65),
    UINT64_C(0xdf27955fae1c84cb), UINT64_C(0xe884cdb07368c266),
    UINT64_C(0xef46d4f897fc83f6), UINT64_C(0xf4227e46663ec049),
    UINT64_C(0xf79d091c1b5aff07), UINT64_C(0xfa183c533c3890a6),
    UINT64_C(0xfbdb8a602066b0f2), UINT64_C(0xfd1af06df3db86b7),
    UINT64_C(0xfdfc1a818587e2aa), UINT64_C(0xfe9a37a348ac2a93),
    UINT64_C(0xff08d0797970dbfe), UINT64_C(0xff55df73fd7a00bc),
    UINT64_C(0xff8b5aa573bca5ce), UINT64_C(0xffb053c109f51681),
    UINT64_C(0xffc9c9bd39a036ec), UINT64_C(0xffdb40bd4ee1f846),
    UINT64_C(0xffe72fa859b20a4a), UINT64_C(0xffef4edda93d266d),
    UINT64_C(0xfff4d07a9fb0d4e0), UINT64_C(0xfff88868ef31b1cc),
    UINT64_C(0xfffb08c16a3f5f0c), UINT64_C(0xfffcb5d30be5cabf),
    UINT64_C(0xfffdd43465d95fe6), UINT64_C(0xfffe929a538ad2fa),
    UINT64_C(0xffff10b1c2119732), UINT64_C(0xffff63df8795a2c9),
    UINT64_C(0xffff9a87a0a9f2af), UINT64_C(0xffffbe4df6f0f4a9),
    UINT64_C(0xffffd5a10f204910), UINT64_C(0xffffe4c6f1668b32),
    UINT64_C(0xffffee939680bfaf), UINT64_C(0xfffff4e4216290db),
    UINT64_C(0xfffff8f1c044613e), UINT64_C(0xfffffb892dc2b174),
    UINT64_C(0xfffffd2fb4188608), UINT64_C(0xfffffe3bc0a56eba),
    UINT64_C(0xfffffee523b218c6), UINT64_C(0xffffff4fc31097e3),
    UINT64_C(0xffffff929d76dbeb), UINT64_C(0xffffffbc5e7c0350),
    UINT64_C(0xffffffd6586c6684), UINT64_C(0xffffffe6716865f7),
    UINT64_C(0xfffffff0613c76e2), UINT64_C(0xfffffff67d62ab64),
    UINT64_C(0xfffffffa3b6664c0), UINT64_C(0xfffffffc83e13d66),
    UINT64_C(0xfffffffde713ef71), UINT64_C(0xfffffffebe18936f),
    UINT64_C(0xffffffff3fbfc997), UINT64_C(0xffffffff8d9fa29a),
    UINT64_C(0xffffffffbc372590), UINT64_C(0xffffffffd7fb7dfd),
    UINT64_C(0xffffffffe87747f9), UINT64_C(0xfffffffff2368b89),
    UINT64_C(0xfffffffff7f44d88), UINT64_C(0xfffffffffb52a49b),
    UINT64_C(0xfffffffffd4a9ffb), UINT64_C(0xfffffffffe700579),
    UINT64_C(0xffffffffff1a287f), UINT64_C(0xffffffffff7c6f06),
    UINT64_C(0xffffffffffb4fa99), UINT64_C(0xffffffffffd56300),
    UINT64_C(0xffffffffffe7e364), UINT64_C(0xfffffffffff268d7),
    UINT64_C(0xfffffffffff85e8e), UINT64_C(0xfffffffffffbbb6f),
    UINT64_C(0xfffffffffffd9f49), UINT64_C(0xfffffffffffeae2c),
    UINT64_C(0xffffffffffff453d), UINT64_C(0xffffffffffff9928),
    UINT64_C(0xffffffffffffc797), UINT64_C(0xffffffffffffe12f),
    UINT64_C(0xffffffffffffef3c), UINT64_C(0xfffffffffffff6eb),
    UINT64_C(0xfffffffffffffb1b), UINT64_C(0xfffffffffffffd60),
    UINT64_C(0xfffffffffffffe9a), UINT64_C(0xffffffffffffff43),
    UINT64_C(0xffffffffffffff9e), UINT64_C(0xffffffffffffffce),
    UINT64_C(0xffffffffffffffe7), UINT64_C(0xfffffffffffffff4),
    UINT64_C(0xfffffffffffffffb), UINT64_C(0xfffffffffffffffe),
};

static const union {
    __m256i vec;
    uint32_t arr[8];
} zero_avx = { .arr = {0} };

static const union {
    __m256i vec[2];
    uint16_t arr[32];
} mask_avx = { .arr = {
  0xffff, 0, 0, 0, 0xffff, 0, 0, 0, 0xffff, 0, 0, 0, 0xffff, 0, 0, 0,
  0, 0, 0xffff, 0, 0, 0, 0xffff, 0, 0, 0, 0xffff, 0, 0, 0, 0xffff, 0
  }};



static const union {
    __m256i vec[3];
    uint64_t arr[12];
} mask72_avx = { .arr = {
  (1ULL<<48)-1, (1ULL<<48)-1, (1ULL<<48)-1, (1ULL<<48)-1, 
  (1ULL<<24)-1, (1ULL<<24)-1, (1ULL<<24)-1, (1ULL<<24)-1, 
  (1ULL<<16)-1, (1ULL<<16)-1, (1ULL<<16)-1, (1ULL<<16)-1
  }};

static const union {
    __m256i vec[3];
    uint64_t arr[12];
} consts_avx = { .arr = {
  1<<14, 1<<14, 1<<14, 1<<14, 
  1<<11, 1<<11, 1<<11, 1<<11, 
  1,1,1,1
  }};



/* 64 bits starting at byte offset off of each of the four interleaved
   streams (8-byte chunks, lane i in the i-th 64-bit element) */
static inline __m256i load_bytes64_x4(const __m256i *buf, size_t off) {
  size_t q = off >> 3;
  int s = (int)(off & 7) * 8;
  __m256i lo = _mm256_load_si256(&buf[q]);
  if (s == 0)
    return lo;
  return _mm256_or_si256(_mm256_srl_epi64(lo, _mm_cvtsi32_si128(s)),
                         _mm256_sll_epi64(_mm256_load_si256(&buf[q + 1]), _mm_cvtsi32_si128(64 - s)));
}

/* splits each 26-byte record as in sample_gauss_sigma76: 83-bit CDT
   randomness (rlo, rhi), 48-bit rejection randomness, 72-bit y noise */
static void preprocessing_x4(__m256i *rlo, __m256i *rhi, __m256i *sqr, __m256i *rej, const __m256i *buf)
{
  size_t i;
  const __m256i m19 = _mm256_set1_epi64x(0x7FFFF);
  const __m256i m24 = _mm256_set1_epi64x((1 << 24) - 1);
  const __m256i m48 = _mm256_set1_epi64x((1LL << 48) - 1);
  for (i = 0; i < NUM_GAUSSIANS; i++) {
    size_t off = GAUSS_RAND_BYTES * i;
    _mm256_store_si256(&rlo[i], load_bytes64_x4(buf, off));
    _mm256_store_si256(&rhi[i], _mm256_and_si256(load_bytes64_x4(buf, off + 8), m19));
    _mm256_store_si256(&rej[i], _mm256_and_si256(load_bytes64_x4(buf, off + 11), m48));
    _mm256_store_si256(&sqr[2 * i + 0], _mm256_and_si256(load_bytes64_x4(buf, off + 17), m48));
    _mm256_store_si256(&sqr[2 * i + 1], _mm256_and_si256(load_bytes64_x4(buf, off + 23), m24));
  }
}

/* x = #{k : CDT[k] <= rnd} for the 83-bit rnd = (rhi, rlo); written to r
   (overwriting rlo). With nb = [rlo >= clo] (no borrow in rlo - clo),
   CDT[k] <= rnd iff chi <= rhi - 1 + nb.
   k < CDTHILEN: rhi - 1 + nb and chi lie in [-1, 2^19), so this comparison is
   done in the low 32-bit lanes (the high lanes are discarded at the end).
   k >= CDTHILEN: chi = 2^19 - 1 >= rhi, so the count is 0 if rhi < chi and
   the number of k with nb = 1 if rhi = chi.
   The table is expanded once per call as clo - 1 (sign bit flipped, for the
   unsigned comparison; no entry has clo = 0) and chi - 1, so that "r > entry"
   gives "r >= value". Each of the first CDTHILEN entries is processed
   together with a later one, and two vectors share the loaded entries: the
   64-bit comparisons run on a single port, the other operations on several. */
#if NUM_GAUSSIANS % 2
#error "sample_gauss83_x4 processes the vectors in pairs"
#endif
#if CDTLEN < 2 * CDTHILEN
#error "sample_gauss83_x4 pairs each of the first CDTHILEN entries with a later one"
#endif
static inline __m256i gauss83_finish(const __m256i n, const __m256i e, const __m256i rhi) {
  const __m256i allhi = _mm256_set1_epi64x(0x7FFFF);
  const __m256i lo32 = _mm256_set1_epi64x(0xFFFFFFFF);
  // e counts only if rhi = 2^19 - 1
  return _mm256_add_epi64(_mm256_and_si256(n, lo32), _mm256_and_si256(e, _mm256_cmpeq_epi64(allhi, rhi)));
}
static void sample_gauss83_x4(__m256i *r, const __m256i *rhi_v) {
  size_t i, k;
  const __m256i sgn = _mm256_set1_epi64x((int64_t)1 << 63);
  const __m256i one = _mm256_set1_epi64x(1);
  __m256i lo[CDTLEN], hi[CDTHILEN];
  for (k = 0; k < CDTLEN; k++)
    lo[k] = _mm256_set1_epi64x((int64_t)(CDT83_LO[k] ^ ((uint64_t)1 << 63)) - 1);
  for (k = 0; k < CDTHILEN; k++)
    hi[k] = _mm256_set1_epi64x((int64_t)CDT83_HI[k] - 1);
  for (i = 0; i < NUM_GAUSSIANS; i += 2) {
    const __m256i rlo0 = _mm256_xor_si256(_mm256_load_si256(&r[i]), sgn);
    const __m256i rlo1 = _mm256_xor_si256(_mm256_load_si256(&r[i + 1]), sgn);
    const __m256i rhi0 = _mm256_load_si256(&rhi_v[i]);
    const __m256i rhi1 = _mm256_load_si256(&rhi_v[i + 1]);
    const __m256i rm0 = _mm256_sub_epi64(rhi0, one), rm1 = _mm256_sub_epi64(rhi1, one);
    __m256i n0 = _mm256_setzero_si256(), e0 = _mm256_setzero_si256();
    __m256i n1 = _mm256_setzero_si256(), e1 = _mm256_setzero_si256();
    for (k = 0; k < CDTHILEN; k++) {
      const __m256i a = lo[k], b = hi[k], c = lo[CDTHILEN + k];
      // nb is all-ones (-1) if there is no borrow: rm - nb = rhi - 1 + [no borrow].
      // The subtraction is done in 32-bit lanes (the upper one is discarded):
      // gcc turns the 64-bit subtraction of a mask into a slower blend.
      const __m256i nb0 = _mm256_cmpgt_epi64(rlo0, a), nb1 = _mm256_cmpgt_epi64(rlo1, a);
      n0 = _mm256_sub_epi32(n0, _mm256_cmpgt_epi32(_mm256_sub_epi32(rm0, nb0), b));
      n1 = _mm256_sub_epi32(n1, _mm256_cmpgt_epi32(_mm256_sub_epi32(rm1, nb1), b));
      e0 = _mm256_sub_epi64(e0, _mm256_cmpgt_epi64(rlo0, c));
      e1 = _mm256_sub_epi64(e1, _mm256_cmpgt_epi64(rlo1, c));
    }
    for (k = 2 * CDTHILEN; k < CDTLEN; k++) {
      e0 = _mm256_sub_epi64(e0, _mm256_cmpgt_epi64(rlo0, lo[k]));
      e1 = _mm256_sub_epi64(e1, _mm256_cmpgt_epi64(rlo1, lo[k]));
    }
    _mm256_store_si256(&r[i], gauss83_finish(n0, e0, rhi0));
    _mm256_store_si256(&r[i + 1], gauss83_finish(n1, e1, rhi1));
  }
}

static void sample_candidates_x4(__m256i *sc, __m256i *sqr, __m256i *rej, __m256i *ylo, __m256i *yhi) {
  size_t i;
  __m256i reg[16];

  reg[7] = _mm256_load_si256(&mask72_avx.vec[0]);
  reg[8] = _mm256_load_si256(&mask72_avx.vec[1]);
  reg[13] = _mm256_load_si256(&consts_avx.vec[0]);
  reg[14] = _mm256_load_si256(&consts_avx.vec[1]);
  reg[15] = _mm256_load_si256(&consts_avx.vec[2]);

  for (i = 0; i < NUM_GAUSSIANS; i++) {
    //temporary registers: reg[6,9:12]
    
    // copy sc into register (contains CDT samples)
    reg[0] = _mm256_load_si256(&sc[i]);

    // construct precise candidate (load 72-bit randomness from buf)
    //reg[1:2]
    reg[1] = _mm256_load_si256(&sqr[2*i+0]);
    reg[2] = _mm256_load_si256(&sqr[2*i+1]);
    reg[6] = _mm256_slli_epi64(reg[0], 24);
    reg[2] = _mm256_or_si256(reg[2], reg[6]);
    _mm256_store_si256(&ylo[i], reg[1]); // y, full value
    _mm256_store_si256(&yhi[i], reg[2]);

    // square candidate
    //reg[3:4]
    // (a[31:0] + 2^32*a[47:32] + 2^48*a[78:48])^2
    // = a[31:0]^2  +  2 * 2^32a[31:0]a[47:32]  +  2 * 2^48a[31:0]a[78:48]  +  2^64a[47:32]^2  +  2 * 2^80a[47:32]a[78:48]  +  2^96a[78:48]^2
    reg[6] = _mm256_srli_epi64(reg[1], 32); // a[47:32]
    reg[3] = _mm256_mul_epu32(reg[1], reg[1]); // a[31:0]^2
    reg[4] = _mm256_mul_epu32(reg[1], reg[6]); // a[31:0]a[47:32]
    reg[9] = _mm256_mul_epu32(reg[1], reg[2]); // a[31:0]a[78:48]
    reg[10] = _mm256_mul_epu32(reg[6], reg[6]); // a[47:32]^2
    reg[11] = _mm256_mul_epu32(reg[6], reg[2]); // a[47:32]a[78:48]
    reg[12] = _mm256_mul_epu32(reg[2], reg[2]); // a[78:48]^2

    reg[3] = _mm256_srli_epi64(reg[3], 33); // a[31:0]^2 >> 33
    reg[3] = _mm256_add_epi64(reg[3], reg[4]); // (a[31:0]^2  +  2 * 2^32a[31:0]a[47:32]) >> 33
    //reg[3] = _mm256_add_epi64(reg[3], reg[13]); // add 1<<14
    reg[3] = _mm256_srli_epi64(reg[3], 16); // (a[31:0]^2  +  2 * 2^32a[31:0]a[47:32]) >> 49
    reg[3] = _mm256_add_epi64(reg[3], reg[9]); // (a[31:0]^2  +  2 * 2^32a[31:0]a[47:32]  +  2 * 2^48a[31:0]a[78:48]) >> 49
    reg[3] = _mm256_srli_epi64(reg[3], 15);
    reg[3] = _mm256_add_epi64(reg[3], reg[10]); // (a[31:0]^2  +  2 * 2^32a[31:0]a[47:32]  +  2 * 2^48a[31:0]a[78:48]  +  2^64a[47:32]^2) >> 64
    //reg[3] = _mm256_add_epi64(reg[3], reg[14]); // add 1<<11
    reg[3] = _mm256_srli_epi64(reg[3], 12); // (a[31:0]^2  +  2 * 2^32a[31:0]a[47:32]  +  2 * 2^48a[31:0]a[78:48]  +  2^64a[47:32]^2) >> 76
    reg[6] = _mm256_slli_epi64(reg[11], 5); // a[47:32]a[78:48] << 5
    reg[9] = _mm256_slli_epi64(reg[12], 20); // a[78:48]^2 << 20
    reg[4] = _mm256_srli_epi64(reg[12], 28); // a[78:48]^2 >> 28 --- the 36 high bits of reg[12]
    reg[9] = _mm256_and_si256(reg[9], reg[7]); // (a[78:48]^2 << 20) & ((1UL<<48)-1) --- the 28 low bits of reg[12]

    reg[3] = _mm256_add_epi64(reg[6], reg[3]); // LOW[(a[31:0]^2  +  2 * 2^32a[31:0]a[47:32]  +  2 * 2^48a[31:0]a[78:48]  +  2^64a[47:32]^2  +  2 * 2^80a[47:32]a[78:48]) >> 76]
    reg[3] = _mm256_add_epi64(reg[9], reg[3]); // LOW[(a[31:0]^2  +  2 * 2^32a[31:0]a[47:32]  +  2 * 2^48a[31:0]a[78:48]  +  2^64a[47:32]^2  +  2 * 2^80a[47:32]a[78:48]  +  2^96a[78:48]^2) >> 76]
    reg[6] = _mm256_srli_epi64(reg[3], 48); // copy upper bits
    reg[4] = _mm256_add_epi64(reg[4], reg[6]); // HIGH[(a[31:0]^2  +  2 * 2^32a[31:0]a[47:32]  +  2 * 2^48a[31:0]a[78:48]  +  2^64a[47:32]^2  +  2 * 2^80a[47:32]a[78:48]  +  2^96a[78:48]^2) >> 76]
    reg[3] = _mm256_and_si256(reg[3], reg[7]); // mask with (1ULL<<48)-1

    // round the candidate
    //reg[1]
    // nonzero iff y != 0 (zero test on the full value)
    reg[1] = _mm256_or_si256(reg[1], reg[2]);

    // construct rejection value (exp_in := sqr - ((x*x) << 68))
    //reg[5]
    reg[0] = _mm256_mullo_epi16(reg[0], reg[0]); // x <= 166, so x^2 < 2^16
    reg[6] = _mm256_slli_epi64(reg[0], 68-48);
    reg[5] = _mm256_sub_epi64(reg[4], reg[6]);
    reg[5] = _mm256_slli_epi64(reg[5], 20);
    reg[9] = _mm256_srli_epi64(reg[3], 28);
    reg[5] = _mm256_or_si256(reg[5], reg[9]);
    reg[5] = _mm256_add_epi64(reg[5], reg[15]); // add 1
    reg[5] = _mm256_srli_epi64(reg[5], 1);

    // write precise square to sqr
    _mm256_store_si256(&sqr[2*i+0], reg[3]);
    _mm256_store_si256(&sqr[2*i+1], reg[4]);

    // write rejection value to rej
    _mm256_store_si256(&rej[i], reg[5]);

    // write y_lo | y_hi to sc (used by the zero test only)
    _mm256_store_si256(&sc[i], reg[1]);
  }
}

/* arithmetic right shift by 24 of signed 64-bit lanes */
static inline __m256i srai64_24(const __m256i x) {
  const __m256i neg = _mm256_cmpgt_epi64(_mm256_setzero_si256(), x);
  return _mm256_or_si256(_mm256_srli_epi64(x, 24), _mm256_slli_epi64(neg, 40));
}

/* ceil(a * b / 2^48) for signed a (|a| < 2^49) and unsigned 48-bit b; same
   24-bit split and result as the scalar smulh48 */
static inline __m256i smulh48c_avx(const __m256i a, const __m256i b) {
  const __m256i m24 = _mm256_set1_epi64x((1 << 24) - 1);
  __m256i ah = srai64_24(a);
  __m256i al = _mm256_sub_epi64(a, _mm256_slli_epi64(ah, 24)); // in [0, 2^24)
  __m256i bl = _mm256_and_si256(b, m24);
  __m256i bh = _mm256_srli_epi64(b, 24);
  __m256i lo = _mm256_srli_epi64(_mm256_add_epi64(_mm256_mul_epu32(al, bl), m24), 24);
  __m256i mid = _mm256_add_epi64(_mm256_mul_epi32(al, bh), _mm256_mul_epi32(ah, bl));
  mid = _mm256_add_epi64(_mm256_add_epi64(mid, lo), m24);
  return _mm256_add_epi64(srai64_24(mid), _mm256_mul_epi32(ah, bh));
}

/* degree-10 polynomial approximation of exp, 48-bit coefficients c_10..c_0,
   evaluated by Horner's rule with ceiling products (same as approx_exp) */
static const int64_t exp_coeffs[11] = {
  55868746LL,
  -743564434LL,
  6953427278LL,
  -55833338892LL,
  390932311155LL,
  -2345623661771LL,
  11728123872951LL,
  -46912496106200LL,
  140737488354861LL,
  -281474976710650LL,
  281474976710657LL
};

static void approx_exp_4x(__m256i *rej) {
  size_t i, k;
  for (i = 0; i < NUM_GAUSSIANS; i++) {
    __m256i x = _mm256_load_si256(&rej[i]);
    __m256i r = _mm256_set1_epi64x(exp_coeffs[0]);
    for (k = 1; k < 11; k++)
      r = _mm256_add_epi64(smulh48c_avx(r, x), _mm256_set1_epi64x(exp_coeffs[k]));
    _mm256_store_si256(&rej[i], r);
  }
}

static const union {
  __m256i vec;
  uint64_t arr[4];
} nolsb_avx = {
  .arr = {
    ~((uint64_t)1), ~((uint64_t)1), ~((uint64_t)1), ~((uint64_t)1)
  }
};

static inline void _rejcond(__m256i ioreg[3], __m256i reg[5], const __m256i *nolsb, const __m256i *one, const __m256i *zero)
{
  reg[0] = _mm256_and_si256(ioreg[0], *nolsb); // without lsb
  //reg[1] = _mm256_and_si256(ioreg[0], *one); // only lsb

  reg[2] = _mm256_cmpgt_epi64(ioreg[1], reg[0]);
  reg[3] = _mm256_cmpeq_epi64(ioreg[2], *zero);
  reg[3] = _mm256_add_epi64(reg[3], *one); // reg[3] is zero when ioreg[2] is zero, else one
  reg[4] = _mm256_or_si256(reg[3], ioreg[0]);
  reg[2] = _mm256_and_si256(reg[2], reg[4]);
  reg[2] = _mm256_and_si256(reg[2], *one); // extract only lsb
  ioreg[0] = _mm256_sub_epi64(*zero, reg[2]); // all-ones if reg[2] was 0, else zero
}

//static void rej_msk_4x(rejection.vec, exp.vec);
static void rej_msk_4x(__m256i *rej, const __m256i *exp, const __m256i *sc)
{
  __m256i reg[16];
  size_t i;

  reg[15] = _mm256_load_si256(&nolsb_avx.vec); // ~1
  reg[14] = _mm256_load_si256(&consts_avx.vec[2]); // 1
  reg[13] = _mm256_load_si256(&zero_avx.vec);

  for (i = 0; i < NUM_GAUSSIANS; i += 2)
  {
    reg[0] = _mm256_load_si256(&rej[i]);
    reg[1] = _mm256_load_si256(&exp[i]);
    reg[2] = _mm256_load_si256(&sc[i]);
    reg[8] = _mm256_load_si256(&rej[i+1]);
    reg[9] = _mm256_load_si256(&exp[i+1]);
    reg[10] = _mm256_load_si256(&sc[i+1]);

    _rejcond(&reg[0], &reg[3], &reg[15], &reg[14], &reg[13]);
    _rejcond(&reg[8], &reg[3], &reg[15], &reg[14], &reg[13]);

    _mm256_store_si256(&rej[i], reg[0]);
    _mm256_store_si256(&rej[i+1], reg[8]);
  }
}

static const union {
  __m256i vec;
  uint64_t arr[4];
} minusone_avx = {
  .arr = {
    -1, -1, -1, -1
  }
};

static void sum_sqr_4x(uint64_t sqsum[2], const __m256i *sqr, const __m256i *rej, __m256i *len)
{
  size_t i, j;
  __m256i reg[16];
  union {
    __m256i vec[2];
    uint64_t arr[8];
  } tmp = {.arr={0}};

  reg[0] = _mm256_load_si256(&zero_avx.vec);
  reg[1] = _mm256_load_si256(&zero_avx.vec);
  reg[14] = _mm256_load_si256(&minusone_avx.vec);
  reg[15] = _mm256_load_si256(len);

  for (i = 0; i < NUM_GAUSSIANS; i += 2)
  {
    reg[2] = _mm256_load_si256(&rej[i+0]);
    reg[3] = _mm256_load_si256(&rej[i+1]);

    reg[ 6] = _mm256_load_si256(&sqr[2*i+0]);
    reg[ 7] = _mm256_load_si256(&sqr[2*i+1]);
    reg[ 8] = _mm256_load_si256(&sqr[2*i+2]);
    reg[ 9] = _mm256_load_si256(&sqr[2*i+3]);

    for (j = 0; j < 2; j++)
    {
      // subtract
      reg[15] = _mm256_add_epi64(reg[15], reg[j+2]);
      reg[13] = _mm256_cmpgt_epi64(reg[15], reg[14]); // compare if >= 0
      reg[j+2] = _mm256_and_si256(reg[j+2], reg[13]); // set to zero if < 0

      reg[2*j+6] = _mm256_and_si256(reg[2*j+6], reg[j+2]);
      reg[2*j+7] = _mm256_and_si256(reg[2*j+7], reg[j+2]);

      reg[0] = _mm256_add_epi64(reg[0], reg[2*j+6]);
      reg[1] = _mm256_add_epi64(reg[1], reg[2*j+7]);
    }
  }

  _mm256_store_si256(&tmp.vec[0], reg[0]);
  _mm256_store_si256(&tmp.vec[1], reg[1]);
  _mm256_store_si256(len, reg[15]);

  sqsum[0] += tmp.arr[0];
  sqsum[0] += tmp.arr[1];
  sqsum[0] += tmp.arr[2];
  sqsum[0] += tmp.arr[3];
  sqsum[1] += tmp.arr[4];
  sqsum[1] += tmp.arr[5];
  sqsum[1] += tmp.arr[6];
  sqsum[1] += tmp.arr[7];

  // renormalize
  sqsum[1] += sqsum[0] >> 48;
  sqsum[0] &= (1ULL<<48)-1;
}


/* writes the first len_l accepted values y of lane l to r_l */
static void move_to_mem_4x(
  fp96_76 *r0, fp96_76 *r1, fp96_76 *r2, fp96_76 *r3,
  const size_t len0, const size_t len1, const size_t len2, const size_t len3,
  const __m256i *ylo, const __m256i *yhi, const __m256i *rej
  )
{
  size_t i, l;
  fp96_76 *r[4] = {r0, r1, r2, r3};
  const size_t len[4] = {len0, len1, len2, len3};
  size_t ctr[4] = {0};
  uint64_t accepted[4], lo[4], hi[4];

  for (i = 0; i < NUM_GAUSSIANS; i++)
  {
    _mm256_storeu_si256((__m256i *)accepted, rej[i]);
    _mm256_storeu_si256((__m256i *)lo, ylo[i]);
    _mm256_storeu_si256((__m256i *)hi, yhi[i]);
    for (l = 0; l < 4; l++)
    {
      if (ctr[l] < len[l])
      {
        r[l][ctr[l]].limb48[0] = lo[l];
        r[l][ctr[l]].limb48[1] = hi[l];
        ctr[l] += accepted[l] & 1;
      }
    }
  }
}

void sample_gauss_N_4x(fp96_76 *r0, fp96_76 *r1, fp96_76 *r2, fp96_76 *r3, 
    uint8_t *signs0, uint8_t *signs1, uint8_t *signs2, uint8_t *signs3,
    fp96_76 *sqsum,  const uint8_t seed[CRHBYTES], 
    const uint16_t nonce0, const uint16_t nonce1, const uint16_t nonce2, const uint16_t nonce3,
    const size_t len0, const size_t len1, const size_t len2, const size_t len3) {
    size_t ctr0, ctr1, ctr2, ctr3;
    size_t bytecnt, i;
    ALIGNED_UINT8(CRHBYTES+2) buf[4];
    ALIGNED_UINT8(POLY_HYPERBALL_NBLOCKS_4X * STREAM256_BLOCKBYTES * 4) outbuf;
    ALIGNED_UINT8(STREAM256_BLOCKBYTES*2) outbuf2[4];
    ALIGNED_INT64(NUM_GAUSSIANS * 4) sample_candidates;
    ALIGNED_INT64(NUM_GAUSSIANS * 4) exp;
    ALIGNED_INT64(NUM_GAUSSIANS * 4) rejection;
    ALIGNED_INT64(NUM_GAUSSIANS * 4) cdt_hi;
    ALIGNED_INT64(NUM_GAUSSIANS * 4) y_lo;
    ALIGNED_INT64(NUM_GAUSSIANS * 4) y_hi;
    ALIGNED_INT64(NUM_GAUSSIANS * 8) sqr;
#ifndef HAETAE_USE_AES
    keccakx4_state state;
#else
    stream256_state state[4];
    uint16_t nonce[4] = {nonce0, nonce1, nonce2, nonce3};
#endif
    __m256i f;
    union {
      __m256i vec;
      int64_t arr[4];
    } len = {
      .arr = {len0, len1, len2, len3}
    };

    f = _mm256_loadu_si256((__m256i *)seed);
    _mm256_store_si256(buf[0].vec,f);
    _mm256_store_si256(buf[1].vec,f);
    _mm256_store_si256(buf[2].vec,f);
    _mm256_store_si256(buf[3].vec,f);
    f = _mm256_loadu_si256((__m256i *)&seed[32]);
    _mm256_store_si256(&buf[0].vec[1],f);
    _mm256_store_si256(&buf[1].vec[1],f);
    _mm256_store_si256(&buf[2].vec[1],f);
    _mm256_store_si256(&buf[3].vec[1],f);

    buf[0].coeffs[CRHBYTES+0] = nonce0;
    buf[0].coeffs[CRHBYTES+1] = nonce0 >> 8;
    buf[1].coeffs[CRHBYTES+0] = nonce1;
    buf[1].coeffs[CRHBYTES+1] = nonce1 >> 8;
    buf[2].coeffs[CRHBYTES+0] = nonce2;
    buf[2].coeffs[CRHBYTES+1] = nonce2 >> 8;
    buf[3].coeffs[CRHBYTES+0] = nonce3;
    buf[3].coeffs[CRHBYTES+1] = nonce3 >> 8;

#ifndef HAETAE_USE_AES
    shake256x4_absorb_once(&state, buf[0].coeffs, buf[1].coeffs, buf[2].coeffs, buf[3].coeffs, CRHBYTES + 2);
    shake256x4_squeezeblocks_vec(&outbuf.vec[0], POLY_HYPERBALL_NBLOCKS_4X, &state);
#else
    for (size_t i = 0; i < 4; i++)
    {
      if (len.arr[i] == 0)
      {
        continue;
      }
      stream256_init(&state[i], buf[i].coeffs, nonce[i]);
      stream256_squeezeblocks(&outbuf.coeffs[POLY_HYPERBALL_NBLOCKS_4X * i], POLY_HYPERBALL_NBLOCKS_4X, &state[i]); // TODO reorder bytes!
    }
#endif

    // copy signs
    for (size_t i = 0; i < len0 / 8; i++) {
        signs0[i] = outbuf.coeffs[(i % 8) + (i / 8) * 32 +  0];
        signs1[i] = outbuf.coeffs[(i % 8) + (i / 8) * 32 +  8];
        signs2[i] = outbuf.coeffs[(i % 8) + (i / 8) * 32 + 16];
        signs3[i] = outbuf.coeffs[(i % 8) + (i / 8) * 32 + 24];
    }

    // step 0: write CDT randomness into sample_candidates, 72 bit randomness into sqr, and rejection randomness into rejection
    preprocessing_x4(sample_candidates.vec, cdt_hi.vec, sqr.vec, rejection.vec, &outbuf.vec[4]); // first four vectors are just signs

    // step 1: sample from CDT distribution, store all results
    sample_gauss83_x4(sample_candidates.vec, cdt_hi.vec);

    // step 2: construct the sample candidates, compute sqr and input to exp approximation
    sample_candidates_x4(sample_candidates.vec, sqr.vec, exp.vec, y_lo.vec, y_hi.vec);

    // step 3: approximate exponential
    approx_exp_4x(exp.vec);

    // step 4: compute rejection mask
    rej_msk_4x(rejection.vec, exp.vec, sample_candidates.vec);

    // step 5: sum up sqr 
    sum_sqr_4x(&sqsum->limb48[0], sqr.vec, rejection.vec, &len.vec);
    
    // step 6: move accepted samples to correct memory positions
    move_to_mem_4x(r0, r1, r2, r3, len0-len0%N, len1-len1%N, len2-len2%N, len3-len3%N, y_lo.vec, y_hi.vec, rejection.vec);
    
    ctr0 = len.arr[0] > 0 ? len0-len.arr[0] : len0;
    ctr1 = len.arr[1] > 0 ? len1-len.arr[1] : len1;
    ctr2 = len.arr[2] > 0 ? len2-len.arr[2] : len2;
    ctr3 = len.arr[3] > 0 ? len3-len.arr[3] : len3;

    // copy the remaining bytes of each stream (byte t of lane l is at
    // (t / 8) * 32 + 8 * l + t % 8 in the interleaved output)
    bytecnt = POLY_HYPERBALL_NBLOCKS_4X * STREAM256_BLOCKBYTES - N/8 - NUM_GAUSSIANS * GAUSS_RAND_BYTES;
    {
      const size_t lens[4] = {len0, len1, len2, len3}, ctrs[4] = {ctr0, ctr1, ctr2, ctr3};
      for (size_t l = 0; l < 4; l++) {
        if (ctrs[l] >= lens[l])
          continue;
        for (i = 0; i < bytecnt; i++) {
          size_t t = N/8 + NUM_GAUSSIANS * GAUSS_RAND_BYTES + i;
          outbuf2[l].coeffs[i] = outbuf.coeffs[(t / 8) * 32 + 8 * l + t % 8];
        }
      }
    }

    while (ctr0 < len0 || ctr1 < len1 || ctr2 < len2 || ctr3 < len3)
    {
#ifndef HAETAE_USE_AES
        shake256x4_squeezeblocks(&outbuf2[0].coeffs[bytecnt], &outbuf2[1].coeffs[bytecnt], &outbuf2[2].coeffs[bytecnt], &outbuf2[3].coeffs[bytecnt], 1, &state);
#else
        if (ctr0 < len0)
        {
          stream256_squeezeblocks(&outbuf2[0].coeffs[bytecnt], 1, &state[0]);
        }
        if (ctr1 < len1)
        {
          stream256_squeezeblocks(&outbuf2[1].coeffs[bytecnt], 1, &state[1]);
        }
        if (ctr2 < len2)
        {
          stream256_squeezeblocks(&outbuf2[2].coeffs[bytecnt], 1, &state[2]);
        }
        if (ctr3 < len3)
        {
          stream256_squeezeblocks(&outbuf2[3].coeffs[bytecnt], 1, &state[3]);
        }
#endif
        bytecnt += STREAM256_BLOCKBYTES;

        ctr0 += sample_gauss(r0 + ctr0, sqsum, outbuf2[0].coeffs, bytecnt, len0 - ctr0, len0%N);
        ctr1 += sample_gauss(r1 + ctr1, sqsum, outbuf2[1].coeffs, bytecnt, len1 - ctr1, len1%N);
        ctr2 += sample_gauss(r2 + ctr2, sqsum, outbuf2[2].coeffs, bytecnt, len2 - ctr2, len2%N);
        ctr3 += sample_gauss(r3 + ctr3, sqsum, outbuf2[3].coeffs, bytecnt, len3 - ctr3, len3%N);

        if (ctr0 < len0 || ctr1 < len1 || ctr2 < len2 || ctr3 < len3)
        {
            size_t offset = (bytecnt / GAUSS_RAND_BYTES) * GAUSS_RAND_BYTES;
            size_t rem_bytes = bytecnt - offset;
            for (size_t i = 0; i < rem_bytes; i++)
            {
              outbuf2[0].coeffs[i] = outbuf2[0].coeffs[i + offset];
              outbuf2[1].coeffs[i] = outbuf2[1].coeffs[i + offset];
              outbuf2[2].coeffs[i] = outbuf2[2].coeffs[i + offset];
              outbuf2[3].coeffs[i] = outbuf2[3].coeffs[i + offset];
            }
            bytecnt = rem_bytes;
        }
    }
    renormalize(sqsum);
}
