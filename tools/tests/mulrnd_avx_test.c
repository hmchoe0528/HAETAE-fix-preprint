/* Checks mul_rnd13_avx of avx2/src/polyfix.c against the scalar
   fixpoint_mul_rnd13 on random and extreme inputs. */
#include "../../avx2/src/polyfix.c"
#include <stdio.h>
static uint64_t st = 0x8BADF00DDEADBEEFULL;
static uint64_t xr(void) { st ^= st << 13; st ^= st >> 7; st ^= st << 17; return st; }
int main(void) {
  const uint64_t M48 = (1ULL << 48) - 1, X1MAX = 167ULL << 24;
  static fp96_76 smp[N]; uint8_t sg[N / 8]; polyfix y; long bad = 0, n = 0;
  for (int rep = 0; rep < 20000; rep++) {
    fp96_76 s;
    int e = rep % 8;
    s.limb48[0] = e == 1 ? M48 : (e == 2 ? 0 : xr() & M48);
    s.limb48[1] = e == 3 ? M48 : (e == 4 ? (1ULL << 30) : (xr() >> (16 + xr() % 34)) | (1ULL << 30));
    s.limb48[1] &= M48;
    for (int j = 0; j < N; j++) {
      int f = (rep + j) % 16;
      smp[j].limb48[0] = f == 0 ? M48 : (f == 1 ? 0 : xr() & M48);
      smp[j].limb48[1] = f == 2 ? X1MAX - 1 : (f == 3 ? 0 : xr() % X1MAX);
    }
    for (int j = 0; j < N / 8; j++) sg[j] = (uint8_t)xr();
    mul_rnd13_avx(&y, smp, sg, &s);
    for (int j = 0; j < N; j++, n++)
      bad += y.coeffs[j] != fixpoint_mul_rnd13(&smp[j], &s, (sg[j / 8] >> (j % 8)) & 1);
  }
  printf("mul_rnd13_avx: %ld mismatches of %ld\n", bad, n);
  return bad != 0;
}
