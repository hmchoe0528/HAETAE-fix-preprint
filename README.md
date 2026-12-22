# Rounding the Security in HAETAE's Hyperball Sampler
This repository provides code accompanying the paper [Rounding the Security in HAETAE's Hyperball Sampler](https://ia.cr/2026/3515), written by Hyeongmin Choe (University of Luxembourg) and Julien Devevey (ANSSI).

The repository consists of reference and AVX2 implementations of HAETAE with the six changes of the paper, their tests, the scripts behind the numerical claims, and the logs behind the numbers of the paper.
Sections, lemmas, tables, and figures below refer to the paper.

| path | content |
|---|---|
| `ref/`, `avx2/` | the public reference v1.1.2 and the AVX2 release of 2024-07-04, with the changes |
| `baselines/` | the public releases, unmodified (sources below) |
| `tools/check.sh`, `tools/kat/`, `tools/tests/` | functional tests |
| `tools/artifact.sh`, `tools/perf/` | the measurements of the paper ([`tools/perf/README.md`](tools/perf/README.md)) |
| `scripts/` | numerical checks |
| `results/` | the logs behind the numbers of the paper |

## Sources and licenses

All releases were downloaded from the HAETAE website, <https://kpqc.cryptolab.co.kr/haetae>, which links to the archives on Google Drive.

| directory | release | archive (link of the website) | taken from the archive |
|---|---|---|---|
| `baselines/haetae-1.1.2-ref` | reference v1.1.2 | [HAETAE-1.1.2](https://drive.google.com/uc?export=download&id=1rgVckJYPws-dJSDSDC3jxK299p3FLHeI) | `reference_implementation/`, `LICENSE` |
| `baselines/haetae-1.2.0-ref` | reference v1.2.0 | [HAETAE-1.2.0](https://drive.google.com/open?id=1pW6YS1wZ1gm8Neb8pY5EyYTkkdRIDmJ6&usp=drive_fs) | `reference_implementation/`, `LICENSE` |
| `baselines/haetae-avx2-2024-07-04` | AVX2 release of 2024-07-04 | [HAETAE_implem_24.07.04_v3.0.zip](https://drive.usercontent.google.com/uc?id=12DavfQBx0bNyi0bjbgj7sFwAfz9k9wQD&export=download) | `implem/avx2/`, `implem/license.txt` (as `LICENSE`); the symbolic links of `avx2/` to `implem/ref/` are replaced by their targets |

Everything except `scripts/gen_galactics.sage` is under the MIT license ([`LICENSE`](LICENSE), with `avx2/license.txt` for the AVX2 release): the public releases and the parts of `ref/` and `avx2/` taken from them are by Team HAETAE, and our modifications and additions are by us. Since `ref/` and `avx2/` are built on the public releases, they keep the names and texts of those releases, unchanged: the symbol prefix `cryptolab_haetae_` (also in the Valgrind logs in `results/`), "Team HAETAE" in the licenses, and the README of `ref/` ("our official website"). `scripts/gen_galactics.sage` is not ours and not under that license: it is a Python 3 port of the polynomial generation script of the GALACTICS companion code (<https://github.com/espitau/GALACTICS>, which states no license); its header lists the changes.

## Changes

Each of the six changes of the paper is one commit, Change 1 to Change 6 in this order (`2481b17` to `aac7445`).
The commit `ee6bd6b` aligns the AVX2 release with the interface of v1.1.2 and is not a change of the paper.

The commit messages give the section numbers of an earlier version of the paper; the Changes keep their numbers, and the table below gives the current sections.
For each change, the table lists the functions it modifies in `ref/src`, `ref/include` and in `avx2/src`, `avx2/include`; "as ref" means that the change modifies the same functions in both `ref/` and `avx2/`.

| | Sec. | change | ref | avx2 | tests |
|---|---|---|---|---|---|
| Change 1 | 5.1 | degree-10 exponential with ceiling products | `approx_exp` (`sampler.c`), `smulh48` (`fixpoint.h`) | as ref; `approx_exp_4x`, `smulh48c_avx` (`samplerx4.c`) | `exp_avx_test.c` |
| Change 2 | 5.2 | (83,166)-CDT with &le; counting | `CDT83_HI`, `CDT83_LO`, `sample_gauss83`, `sample_gauss_sigma76` (`sampler.c`) | as ref; the tables, `sample_gauss83_x4`, `preprocessing_x4`, `sample_candidates_x4` (`samplerx4.c`) | `sampler_avx_test.c`, `cdt_scalar_test.c`, `ct_cdt.sh` |
| Change 3 | 5.4 | closed ball in the second rejection test | comparison with `HAETAE_B0SQ * HAETAE_LN * HAETAE_LN - 1` (`crypto_sign_signature_internal`, `sign.c`) | comparison with `B0SQ * LN * LN - 1` (`sign.c`) | known-answer tests |
| Change 4 | 5.4 | full-precision Gaussian values in the scaling and the zero test | `sample_gauss_sigma76`, `sample_gauss`, `sample_gauss_N` (`sampler.c`), `fixpoint_mul_rnd13` (`fixpoint.c`), `polyfixveclk_sample_hyperball` (`polyfix.c`) | as ref; `sample_candidates_x4`, `sample_gauss_N_4x` (`samplerx4.c`), `mul_rnd13_avx` (`polyfix.c`) | `hyperball_test.c` |
| Change 5 | 5.4 | rescaled Newton inverse square root | `fixpoint_newton_invsqrt_scaled`, `fixpoint_square_rnd` (`fixpoint.c`), its call in `polyfixveclk_sample_hyperball` (`polyfix.c`) | as ref | `newton_test.c`, `newton_check.py` |
| Change 6 | 6.1 | singular value: ties, 64-bit saturated accumulation, key-generation margin | `polyvecmk_sk_singular_value`, `sqabs64` (`polyvec.c`), `HAETAE_SV_MARGIN` (`params.h`, `crypto_sign_keypair_internal` in `sign.c`) | `polyvecmk_sqsing_value`, `sqabs_add64_avx` (`polyvec.c`), `HAETAE_SV_MARGIN` as ref | `sv_test.c`, `sv_tie_repro.c`, `ct_sv_select.sh` |

The tests are in `tools/tests/` and run by `tools/check.sh`.

Three further commits speed up the code without changing its output (Sec. 7): the scalar CDT lookup counts the borrows of the tail (`1103b48`), the AVX2 CDT lookup compares two vectors per table entry (`4318384`), and the full-precision scaling is vectorized in AVX2 (`7899843`, tested by `mulrnd_avx_test.c`).

## Running

Linux on x86_64 with AVX2 (Ubuntu: `sudo apt install -y build-essential clang git valgrind libssl-dev python3 python3-numpy linux-tools-common linux-tools-$(uname -r)`).

```sh
tools/check.sh            # known-answer tests, ref == avx2, the tests of the changes (200000 keys per parameter set in the singular-value tie test)
tools/check.sh 2000       # the same with 2000 keys
tools/artifact.sh quick   # all measurements of the paper, short pass (about 20 minutes; needs sudo)
tools/artifact.sh         # the same in full (about 1 to 2 hours)
```

`tools/artifact.sh` writes `results/artifact-<date>[-quick]/`; its `SUMMARY.txt` lists each step as `ok`, `FAIL`, or `skip` (no AVX2 on the CPU) and ends with the tables of medians and ratios. The expected hashes of the known-answer tests (`tools/kat/expected-sha256.txt`) are those of the public v1.2.0, which `ref/` and `avx2/` reproduce (`01-kat.txt` in the table below). The linker warning about a missing `.note.GNU-stack` section comes from the assembly files of the AVX2 release and is harmless.

Numerical checks, from the root of the repository: `python3 scripts/<name>.py`, `sage scripts/<name>.sage` (SageMath 10.9).

| script | computes |
|---|---|
| `gen_galactics.sage` | the degree-10 polynomial of the exponential (output: `res_gen_galactics.txt`) |
| `exp_poly_check.sage` | that polynomial against the exponential: the coefficients of `sampler.c`, K, delta, K' (Theorem 3), and the precision of constraint 1 of Theorem 2 (Sec. 5.1) |
| `cdt_search.py` | the search for the CDTs of Table 2 by dynamic programming (Sec. 5.2); checks that the (83,166) result is the table of `sampler.c` |
| `fftnorm2.py`, `fft_check.py` | the error of the fixed-point FFT and the bound Delta on the singular value (Lemma 9); integer-exact emulation of `fft.c` against that bound |
| `verify_paper_numbers.py` | all numerical claims of the paper, in the order of the paper, each compared with the printed value (exit code 0 iff no FAIL; the values of Delta and K' are taken from `fftnorm2.py` and `exp_poly_check.sage`). The paper rounds each printed value in the safe direction (up for upper bounds, down for lower bounds), so recomputing a value from printed intermediate values may differ in the last digit; the script follows the unrounded chain |

## Logs

Intel Core i7-1265U (performance core at 1.8 GHz), Ubuntu 26.04, gcc 15.2, clang 21; Turbo Boost and SMT off, performance governor; core cycles from the performance counter.

| log in `results/` | used for |
|---|---|
| `artifact-20261008-081926-69cb739/04-timing-*.txt`, `04-keygen-*.txt` | cycles of key generation, signing, verification (Table 3) |
| `stack-20261015-072411.txt` | peak stack of key generation, signing, verification (Table 3; `tools/perf/stack.sh`) |
| `artifact-20261008-081926-69cb739/05-sampler.txt` | cost of the Gaussian sampler per sample |
| `artifact-20261008-081926-69cb739/03-constant-time.txt`, `03-valgrind.txt` | constant-time checks |
| `artifact-20261008-081926-69cb739/01-kat.txt`, `02-equality.txt` | known-answer tests, ref == avx2, comparison with v1.2.0 |
| `components-20261008-115612.txt` | components of the signing time (Figure 2) |
| `cdtx4-20261007-134359.txt` | variants of the AVX2 CDT lookup (`tools/perf/cdtx4_variants.c`) |
| `ecd-20261211-110100.txt` | signing iterations per signature, norm factor, and encoding acceptance p_ecd behind M = 6.05 (App. D.1; `tools/perf/bench_ecd.sh`, `ecd_count.c`; 1000 keys x 1000 signatures) |

The logs were produced in the repository in which the work was done, with an earlier version of the scripts; the commit hashes in the logs refer to that repository:

- `229ef76`: the reference v1.1.2 and the AVX2 release of 2024-07-04, unmodified;
- `f8cc3d1`: the same, with the AVX2 release aligned with v1.1.2 (here: `baselines/haetae-1.1.2-ref`, and `baselines/haetae-avx2-2024-07-04` with `tools/perf/avx2-aligned.diff`);
- `69cb739`: the `ref/` and `avx2/` of this repository, apart from one comment in each `params.h`;
- `5325fb8`: exactly the `ref/` and `avx2/` of this repository.

The log `ecd-20261211-110100.txt` was measured separately.
The 6.141 hyperball samples per signature of HAETAE-120 (mode2) in `components-20261008-115612.txt` do not contradict M = 6.05: M bounds the expected number, and 6.141 is a sample mean over only 10^4 signatures for the timing breakdown (standard error about 0.06), whereas `ecd-20261211-110100.txt` measures 6.02 over 10^6 signatures.

Valgrind reports nothing except in one build, which `SUMMARY.txt` therefore lists as failed: clang at `-Os` compiles the function `minmax` of the singular-value computation, unchanged from v1.1.2, to a branch on the sign. The default builds use `-O3`. In `03-constant-time.txt`, the first part lists the conditional branches of the compiled scalar CDT lookup; the branches that the log reports as "not on a loop counter" compare a table pointer with its end and do not depend on the input. Constant time is decided by the Valgrind part of the log.

## Use of language models

As stated in the paper, the authors used large language models as auxiliary tools under their supervision: Claude Opus 5 and 5.5 for summarizing and comparing the public implementations, and for generating verification scripts, tests, and benchmark tools on top of them. Every output was checked, edited, and confirmed by the authors, who take full responsibility for the contents of this repository.
