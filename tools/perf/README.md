# Measurements

Linux on x86_64. To leave the machine unchanged, boot it from an Ubuntu live USB ("Try Ubuntu").

## Preparing a live session
```sh
sudo add-apt-repository -y universe && sudo apt update
sudo apt install -y build-essential clang git valgrind libssl-dev python3 python3-numpy linux-tools-generic linux-tools-$(uname -r)
```
A dpkg error at the end of `apt install` (kernel tools on a live session) can be ignored if `perf --version` and `valgrind --version` work.

## Running
```sh
tools/artifact.sh quick        # a short pass first (about 20 minutes; needs sudo)
tools/artifact.sh              # everything reported in the paper, about 1 to 2 hours
```
`tools/artifact.sh` writes one directory `results/artifact-<date>[-quick]/` with the environment, the known-answer tests, the equality and constant-time checks, the timings, the peak stack, and a `SUMMARY.txt` with the pass/fail of each step and the table of medians and ratios.
The steps can also be run one by one. The tree `current` is the `ref/` and `avx2/` of this repository, and `avx2-aligned` is the AVX2 release of 2024-07-04 aligned with v1.1.2 (`avx2-aligned.diff`).

| script | what it does |
|---|---|
| `bench.sh setup` | Turbo Boost off, SMT off, performance governor, access to the cycle counter |
| `sysinfo.sh` | frequency settings, power supply, and the frequency of the core under load |
| `bench.sh [tree ...]` | cycles of keygen / sign / verify, ref and avx2, three parameter sets (trees: `current`, `avx2-aligned`, or a directory of `baselines/`; default: v1.1.2, `avx2-aligned`, `current`) |
| `bench_sampler.sh` | per-sample cost of the scalar sampler and of the AVX2 sampler, CDT variants |
| `bench_components.sh` | signing time of the five implementations (ref: v1.1.2, v1.2.0, `current`; avx2: the release of 2024-07-04, `current`) split into randomness, CDT lookup, rest of the Gaussian sampler, scaling, rest (`sign_breakdown.c`) |
| `stack.sh [tree ...]` | peak stack of keygen / sign / verify by stack painting (`stack.c`, the counts of `bench.c`), static size and largest stack frames (trees as `bench.sh`; default: v1.1.2, v1.2.0, `avx2-aligned`, `current`) |
| `bench_keygen.sh` | key generation only, 20000 keys |
| `bench_cdtx4.sh` | candidate implementations of the AVX2 CDT step and instruction throughput probes; saves the compiled code |
| `bench_ecd.sh` | signing iterations per signature, norm factor, and encoding acceptance, per key and in total (`ecd_count.c`); `KEYS` and `SIGS` set the counts |
| `../tests/ct_cdt.sh` | constant-time checks of the scalar CDT lookup (static, and valgrind) |
| `../tests/ct_sampler.sh` | valgrind with undefined inputs: samplers, inverse square root, scaling, singular value |

## Notes
- Cycles are core cycles from the performance counter (`cycles.h`), not TSC ticks: with Turbo Boost off a core may run below the TSC rate, and TSC-based counts are then too high by that factor.
- The benchmark core is chosen in `common.sh` (a performance core on hybrid CPUs); override with `CORE=n`.
- Repeated runs should agree within about 1 % for signing and verification.
