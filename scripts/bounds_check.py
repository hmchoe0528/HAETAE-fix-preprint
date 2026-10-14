# Recomputes the numerical constants of the paper that depend only on the parameters
# and on the CDT of ref/src/sampler.c: query bounds, required precision, Renyi divergence
# of the (83,166)-CDT, discrete vs. rounded Gaussian, key condition, min-entropy.
# usage: python3 scripts/bounds_check.py     (from the root of the artifact)
import math, os, re, sys
from decimal import Decimal, getcontext
L2 = math.log2
ok = True
def check(c):
    global ok
    ok = ok and c
    return "ok" if c else "FAIL"

n, N, a = 256, 8192, 511
#        d = n(k+l), k, l, B, B', gamma, tau, alpha_h, p_ecd (measured), Delta (fftnorm2.py, rounded up), mu
SETS = {'HAETAE-120': (1536, 2, 4, 9846.02, 9838.98, 48.858, 58, 512, 0.9946, 313, 0),
        'HAETAE-180': (2304, 3, 6, 18314.98, 18307.70, 57.707, 80, 512, 0.9966, 460, 0),
        'HAETAE-260': (2816, 4, 7, 22343.66, 22334.95, 55.13, 128, 256, 0.9976, 380, 160)}

print("== Query bounds (Q_sign = 2^64)")
for s, (d, k, l, B, B1, g, tau, ah, pecd, Delta, mu) in SETS.items():
    f1 = 2 * math.exp(d * math.log(B / B1))
    r2 = math.floor(N * B + math.sqrt(d) / 2)
    restart = 1 - math.exp(d * math.log(N * B / r2))
    print(f"  {s}: 2(B/B')^d = {f1:.3f}, M = {f1 / pecd:.2f}; restart of the hyperball sampler <= {restart:.2e}")
M = 6.05
Qh = L2((1 + 2**-20) * M) + 64
Zh = sum(math.exp(-j * j / 512) for j in range(1000))
pbase = 16 * math.sqrt(math.pi / 2) / Zh
dmax = max(v[0] for v in SETS.values())
Qc = Qh + L2((1 + 2**-20) * (dmax + 2) / pbase)
Kreq = (1 + L2(a) + Qc) / 2
print(f"  Q_hyperball <= 2^{Qh:.3f}, 1/(4 Q_hyperball) = 2^{-2 - Qh:.3f}")
print(f"  p_base = {pbase:.5f} (Z_half = {Zh:.4f}); Q_cdt <= 2^{Qc:.3f}, 1/(4 Q_cdt) = 2^{-2 - Qc:.3f}")
print(f"  K_req = (1 + log2 511 + log2 Q_cdt)/2 = {Kreq:.3f}")
lam = 64
Llam = lam / (2 * lam - 1) + (2 * lam - 2) / (2 * lam - 1) * L2(math.e) / 4
print(f"  L_lambda at lambda = 64: {Llam:.4f} (decreasing in lambda)")
print(f"  2^-48/f_min = 2^{-48 - L2(math.exp(-333 / 512)):.2f}")

print("== (83,166)-CDT of ref/src/sampler.c")
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "ref", "src", "sampler.c")).read()
def table(name):
    body = re.search(name + r"\[[A-Z]*\] = \{(.*?)\};", src, re.S).group(1)
    return [int(x, 16) for x in re.findall(r"0x([0-9a-fA-F]+)", body)]
hi, lo = table("CDT83_HI"), table("CDT83_LO")
theta, w = 83, len(lo)
cdt = [((hi[i] if i < len(hi) else 2**19 - 1) << 64) + lo[i] for i in range(w)] + [2**theta]
getcontext().prec = 400
rho = [(-Decimal(x * x) / 512).exp() for x in range(2000)]
Z = sum(rho)
def renyi(c):
    s = sum((Decimal(c[x] - (c[x - 1] if x else 0)) / 2**theta) ** a * (rho[x] / Z) ** (1 - a) for x in range(len(c)))
    return float(((s.ln() / (a - 1)).exp() - 1).ln() / Decimal(2).ln())
r = renyi(cdt)
inc = all(cdt[i] < cdt[i + 1] for i in range(w))
print(f"  entries: {len(hi)} high words, {w} low words, increasing: {check(inc and w == 166)}")
print(f"  log2(R_511 - 1) = {r:.2f}; below 1/(4 Q_cdt) by {-2 - Qc - r:.2f} bits: {check(r < -2 - Qc)}")
# strict comparison (count of entries < S): one unit of mass moves from x = w to x = 0
strict = [c + 1 for c in cdt[:-1]] + [2**theta]
print(f"  with the strict comparison of v1.2.0 on this table: log2(R_511 - 1) = {renyi(strict):.2f}")

print("== Discrete vs. rounded Gaussian (sigma = 2^76)")
print(f"  tail cut: 4/(2 sigma) = 2^{L2(4) - 77:.1f}, 10.375/(2 sigma) = 2^{L2(10.375) - 77:.1f}; 2d = 2^{L2(2 * dmax):.2f}")
print(f"  security loss Q_cdt * 2^-154 * log2(e) = 2^{Qc - 154 + L2(L2(math.e)):.2f}")
print(f"  mass of 0 < |y| < 2^15, halved: 2^{L2(2**15 / (2**76 * math.sqrt(2 * math.pi))):.1f}")
for s, (d, *_) in SETS.items():
    kk = d + 2
    lm = L2(math.exp(-kk * ((math.sqrt(3) - 1) / 2) ** 2) + math.exp(-9 * kk / 64))
    print(f"  {s}: Pr[||g||^2 outside [(d+2)/4, 2(d+2)]] <= 2^{lm:.1f}")

print("== Key condition")
for s, (d, k, l, B, B1, g, tau, ah, pecd, Delta, mu) in SETS.items():
    slack = math.floor(B * B) - math.floor(B1 * B1) - tau * g * g
    ex = tau * Delta / n
    exm = tau * (Delta - mu) / n
    print(f"  {s}: slack = {slack:.1f}, excess tau*Delta/n = {ex:.1f}, with mu = {mu}: {exm:.1f}: {check(exm <= slack)};"
          f" tau*2^14 > gamma^2 n: {check(tau * 2**14 > g * g * n)}")

print("== Commitment min-entropy")
for lam in (128, 192, 256):
    t1 = 2 * (lam + 1 + 64 + L2(M) + L2(2**64 * (1 + M) + 1) / 2)
    t2 = 2 * (lam + 1 + L2(2**64 + 1) + (64 + L2(M)) / 2)
    print(f"  lambda = {lam}: alpha >= {math.ceil(max(t1, t2))} needed")
lg = lambda x: math.lgamma(x + 1) / math.log(2)
for s, (d, k, l, B, B1, g, tau, ah, *_) in SETS.items():
    al = (d * L2(B - math.sqrt(d) / (2 * N)) + k * n * L2(math.sqrt(math.pi)) - k * n * L2(ah / 2 + 1)
          - n * l * L2(B + math.sqrt(n * l)) - lg(d / 2) + lg(n * l / 2))
    print(f"  {s}: alpha >= {al:.1f}")
print("ok" if ok else "FAIL")
sys.exit(0 if ok else 1)
