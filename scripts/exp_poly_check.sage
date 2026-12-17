# The degree-10 polynomial of approx_exp against exp(-z) on [0, 333/512]:
# the numbers of the paper for the ceiling polynomial evaluation (K, the
# largest deficit f - P, delta, K', and constraint 1 of Theorem 2; Sec. 5.1).
#   1. the coefficients c_1..c_10 of ref/src/sampler.c are the output of
#      gen_galactics.sage (res_gen_galactics.txt) rounded up to multiples of
#      2^-48, and c_0 = 2^48 + delta with delta = 1
#   2. K and the largest deficit of P (the polynomial with delta = 0), with
#      300-bit arithmetic; the extrema of P/f - 1 are at the roots of P + P'
#   3. K' of the theorem, the precision K and the relative error delta of
#      constraint 1 (input rounding and the reserved lowest bit included), and
#      the ratio Horner(P_c, xi) / (2^48 exp(-xi/2^48)) at random inputs xi,
#      with the ceiling products of the code
# usage: sage scripts/exp_poly_check.sage [number of random inputs, default 200000]
import os, re, sys

HERE = os.path.dirname(os.path.abspath(sys.argv[0]))
N = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
ETA = 48; ZMAX = 333 * 2^ETA // 512; DELTA = 1; D = 10
F = RealField(300)
R.<z> = QQ[]
ok = True

# 1. coefficients
d = [None] * (D + 1)
for i, n, s in re.findall(r"d_(\d+) = (-?\d+) \* 2\^(-?\d+)", open(os.path.join(HERE, "res_gen_galactics.txt")).read()):
    d[int(i)] = QQ(int(n)) * QQ(2)^int(s)
c = [ceil(2^ETA * x) for x in d]
src = open(os.path.join(HERE, "..", "ref", "src", "sampler.c")).read()
src = src[src.index("approx_exp(const uint64_t x)"):]
code = [None] * (D + 1)
for sign, n, i in re.findall(r"r = (?:smulh48\(r, x\) )?([+-] )?(\d+)LL; /\* c_(\d+) \*/", src)[:D + 1]:
    code[int(i)] = -int(n) if sign.strip() == "-" else int(n)
same = code == [c[0] + DELTA] + c[1:]
ok &= same
print("coefficients of sampler.c == ceil(2^48 * generated), c_0 + %d: %s" % (DELTA, "yes" if same else "NO"))

# 2. K and the deficit of P = sum_i c_i 2^-48 z^i
P = sum(QQ(c[i]) / 2^ETA * z^i for i in range(D + 1))
zmax = QQ(ZMAX) / 2^ETA
f = lambda x: exp(-F(x))

def bisect(g, a, b):  # root of g in [a, b], g(a) g(b) < 0
    ga = g(a)
    for _ in range(300):
        m = (a + b) / 2; gm = g(m)
        if (gm > 0) == (ga > 0): a, ga = m, gm
        else: b = m
    return a

def extrema(dg, steps=4096):  # endpoints and the zeros of dg in [0, zmax]
    xs = [F(zmax) * k / steps for k in range(steps + 1)]
    pts = [xs[0], xs[-1]]
    for a, b in zip(xs, xs[1:]):
        if (dg(a) > 0) != (dg(b) > 0): pts.append(bisect(dg, a, b))
    return pts

rel = lambda x: P(x) / f(x) - 1  # derivative: (P + P')(x) exp(x)
PP = P + P.derivative(); dP = P.derivative()
e = max(abs(rel(x)) for x in extrema(lambda x: PP(x)))
K = -log(e, 2)
u = max(f(x) - P(x) for x in extrema(lambda x: -f(x) - dP(x)))
print("K = %.2f   (|P/f - 1| <= 2^-K on [0, 333/512])" % K)
print("largest deficit f - P = 2^%.2f, times 2^48 = %.4f <= delta = %d" % (log(u, 2), u * 2^ETA, DELTA))
ok &= bool(u * 2^ETA <= DELTA)

# 3. K' and the evaluation of the code
fmin = f(zmax)
Kp = K - log(1 + (DELTA + 1 / (1 - F(zmax))) / (fmin * F(2)^(ETA - K)), 2)
print("K' = %.2f   (f_min = %.3f, 1/(1 - z_max) = %.3f)" % (Kp, fmin, 1 / (1 - F(zmax))))
# constraint 1: input rounded to 2^-48 (factor exp(+-2^-49)), lowest bit of the uniform reserved (1 + 2^-48/f_min)
Kc = -log((1 + F(2)^-Kp) * (1 + F(2)^-ETA / fmin) * exp(F(2)^-49) - 1, 2)
dlt = (F(2)^-Kc + F(2)^-49) / (1 - F(2)^-49)
print("constraint 1: eps = 2^-49, K = %.2f, delta = (2^-K + eps)/(1 - eps) = 2^%.2f   (rounded down / up)"
      % (floor(100 * Kc) / 100, ceil(100 * log(dlt, 2)) / 100))

def horner(xi):
    r = code[D]
    for j in range(D - 1, -1, -1): r = -((-r * xi) >> ETA) + code[j]
    return r

set_random_seed(0)
lo = hi = None
for xi in [0, 1, ZMAX - 1, ZMAX] + [ZZ.random_element(ZMAX + 1) for _ in range(N)]:
    q = horner(xi) / (f(QQ(xi) / 2^ETA) * 2^ETA) - 1
    lo = q if lo is None else min(lo, q); hi = q if hi is None else max(hi, q)
inside = bool(lo >= 0 and hi <= F(2)^-Kp)
ok &= inside
print("Horner(P_c, xi) / (2^48 f) - 1 at 0, 1, Z_max - 1, Z_max and %d random xi: min = %.3e, max = 2^%.2f; in [0, 2^-K']: %s"
      % (N, lo, log(hi, 2), "yes" if inside else "NO"))
print("ok" if ok else "FAIL")
sys.exit(int(0) if ok else int(1))
