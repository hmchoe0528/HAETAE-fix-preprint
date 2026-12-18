# Recomputes the numerical claims of the paper "Rounding the Security in HAETAE's
# Hyperball Sampler" from the parameters, the measured inputs listed in S0, and the
# CDT of ref/src/sampler.c, in the order of the paper; each claim is compared with
# the value printed in the paper.
# usage (from the root of the repository; exit code 0 iff no FAIL):
#   python3 scripts/verify_paper_numbers.py [--only S1..S10] [--verbose] [--sanity] [--root DIR]
#   --only SEC   print one section only (S1-S10, S6b; all sections still run)
#   --verbose    print intermediate values           --sanity   also run S9 (random test of Lemma 3)
#   --root DIR   directory containing ref/src/sampler.c (else the DP rebuilds the CDT)
# Output: id  computed  printed  kind  status  where  [note]
#   status: OK | LOOSE (safe, at least one digit coarser than needed) | FAIL
#   kind: up / down (rounded up / down at the printed digits: upper / lower bound),
#         eq (nearest), ub / lb (coarser bounds), ok (boolean)
#   log2 values are compared in log2 (e.g. -80.53 for log2(R - 1)).
# Rounding: the paper prints each value rounded at its printed digits in the safe direction
#   (up for upper bounds, down for lower bounds). Intermediate values are rounded as well, so
#   recomputing a later value from the printed intermediate ones may differ in the last digit.
#   This script follows each chain from the unrounded values, except where the paper itself
#   continues with a stated bound (e.g. chi_N = 2^-73.5); the `computed` column gives the exact value.
# Sections: S0 inputs | S1 M | S2 exponential | S3-S6 Reductions 1-4 | S6b M in the
#   hybrid schemes | S7a constraints 1-4 of Theorem 2 | S7 composition | S8 premises
#   | S10 small printed values | S9 sanity (optional)
# Pure Python 3 standard library.

# %%
import argparse, math, os, re, sys
from decimal import Decimal as D, getcontext, ROUND_HALF_UP, ROUND_FLOOR, ROUND_CEILING, localcontext
from fractions import Fraction

getcontext().prec = 150
ap = argparse.ArgumentParser()
ap.add_argument("--only", help="print only the claims of this section, e.g. S3")
ap.add_argument("--verbose", action="store_true", help="print intermediate values")
ap.add_argument("--sanity", action="store_true", help="also run S9 (random test of Lemma 3)")
ap.add_argument("--root", help="directory containing ref/src/sampler.c")
ARGS, _ = ap.parse_known_args()   # parse_known_args: also runs as a notebook
HERE = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()

ONE, TWO = D(1), D(2)
LN2 = TWO.ln()


def p2(x):            # 2^x
    return TWO ** D(x)


def lg(x):            # log2 of a positive Decimal
    return D(x).ln() / LN2


def dpi():            # pi to the current precision (Python decimal docs recipe)
    with localcontext() as c:
        c.prec += 2
        three = D(3)
        lasts, t, s, n, na, d, da = 0, three, 3, 1, 0, 0, 24
        while s != lasts:
            lasts = s
            n, na = n + na, na + 8
            d, da = d + da, da + 32
            t = (t * n) / d
            s += t
    return +s


PI = dpi()
E = ONE.exp()
LOG2E = ONE / LN2


def step2(M, R):
    """Lemma 3: R_a(P'||P) <= 1/(1 - M(1 - 1/R)), if M(1 - 1/R) < 1."""
    den = ONE - D(M) * (ONE - ONE / R)
    assert den > 0, "Lemma 3 hypothesis M(1 - 1/R) < 1 fails"
    return ONE / den


def bisect(ok, lo, hi, it=80):
    """Largest x in [lo, hi] with ok(x), for ok monotone (True below the threshold)."""
    lo, hi = D(lo), D(hi)
    assert ok(lo) and not ok(hi)
    for _ in range(it):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if ok(mid) else (lo, mid)
    return lo


def vprint(*a):
    if ARGS.verbose and (not ARGS.only or ARGS.only == SECTION[0]):
        print("   ", *a)


# %% [markdown]
# ## claim helper and label numbering

# %%

CLAIMS = []
RAW = {}        # claim id -> computed value (for notebooks / tools)
SECTION = ["S0"]


def where(file, *labels):
    return ", ".join(labels)


def claim(cid, value, printed, kind, wh, note=""):
    sec = SECTION[0]
    if kind == "ok":
        status, shown = ("OK" if value else "FAIL"), str(bool(value))
    else:
        v = value if isinstance(value, D) else D(repr(value))
        p = D(printed)
        ulp = D(1).scaleb(p.as_tuple().exponent)
        want = None
        if kind in ("eq", "up", "down"):
            mode = {"eq": ROUND_HALF_UP, "up": ROUND_CEILING, "down": ROUND_FLOOR}[kind]
            want = v.quantize(ulp, rounding=mode)
            status = "OK" if want == p else "FAIL"
        elif kind == "ub":
            status = "OK" if v <= p else "FAIL"
            status = "LOOSE" if status == "OK" and p - v >= ulp else status
        elif kind == "lb":
            status = "OK" if v >= p else "FAIL"
            status = "LOOSE" if status == "OK" and v - p >= ulp else status
        else:
            raise ValueError(kind)
        digits = max(4, -p.as_tuple().exponent + 3)
        shown = (f"{float(v):.{digits}f}" if D("1e-3") <= abs(v) < D("1e6") or v == 0 else f"{float(v):.4e}")
        if status == "FAIL" and want is not None:
            note = f"-> {want}" + (f"; {note}" if note else "")
    RAW[cid] = value
    CLAIMS.append((sec, cid, shown, printed, kind, status, wh, note))


def section(name, title):
    SECTION[0] = name
    if ARGS.verbose and (not ARGS.only or ARGS.only == name):
        print(f"== {name}: {title}")


# %% [markdown]
# ## S0. INPUTS (nothing computed here; every input has its source)

# %%
section("S0", "inputs")
n_ring, N, Q_SIGN_LOG = 256, 8192, 64                # ring degree n, scale N, Q_sign = 2^64
SIGMA_LOG, KAPPA_LOG = 76, 72                         # sigma = 2^76, kappa = 2^72 (sigma/kappa = 16)
a = 511                                               # Renyi order 2*256 - 1, used for all sets (conservative)
M_FLAT = D("6.05")                                    # Sec. 2.7, App. D.1
TH = p2(-2 - Q_SIGN_LOG)                              # Lemma 1: r_a <= 1 + 1/(4 Q_sign) = 1 + 2^-66
# Per set: d = n(k+l), k, l, B, B', gamma, tau, alpha_h, Delta (fftnorm2.py, rounded up; Lemma 9), mu,
#          p_ecd (measured, rounded down; App. D.1), p_ecd measured, n_hyper measured.
# Measured: results/ecd-20261211-110100.txt (tools/perf/bench_ecd.sh, 10^3 keys x 10^3 sigs, i7).
SETS = {
    "120": dict(d=1536, k=2, l=4, B=D("9846.02"), B1=D("9838.98"), gamma=D("48.858"), tau=58, ah=512,
                Delta=313, mu=0, p_ecd=D("0.994"), p_ecd_meas=D("0.99461"), n_hyper=D("6.022"), s_newton=10),
    "180": dict(d=2304, k=3, l=6, B=D("18314.98"), B1=D("18307.70"), gamma=D("57.707"), tau=80, ah=512,
                Delta=460, mu=0, p_ecd=D("0.996"), p_ecd_meas=D("0.99656"), n_hyper=D("5.020"), s_newton=12),
    "260": dict(d=2816, k=4, l=7, B=D("22343.66"), B1=D("22334.95"), gamma=D("55.13"), tau=128, ah=256,
                Delta=380, mu=160, p_ecd=D("0.997"), p_ecd_meas=D("0.99759"), n_hyper=D("6.015"), s_newton=12),
}
for S in SETS.values():
    S["n"] = S["d"] + 2                               # samples per hyperball trial (mathsf{n} = d + 2)
EPS_SLACK_LOG = D("-49")  # constraint 1 slack eps <= 2^-49: input rounded to 2^-48 (Sec. 5.1)
K_PRIME = D("45.03")      # Theorem 3: K' of the polynomial, from scripts/exp_poly_check.sage
CHI_N_LOG = D("-73.5")    # Lemma 7: chi_N = 2^-73.5
E6_LOG = D("-38.6")       # Lemma 7: |e_6| <= 2^-38.6
RESTART_MAX = D("8.2e-4")  # App. D.1, used as 1 - (acceptance of a hyperball trial) in R4

# %% [markdown]
# ## S1. Parameters and M -- Sec. 2.7, App. D.1, Lemma 10, Remark 1 (first part)

# %%
section("S1", "M and its factors")
W_SUPP = ""
for s, S in SETS.items():
    d, B, B1 = S["d"], S["B"], S["B1"]
    NB, NB1 = N * B, N * B1
    half = D(d).sqrt() / 2
    z_cont = 2 * (B / B1) ** d
    z_disc = 2 * ((NB + half) / (NB1 - half)) ** d                       # Lemma 10, radii NB, NB'
    rF = N * D(int((B * B).to_integral_value(ROUND_FLOOR))).sqrt()      # N sqrt(floor(B^2)), as in the code (B0SQ * LN^2)
    rF1 = N * D(int((B1 * B1).to_integral_value(ROUND_FLOOR))).sqrt()
    z_floor = 2 * ((rF + half) / (rF1 - half)) ** d                      # same with the floored squared radii
    z = max(z_disc, z_floor)
    r2 = D(int((NB + half).to_integral_value(ROUND_FLOOR)))             # r'' = floor(NB + sqrt(d)/2)
    restart = 1 - ((rF - half) / r2) ** d                               # rigorous: acceptance >= ((N sqrt(floor(B^2)) - sqrt(d)/2)/r'')^d
    r_z = z / S["p_ecd"]
    M_s = r_z / (1 - restart)
    S.update(z_cont=z_cont, z=z, restart=restart, r_z=r_z, M=M_s, r2=r2)
    vprint(f"{s}: z_cont {float(z_cont):.6f}, z_disc {float(z_disc):.6f}, z_floor {float(z_floor):.6f}, "
           f"restart {float(restart):.3e}, r_z {float(r_z):.6f}, M {float(M_s):.6f}")
    w = where(W_SUPP, "App. D.1", "Lemma 10")
    claim(f"S1.z_cont.{s}", z_cont, {"120": "6.000", "180": "4.999", "260": "5.996"}[s], "eq", w)
    claim(f"S1.z_disc.{s}", z, {"120": "6.005", "180": "5.003", "260": "6.001"}[s], "ub", w,
          "max of the NB/NB' and floored-radius versions")
    claim(f"S1.z_excess.{s}", z / z_cont - 1, "0.0009", "ub", w, "'by less than 0.09%'")
    claim(f"S1.restart.{s}", restart, "8.2e-4", "ub", where(W_SUPP, "App. D.1"))
    w = where(W_SUPP, "App. D.1", "Remark 1")
    claim(f"S1.r_z.{s}", r_z, {"120": "6.042", "180": "5.024", "260": "6.020"}[s], "ub", w)
    claim(f"S1.M.{s}", M_s, {"120": "6.046", "180": "5.027", "260": "6.024"}[s], "ub", w)
    claim(f"S1.M_le_6.05.{s}", M_s, "6.05", "ub", where(W_SUPP, "App. D.1", "Sec. 2.7"))
    w = where(W_SUPP, "App. D.1")
    claim(f"S1.p_ecd_floor.{s}", S["p_ecd_meas"].quantize(D("0.001"), rounding=ROUND_FLOOR) == S["p_ecd"],
          "p_ecd rounded down", "ok", w)
    claim(f"S1.n_hyper_le_M.{s}", S["n_hyper"] <= M_s, "measured n_hyper <= M", "ok", w,
          "cross-check only, not a bound")
# Sensitivity sentence of App. D.1 ("lowering it to 0.90 ...").
w = where(W_SUPP, "App. D.1")
for s, S in SETS.items():
    dM = lg(S["p_ecd"] / D("0.90"))
    claim(f"S1.pecd_to_0.90.{s}", dM, "0.15", "ub", w, "'raise log2 M by at most 0.15 bit'")
    claim(f"S1.pecd_to_0.90_K.{s}", dM / 2, "0.08", "ub", w, "'K_req by under 0.08 bit'")
claim("S1.pecd_1pct", lg(D("1.01")), "0.015", "up", w, "'+-1% moves log2 M by at most 0.015 bit'")

# %% [markdown]
# ## S2. Exponential -- Theorem 1, Theorem 3, Change 1, Corollary 4

# %%
section("S2", "exponential approximation")
W = where("", "Corollary 4", "Change 1")
f_min_log = -D(333) / 512 * LOG2E                      # log2 exp(-333/512)
claim("S2.acc_bit", -48 - f_min_log, "-47.06", "up", W, "2^-48/f_min")
# Upper side of constraint 1: P~(x)/exp(-x) <= (1 + 2^-K')(1 + 2^-47.06) e^(2^-49) = 1 + eta
# (input z_impl in (z - 2^-49, z + 2^-49]).
K_EFF_LOG = lg((1 + p2(-K_PRIME)) * (1 + p2(-48 - f_min_log)) * p2(-49).exp() - 1)
claim("S2.K_eff", K_EFF_LOG, "-44.64", "ub", W, "(1+2^-45.03)(1+2^-47.06)e^(2^-49) - 1 <= 2^-44.64 (upper side eta)")
claim("S2.eps_low", lg(1 - (-p2(-49)).exp()), "-49", "ub", W, "e^(-2^-49) >= 1 - 2^-49 (lower side eps)")
# Constraint 1 (slack form): delta := (2^-K + eps)/(1 - eps), with 2^-K = eta above and eps <= 2^-49.
EPS_SLACK = p2(EPS_SLACK_LOG)
DELTA_EXACT_LOG = lg((p2(K_EFF_LOG) + EPS_SLACK) / (1 - EPS_SLACK))
W1 = where("", "Sec. 5.1", "Corollary 4")
W1M = "exact value, not printed in the paper"
claim("S2.delta", DELTA_EXACT_LOG, "-44.5735", "up", W1M, "exact value, not printed: (eta + 2^-49)/(1 - 2^-49), eta unrounded")
claim("S2.delta_1dec", DELTA_EXACT_LOG, "-44.57", "ub", W1, "printed delta <= 2^-44.57")
DELTA_R1 = p2(DELTA_EXACT_LOG)   # exact chain; printed values are rounded from it (see S3.printed_chain)

# %% [markdown]
# ## S3. Reduction 1 -- Reduction 1 of Theorem 2, Corollary 2, Corollary 4; Sec. 5.1

# %%
section("S3", "R1, exponential")


def c_a(a_, x):        # Lemma 4
    s = ((ONE - x) ** a_ + (ONE + x) ** a_) / 2
    return (s.ln() / (a_ - 1)).exp()


def corC(M, n, x):     # Corollary 2: R - 1 <= (aMn/2) x^2 + aMn(1 + aMn/2) x^4
    amn = a * D(M) * n
    return amn / 2 * x ** 2 + amn * (1 + amn / 2) * x ** 4


W3 = ""
per_trial = {"R1": [], "R2": [], "R3": [], "R4": []}       # log2(R - 1) of one trial, for Remark 1
for s, S in SETS.items():
    n = S["n"]
    R_trial = c_a(a, DELTA_R1) ** n
    per_trial["R1"].append(lg(R_trial - 1))
    exact = step2(M_FLAT, R_trial) - 1
    bound = corC(M_FLAT, n, DELTA_R1)
    S["R1_log"] = lg(bound)
    amn = a * M_FLAT * n
    # K_req: smallest K with corC(2^-K) <= 2^-66; quadratic in X = 2^-2K.
    c1, c2 = amn / 2, amn * (1 + amn / 2)
    X = (-c1 + (c1 * c1 + 4 * c2 * TH).sqrt()) / (2 * c2)
    K_req = -lg(X) / 2
    K_first = (1 + lg(a) + lg(M_FLAT) + lg(n) + Q_SIGN_LOG) / 2
    vprint(f"{s}: trial log2(R-1) {float(lg(R_trial - 1)):.3f}, exact Lemma 3 {float(lg(exact)):.4f}, "
           f"Corollary 2 {float(lg(bound)):.4f}, K_req {float(K_req):.4f} (first order {float(K_first):.4f})")
    claim(f"S3.hyp.{s}", DELTA_R1 <= ONE / (amn + 2).sqrt(), "delta <= 1/sqrt(aMn+2)", "ok",
          where("", "Corollary 2"))
    claim(f"S3.exact_le_corC.{s}", exact <= bound, "Lemma 3 form <= Corollary 2 form", "ok",
          where("", "Corollary 2"))
    w = where(W3, "Sec. 5.1")
    claim(f"S3.K_req.{s}", K_req, {"120": "43.5905", "180": "43.8827", "260": "44.0273"}[s], "up",
          "exact value, not printed in the paper")
    claim(f"S3.K_req_2dec.{s}", K_req, {"120": "43.60", "180": "43.89", "260": "44.03"}[s], "up", w, "'rounded up to'")
    claim(f"S3.R_log.{s}", S["R1_log"], {"120": "-67.9660", "180": "-67.3817", "260": "-67.0924"}[s], "up",
          "exact value, not printed in the paper")
    claim(f"S3.K_req_first.{s}", K_first, {"120": "43.60", "180": "43.89", "260": "44.03"}[s], "up", w,
          "first-order K_req formula (Polynomial approximation paragraph)")
    claim(f"S3.K_eff_ge_K_req.{s}", -lg(DELTA_R1) >= K_req, "44.57 >= K_req", "ok", w)
    claim(f"S3.margin.{s}", -2 - Q_SIGN_LOG - S["R1_log"], {"120": "1.96", "180": "1.38", "260": "1.09"}[s], "down",
          "exact value, not printed in the paper")
# Printed chain: a reader starting from the printed delta must also reach the printed R (for all sets).
DELTA_PRINTED_LOG = D("-44.57")
claim("S3.printed_chain", max(lg(corC(M_FLAT, S["n"], p2(DELTA_PRINTED_LOG))) for S in SETS.values()), "-67.0", "ub",
      where(W3, "Corollary 4"), "from printed delta 2^-44.57; printed R must be reachable")
claim("S3.R_sig", max(S["R1_log"] for S in SETS.values()), "-67.0", "ub",
      where(W3, "Corollary 4"), "1 + 2^-67.0 for all sets")

# %% [markdown]
# ## S4. Reduction 2 -- Reduction 2 of Theorem 2, Table 2, Change 2, Corollary 5; Sec. 5.2

# %%
section("S4", "R2, CDT")


def cdt_search(theta, w, delta=32):
    """Optimal (theta, w)-CDT by DP over windows around the naive table (port of scripts/cdt_search.py)."""
    top = 2**theta
    rho = [(-D(x * x) / 512).exp() for x in range(2000)]
    Z = sum(rho)
    naive, acc = [], D(0)
    for x in range(w):
        acc += rho[x]
        naive.append(int((acc / Z * top).to_integral_value(rounding=ROUND_FLOOR)))
    windows = [range(max(1, c - delta), min(top, c + delta) + 1) for c in naive] + [[top]]
    dp, back = {0: D(0)}, []
    for x in range(w + 1):
        inv = (rho[x] / Z) ** (1 - a)
        nxt, arg, cost = {}, {}, {}
        for v in windows[x]:
            for u, s_ in dp.items():
                if u > v or (u == v and v != top):
                    continue
                if v - u not in cost:
                    cost[v - u] = (D(v - u) / top) ** a * inv
                if v not in nxt or s_ + cost[v - u] < nxt[v]:
                    nxt[v], arg[v] = s_ + cost[v - u], u
        dp = nxt
        back.append(arg)
    out, v = [], top
    for x in range(w, 0, -1):
        v = back[x][v]
        out.append(v)
    return [c for c in reversed(out) if c < top]


def find_sampler():
    cands = [ARGS.root, os.getcwd(), os.path.join(HERE, ".."),]
    for c in cands:
        if c and os.path.exists(os.path.join(c, "ref", "src", "sampler.c")):
            return os.path.join(c, "ref", "src", "sampler.c")
    return None       # without the code: the (83,166) table is rebuilt by the DP, and S4.cdt_is_opt is skipped


SAMPLER = find_sampler()
THETA = 83
if SAMPLER:
    src = open(SAMPLER).read()

    def table(name):
        body = re.search(name + r"\[[A-Z]*\] = \{(.*?)\};", src, re.S).group(1)
        return [int(x, 16) for x in re.findall(r"0x([0-9a-fA-F]+)", body)]

    hi, lo = table("CDT83_HI"), table("CDT83_LO")
    cdt = [((hi[i] if i < len(hi) else 2**19 - 1) << 64) + lo[i] for i in range(len(lo))] + [2**THETA]
else:
    cdt = cdt_search(THETA, 166) + [2**THETA]
W_CDT = len(cdt) - 1
W4 = ""
claim("S4.cdt_shape", W_CDT == 166 and all(cdt[i] < cdt[i + 1] for i in range(W_CDT)),
      "166 increasing entries", "ok", where(W4, "Table 2", "Change 2"), SAMPLER or "table rebuilt by the DP")


def renyi_cdt(c, theta=None):
    with localcontext() as ctx:
        ctx.prec = 400
        rho = [(-D(x * x) / 512).exp() for x in range(2000)]
        Z = sum(rho)
        s = sum((D(c[x] - (c[x - 1] if x else 0)) / 2**(theta or THETA)) ** a * (rho[x] / Z) ** (1 - a) for x in range(len(c)))
        return (s.ln() / (a - 1)).exp() - 1


EPS = +renyi_cdt(cdt)
claim("S4.eps", lg(EPS), "-80.53", "up", where(W4, "Corollary 5", "Table 2"))


CDT_PRINTED = {(50, 127): "-47.66", (60, 140): "-57.47", (70, 152): "-67.65", (80, 163): "-77.93",
               (81, 164): "-78.60", (82, 166): "-79.55", (83, 164): "-79.61", (83, 165): "-80.0975"}
CDT_TAB = {}
for (th, w_), printed in CDT_PRINTED.items():
    c_ = cdt_search(th, w_)
    CDT_TAB[(th, w_)] = lg(renyi_cdt(c_ + [2**th], th))
    claim(f"S4.tab.{th}.{w_}", CDT_TAB[(th, w_)], printed, "up", where(W4, "Table 2"),
          f"{len(c_)} entries used")
if SAMPLER:
    claim("S4.cdt_is_opt", cdt_search(83, 166) == cdt[:-1], "sampler.c table = DP optimum", "ok",
          where(W4, "Table 2", "Change 2"))
strict = [c + 1 for c in cdt[:-1]] + [2**THETA]
vprint(f"strict comparison (v1.2.0) on the same table: log2(R_511 - 1) = {float(lg(renyi_cdt(strict))):.2f}")

# p_base and M_base = 1/E_D[alpha], alpha(h,l,b) = exp(-z)[not(g = b = 0)], g = kappa h + l (Alg. 6).
# E_D[alpha] = (1/(kappa Z_half)) (sum_{g>=0} rho_sigma(g) - 1/2) with kappa^2/(2 sigma^2) = 1/512, and
# sum_{g>=0} rho_sigma(g) = (theta + 1)/2, theta = sum_{g in Z} rho_sigma(g) = sigma sqrt(2 pi)(1 + e_P),
# 0 <= e_P <= 2.1 exp(-2 pi^2 sigma^2) (Poisson summation). Hence E_D[alpha] = p_base (1 + e_P) exactly:
# the zero test cancels the +1/2 of the half-sum.
Z_half = sum((-D(j * j) / 512).exp() for j in range(2000))
p_base = 16 * (PI / 2).sqrt() / Z_half
rel_log2_bound = -2 * PI ** 2 * p2(2 * SIGMA_LOG) * LOG2E + lg(D("2.1"))   # log2 of the bound on e_P
M_base = ONE / p_base
M_BASE_PRINTED = D("1.025")
claim("S4.p_base", p_base, "0.97567", "eq", where(W4, "Sec. 5.2"))
claim("S4.M_base", M_base, "1.025", "ub", where(W4, "Sec. 5.2"))
claim("S4.M_base_rel", rel_log2_bound, "-77", "ub", "exact value, not printed in the paper",
      "M_base = 1/p_base up to e_P; printed 'relative 2^-77' is very loose (exact up to e^{-2 pi^2 sigma^2})")

R_g = step2(M_BASE_PRINTED, ONE + EPS)
for s, S in SETS.items():
    n = S["n"]
    per_trial["R2"].append(lg(R_g ** n - 1))
    R_sig = step2(M_FLAT, R_g ** n)
    S["R2_log"] = lg(R_sig - 1)

    def ok(le, n=n):
        return step2(M_FLAT, step2(M_BASE_PRINTED, ONE + p2(le)) ** n) - 1 <= TH
    thr = bisect(ok, -100, -60)
    vprint(f"{s}: log2(R_sig - 1) {float(S['R2_log']):.4f}, eps threshold {float(thr):.4f}")
    claim(f"S4.R_sig.{s}", S["R2_log"], {"120": "-67.3133", "180": "-66.7289", "260": "-66.4397"}[s], "up",
          "exact value, not printed in the paper")
    w = where(W4, "Sec. 5.2", "Table 2")
    claim(f"S4.eps_thr.{s}", thr, {"120": "-79.2194", "180": "-79.8038", "260": "-80.0931"}[s], "down", w)
    claim(f"S4.margin.{s}", thr - lg(EPS), {"120": "1.31", "180": "0.72", "260": "0.43"}[s], "down",
          where(W4, "Corollary 5"))
    if s == "260":
        claim("S4.cdt_83_165_margin", thr - CDT_TAB[(83, 165)], "0.004", "down", w, "(83,165) meets the target by")
claim("S4.R_sig_stmt", max(S["R2_log"] for S in SETS.values()), "-66.4", "ub",
      where(W4, "Corollary 5"), "1 + 2^-66.4 for all sets")

# %% [markdown]
# ## S5. Reduction 3 -- Reduction 3 of Theorem 2, Lemma 5, Sec. 5.3; zero test in Sec. 5.4

# %%
section("S5", "R3, discrete vs rounded Gaussian")
W5 = ""
gap = ONE / (4 * p2(2 * SIGMA_LOG))                    # Lemma 5: 1/(4 sigma^2)
claim("S5.gap", lg(gap), "-154", "eq", where("", "Sec. 5.3", "Lemma 5"))
loss_logs = []
for s, S in SETS.items():
    n = S["n"]
    R = (1 + gap) ** n
    per_trial["R3"].append(lg(R - 1))
    x = M_FLAT * (R - 1)
    dsig = x / (1 - x)
    loss = p2(Q_SIGN_LOG) * dsig * LOG2E
    loss_logs.append(lg(loss))
    w = "exact value, not printed in the paper"
    claim(f"S5.delta_sig.{s}", lg(dsig), {"120": "-140.8162", "180": "-140.2318", "260": "-139.9426"}[s], "up", w)
    claim(f"S5.loss.{s}", lg(loss), {"120": "-76.2874", "180": "-75.7031", "260": "-75.4138"}[s], "up", w)
claim("S5.loss_stmt", max(loss_logs), "-75.4", "ub", where(W5, "Sec. 5.3"),
      "loss at most 2^-75.4 bits")
DZ0 = ONE / (p2(SIGMA_LOG) * (2 * PI).sqrt())          # D_Z(0), Poisson summation error negligible
w = where("", "Change 4")
claim("S5.zero_mass", lg(p2(15) * DZ0), "-62.3", "eq", w, "mass of 0 < |g| < 2^15, halved")
S260 = SETS["260"]
claim("S5.absorb_260", lg(TH / (M_FLAT * S260["n"])), "-80.06", "down", "exact value, not printed in the paper")
claim("S5.absorb_260_text", lg(TH / (M_FLAT * S260["n"])), "-80", "eq", w)

# %% [markdown]
# ## S6. Reduction 4 -- Lemma 6, Corollary 3, Lemma 7, Eq. (7), Lemma 8; Sec. 5.4

# %%
section("S6", "R4, arithmetic precision")
W6 = ""
P_ULP = D("0.5") + p2(-29)                             # rho in units of 2^-76


def phi6(e0):           # six exact Newton steps on the relative error
    e = e0
    for _ in range(6):
        e = -(1.5 * e * e + 0.5 * e ** 3)
    return e


worst6 = max(abs(phi6(math.sqrt(0.25 + i * 0.0001) - 1)) for i in range(17501))   # x'/xbar in [1/4, 2], grid
claim("S6.e6_exact", math.log2(worst6), "-38.66", "up", where("", "Lemma 7"),
      "grid over x'/xbar (float); exact steps only")
claim("S6.e6", math.log2(worst6), "-38.6", "ub", where(W6, "Lemma 7"))
e6 = p2(E6_LOG)
eta_N = p2(CHI_N_LOG)
for s, S in SETS.items():
    d = S["d"]
    xbar = D(S["n"]) / p2(S["s_newton"])
    xmax, xmin = 2 * xbar, xbar / 4
    terms = [(1 + p2(-38)) * P_ULP * (1 + xmax / 2) * p2(-76), P_ULP * xmax.sqrt() * p2(-76),
             p2(-76) / (2 * xmin), D("1.5") * (1 + p2(-38)) * e6 ** 2]
    newton = sum(terms)
    vprint(f"{s}: Newton terms " + ", ".join(f"2^{float(lg(t)):.2f}" for t in terms) + f"; sum 2^{float(lg(newton)):.3f}")
    w = "exact value, not printed in the paper"
    claim(f"S6.newton_sum.{s}", lg(newton), {"120": "-73.96", "180": "-73.53", "260": "-73.68"}[s], "up", w,
          "with the (1 + 2^-38) factors of the lemma")
    claim(f"S6.newton_le_chiN.{s}", lg(newton), str(CHI_N_LOG), "ub", where(W6, "Lemma 7", "Change 5"))
    # Eq. (7) and Corollary 3 (rigorous exp factor)
    K = S["r2"]
    t = p2(-77) * K / (D(S["n"]) / 4).sqrt() + p2(-62)
    chi = eta_N + p2(-75) + p2(-76) + p2(-83)
    # App. C.3: derivation of Eq. (7)
    wA = where("", "App. C.3", "Eq. (7)")
    w13 = K / (p2(13) * (2 * D(S["n"])).sqrt())          # w^/2^13 >= r''/(2^13 sqrt(2(d+2)))
    claim(f"S6.eq7.w13_min.{s}", lg(w13), "7.4", "lb", wA, "minimum over the three sets")
    claim(f"S6.eq7.const.{s}", lg(p2(-77) / p2(D("7.4"))), "-84.4", "up", wA, "relative error of the product by r''")
    claim(f"S6.eq7.const_le.{s}", lg(p2(-77) / w13), "-83", "ub", wA)
    claim(f"S6.eq7.trunc.{s}", lg(D(S["n"]) * p2(-76) / (D(S["n"]) / 4)) - 1, "-75", "up", wA, "truncated squares, after the square root")
    claim(f"S6.eq7.input.{s}", lg(D(S["n"]).sqrt() * p2(-77) / (D(S["n"]).sqrt() / 2)), "-76", "up", wA, "rounded input")
    claim(f"S6.eq7.chi_factor.{s}", lg(chi * p2(-76) * K / D(S["n"]).sqrt()), "-120", "ub", wA, "excess of the factor 1 + chi in t")
    claim(f"S6.eq7.prod_round.{s}", lg(p2(-76) * p2(13)), "-62", "ub", wA, "product rounding rho <= 2^-76, times 2^13")
    chi1 = chi / (1 - chi)
    c0 = 2 * d * t + 2 * chi1 * (d + d * t)            # sum_i w_i <= c0 + c1 ||v||_1, ||y||_1 <= ||v||_1 + d/2
    c1 = 2 * chi1
    E1sq = K ** 2 * (D(d) / S["n"] + 2 * d * (d - 1) / (PI * S["n"]))
    smax = c0 + c1 * D(d).sqrt() * K
    dmax = smax.exp() - 1
    Es2 = c0 ** 2 + 2 * c0 * c1 * E1sq.sqrt() + c1 ** 2 * E1sq
    Ed2 = (dmax / smax) ** 2 * Es2 / (1 - RESTART_MAX)  # e^s - 1 <= s (e^smax - 1)/smax for s <= smax
    Ry1 = D(a) / 2 * Ed2 * (1 + 2 * dmax) ** a / (1 - dmax) ** 2
    S["Ry1"], S["dmax"] = Ry1, dmax
    per_trial["R4"].append(lg(Ry1))
    vprint(f"{s}: t 2^{float(lg(t)):.2f}, chi 2^{float(lg(chi)):.3f}, delta_max 2^{float(lg(dmax)):.2f}, R_y - 1 2^{float(lg(Ry1)):.3f}")
    w = where(W6, "Lemma 8")
    claim(f"S6.R_y.{s}", lg(Ry1), {"120": "-72.9", "180": "-70.5", "260": "-69.6"}[s], "ub", w)
    claim(f"S6.R_y_2dec.{s}", lg(Ry1), {"120": "-72.91", "180": "-70.54", "260": "-69.67"}[s], "up",
          "exact value, not printed")
    # Lemma 3 with M = r_z
    r_z = S["r_z"]
    Rsig1 = step2(r_z, 1 + Ry1) - 1
    thr = bisect(lambda le: step2(r_z, 1 + p2(le)) - 1 <= TH, -100, -60)
    vprint(f"{s}: r_z {float(r_z):.5f}: threshold on R_y - 1 2^{float(thr):.4f}, log2(R_sig - 1) {float(lg(Rsig1)):.4f}")
    # G^c: Pr[g not in G] <= (2/e)^{n/2} + (e^{3/4}/4)^{n/2}, over M Q_sign samples (Wald)
    half_n = D(S["n"]) / 2
    pG = (2 / E) ** half_n + ((D("0.75")).exp() / 4) ** half_n
    MQ = 2 * lg(M_FLAT) + Q_SIGN_LOG
    w = where(W6, "Lemma 8")
    claim(f"S6.Gc.{s}", lg(pG), {"120": "-340.43", "180": "-510.42", "260": "-623.75"}[s], "up", w)
    claim(f"S6.Gc_add.{s}", lg(pG) + MQ, {"120": "-271.23", "180": "-441.23", "260": "-554.56"}[s], "up", w,
          "log2 Pr + log2(M^2 Q_sign), unrounded")
claim("S6.MQ", 2 * lg(M_FLAT) + Q_SIGN_LOG, "69.20", "ub", where(W6, "Lemma 8"), "M^2 Q_sign <= 2^69.20")
claim("S6.dmax", max(lg(S["dmax"]) for S in SETS.values()), "-38.5", "ub",
      where(W_SUPP, "Remark 1", "Lemma 6"), "restart probability change")

# %% [markdown]
# ## S6b. Transfer of M to the hybrid schemes -- Remark 1 (reads S3-S6)

# %%
section("S6b", "Remark 1")
w = where(W_SUPP, "Remark 1")
tv_sum = D(0)
for r, printed in (("R1", "-69.6"), ("R2", "-69.0"), ("R3", "-142.5"), ("R4", "-69.6")):
    worst = max(per_trial[r])
    claim(f"S6b.trial.{r}", worst, printed, "ub", w, "max over the three sets")
    claim(f"S6b.trial_le_-67.{r}", worst, "-67", "ub", w, "'within 1 + 2^-67'")
    R1 = p2(worst)
    tv = ((1 + R1).ln() / 2).sqrt()                   # KL <= ln R <= R - 1; Pinsker
    claim(f"S6b.tv.{r}", lg(tv), "-33", "ub", w, "Pinsker")
    tv_sum += tv + (max(S["dmax"] for S in SETS.values()) if r == "R4" else 0)
claim("S6b.tv_sum", lg(tv_sum), "-31", "ub", w, "4 reductions; R4 includes the restart change delta_max")
for s, S in SETS.items():
    claim(f"S6b.M_after_transfer.{s}", ONE / (ONE / S["M"] - tv_sum), "6.05", "ub", w, "1/(1/M - change) <= 6.05")

# %% [markdown]
# ## S7a. Constraints 1-4 of Theorem 2 and the total loss
# One M (M_FLAT) for ideal-HAETAE and all hybrids; a = 511 (lambda = 256) for all sets, as above.
# Constraint 4's additive condition uses 2^-(lambda+5) with lambda = 256 (strictest).

# %%
section("S7a", "constraints of Theorem 2")
WC = ""
LAM_MAX = (a + 1) // 2
for s, S in SETS.items():
    n = S["n"]
    amn = a * M_FLAT * n
    # Constraint 1: Corollary 2 form with the exact delta; it also implies delta <= 1/sqrt(aMn + 2).
    w = where(WC, "Theorem 2", "constraint 1 of Theorem 2") + "; " + where(W3, "Corollary 4")
    claim(f"S7a.C1.{s}", corC(M_FLAT, n, DELTA_R1) <= TH, "C1 holds (exact delta)", "ok", w)
    claim(f"S7a.C1_implies_hyp.{s}", corC(M_FLAT, n, ONE / (amn + 2).sqrt()) > TH,
          "C1 => delta <= 1/sqrt(aMn+2)", "ok", w, "corC at 1/sqrt(aMn+2) already exceeds 1/(4Q)")
    # Constraint 2: R - 1 <= 1/(M_base (M n (4Q + 1) + 1)); sufficient for the exact Lemma 3 chain.
    thr2 = -lg(M_BASE_PRINTED * (M_FLAT * n * (4 * p2(Q_SIGN_LOG) + 1) + 1))
    thr2_exact = bisect(lambda le, n=n: step2(M_FLAT, step2(M_BASE_PRINTED, ONE + p2(le)) ** n) - 1 <= TH, -100, -60)
    w = where(WC, "constraint 2 of Theorem 2") + "; " + where(W4, "Corollary 5")
    claim(f"S7a.C2_thr.{s}", thr2, {"120": "-79.22", "180": "-79.81", "260": "-80.10"}[s], "down", w)
    claim(f"S7a.C2_sufficient.{s}", thr2 <= thr2_exact, "C2 threshold <= exact Lemma 3 threshold", "ok", w,
          f"gap {float(thr2_exact - thr2):.2e} bit")
    claim(f"S7a.C2.{s}", lg(EPS) <= thr2, "(83,166)-CDT meets C2", "ok", w)
    claim(f"S7a.C2_margin.{s}", thr2 - lg(EPS), {"120": "1.31", "180": "0.72", "260": "0.43"}[s], "down", w,
          "same margins as S4")
    # Constraint 3: sigma >= sqrt(M n (8 Q log2 e + 1))/2; then R3 loses <= 1/8 bit.
    sig_min = lg((M_FLAT * n * (8 * p2(Q_SIGN_LOG) * LOG2E + 1)).sqrt() / 2)
    w = where(WC, "constraint 3 of Theorem 2") + "; " + where(W5, "Sec. 5.3")
    claim(f"S7a.C3_sigma_min.{s}", sig_min, "39.8", "ub", w, "HAETAE needs sigma >= 2^39.8")
    claim(f"S7a.C3_sigma_min_4dec.{s}", sig_min, {"120": "39.3563", "180": "39.6485", "260": "39.7931"}[s], "up",
          "exact value, not printed in the paper")
    claim(f"S7a.C3.{s}", SIGMA_LOG >= sig_min, "sigma = 2^76 meets C3", "ok", w)
    y = M_FLAT * n / (4 * p2(2 * sig_min))                # at equality in C3
    claim(f"S7a.C3_loss_at_eq.{s}", p2(Q_SIGN_LOG) * y / (1 - y) * LOG2E, "0.125", "ub", where(WC, "Reduction 3 of Theorem 2"),
          "1 - (1+x)^-n <= n x, Lemma 3, Corollary 1 (ii)")
    # Constraint 4: a delta_max <= 1; M rho/(1 - M rho) <= 1/(4Q); M^2 Q Pr[g not in G] <= 2^-(lambda+5).
    rho = S["Ry1"]
    w = where(WC, "constraint 4 of Theorem 2") + "; " + where(W6, "Lemma 8")
    claim(f"S7a.C4_adelta.{s}", lg(a * S["dmax"]), "-29.5", "ub", w, "a delta_max <= 2^-29.5 <= 1")
    thr4 = bisect(lambda le: step2(M_FLAT, 1 + p2(le)) - 1 <= TH, -100, -60)
    claim(f"S7a.C4_rho.{s}", step2(M_FLAT, 1 + rho) - 1 <= TH, "M rho/(1 - M rho) <= 1/(4Q)", "ok", w)
    claim(f"S7a.C4_thr.{s}", thr4, "-68.60", "down", w, "threshold on rho with M = 6.05")
    claim(f"S7a.C4_margin.{s}", thr4 - lg(rho), {"120": "4.31", "180": "1.94", "260": "1.08"}[s], "down", w,
          "with M = 6.05; printed in Lemma 8")
    half_n = D(n) / 2
    pG = (2 / E) ** half_n + ((D("0.75")).exp() / 4) ** half_n
    claim(f"S7a.C4_Gc.{s}", 2 * lg(M_FLAT) + Q_SIGN_LOG + lg(pG) <= -(LAM_MAX + 5), "M^2 Q Pr[G^c] <= 2^-(lambda+5)", "ok", w)
# Total loss: R4 0.045 + L + log2(1 + 2^-(5 + 0.045 + L)), R3 1/8, R2 and R1 L each; L_lambda <= 0.87 at every level >= lambda - 3.
WP = where(WC, "Theorem 2", "Reduction 4 of Theorem 2")
Lf = lambda l: D(l) / (2 * l - 1) + D(2 * l - 2) / (2 * l - 1) * LOG2E / 4
L87 = D("0.87")
# Reduction 4 conditions both schemes on G: ideal -> ideal_G adds 2^-(lambda+5)
# (0.045 bit), Corollary 1 (i) 0.87, rnd_G -> rnd adds 2^-(lambda+5) again. Theorem 2 assumes lambda >= 67 so that Corollary 1 (lambda' >= 64) applies at every level.
claim("S7a.L_at_64", Lf(64), "0.87", "ub", WP, "L_lambda decreasing; Corollary 1 assumes lambda' >= 64")
claim("S7a.idealG", lg(1 + p2(-5)), "0.045", "ub", WP, "2^-lambda + 2^-(lambda+5)")
red4 = D("0.915") + lg(1 + p2(-5 - D("0.915")))
claim("S7a.rndG", D("0.045") + L87, "0.915", "ub", WP)
claim("S7a.red4", red4, "0.94", "ub", WP, "0.915 + log2(1 + 2^-5.915)")
claim("S7a.lambda_min", 67 - (D("0.94") + D("0.125") + L87) >= 64, "67 - (0.94 + 1/8 + 0.87) >= 64", "ok", WP)
claim("S7a.total", D("0.94") + D("0.125") + 2 * L87, "3", "ub", WP, "0.94 + 0.125 + 2 * 0.87")

# %% [markdown]
# ## S7. Composition -- Sec. 5.5, Theorem 4, Corollary 1

# %%
section("S7", "composition")
lam = 64
L_lam = D(lam) / (2 * lam - 1) + D(2 * lam - 2) / (2 * lam - 1) * LOG2E / 4
claim("S7.L_lambda", L_lam, "0.87", "up", where("", "Corollary 1"), "lambda = 64, decreasing in lambda")

# %% [markdown]
# ## S8. Premises -- Sec. 6.1, Lemma 9, Change 6, Sec. 6.2, Lemma 11

# %%
section("S8", "key condition and min-entropy")
for s, S in SETS.items():
    B, B1, g, tau = S["B"], S["B1"], S["gamma"], S["tau"]
    slack = (B * B).to_integral_value(ROUND_FLOOR) - (B1 * B1).to_integral_value(ROUND_FLOOR) - tau * g * g
    excess = D(tau) * (S["Delta"] - S["mu"]) / n_ring
    vprint(f"{s}: slack {float(slack):.1f}, tau (Delta - mu)/n {float(excess):.1f}")
    w = where("", "Sec. 6.1", "Lemma 9", "Change 6")
    claim(f"S8.keycond.{s}", excess <= slack, "tau Delta/n <= slack (with mu)", "ok", w)
    # Printed values of 'Numerical application': left-hand side tau Delta/n (upper role, rounded up),
    # right-hand side floor(B^2) - floor(B'^2) - tau gamma^2 (lower role, rounded down).
    wN = where("", "Sec. 6.1")
    claim(f"S8.lhs.{s}", D(tau) * S["Delta"] / n_ring, {"120": "71.0", "180": "143.8", "260": "190.0"}[s], "up", wN)
    claim(f"S8.rhs.{s}", slack, {"120": "129.9", "180": "205.1", "260": "118.4"}[s], "down", wN)
    if S["mu"]:
        claim(f"S8.lhs_mu.{s}", excess, "110.0", "up", where("", "Change 6"))
    claim(f"S8.tau.{s}", tau * 2**14 > g * g * n_ring, "tau 2^14 > gamma^2 n", "ok", w)
M_f = float(M_FLAT)
L2 = math.log2
for lam_, printed in ((128, "459"), (192, "587"), (256, "715")):
    t1 = 2 * (lam_ + 1 + 64 + L2(M_f) + L2(2**64 * (1 + M_f) + 1) / 2)
    t2 = 2 * (lam_ + 1 + L2(2**64 + 1) + (64 + L2(M_f)) / 2)
    claim(f"S8.alpha_needed.{lam_}", max(t1, t2), printed, "up",
          where("", "Sec. 6.2"))
lgf = lambda x: math.lgamma(x + 1) / math.log(2)
for s, S in SETS.items():
    d, k, l, B, ah = S["d"], S["k"], S["l"], float(S["B"]), S["ah"]
    al = (d * L2(math.sqrt(math.floor(B * B)) - math.sqrt(d) / (2 * N)) + k * n_ring * L2(math.sqrt(math.pi)) - k * n_ring * L2(ah / 2 + 1)
          - n_ring * l * L2(B + math.sqrt(n_ring * l)) - lgf(d / 2) + lgf(n_ring * l / 2))
    claim(f"S8.alpha.{s}", al, {"120": "726.7", "180": "1555.7", "260": "3254.3"}[s], "down",
          where("", "Lemma 11"), "float (lgamma)")

# %% [markdown]
# ## S10. Small printed values -- intro, Lemma 6 setting and Newton, CDT tail

# %%
section("S10", "small printed values")
claim("S10.dim_factor", lg(D(2 * 11 * n_ring)), "12.5", "eq", where(""))
claim("S10.tail", D(166) / 16, "10.375", "eq", where("", "Sec. 5.2") + "; " + where(W4, "Table 2"),
      "w/(sigma/kappa) = 166/16")
for s, S in SETS.items():
    d = S["d"]
    rF = N * D(int((S["B"] * S["B"]).to_integral_value(ROUND_FLOOR))).sqrt()
    gap_r = rF + D(d).sqrt() / 2 - S["r2"]
    w = where(W6, "Sec. 5.4.1")
    claim(f"S10.cover_gap.{s}", gap_r, {"120": "0.086", "180": "0.070", "260": "0.217"}[s], "eq", w)
    claim(f"S10.cover_gap_le.{s}", gap_r, "0.22", "ub", w)
    claim(f"S10.iterate_sq.{s}", -lg(D(S["n"])), {"120": "-10.6", "180": "-11.2", "260": "-11.5"}[s], "eq",
          where(W6))

# %% [markdown]
# ## S9. Sanity (not a proof) -- Lemma 3: random instances, a in {2, 5, 511, inf}

# %%
section("S9", "random test of Lemma 3")
if ARGS.sanity:
    import random
    random.seed(1)

    def Ra(P, Q, a_):
        S_ = [x for x in range(len(P)) if P[x] > 0]
        if a_ == math.inf:
            return max(P[x] / Q[x] for x in S_)
        L = [a_ * math.log(P[x]) + (1 - a_) * math.log(Q[x]) for x in S_]
        m = max(L)
        return math.exp((m + math.log(sum(math.exp(v - m) for v in L))) / (a_ - 1))
    bad = 0
    for _ in range(20000):
        k = random.randint(2, 8)
        Dd = [random.random() for _ in range(k)]; sd = sum(Dd); Dd = [x / sd for x in Dd]
        ep = 10 ** random.uniform(-4, 0)
        Dp = [x * math.exp(ep * random.uniform(-1, 1)) for x in Dd]
        if random.random() < .2:
            Dp[random.randrange(k)] = 0.0
        sp = sum(Dp); Dp = [x / sp for x in Dp]
        al = [random.random() ** random.choice([1, 3]) for _ in range(k)]
        p = sum(x * y for x, y in zip(Dd, al))
        Mx = (1 / p) * random.choice([1, 1, 1.5, 3])
        P = [x * y / p for x, y in zip(Dd, al)]
        pp = sum(x * y for x, y in zip(Dp, al))
        for a_ in (2, 5, 511, math.inf):
            R = Ra(Dp, Dd, a_)
            if not Mx * (1 - 1 / R) < 1:
                continue
            Pp = [x * y / pp for x, y in zip(Dp, al)]
            bad += Ra(Pp, P, a_) > (1 / (1 - Mx * (1 - 1 / R))) * (1 + 1e-9)
    claim("S9.lemA_random", bad == 0, "no counterexample in 20000 x 4", "ok", where("", "Lemma 3"))

# %% [markdown]
# ## Summary

# %%
rows = [c for c in CLAIMS if not ARGS.only or c[0] == ARGS.only]
wid = max(len(c[1]) for c in rows) if rows else 10
print(f"{'id':{wid}s}  {'computed':>14s}  {'printed':>9s}  kind  status  where")
for sec, cid, shown, printed, kind, status, wh, note in rows:
    print(f"{cid:{wid}s}  {shown:>14s}  {printed[:9]:>9s}  {kind:4s}  {status:6s}  {wh}" + (f"  [{note}]" if note else ""))
nfail = sum(c[5] == "FAIL" for c in rows)
nloose = sum(c[5] == "LOOSE" for c in rows)
print(f"\n{len(rows)} claims: {len(rows) - nfail - nloose} OK, {nloose} LOOSE, {nfail} FAIL"
      f"   (sampler: {os.path.relpath(SAMPLER) if SAMPLER else 'not found, table rebuilt by the DP'})")
if __name__ == "__main__" and "ipykernel" not in sys.modules:
    sys.exit(1 if nfail else 0)
