# Search for the (theta, w)-CDT of the half-Gaussian of parameter 16 that minimizes the
# Renyi divergence of order 511, by dynamic programming over windows around the naive
# table floor(2^theta * CDF(x)) (Table 2, Sec. 5.2); compares the (83,166) result with ref/src/sampler.c.
# An entry may reach 2^theta before index w; the table then has fewer entries.
# usage: python3 scripts/cdt_search.py [half-width of the windows, default 32]
import math, os, re, sys
from decimal import Decimal, getcontext, ROUND_FLOOR
getcontext().prec = 150
a = 511
delta = int(sys.argv[1]) if len(sys.argv) > 1 else 32
rho = [(-Decimal(x * x) / 512).exp() for x in range(2000)]
Z = sum(rho)
LOG2 = Decimal(2).ln()

def search(theta, w):
    top = 2**theta
    naive, acc = [], Decimal(0)
    for x in range(w):
        acc += rho[x]
        naive.append(int((acc / Z * top).to_integral_value(rounding=ROUND_FLOOR)))
    windows = [range(max(1, c - delta), min(top, c + delta) + 1) for c in naive] + [[top]]
    dp, back = {0: Decimal(0)}, []
    for x in range(w + 1):
        inv = (rho[x] / Z) ** (1 - a)
        cost, nxt, arg = {}, {}, {}
        for v in windows[x]:
            for u, s in dp.items():
                if u > v or (u == v and v != top):
                    continue
                if v - u not in cost:
                    cost[v - u] = (Decimal(v - u) / top) ** a * inv
                if v not in nxt or s + cost[v - u] < nxt[v]:
                    nxt[v], arg[v] = s + cost[v - u], u
        dp = nxt
        back.append(arg)
    cdt, v = [], top
    for x in range(w, 0, -1):
        v = back[x][v]
        cdt.append(v)
    cdt.reverse()
    r = float(((dp[top].ln() / (a - 1)).exp() - 1).ln() / LOG2)
    return [c for c in cdt if c < top], r

src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "ref", "src", "sampler.c")).read()
def table(name):
    return [int(x, 16) for x in re.findall(r"0x([0-9a-fA-F]+)", re.search(name + r"\[[A-Z]*\] = \{(.*?)\};", src, re.S).group(1))]
hi, lo = table("CDT83_HI"), table("CDT83_LO")
code = [((hi[i] if i < len(hi) else 2**19 - 1) << 64) + lo[i] for i in range(len(lo))]

print(f"windows of half-width {delta}; theta, entries allowed, entries used, log2(R_511 - 1) (rounded up)")
ok = True
for theta, w in ((50, 166), (60, 166), (70, 166), (80, 166), (81, 166), (82, 166), (83, 164), (83, 165), (83, 166)):
    cdt, r = search(theta, w)
    note = ""
    if (theta, w) == (83, 166):
        ok = cdt == code
        note = "   table of sampler.c: " + ("identical" if ok else "DIFFERENT")
    print(f"  {theta}  {w}  {len(cdt)}  {math.ceil(r * 1e4) / 1e4:.4f}{note}")
print("ok" if ok else "FAIL")
sys.exit(0 if ok else 1)
