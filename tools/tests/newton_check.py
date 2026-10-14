#!/usr/bin/env python3
"""Reads newton_test output; prints the maximal relative error of
w = 2^(s/2) / sqrt(x) (fp96_76 values: limb1 * 2^-28 + limb0 * 2^-76)."""
import sys
from decimal import Decimal, getcontext
getcontext().prec = 60
lines = sys.stdin.read().split("\n")
s, dim = map(int, lines[0].split())
worst = Decimal(0)
for l in lines[1:]:
    if not l.strip():
        continue
    x1, x0, w1, w0 = map(int, l.split())
    x = Decimal(x1) / Decimal(2) ** 28 + Decimal(x0) / Decimal(2) ** 76
    w = Decimal(w1) / Decimal(2) ** 28 + Decimal(w0) / Decimal(2) ** 76
    exact = Decimal(2) ** (Decimal(s) / 2) / x.sqrt()
    worst = max(worst, abs(w / exact - 1))
print(f"s={s}, dim={dim}: max relative error 2^{float(worst.ln() / Decimal(2).ln()):.2f}")
