#!/usr/bin/env python3
# Summary of benchmark files written by tools/perf/bench.sh: medians (average of
# the repeated runs, in 10^3 cycles) per revision, and the ratios of the last
# revision of each file to the earlier ones.
# usage: summary.py file.txt [file.txt ...]
import collections, os, re, sys

for f in sys.argv[1:]:
    if not os.path.exists(f):  # a skipped step
        continue
    rows = collections.OrderedDict()
    flags = unit = ""
    for l in open(f):
        if l.startswith("# flags"):
            flags = l[2:].strip()
        m = re.match(r"(\S+)\s+(\S+)\s+(ref|avx2)\s+mode(\d)\s+keygen (\d+) \d+\s+sign (\d+) \d+\s+verify (\d+) \d+\s+(.*?) \((.*?)\)", l)
        if m:
            rows.setdefault((m.group(3), m.group(1)), {}).setdefault(m.group(4), []).append([int(m.group(i)) for i in (5, 6, 7)])
            unit, counts = m.group(8), m.group(9).split(";")[0] + ";" + m.group(9).split(";")[1]
    if not rows:
        continue
    print(f"== {f}\n   {flags}\n   {unit} x 10^3, {counts}")
    med = {k: {mode: [sum(x[i] for x in v) / len(v) for i in range(3)] for mode, v in d.items()} for k, d in rows.items()}
    for impl in ("ref", "avx2"):
        revs = [k[1] for k in med if k[0] == impl]
        if not revs:
            continue
        ours = revs[-1]
        only_keygen = ", 1 signatures" in counts  # key-generation runs (bench.sh with -DKEYS=1 -DSIGS=1)
        for i, op in enumerate(("keygen",) if only_keygen else ("keygen", "sign", "verify")):
            line = f"   {impl:4s} {op:6s}"
            for rev in revs:
                line += f" | {rev[:16]:16s}" + "".join(f"{med[(impl, rev)][m][i] / 1e3:8.0f}" for m in ("2", "3", "5"))
            print(line)
            for rev in revs[:-1]:
                print(f"   {'':11s}   ratio {ours[:10]} / {rev[:16]:16s}" + "".join(
                    f"{med[(impl, ours)][m][i] / med[(impl, rev)][m][i]:8.2f}" for m in ("2", "3", "5")))
