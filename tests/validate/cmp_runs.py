#!/usr/bin/env python3
"""Compare the numeric output files of two BCSDiel runs.

usage: cmp_runs.py <dirA> <dirB> [glob ...]
Prints, per file, the largest |a-b| / max|b| over all numbers (blocks and
comment lines '#' are compared as numbers too where present).
"""
import sys, glob, os, numpy as np
a, b = sys.argv[1], sys.argv[2]
pats = sys.argv[3:] or ["eps00_Gamma.dat", "eps00_q.dat", "eps_iso.dat", "loss_iso.dat",
                        "epsgg_total_frominverse.dat", "eps_iso_lfe.dat", "loss_iso_lfe.dat",
                        "EPS/eps_gg1_*.dat"]
def nums(fn):
    v = []
    for line in open(fn):
        for t in line.replace("#", " ").split():
            try: v.append(float(t))
            except ValueError: pass
    return np.array(v)
worst = 0.0
for p in pats:
    files = sorted(glob.glob(os.path.join(b, p)))
    if not files: print(f"  {p}: no files in {b}"); continue
    m = 0.0
    for fb in files:
        fa = os.path.join(a, os.path.relpath(fb, b))
        x, y = nums(fa), nums(fb)
        if x.shape != y.shape: print(f"  {fa}: size differs {x.shape} {y.shape}"); m = np.inf; continue
        m = max(m, np.abs(x - y).max() / max(np.abs(y).max(), 1e-300))
    worst = max(worst, m)
    print(f"  {p:32s} ({len(files):4d} files)  max rel. diff = {m:.3e}")
print(f"worst = {worst:.3e}")
