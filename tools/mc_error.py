#!/usr/bin/env python3
"""Statistical (Monte Carlo) error of a BCSDiel Part 2 run from independent subsets.

Run task 13 m times with `rand_split m 1`, ..., `rand_split m m` (same input otherwise),
and optionally once on the full set. Each subset uses N/m of the points; the pair
estimator is a U-statistic, so its variance scales as 1/N and the error of the
full-set result is estimated as

    sigma_full = std(subset results, ddof=1) / sqrt(m)

(for m = 2: |A - B| / 2). The estimate itself is rough for small m (m = 2 gives
the order of magnitude; m = 4 is better). Differences between two runs on the SAME
points (normal vs superconducting) are much more accurate than sigma_full: their
errors are correlated.

usage: mc_error.py [--full DIR] [--out DIR] [--files f1,f2,...] SUBSET_DIR SUBSET_DIR [...]

For each file (default eps00_Gamma.dat, eps00_q.dat, loss_iso_lfe.dat) it prints the
median relative error of each value column, per frequency range, and writes
<out>/<file>.err: the coordinate columns, then for each value column the full-set
value (or the subset mean without --full) and sigma_full.
"""
import argparse
import os
import sys

import numpy as np

# columns: coordinates first, then values (name per value column)
LAYOUT = {
    "eps00_Gamma.dat": (1, ["Re eps00", "Im eps00", "loss"]),
    "eps00_q.dat": (1, ["Re eps00", "Im eps00", "loss"]),
    "eps_iso.dat": (2, ["Re eps", "Im eps"]),
    "eps_iso_lfe.dat": (2, ["Re eps", "Im eps"]),
    "loss_iso.dat": (2, ["loss"]),
    "loss_iso_lfe.dat": (2, ["loss"]),
}


def load(path):
    rows = []
    for line in open(path):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        rows.append([float(x) for x in s.split()])
    return np.array(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("subsets", nargs="+")
    ap.add_argument("--full")
    ap.add_argument("--out")
    ap.add_argument("--files", default="eps00_Gamma.dat,eps00_q.dat,loss_iso_lfe.dat")
    a = ap.parse_args()
    m = len(a.subsets)
    if m < 2:
        sys.exit("need at least two subset runs")
    for f in a.files.split(","):
        if f not in LAYOUT:
            sys.exit(f"unknown file {f}: one of {', '.join(LAYOUT)}")
        nc, names = LAYOUT[f]
        S = [load(os.path.join(d, f)) for d in a.subsets]
        if any(s.shape != S[0].shape for s in S):
            sys.exit(f"{f}: the subset runs have different layouts")
        S = np.array(S)
        coords = S[0][:, :nc]
        if any(np.abs(s[:, :nc] - coords).max() > 1e-8 for s in S):
            sys.exit(f"{f}: the subset runs have different frequencies or |q+G| bins")
        vals = S[:, :, nc:nc + len(names)]
        sig = vals.std(axis=0, ddof=1) / np.sqrt(m)
        if a.full:
            F = load(os.path.join(a.full, f))
            if F.shape != S[0].shape or np.abs(F[:, :nc] - coords).max() > 1e-8:
                sys.exit(f"{f}: the full run has a different layout")
            ref = F[:, nc:nc + len(names)]
        else:
            ref = vals.mean(axis=0)
        w = coords[:, 0] * 1e3  # frequency column (eV) -> meV
        print(f"\n{f}: {m} subsets, relative error of the {'full' if a.full else 'mean'} result "
              f"(median over rows with |value| > 1e-3 max)")
        edges = np.unique(np.quantile(w, [0, 0.25, 0.5, 0.75, 1.0]))
        for j, n in enumerate(names):
            v, s = ref[:, j], sig[:, j]
            big = np.abs(v) > 1e-3 * np.abs(v).max()
            out = []
            for lo, hi in zip(edges[:-1], edges[1:]):
                sel = big & (w >= lo) & (w <= hi)
                r = np.median(s[sel] / np.abs(v[sel])) if sel.any() else np.nan
                out.append(f"{lo:.3g}-{hi:.3g} meV: {r:6.2%}")
            print(f"  {n:10s} " + "  ".join(out))
        if a.out:
            os.makedirs(a.out, exist_ok=True)
            cols = [coords] + [np.column_stack([ref[:, j], sig[:, j]]) for j in range(len(names))]
            hdr = (" ".join(["w_eV", "k_keV"][:nc]) + " " +
                   " ".join(f"{n.replace(' ', '_')} sigma" for n in names) +
                   f"  (sigma_full = std(subsets)/sqrt({m}))")
            np.savetxt(os.path.join(a.out, f + ".err"), np.column_stack(cols), header=hdr)


if __name__ == "__main__":
    main()
