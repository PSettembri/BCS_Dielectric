#!/usr/bin/env python3
"""Write a Part 2 random-point file whose points are the ELK grid points.

usage: mkrand_grid.py <elk_dir> <out_file> [seed] [jitter]

Every non-reduced k-point and every window state (nstminrf..nstmaxrf) becomes one
point with weight 1/N_k and the ELK eigenvalue (absolute, Ha, no scissor), so that
BCSDiel task 13 must reproduce Part 1 exactly. The points are shuffled and some k
are shifted by lattice vectors (k - 1, k + 1), to test the input handling and the
folding of the pairs into the irreducible q-points. With jitter > 0 every k is
displaced by up to jitter/ngridk per component (energies kept): the nearest grid
points, hence the result, must not change for jitter < ~0.15.
"""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit("/", 1)[0])
from elkio import read_variables

elk, out = sys.argv[1], sys.argv[2]
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
jit = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
V = read_variables(f"{elk}/VARIABLES.OUT")
ngridk = np.array([int(x) for x in V["ngridk"]]); nk = int(np.prod(ngridk))
nkpt = int(V["nkpt"][0]); nstsv = int(V["nstsv"][0])
n1, n2 = int(V["nstminrf"][0]), int(V["nstmaxrf"][0])
ivk = np.array([int(x) for x in V["ivk"]]).reshape(-1, 3)[:nk]
ivkik = np.array([int(x) for x in V["ivkik"]]).reshape(ngridk[::-1]).transpose(2, 1, 0)
raw = open(f"{elk}/EVALSV.OUT", "rb").read(); rl = 28 + 8 * nstsv
assert len(raw) == rl * nkpt
E = np.array([np.frombuffer(raw[i*rl+28:(i+1)*rl], "<f8") for i in range(nkpt)])
rng = np.random.default_rng(seed)
rows = []
for ik in range(nk):
    k = ivk[ik] / ngridk
    e = E[ivkik[tuple(ivk[ik])] - 1]
    for ist in range(n1, n2 + 1):
        kk = k + rng.integers(-1, 2, 3) + jit * rng.uniform(-1, 1, 3) / ngridk
        rows.append((*kk, e[ist - 1], 1.0 / nk, ist))
rows = [rows[i] for i in rng.permutation(len(rows))]
with open(out, "w") as f:
    f.write(f" #  {len(rows)}  1   grid points of {elk} (test file, mkrand_grid.py)\n")
    for r in rows:
        f.write("%22.16f %22.16f %22.16f %24.16e %24.16e %4d\n" % r)
print(f"{out}: {len(rows)} points ({nk} k x states {n1}..{n2})")
