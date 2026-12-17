#!/usr/bin/env python3
"""Part 2 (random k-points): independent Python reference for BCSDiel task 13.

usage:
  validate_part2.py gen   <test_dir> <run_subdir> [npts_per_state] [seed]
      writes <test_dir>/<run_subdir>/kp_random.dat: random k (uniform, shifted by
      lattice vectors), energies = grid eigenvalue of the nearest grid point plus
      noise, random positive weights (importance weights), energy in Ry relative to
      E_F, bands numbered from 1 with an offset (rand_band_offset), and points of
      states outside the window (must be skipped)
  validate_part2.py check <test_dir> <run_subdir>
      recomputes eps_int(q,G,G',w) for all irreducible q with the rules of task 13
      and compares with EPS/eps_gg1_*.dat of the run (task 7); with q0mode 1 also
      the q = 0 head and wings. If input.in has rand_gap_file: superconducting state
      (BCS kernel, bcs_temp, bcs_coherence, bcs_gap_scale), q = 0 head in the density
      form

The rules reproduced here (documented in random.f90): pair (n,m) -> grid q_c nearest
to k_m - k_n; S = first crystal symmetry with S^T q_c = q_irr (mod G); ik = grid
point nearest to S^T k_n (S^T k_min(n,m) in the q = 0 cell); z = (Omega N_k / m_q) sum w_n w_m (f_n - f_m)/(w + e_n - e_m
+ i eta_rand); q = 0: vertex q.p_ij/e_v, e_v = e_n - e_m - (v_i + v_j)/2 . S^T(k_n - k_m)
(vertical energy, band velocities v = Re p_ii of the grid point ik), pairs of different
states with |e_v| >= drude_degtol; wings z0 = sum K/e_v, head -sum K/e_v^2.
BCS: K_nm = occmax [C K_(sn,sm) + C'/2 (K_(sn,-sm) + K_(-sn,sm))], s = sign(xi),
K_ss' = (f(sE_n) - f(s'E_m))/(w + sE_n - s'E_m + i eta), C = (uu'-+vv')^2 for ss' = +1,
(uv'+-vu')^2 for ss' = -1 (case I / II).
"""
import os
import sys
import math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from elkio import read_variables, read_vzzq, read_eps_matrix

OFFSET = 2          # rand_band_offset of the generated file
RY = 2.0            # energies written in Ry
KB = 3.166811563455546e-6   # Ha/K


def setup(elk):
    V = read_variables(os.path.join(elk, "VARIABLES.OUT"))
    g = {}
    g["ngridk"] = ng = np.array([int(x) for x in V["ngridk"]])
    g["nk"] = nk = int(np.prod(ng))
    g["nkpt"] = int(V["nkpt"][0]); g["nqpt"] = int(V["nqpt"][0])
    g["nstsv"] = int(V["nstsv"][0])
    g["n1"], g["n2"] = int(V["nstminrf"][0]), int(V["nstmaxrf"][0])
    g["nst"] = g["n2"] - g["n1"] + 1
    g["omega"] = float(V["omega"][0])
    g["efermi"] = float(V["efermi"][0])
    g["stype"] = int(V["stype"][0]); g["swidth"] = float(V["swidth"][0])
    g["scissor"] = float(V["scissor"][0]) if "scissor" in V else 0.0
    g["occmax"] = 2.0 / int(V["nspinor"][0])
    g["ngrf"] = int(V["ngrf"][0])
    g["ivg"] = np.array([int(x) for x in V["ivg"][:3 * g["ngrf"]]]).reshape(-1, 3)
    g["w"] = np.array([[float(y) for y in x.split()] for x in V["wrf"]])[:, 0]
    g["bvec"] = np.array([float(x) for x in V["bvec"]]).reshape(3, 3).T   # columns b_i
    g["vkl"] = np.array([float(x) for x in V["vkl"]]).reshape(-1, 3)
    g["ivk"] = np.array([int(x) for x in V["ivk"]]).reshape(-1, 3)[:nk]
    g["ivkik"] = np.array([int(x) for x in V["ivkik"]]).reshape(ng[::-1]).transpose(2, 1, 0)
    nsl = int(V["nsymlat"][0]); nsc = int(V["nsymcrys"][0])
    symlat = np.array([int(x) for x in V["symlat"]]).reshape(nsl, 3, 3).transpose(0, 2, 1)
    g["S"] = np.array([symlat[int(x) - 1] for x in V["lsplsymc"][:nsc]])   # S[s][i,j] = Fortran S(i,j)
    raw = open(os.path.join(elk, "EVALSV.OUT"), "rb").read(); rl = 28 + 8 * g["nstsv"]
    g["E"] = np.array([np.frombuffer(raw[i*rl+28:(i+1)*rl], "<f8") for i in range(g["nkpt"])])
    # non-reduced index of a grid point
    g["inr"] = {tuple(v): i for i, v in enumerate(g["ivk"])}
    return g


def nint(x):                       # Fortran nint: half away from zero
    return (np.sign(x) * np.floor(np.abs(x) + 0.5)).astype(int)


def stheta(st, x):
    if st == 0:
        return 0.5 * (1 + math.erf(x))
    if st in (1, 2):
        if x < -12: return 0.0
        if x > 12: return 1.0
        t0 = -math.exp(-x * x) / math.sqrt(math.pi)
        s = 0.5 * (1 + math.erf(x)) - t0 / 4 * (2 * x)
        if st == 2: s += t0 / 32 * (8 * x ** 3 - 12 * x)
        return s
    if st == 3:
        return 1.0 if x > 50 else (0.0 if x < -50 else 1 / (1 + math.exp(-x)))
    raise ValueError(st)


def gen(g, out, npts, seed):
    rng = np.random.default_rng(seed)
    ng = g["ngridk"]
    rows = []; gaps = []
    # window states plus one state on each side (outside the window: skipped)
    for ist in range(g["n1"] - 1, g["n2"] + 2):
        if ist < 1 or ist > g["nstsv"]: continue
        for _ in range(npts):
            k = rng.uniform(0, 1, 3)
            iv = tuple(np.mod(nint(k * ng), ng))
            e = g["E"][g["ivkik"][iv] - 1, ist - 1] + 0.004 * rng.normal()
            wt = rng.uniform(0.2, 1.0)
            rows.append((*(k + rng.integers(-1, 2, 3)), (e - g["efermi"]) * RY, wt, ist - OFFSET))
            # gap (Ry), signed, large enough for the coherence factors to matter
            gaps.append(rng.choice([-1.0, 1.0], p=[0.2, 0.8]) * rng.uniform(0.005, 0.02))
    with open(out, "w") as f:
        f.write(f" #  {len(rows)}  1   random test points (validate_part2.py gen, seed {seed})\n")
        for r in rows:
            f.write("%22.16f %22.16f %22.16f %24.16e %24.16e %4d\n" % r)
    with open(os.path.join(os.path.dirname(out), "gap_of_k.dat"), "w") as f:
        f.write(" #  1.0  1   random gaps (validate_part2.py gen)\n")
        for r, d in zip(rows, gaps):
            f.write("%24.16e %24.16e\n" % (r[3], d))
    print(f"{out}: {len(rows)} points; input: rand_eunit ry, rand_eref ef, rand_band_offset {OFFSET}")


def read_input(path):
    d = {}
    L = [x.strip() for x in open(path)]
    for i, x in enumerate(L):
        if x and not x.startswith(("!", "#")) and i + 1 < len(L):
            d.setdefault(x, L[i + 1])
    return d


def check(g, run):
    inp = read_input(os.path.join(run, "input.in"))
    eta = float(g["swidth"])
    eta_r = float(inp.get("eta_rand", eta))
    q0mode = int(inp.get("q0mode", 1))
    q0dir = np.array([float(x) for x in inp.get("q0dir", "1 0 0").split()]); q0dir /= np.linalg.norm(q0dir)
    off = int(inp.get("rand_band_offset", 0))
    fac = 0.5 if inp.get("rand_eunit", "ha").lower() == "ry" else 1.0
    rel = inp.get("rand_eref", "ef").lower() == "ef"
    ng, nk, nst, n1 = g["ngridk"], g["nk"], g["nst"], g["n1"]
    om, ef, w = g["omega"], g["efermi"], g["w"]; nw = len(w)
    # random points
    A = np.loadtxt(os.path.join(run, inp.get("rand_file", "kp_random.dat")), comments="#", ndmin=2)
    st = A[:, 5].astype(int) + off - n1
    keep = (st >= 0) & (st < nst)
    A, st = A[keep], st[keep]
    k = A[:, :3] - np.floor(A[:, :3])
    e = A[:, 3] * fac + (ef if rel else 0.0)
    e0 = e.copy()
    f = np.array([g["occmax"] * stheta(g["stype"], (ef - x) / g["swidth"]) for x in e])
    e = np.where((abs(g["scissor"]) > 1e-8) & (e > ef), e + g["scissor"], e)
    wt = A[:, 4].copy()
    bcs = "rand_gap_file" in inp
    if bcs:
        D = np.loadtxt(os.path.join(run, inp["rand_gap_file"]), comments="#", ndmin=2)
        D = D[keep]
        assert np.abs(D[:, 0] * fac + (ef if rel else 0.0) - e0).max() < 1e-9
        kt = KB * float(inp["bcs_temp"]); case = int(inp.get("bcs_coherence", 1))
        dl = D[:, 1] * fac * float(inp.get("bcs_gap_scale", 1.0))
        if case == 2: dl = np.abs(dl)
        xi = e0 - ef
        Eq = np.sqrt(xi ** 2 + dl ** 2)
        uq = np.sqrt(np.maximum(0, (1 + xi / Eq) / 2)); vq = np.sign(dl) * np.sqrt(np.maximum(0, (1 - xi / Eq) / 2))
        sg = np.where(xi < 0, -1, 1)
        fdx = lambda x: stheta(3, -x / kt) if kt > 0 else (1.0 if x < 0 else (0.0 if x > 0 else 0.5))
        fq = {(i, s): fdx(s * Eq[i]) for i in range(len(xi)) for s in (1, -1)}
        print(f"  BCS reference: case {case}, k_B T = {kt:.4e} Ha, |Delta| {np.abs(dl).min():.3e} .. {np.abs(dl).max():.3e} Ha")
    for s in range(nst): wt[st == s] /= wt[st == s].sum()
    N = len(k)
    # full-grid q -> (irreducible q, symmetry), star sizes
    qtab = {}; mq = np.zeros(g["nqpt"], int)
    for i1 in range(ng[0]):
        for i2 in range(ng[1]):
            for i3 in range(ng[2]):
                v = np.array([i1, i2, i3]) / ng
                ir = g["ivkik"][i1, i2, i3] - 1
                for s, S in enumerate(g["S"]):
                    d = S.T @ v - g["vkl"][ir]; d -= np.round(d)
                    if np.abs(d).sum() < 1e-6: break
                else:
                    raise RuntimeError("no symmetry")
                qtab[(i1, i2, i3)] = (ir, s); mq[ir] += 1
    nc = nst * nst * nk
    z = np.zeros((g["nqpt"], nc, nw), complex); z0 = np.zeros((nc, nw), complex)
    zh = np.zeros((nc, nw), complex)
    iq0 = int(np.argmin(np.abs(g["vkl"][:g["nqpt"]]).sum(1)))
    dfcut = 1e-8 * nk / om
    degtol = float(inp.get("drude_degtol", 1e-6))
    if q0mode == 1:
        p0, s0 = read_pmatq0(os.path.join(run, "VZZ", "PMATQ0.OUT"), nst, nk, g["ngrf"])
    for n in range(N):
        for m in range(N):
            if bcs:
                if case == 1:
                    c1 = (uq[n] * uq[m] - vq[n] * vq[m]) ** 2; c2 = (uq[n] * vq[m] + vq[n] * uq[m]) ** 2
                else:
                    c1 = (uq[n] * uq[m] + vq[n] * vq[m]) ** 2; c2 = (uq[n] * vq[m] - vq[n] * uq[m]) ** 2
                br = []
                for s1, s2, fw in ((sg[n], sg[m], 1.0), (sg[n], -sg[m], 0.5), (-sg[n], sg[m], 0.5)):
                    C = c1 if s1 * s2 > 0 else c2
                    t = g["occmax"] * fw * C * (fq[(n, s1)] - fq[(m, s2)])
                    if abs(t) >= dfcut: br.append((t, s1 * Eq[n] - s2 * Eq[m]))
                if not br: continue
            else:
                df = f[n] - f[m]
                if abs(df) < dfcut: continue
                br = [(df, e[n] - e[m])]
            iv = tuple(np.mod(nint((k[m] - k[n]) * ng), ng))
            iq, s = qtab[iv]
            # q = 0 cell: both orderings use the grid point of min(n, m)
            kr = g["S"][s].T @ k[min(n, m) if iq == iq0 else n]
            ik = g["inr"][tuple(np.mod(nint(kr * ng), ng))]
            ic = st[n] + nst * st[m] + nst * nst * ik
            t = sum(wt[n] * wt[m] * tb / (w + eb + 1j * eta_r) for tb, eb in br)
            z[iq, ic] += t
            if q0mode == 1 and iq == iq0 and st[n] != st[m]:
                dk = k[n] - k[m]; dk = dk - nint(dk * ng) / ng
                vv = 0.5 * (p0[ik, st[n], st[n]].real + p0[ik, st[m], st[m]].real)
                de = e[n] - e[m] - vv @ (g["bvec"] @ (g["S"][s].T @ dk))
                if abs(de) >= degtol:
                    z0[ic] += t / de
                    zh[ic] -= t / de ** 2
    for iq in range(g["nqpt"]):
        z[iq] *= om * nk / mq[iq]
    z0 *= om * nk / mq[iq0]
    zh *= om * nk / mq[iq0]
    # eps_int = 1 - VZZ z
    ngrf = g["ngrf"]
    _, epsB = read_eps_matrix(os.path.join(run, "EPS"), g["ivg"], "eps_gg1_{g}_{gp}.dat")   # (nq, nw, G, G')
    worst = 0.0
    for iq in range(g["nqpt"]):
        B = read_vzzq(os.path.join(run, "VZZ"), iq + 1, ngrf, nst, nk)   # [ik, i, j, G, G']
        Bc = B.transpose(0, 2, 1, 3, 4).reshape(nc, ngrf, ngrf)           # column (i fastest)
        eps = np.eye(ngrf)[None] - np.einsum("cw,cgh->wgh", z[iq], Bc)
        if q0mode == 1 and iq == iq0:
            p, s = read_pmatq0(os.path.join(run, "VZZ", "PMATQ0.OUT"), nst, nk, ngrf)
            qp = np.einsum("a,kija->kij", q0dir, p).transpose(0, 2, 1).reshape(nc) / om
            sc = s.transpose(0, 2, 1, 3).reshape(nc, ngrf)
            fp = 4 * np.pi
            h = (zh * (-fp * np.abs(qp) ** 2)[:, None]).sum(0)
            wu = np.einsum("cw,c,cg->wg", z0, -np.sqrt(fp) * qp, sc.conj())
            wl = np.einsum("cw,c,cg->wg", z0, -np.sqrt(fp) * qp.conj(), sc)
            eps[:, 0, 0] = 1 - h
            eps[:, 0, 1:] = -wu[:, 1:]
            eps[:, 1:, 0] = -wl[:, 1:]
            # the Drude term (grid, drude = .true.) is not reproduced here: compare it out
            if inp.get("drude", ".false.").lower().startswith(".t"):
                eps[:, 0, 0] = epsB[iq, :, 0, 0]
        err = np.abs(eps - epsB[iq]).max() / np.abs(epsB[iq]).max()
        worst = max(worst, err)
        print(f"  iq {iq + 1:3d}  m_q {mq[iq]:3d}  max |eps_py - eps_BCSDiel| / max|eps| = {err:.3e}")
    print(f"  {N} points in the window; worst = {worst:.3e}")
    ok = worst < 1e-10
    print("summary: PASS" if ok else "summary: FAIL")
    return ok


def read_pmatq0(path, nst, nk, ng):
    L = open(path).read().split("\n")
    p = np.zeros((nk, nst, nst, 3), complex); s = np.zeros((nk, nst, nst, ng), complex)
    i = 2
    for ik in range(nk):
        i += 1
        for a in range(nst):
            for b in range(nst):
                i += 1
                x = np.array(L[i].split(), float); p[ik, a, b] = x[0::2] + 1j * x[1::2]; i += 1
                for gg in range(ng):
                    x = np.array(L[i].split(), float); s[ik, a, b, gg] = x[0] + 1j * x[1]; i += 1
    return p, s


if __name__ == "__main__":
    mode, test, sub = sys.argv[1], sys.argv[2], sys.argv[3]
    g = setup(os.path.join(test, "elk_mod"))
    run = os.path.join(test, sub)
    if mode == "gen":
        os.makedirs(run, exist_ok=True)
        gen(g, os.path.join(run, "kp_random.dat"), int(sys.argv[4]) if len(sys.argv) > 4 else 60,
            int(sys.argv[5]) if len(sys.argv) > 5 else 11)
    else:
        sys.exit(0 if check(g, run) else 1)
