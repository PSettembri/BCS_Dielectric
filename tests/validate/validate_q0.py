"""Validation of the q = 0 head/wings (q0mode 1) and of the Drude term in BCSDiel.

Run:  python3 -I validate_q0.py <test_dir>
Expected layout of <test_dir>:
  elk_mod       ELK_mod 11.2.3 task 181 (VZZ, PMATQ0.OUT, EPS_*_exp.OUT, EPSQ0_exp.OUT)
  ref_modfull   task 181 with an empty window: full eps incl. EPSQ0_exp.OUT
  ref_orig      stock task 320 (EPSM_TDDFT_11.OUT, EPSILON_TDDFT_11.OUT; single precision)
  ref_121, ref_121d   (optional, metals) stock task 121 with intraband = F / T
  bcsdiel       (optional) BCSDiel with q0mode 0: must agree away from the G = 0 row/column at q = 0
  bcsdiel_q0, bcsdiel_drude, bcsdiel_drude_elk   BCSDiel with q0mode 1 (whichever exist)

Q1  BCSDiel eps_int(q=0) G=0 row/column vs an independent Python implementation of the
    ELK t3hw formulas (full 3x3 head and Cartesian wings, then projected) + Drude
Q2  PMATQ0 s(G) consistent with the VZZ body: VZZ_GG'(q=0) = s(G) s(G')*
Q3  total eps: 1/[eps^-1]_GG (all q) vs the full ELK eps (ref_modfull, EPSQ0 projected)
Q4  against stock ELK task 320 (macroscopic tensor, single precision): q0dir = x
Q5  Drude term against stock ELK task 121 (drude_deg = .false., gamma = eta = swidth)
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from elkio import read_variables, read_blocks, read_eps_matrix, gname, read_vzz_all, read_eps_ext

ROOT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, "..")
P = lambda *a: os.path.join(ROOT, *a)
results = []


def report(name, a, b, tol):
    a = np.asarray(a); b = np.asarray(b)
    err = np.abs(a - b).max() / np.abs(b).max()
    ok = bool(err < tol)
    results.append((name, err, tol, ok))
    print(f"  {'PASS' if ok else 'FAIL'}  {name:66s} rel.err = {err:.3e}  (tol {tol:.0e})")


def read_bin_svk(path, nk, ns):
    raw = open(path, "rb").read(); rl = 28 + 8 * ns
    assert len(raw) == nk * rl
    return np.array([np.frombuffer(raw[i * rl + 28:(i + 1) * rl], "<f8") for i in range(nk)])


def read2(path):
    """ELK 2-block files (EPSILON_*.OUT, EPSM_TDDFT_*.OUT): Re block, blank, Im block."""
    bl, cur = [], []
    for l in open(path):
        t = l.split()
        if not t:
            if cur: bl.append(np.array(cur, float)); cur = []
        else:
            cur.append(t[:2])
    if cur: bl.append(np.array(cur, float))
    return bl[0][:, 0], bl[0][:, 1] + 1j * bl[1][:, 1]


def read_input(path):
    """BCSDiel input.in -> dict keyword -> list of value strings."""
    d, L = {}, [l.strip() for l in open(path)]
    i = 0
    while i < len(L):
        k = L[i]
        if k and not k.startswith(("!", "#")):
            vals = []
            i += 1
            while i < len(L) and L[i] and not L[i].startswith(("!", "#")):
                vals.append(L[i]); i += 1
            d[k] = vals
        i += 1
    return d


def sdelta(stype, x):
    if stype == 0:
        return np.exp(-x**2) / np.sqrt(np.pi)
    if stype == 3:
        t = np.exp(-np.clip(x, -50, 50))
        return np.where(np.abs(x) > 50, 0.0, t / (1 + t)**2)
    raise ValueError("stype not implemented in the validator")


# ------------------------------------------------------------------ ELK data
V = read_variables(P("elk_mod", "VARIABLES.OUT"))
ng = int(V["ngrf"][0])
ivg = np.array([int(x) for x in V["ivg"][:3 * ng]]).reshape(ng, 3)
ngridk = np.array([int(x) for x in V["ngridk"]])
nkpt, nqpt = int(V["nkpt"][0]), int(V["nqpt"][0]); nkptnr = int(np.prod(ngridk))
nstsv = int(V["nstsv"][0])
nstmin, nstmax = int(V["nstminrf"][0]), int(V["nstmaxrf"][0]); nst = nstmax - nstmin + 1
swidth = float(V["swidth"][0]); stype = int(V["stype"][0])
omega = float(V["omega"][0])
occmax = 2.0 / int(V["nspinor"][0])
w = np.array([[float(y) for y in x.split()] for x in V["wrf"]])[:, 0]; nw = len(w)
vkl = np.array([float(x) for x in V["vkl"]]).reshape(-1, 3)
vql = np.array([float(x) for x in V["vql"]]).reshape(-1, 3)[:nqpt]
ivk = np.array([int(x) for x in V["ivk"]]).reshape(-1, 3)
ivkik = np.array([int(x) for x in V["ivkik"]]).reshape(ngridk[::-1]).transpose(2, 1, 0)
iq0 = int(np.argmin(np.abs(vql).sum(1))); assert np.abs(vql[iq0]).sum() < 1e-8
# 14-digit Fermi energy of VARIABLES.OUT (as BCSDiel; EFERMI.OUT has 10 digits)
efermi = float(V["efermi"][0]) if "efermi" in V else float(open(P("elk_mod", "EFERMI.OUT")).read())
eb = read_bin_svk(P("elk_mod", "EVALSV.OUT"), nkpt, nstsv)
ob = read_bin_svk(P("elk_mod", "OCCSV.OUT"), nkpt, nstsv)
jk = np.array([ivkik[tuple(v)] - 1 for v in ivk[:nkptnr]])
E = eb[jk][:, nstmin - 1:nstmax]; F = ob[jk][:, nstmin - 1:nstmax]          # (nkptnr, nst)
wc = w + 1j * swidth
print(f"{os.path.basename(ROOT)}: ngrf={ng} nkptnr={nkptnr} nqpt={nqpt} states {nstmin}..{nstmax} "
      f"nw={nw} eta=swidth={swidth} stype={stype} E_F={efermi}")


def read_pmatq0(path):
    L = open(path).read().split("\n")
    n = L[1].split(); assert [int(x) for x in n[:3]] == [nst, nkptnr, ng]
    p = np.zeros((nkptnr, nst, nst, 3), complex); s = np.zeros((nkptnr, nst, nst, ng), complex)
    i = 2
    for ik in range(nkptnr):
        assert np.abs(np.array(L[i].split()[1:4], float) - vkl[ik]).sum() < 1e-6; i += 1
        for a in range(nst):
            for b in range(nst):
                i += 1
                x = np.array(L[i].split(), float); p[ik, a, b] = x[0::2] + 1j * x[1::2]; i += 1
                for g in range(ng):
                    x = np.array(L[i].split(), float); s[ik, a, b, g] = x[0] + 1j * x[1]; i += 1
    return p, s


def read_epsq0(path):
    """EPSQ0_exp.OUT -> head (nw,3,3), wu (nw,3,ng), wl (nw,ng,3), all as delta - v chi."""
    L = open(path).read().split("\n")
    assert [int(x) for x in L[1].split()] == [ng, nw]
    c = lambda l: (lambda x: x[0::2] + 1j * x[1::2])(np.array(l.split(), float))
    h = np.zeros((nw, 3, 3), complex); wu = np.zeros((nw, 3, ng), complex); wl = np.zeros((nw, ng, 3), complex)
    i = 2
    for iw in range(nw):
        assert abs(float(L[i].split()[1]) - w[iw]) < 1e-8; i += 1
        for a in range(3):
            h[iw, a] = c(L[i]); i += 1
        for g in range(ng):
            wu[iw, :, g] = c(L[i]); i += 1
        for g in range(ng):
            wl[iw, g, :] = c(L[i]); i += 1
    return h, wu, wl


def project(eps, h, wu, wl, qd):
    """replace row/column G = 0 of eps(nw,ng,ng) by the projection of the tensor form"""
    e = eps.copy()
    e[:, 0, 0] = np.einsum("a,wab,b->w", qd, h, qd)
    e[:, 0, 1:] = np.einsum("a,wag->wg", qd, wu[:, :, 1:])
    e[:, 1:, 0] = np.einsum("wga,a->wg", wl[:, 1:, :], qd)
    return e


pq, sq = read_pmatq0(P("elk_mod", "PMATQ0.OUT"))

# ------------------------------------------------------------------ Python reference (t3hw)
H = np.zeros((nw, 3, 3), complex); WU = np.zeros((nw, 3, ng), complex); WL = np.zeros((nw, ng, 3), complex)
for ik in range(nkptnr):
    for i in range(nst):
        for j in range(nst):
            t1 = omega * (F[ik, i] - F[ik, j]) / nkptnr
            if abs(t1) < 1e-8:
                continue
            e = E[ik, i] - E[ik, j]
            cw = t1 / (e + wc)
            p = pq[ik, i, j] / omega
            H += (cw / wc)[:, None, None] * (-4 * np.pi / e) * np.outer(p, p.conj())[None]
            WU[:, :, 1:] += cw[:, None, None] * (-np.sqrt(4 * np.pi) / e) * np.outer(p, sq[ik, i, j, 1:].conj())[None]
            WL[:, 1:, :] += cw[:, None, None] * (-np.sqrt(4 * np.pi) / e) * np.outer(sq[ik, i, j, 1:], p.conj())[None]
Hint, WUint, WLint = np.eye(3)[None] - H, -WU, -WL


def drude_tensor(deg, degtol, sw, st):
    D = np.zeros((3, 3))
    for ik in range(nkptnr):
        for i in range(nst):
            t = sdelta(st, (E[ik, i] - efermi) / sw) / sw * occmax / nkptnr
            if t == 0:
                continue
            for j in range(nst):
                if j != i:
                    if not deg or abs(E[ik, j] - E[ik, i]) >= degtol:
                        continue
                    if abs(omega * (F[ik, i] - F[ik, j]) / nkptnr) >= 1e-8:
                        continue
                D += t * np.real(np.outer(pq[ik, i, j], pq[ik, i, j].conj()))
    return 4 * np.pi / omega * D


# ------------------------------------------------------------------ Q2
print("\nQ2. PMATQ0.OUT vs the VZZ body at q = 0: VZZ_GG' = s(G) s(G')*")
B0 = read_vzz_all(P("elk_mod"), ivg, nqpt, nst, nkptnr)[iq0]
ss = np.einsum("kijg,kijh->kijgh", sq, sq.conj())
report("VZZ_GG'(q=0) = s(G) s(G')*, G,G' != 0, all k, pairs", ss[..., 1:, 1:], B0[..., 1:, 1:], 1e-12)

# ------------------------------------------------------------------ ELK full eps
_, efull = read_eps_ext(P("ref_modfull"), ivg, nqpt)           # (nq,nw,ng,ng)
hF, wuF, wlF = read_epsq0(P("ref_modfull", "EPSQ0_exp.OUT"))
_, eext = read_eps_ext(P("elk_mod"), ivg, nqpt)
hE, wuE, wlE = read_epsq0(P("elk_mod", "EPSQ0_exp.OUT"))
have320 = os.path.exists(P("ref_orig", "EPSM_TDDFT_11.OUT"))
if have320:
    w320, m320 = read2(P("ref_orig", "EPSM_TDDFT_11.OUT"))
    _, h320 = read2(P("ref_orig", "EPSILON_TDDFT_11.OUT"))
    idx = [int(np.argmin(np.abs(w - x))) for x in w320]


def lfe(eps):
    return 1.0 / np.einsum("...gg->...g", np.linalg.inv(eps))


ref0 = None
if os.path.isdir(P("bcsdiel")):
    _, ref0 = read_eps_matrix(P("bcsdiel", "EPS"), ivg, "eps_gg1_{g}_{gp}.dat")

for bd in ("bcsdiel_q0", "bcsdiel_drude", "bcsdiel_drude_elk"):
    if not os.path.isdir(P(bd)):
        continue
    inp = read_input(P(bd, "input.in"))
    assert inp.get("q0mode", ["1"])[0] == "1"
    qd = np.array(inp.get("q0dir", ["1 0 0"])[0].split(), float); qd /= np.linalg.norm(qd)
    drude = inp.get("drude", [".false."])[0].lower().startswith(".t")
    deg = inp.get("drude_deg", [".true."])[0].lower().startswith(".t")
    gam = float(inp.get("drude_gamma", [str(swidth)])[0])
    dsw = float(inp.get("drude_swidth", [str(swidth)])[0]); dst = int(inp.get("drude_stype", [str(stype)])[0])
    dtol = float(inp.get("drude_degtol", ["1e-6"])[0])
    D = drude_tensor(deg, dtol, dsw, dst)
    wp2 = qd @ D @ qd
    eD = -wp2 / ((w + 1j * gam) * (w + 1j * swidth)) if drude else np.zeros(nw)
    print(f"\n=== {bd}: q0dir={qd}, drude={drude} (degenerate subspace={deg}), wp={np.sqrt(max(wp2, 0)):.10f} Ha")
    _, ebcs = read_eps_matrix(P(bd, "EPS"), ivg, "eps_gg1_{g}_{gp}.dat")              # eps_int, projected

    print("Q1. eps_int(q=0) row/column G = 0 vs Python (3x3 head, Cartesian wings, projected)")
    pyint = project(ebcs[iq0], Hint, WUint, WLint, qd); pyint[:, 0, 0] += eD
    report("head eps_int,00(q=0,w) (incl. Drude if on)", ebcs[iq0][:, 0, 0], pyint[:, 0, 0], 1e-12)
    report("wings eps_int,0G and eps_int,G0 (q=0,w)",
           np.concatenate([ebcs[iq0][:, 0, 1:], ebcs[iq0][:, 1:, 0]]), np.concatenate([pyint[:, 0, 1:], pyint[:, 1:, 0]]), 1e-12)
    if ref0 is not None:
        m = np.ones((nqpt, nw, ng, ng), bool); m[iq0, :, 0, :] = False; m[iq0, :, :, 0] = False
        report("everything else identical to the q0mode 0 run (bcsdiel)", ebcs[m], ref0[m], 1e-14)

    print("Q3. total eps: BCSDiel 1/[eps^-1]_GG vs full ELK eps (ref_modfull, EPSQ0 projected)")
    _, z = read_blocks(P(bd, "epsgg_total_frominverse.dat"))
    lbcs = z.reshape(ng, nqpt, nw).transpose(1, 2, 0)
    eref = efull.copy(); eref[iq0] = project(efull[iq0], hF, wuF, wlF, qd); eref[iq0][:, 0, 0] += eD
    lref = lfe(eref)
    report("1/[eps^-1]_GG(q=0,w), all G", lbcs[iq0], lref[iq0], 1e-12)
    report("1/[eps^-1]_GG(q,w), all q, G", lbcs, lref, 1e-12)
    etot0 = ebcs[iq0] + project(eext[iq0], hE, wuE, wlE, qd) - np.eye(ng)[None]
    report("eps_tot,GG'(q=0) = int + ext - 1 vs ref_modfull", etot0, eref[iq0], 1e-12)

    if have320 and np.allclose(qd, [1, 0, 0]):
        print("Q4. against stock ELK task 320 (tensor form, single-precision chi0), q0dir = x")
        report("eps_M(q=0) = 1/[eps^-1]_00 vs EPSM_TDDFT_11 (without Drude)", lbcs[iq0][idx, 0] if not drude else
               lfe(etot0 - np.diag(np.r_[1, np.zeros(ng - 1)])[None] * eD[:, None, None])[idx, 0], m320, 2e-5)
        report("head eps_00(q=0), no LFE vs EPSILON_TDDFT_11 (without Drude)", (etot0[:, 0, 0] - eD)[idx], h320, 2e-5)

    if drude and os.path.exists(P("ref_121d", "PLASMA_11.OUT")) and np.allclose(qd, [1, 0, 0]):
        print("Q5. Drude term against stock ELK task 121 (intraband)")
        wpE = float(open(P("ref_121d", "PLASMA_11.OUT")).read().split()[0])
        pl = [float(x) for x in open(P(bd, "plasma.dat")).read().strip().split("\n")[-1].split()]
        wpB = pl[3] if deg else pl[4]
        Dd = drude_tensor(False, dtol, dsw, dst)
        if not deg:
            # ELK task 121 is a restart: it uses the 10-digit EFERMI.OUT, BCSDiel the 14-digit
            # efermi of VARIABLES.OUT (difference ~3e-11 Ha -> ~1e-9 in wp through sdelta)
            report("wp (p_ii only) vs PLASMA_11.OUT (10 digits)", wpB, wpE, 5e-9)
            w121, e1 = read2(P("ref_121", "EPSILON_11.OUT")); _, e1d = read2(P("ref_121d", "EPSILON_11.OUT"))
            dd = np.loadtxt(P(bd, "drude.dat"), comments="#")
            jd = [int(np.argmin(np.abs(w - x))) for x in w121]
            report("eps_D(w) vs EPSILON_11(intraband T) - EPSILON_11(F)", (dd[:, 1] + 1j * dd[:, 2])[jd], e1d - e1, 1e-8)
        print(f"  INFO  wp: degenerate subspace {np.sqrt(D[0,0] if deg else (drude_tensor(True, dtol, dsw, dst)[0,0])):.10f} Ha, "
              f"p_ii only {np.sqrt(Dd[0, 0]):.10f} Ha, ELK task 121 {wpE:.10f} Ha")
        print(f"  INFO  wp tensor (Ha^2), degenerate subspace:\n{np.array2string(drude_tensor(True, dtol, dsw, dst), precision=6)}")

    if drude and os.path.isdir(P("bcsdiel_q0")) and bd != "bcsdiel_q0":
        _, eq0 = read_eps_matrix(P("bcsdiel_q0", "EPS"), ivg, "eps_gg1_{g}_{gp}.dat")
        dd = np.loadtxt(P(bd, "drude.dat"), comments="#")
        report("eps_int,00(q=0): drude run - bcsdiel_q0 run = drude.dat", ebcs[iq0][:, 0, 0] - eq0[iq0][:, 0, 0],
               dd[:, 1] + 1j * dd[:, 2], 1e-12)

npass = sum(r[3] for r in results)
print(f"\nsummary: {npass} / {len(results)} passed")
sys.exit(0 if npass == len(results) else 1)
