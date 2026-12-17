"""BCSDiel Part 1 validation on the Si 4x4x4 test.

Run:  python3 -I validate_part1.py <test_dir>   (tests/run_tests.sh does it for tests/work/si444)
Directories used (relative to tests/Si_444):
  elk_mod       ELK_mod task 181: VZZ (window 3..6) + eps_ext, ground state
  bcsdiel       BCSDiel run on elk_mod outputs (tasks 0 1 2 3 4 7 10)
  bcsdiel_old   the same run with the pre-refactor code (regression, optional)
  ref_modfull   ELK_mod task 181 with empty window: full eps_GG'(q,w), same ground state
  ref_orig      original ELK tasks 180 (static EPSINV.OUT) + 320, same ground state
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from elkio import (read_variables, read_eps_matrix, read_epsinv, read_eigval,
                   read_blocks, gname, read_vzz_all, read_eps_ext)

ROOT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(HERE, "..")
P = lambda *a: os.path.join(ROOT, *a)
HA_EV = 27.211386245988
HBARC_KEV_A, BOHR_A = 1.973269631, 0.529177210903

results = []


def report(name, a, b, tol):
    a = np.asarray(a); b = np.asarray(b)
    err = np.abs(a - b).max() / np.abs(b).max()
    ok = bool(err < tol)
    results.append((name, err, tol, ok))
    print(f"  {'PASS' if ok else 'FAIL'}  {name:64s} rel.err = {err:.3e}  (tol {tol:.0e})")
    return err


def read_bin_svk(path, nk, ns):
    """EVALSV.OUT / OCCSV.OUT: per k vkl(3) real8, nstsv int4, values(nstsv) real8."""
    raw = open(path, "rb").read(); rl = 28 + 8 * ns
    assert len(raw) == nk * rl
    return np.array([np.frombuffer(raw[i * rl + 28:(i + 1) * rl], "<f8") for i in range(nk)])


def read320(path):
    """tddftlr output: real-part block, blank line, imaginary-part block."""
    bl, cur = [], []
    for l in open(path):
        t = l.split()
        if not t:
            if cur: bl.append(np.array(cur, float)); cur = []
        else:
            cur.append(t)
    if cur: bl.append(np.array(cur, float))
    return bl[0][:, 0], bl[0][:, 1] + 1j * bl[1][:, 1]


# ---------------------------------------------------------------- inputs (ELK)
V = read_variables(P("elk_mod", "VARIABLES.OUT"))
ngrf = int(V["ngrf"][0]); ng = ngrf
ivg = np.array([int(x) for x in V["ivg"][:3 * ng]]).reshape(ng, 3)
ngridk = np.array([int(x) for x in V["ngridk"]])
nkpt, nqpt = int(V["nkpt"][0]), int(V["nqpt"][0])
nkptnr = int(np.prod(ngridk))
nstsv = int(V["nstsv"][0])
nstmin, nstmax = int(V["nstminrf"][0]), int(V["nstmaxrf"][0])
nst = nstmax - nstmin + 1
swidth = float(V["swidth"][0])
w = np.array([[float(y) for y in x.split()] for x in V["wrf"]])[:, 0]; nw = len(w)
vkl = np.array([float(x) for x in V["vkl"]]).reshape(-1, 3)
vql = np.array([float(x) for x in V["vql"]]).reshape(-1, 3)
wqpt = np.array([float(x) for x in V["wqpt"]])
bvec = np.array([float(x) for x in V["bvec"]]).reshape(3, 3).T          # bvec[:, j] = b_j
nqptnr = int(np.prod([int(x) for x in V["ngridq"]]))
ivkik = np.array([int(x) for x in V["ivkik"]]).reshape(ngridk[::-1]).transpose(2, 1, 0)
omega = float(V["omega"][0])
nsymlat = int(V["nsymlat"][0]); nsymcrys = int(V["nsymcrys"][0])
symlat = np.array([int(x) for x in V["symlat"]]).reshape(nsymlat, 3, 3).transpose(0, 2, 1)  # symlat[l][i,j]
lspl = [int(x) - 1 for x in V["lsplsymc"]]
S = np.array([symlat[l] for l in lspl])                                  # S[isym][i,j]
eb = read_bin_svk(P("elk_mod", "EVALSV.OUT"), nkpt, nstsv)
ob = read_bin_svk(P("elk_mod", "OCCSV.OUT"), nkpt, nstsv)
eig, occ = read_eigval(P("elk_mod", "EIGVAL.OUT"))
print(f"ngrf={ng} nkpt={nkpt} nkptnr={nkptnr} nqpt={nqpt} states {nstmin}..{nstmax} "
      f"nw={nw} eta={swidth} Omega={omega} nsymcrys={nsymcrys}")


def irr(v):
    i = np.mod(np.rint(v * ngridk).astype(int), ngridk)
    return ivkik[i[0], i[1], i[2]] - 1


print("reading VZZ ...")
B = read_vzz_all(P("elk_mod"), ivg, nqpt, nst, nkptnr)
print(f"  NaN/Inf entries in VZZ: {np.sum(~np.isfinite(B))}")


def eps_int_python(e, o):
    """Independent implementation of the chi0 formula (documentation Eq. chi0)."""
    out = np.zeros((nqpt, nw, ng, ng), dtype=complex)
    sl = slice(nstmin - 1, nstmax)
    for iq in range(nqpt):
        for ik in range(nkptnr):
            jk = irr(vkl[ik]); jkq = irr(vkl[ik] + vql[iq])
            ei, ej = e[jk, sl], e[jkq, sl]
            t1 = omega * (o[jk, sl][:, None] - o[jkq, sl][None, :]) / nkptnr
            for a, b in zip(*np.nonzero(np.abs(t1) >= 1e-8)):
                out[iq] -= (t1[a, b] / (w + ei[a] - ej[b] + 1j * swidth))[:, None, None] * B[iq, ik, a, b][None]
    return out + np.eye(ng)[None, None]


eps_int_py = eps_int_python(eb, ob)
assert np.all(np.isfinite(eps_int_py))

# ---------------------------------------------------------------- A
print("\nA. BCSDiel eps_int vs independent Python formula (binary eigenvalues)")
wb, eps_int_bcs = read_eps_matrix(P("bcsdiel", "EPS"), ivg, "eps_gg1_{g}_{gp}.dat")
assert np.allclose(wb / HA_EV, w, atol=1e-9), "frequency grids differ"
report("eps_int GG'(q,w), all G,G',q,w", eps_int_bcs, eps_int_py, 1e-12)
report("chi0_int only (eps_int - 1)", eps_int_bcs - np.eye(ng), eps_int_py - np.eye(ng), 1e-12)

# ---------------------------------------------------------------- D
print("\nD. eps00_Gamma / eps00_q / eps_gg (no LFE) vs Python")
_, e00q = read_blocks(P("bcsdiel", "eps00_q.dat"))
report("eps00_q.dat (G=G'=0, all q)", e00q, eps_int_py[:, :, 0, 0], 1e-12)
_, e00g = read_blocks(P("bcsdiel", "eps00_Gamma.dat"))
report("eps00_Gamma.dat (q=0)", e00g[0], eps_int_py[0, :, 0, 0], 1e-12)
egg = np.stack([read_blocks(P("bcsdiel", "EPS", f"eps_gg_{gname(g)}_{gname(g)}.dat"))[1] for g in ivg], -1)
report("eps_gg diagonal (all G,q,w)", egg, np.einsum("qwgg->qwg", eps_int_py), 1e-12)

# ---------------------------------------------------------------- B
print("\nB. eps_int(BCSDiel) + eps_ext(ELK_mod) - 1  vs  full ELK eps (ref_modfull)")
_, eps_ext = read_eps_ext(P("elk_mod"), ivg, nqpt)
_, eps_full = read_eps_ext(P("ref_modfull"), ivg, nqpt)
eps_tot = eps_int_bcs + eps_ext - np.eye(ng)
report("eps_GG'(q,w) total, all G,G',q,w", eps_tot, eps_full, 1e-12)
report("chi0 total (eps - 1)", eps_tot - np.eye(ng), eps_full - np.eye(ng), 1e-12)
e_txt = np.abs(eps_int_python(eig, occ) + eps_ext - np.eye(ng) - eps_full).max() / np.abs(eps_full).max()
print(f"  INFO  same with the 10-digit EIGVAL.OUT (old reader): rel.err = {e_txt:.3e}")

# ---------------------------------------------------------------- C
print("\nC. local-field effects: 1/[eps^-1]_GG (task 10) vs ELK")
epsM_ref = 1.0 / np.einsum("qwgg->qwg", np.linalg.inv(eps_full))      # (nq,nw,ng)
_, z = read_blocks(P("bcsdiel", "epsgg_total_frominverse.dat"))         # blocks: ig outer, iq inner
epsM_bcs = z.reshape(ng, nqpt, nw).transpose(1, 2, 0)
report("eps_M(q,w) = 1/[eps^-1]_00, all q,w", epsM_bcs[..., 0], epsM_ref[..., 0], 1e-12)
report("1/[eps^-1]_GG, all G,q,w", epsM_bcs, epsM_ref, 1e-12)

# ---------------------------------------------------------------- E
ver = tuple(int(x) for x in V["version"][:3]) if "version" in V else (0, 0, 0)
# ELK >= 10.5 accumulates chi0 in single precision in tasks 180/320 (the BCSDiel port of
# task 181 stays in double precision): the comparison with them is limited to ~1e-6
TOL_E = 1e-8 if ver < (10, 5, 0) else 1e-5
TOL_320 = 1e-7 if ver < (10, 5, 0) else 1e-5
print(f"\nE. against the ORIGINAL ELK tasks 180/320 (ref_orig, same ground state); ELK {'.'.join(map(str, ver))}"
      + ("" if ver < (10, 5, 0) else ": single-precision chi0 in 180/320, tolerance 1e-5"))
vq0, einv0 = read_epsinv(P("ref_orig", "EPSINV.OUT"), nqpt, ng, 1)
# with bare_coul (task 181 of the port) v differs from stock ELK's regularised gclq for q != 0;
# at q = 0 both are 4pi/G^2 (G != 0) and the head/wings come from PMAT: compare q = 0 only
bare = int(V["bare_coul"][0]) == 1 if "bare_coul" in V else False
qs = slice(0, 1) if bare else slice(None)
lab = "q=0 (bare Coulomb: q != 0 differs by design)" if bare else "all q"
report(f"static eps^-1_GG'(q) {lab} vs EPSINV.OUT", np.linalg.inv(eps_tot[qs, 0]), einv0[qs, 0], TOL_E)
report(f"static eps_M(q) {lab} vs EPSINV.OUT", epsM_bcs[qs, 0, 0], 1 / einv0[qs, 0, 0, 0], TOL_E)
if bare:
    d = np.abs(epsM_bcs[1:, 0, 0] / (1 / einv0[1:, 0, 0, 0]) - 1)
    print(f"  INFO  q != 0: static eps_M bare / regularised(stock) - 1: {np.array2string(d, precision=3)}")
wt, e320 = read320(P("ref_orig", "EPSILON_TDDFT_11.OUT"))
_, m320 = read320(P("ref_orig", "EPSM_TDDFT_11.OUT"))
idx = [int(np.argmin(np.abs(w - x))) for x in wt]
report("head eps_00(q=0,w), no LFE vs task 320 EPSILON_TDDFT_11", eps_tot[0, idx, 0, 0], e320, TOL_320)
e_m = np.abs(epsM_bcs[0, idx, 0] - m320).max() / np.abs(m320).max()
e3 = eps_tot[0].copy(); e3[:, 0, 1:] *= np.sqrt(3); e3[:, 1:, 0] *= np.sqrt(3)
e_m3 = np.abs((1 / np.linalg.inv(e3)[:, 0, 0])[idx] - m320).max() / np.abs(m320).max()
print("  INFO  eps_M(q=0) with LFE vs task 320 EPSM_TDDFT_11 (ELK q=0 wing convention, doc P1-13):")
print(f"        as computed: {e_m:.3e};  with q=0 wings x sqrt(3): {e_m3:.3e}")

# ---------------------------------------------------------------- F: histogram
print("\nF. |q+G| histogram vs independent star enumeration (explicit rotations S^T(q+G))")
cart = lambda vl: bvec @ vl


def star_histogram(epsd, kisto=0.0, dbin=0.5):
    """epsd(nq,nw,ng). For each irreducible q, one S per distinct S^T q (mod G);
    vectors S^T(q+G') for all G' carry eps_G'G'(q)."""
    entries = []                        # (|v| keV, iq, ig)
    for iq in range(nqpt):
        reps = []
        for s in S:
            qs = vql[iq] @ s
            if not any(np.abs((qs - r) - np.rint(qs - r)).sum() < 1e-6 for r, _ in reps):
                reps.append((qs, s))
        assert len(reps) == round(wqpt[iq] * nqptnr), (iq, len(reps), wqpt[iq] * nqptnr)
        for _, s in reps:
            for ig in range(ng):
                v = (vql[iq] + ivg[ig]) @ s
                entries.append((np.linalg.norm(cart(v)) * HBARC_KEV_A / BOHR_A, iq, ig))
    k = np.array([e[0] for e in entries])
    kmx = k.max() if kisto <= 0 else min(kisto, k.max())
    nbin = max(1, int(np.ceil(kmx / dbin * (1 - 1e-12))))
    acc = np.zeros((nbin, nw), complex); cnt = np.zeros(nbin)
    for kk, iq, ig in entries:
        if kk > kmx * (1 + 1e-12): continue
        ib = min(int(kk / dbin), nbin - 1)
        acc[ib] += epsd[iq, :, ig]; cnt[ib] += 1
    return acc / np.maximum(cnt, 1)[:, None], cnt, len(entries)


def read_iso(path):
    a = np.loadtxt(path, skiprows=1)
    return a[:, 2] + 1j * a[:, 3]


for label, epsd, fname in [("no LFE (task 4)", np.einsum("qwgg->qwg", eps_int_bcs), "eps_iso.dat"),
                           ("LFE total (task 10)", epsM_bcs, "eps_iso_lfe.dat")]:
    h, cnt, nent = star_histogram(epsd)
    report(f"{fname}: {label}", read_iso(P("bcsdiel", fname)).reshape(h.shape), h, 1e-12)
print(f"  (each irreducible (q,G) weighted by the star size: {nent} = nqptnr x ngrf = {nqptnr * ng} entries)")
# symmetry: eps_GG(q) = eps_{S^T G, S^T G}(q) for S in the little group of q (S^T q = q).
# ELK's own eps satisfies this only to ~1e-3 (single-precision wavefunctions in genvchi0)
# and much worse at q = 0 with LFE (wings (px+py+pz)/3, doc P1-13): reported, not tested.
def sym_dev(arr, qs):
    m = 0.0
    for iq in qs:
        for s in S:
            if np.abs(vql[iq] @ s - vql[iq]).sum() > 1e-8: continue
            for ig in range(ng):
                jg = [j for j in range(ng) if np.all(ivg[j] == ivg[ig] @ s)][0]
                m = max(m, np.abs(arr[iq, :, ig] - arr[iq, :, jg]).max())
    return m / np.abs(arr[qs]).max()


diag_elk = np.einsum("qwgg->qwg", eps_full)
qn0 = list(range(1, nqpt))
print("  INFO  little-group asymmetry max|eps_GG - eps_SG,SG| / max|eps| (BCSDiel vs ELK's own eps):")
print(f"        no LFE, q != 0: {sym_dev(np.einsum('qwgg->qwg', eps_tot), qn0):.2e}  vs ELK {sym_dev(diag_elk, qn0):.2e}")
print(f"        LFE,    q != 0: {sym_dev(epsM_bcs, qn0):.2e}  vs ELK {sym_dev(epsM_ref, qn0):.2e}")
print(f"        LFE,    q  = 0: {sym_dev(epsM_bcs, [0]):.2e}  vs ELK {sym_dev(epsM_ref, [0]):.2e}  (q=0 wings, P1-13)")

# ---------------------------------------------------------------- R: regression
if os.path.isdir(P("bcsdiel_old")):
    print("\nR. regression: refactored vs pre-refactor BCSDiel (old: 10-digit EIGVAL.OUT)")
    _, old = read_eps_matrix(P("bcsdiel_old", "EPS"), ivg, "eps_gg1_{g}_{gp}.dat")
    e = np.abs(old - eps_int_bcs).max() / np.abs(eps_int_bcs).max()
    print(f"  INFO  EPS/eps_gg1_*: rel.diff = {e:.3e} (expected ~1e-8, eigenvalue precision)")
    rows = [l.split() for l in open(P("bcsdiel_old", "fort.1024")) if l.strip()]
    f = np.array([[float(x) for x in r] for r in rows])
    old_m = (f[:, 1] + 1j * f[:, 2]).reshape(ng, nqpt, nw).transpose(1, 2, 0)
    e = np.abs(old_m - epsM_bcs).max() / np.abs(epsM_bcs).max()
    print(f"  INFO  combine 1/[eps^-1]_GG: rel.diff = {e:.3e}")
    hn = read_iso(P("bcsdiel", "eps_iso_lfe.dat")); ho = read_iso(P("bcsdiel_old", "eps_iso_lfe.dat"))
    if hn.shape == ho.shape:
        print(f"  INFO  eps_iso_lfe.dat: max |new-old| / max|new| = "
              f"{np.abs(hn - ho).max() / np.abs(hn).max():.3e} (histogram fixed: G rotation, bins)")

print("\nsummary:", sum(r[3] for r in results), "/", len(results), "passed")
