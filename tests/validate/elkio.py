"""Readers for the ELK / ELK_mod / BCSDiel files used in the Part 1 validation."""
import os
import numpy as np


def gname(v):
    """G-vector -> file-name fragment, Fortran format 3I0 (e.g. (1,-1,0) -> '1-10')."""
    return "".join(str(int(x)) for x in v)


def read_gvecrf(path):
    """ivg(ngrf,3) from GVECRF.OUT (2 header lines, then 'ig i1 i2 i3 ...')."""
    rows = []
    with open(path) as f:
        lines = f.readlines()
    for l in lines[2:]:
        t = l.split()
        if len(t) >= 4:
            rows.append([int(t[1]), int(t[2]), int(t[3])])
    return np.array(rows, dtype=int)


def read_variables(path):
    """VARIABLES.OUT -> dict name -> list of value strings (last occurrence wins)."""
    with open(path) as f:
        L = f.read().split("\n")
    d, i = {}, 0
    while i < len(L):
        t = L[i].split()
        if len(t) >= 1 and i + 1 < len(L) and len(L[i + 1].split()) == 2:
            try:
                typ, n = map(int, L[i + 1].split())
            except ValueError:
                i += 1
                continue
            d[t[0]] = [x.strip() for x in L[i + 2:i + 2 + n]]
            i += 2 + n
        else:
            i += 1
    return d


def read_blocks(path, ncol_min=3):
    """Files written as blocks: '# iq ...' header, rows 'w re im [...]', blank line.
    Returns (w(nw), z(nq,nw)) with z = re + i im."""
    blocks, cur, w = [], None, None
    with open(path) as f:
        for l in f:
            t = l.split()
            if not t:
                continue
            if t[0].startswith("#"):
                cur = []
                blocks.append(cur)
                continue
            if cur is None:          # file without '#' header (eps00_Gamma.dat)
                cur = []
                blocks.append(cur)
            cur.append([float(x) for x in t[:3]])
    a = np.array(blocks)            # (nq, nw, 3)
    return a[0, :, 0], a[:, :, 1] + 1j * a[:, :, 2]


def read_eps_matrix(folder, ivg, pattern):
    """Assemble eps(nq,nw,ngrf,ngrf) from one file per (G,G').
    pattern: e.g. 'EPS_{g}_{gp}_exp.OUT' or 'eps_gg1_{g}_{gp}.dat'."""
    ng = len(ivg)
    eps = None
    for i in range(ng):
        for j in range(ng):
            fn = os.path.join(folder, pattern.format(g=gname(ivg[i]), gp=gname(ivg[j])))
            w, z = read_blocks(fn)
            if eps is None:
                eps = np.zeros(z.shape + (ng, ng), dtype=complex)
            eps[:, :, i, j] = z
    return w, eps


def read_epsinv(path, nq, ng, nw):
    """ELK EPSINV.OUT (Intel direct access, no record markers):
    per q: vql(3) real8, ngrf, nwrf int4, epsi(ngrf,ngrf,nwrf) complex8 (Fortran order).
    Returns vql(nq,3), epsinv(nq,nw,ng,ng)."""
    reclen = 24 + 8 + 16 * ng * ng * nw
    raw = open(path, "rb").read()
    assert len(raw) == nq * reclen, (len(raw), nq * reclen)
    vql = np.zeros((nq, 3))
    out = np.zeros((nq, nw, ng, ng), dtype=complex)
    for iq in range(nq):
        r = raw[iq * reclen:(iq + 1) * reclen]
        vql[iq] = np.frombuffer(r[:24], dtype="<f8")
        n1, n2 = np.frombuffer(r[24:32], dtype="<i4")
        assert (n1, n2) == (ng, nw)
        z = np.frombuffer(r[32:], dtype="<c16").reshape((nw, ng, ng))  # C view of (ng,ng,nw) F-order
        out[iq] = np.transpose(z, (0, 2, 1))  # z[iw, jg, ig] -> [iw, ig, jg]
    return vql, out


def read_eigval(path):
    """EIGVAL.OUT -> e(nkpt,nstsv), occ(nkpt,nstsv)."""
    with open(path) as f:
        L = f.readlines()
    nkpt = int(L[0].split()[0]); nst = int(L[1].split()[0])
    e = np.zeros((nkpt, nst)); o = np.zeros((nkpt, nst))
    i = 2
    for ik in range(nkpt):
        while "k-point" not in L[i]:
            i += 1
        i += 2
        for ist in range(nst):
            t = L[i].split(); e[ik, ist] = float(t[1]); o[ik, ist] = float(t[2]); i += 1
    return e, o


def read_vzzq(folder, iq, ng, nst, nk):
    """Binary VZZQ_<iq>.OUT (ELK 11.2.3 port, putvzzq) -> (nk, nst, nst, ng, ng)
    indices [ik, i, j, G, G']; iq counted from 1."""
    with open(os.path.join(folder, f"VZZQ_{iq}.OUT"), "rb") as f:
        h = np.fromfile(f, "<i4", 6)
        assert h[0] == 1 and h[1] == ng and h[2] == nst and h[3] == nk and h[4] == iq, h
        f.seek(24 + 4 * nst + 24 + 12 * ng + 24 * nk)
        b = np.fromfile(f, "<c16", ng * ng * nst * nst * nk)
    return b.reshape((ng, ng, nst, nst, nk), order="F").transpose(4, 2, 3, 0, 1)


def read_vzz_all(folder, ivg, nq, nst, nk):
    """VZZ of all q -> (nq, nk, nst, nst, ng, ng): binary per-q files if present, else the
    text files VZZ_<G>_<G'>.OUT of elk-9.5.14_mod."""
    ng = len(ivg)
    if os.path.exists(os.path.join(folder, "VZZQ_1.OUT")):
        return np.array([read_vzzq(folder, iq + 1, ng, nst, nk) for iq in range(nq)])
    B = np.zeros((nq, nk, nst, nst, ng, ng), dtype=complex)
    for a in range(ng):
        for c in range(ng):
            L = open(os.path.join(folder, f"VZZ_{gname(ivg[a])}_{gname(ivg[c])}.OUT")).readlines()
            i = 11
            for iq in range(nq):
                i += 6
                for ik in range(nk):
                    i += 6
                    for s1 in range(nst):
                        i += 1
                        for s2 in range(nst):
                            t = L[i].replace("(", " ").replace(")", " ").replace(",", " ").split()
                            B[iq, ik, s1, s2, a, c] = complex(float(t[1]), float(t[2])); i += 1
                        i += 1
    return B


def read_eps_ext(folder, ivg, nq=None):
    """ELK eps_ext / full eps of task 181 -> (w(nw), eps(nq, nw, ng, ng)): binary
    EPSQ_<iq>_exp.OUT (ELK 11.2.3 port) if present, else EPS_<G>_<G'>_exp.OUT text files."""
    ng = len(ivg)
    if os.path.exists(os.path.join(folder, "EPSQ_1_exp.OUT")):
        out, iq = [], 1
        while os.path.exists(os.path.join(folder, f"EPSQ_{iq}_exp.OUT")) and (nq is None or iq <= nq):
            with open(os.path.join(folder, f"EPSQ_{iq}_exp.OUT"), "rb") as f:
                h = np.fromfile(f, "<i4", 5)
                assert h[0] == 1 and h[1] == ng and h[3] == iq, h
                nw = int(h[2])
                f.seek(20 + 24 + 12 * ng)
                wz = np.fromfile(f, "<c16", nw)
                e = np.fromfile(f, "<c16", ng * ng * nw).reshape((ng, ng, nw), order="F")
            out.append(e.transpose(2, 0, 1)); iq += 1
        return wz.real, np.array(out)
    return read_eps_matrix(folder, ivg, "EPS_{g}_{gp}_exp.OUT")
