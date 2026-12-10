r"""2-D section study, step 2: structured C-mesh around the SD7062 section, written as a Fluent 2-D ASCII .msh.

Section: r = 0.516 m of the CFD blade, chord 36.2 mm. The section is rotated nose-up by alpha so the free stream is +x.
Topology: C-grid. Inner boundary = wake cut (lower) + airfoil (lower TE -> LE -> upper TE) + wake cut (upper);
outer boundary = semicircle of radius R around the trailing edge plus two straight lines to the outlet.
Wall-normal spacing: first cell h0, geometric growth. Chordwise: two-sided Vinokur stretching per surface.
Grid lines leave the wall along (smoothed) surface normals and blend into the outer boundary.

Usage: python sec2d_mesh.py --shape {00,p10,m10} --side N --out NAME [--alpha 4.09] [--ds-le 8e-4] [--ds-te 1.5e-3]
       [--h0 1e-4] [--growth 1.08] [--R 25]
All lengths in chords except the written mesh (metres).
"""
import argparse
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

ROOT = r"C:\FlapJacks_CFD\cfd2d"
CHORD = 0.0362  # m, r = 0.516 m (inputs\FlapJacks_blade_stations_from_qpr.csv)


def vinokur(n, ds0, ds1):
    """n intervals on [0, 1], first spacing ds0, last ds1 (Vinokur 1983, two-sided)."""
    s0, s1 = 1.0 / (n * ds0), 1.0 / (n * ds1)
    A, B = np.sqrt(s0 / s1), np.sqrt(s0 * s1)
    xi = np.arange(n + 1) / n
    if B > 1.001:
        dy = brentq(lambda d: np.sinh(d) / d - B, 1e-6, 50)
        u = 0.5 * (1 + np.tanh(dy * (xi - 0.5)) / np.tanh(dy / 2))
    elif B < 0.999:
        dy = brentq(lambda d: np.sin(d) / d - B, 1e-6, np.pi - 1e-6)
        u = 0.5 * (1 + np.tan(dy * (xi - 0.5)) / np.tan(dy / 2))
    else:
        u = xi
    return u / (A + (1 - A) * u)


def geometric(L, h0, g):
    s = [0.0]
    h = h0
    while s[-1] + h < L:
        s.append(s[-1] + h)
        h *= g
    if L - s[-1] < 0.5 * (s[-1] - s[-2]):
        s[-1] = L
    else:
        s.append(L)
    s = np.array(s)
    return s * (L / s[-1])


def load_shape(tag):
    xy = np.loadtxt(os.path.join(ROOT, "geometry", "sd7062_f%s.dat" % tag), skiprows=1)
    # close a sub-1e-4 TE gap at the midpoint (the published file ends at x = 1.00001)
    if np.hypot(*(xy[0] - xy[-1])) < 1e-4:
        m = 0.5 * (xy[0] + xy[-1])
        xy[0] = xy[-1] = m
    return xy


def surface(xy, n_side, ds_le, ds_te):
    """Points from lower TE -> LE -> upper TE (2*n_side intervals). File order is upper TE -> LE -> lower TE."""
    s = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(xy, axis=0).T))])
    i_le = int(np.argmin(xy[:, 0]))
    fx, fy = PchipInterpolator(s, xy[:, 0]), PchipInterpolator(s, xy[:, 1])
    s_le = s[i_le]
    up = s_le * (1 - vinokur(n_side, ds_le / s_le, ds_te / s_le))            # LE -> upper TE
    L = s[-1] - s_le
    lo = s_le + L * vinokur(n_side, ds_le / L, ds_te / L)                    # LE -> lower TE
    s_new = np.concatenate([lo[::-1], up[1:]])  # lower TE -> LE -> upper TE
    return np.column_stack([fx(s_new), fy(s_new)])


def rotate(p, alpha_deg, xc=0.25):
    a = np.deg2rad(alpha_deg)
    x, y = p[:, 0] - xc, p[:, 1]
    return np.column_stack([xc + x * np.cos(a) + y * np.sin(a), -x * np.sin(a) + y * np.cos(a)])


def build(tag, n_side, alpha, ds_le, ds_te, h0, growth, R, wake_growth=1.06, smooth_passes=40):
    af = rotate(surface(load_shape(tag), n_side, ds_le, ds_te), alpha)
    te = 0.5 * (af[0] + af[-1])
    af[0] = af[-1] = te
    wx = te[0] + geometric(R, ds_te, wake_growth)  # TE -> outlet
    Nw, Na = len(wx) - 1, len(af) - 1
    Ni = 2 * Nw + Na
    P0 = np.vstack([np.column_stack([wx[::-1][:-1], np.full(Nw, te[1])]), af,
                    np.column_stack([wx[1:], np.full(Nw, te[1])])])
    # outer boundary
    t = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(af, axis=0).T))])
    t /= t[-1]
    phi = -np.pi / 2 - np.pi * t
    Q = np.vstack([np.column_stack([wx[::-1][:-1], np.full(Nw, te[1] - R)]),
                   np.column_stack([te[0] + R * np.cos(phi), te[1] + R * np.sin(phi)]),
                   np.column_stack([wx[1:], np.full(Nw, te[1] + R)])])
    # normals (fluid side = left of the i direction)
    T = np.gradient(P0, axis=0)
    T /= np.hypot(*T.T)[:, None]
    n_raw = np.column_stack([-T[:, 1], T[:, 0]])
    arc = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(P0, axis=0).T))])
    U = Q - P0
    LQ = np.hypot(*U.T)
    U /= LQ[:, None]
    s = geometric(R, h0, growth)
    Nk = len(s) - 1
    X = np.zeros((Ni + 1, Nk + 1, 2))
    for k, sk in enumerate(s):
        f = sk / R
        # normals smoothed along the boundary over a width ~ the wall distance (rays fan out, never cross)
        sig = 0.5 * sk
        Wt = np.exp(-0.5 * ((arc[:, None] - arc[None, :]) / max(sig, 1e-9)) ** 2)
        n = Wt @ n_raw if sig > 1e-6 else n_raw.copy()
        n /= np.hypot(*n.T)[:, None]
        w = np.clip((sk - 0.3) / 3.0, 0.0, 1.0)  # far out, turn the rays toward the outer-boundary points
        d = (1 - w) * n + w * U
        d /= np.hypot(*d.T)[:, None]
        # march along the ray; the f^3 term lands the last node on the outer boundary and is ~0 near the wall
        X[:, k] = P0 + sk * d + (f ** 3 * (LQ - R))[:, None] * U
    X[:, 0] = P0
    return X, Nw, Na, Ni, Nk


def quality(X):
    a, b, c, d = X[:-1, :-1], X[1:, :-1], X[1:, 1:], X[:-1, 1:]
    area = 0.5 * ((c[..., 0] - a[..., 0]) * (d[..., 1] - b[..., 1]) - (d[..., 0] - b[..., 0]) * (c[..., 1] - a[..., 1]))
    # orthogonality proxy: angle between i and k edges at each cell's first corner
    e1, e2 = b - a, d - a
    cosang = np.abs((e1 * e2).sum(-1)) / (np.hypot(*e1.T).T * np.hypot(*e2.T).T)
    return area, cosang


def write_msh(path, X, Nw, Na, Ni, Nk, scale):
    nid = np.arange((Ni + 1) * (Nk + 1)).reshape(Ni + 1, Nk + 1) + 1
    # merge the wake cut and the TE: lower node (i,0) == upper node (Ni-i, 0) for i <= Nw
    for i in range(Nw + 1):  # includes the trailing-edge node
        nid[i, 0] = nid[Ni - i, 0]
    used = np.unique(nid)
    remap = np.zeros(nid.max() + 1, dtype=np.int64)
    remap[used] = np.arange(1, len(used) + 1)
    nid = remap[nid]
    xy = np.zeros((len(used), 2))
    xy[nid.ravel() - 1] = X.reshape(-1, 2)
    cid = np.arange(Ni * Nk).reshape(Ni, Nk) + 1

    zones = {"interior-fluid": ("interior", []), "airfoil": ("wall", []), "inlet": ("velocity-inlet", []),
             "outlet": ("pressure-outlet", [])}

    def face(zone, n0, n1, cl, cr):
        """cl = cell left of n0->n1, cr = cell right (0 = none). Fluent 2-D: c0 is on the left of n0->n1
        (checked on a 3x2 test mesh: c0 on the right gave all faces left-handed and negative volumes)."""
        if cl == 0:
            n0, n1, cl, cr = n1, n0, cr, 0
        zones[zone][1].append((n0, n1, cl, cr))

    # i-faces: nodes (i,k)->(i,k+1); left of that direction (i decreasing side) is cell (i-1,k)
    for i in range(Ni + 1):
        for k in range(Nk):
            left = cid[i - 1, k] if i > 0 else 0
            right = cid[i, k] if i < Ni else 0
            zone = "interior-fluid" if (left and right) else "outlet"
            face(zone, nid[i, k], nid[i, k + 1], left, right)
    # k-faces: nodes (i,k)->(i+1,k); left = cell (i,k) (k increasing), right = cell (i,k-1)
    for k in range(Nk + 1):
        for i in range(Ni):
            left = cid[i, k] if k < Nk else 0
            if k == 0:
                if Nw <= i < Nw + Na:
                    face("airfoil", nid[i, 0], nid[i + 1, 0], left, 0)
                elif i < Nw:  # wake cut: the cell across is (Ni-1-i, 0)
                    face("interior-fluid", nid[i, 0], nid[i + 1, 0], left, cid[Ni - 1 - i, 0])
                continue  # upper-wake k=0 faces are the same faces as the lower ones
            right = cid[i, k - 1]
            face("interior-fluid" if left else "inlet", nid[i, k], nid[i + 1, k], left, right)

    code = {"interior": 2, "wall": 3, "velocity-inlet": 10, "pressure-outlet": 5}
    nf = sum(len(v[1]) for v in zones.values())
    ncell = Ni * Nk
    with open(path, "w") as f:
        f.write('(0 "SD7062 2-D C-mesh, r 0.516 m section")\n(2 2)\n')
        f.write("(10 (0 1 %x 0 2))\n(12 (0 1 %x 0))\n(13 (0 1 %x 0))\n" % (len(xy), ncell, nf))
        f.write("(10 (1 1 %x 1 2)(\n" % len(xy))
        np.savetxt(f, xy * scale, fmt="%.9e")
        f.write("))\n(12 (2 1 %x 1 3))\n" % ncell)
        first, zid, names = 1, 3, []
        for name, (typ, rows) in zones.items():
            rows = np.array(rows, dtype=np.int64)
            f.write("(13 (%x %x %x %x 2)(\n" % (zid, first, first + len(rows) - 1, code[typ]))
            np.savetxt(f, rows, fmt="%x")
            f.write("))\n")
            names.append((zid, typ, name))
            first += len(rows)
            zid += 1
        f.write("(45 (2 fluid fluid)())\n")
        for zid, typ, name in names:
            f.write("(45 (%d %s %s)())\n" % (zid, typ, name))
    return {k: len(v[1]) for k, v in zones.items()}, ncell, len(xy)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shape", default="00")
    ap.add_argument("--side", type=int, default=260)
    ap.add_argument("--out", required=True)
    ap.add_argument("--alpha", type=float, default=4.09)
    ap.add_argument("--ds-le", type=float, default=8e-4)
    ap.add_argument("--ds-te", type=float, default=1.5e-3)
    ap.add_argument("--h0", type=float, default=1e-4)
    ap.add_argument("--growth", type=float, default=1.08)
    ap.add_argument("--R", type=float, default=25.0)
    a = ap.parse_args()
    X, Nw, Na, Ni, Nk = build(a.shape, a.side, a.alpha, a.ds_le, a.ds_te, a.h0, a.growth, a.R)
    area, cosang = quality(X)
    path = os.path.join(ROOT, "mesh", a.out + ".msh")
    fz, ncell, nnode = write_msh(path, X, Nw, Na, Ni, Nk, CHORD)
    summ = dict(out=a.out, shape=a.shape, alpha=a.alpha, cells_per_side=a.side, cells=ncell, nodes=nnode, Ni=Ni, Nk=Nk,
                wake_cells=Nw, ds_le_c=a.ds_le, ds_te_c=a.ds_te, h0_c=a.h0, growth=a.growth, R_c=a.R,
                min_area_c2=float(area.min()), n_negative=int((area <= 0).sum()),
                max_cos_wall_layer=float(cosang[:, 0].max()), max_cos=float(cosang.max()), face_zones=fz)
    json.dump(summ, open(os.path.join(ROOT, "mesh", a.out + ".json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in summ.items() if k != "face_zones"}))
    # figure: near-body and TE zoom
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    for axi, (xl, yl, step) in zip(ax, [((-0.2, 1.3), (-0.45, 0.45), 2), ((0.7, 1.1), (-0.15, 0.15), 1),
                                        ((-0.03, 0.05), (-0.04, 0.04), 1)]):
        for k in range(0, X.shape[1], step):
            axi.plot(X[:, k, 0], X[:, k, 1], "k-", lw=0.15)
        for i in range(0, X.shape[0], step):
            axi.plot(X[i, :, 0], X[i, :, 1], "k-", lw=0.15)
        axi.set_xlim(*xl); axi.set_ylim(*yl); axi.set_aspect("equal")
    ax[0].set_title("%s: %d cells, %d per side" % (a.out, ncell, a.side), fontsize=9)
    ax[1].set_title("trailing edge and flap", fontsize=9); ax[2].set_title("leading edge", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(ROOT, "results", "figures", "mesh_%s.png" % a.out), dpi=200)


if __name__ == "__main__":
    main()
