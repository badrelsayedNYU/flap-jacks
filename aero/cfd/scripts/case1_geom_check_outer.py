r"""Outer-blade and flap geometry check (note of 5 Dec: "if Cp does not move toward BEM with refinement, check
outer-blade and flap geometry before the flap variants").

Independent of blade_geometry.py's own section arrays: the blade is read back from the SURFACE MESH that Fluent
Meshing used (case1\mesh\surf_<level>_d0.msh), sliced with planes normal to the pitch axis, and each section is
compared with the station table (chord, twist) and with the SD7062 coordinates (t/c, camber, shape).
Flap span sections are also checked for steps / kinks at the hinge (x/c 0.794) at delta = 0.

Output: results\course\Case1_steady_rotor\data\C1_geom_check_outer.csv (+ printed table)
Usage : python scripts\case1_geom_check_outer.py [--level M3]
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blade_geometry as bg  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
BLADE_ZONES = ("blade_main", "blade_te", "flap_ends", "flap", "cove")


def read_msh(path):
    txt = open(path).read().split("\n")
    i = 0; nodes = None; faces = {}; names = {}
    while i < len(txt):
        L = txt[i]
        if L.startswith("(10 (1 "):
            n = int(L.split()[3], 16); nodes = np.loadtxt(txt[i + 1:i + 1 + n]); i += n + 1; continue
        if L.startswith("(13 (") and not L.startswith("(13 (0 "):
            p = L.split(); zid = int(p[1].lstrip("("), 16); a, b = int(p[2], 16), int(p[3], 16)
            n = b - a + 1
            faces[zid] = np.array([[int(v, 16) for v in r.split()[:3]] for r in txt[i + 1:i + 1 + n]]) - 1
            i += n + 1; continue
        if L.startswith("(45 ("):
            p = L.replace("(", " ").replace(")", " ").split(); names[int(p[1])] = p[3]
        i += 1
    return nodes, faces, names


def slice_tris(P, T, p0, nrm):
    d = (P - p0) @ nrm
    pts = []
    for t in T:
        dd = d[t]
        if dd.min() > 0 or dd.max() < 0:
            continue
        for k in range(3):
            a, b = t[k], t[(k + 1) % 3]
            if (d[a] < 0) != (d[b] < 0):
                w = d[a] / (d[a] - d[b]); pts.append(P[a] + w * (P[b] - P[a]))
    return np.array(pts)


def sd7062():
    xy = np.loadtxt(bg.INP + r"\sd7062.dat", skiprows=1)
    ile = np.argmin(xy[:, 0]); up = xy[:ile + 1][::-1]; lo = xy[ile:]
    xs = np.linspace(0.002, 0.998, 400)
    yu = np.interp(xs, up[:, 0], up[:, 1]); yl = np.interp(xs, lo[:, 0], lo[:, 1])
    return xs, yu, yl


def section_props(Q2):
    """Q2: (n,2) section points in (tangential, normal) coords -> chord, angle, t/c, camber/c, curves."""
    D = np.linalg.norm(Q2[:, None] - Q2[None], axis=2)
    i, j = np.unravel_index(np.argmax(D), D.shape)
    c = D[i, j]
    # LE = the end on the leading side: for the turbine blade, LE leads at -x (tangential) -> smaller tangential coord
    le, te = (Q2[i], Q2[j]) if Q2[i, 0] < Q2[j, 0] else (Q2[j], Q2[i])
    ch = (te - le) / c
    ang = np.degrees(np.arctan2(ch[1], ch[0]))
    nrm = np.array([-ch[1], ch[0]])
    xc = (Q2 - le) @ ch / c; yc = (Q2 - le) @ nrm / c
    bins = np.linspace(0, 1, 41); up, lo, xm = [], [], []
    for a, b in zip(bins[:-1], bins[1:]):
        m = (xc >= a) & (xc < b)
        if m.sum() >= 2:
            up.append(yc[m].max()); lo.append(yc[m].min()); xm.append(0.5 * (a + b))
    up, lo, xm = map(np.array, (up, lo, xm))
    return c, ang, xc, yc, xm, up, lo


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--level", default="M3"); a = ap.parse_args()
    P, F, names = read_msh(ROOT + r"\case1\mesh\surf_%s_d0.msh" % a.level)
    T = np.concatenate([F[z] for z, n in names.items() if n in BLADE_ZONES])
    st = pd.read_csv(bg.INP + r"\FlapJacks_blade_stations_from_qpr.csv")
    g = bg.R3; e_s = g["e_s"] / np.linalg.norm(g["e_s"])
    e_x = np.array([1.0, 0, 0]); e_n = np.cross(e_x, e_s); e_n /= np.linalg.norm(e_n); e_x = np.cross(e_s, e_n)
    xs, yu0, yl0 = sd7062()
    tc0 = (yu0 - yl0).max(); cam0 = (0.5 * (yu0 + yl0)).max()
    rows = []
    for s in (0.30, 0.40, 0.45, 0.47, 0.50, 0.53, 0.56, 0.58, 0.60, 0.62):
        Q = slice_tris(P, T, g["P0"] + s * e_s, e_s)
        Q2 = np.column_stack([(Q - g["P0"]) @ e_x, (Q - g["P0"]) @ e_n])
        c, ang, xc, yc, xm, up, lo = section_props(Q2)
        c_tab = np.interp(s, st.r_m, st.chord_mm) / 1000; tw_tab = np.interp(s, st.r_m, st.twist_deg)
        # shape deviation from SD7062 (+ TE thickening 0.3 mm), in % chord, on the binned upper / lower curves
        tt = g["te_thick"] / c_tab
        dev_u = up - (np.interp(xm, xs, yu0) + 0.5 * tt * xm); dev_l = lo - (np.interp(xm, xs, yl0) - 0.5 * tt * xm)
        hm = (xm > 0.72) & (xm < 0.87)
        rows.append(dict(r_m=s, flap_span=bool(g["flap_in"] <= s <= g["flap_out"]),
                         chord_mm_mesh=1000 * c, chord_mm_table=1000 * c_tab, d_chord_pct=100 * (c / c_tab - 1),
                         angle_deg_mesh=abs(ang), twist_deg_table=tw_tab, d_angle_deg=abs(ang) - tw_tab,
                         tc_pct_mesh=100 * (up - lo).max(), tc_pct_sd7062=100 * tc0,
                         camber_pct_mesh=100 * (0.5 * (up + lo)).max(), camber_pct_sd7062=100 * cam0,
                         max_shape_dev_pct_c=100 * max(np.abs(dev_u).max(), np.abs(dev_l).max()),
                         hinge_region_dev_pct_c=100 * max(np.abs(dev_u[hm]).max(), np.abs(dev_l[hm]).max())))
    t = pd.DataFrame(rows)
    out = ROOT + r"\results\course\Case1_steady_rotor\data\C1_geom_check_outer.csv"
    t.to_csv(out, index=False)
    pd.set_option("display.width", 250)
    print(t.round(3).to_string()); print("wrote", out)


if __name__ == "__main__":
    main()
