r"""Case 2 debug: evaluate the flap-morph weight (same formula as case2_udf.py / flap_morph.c) on every blade face
centre of the C1-1-M2 surface export, and report the weight on faces that the UDF does NOT move (blade_main etc.).
Any non-zero weight there means a motion discontinuity at the zone border.
Usage: python scripts\case2_weight_check.py   (prints a summary; writes data\case2\weight_check.csv)
"""
import os
import sys

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blade_geometry as bg  # noqa: E402
import post_case1 as pc  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"


def smooth(t):
    t = np.clip(t, 0, 1); return t * t * (3 - 2 * t)


def weight(X, pitch=0.0):
    g = bg.R3; st = pd.read_csv(bg.INP + r"\FlapJacks_blade_stations_from_qpr.csv")
    e_s = pc.E_S; e_x = np.array([1.0, 0, 0]); e_n = np.cross(e_x, e_s); e_n /= np.linalg.norm(e_n); e_x = np.cross(e_s, e_n)
    s = (X - g["P0"]) @ e_s
    ws = smooth((s - g["flap_in"]) / 0.003) * smooth((g["flap_out"] - s) / 0.003)
    c = np.interp(s, st.r_m, st.chord_mm / 1000); th = np.radians(np.interp(s, st.r_m, st.twist_deg) + pitch)
    d = np.cos(th)[:, None] * e_x + np.sin(th)[:, None] * e_n
    rel = X - g["P0"] - s[:, None] * e_s
    xc = (rel * d).sum(1) / c + g["xc_pitch"]
    wx = smooth((xc - g["xc_hinge"] + 0.02) / 0.04)
    return ws * wx, s, xc


def main():
    surf = pd.read_csv(ROOT + r"\results\course\Case1_pressure_for_Case3\C1_surface_C1-1.csv")
    X = surf[["x_mm", "y_mm", "z_mm"]].values / 1000
    ff = pd.read_csv(ROOT + r"\data\case2\runs\C2-smoke\flapfaces_step0000.csv", skipinitialspace=True)
    ff.columns = [c.strip() for c in ff.columns]
    F = ff[["x-coordinate", "y-coordinate", "z-coordinate"]].values
    dist, _ = cKDTree(F).query(X)
    moved = dist < 1e-6
    w, s, xc = weight(X)
    g = bg.R3
    print("P0", g["P0"], "flap_in/out", g["flap_in"], g["flap_out"], "xc_hinge", g["xc_hinge"], "xc_pitch", g["xc_pitch"])
    print("faces: total %d, in flap/cove/flap_ends export %d (export has %d)" % (len(X), moved.sum(), len(F)))
    print("weight on moved faces: min %.3f  p5 %.3f  median %.3f" % (w[moved].min(), np.percentile(w[moved], 5), np.median(w[moved])))
    nm = ~moved
    print("weight on NOT-moved faces: max %.3f, count w>0.01: %d, w>0.1: %d" % (w[nm].max(), (w[nm] > 0.01).sum(), (w[nm] > 0.1).sum()))
    bad = nm & (w > 0.01)
    if bad.any():
        print("  not-moved faces with w>0.01: s range %.4f..%.4f, x/c range %.3f..%.3f" % (s[bad].min(), s[bad].max(), xc[bad].min(), xc[bad].max()))
    print("moved faces: s range %.4f..%.4f, x/c range %.3f..%.3f" % (s[moved].min(), s[moved].max(), xc[moved].min(), xc[moved].max()))
    low = moved & (w < 0.99)
    print("moved faces with w<0.99: %d (x/c %.3f..%.3f)" % (low.sum(), xc[low].min() if low.any() else np.nan, xc[low].max() if low.any() else np.nan))
    # nearest not-moved face to each moved face: worst weight jump across the border
    tn = cKDTree(X[nm]); dd, ii = tn.query(X[moved])
    jump = np.abs(w[moved] - w[nm][ii]); near = dd < 0.002
    print("weight jump moved -> nearest not-moved face (within 2 mm): max %.3f, faces with jump>0.1: %d" % (jump[near].max(), (jump[near] > 0.1).sum()))
    pd.DataFrame(dict(x=X[:, 0], y=X[:, 1], z=X[:, 2], s=s, xc=xc, w=w, moved=moved)).to_csv(ROOT + r"\data\case2\weight_check.csv", index=False)


if __name__ == "__main__":
    main()
