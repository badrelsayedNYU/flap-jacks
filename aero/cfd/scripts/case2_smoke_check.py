r"""Case 2 smoke-test check: from the flap/cove/flap-end face exports at the snapshot steps, fit the rigid rotation of
the flap faces (Kabsch) relative to step 0 and compare with the commanded flap angle, axis and direction; plot a
mid-flap section slice at each snapshot.

Usage : python scripts\case2_smoke_check.py --run C2-smoke --expect 0:0,5:5,10:10,20:0
Output: data\case2\runs\<run>\smoke_check.json, results\course\Case2_moving_flap\figures\C2_smoke_slices.png
        (+ data\C2_smoke_check.csv)
"""
import argparse
import glob
import json
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from pathlib import Path  # noqa: E402
sys.path.insert(0, next(str(p / "plot_style") for p in Path(__file__).resolve().parents
                        if (p / "plot_style").is_dir()))
import house_style as hs  # noqa: E402
hs.use("web")
plt.rcParams["figure.constrained_layout.use"] = False  # layout done below with tight_layout
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blade_geometry as bg  # noqa: E402
import post_case1 as pc  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
OUT = ROOT + r"\results\course\Case2_moving_flap"
HD = pc.HINGE_DIR / np.linalg.norm(pc.HINGE_DIR)
NOTE = "coarse mesh, Ansys Student licence · dynamic-mesh flap (UDF morph: rigid turn about the hinge, blended into cove/flap ends, faded through the volume)"


def load(f):
    df = pd.read_csv(f, skipinitialspace=True); df.columns = [c.strip() for c in df.columns]
    return df[["x-coordinate", "y-coordinate", "z-coordinate"]].values


def kabsch(P, Q):
    """Rotation R, translation t with Q ~ R P + t."""
    pc_, qc = P.mean(0), Q.mean(0)
    H = (P - pc_).T @ (Q - qc); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc_


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--run", default="C2-smoke")
    ap.add_argument("--expect", default="0:0,5:5,10:10,20:0"); a = ap.parse_args()
    d = os.path.join(ROOT, r"data\case2\runs", a.run)
    exp = {int(k): float(v) for k, v in (x.split(":") for x in a.expect.split(","))}
    files = {int(re.findall(r"step(\d+)", f)[0]): f for f in glob.glob(os.path.join(d, "flapfaces_step*.csv"))}
    X0 = load(files[0])
    # flap-only faces at step 0: between the flap ends and aft of the cove (x/c > 0.82)
    g = bg.R3; e_s = pc.E_S; e_x = np.array([1.0, 0, 0]); e_n = np.cross(e_x, e_s); e_n /= np.linalg.norm(e_n); e_x = np.cross(e_s, e_n)
    st = pd.read_csv(bg.INP + r"\FlapJacks_blade_stations_from_qpr.csv")
    s = (X0 - pc.P0) @ e_s; c = np.interp(s, st.r_m, st.chord_mm) / 1000; th = np.radians(np.interp(s, st.r_m, st.twist_deg))
    dch = np.cos(th)[:, None] * e_x + np.sin(th)[:, None] * e_n; mch = -np.sin(th)[:, None] * e_x + np.cos(th)[:, None] * e_n
    rel = X0 - pc.P0 - s[:, None] * e_s
    xc = (rel * dch).sum(1) / c + g["xc_pitch"]; yc = (rel * mch).sum(1) / c
    flap = (s > g["flap_in"] + 0.004) & (s < g["flap_out"] - 0.004) & (xc > 0.82)
    rows = []
    for k in sorted(files):
        X = load(files[k])
        if len(X) != len(X0):
            rows.append(dict(step=k, error="face count changed")); continue
        R, t = kabsch(X0[flap], X[flap])
        ang = np.degrees(np.arccos(np.clip((np.trace(R) - 1) / 2, -1, 1)))
        if ang > 1e-6:
            w = np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]]); axis = w / np.linalg.norm(w)
        else:
            axis = HD.copy()
        signed = ang * np.sign(axis @ HD)
        # distance of the hinge point from its image (a rotation about the hinge axis keeps it fixed)
        hinge_err = np.linalg.norm(R @ pc.HINGE_PT + t - pc.HINGE_PT)
        resid = np.sqrt(np.mean(np.sum((X0[flap] @ R.T + t - X[flap]) ** 2, 1)))
        dz_te = (X[flap] - X0[flap])[:, 2][xc[flap] > 0.95].mean()
        rows.append(dict(step=k, delta_cmd_deg=exp.get(k, np.nan), delta_fit_deg=signed,
                         axis_angle_to_hinge_deg=float(np.degrees(np.arccos(min(1.0, abs(axis @ HD))))),
                         hinge_point_shift_mm=1e3 * hinge_err, rigid_fit_rms_um=1e6 * resid, TE_dz_mm=1e3 * dz_te,
                         n_flap_faces=int(flap.sum())))
    t_ = pd.DataFrame(rows); print(t_.round(4).to_string())
    os.makedirs(OUT + r"\figures", exist_ok=True); os.makedirs(OUT + r"\data", exist_ok=True)
    t_.to_csv(OUT + r"\data\C2_smoke_check.csv", index=False)
    ok = bool(all(abs(r["delta_fit_deg"] - r["delta_cmd_deg"]) < 0.5 and r["axis_angle_to_hinge_deg"] < 2 or r["delta_cmd_deg"] == 0
                  for r in rows if "error" not in r) and all("error" not in r for r in rows))
    json.dump(dict(rows=rows, passed=ok), open(os.path.join(d, "smoke_check.json"), "w"), indent=1, default=float)
    print("PASSED" if ok else "FAILED")
    # mid-flap section slice
    band = np.abs(s - 0.516) < 0.0025
    fig, ax = plt.subplots(figsize=hs.fs(9, 4.2))
    for k, col in zip(sorted(files), ("k", "#9ecae1", "#0072B2", "#D55E00", "#009E73")):
        X = load(files[k]); rl = X - pc.P0 - ((X - pc.P0) @ e_s)[:, None] * e_s
        cc = c[band]
        ax.plot(((rl * dch).sum(1)[band]) / cc + g["xc_pitch"], ((rl * mch).sum(1)[band]) / cc, ".", ms=3, color=col,
                label="step %d, commanded δ = %+g°" % (k, exp.get(k, np.nan)))
    ax.axvline(g["xc_hinge"], color="#E69F00", ls=":", label="hinge x/c 0.794")
    ax.set_xlim(0.6, 1.02); ax.set_aspect("equal", adjustable="datalim"); ax.grid(alpha=0.3)
    ax.set_xlabel("x/c (section frame at δ = 0)"); ax.set_ylabel("y/c (+ = suction side)")
    ax.set_title("Smoke test: flap/cove/flap-end face centres at r = 0.516 m (mid-flap), CFD mesh motion"); ax.legend(fontsize="x-small")
    fig.text(0.99, 0.01, NOTE, ha="right", fontsize="x-small", style="italic"); fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(OUT + r"\figures\C2_smoke_slices.png", dpi=300)


if __name__ == "__main__":
    main()
