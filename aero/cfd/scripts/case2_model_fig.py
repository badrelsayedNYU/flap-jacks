r"""Case 2 model figure: the flap-morph weight (same formula as the UDF, case2_weight_check.weight) on a mid-flap
section and along the span, plus the C2-1 flap motion law. Output: results\course\Case2_moving_flap\screenshots\C2_model_BC.png
Usage: python scripts\case2_model_fig.py
"""
import os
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
import post_case1 as pc  # noqa: E402
from case2_weight_check import weight  # noqa: E402
import blade_geometry as bg  # noqa: E402

OUT = r"C:\FlapJacks_CFD\results\course\Case2_moving_flap\screenshots"
G = bg.R3
ST = pd.read_csv(bg.INP + r"\FlapJacks_blade_stations_from_qpr.csv")
E_S = pc.E_S; E_X = np.array([1.0, 0, 0]); E_N = np.cross(E_X, E_S); E_N /= np.linalg.norm(E_N); E_X = np.cross(E_S, E_N)
HCORE, DFADE = 0.008, 0.050


def vol_weight(X):
    """volume morph weight, as flap_morph_vol in the UDF"""
    s = (X - G["P0"]) @ E_S
    c = np.interp(s, ST.r_m, ST.chord_mm / 1000); th = np.radians(np.interp(s, ST.r_m, ST.twist_deg))
    d = np.cos(th)[:, None] * E_X + np.sin(th)[:, None] * E_N; n = -np.sin(th)[:, None] * E_X + np.cos(th)[:, None] * E_N
    rel = X - G["P0"] - s[:, None] * E_S
    xc = (rel * d).sum(1) / c + G["xc_pitch"]; yn = (rel * n).sum(1)
    dist = np.hypot(np.maximum(0, (xc - 1) * c), np.maximum(0, np.abs(yn) - HCORE))
    sm = lambda u: np.clip(u, 0, 1) ** 2 * (3 - 2 * np.clip(u, 0, 1))  # noqa: E731
    eb = 0.003 + dist; cb = 0.02 + dist / c
    ws = sm((s - G["flap_in"]) / eb) * sm((G["flap_out"] - s) / eb)
    wx = sm((xc - G["xc_hinge"] + cb) / (2 * cb))
    return np.where(dist < DFADE, ws * wx * (1 - sm(dist / DFADE)), 0.0)


def main():
    os.makedirs(OUT, exist_ok=True)
    s0 = 0.516; c = np.interp(s0, ST.r_m, ST.chord_mm / 1000); th = np.radians(np.interp(s0, ST.r_m, ST.twist_deg))
    d = np.cos(th) * E_X + np.sin(th) * E_N; n = -np.sin(th) * E_X + np.cos(th) * E_N
    xc = np.linspace(-0.2, 1.6, 400); yn = np.linspace(-0.05, 0.05, 200)
    XC, YN = np.meshgrid(xc, yn)
    P = G["P0"] + s0 * E_S + ((XC - G["xc_pitch"]) * c)[..., None] * d + YN[..., None] * n
    W = vol_weight(P.reshape(-1, 3)).reshape(XC.shape)
    fig = plt.figure(figsize=(14, 6.2)); gs = fig.add_gridspec(2, 2, width_ratios=[1.2, 1])
    a1 = fig.add_subplot(gs[:, 0]); a2 = fig.add_subplot(gs[0, 1]); a3 = fig.add_subplot(gs[1, 1])
    im = a1.contourf(XC * c * 1e3, YN * 1e3, W, levels=np.linspace(0, 1, 11), cmap="magma")
    # SD7062-like outline from the C1-1 blade faces near the section
    surf = pd.read_csv(r"C:\FlapJacks_CFD\results\course\Case1_pressure_for_Case3\C1_surface_C1-1.csv")
    X = surf[["x_mm", "y_mm", "z_mm"]].values / 1000; ss = (X - G["P0"]) @ E_S; m = np.abs(ss - s0) < 0.002
    rel = X[m] - G["P0"] - ss[m][:, None] * E_S
    a1.plot(((rel @ d) / c + G["xc_pitch"]) * c * 1e3, (rel @ n) * 1e3, "w.", ms=2)
    hx = G["xc_hinge"] * c * 1e3
    a1.plot(hx, 0, "+", color="#D55E00", ms=14, mew=2); a1.text(hx, 4, " hinge axis (R3)", color="#D55E00", fontsize="small")
    a1.set_aspect("equal"); a1.set_xlabel("chordwise from the LE, mm"); a1.set_ylabel("normal to the chord, mm")
    cb = fig.colorbar(im, ax=a1, shrink=0.7); cb.set_label("fraction of the flap rotation applied (w)")
    a1.set_title("Mid-flap section r = 0.516 m: mesh-motion weight\n(w = 1: turns rigidly with the flap; 0: fixed)")
    sp = np.linspace(0.44, 0.60, 800)
    Ps = G["P0"] + sp[:, None] * E_S + ((0.95 - G["xc_pitch"]) * np.interp(sp, ST.r_m, ST.chord_mm / 1000))[:, None] * \
        (np.cos(np.radians(np.interp(sp, ST.r_m, ST.twist_deg)))[:, None] * E_X + np.sin(np.radians(np.interp(sp, ST.r_m, ST.twist_deg)))[:, None] * E_N)
    a2.plot(sp, weight(Ps)[0], color="#0072B2"); a2.axvspan(G["flap_in"], G["flap_out"], color="#E69F00", alpha=0.15, label="flap span")
    a2.set_xlabel("radius, m"); a2.set_ylabel("w at x/c 0.95"); a2.legend(fontsize="small"); a2.grid(alpha=0.3)
    a2.set_title("Span weight: 3 mm smooth band at each flap end")
    dt = 6.2834e-4; k = np.arange(0, 306); t = k * dt; dl = 10 * np.clip((t - 30 * dt) / (5 * dt), 0, 1)
    a3.plot(t * 1e3, dl, color="#D55E00"); a3.set_xlabel("time, ms"); a3.set_ylabel("δ, deg"); a3.grid(alpha=0.3)
    a3.set_title("C2-1 motion law: 30 steps at 0°, ramp over 5 steps, hold +10°")
    fig.suptitle("Case 2 model: Case 1 sector and boundaries + flap moved by a dynamic-mesh UDF about the R3 hinge axis "
                 "(no smoothing); MRF 530.5 rpm, V 5 m/s")
    fig.text(0.99, 0.01, "CFD set-up · coarse mesh, Ansys Student licence (278,044 cells) · dt = 2° = 0.628 ms · uniform axial inflow, no tilt or shear · "
             "weights computed from the UDF formula", ha="right", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 0.94)); fig.savefig(os.path.join(OUT, "C2_model_BC.png"), dpi=300); plt.close(fig)
    print("wrote C2_model_BC.png")


if __name__ == "__main__":
    main()
