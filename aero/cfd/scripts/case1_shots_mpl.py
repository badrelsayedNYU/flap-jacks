r"""Case 1 'screenshots' drawn in matplotlib from exported Fluent data (as Case 5 did):
  C1_cp_surface_<run>.png          surface Cp on both sides, blade unwrapped (radius vs x/c)
  C1_wallshear_<run>_suction.png   suction-side wall-shear direction; reversed chordwise shear (separation) in red
  C1_mesh_blade.png                M2 blade surface mesh (suction side), flap/hinge/flap ends marked
Inputs: results\course\Case1_pressure_for_Case3\C1_surface_<run>.csv (CFD face data), case1\mesh\surf_M2_d0.msh.
Usage: python scripts\case1_shots_mpl.py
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
import matplotlib.tri as mtri  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blade_geometry as bg  # noqa: E402
import post_case1 as pc  # noqa: E402
from case1_geom_check_outer import read_msh  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
OUT = ROOT + r"\results\course\Case1_steady_rotor\screenshots"
SRC = ROOT + r"\results\course\Case1_pressure_for_Case3"
RHO = 1.225
COND = {"C1-1": (5.0, 530.5, "D7, δ 0"), "C1-2": (5.0, 530.5, "D7, flap +10°"), "C1-3": (5.0, 530.5, "D7, flap −10°"),
        "C1-4": (5.0, 530.5, "D7, pitch +1.5°"), "C1-5": (5.655, 600.0, "R7, flap +10°")}
NOTE = ("CFD · coarse mesh, Ansys Student licence · uniform axial inflow, no tilt or shear · sealed hinge and flap-end gaps "
        "(course-track deviation) · drawn in matplotlib from exported Fluent face data")
G = bg.R3
ST = pd.read_csv(bg.INP + r"\FlapJacks_blade_stations_from_qpr.csv")
E_S = pc.E_S; E_X = np.array([1.0, 0, 0]); E_N = np.cross(E_X, E_S); E_N /= np.linalg.norm(E_N); E_X = np.cross(E_S, E_N)


def frame(X, pitch=0.0):
    s = (X - G["P0"]) @ E_S
    c = np.interp(s, ST.r_m, ST.chord_mm) / 1000; th = np.radians(np.interp(s, ST.r_m, ST.twist_deg) + pitch)
    dch = np.cos(th)[:, None] * E_X + np.sin(th)[:, None] * E_N
    rel = X - G["P0"] - s[:, None] * E_S
    return s, (rel * dch).sum(1) / c + G["xc_pitch"], dch


def marks(ax):
    for v in (G["flap_in"], G["flap_out"]):
        ax.axvline(v, color="k", lw=0.6, ls="--")
    ax.axhline(G["xc_hinge"], color="#E69F00", lw=0.8, ls=":")
    ax.text(G["flap_in"], 1.02, " flap", fontsize="x-small", va="bottom")


def tri_plot(ax, s, xc, v, cmap, vmin, vmax):
    tr = mtri.Triangulation(s, xc)
    a, b, c = tr.triangles.T
    big = np.maximum.reduce([np.abs(s[a] - s[b]), np.abs(s[b] - s[c]), np.abs(s[a] - s[c])]) > 0.02
    tr.set_mask(big)
    return ax.tripcolor(tr, v, cmap=cmap, vmin=vmin, vmax=vmax, shading="gouraud")


def main():
    os.makedirs(OUT, exist_ok=True)
    for run, (V, rpm, lab) in COND.items():
        d = pd.read_csv(os.path.join(SRC, "C1_surface_%s.csv" % run))
        X = d[["x_mm", "y_mm", "z_mm"]].values / 1000
        pitch = 1.5 if run == "C1-4" else 0.0
        s, xc, dch = frame(X, pitch)
        r = np.hypot(X[:, 0], X[:, 1]); om = rpm * 2 * np.pi / 60
        cp = d.p_gauge_Pa.values / (0.5 * RHO * (V ** 2 + (om * r) ** 2))
        suc = d.nz.values > 0          # wind toward +Z: suction side faces downwind (+Z)
        ok = (xc > -0.02) & (xc < 1.02)
        fig, axs = plt.subplots(2, 1, figsize=hs.fs(11, 6.5), sharex=True)
        for ax, m, nm in ((axs[0], suc & ok, "suction side (downwind, +Z)"), (axs[1], ~suc & ok, "pressure side (upwind, −Z)")):
            im = tri_plot(ax, s[m], xc[m], cp[m], "RdBu_r", -2.0, 1.0)
            marks(ax); ax.set_ylabel("x/c"); ax.set_ylim(1.05, -0.05); ax.set_title(nm, loc="left")
        axs[1].set_xlabel("radius along the pitch axis, m")
        cb = fig.colorbar(im, ax=axs, shrink=0.9); cb.set_label("Cp = p / (½ρ(V² + (Ωr)²))")
        fig.suptitle("%s (%s): blade surface pressure coefficient, unwrapped (dashed = flap ends, dotted = hinge x/c 0.794)" % (run, lab))
        fig.text(0.99, 0.01, NOTE, ha="right", fontsize="x-small", style="italic")
        fig.savefig(os.path.join(OUT, "C1_cp_surface_%s.png" % run), dpi=300); plt.close(fig)

        if run in ("C1-1", "C1-2", "C1-3"):
            tau = d[["tau_x_Pa", "tau_y_Pa", "tau_z_Pa"]].values
            tc = (tau * dch).sum(1); ts_ = tau @ E_S; mag = np.linalg.norm(tau, axis=1)
            m = suc & ok
            fig, ax = plt.subplots(figsize=hs.fs(11, 4.8))
            rev = m & (tc < 0)
            ax.scatter(s[m & ~rev], xc[m & ~rev], s=3, c="#9ecae1", label="attached: chordwise wall shear toward the TE")
            ax.scatter(s[rev], xc[rev], s=4, c="#D55E00", label="reversed chordwise wall shear (separated / recirculating)")
            sel = np.where(m)[0][::3]
            u = ts_[sel] / (mag[sel] + 1e-12); w = tc[sel] / (mag[sel] + 1e-12)
            ax.quiver(s[sel], xc[sel], u * 0.004, w * 0.02, angles="xy", scale_units="xy", scale=1, width=0.0012, color="k", alpha=0.6)
            marks(ax); ax.set_ylim(1.05, -0.05); ax.set_xlabel("radius along the pitch axis, m"); ax.set_ylabel("x/c")
            fr = rev.sum() / m.sum() * 100
            ax.set_title("%s (%s): suction-side wall shear (arrows = direction; %.0f %% of suction-side faces reversed)" % (run, lab, fr))
            ax.legend(fontsize="small", loc="lower left")
            fig.text(0.99, 0.01, NOTE, ha="right", fontsize="x-small", style="italic"); fig.tight_layout(rect=(0, 0.03, 1, 1))
            fig.savefig(os.path.join(OUT, "C1_wallshear_%s_suction.png" % run), dpi=300); plt.close(fig)
            print(run, "reversed suction faces %.1f %%" % fr, "outboard of 0.45 m: %.1f %%" % (100 * (rev & (s > 0.45)).sum() / (m & (s > 0.45)).sum()))

    # surface mesh
    P, F, names = read_msh(ROOT + r"\case1\mesh\surf_M2_d0.msh")
    fig, axs = plt.subplots(1, 2, figsize=hs.fs(13, 5.2), gridspec_kw=dict(width_ratios=[2.2, 1]))
    nt = 0
    cols = {"blade_main": "#0072B2", "flap": "#D55E00", "cove": "#E69F00", "flap_ends": "#009E73", "blade_te": "#7f7f7f"}
    for zid, T in F.items():
        nm = names.get(zid, str(zid))
        if nm not in cols:
            continue
        cen = P[T].mean(1)
        nrm = np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]])
        keep = nrm[:, 2] > 0 if nm != "blade_te" else np.ones(len(T), bool)
        nt += len(T)
        s, xc, _ = frame(P)
        for ax in axs:
            ax.triplot(mtri.Triangulation(s, xc, T[keep]), lw=0.15, color=cols[nm])
        axs[0].plot([], [], color=cols[nm], label=nm)
    for ax in axs:
        marks(ax); ax.set_ylim(1.05, -0.05); ax.set_xlabel("radius along the pitch axis, m"); ax.set_ylabel("x/c")
    axs[1].set_xlim(G["flap_in"] - 0.015, G["flap_in"] + 0.04); axs[1].set_ylim(1.02, 0.65); axs[1].set_title("zoom: inner flap end and hinge cove")
    axs[0].legend(fontsize="small", loc="lower left")
    fig.suptitle("Mesh M2: blade surface mesh, suction side, unwrapped (%s surface triangles on the blade; volume 278,044 cells)" % format(nt, ","))
    fig.text(0.99, 0.01, NOTE.replace("exported Fluent face data", "the M2 surface mesh file"), ha="right", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 0.96)); fig.savefig(os.path.join(OUT, "C1_mesh_blade.png"), dpi=300); plt.close(fig)
    print("mesh zones", sorted(set(names.values())))


if __name__ == "__main__":
    main()
