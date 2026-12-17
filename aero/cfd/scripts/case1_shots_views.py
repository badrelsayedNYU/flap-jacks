r"""Case 1 'screenshots' drawn in matplotlib from the Fluent view exports (scripts\case1_fluent_export_views.py):
  C1_flap_compare.png         mid-flap section (y = 0.516 m) pressure coefficient, flap 0 / +10 / -10 deg
  C1_mesh_section_r516.png    mid-flap section cell centres coloured by cell size: prism layers, flap and hinge
  C1_mesh_overview.png        meridional plane x = 0, cell centres coloured by cell size, cell count in the title
  C1_yplus_C1-1.png           y+ on the blade, both sides (max in the title)
  C1_tipvortex_C1-1.png       vorticity magnitude on a plane 0.15 m downstream of the rotor plane
  C1_model_BC.png             domain and boundary conditions (schematic to scale, meridional view + sector)
Values are CFD (cell centres). Usage: python scripts\case1_shots_views.py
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
from matplotlib.patches import Rectangle, Wedge, FancyArrowPatch  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from case1_shots_mpl import frame, marks, tri_plot, G  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
V = ROOT + r"\data\case1\views"
OUT = ROOT + r"\results\course\Case1_steady_rotor\screenshots"
RHO, U, RPM, R = 1.225, 5.0, 530.5, 0.63
NOTE = ("CFD · coarse mesh, Ansys Student licence · uniform axial inflow, no tilt or shear · sealed hinge and flap-end gaps "
        "(course-track deviation) · drawn in matplotlib from Fluent cell-centre exports")


def rd(name):
    d = pd.read_csv(os.path.join(V, name), skipinitialspace=True); d.columns = [c.strip() for c in d.columns]
    return d


def col(d, key):
    c = [k for k in d.columns if key in k]
    return d[c[0]].values if c else None


def save(fig, name):
    fig.text(0.99, 0.01, NOTE, ha="right", fontsize="x-small", style="italic")
    fig.savefig(os.path.join(OUT, name), dpi=300); plt.close(fig); print("wrote", name)


def main():
    os.makedirs(OUT, exist_ok=True)
    om = RPM * 2 * np.pi / 60; q = 0.5 * RHO * (U ** 2 + (om * 0.516) ** 2)
    # ---- flap compare ----
    fig, axs = plt.subplots(3, 1, figsize=(10, 9), sharex=True)
    for ax, (run, lab) in zip(axs, (("C1-1", "δ 0"), ("C1-2", "flap +10°"), ("C1-3", "flap −10°"))):
        d = rd("%s_sec516.csv" % run)
        x, z = col(d, "x-coord"), col(d, "z-coord"); cp = col(d, "pressure") / q
        m = (np.abs(x) < 0.12) & (np.abs(z) < 0.05)
        sc = ax.scatter(x[m] * 1e3, z[m] * 1e3, c=cp[m], s=2, marker="s", cmap="RdBu_r", vmin=-2, vmax=1, linewidths=0)
        ax.set_aspect("equal"); ax.set_ylabel("z (downwind), mm"); ax.set_title("%s (%s)" % (run, lab), loc="left")
        ax.set_xlim(-20, 35); ax.set_ylim(8, 34)
    axs[-1].set_xlabel("x, mm (LE toward −x; blade moves toward −x)")
    cb = fig.colorbar(sc, ax=axs, shrink=0.8); cb.set_label("Cp = p / (½ρ(V² + (Ωr)²)), r = 0.516 m")
    fig.suptitle("Mid-flap section y = 0.516 m: pressure coefficient with the flap at 0, +10°, −10° (CFD, D7)")
    save(fig, "C1_flap_compare.png")
    # ---- mesh section ----
    d = rd("C1-1_sec516.csv"); x, z = col(d, "x-coord"), col(d, "z-coord"); cv = col(d, "cell-volume")
    if True:
        if cv is not None:
            h = np.cbrt(cv) * 1e3
        else:   # cell volume not exported for this plane: local cell size ~ spacing to the nearest cell centre in the plane
            from scipy.spatial import cKDTree
            dd, _ = cKDTree(np.c_[x, z]).query(np.c_[x, z], k=2); h = dd[:, 1] * 1e3
        fig, axs = plt.subplots(1, 2, figsize=(13, 5))
        for ax, (xl, zl, t) in zip(axs, (((-25, 40), (5, 36), "whole section"), ((8, 28), (15, 26), "flap and trailing edge"))):
            m = (x * 1e3 > xl[0] - 5) & (x * 1e3 < xl[1] + 5) & (z * 1e3 > zl[0] - 5) & (z * 1e3 < zl[1] + 5)
            sc = ax.scatter(x[m] * 1e3, z[m] * 1e3, c=np.log10(h[m]), s=3 if t == "whole section" else 8, cmap="viridis", linewidths=0)
            ax.set_xlim(*xl); ax.set_ylim(*zl); ax.set_aspect("equal"); ax.set_title(t); ax.set_xlabel("x, mm"); ax.set_ylabel("z, mm")
        cb = fig.colorbar(sc, ax=axs, shrink=0.8)
        cb.set_label("log10 (cell size, mm): " + ("cube root of volume" if cv is not None else "spacing to the nearest cell centre on the plane"))
        fig.suptitle("Mesh M2, mid-flap section y = 0.516 m: cell centres (15 prism layers, first cell 8 µm); 278,044 cells")
        save(fig, "C1_mesh_section_r516.png")
    # ---- mesh overview ----
    p = os.path.join(V, "C1-1_merid.csv")
    if os.path.exists(p):
        d = rd("C1-1_merid.csv"); y, z, cv = col(d, "y-coord"), col(d, "z-coord"), col(d, "cell-volume")
        fig, ax = plt.subplots(figsize=(13, 4.8))
        sc = ax.scatter(z, y, c=np.log10(np.cbrt(cv) * 1e3), s=0.4, cmap="viridis", linewidths=0)
        ax.set_aspect("equal"); ax.set_xlabel("z (axial, wind →), m"); ax.set_ylabel("y (radial, blade on +y), m")
        cb = fig.colorbar(sc, ax=ax, shrink=0.8); cb.set_label("log10 (cell size, mm)")
        ax.set_title("Mesh M2 on the meridional plane x = 0 through the blade: 278,044 cells (120° sector); %d cell centres on this plane" % len(y))
        save(fig, "C1_mesh_overview.png")
    # ---- y+ ----
    d = rd("C1-1_yplus.csv"); X = np.c_[col(d, "x-coord"), col(d, "y-coord"), col(d, "z-coord")]; yp = col(d, "y-plus")
    if yp is not None:
        s, xc, _ = frame(X)
        # side from the blade surface export (same faces, same order is not guaranteed): use the section-normal coordinate
        from case1_shots_mpl import E_X, E_N, ST
        th = np.radians(np.interp(s, ST.r_m, ST.twist_deg)); mch = -np.sin(th)[:, None] * E_X + np.cos(th)[:, None] * E_N
        yn = ((X - G["P0"]) * mch).sum(1)
        ok = (s > 0.135) & (s < 0.625) & (xc > -0.02) & (xc < 1.02)
        fig, axs = plt.subplots(2, 1, figsize=(11, 6.5), sharex=True)
        for ax, m, nm in ((axs[0], ok & (yn > 0), "suction side"), (axs[1], ok & (yn <= 0), "pressure side")):
            im = tri_plot(ax, s[m], xc[m], yp[m], "magma", 0, 5)
            marks(ax); ax.set_ylim(1.05, -0.05); ax.set_ylabel("x/c"); ax.set_title(nm, loc="left")
        axs[1].set_xlabel("radius along the pitch axis, m")
        cb = fig.colorbar(im, ax=axs, shrink=0.9); cb.set_label("y+ (colour range clipped at 5)")
        fig.suptitle("C1-1 (D7, δ 0): wall y+ on the blade — mean %.2f, max %.1f (on the 0.3 mm blunt trailing-edge strip)" % (yp.mean(), yp.max()))
        save(fig, "C1_yplus_C1-1.png")
    # ---- wake vorticity ----
    p = os.path.join(V, "C1-1_wake015.csv")
    if os.path.exists(p):
        d = rd("C1-1_wake015.csv"); x, y = col(d, "x-coord"), col(d, "y-coord"); w = col(d, "vorticity")
        if w is not None:
            fig, ax = plt.subplots(figsize=(8, 7))
            sc = ax.scatter(x, y, c=np.log10(w + 1e-3), s=7, cmap="inferno", vmin=0, vmax=3.5, linewidths=0)
            ax.add_patch(plt.Circle((0, 0), R, fill=False, ls="--", color="w", lw=0.8))
            ax.set_aspect("equal"); ax.set_xlim(-0.9, 0.9); ax.set_ylim(-0.1, 0.9); ax.set_xlabel("x, m"); ax.set_ylabel("y, m")
            cb = fig.colorbar(sc, ax=ax, shrink=0.8); cb.set_label("log10 vorticity magnitude, 1/s")
            ax.set_title("C1-1: vorticity 0.15 m downstream of the rotor plane (120° sector);\nthe far-field cells here are ~20-40 mm,\ntoo coarse to resolve a distinct tip vortex (R dashed)")
            save(fig, "C1_tipvortex_C1-1.png")
    # ---- model / BC schematic ----
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(14, 5.2), gridspec_kw=dict(width_ratios=[2.3, 1]))
    D = 2 * R; zi, zo, ro = -2 * D, 5 * D, 2 * D
    a1.add_patch(Rectangle((zi, 0), zo - zi, ro, fill=False, lw=1.2))
    a1.add_patch(Rectangle((-0.25, 0), 0.55, 0.25, color="#7f7f7f", alpha=0.6))
    a1.plot([0, 0], [0.13, R], color="#D55E00", lw=3); a1.plot([0, 0], [G["flap_in"] + 0.0, G["flap_out"]], color="#E69F00", lw=5)
    for txt, xy in (("velocity inlet\nV = 5 m/s, Tu 0.5 %, TVR 5\n(2D upstream)", (zi + 0.1, ro / 2)), ("pressure outlet\n(5D downstream)", (zo - 2.2, ro / 2)),
                    ("outer: symmetry (2D radius)", (1.0, ro - 0.25)), ("spinner / tail cone hub (r 0.25 m; no-slip over the R3 hub length, slip elsewhere)", (0.4, 0.05)),
                    ("blade (no-slip), flap orange", (0.1, R + 0.05))):
        a1.text(*xy, txt, fontsize="small")
    a1.add_patch(FancyArrowPatch((zi - 0.5, ro / 2), (zi + 0.0, ro / 2), arrowstyle="->", mutation_scale=15))
    a1.set_xlim(zi - 0.6, zo + 0.2); a1.set_ylim(-0.2, ro + 0.3); a1.set_aspect("equal"); a1.set_xlabel("z (axial), m"); a1.set_ylabel("r, m")
    a1.set_title("Meridional view (to scale): axis at r = 0, rotor plane z = 0")
    a2.add_patch(Wedge((0, 0), 2 * D, 30, 150, fill=False, lw=1.2))
    a2.plot([0, 0], [0.13, R], color="#D55E00", lw=3)
    a2.text(-2.2, 0.9, "periodic\n(±60° pair)", fontsize="small"); a2.text(1.3, 0.9, "periodic\n(±60° pair)", fontsize="small")
    a2.text(-0.9, 2.3, "rotating frame (MRF) about +Z\nΩ = 530.5 rpm (55.6 rad/s), CCW seen from +Z\nnon-conformal periodic interface, 120°", fontsize="small")
    a2.set_xlim(-2.6, 2.6); a2.set_ylim(-0.3, 2.9); a2.set_aspect("equal"); a2.set_xlabel("x, m"); a2.set_ylabel("y, m")
    a2.set_title("Sector seen from downwind (+Z): one blade on +y")
    fig.suptitle("Case 1 model and boundary conditions: 120° periodic sector, one blade, Transition SST, steady MRF")
    save(fig, "C1_model_BC.png")


if __name__ == "__main__":
    main()
