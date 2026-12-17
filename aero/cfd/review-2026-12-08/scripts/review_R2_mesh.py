r"""Review R2.3 (7 Dec 2026 review): suction-side chordwise resolution on M1 / M2 / M3, compared with the Ansys guidance
for Transition SST meshes, plus the R1 bubble metrics on the three meshes.

Inputs: results\review\R1_bubble\data\fluent\C1-1-M1|C1-1|C1-1-M3_y<mm>.csv (read-only Fluent export, cell centres on the
        zx-planes y = 0.35 / 0.516 / 0.60 m), data\case1\runs\C1-1-M1|M2|M3\blade_faces.csv (y+), data\case1\mesh\*_meta.json
        (prism settings), results\review\R1_bubble\data\R1_bubble_metrics.csv, results\course\Case1_steady_rotor\data\C1_mesh_trend.csv.
Method: the first-layer cells (cell-wall distance < 10 um; the first prism is 8 um) cut by each plane are tied to the
        nearest blade face (side, x/c) as in review_R1_gamma.tie; the distinct x/c values of the suction-side ones give the
        chordwise cell count and the local spacing dx/c. The cut is not exactly normal to the chord line, so
        counts are good to about +-2 cells.
Guidance: Ansys Fluent Theory Guide, section 4.7.3 "Mesh Requirements" (Transition SST): y+ ~ 1 (onset moves upstream for
        y+ > 5), wall-normal expansion factor < 1.1, ~75-100 streamwise nodes for a mesh-independent flat plate and
        100-150 cells streamwise on each side of a blade for separation-induced transition; the Fluent User's Guide
        adds that laminar-separation regions need extra refinement.
        https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_th/flu_th_sec_turb_sst_grid.html
Outputs: results\review\R2_drag\data\R2_mesh_resolution.csv; results\review\R2_drag\figures\R2_mesh_resolution.png
Usage  : .venv\Scripts\python.exe scripts\review_R2_mesh.py
"""
import json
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
import review_R1_bubble as rb  # noqa: E402
import review_R1_gamma as rg  # noqa: E402

ROOT = rb.ROOT
OUT = ROOT + r"\results\review\R2_drag"
FIG, DAT = OUT + r"\figures", OUT + r"\data"
MESH = {"M1": ("C1-1-M1", "C1-1-M1"), "M2": ("C1-1-M2", "C1-1"), "M3": ("C1-1-M3", "C1-1-M3")}
CELLS = {"M1": 158469, "M2": 278044, "M3": 453646}     # Fluent counts (case1_deliverables.SOLVER_CELLS)
RADII = (0.35, 0.516, 0.60)


def main():
    os.makedirs(FIG, exist_ok=True); os.makedirs(DAT, exist_ok=True)
    Mb = pd.read_csv(os.path.join(rb.DAT, "R1_bubble_metrics.csv"))
    MT = pd.read_csv(ROOT + r"\results\course\Case1_steady_rotor\data\C1_mesh_trend.csv")
    rows, prof = [], {}
    for m, (folder, tag) in MESH.items():
        meta = json.load(open(ROOT + r"\data\case1\mesh\%s_d0_meta.json" % m))
        R = rb.load(folder)
        for r0 in RADII:
            c = np.interp(r0, rb.ST.r_m, rb.ST.chord_mm) / 1000
            n = rg.tie(R, rg.plane(tag, r0), r0)
            f = n[(n["cell-wall-distance"] < 1e-5)]
            xs = np.unique(np.round(f[f.suction].xc.values, 3)); xs = xs[(xs >= 0) & (xs <= 1)]
            xp = np.unique(np.round(f[~f.suction].xc.values, 3)); xp = xp[(xp >= 0) & (xp <= 1)]
            dx = np.diff(xs); xm = 0.5 * (xs[1:] + xs[:-1])
            mid = (xm > 0.3) & (xm < 0.8)
            k = (np.abs(R["s"] - r0) < 0.004) & R["suc"]
            yp = pd.read_csv(os.path.join(rb.pc.DATA, folder, "blade_faces.csv"), skipinitialspace=True)
            yp.columns = [cc.strip() for cc in yp.columns]
            mb = Mb[(Mb.run == ("C1-1" if m == "M2" else folder)) & (Mb.r_m == r0)].iloc[0]
            nb = int(((xs >= mb.x_sep) & (xs <= mb.x_reatt)).sum()) if np.isfinite(mb.x_reatt) else np.nan
            rows.append(dict(mesh=m, cells=CELLS[m], r_m=r0, chord_mm=1000 * c, n_suction_chordwise=len(xs),
                             n_pressure_chordwise=len(xp), dxc_mid_median=float(np.median(dx[mid])),
                             dx_mid_mm=float(1000 * c * np.median(dx[mid])), dxc_LE_min=float(dx.min()),
                             yplus_suction_max=float(yp["y-plus"].values[k].max()),
                             yplus_suction_mean=float(yp["y-plus"].values[k].mean()),
                             prism_first_um=1e6 * meta["prism_first_m"], prism_rate=meta["prism_rate"],
                             prism_layers=meta["prism_layers"], x_sep=mb.x_sep, x_reatt=mb.x_reatt,
                             cells_across_bubble=nb, source="CFD mesh (Fluent export) / mesh meta"))
            prof[(m, r0)] = (xm, dx)
    T = pd.DataFrame(rows)
    T["guidance_suction_cells_sep_induced"] = "100-150 (Fluent Theory Guide 4.7.3)"
    T["guidance_expansion"] = "< 1.1"
    T.to_csv(os.path.join(DAT, "R2_mesh_resolution.csv"), index=False)
    pd.set_option("display.width", 250); print(T.drop(columns=["source", "guidance_suction_cells_sep_induced", "guidance_expansion"]).round(4).to_string())
    print(MT.round(4).to_string())

    fig, ax = plt.subplots(1, 2, figsize=hs.fs(14, 5))
    cols = {"M1": "#7f7f7f", "M2": "#0072B2", "M3": "#56B4E9"}
    for m in MESH:
        xm, dx = prof[(m, 0.516)]
        ax[0].semilogy(xm, dx, "o-", ms=3, color=cols[m], label="%s (%s cells)" % (m, format(CELLS[m], ",")))
        t = T[T.mesh == m]
        ax[1].plot(t.r_m, t.n_suction_chordwise, "o-", color=cols[m], label=m)
    mb = Mb[(Mb.run == "C1-1") & (Mb.r_m == 0.516)].iloc[0]
    ax[0].axvspan(mb.x_sep, mb.x_reatt, color="#D55E00", alpha=0.1, label="C1-1 (M2) reversed-shear region")
    ax[0].set_xlabel("x/c"); ax[0].set_ylabel("suction-side chordwise cell size Δx/c"); ax[0].grid(alpha=0.3, which="both")
    ax[0].legend(fontsize="small"); ax[0].set_title("r = 0.516 m: suction-side first-layer cell spacing")
    ax[1].axhspan(100, 150, color="#009E73", alpha=0.12, label="Ansys guidance, separation-induced\ntransition: 100–150 per side")
    ax[1].axhspan(75, 100, color="#009E73", alpha=0.05, label="flat plate: 75–100 nodes")
    ax[1].set_ylim(0, 160); ax[1].set_xlabel("r, m"); ax[1].set_ylabel("suction-side cells along the chord")
    ax[1].grid(alpha=0.3); ax[1].legend(fontsize="small"); ax[1].set_title("chordwise cell count vs the Transition SST guidance")
    fig.suptitle("R2.3: chordwise resolution of M1 / M2 / M3 (cut by the planes y = 0.35 / 0.516 / 0.60 m; first prism 8 µm, rate 1.2, 15 layers)")
    fig.text(0.99, 0.006, "CFD mesh, read-only Fluent export of C1-1-M1/M2/M3 · coarse mesh, Ansys Student licence · guidance: Ansys "
             "Fluent Theory Guide 4.7.3 Mesh Requirements (Transition SST)", ha="right", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 0.95)); fig.savefig(os.path.join(FIG, "R2_mesh_resolution.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
