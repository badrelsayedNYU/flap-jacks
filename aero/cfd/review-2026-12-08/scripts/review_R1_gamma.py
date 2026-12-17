r"""Review R1.4 + R3.1 (7 Dec 2026 review): intermittency and turbulence intensity from the read-only Fluent export.

Inputs: results\review\R1_bubble\data\fluent\C1-1_y<mm>.csv, C1-6_y<mm>.csv  (scripts\review_R1_gamma_export.py:
        cell-centre values on the zx-planes y = 0.35 / 0.516 / 0.60 m, read from the saved C1-1-M2 and C1-6 case+data,
        no iterations), data\case1\runs\<run>\blade_faces.csv (via review_R1_bubble.load), R1 section CSVs.
Method:
  - near-blade plane cells (wall distance < 3 mm) are tied to the nearest blade face lying within 2 mm of the plane
    (same y); that face gives the side (suction / pressure) and x/c (section frame of case1_deliverables);
  - gamma ("intermittency", Fluent's transported Langtry-Menter variable; the freestream value is 1, so the maximum
    across the whole boundary layer is always ~1 at its edge; this is a deviation from the review's "max gamma across
    the boundary layer", logged in RUN_LOG). What is reported instead, per x/c bin on the suction side:
      gamma_wall  = mean gamma of cells with d < 0.1 mm (first cells, inside the viscous sublayer),
      gamma_inner = max gamma of cells with d < 0.3 mm (inner part of the layer, below the BL edge at this Re),
    so a laminar layer shows gamma_wall, gamma_inner << 1 and transition shows both rising to ~1;
  - mut_ratio_inner = max eddy-viscosity ratio mu_t/mu for d < 0.3 mm, C1-1 and C1-6 (shows where the near-wall
    layer is turbulent in each model);
  - Tu_local = sqrt(2k/3) / W (W = sqrt(V^2 + (Omega r)^2), geometric) at d in 1-3 mm (just outside the layer);
  - upstream Tu (R3.1): cells within |x| < 0.05 m of the blade, z < 0 (upstream, wind toward +Z), Tu = sqrt(2k/3) / V
    and / W, against z; Fluent's own "turb-intensity" uses the reference velocity and is not used.
Outputs: results\review\R1_bubble\data\R1_gamma_C1-1_r<mm>.csv, R1_upstream_Tu.csv
         results\review\R1_bubble\figures\R1_gamma_cp_cf.png, R1_upstream_Tu.png   (R3 also uses the Tu table)
Usage  : .venv\Scripts\python.exe scripts\review_R1_gamma.py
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
from scipy.spatial import cKDTree  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import review_R1_bubble as rb  # noqa: E402

FL = rb.DAT + r"\fluent"
RADII = (0.35, 0.516, 0.60)
V, RPM = 5.0, 530.5
OM = RPM * 2 * np.pi / 60
NOTE = rb.NOTE.replace("final-iteration face export", "read-only Fluent export of the saved case+data (no iterations)")


def plane(run, r0):
    d = pd.read_csv(os.path.join(FL, "%s_y%03d.csv" % (run, round(r0 * 1000))), skipinitialspace=True)
    d.columns = [c.strip() for c in d.columns]
    return d


def tie(R, d, r0):
    """nearest blade face (within 2 mm of the plane) for every plane cell with wall distance < 3 mm"""
    f = np.abs(R["X"][:, 1] - r0) < 0.002
    tree = cKDTree(R["X"][f][:, [0, 2]])
    near = d[d["cell-wall-distance"] < 0.003].copy()
    dist, i = tree.query(near[["x-coordinate", "z-coordinate"]].values)
    near["xc"] = R["xc"][f][i]; near["suction"] = R["suc"][f][i]; near["d_face"] = dist
    return near


def main():
    R1 = rb.load("C1-1-M2"); R6 = rb.load("C1-6")
    M = pd.read_csv(os.path.join(rb.DAT, "R1_bubble_metrics.csv"))
    fig, ax = plt.subplots(4, 3, figsize=hs.fs(16, 12.5), sharex=True)
    bins = np.linspace(0, 1, 41); xm = 0.5 * (bins[1:] + bins[:-1])
    for j, r0 in enumerate(RADII):
        W = np.hypot(V, OM * r0)
        n1 = tie(R1, plane("C1-1", r0), r0); n6 = tie(R6, plane("C1-6", r0), r0)
        rows = []
        for lo, hi in zip(bins[:-1], bins[1:]):
            s1 = n1[n1.suction & (n1.xc >= lo) & (n1.xc < hi)]
            s6 = n6[n6.suction & (n6.xc >= lo) & (n6.xc < hi)]
            w = s1[s1["cell-wall-distance"] < 1e-4]; inn = s1[s1["cell-wall-distance"] < 3e-4]
            o1 = s1[(s1["cell-wall-distance"] > 1e-3)]; o6 = s6[(s6["cell-wall-distance"] > 1e-3)]
            rows.append(dict(x_over_c=0.5 * (lo + hi), gamma_wall=w.intermittency.mean() if len(w) else np.nan,
                             gamma_inner=inn.intermittency.max() if len(inn) else np.nan, n_cells=len(s1),
                             Tu_local_W_C1_1=np.sqrt(2 * o1["turb-kinetic-energy"] / 3).mean() / W if len(o1) else np.nan,
                             Tu_local_W_C1_6=np.sqrt(2 * o6["turb-kinetic-energy"] / 3).mean() / W if len(o6) else np.nan,
                             mut_ratio_inner_C1_1=inn["viscosity-ratio"].max() if len(inn) else np.nan,
                             mut_ratio_inner_C1_6=s6[s6["cell-wall-distance"] < 3e-4]["viscosity-ratio"].max()
                             if len(s6) else np.nan, source="CFD"))
        G = pd.DataFrame(rows); G.to_csv(os.path.join(rb.DAT, "R1_gamma_C1-1_r%03d.csv" % round(r0 * 1000)), index=False)
        g = G.dropna(subset=["gamma_wall"])
        # first x/c where the wall gamma passes 0.5 (transition onset in the model)
        on = g[g.gamma_wall > 0.5].x_over_c.min()
        print("r=%.3f: gamma_wall LE-0.3c median %.3f; first x/c with gamma_wall>0.5: %s; Tu_local/W C1-1 %.4f C1-6 %.4f"
              % (r0, g[g.x_over_c < 0.3].gamma_wall.median(), on, G.Tu_local_W_C1_1.median(), G.Tu_local_W_C1_6.median()))
        print(G[["x_over_c", "gamma_wall", "gamma_inner", "mut_ratio_inner_C1_1", "mut_ratio_inner_C1_6", "n_cells"]].round(3).to_string())
        for name, col in (("C1-1", "#0072B2"), ("C1-6", "#D55E00")):
            t = pd.read_csv(os.path.join(rb.DAT, "R1_section_%s_r%03d.csv" % (name, round(r0 * 1000)))).dropna(subset=["Cp_suction"])
            ax[0, j].plot(t.x_over_c, t.Cp_suction, "-", color=col, label=rb.LABEL[name] + ", suction")
            ax[1, j].plot(t.x_over_c, t.Cf_c_suction * 1e3, ".-", color=col, ms=3, label=rb.LABEL[name])
            mm = M[(M.run == name) & (M.r_m == r0)].iloc[0]
            for a in ax[:, j]:
                for xx, ls in ((mm.x_sep, "--"), (mm.x_reatt, "-.")):
                    if np.isfinite(xx):
                        a.axvline(xx, color=col, lw=0.7, ls=ls)
        ax[2, j].plot(g.x_over_c, g.gamma_wall, "o-", color="#009E73", ms=3, label="γ, first cells (d < 0.1 mm), C1-1")
        gi = G.dropna(subset=["gamma_inner"]); ax[2, j].plot(gi.x_over_c, gi.gamma_inner, "s--", color="#56B4E9", ms=3, label="γ max for d < 0.3 mm, C1-1")
        m1 = G.dropna(subset=["mut_ratio_inner_C1_1"]); ax[3, j].semilogy(m1.x_over_c, m1.mut_ratio_inner_C1_1.clip(lower=1e-4), "o-", color="#0072B2", ms=3, label="C1-1 Transition SST")
        m6 = G.dropna(subset=["mut_ratio_inner_C1_6"]); ax[3, j].semilogy(m6.x_over_c, m6.mut_ratio_inner_C1_6.clip(lower=1e-4), "o-", color="#D55E00", ms=3, label="C1-6 SST")
        ax[3, j].set_ylim(1e-4, 30); ax[3, j].set_xlabel("x/c")
        ax[0, j].invert_yaxis(); ax[0, j].set_title("r = %.3f m" % r0)
        ax[1, j].axhline(0, color="k", lw=0.6); ax[2, j].set_ylim(-0.02, 1.05)
        for a in ax[:, j]:
            a.axvline(rb.G["xc_hinge"], color="#E69F00", lw=0.8, ls=":"); a.grid(alpha=0.3)
    ax[0, 0].set_ylabel("suction-side Cp"); ax[1, 0].set_ylabel("chordwise Cf × 10³"); ax[2, 0].set_ylabel("intermittency γ (C1-1)"); ax[3, 0].set_ylabel("max μt/μ, d < 0.3 mm")
    for a in ax[:, 0]:
        a.legend(fontsize="x-small", loc="best")
    fig.suptitle("R1: suction side, C1-1 (Transition SST) vs C1-6 (SST): Cp, chordwise skin friction and the C1-1 intermittency "
                 "near the wall · dashed = separation, dash-dot = reattachment (Cf sign) · dotted = hinge")
    fig.text(0.99, 0.006, NOTE, ha="right", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.02, 1, 0.96)); fig.savefig(os.path.join(rb.FIG, "R1_gamma_cp_cf.png"), dpi=300); plt.close(fig)

    # upstream Tu (R3.1)
    rows = []
    fig, ax = plt.subplots(1, 2, figsize=hs.fs(13, 4.8))
    for run, col in (("C1-1", "#0072B2"), ("C1-6", "#D55E00")):
        for r0, ls in zip(RADII, ("-", "--", ":")):
            d = plane(run, r0); W = np.hypot(V, OM * r0)
            u = d[(d["x-coordinate"].abs() < 0.05) & (d["z-coordinate"] < -0.005)].sort_values("z-coordinate")
            up = np.sqrt(2 * u["turb-kinetic-energy"] / 3)
            ax[0].plot(u["z-coordinate"], 100 * up / V, ls, color=col, lw=1, label="%s, r = %.3f m" % (run, r0))
            ax[1].plot(u["z-coordinate"], 100 * up / W, ls, color=col, lw=1, label="%s, r = %.3f m" % (run, r0))
            for z0 in (-2.5, -1.0, -0.5, -0.2, -0.1, -0.05, -0.02):
                k = (u["z-coordinate"] - z0).abs().idxmin()
                rows.append(dict(run=run, r_m=r0, z_target=z0, z_m=u.loc[k, "z-coordinate"], k=u.loc[k, "turb-kinetic-energy"],
                                 omega=u.loc[k, "specific-diss-rate"], mut_ratio=u.loc[k, "viscosity-ratio"],
                                 Tu_V_pct=100 * np.sqrt(2 * u.loc[k, "turb-kinetic-energy"] / 3) / V,
                                 Tu_W_pct=100 * np.sqrt(2 * u.loc[k, "turb-kinetic-energy"] / 3) / W, W=W, source="CFD"))
    T = pd.DataFrame(rows); T.to_csv(os.path.join(rb.DAT, "R1_upstream_Tu.csv"), index=False)
    print(T.round(5).to_string())
    for a, lab in zip(ax, ("Tu = √(2k/3) / V,  %", "Tu = √(2k/3) / W (blade-relative),  %")):
        a.set_xlabel("z, m (inlet at −2.52 m; blade at z ≈ 0)"); a.set_ylabel(lab); a.grid(alpha=0.3); a.set_yscale("log")
    ax[0].axhline(0.5, color="k", lw=0.6, ls=":"); ax[0].text(-2.4, 0.52, "inlet setting 0.5 %", fontsize="small")
    ax[0].legend(fontsize="x-small", ncol=2)
    fig.suptitle("R3.1: freestream turbulence decay upstream of the rotor, |x| < 0.05 m on the planes y = 0.35 / 0.516 / 0.60 m")
    fig.text(0.99, 0.006, NOTE, ha="right", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 0.95)); fig.savefig(os.path.join(rb.FIG, "R1_upstream_Tu.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
