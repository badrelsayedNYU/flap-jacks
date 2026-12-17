r"""Case 2 'screenshots' drawn in matplotlib from exported Fluent data:
  C2_pressure_section.png   mid-flap section Cp: C1-1 steady (δ 0, = C2-1 before the ramp), C2-1 at the end of the run
                            (δ +10°, 1.5 rev after the step), C1-2 steady (δ +10°)
  C2_flap_cp_instants.png   flap-surface Cp vs x/c near mid-flap at the snapshot steps: before the ramp, end of ramp, end
  C2_mesh_morph.png         mid-flap section cell centres: undeformed (C1-1) vs morphed (C2-1 end, δ +10°)
Inputs: data\case1\views\C1-1_sec516.csv, C1-2_sec516.csv; data\case2\views\C2-1_end_sec516.csv (case2_export_views.py);
        data\case2\runs\<run>\flapfaces_step*.csv
Usage: python scripts\case2_shots.py --run C2-1-2o
"""
import argparse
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
from case1_shots_mpl import frame, E_X, E_N, ST, G  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
V1, V2 = ROOT + r"\data\case1\views", ROOT + r"\data\case2\views"
OUT = ROOT + r"\results\course\Case2_moving_flap\screenshots"
RHO, U, RPM, DT = 1.225, 5.0, 530.5, 6.2834e-4
NOTE = ("CFD · coarse mesh, Ansys Student licence (278,044 cells; dynamic-mesh morph, no overset component)\ndt = 2° = 0.628 ms "
        "at 530.5 rpm · 305 steps = 1.69 rev · uniform axial inflow, no tilt or shear · sealed hinge and flap-end gaps")
OM = RPM * 2 * np.pi / 60


def rd(p):
    d = pd.read_csv(p, skipinitialspace=True); d.columns = [c.strip() for c in d.columns]; return d


def col(d, key):
    c = [k for k in d.columns if key in k]; return d[c[0]].values if c else None


def save(fig, name):
    fig.text(0.99, 0.005, NOTE, ha="right", va="bottom", fontsize="x-small", style="italic")
    fig.savefig(os.path.join(OUT, name), dpi=300); plt.close(fig); print("wrote", name)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--run", default="C2-1-2o"); a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    import shutil   # the smoke-test slices are drawn into figures\ by case2_smoke_check.py; the deliverables list them as a screenshot
    sm = os.path.join(os.path.dirname(OUT), "figures", "C2_smoke_slices.png")
    if os.path.exists(sm):
        shutil.copy(sm, os.path.join(OUT, "C2_smoke_slices.png"))
    q =0.5 * RHO * (U ** 2 + (OM * 0.516) ** 2)
    c2 = os.path.join(V2, "C2-1_end_sec516.csv")
    sets = [("C1-1 steady, δ 0 (= C2-1 before the ramp)", os.path.join(V1, "C1-1_sec516.csv")),
            ("C2-1 transient, δ +10°, end of run (t = 172 ms = 1.53 rev after the ramp)", c2),
            ("C1-2 steady, δ +10°", os.path.join(V1, "C1-2_sec516.csv"))]
    if os.path.exists(c2):
        fig, axs = plt.subplots(3, 1, figsize=(10, 9), sharex=True)
        for ax, (lab, p) in zip(axs, sets):
            d = rd(p); x, z = col(d, "x-coord"), col(d, "z-coord"); cp = col(d, "pressure") / q
            m = (np.abs(x) < 0.12) & (np.abs(z) < 0.05)
            sc = ax.scatter(x[m] * 1e3, z[m] * 1e3, c=cp[m], s=2, marker="s", cmap="RdBu_r", vmin=-2, vmax=1, linewidths=0)
            ax.set_aspect("equal"); ax.set_ylabel("z (downwind), mm"); ax.set_title(lab, loc="left")
            ax.set_xlim(-20, 35); ax.set_ylim(8, 34)
        axs[-1].set_xlabel("x, mm (LE toward −x; blade moves toward −x)")
        cb = fig.colorbar(sc, ax=axs, shrink=0.8); cb.set_label("Cp = p / (½ρ(V² + (Ωr)²)), r = 0.516 m")
        fig.suptitle("Mid-flap section y = 0.516 m: transient flap at +10° vs the steady Case 1 solutions (CFD, D7)")
        save(fig, "C2_pressure_section.png")

        # mesh morph
        fig, axs = plt.subplots(1, 2, figsize=(13, 5.2), sharey=True)
        for ax, (lab, p) in zip(axs, (sets[0], sets[1])):
            d = rd(p); x, z = col(d, "x-coord") * 1e3, col(d, "z-coord") * 1e3
            m = (x > 0) & (x < 40) & (z > 10) & (z < 32)
            ax.scatter(x[m], z[m], s=1.5, c="#0072B2", linewidths=0)
            ax.set_xlim(2, 36); ax.set_ylim(12, 30); ax.set_aspect("equal"); ax.set_xlabel("x, mm")
            ax.set_title(("undeformed mesh (C1-1, δ 0)" if p == sets[0][1] else "morphed mesh (C2-1 end, δ +10°)"), fontsize="medium")
        axs[0].set_ylabel("z (downwind), mm")
        fig.suptitle("Mesh at the mid-flap section y = 0.516 m: cell centres around the flap; 278,044 cells in total (no overset "
                     "component: the UDF morph moves the existing M2 cells)")
        fig.tight_layout(rect=(0, 0.03, 1, 0.93)); save(fig, "C2_mesh_morph.png")
    else:
        print("no", c2, "- run case2_export_views.py first; section figures skipped")

    # flap-surface Cp at the snapshot instants
    rd_ = os.path.join(ROOT, "data", "case2", "runs", a.run)
    snaps = [(0, "step 0: start (δ 0)"), (30, "step 30: end of the hold, before the ramp (δ 0)"),
             (35, "step 35: end of the 5-step ramp (δ +10°)"), (305, "step 305: end of run (δ +10°, 1.53 rev later)")]
    fig, ax = plt.subplots(figsize=(11, 5.2))
    cols = ["#9ecae1", "#3182bd", "#e6550d", "#a63603"]
    for (k, lab), cc in zip(snaps, cols):
        p = os.path.join(rd_, "flapfaces_step%04d.csv" % k)
        if not os.path.exists(p):
            continue
        d = rd(p); X = np.c_[col(d, "x-coord"), col(d, "y-coord"), col(d, "z-coord")]
        s, xc, _ = frame(X)
        r = np.hypot(X[:, 0], X[:, 1]); cp = col(d, "pressure") / (0.5 * RHO * (U ** 2 + (OM * r) ** 2))
        m = (np.abs(s - 0.516) < 0.006) & (xc > 0.7)
        ax.scatter(xc[m], cp[m], s=6, color=cc, label=lab)
    ax.invert_yaxis(); ax.axvline(G["xc_hinge"], color="#E69F00", ls=":", lw=1); ax.text(G["xc_hinge"], 0.03, " hinge axis", fontsize="small", color="darkorange", transform=ax.get_xaxis_transform())
    ax.set_xlabel("x/c (blade frame at δ 0)"); ax.set_ylabel("Cp (both sides; negative up)"); ax.grid(alpha=0.3); ax.legend(fontsize="small")
    ax.set_title("C2-1: flap-surface pressure near mid-flap (r = 0.516 ± 0.006 m) at the snapshot steps (CFD)")
    fig.tight_layout(rect=(0, 0.03, 1, 1)); save(fig, "C2_flap_cp_instants.png")


if __name__ == "__main__":
    main()
