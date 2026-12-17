r"""Case 1 mesh study (checkpoint 4): Cp / Ct vs cell count (CFD M1-M3 vs BEM) and spanwise loads vs BEM.

Inputs : data\case1\runs\C1-1-M?\run.json (histories), results\course\Case1_steady_rotor\data\C1_integrated.csv,
         C1_spanwise_C1-1-M?.csv, case1\bem_rerun\bem_V5_p0_hub130_span_TSR7.csv (BEM, hub 0.130 m)
Output : results\course\Case1_steady_rotor\figures\C1_mesh_study.png, C1_spanwise_vs_BEM.png,
         results\course\Case1_steady_rotor\data\C1_mesh_study.csv
Usage  : python scripts\case1_mesh_study_fig.py [--runs C1-1-M1 C1-1-M2 C1-1-M3] [--avg-last 500]
Every value is labelled CFD or BEM. Cp/Ct from CFD use the mean over the last --avg-last iterations (the
torque history oscillates by a few %), with the min/max over that window as the error bar.
"""
import argparse
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402
sys.path.insert(0, next(str(p / "plot_style") for p in Path(__file__).resolve().parents
                        if (p / "plot_style").is_dir()))
import house_style as hs  # noqa: E402
hs.use("web")
plt.rcParams["figure.constrained_layout.use"] = False  # layout done below with tight_layout
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
RUNS = ROOT + r"\data\case1\runs"
OUTD = ROOT + r"\results\course\Case1_steady_rotor"
BEM_SPAN = ROOT + r"\case1\bem_rerun\bem_V5_p0_hub130_span_TSR7.csv"
BEM_CP, BEM_CT = 0.39049, 0.82643
RHO, V, RPM = 1.225, 5.0, 530.5
NOTE = "coarse mesh, Ansys Student licence"


def bem_span():
    b = pd.read_csv(BEM_SPAN)
    om = RPM * 2 * np.pi / 60
    r = b.r_m.values; c = b.chord_mm.values / 1000
    ua, ut = V * (1 - b.a.values), om * r * (1 + b.a_prime.values)
    w2 = ua ** 2 + ut ** 2; phi = np.arctan2(ua, ut)
    ft = 0.5 * RHO * w2 * c * (b.Cl * np.sin(phi) - b.Cd * np.cos(phi))
    fn = 0.5 * RHO * w2 * c * (b.Cl * np.cos(phi) + b.Cd * np.sin(phi))
    return r, ft.values, fn.values


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", nargs="+", default=["C1-1-M1", "C1-1-M2", "C1-1-M3"])
    ap.add_argument("--avg-last", type=int, default=500)
    a = ap.parse_args()
    os.makedirs(OUTD + r"\figures", exist_ok=True); os.makedirs(OUTD + r"\data", exist_ok=True)
    rows = []
    for run in a.runs:
        f = os.path.join(RUNS, run, "run.json")
        if not os.path.exists(f):
            print("missing", run); continue
        d = json.load(open(f))
        h = pd.DataFrame(d["hist"])
        last = h[h.iter > h.iter.max() - a.avg_last]
        meta = json.load(open(d["mesh"].split(".msh")[0] + "_meta.json")) if os.path.exists(d["mesh"].split(".msh")[0] + "_meta.json") else {}
        # cell counts as Fluent reads them (the mesher's own estimate was ~9 % low); see case1_deliverables.SOLVER_CELLS
        sc = {"C1-1-M1": 158469, "C1-1-M2": 278044, "C1-1-M3": 453646}
        rows.append(dict(run=run, cells=sc.get(run) or d.get("cells") or meta.get("cells"), iters=int(h.iter.max()),
                         Cp_CFD=last.Cp.mean(), Cp_min=last.Cp.min(), Cp_max=last.Cp.max(),
                         Ct_CFD=last.Ct.mean(), Ct_min=last.Ct.min(), Ct_max=last.Ct.max(),
                         torque_Nm_CFD=last.torque_Nm.mean(), thrust_N_CFD=last.thrust_N.mean(),
                         Cp_BEM=BEM_CP, Ct_BEM=BEM_CT))
    t = pd.DataFrame(rows)
    t["dCp_pct"] = 100 * (t.Cp_CFD / BEM_CP - 1); t["dCt_pct"] = 100 * (t.Ct_CFD / BEM_CT - 1)
    t.to_csv(OUTD + r"\data\C1_mesh_study.csv", index=False)
    print(t.round(4).to_string())

    fig, ax = plt.subplots(1, 2, figsize=hs.fs(11, 4.6))
    for k, (q, bem) in enumerate((("Cp", BEM_CP), ("Ct", BEM_CT))):
        x = t.cells.values / 1e3
        y = t["%s_CFD" % q].values
        err = [y - t["%s_min" % q].values, t["%s_max" % q].values - y]
        ax[k].errorbar(x, y, yerr=err, fmt="o-", color="#0072B2", capsize=4, label="%s (CFD, mean of last %d it)" % (q, a.avg_last))
        for xi, yi, rn in zip(x, y, t.run):
            ax[k].annotate(rn.split("-")[-1], (xi, yi), textcoords="offset points", xytext=(6, 6), fontsize="small")
        ax[k].axhline(bem, color="#D55E00", ls="--", label="%s (BEM) = %.3f" % (q, bem))
        ax[k].axhspan(0.75 * bem, 1.25 * bem, color="#D55E00", alpha=0.08, label="BEM ± 25 %")
        ax[k].set_xlabel("cells (thousands)"); ax[k].set_ylabel(q)
        ax[k].set_title("%s vs mesh, TSR 7, V 5 m/s, 530.5 rpm, flap 0°" % q)
        ax[k].grid(alpha=0.3); ax[k].legend(fontsize="small", loc="best")
    fig.text(0.99, 0.01, NOTE, ha="right", fontsize="small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(OUTD + r"\figures\C1_mesh_study.png", dpi=300)

    r, ft, fn = bem_span()
    fig, ax = plt.subplots(1, 2, figsize=hs.fs(11, 4.6))
    ax[0].plot(r, ft, "k--", label="BEM"); ax[1].plot(r, fn, "k--", label="BEM")
    for run, col in zip(t.run, ("#9ecae1", "#3182bd", "#08519c")):
        f = OUTD + r"\data\C1_spanwise_%s.csv" % run
        if os.path.exists(f):
            s = pd.read_csv(f)
            ax[0].plot(s.r_m, s.Ft_N_per_m, "o-", ms=3, color=col, label="CFD %s" % run.split("-")[-1])
            ax[1].plot(s.r_m, s.Fn_N_per_m, "o-", ms=3, color=col, label="CFD %s" % run.split("-")[-1])
    for k, lab in enumerate(("tangential force (N/m, + = driving)", "normal force (N/m, thrust direction)")):
        ax[k].axvspan(0.460, 0.572, color="#E69F00", alpha=0.12, label="flap span" if k == 0 else None)
        ax[k].set_xlabel("r (m)"); ax[k].set_ylabel(lab); ax[k].grid(alpha=0.3); ax[k].legend(fontsize="small")
    ax[0].set_title("Spanwise tangential load per blade, TSR 7"); ax[1].set_title("Spanwise normal load per blade, TSR 7")
    fig.text(0.99, 0.01, NOTE, ha="right", fontsize="small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(OUTD + r"\figures\C1_spanwise_vs_BEM.png", dpi=300)


if __name__ == "__main__":
    main()
