r"""Case 1 at rig speed: gain table, power change, Cp/Ct and section Cp at r 0.516 m, rig runs beside D7 (CFD) and BEM.
Runs C1R-1/2/3 (352.3 rpm, flap 0/+10/-10, rig Tu), C1R-0 (352.3 rpm, quiet inflow), C1R-4/5/6 (320 rpm, rig Tu);
D7 reference C1-1 (C1-1-M2), C1-2, C1-3. Runs that are not finished are skipped.
Output: results\course\Case1_rig\data\*.csv, figures\*.png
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
import case1_deliverables as cd  # noqa: E402
import post_case1 as pc  # noqa: E402

OUT = cd.ROOT + r"\results\course\Case1_rig"
FIG, DAT = OUT + r"\figures", OUT + r"\data"
RUNS = {
    "C1-3": dict(folder="C1-3", flap=-10, set="D7 (5.0 m/s, 530.5 rpm, Tu 0.5 %)"),
    "C1-1": dict(folder="C1-1-M2", flap=0, set="D7 (5.0 m/s, 530.5 rpm, Tu 0.5 %)"),
    "C1-2": dict(folder="C1-2", flap=10, set="D7 (5.0 m/s, 530.5 rpm, Tu 0.5 %)"),
    "C1R-3": dict(folder="C1R-3", flap=-10, set="RIG 352.3 rpm, rig Tu"),
    "C1R-1": dict(folder="C1R-1", flap=0, set="RIG 352.3 rpm, rig Tu"),
    "C1R-2": dict(folder="C1R-2", flap=10, set="RIG 352.3 rpm, rig Tu"),
    "C1R-0": dict(folder="C1R-0", flap=0, set="RIG 352.3 rpm, quiet inflow"),
    "C1R-6": dict(folder="C1R-6", flap=-10, set="RIG 320 rpm, rig Tu"),
    "C1R-4": dict(folder="C1R-4", flap=0, set="RIG 320 rpm, rig Tu"),
    "C1R-5": dict(folder="C1R-5", flap=10, set="RIG 320 rpm, rig Tu"),
}
BEM = {"D7 (5.0 m/s, 530.5 rpm, Tu 0.5 %)": dict(Cp=0.391, Ct=0.816, gain=0.0213, src="BEM bem_flap_gain.csv (Ncrit 5)"),
       "RIG 352.3 rpm, rig Tu": "Ncrit 1 rig set|352.3", "RIG 352.3 rpm, quiet inflow": "Ncrit 5 set|352.3",
       "RIG 320 rpm, rig Tu": "Ncrit 1 rig set|320.0"}


def main():
    os.makedirs(FIG, exist_ok=True); os.makedirs(DAT, exist_ok=True)
    cd.FIG = FIG
    bl = pd.read_csv(cd.ROOT + r"\bem\results\bem_rig_lineup.csv")
    bg = pd.read_csv(cd.ROOT + r"\bem\results\bem_flap_gain.csv")
    rows, res = [], {}
    for name, r in RUNS.items():
        f = os.path.join(pc.DATA, r["folder"])
        if not (os.path.exists(os.path.join(f, "blade_faces.csv")) and os.path.exists(os.path.join(f, "run.json"))):
            print("skip", name); continue
        info, h, last = cd.hist(r["folder"])
        if not len(h):
            print("skip (no history)", name); continue
        fa = cd.face_analysis(r["folder"], info, 0.0); res[name] = fa
        V, om = info["V"], info["rpm"] * 2 * np.pi / 60
        band = 100 * (last.torque_Nm.max() - last.torque_Nm.min()) / abs(last.torque_Nm.mean())
        tu = info.get("tu_by_z", {})
        rows.append(dict(run=name, set=r["set"], flap_deg=r["flap"], V=V, rpm=info["rpm"], TSR=om * cd.pc.R_TIP / V,
                         iters=int(h.iter.max()), torque_Nm=fa["Q"], thrust_N=fa["T"], power_W=fa["Pw"],
                         Cp=fa["Pw"] / (0.5 * cd.RHO * V ** 3 * pc.A_REF), Ct=fa["T"] / (0.5 * cd.RHO * V ** 2 * pc.A_REF),
                         M_oop_Nm=fa["roots"]["M_oop_Nm"], hinge_moment_Nm=fa["tors"]["hinge_moment_Nm"],
                         torque_band_last500_pct=band, yplus_mean=fa["yplus_mean"], yplus_max=fa["yplus_max"],
                         Tu_inlet=info.get("tu_inlet"), Tu_z_m0p3=tu.get("-0.3"), source="CFD"))
    R = pd.DataFrame(rows); R.to_csv(os.path.join(DAT, "C1R_runs.csv"), index=False)
    print(R.drop(columns="source").round(4).to_string())
    g = []
    for st, q in R.groupby("set", sort=False):
        q = q.set_index("flap_deg")
        if 0 not in q.index:
            continue
        d = dict(set=st, Cp=q.Cp[0], Ct=q.Ct[0], M0_Nm=q.M_oop_Nm[0], source="CFD")
        if 10 in q.index:
            d.update(gain_plus=(q.M_oop_Nm[10] - q.M_oop_Nm[0]) / 10, dP_plus10_pct=100 * (q.power_W[10] / q.power_W[0] - 1),
                     hinge_plus10_Nmm=1000 * q.hinge_moment_Nm[10])
        if -10 in q.index:
            d.update(gain_minus=(q.M_oop_Nm[0] - q.M_oop_Nm[-10]) / 10, dP_minus10_pct=100 * (q.power_W[-10] / q.power_W[0] - 1))
        if 10 in q.index and -10 in q.index:
            d["gain_mean"] = (q.M_oop_Nm[10] - q.M_oop_Nm[-10]) / 20
        g.append(d)
        b = BEM.get(st)
        if isinstance(b, str):
            p, rpm = b.split("|"); x = bl[(bl.polars == p) & (np.isclose(bl.rpm, float(rpm)))].iloc[0]
            g.append(dict(set=st, Cp=x.Cp, Ct=x.Ct, M0_Nm=x.M0_Nm, gain_plus=x.gain_plus, gain_minus=x.gain_minus,
                          gain_mean=x.gain_mean, dP_plus10_pct=x.dP_plus10_pct, dP_minus10_pct=x.dP_minus10_pct,
                          source="BEM (%s, 3.32 m/s)" % p))
        elif b:
            x = bg[bg.case.str.startswith("E D7")].iloc[0]
            g.append(dict(set=st, Cp=b["Cp"], Ct=b["Ct"], M0_Nm=x.M0_Nm, gain_plus=x.gain_plus_side, gain_minus=x.gain_minus_side,
                          gain_mean=x.gain_fit_Nm_per_deg, dP_plus10_pct=x.dPower_pct_plus10, dP_minus10_pct=x.dPower_pct_minus10,
                          source=b["src"]))
    G = pd.DataFrame(g); G.to_csv(os.path.join(DAT, "C1R_gain_table.csv"), index=False)
    print(G.round(4).to_string())
    # section Cp at r 0.516 m: rig vs D7, one panel per flap angle
    fig, ax = plt.subplots(1, 3, figsize=hs.fs(15, 4.8), sharey=True)
    sty = {"D7": ("k", "-"), "RIG 352": ("#0072B2", "-"), "quiet": ("#56B4E9", "--"), "RIG 320": ("#E69F00", "-")}
    for a, fl in zip(ax, (-10, 0, 10)):
        for name, r in RUNS.items():
            if name not in res or r["flap"] != fl:
                continue
            key = "D7" if r["set"].startswith("D7") else ("quiet" if "quiet" in r["set"] else ("RIG 320" if "320" in r["set"] else "RIG 352"))
            col, ls = sty[key]; t = res[name]["secs"][0.516]
            a.plot(t.x_over_c, t.Cp_upper, ls, color=col, label="CFD %s, %s" % (name, r["set"]))
            a.plot(t.x_over_c, t.Cp_lower, ls, color=col, lw=0.9)
        a.axvline(0.794, color="0.6", lw=0.7, ls=":"); a.invert_yaxis(); a.grid(alpha=0.3)
        a.set_title("flap %+d°" % fl); a.set_xlabel("x/c"); a.legend(fontsize="x-small")
    ax[0].set_ylabel("Cp = p / (½ρ(V² + (Ωr)²))")
    fig.suptitle("Section Cp at r 0.516 m (mid-flap): rig speed vs D7, CFD Case 1")
    cd.save(fig, "C1R_cp_r516.png")
    for name, fa in res.items():
        fa["secs"][0.516].to_csv(os.path.join(DAT, "C1R_surface_cp_%s_r516.csv" % name), index=False)
    # spanwise Cn: rig vs D7 at flap 0
    fig, a = plt.subplots(figsize=hs.fs(7.5, 4.5))
    for name in ("C1-1", "C1R-1", "C1R-0", "C1R-4"):
        if name in res:
            sp = res[name]["span"]; a.plot(sp.r_m, sp.Cn, "o-", ms=3, label="CFD %s, %s" % (name, RUNS[name]["set"]))
    a.axvspan(0.46, 0.57, color="0.9", label="flap span"); a.set_xlabel("r, m"); a.set_ylabel("Cn (local ½ρW²c)")
    a.grid(alpha=0.3); a.legend(fontsize="x-small"); fig.suptitle("Spanwise normal-force coefficient, flap 0°")
    cd.save(fig, "C1R_spanwise_cn.png")


if __name__ == "__main__":
    main()
