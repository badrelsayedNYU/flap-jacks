r"""Case 1 optional runs (checkpoint 0 "unless time is left"): C1-6 (D7, fully turbulent k-omega SST), C1-7 (D5, TSR 5),
C1-8 (D9, TSR 9), all on M2_d0 (254k mesh as solved; Fluent reads it as 278,044 cells, same mesh as C1-1-M2).

Same conventions as case1_deliverables.py (imported): integrated values = mean of the last 500 iterations of the
Fluent monitors; root moments / spanwise / section Cp from the final-iteration blade-face export; M_oop about +x
(+ = blade bent downwind).

Outputs (results\course\Case1_steady_rotor\):
  data\C1_integrated.csv, C1_root_moments.csv, C1_hinge_torsion.csv  rows C1-6/7/8 replaced (post_case1.py had appended
                                                                      them with its own sign convention)
  data\C1_tsr_curve.csv            CFD (C1-7, C1-1, C1-8) vs BEM rerun (5 m/s, 1.225, hub 0.130 m) at TSR 5 / 7 / 9
  data\C1_transition_vs_sst.csv    C1-1 (Transition SST) vs C1-6 (SST): integrated, root moments, hinge
  data\C1_spanwise_C1-6|7|8.csv    spanwise loads (+ BEM for C1-7/8 at their TSR)
  figures\C1_cp_ct_vs_tsr.png, C1_transition_vs_sst.png, C1_spanwise_tsr.png, C1_convergence_C1-6|7|8.png
Usage : python scripts\case1_optional_post.py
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
import case1_deliverables as cd  # noqa: E402
import post_case1 as pc  # noqa: E402

OPT = {
    "C1-6": dict(folder="C1-6", flap=0.0, pitch=0.0, V=5.0, rpm=530.5, label="D7 fully turbulent SST", model="k-omega SST"),
    "C1-7": dict(folder="C1-7", flap=0.0, pitch=0.0, V=5.0, rpm=378.9, label="D5 (TSR 5)", model="Transition SST"),
    "C1-8": dict(folder="C1-8", flap=0.0, pitch=0.0, V=5.0, rpm=682.1, label="D9 (TSR 9)", model="Transition SST"),
}
BASE = dict(folder="C1-1-M2", flap=0.0, pitch=0.0, V=5.0, rpm=530.5, label="D7 baseline", model="Transition SST")
CELLS = 278044   # Fluent's count for M2_d0 (case1_deliverables.SOLVER_CELLS["C1-1-M2"])
BLUE, RED, GREEN, GREY, ORANGE = "#0072B2", "#D55E00", "#009E73", "#7f7f7f", "#E69F00"


def analyse(name, r):
    info, h, last = cd.hist(r["folder"])
    fa = cd.face_analysis(r["folder"], info, r["pitch"])
    om = r["rpm"] * 2 * np.pi / 60
    Qm, Tm = last.torque_Nm.mean(), last.thrust_N.mean()
    row = dict(run=name, folder=r["folder"], V_m_s=r["V"], rpm=r["rpm"], TSR=om * pc.R_TIP / r["V"], pitch_deg=r["pitch"],
               flap_deg=r["flap"], cells=CELLS, iters=int(h.iter.max()), torque_Nm=Qm, thrust_N=Tm, power_W=Qm * om,
               Cp=Qm * om / (0.5 * cd.RHO * r["V"] ** 3 * pc.A_REF), Ct=Tm / (0.5 * cd.RHO * r["V"] ** 2 * pc.A_REF),
               Cq=Qm / (0.5 * cd.RHO * r["V"] ** 2 * pc.A_REF * pc.R_TIP),
               torque_band_last500_pct=100 * (last.torque_Nm.max() - last.torque_Nm.min()) / Qm,
               torque_faces_final_Nm=fa["Q"], thrust_faces_final_N=fa["T"],
               yplus_max=fa["yplus_max"], yplus_mean=fa["yplus_mean"], source="CFD")
    return dict(row=row, fa=fa, hist=h, r=r)


def replace_rows(path, rows):
    old = pd.read_csv(path)
    old = old[~old.run.isin([r["run"] for r in rows])]
    new = pd.concat([old, pd.DataFrame(rows)], ignore_index=True)
    new = new[[c for c in new.columns if not new[c].isna().all()]]   # drop the stray post_case1 columns
    new.to_csv(path, index=False)
    return new


def main():
    res = {k: analyse(k, r) for k, r in OPT.items()}
    res["C1-1"] = analyse("C1-1", BASE)
    rows = [res[k]["row"] for k in OPT]
    I = replace_rows(os.path.join(cd.DAT, "C1_integrated.csv"), rows)
    replace_rows(os.path.join(cd.DAT, "C1_root_moments.csv"), [dict(run=k, blade=1, **res[k]["fa"]["roots"]) for k in OPT])
    replace_rows(os.path.join(cd.DAT, "C1_hinge_torsion.csv"), [dict(run=k, **res[k]["fa"]["tors"]) for k in OPT])
    print(I[["run", "TSR", "iters", "torque_Nm", "thrust_N", "Cp", "Ct", "torque_band_last500_pct", "yplus_mean"]].round(4).to_string())

    # ---- TSR curve vs BEM ----
    bem = pd.read_csv(os.path.join(cd.BEMD, "bem_V5_p0_hub130_sweep.csv"))
    bem_o = pd.read_csv(cd.ROOT + r"\inputs\bem_sweep.csv")
    tc = []
    for k in ("C1-7", "C1-1", "C1-8"):
        rw = res[k]["row"]; b = bem.iloc[(bem.TSR - rw["TSR"]).abs().argmin()]
        tc.append(dict(run=k, label=(OPT.get(k) or BASE)["label"], TSR=rw["TSR"], rpm=rw["rpm"], Cp_CFD=rw["Cp"], Ct_CFD=rw["Ct"],
                       torque_CFD_Nm=rw["torque_Nm"], thrust_CFD_N=rw["thrust_N"], TSR_BEM=b.TSR, Cp_BEM=b.Cp, Ct_BEM=b.Ct,
                       Cp_ratio_CFD_BEM=rw["Cp"] / b.Cp, Ct_ratio_CFD_BEM=rw["Ct"] / b.Ct,
                       source="CFD = mean of last 500 it (Transition SST, M2); BEM = rerun 5 m/s, 1.225 kg/m3, hub 0.130 m"))
    tc = pd.DataFrame(tc); tc.to_csv(os.path.join(cd.DAT, "C1_tsr_curve.csv"), index=False)
    print(tc.round(4).to_string())

    fig, ax = plt.subplots(1, 2, figsize=hs.fs(12, 4.6))
    for a, q, lim in ((ax[0], "Cp", (0, 0.62)), (ax[1], "Ct", (0, 1.4))):
        a.plot(bem.TSR, bem[q], "-", color=RED, label="BEM rerun (5 m/s, 1.225 kg/m³, hub 0.130 m)")
        a.plot(bem_o.TSR, bem_o[q], ":", color="k", lw=1, label="BEM original (5.7 m/s, 1.2 kg/m³)")
        a.plot(tc.TSR, tc[q + "_CFD"], "o-", color=BLUE, ms=7, label="CFD, Transition SST (C1-7, C1-1, C1-8)")
        a.plot([res["C1-6"]["row"]["TSR"]], [res["C1-6"]["row"][q]], "s", color=ORANGE, ms=8, mfc="none", mew=2,
               label="CFD, fully turbulent SST (C1-6)")
        offs = {"Cp": {"C1-7": (6, -28, "left"), "C1-1": (8, 6, "left"), "C1-8": (-8, -28, "right")},
                "Ct": {"C1-7": (-8, 8, "right"), "C1-1": (-8, 8, "right"), "C1-8": (-8, 8, "right")}}[q]
        for _, t in tc.iterrows():
            dx, dy, ha = offs[t.run]
            a.annotate("%s\n%.3f (BEM %.3f)" % (t.run, t[q + "_CFD"], t[q + "_BEM"]), (t.TSR, t[q + "_CFD"]),
                       xytext=(dx, dy), textcoords="offset points", fontsize="small", ha=ha,
                       bbox=dict(fc="white", ec="none", alpha=0.85, pad=1))
        if q == "Cp":
            a.axhline(0.30, color=GREEN, ls="-.", lw=1, label="target Cp ≥ 0.30")
        else:
            a.axhspan(0.692, 0.846, color=ORANGE, alpha=0.12, label="NREL Ct band 0.692–0.846")
        a.set_xlim(2.5, 11); a.set_ylim(*lim); a.set_xlabel("tip-speed ratio λ = ΩR/V"); a.set_ylabel(q)
        a.grid(alpha=0.3); a.legend(fontsize="x-small", loc="lower right" if q == "Ct" else "upper right")
        a.set_title("%s vs TSR at 5 m/s, flap 0°, pitch 0°: CFD vs BEM" % q)
    cd.save(fig, "C1_cp_ct_vs_tsr.png")

    # ---- transition vs fully turbulent ----
    b0, b6 = res["C1-1"], res["C1-6"]
    tv = []
    for q, lab in (("torque_Nm", "rotor torque, N·m"), ("thrust_N", "rotor thrust, N"), ("Cp", "Cp"), ("Ct", "Ct"),
                   ("yplus_mean", "mean y+")):
        tv.append(dict(quantity=q, transition_SST_C1_1=b0["row"][q], SST_C1_6=b6["row"][q],
                       diff_pct=100 * (b6["row"][q] / b0["row"][q] - 1), source="CFD, mean of last 500 it" if q != "yplus_mean" else "CFD, final iteration"))
    for q in ("M_oop_Nm", "M_ip_Nm", "M_pitch_Nm"):
        tv.append(dict(quantity=q + " (root, 1 blade)", transition_SST_C1_1=b0["fa"]["roots"][q], SST_C1_6=b6["fa"]["roots"][q],
                       diff_pct=100 * (b6["fa"]["roots"][q] / b0["fa"]["roots"][q] - 1), source="CFD, final-iteration face export"))
    tv.append(dict(quantity="hinge_moment_Nm", transition_SST_C1_1=b0["fa"]["tors"]["hinge_moment_Nm"], SST_C1_6=b6["fa"]["tors"]["hinge_moment_Nm"],
                   diff_pct=100 * (b6["fa"]["tors"]["hinge_moment_Nm"] / b0["fa"]["tors"]["hinge_moment_Nm"] - 1), source="CFD, final-iteration face export"))
    tv = pd.DataFrame(tv); tv.to_csv(os.path.join(cd.DAT, "C1_transition_vs_sst.csv"), index=False)
    print(tv.round(4).to_string())

    fig, ax = plt.subplots(1, 3, figsize=hs.fs(14, 4.4))
    s0, s6 = b0["fa"]["span"], b6["fa"]["span"]
    ax[0].plot(s0.r_m, s0.Fn_N_per_m, "o-", ms=3, color=BLUE, label="C1-1 Transition SST")
    ax[0].plot(s6.r_m, s6.Fn_N_per_m, "s--", ms=3, color=ORANGE, label="C1-6 fully turbulent SST")
    ax[0].set_ylabel("normal (thrust) load, N/m, 1 blade"); ax[0].set_title("Spanwise normal load (CFD)")
    ax[1].plot(s0.r_m, s0.Ft_N_per_m, "o-", ms=3, color=BLUE, label="C1-1 Transition SST")
    ax[1].plot(s6.r_m, s6.Ft_N_per_m, "s--", ms=3, color=ORANGE, label="C1-6 fully turbulent SST")
    ax[1].set_ylabel("tangential (torque) load, N/m, 1 blade"); ax[1].set_title("Spanwise tangential load (CFD)")
    for a in ax[:2]:
        a.set_xlabel("r, m"); a.grid(alpha=0.3); a.legend(fontsize="small")
    for r0, col in ((0.35, GREEN), (0.516, RED)):
        c0, c6 = b0["fa"]["secs"][r0], b6["fa"]["secs"][r0]
        ax[2].plot(c0.x_over_c, -c0.Cp_upper, "-", color=col, lw=1.3, label="r = %.3f m, Transition SST" % r0)
        ax[2].plot(c0.x_over_c, -c0.Cp_lower, "-", color=col, lw=1.3)
        ax[2].plot(c6.x_over_c, -c6.Cp_upper, "--", color=col, lw=1.1, label="r = %.3f m, fully turbulent SST" % r0)
        ax[2].plot(c6.x_over_c, -c6.Cp_lower, "--", color=col, lw=1.1)
    ax[2].set_xlabel("x/c"); ax[2].set_ylabel("−Cp (p / ½ρW², W without induction)"); ax[2].grid(alpha=0.3); ax[2].legend(fontsize="x-small")
    ax[2].set_title("Section pressure (CFD)")
    t = tv.set_index("quantity")
    fig.suptitle("D7 (TSR 7): Transition SST (C1-1) vs fully turbulent k-ω SST (C1-6), same M2 mesh. "
                 "ΔCp %+.1f %%, ΔCt %+.1f %%, ΔM_oop %+.1f %%" % (t.loc["Cp", "diff_pct"], t.loc["Ct", "diff_pct"],
                                                              t.loc["M_oop_Nm (root, 1 blade)", "diff_pct"]), fontsize="medium")
    cd.save(fig, "C1_transition_vs_sst.png")

    # ---- spanwise at TSR 5 / 7 / 9 with BEM ----
    fig, ax = plt.subplots(1, 2, figsize=hs.fs(12, 4.4))
    for k, col in (("C1-7", GREEN), ("C1-1", BLUE), ("C1-8", RED)):
        R = res[k]; r = R["r"]; sp = R["fa"]["span"].copy()
        tsr = R["row"]["TSR"]
        bs = bem.iloc[(bem.TSR - tsr).abs().argmin()]
        # spanwise BEM is only stored at TSR 7; label the TSR 5 / 9 comparison by integrated values only
        ax[0].plot(sp.r_m, sp.Fn_N_per_m, "o-", ms=3, color=col, label="CFD %s, TSR %.0f" % (k, tsr))
        ax[1].plot(sp.r_m, sp.Ft_N_per_m, "o-", ms=3, color=col, label="CFD %s, TSR %.0f" % (k, tsr))
        if k != "C1-1":
            sp.to_csv(os.path.join(cd.DAT, "C1_spanwise_%s.csv" % k), index=False)
    b7 = cd.bem_span("bem_V5_p0_hub130_span_TSR7.csv", 5.0, 530.5)
    ax[0].plot(b7.r_m, b7.Fn_BEM, "k--", lw=1, label="BEM rerun, TSR 7"); ax[1].plot(b7.r_m, b7.Ft_BEM, "k--", lw=1, label="BEM rerun, TSR 7")
    ax[0].set_ylabel("normal load, N/m, 1 blade"); ax[1].set_ylabel("tangential load, N/m, 1 blade")
    for a in ax:
        a.set_xlabel("r, m"); a.grid(alpha=0.3); a.legend(fontsize="small")
    fig.suptitle("Spanwise loads at TSR 5 / 7 / 9 (5 m/s, flap 0°): CFD (BEM spanwise stored at TSR 7 only)")
    cd.save(fig, "C1_spanwise_tsr.png")
    sp6 = res["C1-6"]["fa"]["span"]; sp6.to_csv(os.path.join(cd.DAT, "C1_spanwise_C1-6.csv"), index=False)

    # ---- convergence ----
    for k in OPT:
        R = res[k]; h = R["hist"]
        fig, ax = plt.subplots(1, 2, figsize=hs.fs(11, 4))
        for a, col, lab in ((ax[0], "torque_Nm", "rotor torque (N·m), CFD"), (ax[1], "thrust_N", "rotor thrust (N), CFD")):
            a.plot(h.iter, h[col], color=BLUE)
            mu = h[h.iter > h.iter.max() - 500][col].mean()
            a.axhspan(0.995 * mu, 1.005 * mu, color="#009E73", alpha=0.15, label="±0.5 % of the last-500-it mean")
            a.set_xlabel("iteration"); a.set_ylabel(lab); a.grid(alpha=0.3); a.legend(fontsize="small")
            lo = np.nanpercentile(h[col][h.iter > 300], 1); hi = np.nanpercentile(h[col][h.iter > 300], 99)
            a.set_ylim(lo - 0.1 * abs(hi - lo), hi + 0.1 * abs(hi - lo))
        fig.suptitle("%s (%s, %s): monitor convergence; last-500-it torque band %.1f %%"
                     % (k, R["r"]["label"], R["r"]["model"], R["row"]["torque_band_last500_pct"]))
        cd.save(fig, "C1_convergence_%s.png" % k)


if __name__ == "__main__":
    main()
