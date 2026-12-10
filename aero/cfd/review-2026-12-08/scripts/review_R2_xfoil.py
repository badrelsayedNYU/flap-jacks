r"""Review R2.1 + R3.3 (7 Dec 2026 review): XFOIL 6.99 SD7062 drag and bubble at the CFD section alpha.

R2.1: r = 0.35 / 0.516 / 0.60 m, Re from the BEM inflow at D7 (C1_section_backout_C1-1-M2.csv),
      alpha = phi_BEM - twist (CFD section alpha with BEM inflow, as in the back-out), three cases:
      Ncrit 9, Ncrit 1.2, forced transition x/c 0.05 (both sides). Compared with the CFD back-out Cd and the BEM polar Cd.
R3.3: r = 0.516 m at the rig Re (46.6k, review R6 BEM at 3.32 m/s / 352 rpm), Ncrit 9 vs 1.2, same alpha + sweep 0-8 deg.
Also writes XFOIL Cp (inviscid, Ncrit 9, forced) at r = 0.516 m for the R2.2 overlay (panel app Cp added separately).
Outputs: results\review\R2_drag\data\R2_xfoil_points.csv, R2_xfoil_cp_r516.csv, R3_rig_polars.csv (in R3 folder),
         figures R2_xfoil_cd.png, R3_rig_ncrit.png
Usage : .venv\Scripts\python.exe scripts\review_R2_xfoil.py
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
import review_xfoil as X  # noqa: E402
import review_R6_rig as R6  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
D = ROOT + r"\results\course\Case1_steady_rotor\data"
O2 = ROOT + r"\results\review\R2_drag"; O3 = ROOT + r"\results\review\R3_inflow_turbulence"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
CASES = (("Ncrit 9", 9.0, None), ("Ncrit 1.2", 1.2, None), ("forced x/c 0.05", 9.0, 0.05))
RE_RIG = 46.6e3


def main():
    bo = pd.read_csv(D + r"\C1_section_backout_C1-1-M2.csv")
    r, c, tw, *_ = R6.setup()
    bm = pd.read_csv(ROOT + r"\results\review\R1_bubble\data\R1_bubble_metrics.csv")
    rows = []; cp516 = {}
    for rr in (0.35, 0.516, 0.60):
        phi = np.interp(rr, bo.r_m, bo.phi_deg_BEM); a = round(phi - np.interp(rr, r, tw), 2)
        Re = np.interp(rr, bo.r_m, bo.Re_BEM)
        base = dict(r_m=rr, alpha_deg=a, Re=round(Re), Cl_CFD=np.interp(rr, bo.r_m, bo.Cl_eq_CFD_BEMinflow),
                    Cd_CFD=np.interp(rr, bo.r_m, bo.Cd_eq_CFD_BEMinflow), Cl_BEM_polar=np.interp(rr, bo.r_m, bo.Cl_BEM_XFOIL),
                    Cd_BEM_polar=np.interp(rr, bo.r_m, bo.Cd_BEM_XFOIL))
        for k in ("C1-1", "C1-6"):
            m = bm[(bm.run == k) & (abs(bm.r_m - rr) < 1e-3)]
            base["CFD_%s_sep_reatt" % k] = "%.2f-%.2f" % (m.x_sep.iloc[0], m.x_reatt.iloc[0]) if len(m) else ""
        for lab, n, xt in CASES:
            p = X.point(a, Re, n, xt)
            if not p["conv"]:   # fallback: 0.25 deg sweep from 0 deg, linear interpolation to alpha (no dump -> no bubble x)
                q = X.polar(np.arange(0, a + 1.01, 0.25), Re, n, xt)
                p = dict(p, conv="interp. 0.25-deg sweep", CL=np.interp(a, q[:, 0], q[:, 1]), CD=np.interp(a, q[:, 0], q[:, 2]),
                         CM=np.interp(a, q[:, 0], q[:, 3]), CDp=np.nan, xtr_top=np.nan, sep_top=np.nan, reat_top=np.nan)
            rows.append(dict(base, case=lab, set="R2.1 D7", **{k: p.get(k) for k in ("conv", "CL", "CD", "CDp", "CM", "xtr_top", "sep_top", "reat_top")}))
            print(rr, lab, p.get("CL"), p.get("CD"), p.get("xtr_top"), p.get("sep_top"), p.get("reat_top"))
            if rr == 0.516 and p["cp"] is not None:
                cp516[lab] = p["cp"]
        if rr == 0.516:
            a516 = a
    # R3.3 rig Re at r = 0.516 m
    for lab, n, xt in CASES[:2]:
        p = X.point(a516, RE_RIG, n, xt)
        rows.append(dict(r_m=0.516, alpha_deg=a516, Re=RE_RIG, case=lab, set="R3.3 rig",
                         **{k: p.get(k) for k in ("conv", "CL", "CD", "CDp", "CM", "xtr_top", "sep_top", "reat_top")}))
    P = pd.DataFrame(rows); P["source"] = "XFOIL 6.99 (CFD/BEM columns as labelled)"
    P.to_csv(os.path.join(O2, "data", "R2_xfoil_points.csv"), index=False)
    pd.set_option("display.width", 250); print(P.drop(columns=["source"]).to_string())

    # Cp at r = 0.516 (inviscid XFOIL + viscous) for R2.2
    xi, ci = X.inviscid_cp(a516)
    cpd = pd.DataFrame(dict(x_inv=xi, Cp_inviscid_XFOIL=ci))
    for lab, (x, cp) in cp516.items():
        cpd = pd.concat([cpd, pd.DataFrame({"x_" + lab: x, "Cp_" + lab: cp})], axis=1)
    cpd.to_csv(os.path.join(O2, "data", "R2_xfoil_cp_r516.csv"), index=False)

    # rig polars
    al = np.arange(-2, 10.01, 0.5); pr = []
    for lab, n, xt in CASES[:2]:
        for Re in (RE_RIG, 70e3):
            q = X.polar(al, Re, n, xt)
            pr.append(pd.DataFrame(dict(case=lab, Re=Re, alpha=q[:, 0], CL=q[:, 1], CD=q[:, 2], CM=q[:, 3])))
    PR = pd.concat(pr); PR["source"] = "XFOIL 6.99"; PR.to_csv(os.path.join(O3, "data", "R3_rig_polars.csv"), index=False)

    # figures
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.3))
    d = P[P.set == "R2.1 D7"]
    for i, rr in enumerate((0.35, 0.516, 0.60)):
        s = d[d.r_m == rr]; lab = list(s.case) + ["BEM polar\n(XFOIL N 5)", "CFD C1-1\nback-out"]
        val = list(s.CD) + [s.Cd_BEM_polar.iloc[0], s.Cd_CFD.iloc[0]]
        ax[i].bar(range(len(val)), val, color=["#1f5fa8", "#5b9bd5", "#9dc3e6", "#7f7f7f", "#c0392b"])
        for j, v in enumerate(val):
            ax[i].text(j, v + 0.001, "%.3f" % v, ha="center", fontsize=8)
        ax[i].set_xticks(range(len(val))); ax[i].set_xticklabels(lab, fontsize=7.5)
        ax[i].set_title("r = %.3f m, α = %.1f°, Re = %.0fk" % (rr, s.alpha_deg.iloc[0], s.Re.iloc[0] / 1e3), fontsize=9.5)
        ax[i].set_ylim(0, 0.085); ax[i].grid(axis="y", alpha=0.3)
    ax[0].set_ylabel("section Cd")
    fig.suptitle("R2.1: SD7062 section drag at the CFD section α (D7, 5 m/s)", fontsize=11)
    fig.text(0.99, 0.01, "XFOIL 6.99; CFD = C1-1 M2 back-out with BEM inflow (coarse mesh, Ansys Student licence)",
             ha="right", fontsize=6.5, style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 0.95)); fig.savefig(os.path.join(O2, "figures", "R2_xfoil_cd.png"), dpi=300); plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
    for (lab, Re), g in PR.groupby(["case", "Re"]):
        ls = "-" if Re == RE_RIG else ":"; col = "#1f5fa8" if lab == "Ncrit 9" else "#c0392b"
        nm = "%s, Re %.1fk" % (lab, Re / 1e3)
        ax[0].plot(g.alpha, g.CL, ls, color=col, label=nm); ax[1].plot(g.CD, g.CL, ls, color=col, label=nm)
    for a_ in ax:
        a_.grid(alpha=0.3); a_.axhline(0, color="k", lw=0.5)
    ax[0].axvline(a516, color="gray", lw=0.8, ls="--"); ax[0].text(a516 + 0.1, 1.27, "D7 α at r 0.516", fontsize=7.5, color="gray")
    ax[0].set_xlabel("α, deg"); ax[0].set_ylabel("Cl"); ax[1].set_xlabel("Cd"); ax[1].set_ylabel("Cl"); ax[1].set_xlim(0, 0.06)
    ax[0].legend(fontsize=8)
    fig.suptitle("R3.3: SD7062, Ncrit 9 vs 1.2 at the rig Re (r = 0.516 m, 3.32 m/s, 352 rpm)", fontsize=11)
    fig.text(0.99, 0.01, "XFOIL 6.99; rig Re from BEM (review R6)", ha="right", fontsize=6.5, style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 0.94)); fig.savefig(os.path.join(O3, "figures", "R3_rig_ncrit.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
