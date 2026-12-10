r"""Review R4.2 / R4.4 / R5.2 (7 Dec 2026 review): flapped SD7062 polars from XFOIL 6.99 (installed 8 Dec 2026).

Flap: GDES FLAP, hinge x/c 0.794 at mid-thickness, + = trailing edge to the pressure side (adds lift).
Sets (alpha -4 ... 12 deg, 0.5 deg; delta -10 ... +10 deg, 2.5 deg):
  Re 50k / 70k, Ncrit 5  -> same basis as the BEM polars (sd7062_re50k/70k.pol) and as inputs\flap_results.csv
  Re 50k / 70k, Ncrit 9  -> the review's R4.2 setting (CFD-like inflow, review R3)
  Re 46.6k, Ncrit 9 / 1.2 -> rig (3.32 m/s, 352 rpm, r = 0.516 m; review R6), R4.4
Check: inputs\flap_results.csv (labelled 'Ncrit 9' in our earlier scripts) vs these runs at alpha 4.
Strip gain: review_R4_plant.Plant with dCl/ddelta = [Cl(+d) - Cl(-d)] / 2d at alpha 4 (BEM flap-span alpha 3.96-4.25 deg),
  quasi-steady (with BEM induction) and frozen wake, N.m/deg about r = 0.060 m. The plant's induction uses the Ncrit-5 lift
  slope in every case (model).
Outputs: results\review\R4_plant\data\R4_xfoil_flap_polars.csv, R4_xfoil_flap_alpha4.csv, R4_strip_gain_xfoil699.csv,
         R4_flap_results_check.csv; figure R4_xfoil_flap.png
Usage  : .venv\Scripts\python.exe scripts\review_R4_xfoil_flap.py
"""
import os
import sys
from concurrent.futures import ThreadPoolExecutor

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(__file__))
import review_xfoil as X  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
OUT = ROOT + r"\results\review\R4_plant"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
SETS = [(50000, 5.0), (70000, 5.0), (50000, 9.0), (70000, 9.0), (46600, 9.0), (46600, 1.2)]
DELTAS = np.arange(-10, 10.01, 2.5)
ALPHAS = np.arange(-4, 12.01, 0.5)
CFD = dict(up=0.03336, dn=0.03736, mean=0.03536, oneP=0.0457, old=0.0115, thin=0.082)


def job(args):
    Re, n, d = args
    q = X.polar(ALPHAS, Re, n, None, d)
    return pd.DataFrame(dict(Re=Re, ncrit=n, flap_deg=d, alpha=q[:, 0], CL=q[:, 1], CD=q[:, 2], CM=q[:, 3]))


def main():
    jobs = [(Re, n, d) for Re, n in SETS for d in DELTAS]
    with ThreadPoolExecutor(3) as ex:
        P = pd.concat(list(ex.map(job, jobs)))
    P["source"] = "XFOIL 6.99"; P.to_csv(os.path.join(OUT, "data", "R4_xfoil_flap_polars.csv"), index=False)
    # alpha-4 table (point runs, robust)
    a4 = []
    for Re, n in SETS:
        for d in DELTAS:
            p = X.point(4.0, Re, n, None, d)
            a4.append(dict(Re=Re, ncrit=n, flap_deg=d, conv=p["conv"], CL=p.get("CL"), CD=p.get("CD"), CM=p.get("CM"),
                           xtr_top=p.get("xtr_top"), sep_top=p.get("sep_top"), reat_top=p.get("reat_top")))
    A = pd.DataFrame(a4); A["source"] = "XFOIL 6.99, alpha 4 deg"; A.to_csv(os.path.join(OUT, "data", "R4_xfoil_flap_alpha4.csv"), index=False)
    pd.set_option("display.width", 250); print(A.round(4).to_string())

    # check against inputs\flap_results.csv
    fr = pd.read_csv(ROOT + r"\inputs\flap_results.csv"); fr = fr[fr.case == "viscous"]
    chk = []
    for Re in (50000, 70000):
        for n in (5.0, 9.0):
            m = A[(A.Re == Re) & (A.ncrit == n)].set_index("flap_deg"); g = fr[fr.Re == Re].set_index("flap_deg")
            com = [d for d in g.index if d in m.index]
            chk.append(dict(Re=Re, ncrit_new=n, max_abs_dCl=float(np.nanmax(np.abs(g.loc[com, "Cl"] - m.loc[com, "CL"]))),
                            max_abs_dCd=float(np.nanmax(np.abs(g.loc[com, "Cd"] - m.loc[com, "CD"]))),
                            Cd_delta0_file=g.loc[0, "Cd"], Cd_delta0_new=m.loc[0, "CD"], source="XFOIL 6.99 vs inputs\\flap_results.csv"))
    C = pd.DataFrame(chk); C.to_csv(os.path.join(OUT, "data", "R4_flap_results_check.csv"), index=False); print(C.round(5).to_string())

    # strip gain
    import review_R4_plant as R4
    D = 1 / np.radians(1); rows = []
    for Re, n in SETS:
        m = A[(A.Re == Re) & (A.ncrit == n)].set_index("flap_deg")
        cl0 = m.loc[0, "CL"]
        for d in (5.0, 10.0):
            slope = (m.loc[d, "CL"] - m.loc[-d, "CL"]) / np.radians(2 * d)
            V = 3.32 if Re == 46600 else 5.0
            pl = R4.Plant(V=V, Re_flap=Re if Re != 46600 else 50000, dcl_dd=slope)
            up, dn = m.loc[d, "CL"] - cl0, cl0 - m.loc[-d, "CL"]
            rows.append(dict(Re=Re, ncrit=n, V=V, delta_pm=d, dCl_up=up, dCl_down=dn, asym_pct_of_mean=100 * (up - dn) / (0.5 * (up + dn)),
                             dCl_per_deg=slope / D, quasi_steady_Nm_per_deg=abs(pl.col(1e-6)) / D,
                             frozen_wake_Nm_per_deg=float(np.real(pl.frozen())) / D, source="XFOIL 6.99 + BEM strip model (model)"))
    S = pd.DataFrame(rows); S.to_csv(os.path.join(OUT, "data", "R4_strip_gain_xfoil699.csv"), index=False); print(S.round(5).to_string())

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    sty = {(70000, 5.0): ("#7f7f7f", "-"), (70000, 9.0): ("#1f5fa8", "-"), (46600, 9.0): ("#1f5fa8", ":"), (46600, 1.2): ("#c0392b", ":")}
    for (Re, n), (col, ls) in sty.items():
        m = A[(A.Re == Re) & (A.ncrit == n)]
        lab = "Re %.1fk, Ncrit %g" % (Re / 1e3, n)
        ax[0].plot(m.flap_deg, m.CL - m[m.flap_deg == 0].CL.iloc[0], ls, marker="o", ms=3, color=col, label=lab)
        ax[1].plot(m.flap_deg, m.CD, ls, marker="o", ms=3, color=col, label=lab)
    ax[0].set_ylabel("ΔCl vs δ = 0 (α = 4°)"); ax[1].set_ylabel("Cd (α = 4°)")
    for a_ in ax:
        a_.set_xlabel("flap δ, deg (+ = TE to pressure side)"); a_.grid(alpha=0.3); a_.legend(fontsize=8)
    fig.suptitle("R4.2: flapped SD7062 (hinge x/c 0.794), XFOIL 6.99", fontsize=11)
    fig.text(0.99, 0.01, "XFOIL 6.99; rig Re from BEM (review R6)", ha="right", fontsize=6.5, style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 0.95)); fig.savefig(os.path.join(OUT, "figures", "R4_xfoil_flap.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
