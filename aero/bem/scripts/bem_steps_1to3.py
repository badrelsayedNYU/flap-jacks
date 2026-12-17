r"""BEM study, steps 1-3 (9 Dec 2026), steady BEM with inputs\flapjacks_bem.py (the Nov 30 code, imported, not copied).

Staged so each change is visible on its own (TSR 7 values and full sweeps):
  A  original      : 5.7 m/s, rho 1.2, table blade (hub 0.060 m), Nov 30 polars 50k + 70k -> must reproduce 0.408 / 0.853
  B  D7            : 5.0 m/s, otherwise as A                                    (step 1)
  C  RIG           : 3.3 m/s, otherwise as A; TSR 7 = 350 rpm, 320 rpm = TSR 6.4 (step 1)
  D  D7 + CFD blade: hub 0.130 m (the CFD/R3 blade root) and section angle = table twist + 0.19 deg (the CFD blade's
                     precone / TE-thickness chord definition, RUN_LOG 6 Dec 08:45)              (step 2)
  E  D7 + CFD blade + full polar set (Re 30k-85k, Ncrit 5, xfoil\2 - XFOIL polars\)              (step 3)
  F  RIG + CFD blade + full polar set
Air: rho 1.225 kg/m3 (matches the CFD; 9 Dec), nu 1.5e-5 m2/s. Row G gives E at the earlier value 1.2.
RIG: 3.3 m/s, TSR 7 = 350 rpm main point; 320 rpm = TSR 6.4 for the controls cases (9 Dec). Row H uses the rig polars (Ncrit 1).
The "R3 geometry with corrected twist" in the plan is the station table itself (the R3 CAD matches the table in chord and
twist magnitude, with the twist sense mirrored; the CFD used the table with the turbine-correct sense, option A).
So step 2 changes only the hub radius and the 0.19 deg section-angle offset.
Clamping: an element is clamped if its local Re is outside the polar set's Re range (PolarSet clamps to the end polar).
Outputs: bem\results\bem_steps_1to3_tsr7.csv, bem_steps_1to3_sweeps.csv, bem_vs_cfd_case1.csv,
         bem_clamped_elements.csv; bem\results\figures\bem_steps_1to3.png
"""
import glob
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

ROOT = r"C:\FlapJacks_CFD"
sys.path.insert(0, os.path.join(ROOT, "inputs"))
import flapjacks_bem as fb  # noqa: E402

RES = os.path.join(ROOT, "bem", "results")
BLADE = os.path.join(ROOT, "inputs", "FlapJacks_blade_stations_from_qpr.csv")
OLD_POL = [os.path.join(ROOT, "inputs", "sd7062_re50k.pol"), os.path.join(ROOT, "inputs", "sd7062_re70k.pol")]
NEW_POL = sorted(glob.glob(os.path.join(ROOT, "xfoil", "2 - XFOIL polars", "sd7062_re*k.pol")))
RIG_POL = sorted(glob.glob(os.path.join(ROOT, "xfoil", "2 - XFOIL polars", "sd7062_re*k_n1.pol")))
RHO, NU, B, NEL = 1.225, 1.5e-5, 3, 60
TSR_320 = 320 * 2 * np.pi / 60 * 0.63 / 3.3          # RIG controls point: 320 rpm at 3.3 m/s = TSR 6.397
TSRS = np.sort(np.append(np.round(np.arange(3.0, 11.0 + 1e-9, 0.5), 2), TSR_320))
CFD_HUB, TWIST_OFF = 0.130, 0.19


def polarset(files, r, c):
    R, Rhub = r[-1], r[0]
    AR = min((R - Rhub) / np.mean(c), 50.0); cdmax = 1.11 + 0.018 * AR
    ps = []
    for f in files:
        a, cl, cd, Re = fb.read_polar(f, None)
        ps.append(fb.Polar360(a, cl, cd, Re, cdmax, os.path.basename(f)))
    return fb.PolarSet(ps), min(p.Re for p in ps), max(p.Re for p in ps)


def case(name, V, files, hub=None, twoff=0.0, rho=RHO):
    r, c, tw, R, Rhub = fb.read_blade(BLADE, None, hub)
    tw = tw + twoff
    pset, relo, rehi = polarset(files, r, c)
    rows, span7 = [], None
    for t in TSRS:
        s = fb.run_rotor(r, c, tw, R, Rhub, pset, V, t, 0.0, B, rho, NU, NEL, True, True)
        rows.append(dict(case=name, V=V, rho=rho, hub_m=Rhub, twist_offset_deg=twoff, polars=len(files),
                         TSR=t, rpm=s["rpm"], Cp=s["Cp"], Ct=s["Ct"], power_W=s["P"], thrust_N=s["T"],
                         unsolved=s["failed"], source="BEM"))
        if abs(t - 7) < 1e-9:
            span7 = pd.DataFrame(s["span"])
    lo = int((span7.Re < relo).sum()); hi = int((span7.Re > rehi).sum())
    clamp = dict(case=name, Re_min_elem=span7.Re.min(), Re_max_elem=span7.Re.max(), polar_Re_lo=relo, polar_Re_hi=rehi,
                 clamped_low=lo, clamped_high=hi, clamped_total=lo + hi, inside=NEL - lo - hi,
                 outside_polar_alpha=None, source="BEM")
    return pd.DataFrame(rows), clamp


def main():
    os.makedirs(os.path.join(RES, "figures"), exist_ok=True)
    defs = [("A original (5.7 m/s, table blade, 50k+70k)", 5.7, OLD_POL, None, 0.0, RHO),
            ("B D7 (5.0 m/s, table blade, 50k+70k)", 5.0, OLD_POL, None, 0.0, RHO),
            ("C RIG (3.3 m/s, table blade, 50k+70k)", 3.3, OLD_POL, None, 0.0, RHO),
            ("D D7 + CFD blade (hub 0.130, +0.19 deg)", 5.0, OLD_POL, CFD_HUB, TWIST_OFF, RHO),
            ("E D7 + CFD blade + polar set 30k-85k", 5.0, NEW_POL, CFD_HUB, TWIST_OFF, RHO),
            ("F RIG + CFD blade + polar set 30k-85k", 3.3, NEW_POL, CFD_HUB, TWIST_OFF, RHO),
            ("G as E, rho 1.2 (earlier value)", 5.0, NEW_POL, CFD_HUB, TWIST_OFF, 1.2),
            ("H RIG + CFD blade + rig set Ncrit 1", 3.3, RIG_POL, CFD_HUB, TWIST_OFF, RHO)]
    sweeps, clamps = [], []
    for d in defs:
        s, c = case(*d); sweeps.append(s); clamps.append(c)
    S = pd.concat(sweeps, ignore_index=True); Cl = pd.DataFrame(clamps)
    S.to_csv(os.path.join(RES, "bem_steps_1to3_sweeps.csv"), index=False)
    Cl.drop(columns=["outside_polar_alpha"]).to_csv(os.path.join(RES, "bem_clamped_elements.csv"), index=False)
    T7 = S[np.isclose(S.TSR, 7)].copy()
    base = T7.set_index("case")
    T7.to_csv(os.path.join(RES, "bem_steps_1to3_tsr7.csv"), index=False)

    # BEM vs CFD Case 1 at the CFD operating points (TSR 5, 7, 9; 5 m/s)
    cfd = pd.read_csv(os.path.join(ROOT, r"results\course\Case1_steady_rotor\data\C1_tsr_curve.csv"))
    rows = []
    for _, q in cfd.iterrows():
        t = round(q.TSR_BEM, 2)
        row = dict(run=q.run, TSR=t, rpm=q.rpm, Cp_CFD=q.Cp_CFD, Ct_CFD=q.Ct_CFD)
        for key, lab in (("B", "B D7 (5.0 m/s, table blade, 50k+70k)"), ("E", "E D7 + CFD blade + polar set 30k-85k")):
            b = S[(S.case == lab) & np.isclose(S.TSR, t)].iloc[0]
            row["Cp_BEM_%s" % key] = b.Cp; row["Ct_BEM_%s" % key] = b.Ct
        row["Cp_CFD_over_BEM_E"] = row["Cp_CFD"] / row["Cp_BEM_E"]; row["Ct_CFD_over_BEM_E"] = row["Ct_CFD"] / row["Ct_BEM_E"]
        rows.append(row)
    V = pd.DataFrame(rows); V["source"] = "CFD (Case 1, Transition SST, M2, rho 1.225) / BEM (rho 1.225)"
    V.to_csv(os.path.join(RES, "bem_vs_cfd_case1.csv"), index=False)

    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 48)
    print(T7[["case", "V", "rpm", "Cp", "Ct", "power_W", "thrust_N", "unsolved"]].round(4).to_string())
    print(Cl.drop(columns=["outside_polar_alpha", "source"]).round(0).to_string())
    print(V.drop(columns=["source"]).round(4).to_string())
    for k in ("F", "H"):
      rig = S[S.case.str.startswith(k)]
      for t in (TSR_320, 7.0):
        print(k + " RIG at TSR %.1f: rpm %.0f, Cp %.4f, Ct %.4f" % (t, t * 3.3 / 0.63 * 60 / (2 * np.pi),
              np.interp(t, rig.TSR, rig.Cp), np.interp(t, rig.TSR, rig.Ct)))

    fig, ax = plt.subplots(1, 2, figsize=hs.fs(13, 5))
    styles = {"A": ("0.6", ":"), "B": ("#0072B2", "--"), "C": ("#E69F00", "--"), "D": ("#0072B2", "-."),
              "E": ("#0072B2", "-"), "F": ("#E69F00", "-"), "H": ("#D55E00", "-")}
    for name in S.case.unique():
        k = name[0]
        if k not in styles:
            continue
        s = S[S.case == name]; col, ls = styles[k]
        ax[0].plot(s.TSR, s.Cp, color=col, ls=ls, lw=1.4, label=name)
        ax[1].plot(s.TSR, s.Ct, color=col, ls=ls, lw=1.4, label=name)
    ax[0].plot(V.TSR, V.Cp_CFD, "ks", ms=7, label="CFD Case 1 (5 m/s; coarse mesh, Student licence)")
    ax[1].plot(V.TSR, V.Ct_CFD, "ks", ms=7, label="CFD Case 1")
    ax[0].axhline(0.30, color="#009E73", lw=0.8, ls=":"); ax[1].axhspan(0.692, 0.846, color="#E69F00", alpha=0.1)
    ax[0].set_ylabel("Cp"); ax[1].set_ylabel("Ct")
    for a in ax:
        a.set_xlabel("TSR"); a.grid(alpha=0.3); a.set_xlim(3, 11)
    ax[0].set_ylim(0, 0.5); ax[0].legend(fontsize="x-small", loc="lower center")
    fig.suptitle("BEM steps 1–3: operating point, CFD blade and full polar set (BEM; CFD squares for reference)")
    fig.text(0.01, 0.01, "BEM: flapjacks_bem.py, 60 elements, Prandtl tip/hub loss, Buhl; ρ 1.225, ν 1.5e-5; polars XFOIL Ncrit 5 (H: Ncrit 1). "
             "CFD: Fluent Transition SST, coarse mesh, Ansys Student licence, ρ 1.225. Green = Cp target, band = NREL Ct.",
             fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(RES, "figures", "bem_steps_1to3.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
