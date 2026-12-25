"""Cross-study comparison: CFD Case 1 vs BEM vs XFOIL (and UIUC tunnel data).

Reads existing result files only; runs no solver. Writes
comparison/results/aero_comparison.csv, section_r516.csv and
figures/aero_comparison.png.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sys  # noqa: E402
sys.path.insert(0, next(str(p / "plot_style") for p in Path(__file__).resolve().parents
                        if (p / "plot_style").is_dir()))
import house_style as hs  # noqa: E402
hs.use("web")
plt.rcParams["figure.constrained_layout.use"] = False  # layout done below with tight_layout
import matplotlib.ticker

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "comparison" / "results"
FIG = OUT / "figures"
C1 = ROOT / "results" / "course" / "Case1_steady_rotor" / "data"
BEM = ROOT / "bem" / "results"
XF = ROOT / "xfoil" / "results"
R2 = ROOT / "results" / "review" / "R2_drag" / "data"


integ = pd.read_csv(C1 / "C1_integrated.csv").set_index("run")
roots = pd.read_csv(C1 / "C1_root_moments.csv").set_index("run")
hinge = pd.read_csv(C1 / "C1_hinge_torsion.csv").set_index("run")
bvc = pd.read_csv(BEM / "bem_vs_cfd_case1.csv").set_index("TSR")
uiuc_bem = pd.read_csv(BEM / "bem_uiuc_sensitivity.csv").set_index("TSR")
gain = pd.read_csv(BEM / "bem_flap_gain.csv")
pitch = pd.read_csv(BEM / "bem_pitch_sweep.csv")
span = pd.read_csv(BEM / "bem_vs_cfd_flap_spanwise.csv")
hm = pd.read_csv(XF / "hinge_moment.csv").set_index("flap_deg")
r2 = pd.read_csv(R2 / "R2_xfoil_points.csv")
val = pd.read_csv(XF / "validation_uiuc.csv")

rows = []
def add(group, quantity, cfd, model, model_name, unit, src):
    rows.append(dict(group=group, quantity=quantity, CFD=cfd, model=model,
                     model_name=model_name, unit=unit, ratio_CFD_over_model=cfd / model,
                     within_15pct=abs(cfd / model - 1) <= 0.15, source=src))

CFDTAG = "CFD Case 1 (coarse mesh, Ansys Student licence)"
# rotor performance
for tsr in (5.0, 7.0, 9.0):
    r = bvc.loc[tsr]
    add("Rotor, D7", f"Cp, TSR {tsr:g}", r.Cp_CFD, r.Cp_BEM_E, "BEM, XFOIL polars", "-", f"{CFDTAG}; BEM case E")
add("Rotor, D7", "Cp, TSR 7", bvc.loc[7.0].Cp_CFD, uiuc_bem.loc[7.0].Cp_BEM_UIUC, "BEM, UIUC polars", "-", f"{CFDTAG}; BEM UIUC sensitivity")
for tsr in (5.0, 7.0, 9.0):
    r = bvc.loc[tsr]
    add("Rotor, D7", f"Ct, TSR {tsr:g}", r.Ct_CFD, r.Ct_BEM_E, "BEM, XFOIL polars", "-", f"{CFDTAG}; BEM case E")
add("Rotor, D7", "Ct, TSR 7", bvc.loc[7.0].Ct_CFD, uiuc_bem.loc[7.0].Ct_BEM_UIUC, "BEM, UIUC polars", "-", f"{CFDTAG}; BEM UIUC sensitivity")
# pitch response
dct_cfd = 100 * (integ.loc["C1-4", "Ct"] / integ.loc["C1-1", "Ct"] - 1)
pe = pitch[pitch.case.str.startswith("E D7") & np.isclose(pitch.pitch_deg, 1.5)].iloc[0]
add("Rotor, D7", "dCt at +1.5 deg pitch", dct_cfd, pe.dCt_pct_vs_0, "BEM, XFOIL polars", "%", f"{CFDTAG} C1-4 vs C1-1; BEM case E")
# flap gain
g_cfd = (roots.loc["C1-2", "M_oop_Nm"] - roots.loc["C1-3", "M_oop_Nm"]) / 20.0
g_bem = gain.iloc[0].gain_fit_Nm_per_deg
add("Flap, D7", "Root moment gain", g_cfd, g_bem, "BEM, XFOIL flapped polars", "N*m/deg", f"{CFDTAG} C1-2/C1-3; BEM step 5")
on = span[(span.r_m >= 0.46) & (span.r_m <= 0.57)]
add("Flap, D7", "On-flap dFn/d(delta), mean", on.dFn_ddelta_CFD.mean(), on.dFn_ddelta_BEM.mean(), "BEM, XFOIL flapped polars", "N/m/deg", f"{CFDTAG} spanwise; BEM interpolated")
# hinge moment
for run, d in (("C1-1", 0.0), ("C1-2", 10.0)):
    add("Flap, D7", f"Hinge moment, delta {d:g} deg", abs(hinge.loc[run, "hinge_moment_Nm"]) * 1e3,
        hm.loc[d, "M_Nmm_CFDspan"], "XFOIL Ch + BEM W (hand calc)", "N*mm", f"{CFDTAG}; XFOIL step 4")
# section at r 0.516 m
s = r2[(np.isclose(r2.r_m, 0.516)) & (r2.case == "Ncrit 9") & (r2.set == "R2.1 D7")].iloc[0]
add("Section r 0.516 m, alpha 4.1", "Section Cl, r 0.516 m", s.Cl_CFD, s.CL, "XFOIL Ncrit 9", "-", "CFD section back-out (C1-1); XFOIL R2.1")
add("Section r 0.516 m, alpha 4.1", "Section Cd, r 0.516 m", s.Cd_CFD, s.CD, "XFOIL Ncrit 9", "-", "CFD section back-out (C1-1); XFOIL R2.1")

df = pd.DataFrame(rows)
df.to_csv(OUT / "aero_comparison.csv", index=False)
print(df[["group", "quantity", "model_name", "CFD", "model", "ratio_CFD_over_model", "within_15pct"]].to_string())

# section-level points (alpha about 4 deg)
pts = []
pts.append(("CFD C1-1 back-out, Re 70k", s.Cl_CFD, s.Cd_CFD, "CFD (coarse mesh, Student licence)"))
for case, lab in (("Ncrit 9", "XFOIL Ncrit 9, Re 70k"), ("Ncrit 1.2", "XFOIL Ncrit 1.2, Re 70k"), ("forced x/c 0.05", "XFOIL tripped x/c 0.05, Re 70k")):
    q = r2[(np.isclose(r2.r_m, 0.516)) & (r2.case == case) & (r2.set == "R2.1 D7")].iloc[0]
    pts.append((lab, q.CL, q.CD, "XFOIL"))
pts.append(("BEM polar set (Ncrit 5), Re 70k", s.Cl_BEM_polar, s.Cd_BEM_polar, "XFOIL (BEM input)"))
for re, lab in ((59900.0, "UIUC tunnel, Re 60k, 3.9 deg"), (99400.0, "UIUC tunnel, Re 99k, 3.9 deg")):
    q = val[np.isclose(val.Re_tunnel, re) & np.isclose(val.alpha, val[np.isclose(val.Re_tunnel, re)].alpha.sub(3.9).abs().min() + 3.9, atol=0.05)].iloc[0]
    pts.append((lab, q.Cl_UIUC, q.Cd_UIUC, "UIUC LSAT Vol 3 (wind tunnel)"))
sec = pd.DataFrame(pts, columns=["label", "Cl", "Cd", "source"])
sec.to_csv(OUT / "section_r516.csv", index=False)
print(sec.to_string())

# figure
fig, (a, b) = plt.subplots(1, 2, figsize=hs.fs(12, 5.2), gridspec_kw=dict(width_ratios=[1.25, 1]))
lab = [f"{r.quantity}  [{r.model_name}]" for r in df.itertuples()]
y = np.arange(len(df))[::-1]
col = ["#009E73" if w else "#D55E00" for w in df.within_15pct]
a.axvspan(0.85, 1.15, color="#009E73", alpha=0.12, label="within +/-15 %")
a.axvline(1.0, color="k", lw=0.8)
a.barh(y, df.ratio_CFD_over_model, left=0, color=col, height=0.6)
for yi, v in zip(y, df.ratio_CFD_over_model):
    a.text(v * 1.03, yi, f"{v:.2f}", va="center", fontsize="small")
a.set_yticks(y, lab, fontsize="small")
a.set_xscale("log"); a.set_xlim(0.3, 4.5)
a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
a.set_xticks([0.4, 0.6, 1, 1.5, 2, 3, 4], ["0.4", "0.6", "1", "1.5", "2", "3", "4"])  # 0.85 and 1.15 shown by the shaded band
a.set_xlabel("CFD / lower-order model")
a.set_title("(a) CFD against BEM and XFOIL, D7")
a.legend(loc="upper right", fontsize="small"); a.grid(axis="x", alpha=0.3)

STY = {"CFD C1-1 back-out, Re 70k": ("s", "k"),
       "XFOIL Ncrit 9, Re 70k": ("o", "#0072B2"),
       "XFOIL Ncrit 1.2, Re 70k": ("o", "#56B4E9"),
       "XFOIL tripped x/c 0.05, Re 70k": ("v", "#0072B2"),
       "BEM polar set (Ncrit 5), Re 70k": ("D", "#009E73"),
       "UIUC tunnel, Re 99k, 3.9 deg": ("^", "#E69F00"),
       "UIUC tunnel, Re 60k, 3.9 deg": ("^", "#D55E00")}
for r in sec.itertuples():
    m, c = STY[r.label]
    b.scatter(r.Cd, r.Cl, marker=m, color=c, s=60, zorder=3, edgecolor="k", linewidth=0.4, label=r.label)
b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, fontsize="small")   # below the axes: inside, it hid two points
b.set_xlabel("Cd"); b.set_ylabel("Cl")
b.set_xlim(0, 0.1); b.set_ylim(0.45, 0.95); b.grid(alpha=0.3)
b.set_title("(b) SD7062 section, alpha about 4 deg, r 0.516 m")
fig.text(0.01, 0.01, "Sources: CFD Case 1 (Transition SST, coarse mesh, Ansys Student licence); BEM flapjacks_bem.py, rho 1.225; "
         "XFOIL 6.99; UIUC Low-Speed Airfoil Tests Vol. 3 (Selig et al. 1996), SD7062 (B). Hinge model = XFOIL Ch with BEM W (hand calc).",
         fontsize="x-small", style="italic")
fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(FIG / "aero_comparison.png", dpi=300)
print("saved")
