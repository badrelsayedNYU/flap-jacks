r"""Review R5 (7 Dec 2026 review): torsion and power with the flap, in absolute terms.

R5.1 torsion
  CFD: results\course\Case1_steady_rotor\data\C1_hinge_torsion.csv (root torsion about the pitch axis, C1-1 / C1-2 +10 /
       C1-3 -10 deg; hinge moments). Delta T = T(flap) - T(C1-1), N.m.
  Strip-theory check (XFOIL + BEM): Delta M_pitch = sum q c^2 [dCm_c/4 + dCl (x_p - 0.25)] dr over the flap span, using the
       XFOIL flapped results at alpha 4 deg (inputs\flap_results.csv, Re 70k) and the BEM section q at D7. That file is
       Ncrit 5: XFOIL 6.99 reproduces it within 0.007 in Cl and 0.0002 in Cd at Ncrit 5, not at Ncrit 9 (review R4.2, 8 Dec).
  Elastic twist: Delta theta = Delta T L / GJ. The structures lead's section properties are NOT in the project ("FEM Simulations.pdf" is the
       plan: "6 mm carbon-fiber tube spar", material data "to be replaced"). The GJ used here is ASSUMED: tube only,
       OD 6 mm, ID 4 mm, G = 4.5 GPa (low, unidirectional-pultruded) and 15 GPa (high, +-45 wrapped); the shell would add
       stiffness, so these twists are upper bounds. L = 0.386 m (root 0.130 m to the flap centre 0.516 m) and 0.57 m
       (whole blade, conservative).
  Pitch actuator torque: the electronics lead's BOM is not in the project; Mechanical_review_notes.txt names the servos (D131MW, D145SW)
       without torque ratings -> needed input.
  Propeller (centrifugal) moment: no blade inertia tensor in the project (Mass_properties_by_component.csv is referenced
       but not present). ASSUMED order-of-magnitude: 70 g blade (FEM plan), chordwise radius of gyration 0.25 c with
       c = 40 mm, M = 0.5 Omega^2 I_c sin(2 theta), theta = 0-15 deg local pitch.
R5.2 power
  BEM (flapjacks_bem copy, Ncrit-5 polars) with the flap span (r 0.460-0.572 m) given flapped polars from XFOIL 6.99
       (results\review\R4_plant\data\R4_xfoil_flap_polars.csv, Ncrit 5 = same basis as the BEM polars, Re 50k / 70k
       interpolated by element Re): dCl(alpha, delta), dCd(alpha, delta) = flapped minus unflapped polar at the element alpha
       (8 Dec revision; the 7 Dec version used constant alpha-4 increments).
  Compare dCp at +-10 deg with CFD (C1-2 -9.1 %, C1-3 -22.9 %).
Outputs: results\review\R5_specs\data\R5_torsion.csv, R5_twist.csv, R5_power.csv, R5_bem_flap_span.csv;
         figures\R5_torsion_power.png
Usage  : .venv\Scripts\python.exe scripts\review_R5_specs.py
"""
import math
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

sys.path.insert(0, r"C:\FlapJacks_CFD\case1\bem_rerun")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import flapjacks_bem as fb  # noqa: E402
import review_R6_rig as r6  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
OUT = ROOT + r"\results\review\R5_specs"
FIG, DAT = OUT + r"\figures", OUT + r"\data"
RHO, NU, V, TSR = 1.225, 1.5e-5, 5.0, 7.0
FLAP = (0.460, 0.572)
XP = 0.3026                       # pitch axis x/c (case1_deliverables)
CFD_DP = {10.0: -9.084, -10.0: -22.949}


FLAP_POL = ROOT + r"\results\review\R4_plant\data\R4_xfoil_flap_polars.csv"


class Flapped:
    """PolarSet plus alpha-dependent XFOIL 6.99 flap increments (Ncrit 5), Re-interpolated between 50k and 70k."""

    def __init__(self, base, d):
        self.base, self.d = base, d        # d[Re] = (alpha, dCl, dCd)

    def __call__(self, a, Re):
        cl, cd = self.base(a, Re)
        w = min(max((Re - 50000) / 20000, 0.0), 1.0); ad = math.degrees(a)
        inc = [(np.interp(ad, *self.d[k][0:2]), np.interp(ad, self.d[k][0], self.d[k][2])) for k in (50000, 70000)]
        return cl + (1 - w) * inc[0][0] + w * inc[1][0], cd + (1 - w) * inc[0][1] + w * inc[1][1]

    def data_range(self, Re):
        return self.base.data_range(Re)


def flap_polar_inc(delta):
    f = pd.read_csv(FLAP_POL); f = f[f.ncrit == 5.0]
    out = {}
    for Re in (50000, 70000):
        g0 = f[(f.Re == Re) & (f.flap_deg == 0)].set_index("alpha"); g = f[(f.Re == Re) & (f.flap_deg == delta)].set_index("alpha")
        al = np.array(sorted(set(g0.index) & set(g.index)))
        out[Re] = (al, g.loc[al, "CL"].values - g0.loc[al, "CL"].values, g.loc[al, "CD"].values - g0.loc[al, "CD"].values)
    return out


def xfoil_inc(delta):
    """alpha-4 increments from inputs\\flap_results.csv (Ncrit 5, see docstring); used for the torsion strip check."""
    f = pd.read_csv(ROOT + r"\inputs\flap_results.csv")
    out = {}
    for Re in (50000, 70000):
        g = f[(f.case == "viscous") & (f.Re == Re)].sort_values("flap_deg")
        b = g[g.flap_deg == 0].iloc[0]
        out[Re] = (np.interp(delta, g.flap_deg, g.Cl) - b.Cl, np.interp(delta, g.flap_deg, g.Cd) - b.Cd,
                   np.interp(delta, g.flap_deg, g.Cm) - b.Cm)
    return out


def rotor(r, c, tw, R, Rhub, pset, delta, n=60):
    e = Rhub + (R - Rhub) * np.sin(np.linspace(0, np.pi / 2, n + 1)); rm = 0.5 * (e[1:] + e[:-1]); dr = np.diff(e)
    cm = np.interp(rm, r, c); thm = np.radians(np.interp(rm, r, tw)); Om = TSR * V / R
    d = flap_polar_inc(delta) if delta else None
    T = Q = 0.0; rows = []
    for ri, ci, ti, dri in zip(rm, cm, thm, dr):
        p = Flapped(pset, d) if (d and FLAP[0] <= ri <= FLAP[1]) else pset
        s = r6.element(ri, ci, ti, V, Om, R, Rhub, p)
        q = 0.5 * RHO * s["W"] ** 2 * ci
        T += 3 * q * s["cn"] * dri; Q += 3 * q * s["ct"] * ri * dri
        rows.append(dict(delta=delta, r=ri, c=ci, dr=dri, q_per_c=0.5 * RHO * s["W"] ** 2, alpha_deg=math.degrees(s["alpha"]),
                         cl=s["cl"], cd=s["cd"], a=s["a"], Re=s["Re"], dQ=3 * q * s["ct"] * ri * dri, flap=bool(d and FLAP[0] <= ri <= FLAP[1])))
    P = Q * Om
    return dict(P=P, T=T, Cp=P / (0.5 * RHO * V ** 3 * np.pi * R ** 2)), pd.DataFrame(rows)


def main():
    os.makedirs(FIG, exist_ok=True); os.makedirs(DAT, exist_ok=True)
    r, c, tw, R, Rhub, pset = r6.setup()

    # ---- power
    base, sp0 = rotor(r, c, tw, R, Rhub, pset, 0.0)
    pw, spans = [], [sp0]
    for dlt in (-10.0, -5.0, 5.0, 10.0):
        res, sp = rotor(r, c, tw, R, Rhub, pset, dlt); spans.append(sp)
        inc = xfoil_inc(dlt)[70000]
        pw.append(dict(flap_deg=dlt, P_BEM_W=res["P"], P_BEM_base_W=base["P"], dCp_BEM_pct=100 * (res["P"] / base["P"] - 1),
                       dT_BEM_pct=100 * (res["T"] / base["T"] - 1), dCl_xfoil_70k=inc[0], dCd_xfoil_70k=inc[1],
                       dCp_CFD_pct=CFD_DP.get(dlt, np.nan),
                       source="BEM + XFOIL 6.99 flapped polars (Ncrit 5, alpha-dependent increments); CFD from C1_specs.csv"))
    PW = pd.DataFrame(pw); PW.to_csv(os.path.join(DAT, "R5_power.csv"), index=False)
    SP = pd.concat(spans); SP.to_csv(os.path.join(DAT, "R5_bem_flap_span.csv"), index=False)
    pd.set_option("display.width", 250); print(PW.drop(columns=["source"]).round(4).to_string())
    # where the torque change sits along the span: CFD (C1_spanwise_*.csv, Ft r integrated) vs BEM
    Dsp = ROOT + r"\results\course\Case1_steady_rotor\data\C1_spanwise_%s.csv"
    b = pd.read_csv(Dsp % "C1-1"); Qb = np.trapezoid(b.Ft_N_per_m * b.r_m, b.r_m); Q0 = SP[SP.delta == 0].dQ.sum()
    reg = {"inboard r<0.460": lambda r: r < FLAP[0], "flap span": lambda r: (r >= FLAP[0]) & (r <= FLAP[1]),
           "outboard r>0.572": lambda r: r > FLAP[1]}
    split = []
    for run, dlt in (("C1-2", 10.0), ("C1-3", -10.0)):
        d = pd.read_csv(Dsp % run); dq = (d.Ft_N_per_m - b.Ft_N_per_m) * b.r_m
        s1, s0 = SP[SP.delta == dlt].reset_index(drop=True), SP[SP.delta == 0].reset_index(drop=True)
        for nm, m in reg.items():
            split.append(dict(flap_deg=dlt, region=nm, dQ_pct_CFD=100 * np.trapezoid(np.where(m(b.r_m), dq, 0), b.r_m) / Qb,
                              dQ_pct_BEM=100 * (s1.dQ - s0.dQ)[m(s0.r)].sum() / Q0,
                              source="CFD C1_spanwise (Ft r integrated) / BEM + XFOIL increments"))
    SPL = pd.DataFrame(split); SPL.to_csv(os.path.join(DAT, "R5_power_span_split.csv"), index=False)
    print(SPL.drop(columns=["source"]).round(2).to_string())

    # ---- torsion
    H = pd.read_csv(ROOT + r"\results\course\Case1_steady_rotor\data\C1_hinge_torsion.csv").set_index("run")
    T0 = H.loc["C1-1", "torsion_root_Nm"]
    fl = sp0[(sp0.r >= FLAP[0]) & (sp0.r <= FLAP[1])]
    tor = []
    for run, dlt in (("C1-2", 10.0), ("C1-3", -10.0)):
        inc = xfoil_inc(dlt)[70000]
        dM = float(np.sum(fl.q_per_c * fl.c ** 2 * (inc[2] + inc[0] * (XP - 0.25)) * fl.dr))
        tor.append(dict(run=run, flap_deg=dlt, torsion_root_Nm=H.loc[run, "torsion_root_Nm"], torsion_C1_1_Nm=T0,
                        dT_CFD_Nm=H.loc[run, "torsion_root_Nm"] - T0,
                        dT_pct_CFD=100 * (H.loc[run, "torsion_root_Nm"] / T0 - 1),
                        hinge_moment_Nm=H.loc[run, "hinge_moment_Nm"],
                        dT_strip_XFOIL_Nm=dM, dCm_xfoil=inc[2], dCl_xfoil=inc[0],
                        tenpct_of_baseline_Nm=0.1 * abs(T0),
                        source="CFD (C1_hinge_torsion.csv); strip theory XFOIL + BEM q (check)"))
    TO = pd.DataFrame(tor); TO.to_csv(os.path.join(DAT, "R5_torsion.csv"), index=False); print(TO.drop(columns=["source"]).round(5).to_string())

    J = math.pi / 32 * (0.006 ** 4 - 0.004 ** 4)
    tw_rows = []
    for G in (4.5e9, 15e9):
        for L in (0.386, 0.57):
            for _, t in TO.iterrows():
                tw_rows.append(dict(run=t.run, flap_deg=t.flap_deg, G_Pa=G, J_m4=J, GJ_Nm2=G * J, L_m=L, dT_Nm=t.dT_CFD_Nm,
                                    twist_deg=math.degrees(abs(t.dT_CFD_Nm) * L / (G * J)),
                                    source="CFD dT; GJ ASSUMED (tube only, OD 6 / ID 4 mm; the structures lead's properties missing)"))
    Om = TSR * V / R
    for Gm in (0.5, 0.9):
        pass
    m, k = 0.070, 0.25 * 0.040
    Ic = m * k ** 2
    for th in (5, 10, 15):
        tw_rows.append(dict(run="propeller moment", flap_deg=np.nan, G_Pa=np.nan, J_m4=np.nan, GJ_Nm2=np.nan, L_m=np.nan,
                            dT_Nm=0.5 * Om ** 2 * Ic * math.sin(math.radians(2 * th)), twist_deg=np.nan,
                            source="ASSUMED hand calc: 70 g blade, k = 0.25 c, c 40 mm, theta %d deg, 531 rpm" % th))
    TW = pd.DataFrame(tw_rows); TW.to_csv(os.path.join(DAT, "R5_twist.csv"), index=False)
    print(TW.drop(columns=["source"]).round(5).to_string())

    # ---- figure
    fig, ax = plt.subplots(1, 2, figsize=hs.fs(13, 5))
    x = np.arange(2); w = 0.35
    ax[0].bar(x - w / 2, 1000 * TO.dT_CFD_Nm.abs(), w, color="#0072B2", label="CFD |ΔT| at the root")
    ax[0].bar(x + w / 2, 1000 * TO.dT_strip_XFOIL_Nm.abs(), w, color="#E69F00", label="strip theory, XFOIL ΔCm, ΔCl (check)")
    ax[0].axhline(1000 * 0.1 * abs(T0), color="k", ls="--", lw=1, label="current spec: 10 %% of baseline = %.2f mN·m" % (100 * abs(T0)))
    ax[0].set_xticks(x); ax[0].set_xticklabels(["flap +10° (C1-2)", "flap −10° (C1-3)"])
    ax[0].set_ylabel("|Δ torsion| about the pitch axis, mN·m"); ax[0].set_ylim(0, 8); ax[0].grid(alpha=0.3, axis="y"); ax[0].legend(fontsize="small")
    ax[0].set_title("torsion change at ±10° flap, D7")
    ax[1].plot(PW.flap_deg, PW.dCp_BEM_pct, "o-", color="#E69F00", label="BEM + XFOIL 6.99 flapped polars (Ncrit 5)")
    ax[1].plot([10, -10], [CFD_DP[10.0], CFD_DP[-10.0]], "s", ms=8, color="#0072B2", label="CFD (C1-2, C1-3)")
    ax[1].axhspan(-5, 0, color="#009E73", alpha=0.1, label="spec: power loss ≤ 5 %")
    ax[1].axhline(0, color="k", lw=0.6)
    ax[1].set_xlabel("flap angle δ, deg (+ = trailing edge to pressure side)"); ax[1].set_ylabel("ΔCp, % of δ = 0")
    ax[1].grid(alpha=0.3); ax[1].legend(fontsize="small"); ax[1].set_title("power change with the flap, D7")
    fig.suptitle("R5: torsion and power with the flap in absolute terms")
    fig.text(0.99, 0.006, "CFD Case 1 (coarse mesh, Ansys Student licence); BEM with Ncrit-5 polars; flap span "
             "replaced by XFOIL 6.99 flapped polars (Ncrit 5, Re 50k/70k, alpha-dependent)", ha="right", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 0.95)); fig.savefig(os.path.join(FIG, "R5_torsion_power.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
