r"""Review R3 (7 Dec 2026 review): inflow turbulence, CFD (Cases 1/2) vs the fan-wall rig (Case 5).

Hand calcs (labelled "hand calc") checked against CFD exports (labelled "CFD"):
  1. SST freestream decay of the Case 1/2 inlet turbulence (Tu 0.5 %, viscosity ratio 5) over the 2.52 m inlet run:
     dk/dt = -beta* k w, dw/dt = -beta w^2 (no production, no diffusion) ->  w = w0 / (1 + beta w0 t),
     k = k0 (1 + beta w0 t)^(-beta*/beta), t = x / V. beta = 0.0828 (SST outer / k-eps branch, F1 -> 0 in the
     freestream), beta* = 0.09 (Menter 1994, as in the Fluent Theory Guide, SST model constants).
     CFD: results\review\R1_bubble\data\R1_upstream_Tu.csv (read-only export of C1-1 / C1-6 case+data).
  2. Tu relative to the blade: Tu_W = sqrt(2k/3) / W, W = sqrt(V^2 + (Omega r)^2) (geometric, no induction).
  3. Mack's correlation N_crit = -8.43 - 2.4 ln(Tu) (Tu as a fraction; Mack 1977, as quoted in the XFOIL 6.9 docs);
     validity about 0.07 % < Tu < 3 % (review); flagged where a value is at or beyond the edge.
  4. Rig (Case 5, CFD k-omega SST, assumed fan-exit TI 10 % / 20 %, length scale 0.05 m): disc-mean TI 10.40 % / 11.89 %
     of the local mean speed at the 1.5 m plane (results\course\Case5_fan_wall\data\C5_summary.csv, C5-a-hi / -TI20;
     same at every fan flow), applied at 3.32 m/s (C5-b-hi), TSR 7 -> 352 rpm. Integral length scale at the rotor
     plane from the C5-c-5p00 centre-line profile, l = sqrt(k) / (C_mu^0.25 w) (Fluent's definition), over the disc.
Outputs: results\review\R3_inflow_turbulence\data\R3_inflow_table.csv, R3_decay.csv
         results\review\R3_inflow_turbulence\figures\R3_inflow_turbulence.png
Usage  : .venv\Scripts\python.exe scripts\review_R3_inflow.py
"""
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
plt.rcParams["font.family"] = ["Arial", "DejaVu Sans"]  # DejaVu supplies the triangle glyph Arial lacks
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
OUT = ROOT + r"\results\review\R3_inflow_turbulence"
FIG, DAT = OUT + r"\figures", OUT + r"\data"
RHO, MU = 1.225, 1.8375e-5
NU = MU / RHO
BETA, BSTAR = 0.0828, 0.09
R_TIP, HUB_Z, R_HUB = 0.630, 0.90, 0.130
ST = pd.read_csv(ROOT + r"\inputs\FlapJacks_blade_stations_from_qpr.csv")
RADII = (0.35, 0.516, 0.60)


def mack(tu):
    return -8.43 - 2.4 * np.log(tu)


def flag(tu):
    return "inside" if 0.0007 * 0.999 <= tu <= 0.03 else ("at/below lower edge" if tu < 0.0007 * 1.05 else "above upper edge")


def main():
    os.makedirs(FIG, exist_ok=True); os.makedirs(DAT, exist_ok=True)
    V = 5.0; Tu0 = 0.005; vr = 5.0
    k0 = 1.5 * (Tu0 * V) ** 2; w0 = k0 / (NU * vr)
    x = np.linspace(0, 2.52, 200); t = x / V
    kk = k0 * (1 + BETA * w0 * t) ** (-BSTAR / BETA)
    dec = pd.DataFrame(dict(x_from_inlet_m=x, z_m=x - 2.52, k=kk, omega=w0 / (1 + BETA * w0 * t),
                            Tu_V_pct=100 * np.sqrt(2 * kk / 3) / V, source="hand calc"))
    dec.to_csv(os.path.join(DAT, "R3_decay.csv"), index=False)
    k_rot = kk[-1]; up_rot = np.sqrt(2 * k_rot / 3)
    print("hand calc: k0 %.4e  w0 %.3f  -> at 2.52 m: k %.4e, Tu %.3f %% of V (k/k0 %.3f)" % (k0, w0, k_rot, 100 * up_rot / V, k_rot / k0))
    U = pd.read_csv(ROOT + r"\results\review\R1_bubble\data\R1_upstream_Tu.csv")
    rows = []
    om = 7 * V / R_TIP
    for r0 in RADII:
        W = np.hypot(V, om * r0); c = np.interp(r0, ST.r_m, ST.chord_mm) / 1000
        cfd = U[(U.run == "C1-1") & (U.r_m == r0) & (U.z_target == -0.2)].iloc[0]
        for lab, tu_v, src in (("CFD inflow, hand-calc decay to the rotor plane", up_rot / V, "hand calc"),
                               ("CFD inflow, Fluent C1-1 at z = -0.2 m", cfd.Tu_V_pct / 100, "CFD")):
            tw = tu_v * V / W
            rows.append(dict(case=lab, V_m_s=V, rpm=om * 60 / 2 / np.pi, r_m=r0, chord_m=c, W_m_s=W, Re=RHO * W * c / MU,
                             Tu_V_pct=100 * tu_v, Tu_W_pct=100 * tw, Ncrit_Mack=mack(tw), Mack_validity=flag(tw), source=src))
    Vr = 3.32; omr = 7 * Vr / R_TIP
    for ti, run in ((0.10399, "C5-a-hi / C5-b-hi, fan-exit TI 10 % (assumed)"), (0.11886, "C5-a-hi-TI20, fan-exit TI 20 % (assumed)")):
        for r0 in RADII:
            W = np.hypot(Vr, omr * r0); c = np.interp(r0, ST.r_m, ST.chord_mm) / 1000
            tw = ti * Vr / W
            rows.append(dict(case="rig, " + run, V_m_s=Vr, rpm=omr * 60 / 2 / np.pi, r_m=r0, chord_m=c, W_m_s=W,
                             Re=RHO * W * c / MU, Tu_V_pct=100 * ti, Tu_W_pct=100 * tw, Ncrit_Mack=mack(tw),
                             Mack_validity=flag(tw), source="CFD (Case 5 TI) + hand calc"))
    T = pd.DataFrame(rows); T.to_csv(os.path.join(DAT, "R3_inflow_table.csv"), index=False)
    pd.set_option("display.width", 250); print(T.round(4).to_string())
    # rig length scale over the disc (C5-c-5p00 centre line, 1.5 m plane)
    P = pd.read_csv(ROOT + r"\results\course\Case5_inflow\inflow_profile.csv")
    d = P[(P.z_m > HUB_Z - R_TIP) & (P.z_m < HUB_Z + R_TIP)]
    ell = np.sqrt(d.k_m2_s2) / (0.09 ** 0.25 * d.omega_1_s)
    print("rig integral length scale over the disc (C5-c-5p00, 1.5 m, centre line): median %.4f m, range %.4f-%.4f m; "
          "fan-exit setting 0.05 m; chord at r 0.516 = %.4f m" % (ell.median(), ell.min(), ell.max(), np.interp(0.516, ST.r_m, ST.chord_mm) / 1000))
    print("CFD inlet length scale: l = sqrt(k0)/(C_mu^0.25 w0) = %.4f m" % (np.sqrt(k0) / (0.09 ** 0.25 * w0)))
    pd.DataFrame([dict(quantity="rig integral length scale at the rotor plane, disc, median", value_m=ell.median(), min_m=ell.min(),
                       max_m=ell.max(), source="CFD (Case 5 C5-c-5p00) + hand calc"),
                  dict(quantity="rig fan-exit length scale setting", value_m=0.05, source="assumed (Case 5)"),
                  dict(quantity="chord at r = 0.516 m", value_m=np.interp(0.516, ST.r_m, ST.chord_mm) / 1000, source="geometry"),
                  dict(quantity="CFD inlet length scale (Tu 0.5 %, ratio 5)", value_m=np.sqrt(k0) / (0.09 ** 0.25 * w0),
                       source="hand calc")]).to_csv(os.path.join(DAT, "R3_length_scales.csv"), index=False)

    fig, ax = plt.subplots(1, 2, figsize=hs.fs(14, 5.2))
    ax[0].plot(dec.z_m, dec.Tu_V_pct, "k-", lw=1.5, label="hand calc: SST freestream decay")
    for r0, ls in zip(RADII, ("-", "--", ":")):
        u = U[(U.run == "C1-1") & (U.r_m == r0)]
        ax[0].plot(u.z_m, u.Tu_V_pct, "o" + ls, color="#0072B2", ms=4, lw=0.8, label="CFD C1-1, r = %.3f m" % r0)
    ax[0].set_xlabel("z, m (inlet −2.52 m, rotor ≈ 0)"); ax[0].set_ylabel("Tu = √(2k/3)/V, %"); ax[0].grid(alpha=0.3)
    ax[0].legend(fontsize="small"); ax[0].set_title("CFD inflow (Cases 1 and 2): decay from the inlet")
    tu = np.logspace(-4.3, -1.0, 200)
    ax[1].semilogx(100 * tu, mack(tu), "k-", label="Mack: N = −8.43 − 2.4 ln Tu")
    ax[1].axvspan(0.07, 3.0, color="#009E73", alpha=0.08, label="validity ≈ 0.07–3 %")
    for _, rr in T.iterrows():
        col = "#0072B2" if rr.case.startswith("CFD") else "#D55E00"
        mk = {0.35: "o", 0.516: "s", 0.60: "^"}[rr.r_m]
        ax[1].plot(rr.Tu_W_pct, rr.Ncrit_Mack, mk, color=col, ms=6, mfc="none" if "hand" in rr.case or "20 %" in rr.case else col)
    ax[1].plot([], [], "o", color="#0072B2", label="CFD inflow (filled: Fluent; open: hand calc)")
    ax[1].plot([], [], "o", color="#D55E00", label="rig 3.32 m/s (filled: TI 10.4 %; open: 11.9 %)")
    ax[1].plot([], [], "ko", mfc="none", label="○ r 0.35 · □ r 0.516 · △ r 0.60")
    ax[1].set_xlabel("Tu relative to W, %"); ax[1].set_ylabel("N_crit (e^N)"); ax[1].grid(alpha=0.3, which="both"); ax[1].legend(fontsize="small")
    ax[1].set_title("Tu seen by the blade and Mack's N_crit")
    fig.suptitle("R3: inflow turbulence, CFD (Tu 0.5 % inlet) vs fan-wall rig (Case 5 TI at the rotor plane, TSR 7)")
    fig.text(0.99, 0.006, "CFD = Fluent export of C1-1 (coarse mesh, Ansys Student licence) and Case 5 TI (RANS, fan-exit TI assumed); "
             "hand calc = SST decay ODE, W geometric, Mack correlation", ha="right", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 0.95)); fig.savefig(os.path.join(FIG, "R3_inflow_turbulence.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
