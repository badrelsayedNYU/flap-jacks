r"""Review R6.1, R6.2, R6.4 and R4.4-R4.6 (7 Dec 2026 review): what the fan-wall rig can measure.

R6.1 rig table at TSR 7, V = 2.33 / 2.77 / 2.79 / 3.32 (/ 5.0 reference):
  rpm, 1P, Re at r = 0.35 / 0.516 / 0.60, available power 1/2 rho A V^3 (hand calc), BEM shaft power (flapjacks_bem copy in
  case1\bem_rerun, polars sd7062_re50k/70k.pol = XFOIL Ncrit 5; no Ncrit 1.2 polar exists because XFOIL is not installed,
  and below Re 50k the BEM clamps to the 50k polar: both flagged), flap gains (model from review_R4_plant, anchored to CFD
  at D7: x CFD/model, steady 0.0354/model, 1P collective 0.0457/model), root-moment swing for +-10 deg, and the controls lead's loop
  gain P x |G| at P = 11.85 and 30 deg/(N.m) (A9).
R6.2 azimuth-resolved quasi-steady BEM in the Case 5 inflow (read-only Fluent export of C5-a-hi and C5-b-hi, planes 1.5 m
  and 2.0 m from the straightener; scripts\review_R6_case5_export.py). Each element is solved with its local axial speed
  (annulus momentum, no dynamic inflow, no in-plane velocity, no tower); Omega at TSR 7 on the disc-mean speed; hub at
  y = 0, z = 0.90 m, psi = 0 blade up. Per-blade root M_oop (about r = 0.060 m) harmonics 1P / 2P / 3P.
R4.6 disturbance check: the controls lead's synthetic disturbance (1P 0.12 N.m, RMS 0.0865 N.m per blade, from the review; his package
  is missing) vs the CFD C1-1 mean M_oop per blade and the R6.2 rig 1P amplitude.
R6.4 4 x 4 wall: continuity hand calc from u_disc / Q_fan = 4.060 (m/s)/(m3/s) (Case 5, 3 x 3, 1.5 m); C5-d mesh cell count
  from case5\mesh\c5_4x4_meta.json (case5_make_mesh.py --grid 4; not solved).
Outputs: results\review\R6_rig\data\ R6_rig_table.csv, R6_azimuthal_bem.csv, R6_harmonics.csv, R4_rig_plant.csv,
         R4_disturbance_check.csv, R6_fan_4x4.csv;  figures\R6_azimuthal_moop.png, R6_inflow_maps.png
Usage : .venv\Scripts\python.exe scripts\review_R6_rig.py
"""
import json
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
from scipy.interpolate import LinearNDInterpolator  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, r"C:\FlapJacks_CFD\case1\bem_rerun")
import flapjacks_bem as fb  # noqa: E402
import review_R4_plant as rp  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
OUT = ROOT + r"\results\review\R6_rig"
FIG, DAT = OUT + r"\figures", OUT + r"\data"
RHO, NU, R0, ZHUB = 1.225, 1.5e-5, 0.060, 0.90
TSR = 7.0
CTRL = dict(dist_1P=0.12, dist_rms=0.0865, P_nom=11.85, P_hi=30.0)      # review C8 / R4.6 / R6.1 (controls SIL, via the review)
CFD = dict(steady=0.0354, oneP=0.0457, Moop_C1_1=2.1284)                 # CFD (Case 1 mean slope, C2-2, C1-1 M_oop)


def setup():
    r, c, tw, R, Rhub = fb.read_blade(ROOT + r"\case1\bem_rerun\FlapJacks_blade_stations_from_qpr.csv", None, 0.130)
    AR = min((R - Rhub) / np.mean(c), 50.0); cdmax = 1.11 + 0.018 * AR
    ps = []
    for p in ("sd7062_re50k.pol", "sd7062_re70k.pol"):
        a, cl, cd, Re = fb.read_polar(ROOT + r"\case1\bem_rerun\\" + p)
        ps.append(fb.Polar360(a, cl, cd, Re, cdmax, p))
    return r, c, tw, R, Rhub, fb.PolarSet(ps)


def disc_elements(R, Rhub, n=40):
    e = Rhub + (R - Rhub) * np.sin(np.linspace(0, np.pi / 2, n + 1))
    return 0.5 * (e[1:] + e[:-1]), np.diff(e)


def element(rr, cc, th, V, Om, R, Rhub, pset):
    Re = math.hypot(V, Om * rr) * cc / NU
    s = None
    for _ in range(6):
        s = fb.solve_element(rr, cc, th, V, Om, 3, R, Rhub, pset, Re, True, True)
        if s is None:
            return None
        Wl = math.hypot(V * (1 - s["a"]), Om * rr * (1 + s["ap"])); Re_n = Wl * cc / NU
        if abs(Re_n - Re) / Re < 0.005:
            break
        Re = Re_n
    s["W"] = Wl; s["Re"] = Re
    return s


def main():
    os.makedirs(FIG, exist_ok=True); os.makedirs(DAT, exist_ok=True)
    r, c, tw, R, Rhub, pset = setup()
    A = np.pi * R ** 2
    # model anchoring at D7 (R4)
    P7 = rp.Plant()
    k_st = CFD["steady"] / abs(P7.col(1e-6)); k_1p = CFD["oneP"] / abs(P7.col(P7.Om / 2 / np.pi))
    D = 1.0   # Plant.col / Plant.cyc already return N.m per deg (review_R4_plant)
    rows, plant_rows = [], []
    for V in (2.33, 2.77, 2.79, 3.32, 5.0):
        res = fb.run_rotor(r, c, tw, R, Rhub, pset, V, TSR, 0.0, 3, RHO, NU, 60, True, True)
        Om = TSR * V / R
        pl = rp.Plant(V=V, Re_flap=50000 if V < 4.5 else 70000)
        f1 = Om / 2 / np.pi
        st = abs(pl.col(1e-6)) / D * k_st; c1 = abs(pl.col(f1)) / D * k_1p; y1 = abs(pl.cyc(f1)) / D * k_1p
        row = dict(V_m_s=V, rpm=Om * 30 / np.pi, f1P_Hz=f1,
                   Re_r350=RHO * math.hypot(V, Om * 0.35) * np.interp(0.35, r, c) / 1.8375e-5,
                   Re_r516=RHO * math.hypot(V, Om * 0.516) * np.interp(0.516, r, c) / 1.8375e-5,
                   Re_r600=RHO * math.hypot(V, Om * 0.60) * np.interp(0.60, r, c) / 1.8375e-5,
                   P_avail_W=0.5 * RHO * A * V ** 3, P_BEM_W=res["P"], Cp_BEM=res["Cp"], T_BEM_N=res["T"],
                   gain_steady_Nm_deg=st, gain_1P_col_Nm_deg=c1, gain_1P_cyc_Nm_deg=y1,
                   swing_pm10_1P_col_Nm=10 * c1, swing_pm10_1P_cyc_Nm=10 * y1,
                   loop_P11p85_col=CTRL["P_nom"] * c1, loop_P11p85_cyc=CTRL["P_nom"] * y1,
                   loop_P30_col=CTRL["P_hi"] * c1, loop_P30_cyc=CTRL["P_hi"] * y1,
                   hand_calc_steady_A4=0.0354 * (V / 5) ** 2, hand_calc_1P_A4=0.0457 * (V / 5) ** 2,
                   polar_note="Ncrit 5 polars; Re < 50k clamped to the 50k polar" if V < 4.5 else "Ncrit 5 polars",
                   source="hand calc (rpm, Re, P_avail); BEM (P, Cp, T); model anchored to CFD at D7 (gains)")
        rows.append(row)
        plant_rows.append(dict(V_m_s=V, f1P_Hz=f1, tau0_s=pl.tau0, tau1_s=pl.tau1,
                               col_steady_model=abs(pl.col(1e-6)) / D, col_1P_model=abs(pl.col(f1)) / D,
                               cyc_1P_model=abs(pl.cyc(f1)) / D, col_1P_phase=np.degrees(np.angle(pl.col(f1))),
                               cyc_1P_phase=np.degrees(np.angle(pl.cyc(f1))), anchor_steady=k_st, anchor_1P=k_1p,
                               col_steady_anchored=st, col_1P_anchored=c1, cyc_1P_anchored=y1, source="model"))
    T = pd.DataFrame(rows); T.to_csv(os.path.join(DAT, "R6_rig_table.csv"), index=False)
    pd.DataFrame(plant_rows).to_csv(os.path.join(DAT, "R4_rig_plant.csv"), index=False)
    pd.set_option("display.width", 250); print(T.drop(columns=["source", "polar_note"]).round(4).T.to_string())

    # ---- R6.2 azimuthal BEM in the Case 5 planes
    rm, dr = disc_elements(R, Rhub)
    cm = np.interp(rm, r, c); thm = np.radians(np.interp(rm, r, tw))
    psis = np.radians(np.arange(0, 360, 5))
    az, harm = [], []
    maps = {}
    for run in ("C5-a-hi", "C5-b-hi"):
        for xp, lab in ((1600, "1.5 m"), (2100, "2.0 m")):
            d = pd.read_csv(os.path.join(DAT, "fluent", "%s_x%04d.csv" % (run, xp)), skipinitialspace=True)
            d.columns = [x.strip() for x in d.columns]
            near = d[(d["y-coordinate"].abs() < 0.9) & ((d["z-coordinate"] - ZHUB).abs() < 0.9)]
            f = LinearNDInterpolator(near[["y-coordinate", "z-coordinate"]].values, near["x-velocity"].values)
            maps[(run, lab)] = near
            Y = rm[None, :] * np.sin(psis[:, None]); Z = ZHUB + rm[None, :] * np.cos(psis[:, None])
            U = f(Y, Z)
            w = rm * dr
            Vdisc = float(np.sum(U * w[None, :]) / (len(psis) * np.sum(w)))
            Om = TSR * Vdisc / R
            M = np.zeros(len(psis)); Q = np.zeros(len(psis)); Muni = 0.0
            for i in range(len(psis)):
                for j in range(len(rm)):
                    s = element(rm[j], cm[j], thm[j], float(U[i, j]), Om, R, Rhub, pset)
                    if s is None:
                        continue
                    q = 0.5 * RHO * s["W"] ** 2 * cm[j]
                    M[i] += q * s["cn"] * dr[j] * (rm[j] - R0); Q[i] += q * s["ct"] * rm[j] * dr[j]
            for j in range(len(rm)):
                s = element(rm[j], cm[j], thm[j], Vdisc, Om, R, Rhub, pset)
                Muni += 0.5 * RHO * s["W"] ** 2 * cm[j] * s["cn"] * dr[j] * (rm[j] - R0)
            F = np.fft.rfft(M) / len(M)
            h = dict(run=run, plane=lab, V_disc_m_s=Vdisc, rpm=Om * 30 / np.pi, Moop_mean_Nm=M.mean(), Moop_uniform_Nm=Muni,
                     Moop_1P_amp_Nm=2 * abs(F[1]), Moop_2P_amp_Nm=2 * abs(F[2]), Moop_3P_amp_Nm=2 * abs(F[3]), Moop_4P_amp_Nm=2 * abs(F[4]),
                     Moop_1P_phase_deg=np.degrees(np.angle(F[1])), Moop_peak_to_peak_Nm=M.max() - M.min(),
                     U_min_on_disc=float(np.nanmin(U)), U_max_on_disc=float(np.nanmax(U)),
                     source="BEM (quasi-steady, azimuth-resolved) in CFD Case 5 inflow")
            harm.append(h)
            for i in range(len(psis)):
                az.append(dict(run=run, plane=lab, psi_deg=np.degrees(psis[i]), Moop_Nm=M[i], Q_blade_Nm=Q[i]))
            print("%s %s: Vdisc %.3f  M mean %.4f (uniform %.4f)  1P %.4f  2P %.4f  3P %.4f  4P %.4f N.m" % (
                run, lab, Vdisc, M.mean(), Muni, h["Moop_1P_amp_Nm"], h["Moop_2P_amp_Nm"], h["Moop_3P_amp_Nm"], h["Moop_4P_amp_Nm"]))
    H = pd.DataFrame(harm); H.to_csv(os.path.join(DAT, "R6_harmonics.csv"), index=False)
    Az = pd.DataFrame(az); Az.to_csv(os.path.join(DAT, "R6_azimuthal_bem.csv"), index=False)

    # ---- R4.6 disturbance check
    b15 = H[(H.run == "C5-b-hi") & (H.plane == "1.5 m")].iloc[0]
    rig = T[T.V_m_s == 3.32].iloc[0]
    dist = pd.DataFrame([
        dict(item="The controls lead 1P disturbance amplitude / CFD C1-1 mean M_oop per blade (D7)", value=CTRL["dist_1P"] / CFD["Moop_C1_1"],
             source="controls SIL (via review) / CFD"),
        dict(item="The controls lead fluctuation RMS / CFD C1-1 mean M_oop", value=CTRL["dist_rms"] / CFD["Moop_C1_1"], source="controls SIL (via review) / CFD"),
        dict(item="rig 1P M_oop amplitude, C5-b-hi 1.5 m (N.m)", value=b15.Moop_1P_amp_Nm, source="BEM in CFD inflow"),
        dict(item="The controls lead 1P disturbance / rig 1P amplitude", value=CTRL["dist_1P"] / b15.Moop_1P_amp_Nm, source="ratio"),
        dict(item="rig flap authority, +-10 deg collective 1P (N.m)", value=rig.swing_pm10_1P_col_Nm, source="model anchored to CFD"),
        dict(item="rig flap authority, +-10 deg cyclic 1P (N.m)", value=rig.swing_pm10_1P_cyc_Nm, source="model anchored to CFD"),
        dict(item="rig 1P amplitude / cyclic flap authority at +-10 deg", value=b15.Moop_1P_amp_Nm / rig.swing_pm10_1P_cyc_Nm, source="ratio"),
        dict(item="rig mean M_oop per blade, C5-b-hi 1.5 m (N.m)", value=b15.Moop_mean_Nm, source="BEM in CFD inflow"),
    ])
    dist.to_csv(os.path.join(DAT, "R4_disturbance_check.csv"), index=False); print(dist.round(4).to_string())

    # ---- R6.4 4x4 wall, hand calc + mesh
    k = 4.060
    m4 = json.load(open(ROOT + r"\case5\mesh\c5_4x4_meta.json")); m3 = json.load(open(ROOT + r"\case5\mesh\c5_3x3_meta.json"))
    fan = []
    for nm, cfm in (("standard, C5-a-hi point", 1448.1), ("high-velocity, C5-b-hi point", 1730.4), ("high-velocity free-air rating", 2390.0)):
        Qf = cfm * 0.000471947
        fan.append(dict(fan=nm, CFM_per_fan=cfm, u_disc_3x3_m_s=k * Qf,
                        u_disc_4x4_continuity_m_s=k * Qf,
                        note="same per-fan flow -> same jet velocity; 4x4 wall area 16/9 of 3x3, so continuity gives the same "
                             "disc speed; the gain is a wider merged core, not speed (hand calc)", source="hand calc"))
    fan.append(dict(fan="needed for 5.0 m/s", CFM_per_fan=5.0 / k / 0.000471947, u_disc_3x3_m_s=5.0, u_disc_4x4_continuity_m_s=5.0,
                    note="per fan, either layout (hand calc); Case 5 CFD gives 2609 CFM at 36 Pa", source="hand calc"))
    fan.append(dict(fan="C5-d mesh (4x4, case5_make_mesh.py --grid 4)", CFM_per_fan=np.nan, u_disc_3x3_m_s=np.nan,
                    u_disc_4x4_continuity_m_s=np.nan,
                    note="cells %d (3x3: %d); Student cap 1,048,576 -> %.0f %% of cap; wall %.2f x %.2f m sits on the floor "
                         "(centre z %.3f m vs hub 0.90 m); the hub axis falls on the housing-frame cross between 4 fans"
                         % (m4["summary"]["cells"], m3["summary"]["cells"], 100 * m4["summary"]["cells"] / 1048576,
                            m4["wall"]["W"], m4["wall"]["H"], (m4["wall"]["z0"] + m4["wall"]["z1"]) / 2), source="mesh meta"))
    pd.DataFrame(fan).to_csv(os.path.join(DAT, "R6_fan_4x4.csv"), index=False)
    print(pd.DataFrame(fan).drop(columns=["note"]).round(3).to_string())

    # ---- figures
    fig, ax = plt.subplots(1, 2, figsize=hs.fs(14, 5))
    for (run, lab), ls in zip([(a, b) for a in ("C5-a-hi", "C5-b-hi") for b in ("1.5 m", "2.0 m")], ("-", "--", "-", "--")):
        z = Az[(Az.run == run) & (Az.plane == lab)]
        col = "#0072B2" if run == "C5-a-hi" else "#D55E00"
        ax[0].plot(z.psi_deg, z.Moop_Nm, ls, color=col, label="%s, %s" % (run, lab))
    ax[0].set_xlabel("blade azimuth ψ, deg (0 = up)"); ax[0].set_ylabel("root M_oop, 1 blade, N·m"); ax[0].grid(alpha=0.3); ax[0].legend(fontsize="small")
    ax[0].set_title("BEM (quasi-steady) in the CFD\nfan-wall inflow, TSR 7")
    x = np.arange(len(H)); w = 0.2
    for k_, (col_, lab) in enumerate((("Moop_1P_amp_Nm", "1P"), ("Moop_2P_amp_Nm", "2P"), ("Moop_3P_amp_Nm", "3P"), ("Moop_4P_amp_Nm", "4P"))):
        ax[1].bar(x + (k_ - 1.5) * w, H[col_], w, label=lab)
    ax[1].axhline(rig.swing_pm10_1P_cyc_Nm, color="k", ls="--", lw=1, label="flap ±10° cyclic at 3.32 m/s (model, CFD-anchored)")
    ax[1].axhline(CTRL["dist_1P"], color="#7f7f7f", ls=":", lw=1.2, label="Controls SIL 1P disturbance 0.12 N·m")
    ax[1].set_xticks(x); ax[1].set_xticklabels([a + "\n" + b for a, b in zip(H.run, H.plane)], fontsize="small")
    ax[1].set_ylabel("harmonic amplitude, N·m"); ax[1].grid(alpha=0.3, axis="y"); ax[1].legend(fontsize="small", loc="upper left", bbox_to_anchor=(1.01, 1.0))
    ax[1].set_title("per-blade root-moment harmonics\nvs flap authority")
    fig.suptitle("R6.2: rig loads from the non-uniform fan-wall inflow (Case 5 planes, read-only Fluent export)")
    fig.text(0.99, 0.006, "BEM: quasi-steady, local annulus momentum, Ncrit-5 polars clamped at Re 50k; inflow: CFD Case 5 "
             "(coarse mesh, Ansys Student licence, fan curves assumed)", ha="right", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 0.95)); fig.savefig(os.path.join(FIG, "R6_azimuthal_moop.png"), dpi=300); plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=hs.fs(12, 5.4))
    for a, run in zip(ax, ("C5-a-hi", "C5-b-hi")):
        m = maps[(run, "1.5 m")]
        tc = a.tricontourf(m["y-coordinate"], m["z-coordinate"], m["x-velocity"], 30, cmap="magma")
        a.add_patch(plt.Circle((0, ZHUB), R, fill=False, color="w", lw=1.2)); a.add_patch(plt.Circle((0, ZHUB), Rhub, fill=False, color="w", lw=0.8))
        a.set_aspect("equal"); a.set_xlabel("y, m"); a.set_ylabel("z, m"); a.set_title("%s, 1.5 m plane" % run)
        fig.colorbar(tc, ax=a, shrink=0.8, label="axial u, m/s")
    fig.suptitle("R6.2: axial velocity at the rotor plane (CFD Case 5, read-only export); circle = rotor disc")
    fig.text(0.01, 0.006, "CFD Case 5 · coarse mesh, Ansys Student licence · fan curves, straightener and screen assumed",
             ha="left", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.05, 1, 0.95)); fig.subplots_adjust(bottom=0.13); fig.savefig(os.path.join(FIG, "R6_inflow_maps.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
