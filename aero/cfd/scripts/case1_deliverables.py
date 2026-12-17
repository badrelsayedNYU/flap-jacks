r"""Case 1 deliverables (plots + data) per docs\DELIVERABLES_Case1.md, from the saved blade-face exports and run
histories. Screenshots (Fluent graphics) are made separately.

Runs: C1-1 = C1-1-M2 (D7 baseline on the 254k mesh, the mesh all variants use; checkpoint 4 option 1),
      C1-2 flap +10, C1-3 flap -10, C1-4 pitch +1.5 (all D7), C1-5 R7 (600 rpm, 5.655 m/s) flap +10;
      mesh trend C1-1-M1 / M2 / M3.
Every value is labelled CFD, BEM, XFOIL, hand calc or assumed. Every figure carries the course-track footnote.

Usage : python scripts\case1_deliverables.py
Output: results\course\Case1_steady_rotor\figures\*.png, data\*.csv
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
import blade_geometry as bg  # noqa: E402
import post_case1 as pc  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
OUT = ROOT + r"\results\course\Case1_steady_rotor"
FIG, DAT = OUT + r"\figures", OUT + r"\data"
BEMD = ROOT + r"\case1\bem_rerun"
RHO = 1.225
NOTE = ("coarse mesh, Ansys Student licence · uniform axial inflow, no tilt/shear · hinge cove and flap-end gaps "
        "sealed (course-track deviation)")

RUNS = {  # name used in deliverables -> run folder, conditions
    "C1-1": dict(folder="C1-1-M2", flap=0.0, pitch=0.0, V=5.0, rpm=530.5, label="D7 baseline"),
    "C1-2": dict(folder="C1-2", flap=10.0, pitch=0.0, V=5.0, rpm=530.5, label="D7 flap +10°"),
    "C1-3": dict(folder="C1-3", flap=-10.0, pitch=0.0, V=5.0, rpm=530.5, label="D7 flap −10°"),
    "C1-4": dict(folder="C1-4", flap=0.0, pitch=1.5, V=5.0, rpm=530.5, label="D7 pitch +1.5°"),
    "C1-5": dict(folder="C1-5", flap=10.0, pitch=0.0, V=5.655, rpm=600.0, label="R7 flap +10°"),
}
MESH = {"M1": "C1-1-M1", "M2": "C1-1-M2", "M3": "C1-1-M3"}
# Cell counts as Fluent reads them ("N cells, 1 cell zone" in each run's transcript, case1\logs\case1_*.trn).
# The meshing script's own count (run info "cells") was an estimate parsed from the mesher log and is ~9 % low.
SOLVER_CELLS = {"C1-1-M1": 158469, "C1-1-M2": 278044, "C1-1-M3": 453646, "C1-2": 264147, "C1-3": 270795,
                "C1-4": 270564, "C1-5": 264147}
BEM_SPAN = {  # BEM spanwise reference per run (flap runs: BEM has no flap -> flap-0 reference, labelled so)
    "C1-1": "bem_V5_p0_hub130_span_TSR7.csv", "C1-2": "bem_V5_p0_hub130_span_TSR7.csv",
    "C1-3": "bem_V5_p0_hub130_span_TSR7.csv", "C1-4": "bem_V5_p1p5_span_TSR7.csv",
    "C1-5": "bem_V5p655_p0_span_TSR7.csv"}


def foot(fig):
    fig.text(0.99, 0.008, NOTE, ha="right", fontsize="x-small", style="italic")


def save(fig, name):
    foot(fig); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(FIG, name), dpi=300); plt.close(fig)


def hist(folder, n=500):
    d = json.load(open(os.path.join(pc.DATA, folder, "run.json")))
    h = pd.DataFrame(d["hist"]); last = h[h.iter > h.iter.max() - n]
    return d, h, last


def bem_sweep_tsr7(f):
    s = pd.read_csv(os.path.join(BEMD, f)); return s.iloc[(s.TSR - 7).abs().argmin()]


def bem_span(f, V, rpm):
    b = pd.read_csv(os.path.join(BEMD, f)); b = b[b.r_m >= 0.13]
    om = rpm * 2 * np.pi / 60; r = b.r_m.values; c = b.chord_mm.values / 1000
    ua, ut = V * (1 - b.a.values), om * r * (1 + b.a_prime.values)
    q = 0.5 * RHO * (ua ** 2 + ut ** 2); phi = np.arctan2(ua, ut)
    return pd.DataFrame(dict(r_m=r, Fn_BEM=q * c * (b.Cl * np.cos(phi) + b.Cd * np.sin(phi)),
                             Ft_BEM=q * c * (b.Cl * np.sin(phi) - b.Cd * np.cos(phi))))


def face_analysis(folder, info, pitch):
    """Blade loads from the face export: rotor totals, root moments, hinge moment, torsion, spanwise, section Cp."""
    df = pc.load(folder)
    X = df[["x-coordinate", "y-coordinate", "z-coordinate"]].values
    A = df[["x-face-area", "y-face-area", "z-face-area"]].values
    s = (X - pc.P0) @ pc.E_S
    a_sign = -1.0 if np.sum(((X - (pc.P0 + s[:, None] * pc.E_S)) * A).sum(1)) < 0 else 1.0
    X, A, Am, Fp, Fv = pc.forces(df, a_sign)
    F = Fp + Fv
    wind = info.get("wind", 1); om = info["rpm"] * 2 * np.pi / 60
    Q = 3 * pc.moment_about_axis(X, F, np.zeros(3), np.array([0, 0, 1.0])); T = 3 * F.sum(0)[2] * wind
    Pr = pc.P0 + pc.R_ROOT_MOM * pc.E_S
    M = np.cross(X - Pr, F).sum(0)
    g = bg.R3; e_s = pc.E_S
    e_x = np.array([1.0, 0, 0]); e_n = np.cross(e_x, e_s); e_n /= np.linalg.norm(e_n); e_x = np.cross(e_s, e_n)
    # out-of-plane (flapwise) root moment about +x: thrust (+z) acting at +y gives (y, 0, 0) x (0, 0, Fz) = +y*Fz
    # about +x, i.e. positive = blade bent downwind (post_case1.py used -x, which gave the opposite sign)
    roots = dict(M_oop_Nm=float(M @ np.array([1.0, 0, 0])), M_ip_Nm=float(M @ np.array([0, 0, 1.0])),
                 M_pitchframe_x_Nm=float(M @ e_x), M_pitchframe_n_Nm=float(M @ e_n), M_pitch_Nm=float(M @ e_s))
    # local section frame -> x/c (for the flap faces and the section Cp)
    st = pd.read_csv(bg.INP + r"\FlapJacks_blade_stations_from_qpr.csv")
    c = np.interp(s, st.r_m, st.chord_mm) / 1000
    th = np.radians(np.interp(s, st.r_m, st.twist_deg) + pitch)
    d = np.cos(th)[:, None] * e_x + np.sin(th)[:, None] * e_n
    m = -np.sin(th)[:, None] * e_x + np.cos(th)[:, None] * e_n
    rel = X - pc.P0 - s[:, None] * e_s
    xc = (rel * d).sum(1) / c + g["xc_pitch"]; yc = (rel * m).sum(1) / c
    # hinge moment: faces aft of the hinge (x/c >= 0.794) between the flap ends, about the R3 hinge axis
    hd = pc.HINGE_DIR / np.linalg.norm(pc.HINGE_DIR)
    flap = (s >= g["flap_in"]) & (s <= g["flap_out"]) & (xc >= g["xc_hinge"])
    Mh = float((np.cross(X[flap] - pc.HINGE_PT, F[flap]).sum(0)) @ hd)
    # torsion about the pitch axis: internal torque at station s0 = moment of everything outboard of s0
    mp = np.cross(X - pc.P0, F) @ e_s
    order = np.argsort(-s); cum = np.cumsum(mp[order])
    tors_s = s[order]; ipk = np.argmax(np.abs(cum))
    tors = dict(hinge_moment_Nm=Mh, torsion_root_Nm=float(cum[-1]), peak_torsion_Nm=float(cum[ipk]),
                peak_torsion_r_m=float(tors_s[ipk]), n_flap_faces=int(flap.sum()))
    # spanwise loads (same binning as post_case1)
    edges = np.linspace(0.130, 0.629, 26); rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = (s >= lo) & (s < hi); f = F[k].sum(0) / (hi - lo); rc = 0.5 * (lo + hi)
        W2 = info["V"] ** 2 + (om * rc) ** 2; cc = np.interp(rc, st.r_m, st.chord_mm) / 1000
        rows.append(dict(r_m=rc, Fn_N_per_m=f[2] * wind, Ft_N_per_m=-f[0], Cn=f[2] * wind / (0.5 * RHO * W2 * cc),
                         Ct_local=-f[0] / (0.5 * RHO * W2 * cc)))
    span = pd.DataFrame(rows)
    # section Cp at 5 radii (p / (0.5 rho W^2), W = sqrt(V^2 + (omega r)^2), no induction: geometric reference)
    secs = {}
    for r0 in (0.25, 0.35, 0.45, 0.516, 0.60):
        k = np.abs(s - r0) < 0.004
        W2 = info["V"] ** 2 + (om * r0) ** 2
        cp = df["pressure"].values[k] / (0.5 * RHO * W2)
        # upper (suction, +Z side = +m) / lower by the outward normal's component along m
        nm = ((a_sign * A[k] / Am[k, None]) * m[k]).sum(1)
        up = nm > 0
        bins = np.linspace(0, 1, 41); xm = 0.5 * (bins[1:] + bins[:-1]); cu, cl = [], []
        for lo, hi in zip(bins[:-1], bins[1:]):
            iu = up & (xc[k] >= lo) & (xc[k] < hi); il = ~up & (xc[k] >= lo) & (xc[k] < hi)
            cu.append(cp[iu].mean() if iu.any() else np.nan); cl.append(cp[il].mean() if il.any() else np.nan)
        # name the sides by their pressure (suction side = lower mean Cp), not by the normal's sign: the
        # face-normal test above came out inverted on the first check (6 Dec), the pressure test is unambiguous
        if np.nanmean(cu) > np.nanmean(cl):
            cu, cl = cl, cu
        secs[r0] = pd.DataFrame(dict(x_over_c=xm, Cp_upper=cu, Cp_lower=cl))
    return dict(Q=Q, T=T, Pw=Q * om, roots=roots, tors=tors, span=span, secs=secs,
                yplus_max=float(df["y-plus"].max()), yplus_mean=float(df["y-plus"].mean()))


def main():
    os.makedirs(FIG, exist_ok=True); os.makedirs(DAT, exist_ok=True)
    A_REF = pc.A_REF
    res, integ, rootrows, torsrows = {}, [], [], []
    for name, r in {**RUNS, **{"mesh-" + k: dict(folder=v, flap=0.0, pitch=0.0, V=5.0, rpm=530.5, label=k)
                                for k, v in MESH.items()}}.items():
        info, h, last = hist(r["folder"])
        fa = face_analysis(r["folder"], info, r["pitch"])
        om = r["rpm"] * 2 * np.pi / 60
        Qm, Tm = last.torque_Nm.mean(), last.thrust_N.mean()
        # monitor (Fluent report, mean of last 500 it) = integrated values; face export = final iteration
        row = dict(run=name if not name.startswith("mesh-") else r["folder"], folder=r["folder"], V_m_s=r["V"],
                   rpm=r["rpm"], TSR=om * pc.R_TIP / r["V"], pitch_deg=r["pitch"], flap_deg=r["flap"],
                   cells=SOLVER_CELLS.get(r["folder"], info.get("cells")), iters=int(h.iter.max()), torque_Nm=Qm, thrust_N=Tm, power_W=Qm * om,
                   Cp=Qm * om / (0.5 * RHO * r["V"] ** 3 * A_REF), Ct=Tm / (0.5 * RHO * r["V"] ** 2 * A_REF),
                   Cq=Qm / (0.5 * RHO * r["V"] ** 2 * A_REF * pc.R_TIP),
                   torque_band_last500_pct=100 * (last.torque_Nm.max() - last.torque_Nm.min()) / Qm,
                   torque_faces_final_Nm=fa["Q"], thrust_faces_final_N=fa["T"],
                   yplus_max=fa["yplus_max"], yplus_mean=fa["yplus_mean"], source="CFD")
        integ.append(row); res[name] = dict(row=row, fa=fa, hist=h, r=r)
        rootrows.append(dict(run=row["run"], blade=1, **fa["roots"]))
        torsrows.append(dict(run=row["run"], **fa["tors"]))
    I = pd.DataFrame(integ); I.to_csv(os.path.join(DAT, "C1_integrated.csv"), index=False)
    pd.DataFrame(rootrows).to_csv(os.path.join(DAT, "C1_root_moments.csv"), index=False)
    pd.DataFrame(torsrows).to_csv(os.path.join(DAT, "C1_hinge_torsion.csv"), index=False)
    print(I[["run", "cells", "iters", "torque_Nm", "thrust_N", "Cp", "Ct", "torque_band_last500_pct", "yplus_max"]].round(4).to_string())
    print(pd.DataFrame(rootrows).round(4).to_string()); print(pd.DataFrame(torsrows).round(5).to_string())

    # spanwise + section Cp data, per deliverable run
    for name in RUNS:
        fa = res[name]["fa"]; r = RUNS[name]
        b = bem_span(BEM_SPAN[name], r["V"], r["rpm"])
        sp = fa["span"].copy()
        sp["Fn_BEM_N_per_m"] = np.interp(sp.r_m, b.r_m, b.Fn_BEM); sp["Ft_BEM_N_per_m"] = np.interp(sp.r_m, b.r_m, b.Ft_BEM)
        sp["BEM_case"] = BEM_SPAN[name].replace("_span_TSR7.csv", "") + (" (flap 0, BEM has no flap)" if r["flap"] else "")
        sp.to_csv(os.path.join(DAT, "C1_spanwise_%s.csv" % name), index=False)
        for r0, t in fa["secs"].items():
            t.to_csv(os.path.join(DAT, "C1_surface_cp_%s_r%03d.csv" % (name, round(r0 * 1000))), index=False)

    # mesh trend
    mt = pd.DataFrame([dict(mesh=k, cells=res["mesh-" + k]["row"]["cells"], torque_Nm=res["mesh-" + k]["row"]["torque_Nm"],
                            thrust_N=res["mesh-" + k]["row"]["thrust_N"], M_oop_Nm=res["mesh-" + k]["fa"]["roots"]["M_oop_Nm"],
                            yplus_max=res["mesh-" + k]["row"]["yplus_max"]) for k in MESH])
    mt.to_csv(os.path.join(DAT, "C1_mesh_trend.csv"), index=False)
    fig, ax = plt.subplots(1, 3, figsize=hs.fs(13, 4.2))
    for a, (col, lab) in zip(ax, (("torque_Nm", "rotor torque (N·m)"), ("thrust_N", "rotor thrust (N)"),
                                  ("M_oop_Nm", "root out-of-plane moment, 1 blade (N·m)"))):
        a.plot(mt.cells / 1e3, mt[col], "o-", color="#0072B2", label="CFD")
        for x, y, k in zip(mt.cells / 1e3, mt[col], mt.mesh):
            a.annotate(k, (x, y), xytext=(5, 5), textcoords="offset points")
        a.set_xlabel("cells (thousands)"); a.set_ylabel(lab); a.grid(alpha=0.3); a.legend(fontsize="small"); a.margins(x=0.08, y=0.15)
    fig.suptitle("Mesh sensitivity trend, D7 (TSR 7), flap 0°: sensitivity trend, not a converged GCI")
    save(fig, "C1_mesh_trend.png")

    # convergence per run (torque and thrust monitors; residual histories were not recorded by the driver)
    for name, R in list(res.items()):
        h = R["hist"]; nm = R["row"]["run"]
        fig, ax = plt.subplots(1, 2, figsize=hs.fs(11, 4))
        for a, col, lab in ((ax[0], "torque_Nm", "rotor torque (N·m), CFD"), (ax[1], "thrust_N", "rotor thrust (N), CFD")):
            a.plot(h.iter, h[col], color="#0072B2")
            last = h[h.iter > h.iter.max() - 500]; mu = last[col].mean()
            a.axhspan(0.995 * mu, 1.005 * mu, color="#009E73", alpha=0.15, label="±0.5 % of the last-500-it mean")
            a.set_xlabel("iteration"); a.set_ylabel(lab); a.grid(alpha=0.3); a.legend(fontsize="small")
            lo = np.nanpercentile(h[col][h.iter > 300], 1); hi = np.nanpercentile(h[col][h.iter > 300], 99)
            a.set_ylim(lo - 0.1 * abs(hi - lo), hi + 0.1 * abs(hi - lo))
        fig.suptitle("%s (%s): monitor convergence; last-500-it torque band %.1f %%" % (nm, R["r"]["label"], R["row"]["torque_band_last500_pct"]))
        save(fig, "C1_convergence_%s.png" % nm)

    # Cp, Ct vs BEM
    b_or = pd.read_csv(ROOT + r"\inputs\bem_sweep.csv"); b_or = b_or.iloc[(b_or.TSR - 7).abs().argmin()]
    bem = dict(orig=b_or, rerun=bem_sweep_tsr7("bem_V5_p0_hub130_sweep.csv"), rerun_nohub=bem_sweep_tsr7("bem_V5_p0_sweep.csv"),
               p1p5=bem_sweep_tsr7("bem_V5_p1p5_sweep.csv"), R7=bem_sweep_tsr7("bem_V5p655_p0_sweep.csv"))
    pd.DataFrame([dict(case="original (5.7 m/s, 1.2 kg/m³; inputs\\bem_sweep.csv)", **bem["orig"].to_dict()),
                  dict(case="rerun D7 (5 m/s, 1.225, hub 0.130 m = CFD blade root)", **bem["rerun"].to_dict()),
                  dict(case="rerun D7 (5 m/s, 1.225, table hub)", **bem["rerun_nohub"].to_dict()),
                  dict(case="rerun D7 pitch +1.5 (5 m/s, 1.225, table hub)", **bem["p1p5"].to_dict()),
                  dict(case="rerun R7 (5.655 m/s, 600 rpm, 1.225)", **bem["R7"].to_dict())]
                 ).assign(source="BEM").to_csv(os.path.join(DAT, "C1_bem_reference.csv"), index=False)
    fig, ax = plt.subplots(1, 2, figsize=hs.fs(11, 4.4))
    labs = ["M1", "M2 (=C1-1)", "M3", "C1-4\npitch +1.5", "C1-5\nR7 flap +10"]
    keys = ["mesh-M1", "mesh-M2", "mesh-M3", "C1-4", "C1-5"]
    for a, q in zip(ax, ("Cp", "Ct")):
        x = np.arange(len(keys))
        a.bar(x, [res[k]["row"][q] for k in keys], color="#0072B2", label="%s (CFD)" % q)
        a.axhline(bem["orig"][q], color="k", ls=":", label="BEM original (5.7 m/s, 1.2) = %.3f" % bem["orig"][q])
        a.axhline(bem["rerun"][q], color="#D55E00", ls="--", label="BEM rerun D7 (5 m/s, 1.225) = %.3f" % bem["rerun"][q])
        if q == "Ct":
            a.axhspan(0.692, 0.846, color="#E69F00", alpha=0.15, label="NREL Ct band 0.692–0.846")
        else:
            a.axhline(0.30, color="#009E73", ls="-.", label="target Cp ≥ 0.30")
        a.set_xticks(x); a.set_xticklabels(labs, fontsize="small"); a.set_ylabel(q); a.grid(alpha=0.3, axis="y")
        a.set_ylim(0, a.get_ylim()[1] * 1.55)  # headroom so the legend sits above the bars
        a.legend(fontsize="x-small", loc="upper center"); a.set_title("%s at TSR 7: CFD vs BEM" % q)
    save(fig, "C1_cp_ct_vs_bem.png")

    # spanwise per run, and the flap overlay
    for name in RUNS:
        sp = pd.read_csv(os.path.join(DAT, "C1_spanwise_%s.csv" % name))
        fig, ax = plt.subplots(1, 2, figsize=hs.fs(11, 4.4))
        for a, cf, cb, lab in ((ax[0], "Fn_N_per_m", "Fn_BEM_N_per_m", "normal force (N/m, thrust direction)"),
                               (ax[1], "Ft_N_per_m", "Ft_BEM_N_per_m", "tangential force (N/m, + = driving)")):
            a.plot(sp.r_m, sp[cf], "o-", ms=3, color="#0072B2", label="CFD %s" % name)
            a.plot(sp.r_m, sp[cb], "k--", label="BEM" + (" (flap 0°)" if RUNS[name]["flap"] else ""))
            a.axvspan(0.460, 0.572, color="#E69F00", alpha=0.12, label="flap span")
            a.set_xlabel("r (m)"); a.set_ylabel(lab); a.grid(alpha=0.3); a.legend(fontsize="small")
        fig.suptitle("Spanwise loads per blade, %s (%s)" % (name, RUNS[name]["label"]))
        save(fig, "C1_spanwise_loads_%s.png" % name)
    fig, ax = plt.subplots(1, 2, figsize=hs.fs(11, 4.4))
    for name, col in (("C1-3", "#D55E00"), ("C1-1", "k"), ("C1-2", "#0072B2")):
        sp = pd.read_csv(os.path.join(DAT, "C1_spanwise_%s.csv" % name))
        ax[0].plot(sp.r_m, sp.Fn_N_per_m, "o-", ms=3, color=col, label="CFD %s %s" % (name, RUNS[name]["label"]))
        ax[1].plot(sp.r_m, sp.Ft_N_per_m, "o-", ms=3, color=col, label="CFD %s %s" % (name, RUNS[name]["label"]))
    for a, lab in zip(ax, ("normal force (N/m)", "tangential force (N/m, + = driving)")):
        a.axvspan(0.460, 0.572, color="#E69F00", alpha=0.12, label="flap span"); a.set_xlabel("r (m)"); a.set_ylabel(lab)
        a.grid(alpha=0.3); a.legend(fontsize="small")
    fig.suptitle("Flap spanwise effect at D7: flap −10°, 0°, +10°")
    save(fig, "C1_spanwise_loads_flap.png")

    # section Cp at 5 radii
    for name in RUNS:
        fig, ax = plt.subplots(1, 5, figsize=hs.fs(16, 3.8), sharey=True)
        for a, r0 in zip(ax, (0.25, 0.35, 0.45, 0.516, 0.60)):
            t = pd.read_csv(os.path.join(DAT, "C1_surface_cp_%s_r%03d.csv" % (name, round(r0 * 1000))))
            tu, tl = t.dropna(subset=["Cp_upper"]), t.dropna(subset=["Cp_lower"])
            a.plot(tu.x_over_c, -tu.Cp_upper, "-", color="#0072B2", label="suction side (upper)")
            a.plot(tl.x_over_c, -tl.Cp_lower, "-", color="#D55E00", label="pressure side (lower)")
            a.set_title("r = %.3f m%s" % (r0, " (mid-flap)" if r0 == 0.516 else ""), fontsize="small")
            a.set_xlabel("x/c"); a.grid(alpha=0.3)
            if r0 >= 0.46 and r0 <= 0.572:
                a.axvline(0.794, color="#E69F00", ls=":", label="hinge x/c 0.794")
        ax[0].set_ylabel("−Cp (CFD), ref ½ρ(V²+(Ωr)²)"); ax[0].legend(fontsize="x-small")
        fig.suptitle("Section pressure coefficient, %s (%s)" % (name, RUNS[name]["label"]))
        save(fig, "C1_surface_cp_%s.png" % name)

    # flap gain
    Mo = {k: res[k]["fa"]["roots"]["M_oop_Nm"] for k in ("C1-3", "C1-1", "C1-2")}
    d = np.array([-10.0, 0.0, 10.0]); M = np.array([Mo["C1-3"], Mo["C1-1"], Mo["C1-2"]])
    k_pos, k_neg = (M[2] - M[1]) / 10, (M[1] - M[0]) / 10; k_mean = (M[2] - M[0]) / 20
    fig, a = plt.subplots(figsize=hs.fs(7.5, 4.6))
    a.plot(d, M, "o-", color="#0072B2", label="CFD root M_oop, 1 blade")
    a.plot(d, M[1] + 0.0115 * d, "k--", label="SIL model 0.0115 N·m/deg (assumed slope through CFD δ=0)")
    a.set_xlabel("flap δ (deg, aero sign: + = TE to pressure side)"); a.set_ylabel("root out-of-plane moment (N·m)")
    a.set_title("Steady flap gain at D7: +side %.4f, −side %.4f, mean %.4f N·m/deg (CFD)" % (k_pos, k_neg, k_mean))
    a.grid(alpha=0.3); a.legend(fontsize="small")
    save(fig, "C1_flap_gain.png")

    # pitch effect
    b0, b1 = bem["rerun_nohub"], bem["p1p5"]
    fig, ax = plt.subplots(1, 3, figsize=hs.fs(15, 4.4))
    for i, q in enumerate(("Cp", "Ct")):
        c0, c1 = res["C1-1"]["row"][q], res["C1-4"]["row"][q]
        ax[i].bar([0, 1], [c0, c1], color="#0072B2", width=0.35, label="CFD")
        ax[i].bar([0.4, 1.4], [b0[q], b1[q]], color="#999999", width=0.35, label="BEM (5 m/s, 1.225)")
        ax[i].set_xticks([0.2, 1.2]); ax[i].set_xticklabels(["pitch 0°", "pitch +1.5°"])
        ax[i].set_title("%s: CFD %+.1f %%, BEM %+.1f %%" % (q, 100 * (c1 / c0 - 1), 100 * (b1[q] / b0[q] - 1)), fontsize="small")
        ax[i].grid(alpha=0.3, axis="y"); ax[i].legend(fontsize="small")
    for name, col in (("C1-1", "k"), ("C1-4", "#0072B2")):
        sp = pd.read_csv(os.path.join(DAT, "C1_spanwise_%s.csv" % name))
        ax[2].plot(sp.r_m, sp.Ft_N_per_m, "o-", ms=3, color=col, label="CFD %s Ft" % name)
        ax[2].plot(sp.r_m, sp.Ft_BEM_N_per_m, "--", color=col, label="BEM %s Ft" % name)
    ax[2].set_xlabel("r (m)"); ax[2].set_ylabel("tangential force (N/m)"); ax[2].grid(alpha=0.3); ax[2].legend(fontsize="x-small")
    fig.suptitle("Pitch +1.5° (= the +1.5° twist retune) at D7")
    save(fig, "C1_pitch_effect.png")

    # specs: power and peak torsion change with flap +-10 vs limits
    P0_, t0 = res["C1-1"]["row"]["power_W"], res["C1-1"]["fa"]["tors"]["peak_torsion_Nm"]
    spec = []
    for k in ("C1-2", "C1-3"):
        spec.append(dict(run=k, flap_deg=RUNS[k]["flap"], d_power_pct=100 * (res[k]["row"]["power_W"] / P0_ - 1),
                         d_peak_torsion_pct=100 * (abs(res[k]["fa"]["tors"]["peak_torsion_Nm"]) / abs(t0) - 1)))
    spec = pd.DataFrame(spec); spec.to_csv(os.path.join(DAT, "C1_specs.csv"), index=False)
    fig, a = plt.subplots(figsize=hs.fs(8, 4.4)); x = np.arange(2)
    a.bar(x - 0.18, spec.d_power_pct, 0.35, color="#0072B2", label="power change (CFD)")
    a.bar(x + 0.18, spec.d_peak_torsion_pct, 0.35, color="#E69F00", label="peak torsion change (CFD)")
    for v, c, l in ((5, "#0072B2", "power limit ±5 %"), (10, "#E69F00", "torsion limit ±10 %")):
        a.axhline(v, color=c, ls="--", lw=1, label=l); a.axhline(-v, color=c, ls="--", lw=1)
    a.set_xticks(x); a.set_xticklabels(["flap +10° (C1-2)", "flap −10° (C1-3)"]); a.set_ylabel("change vs C1-1 (%)")
    a.grid(alpha=0.3, axis="y"); a.legend(fontsize="small"); a.set_title("Flap ±10° at D7 vs the spec limits")
    save(fig, "C1_specs.png")

    # flap sign mapping, confirmed by the CFD flap runs
    dT = res["C1-2"]["row"]["thrust_N"] - res["C1-1"]["row"]["thrust_N"]
    pd.DataFrame([dict(cad_flap_deg=+10, aero_flap_deg=+10, TE_moves_toward="pressure side (-Z, upwind)",
                       lift_change="increase: CFD thrust %+.2f N, M_oop %+.4f N.m" % (dT, Mo["C1-2"] - Mo["C1-1"])),
                  dict(cad_flap_deg=-10, aero_flap_deg=-10, TE_moves_toward="suction side (+Z, downwind)",
                       lift_change="decrease: CFD thrust %+.2f N, M_oop %+.4f N.m" % (
                           res["C1-3"]["row"]["thrust_N"] - res["C1-1"]["row"]["thrust_N"], Mo["C1-3"] - Mo["C1-1"]))]
                 ).to_csv(os.path.join(DAT, "C1_flap_sign_mapping.csv"), index=False)
    summ = dict(flap_gain_pos=k_pos, flap_gain_neg=k_neg, flap_gain_mean=k_mean, SIL=0.0115,
                gain_vs_SIL_pct=100 * (k_mean / 0.0115 - 1), specs=spec.to_dict("records"),
                pitch=dict(CFD_dCp_pct=100 * (res["C1-4"]["row"]["Cp"] / res["C1-1"]["row"]["Cp"] - 1),
                           CFD_dCt_pct=100 * (res["C1-4"]["row"]["Ct"] / res["C1-1"]["row"]["Ct"] - 1),
                           BEM_dCp_pct=100 * (b1.Cp / b0.Cp - 1), BEM_dCt_pct=100 * (b1.Ct / b0.Ct - 1)))
    json.dump(summ, open(os.path.join(DAT, "C1_summary.json"), "w"), indent=1, default=float)
    print(json.dumps(summ, indent=1, default=float))


if __name__ == "__main__":
    main()
