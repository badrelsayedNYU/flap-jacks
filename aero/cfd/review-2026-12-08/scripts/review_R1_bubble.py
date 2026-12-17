r"""Review R1 (7 Dec 2026 review): is there a laminar separation bubble in C1-1, and does C1-6 have it?
Post-processing only, from the saved final-iteration blade-face exports (no Fluent).

Runs: C1-1 (= C1-1-M2, Transition SST), C1-6 (k-omega SST, fully turbulent), C1-2 (flap +10), C1-3 (flap -10),
      C1-7 (TSR 5), C1-8 (TSR 9), C1-1-M1, C1-1-M3 (mesh trend).
Section frame, x/c and the Cp reference are the ones case1_deliverables.face_analysis uses:
  Cp = p / (0.5 rho W^2), W = sqrt(V^2 + (omega r)^2) (geometric, no induction); strip |s - r0| < 4 mm; 40 x/c bins.
Suction side = faces whose outward normal points downwind (+Z); checked: it has the lower mean Cp at every station.
Chordwise wall shear tau_c = tau . d_chord (d_chord points LE -> TE in the twisted section); Fluent's wall shear is
the stress the fluid puts on the wall, i.e. it points along the near-wall flow: tau_c < 0 = reversed flow.
Cf_c = tau_c / (0.5 rho W^2).

Bubble metrics per radius (suction side, binned):
  x_S   separation = + -> - zero crossing of the binned Cf_c (linear interpolation) that opens the longest
        reversed-shear region aft of x/c 0.05 (x_sep_first = the first crossing, n_sep_regions = how many);
  x_R   reattachment = the next - -> + crossing (NaN = no reattachment ahead of the trailing edge);
  plateau = longest run of >= 3 bins (0.05c) with |dCp/d(x/c)| < PLATEAU_TOL inside [x_S - 0.05, x_R];
  dCpdx_after_sep = (Cp(x_S + 0.2) - Cp(x_S)) / 0.2, the mean recovery gradient over 0.2c behind x_S;
  dCp_R = Cp(x_R + 0.05) - Cp(plateau end)  (pressure recovery across reattachment, > 0 = recovery);
  reversed area fraction = area of suction faces with tau_c < 0 / suction area, whole blade and r > 0.45 m,
  plus the face-count fraction (the 24 % quoted for C1-1 in the Case 1 report is a face-count fraction).

Outputs: results\review\R1_bubble\data\  R1_section_<run>_r<mm>.csv (x/c, Cp suction/pressure, Cf_c suction),
                                         R1_bubble_metrics.csv, R1_reversed_fraction.csv
         results\review\R1_bubble\figures\ R1_cp_cf_C1-1_vs_C1-6.png, R1_wallshear_C1-6_suction.png,
                                         R1_bubble_metrics.png
Usage : .venv\Scripts\python.exe scripts\review_R1_bubble.py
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
OUT = ROOT + r"\results\review\R1_bubble"
FIG, DAT = OUT + r"\figures", OUT + r"\data"
RHO = 1.225
RADII = (0.25, 0.35, 0.45, 0.516, 0.60)
HALF = 0.004
NB = 40
PLATEAU_TOL = 0.6      # |dCp/d(x/c)| below this = plateau (Cp change < 0.015 per 0.025 bin)
RUNS = {"C1-1": "C1-1-M2", "C1-6": "C1-6", "C1-2": "C1-2", "C1-3": "C1-3", "C1-7": "C1-7", "C1-8": "C1-8",
        "C1-1-M1": "C1-1-M1", "C1-1-M3": "C1-1-M3"}
LABEL = {"C1-1": "C1-1 Transition SST (M2)", "C1-6": "C1-6 k-ω SST, fully turbulent (M2)", "C1-2": "C1-2 flap +10°",
         "C1-3": "C1-3 flap −10°", "C1-7": "C1-7 TSR 5", "C1-8": "C1-8 TSR 9", "C1-1-M1": "C1-1 on M1",
         "C1-1-M3": "C1-1 on M3"}
NOTE = ("CFD · coarse mesh, Ansys Student licence · uniform axial inflow, Tu 0.5 %, no tilt/shear · hinge cove and "
        "flap-end gaps sealed (course-track deviation) · final-iteration face export, drawn in matplotlib")
G = bg.R3
ST = pd.read_csv(bg.INP + r"\FlapJacks_blade_stations_from_qpr.csv")
E_S = pc.E_S; E_X = np.array([1.0, 0, 0]); E_N = np.cross(E_X, E_S); E_N /= np.linalg.norm(E_N); E_X = np.cross(E_S, E_N)


def load(folder):
    info = json.load(open(os.path.join(pc.DATA, folder, "run.json")))
    df = pc.load(folder)
    X = df[["x-coordinate", "y-coordinate", "z-coordinate"]].values
    A = df[["x-face-area", "y-face-area", "z-face-area"]].values
    s = (X - pc.P0) @ E_S
    a_sign = -1.0 if np.sum(((X - (pc.P0 + s[:, None] * E_S)) * A).sum(1)) < 0 else 1.0
    A = a_sign * A; Am = np.linalg.norm(A, axis=1)
    c = np.interp(s, ST.r_m, ST.chord_mm) / 1000
    th = np.radians(np.interp(s, ST.r_m, ST.twist_deg))
    d = np.cos(th)[:, None] * E_X + np.sin(th)[:, None] * E_N
    rel = X - pc.P0 - s[:, None] * E_S
    xc = (rel * d).sum(1) / c + G["xc_pitch"]
    tau = df[["x-wall-shear", "y-wall-shear", "z-wall-shear"]].values
    om = info["rpm"] * 2 * np.pi / 60
    r_ax = np.hypot(X[:, 0], X[:, 1])
    return dict(X=X, info=info, s=s, xc=xc, tc=(tau * d).sum(1), ts=tau @ E_S, tmag=np.linalg.norm(tau, axis=1),
                p=df["pressure"].values, Am=Am, suc=A[:, 2] / Am > 0, om=om, r_ax=r_ax)


def section(R, r0):
    k = np.abs(R["s"] - r0) < HALF
    q = 0.5 * RHO * (R["info"]["V"] ** 2 + (R["om"] * r0) ** 2)
    bins = np.linspace(0, 1, NB + 1); xm = 0.5 * (bins[1:] + bins[:-1])
    out = {"x_over_c": xm}
    for side, m in (("suction", k & R["suc"]), ("pressure", k & ~R["suc"])):
        cp, cf, n = [], [], []
        for lo, hi in zip(bins[:-1], bins[1:]):
            i = m & (R["xc"] >= lo) & (R["xc"] < hi)
            w = R["Am"][i]
            cp.append(np.sum(R["p"][i] * w) / w.sum() / q if i.any() else np.nan)
            cf.append(np.sum(R["tc"][i] * w) / w.sum() / q if i.any() else np.nan)
            n.append(int(i.sum()))
        out["Cp_" + side] = cp; out["Cf_c_" + side] = cf; out["n_faces_" + side] = n
    t = pd.DataFrame(out)
    if np.nanmean(t.Cp_suction) > np.nanmean(t.Cp_pressure):
        raise RuntimeError("suction-side test failed at r=%.3f" % r0)
    return t


def crossings(x, y, sign):
    """x where y crosses zero going + -> - (sign=-1) or - -> + (sign=+1), linear interpolation."""
    out = []
    for i in range(len(x) - 1):
        a, b = y[i], y[i + 1]
        if np.isnan(a) or np.isnan(b):
            continue
        if (sign < 0 and a > 0 >= b) or (sign > 0 and a < 0 <= b):
            out.append(x[i] + (x[i + 1] - x[i]) * a / (a - b))
    return out


def metrics(t):
    v = t.dropna(subset=["Cp_suction", "Cf_c_suction"])
    x, cp, cf = v.x_over_c.values, v.Cp_suction.values, v.Cf_c_suction.values
    aft = x > 0.05
    xa, ca = x[aft], cf[aft]
    seps = crossings(xa, ca, -1); reats = crossings(xa, ca, +1)
    res = dict(x_sep=np.nan, x_reatt=np.nan, bubble_len=np.nan, x_sep_first=np.nan, dCpdx_after_sep=np.nan, plateau_start=np.nan,
               plateau_end=np.nan, plateau_len=0.0, dCp_reatt=np.nan, Cp_plateau=np.nan,
               min_Cf_c=float(np.nanmin(ca)), n_sep_regions=len(seps))
    if not seps:
        return res
    # primary separated region = the longest reversed-shear region (aft of x/c 0.05); TE closes an open region
    regs = []
    for x_s in seps:
        xr = [c for c in reats if c > x_s]
        regs.append((x_s, xr[0] if xr else np.nan, (xr[0] if xr else 1.0) - x_s))
    x_s, x_r, _ = max(regs, key=lambda t: t[2])
    res.update(x_sep=x_s, x_reatt=x_r, bubble_len=x_r - x_s, x_sep_first=seps[0],
               dCpdx_after_sep=float((np.interp(x_s + 0.2, x, cp) - np.interp(x_s, x, cp)) / 0.2))
    # plateau: longest run of >= 3 bins with |dCp/dx| < PLATEAU_TOL inside [x_sep - 0.05, x_reatt]
    dcp = np.gradient(cp, x)
    hi = x_r if np.isfinite(x_r) else 1.0
    ok = (np.abs(dcp) < PLATEAU_TOL) & (x >= x_s - 0.05) & (x <= hi)
    best, i = None, 0
    while i < len(x):
        if ok[i]:
            j = i
            while j + 1 < len(x) and ok[j + 1]:
                j += 1
            if j - i >= 2 and (best is None or x[j] - x[i] > x[best[1]] - x[best[0]]):
                best = (i, j)
            i = j + 1
        else:
            i += 1
    if best:
        a, b = best
        res.update(plateau_start=x[a], plateau_end=x[b], plateau_len=x[b] - x[a], Cp_plateau=float(cp[a:b + 1].mean()))
        if np.isfinite(x_r):
            res["dCp_reatt"] = float(np.interp(x_r + 0.05, x, cp) - cp[b])
    return res


def reversed_fraction(R):
    m = R["suc"] & (R["xc"] > -0.02) & (R["xc"] < 1.02)
    rev = m & (R["tc"] < 0)
    o = R["s"] > 0.45
    return dict(rev_area_pct=100 * R["Am"][rev].sum() / R["Am"][m].sum(),
                rev_count_pct=100 * rev.sum() / m.sum(),
                rev_area_pct_r_gt_045=100 * R["Am"][rev & o].sum() / R["Am"][m & o].sum(),
                rev_count_pct_r_gt_045=100 * (rev & o).sum() / (m & o).sum(), n_suction_faces=int(m.sum()))


def foot(fig):
    fig.text(0.99, 0.006, NOTE, ha="right", fontsize="x-small", style="italic")


def main():
    os.makedirs(FIG, exist_ok=True); os.makedirs(DAT, exist_ok=True)
    data, mrows, frows = {}, [], []
    for name, folder in RUNS.items():
        R = load(folder); data[name] = dict(R=R, secs={})
        frows.append(dict(run=name, folder=folder, model=R["info"].get("model", "transition-sst"),
                          rpm=R["info"]["rpm"], **reversed_fraction(R), source="CFD"))
        for r0 in RADII:
            t = section(R, r0); data[name]["secs"][r0] = t
            t.to_csv(os.path.join(DAT, "R1_section_%s_r%03d.csv" % (name, round(r0 * 1000))), index=False)
            mrows.append(dict(run=name, r_m=r0, **metrics(t), plateau_tol=PLATEAU_TOL, source="CFD"))
    M = pd.DataFrame(mrows); M.to_csv(os.path.join(DAT, "R1_bubble_metrics.csv"), index=False)
    Fr = pd.DataFrame(frows); Fr.to_csv(os.path.join(DAT, "R1_reversed_fraction.csv"), index=False)
    pd.set_option("display.width", 200)
    print(M.round(3).to_string()); print(Fr.round(2).to_string())

    # 1) Cp and Cf_c overlay C1-1 vs C1-6 at five radii
    fig, ax = plt.subplots(2, 5, figsize=hs.fs(17, 7), sharex=True)
    for j, r0 in enumerate(RADII):
        for name, col in (("C1-1", "#0072B2"), ("C1-6", "#D55E00")):
            t = data[name]["secs"][r0].dropna(subset=["Cp_suction", "Cp_pressure"])
            ax[0, j].plot(t.x_over_c, t.Cp_suction, "-", color=col, lw=1.4, label=LABEL[name] + ", suction")
            ax[0, j].plot(t.x_over_c, t.Cp_pressure, "--", color=col, lw=0.9, label=LABEL[name] + ", pressure")
            ax[1, j].plot(t.x_over_c, t.Cf_c_suction * 1e3, "-", color=col, lw=1.4, marker=".", ms=3, label=LABEL[name])
            mm = M[(M.run == name) & (M.r_m == r0)].iloc[0]
            for xx, mk in ((mm.x_sep, "v"), (mm.x_reatt, "^")):
                if np.isfinite(xx):
                    ax[1, j].plot(xx, 0, mk, color=col, ms=7)
        ax[0, j].invert_yaxis(); ax[0, j].set_title("r = %.3f m" % r0)
        ax[1, j].axhline(0, color="k", lw=0.6)
        for a in ax[:, j]:
            a.axvline(G["xc_hinge"], color="#E69F00", lw=0.8, ls=":"); a.grid(alpha=0.3)
        ax[1, j].set_xlabel("x/c")
    ax[0, 0].set_ylabel("Cp = p / (½ρW²), W geometric"); ax[1, 0].set_ylabel("suction-side chordwise Cf × 10³")
    ax[0, 0].legend(fontsize="x-small", loc="lower right"); ax[1, 0].legend(fontsize="x-small", loc="upper right")
    fig.suptitle("R1: section Cp and suction-side chordwise skin friction, C1-1 (Transition SST) vs C1-6 (fully "
                 "turbulent SST), D7 · ▼ separation, ▲ reattachment (Cf_c sign change) · dotted = hinge x/c 0.794",
                 fontsize="medium")
    foot(fig); fig.tight_layout(rect=(0, 0.02, 1, 0.97)); fig.savefig(os.path.join(FIG, "R1_cp_cf_C1-1_vs_C1-6.png"), dpi=300)
    plt.close(fig)

    # 2) C1-6 suction-side wall-shear map, same style as case1_shots_mpl
    R = data["C1-6"]["R"]
    m = R["suc"] & (R["xc"] > -0.02) & (R["xc"] < 1.02); rev = m & (R["tc"] < 0)
    fig, ax = plt.subplots(figsize=hs.fs(11, 4.8))
    ax.scatter(R["s"][m & ~rev], R["xc"][m & ~rev], s=3, c="#9ecae1", label="attached: chordwise wall shear toward the TE")
    ax.scatter(R["s"][rev], R["xc"][rev], s=4, c="#D55E00", label="reversed chordwise wall shear (separated / recirculating)")
    sel = np.where(m)[0][::3]
    u = R["ts"][sel] / (R["tmag"][sel] + 1e-12); w = R["tc"][sel] / (R["tmag"][sel] + 1e-12)
    ax.quiver(R["s"][sel], R["xc"][sel], u * 0.004, w * 0.02, angles="xy", scale_units="xy", scale=1, width=0.0012, color="k", alpha=0.6)
    for v in (G["flap_in"], G["flap_out"]):
        ax.axvline(v, color="k", lw=0.6, ls="--")
    ax.axhline(G["xc_hinge"], color="#E69F00", lw=0.8, ls=":")
    ax.set_ylim(1.05, -0.05); ax.set_xlabel("radius along the pitch axis, m"); ax.set_ylabel("x/c")
    fr = Fr[Fr.run == "C1-6"].iloc[0]
    ax.set_title("C1-6 (D7, fully turbulent k-ω SST): suction-side wall shear (arrows = direction; %.0f %% of "
                 "suction-side faces reversed)" % fr.rev_count_pct)
    ax.legend(fontsize="small", loc="lower left")
    foot(fig); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(FIG, "R1_wallshear_C1-6_suction.png"), dpi=300)
    plt.close(fig)

    # 3) metrics vs radius, all runs
    cols = {"C1-1": "#0072B2", "C1-6": "#D55E00", "C1-2": "#009E73", "C1-3": "#CC79A7", "C1-7": "#E69F00",
            "C1-8": "#000000", "C1-1-M1": "#7f7f7f", "C1-1-M3": "#56B4E9"}
    fig, ax = plt.subplots(1, 3, figsize=hs.fs(16, 5))
    for name in RUNS:
        mm = M[M.run == name]
        ax[0].plot(mm.r_m, mm.x_sep, "v-", color=cols[name], label=LABEL[name])
        ax[0].plot(mm.r_m, mm.x_reatt, "^--", color=cols[name])
        ax[1].plot(mm.r_m, mm.bubble_len, "o-", color=cols[name], label=LABEL[name])
    ax[0].set_ylabel("x/c  (▼ separation, ▲ reattachment)"); ax[0].set_ylim(1.0, 0)
    ax[1].set_ylabel("bubble length (x/c)")
    for a in ax[:2]:
        a.set_xlabel("r, m"); a.grid(alpha=0.3)
    fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=8, fontsize="small", bbox_to_anchor=(0.5, 0.03))
    xb = np.arange(len(Fr))
    ax[2].bar(xb - 0.2, Fr.rev_area_pct, 0.4, color=[cols[n] for n in Fr.run], label="whole blade")
    ax[2].bar(xb + 0.2, Fr.rev_area_pct_r_gt_045, 0.4, color=[cols[n] for n in Fr.run], alpha=0.45, edgecolor="k",
              hatch="//", label="r > 0.45 m")
    ax[2].set_xticks(np.arange(len(Fr))); ax[2].set_xticklabels(Fr.run, rotation=45, ha="right")
    ax[2].set_ylabel("suction-side area with\nreversed chordwise shear, %"); ax[2].legend(fontsize="small"); ax[2].grid(alpha=0.3, axis="y")
    fig.suptitle("R1: suction-side separation metrics from the chordwise wall-shear sign (binned, 40 x/c bins, ±4 mm strips)")
    foot(fig); fig.tight_layout(rect=(0, 0.09, 1, 0.95)); fig.savefig(os.path.join(FIG, "R1_bubble_metrics.png"), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
