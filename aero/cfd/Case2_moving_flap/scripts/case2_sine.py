r"""C2-2 post-processing: +-10 deg flap sinusoid at 1P (8.84 Hz), per docs\DELIVERABLES_Case2.md (C2-2 rows).

The run diverged at step 532 (k equation, reversed flow over the whole pressure outlet; FPE at step 535): steps 0-531
(2.95 rev) are clean. The plan's window (discard 2 rev, fit 3 cycles) needs 5 rev, so the fit uses the last two whole
cycles that are clean, steps 172-531 (rev 0.96-2.95), and each of those cycles separately as a repeatability check.

Fit (least squares): y = a0 + d (t - t_mid) + sum_{n=1..3} [A_n sin(n w t) + B_n cos(n w t)], delta = 10 sin(w t).
  1P gain = |H1| / 10 deg; phase = angle of H1 relative to delta (negative = response lags the flap);
  amplitude ratio = 1P gain / quasi-steady gain from the Case 1 steady runs (C1-2 - C1-3) / 20 deg;
  second harmonic = |H2| / |H1|.
Theodorsen (1935) flapped thin airfoil, hinge at x/c 0.794, at the mid-flap strip r = 0.516 m, k = w b / W with
W = sqrt(V^2 + (Omega r)^2) (no induction): C_l/beta = pi (k^2 T1 - i k T4) + C(k) (2 T10 + i k T11).

Outputs: results\course\Case2_moving_flap\data\C2_sine_fit_C2-2.csv, C2_sine_cycles_C2-2.csv, C2_timeseries_C2-2.csv,
         C2_theodorsen_C2-2.csv; figures\C2_sine_response_C2-2.png, C2_hysteresis_C2-2.png, C2_theodorsen_C2-2.png,
         C2_sine_full_C2-2.png; copies of the fit + time series in results\course\Case2_flap_TF\.
Usage  : python scripts\case2_sine.py
"""
import json
import os
import re
import shutil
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
from scipy.special import hankel2  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import case2_post as cp  # noqa: E402

RUN = "C2-2"
AMP, F = 10.0, 8.84
W0 = 2 * np.pi * F
LAST_GOOD = 531              # step 532 onward is the k divergence
WIN = (172, 531)             # last two whole cycles (180 steps each) before the divergence
V, RPM, R_MID = 5.0, cp.RPM, 0.516
XC_H = 0.794
OUT, TF, C1 = cp.OUT, cp.TF, cp.C1
BLUE, RED, GREEN, GREY, ORANGE = cp.BLUE, cp.RED, cp.GREEN, cp.GREY, cp.ORANGE
QTY = [("M_oop_Nm", "root out-of-plane moment, 1 blade, N·m"), ("thrust_N", "rotor thrust (3 blades), N"),
       ("torque_Nm", "rotor torque (3 blades), N·m"), ("hinge_moment_Nm", "flap hinge moment (aero), N·m")]


def basis(t, tm):
    w = W0
    return np.column_stack([np.ones_like(t), t - tm] + [f(n * w * t) for n in (1, 2, 3) for f in (np.sin, np.cos)])


def fit(t, y):
    tm = t.mean(); X = basis(t, tm)
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    yf = X @ c
    H = [complex(c[2 + 2 * (n - 1)], c[3 + 2 * (n - 1)]) for n in (1, 2, 3)]   # A sin + B cos = Im((A + iB) e^{iwt})
    r2 = 1 - np.sum((y - yf) ** 2) / np.sum((y - y.mean()) ** 2)
    return dict(mean=c[0], drift_per_rev=c[1] * 60 / RPM, H1=H[0], H2=H[1], H3=H[2], R2=r2,
                rms_resid=np.sqrt(np.mean((y - yf) ** 2))), yf


def theodorsen(k, xc_h=XC_H):
    c = 2 * xc_h - 1; s = np.sqrt(1 - c * c); ac = np.arccos(c)
    T1 = -s * (2 + c * c) / 3 + c * ac
    T4 = -ac + c * s
    T10 = s + ac
    T11 = ac * (1 - 2 * c) + s * (2 - c)
    Ck = hankel2(1, k) / (hankel2(1, k) + 1j * hankel2(0, k))
    clb = np.pi * (k * k * T1 - 1j * k * T4) + Ck * (2 * T10 + 1j * k * T11)
    clb_circ = Ck * (2 * T10 + 1j * k * T11)
    return clb / (2 * T10), clb_circ / (2 * T10), Ck


def main():
    d = os.path.join(cp.ROOT, r"data\case2\runs", RUN)
    rj = json.load(open(os.path.join(d, "run.json"))); dt = rj["dt"]
    r = cp.read_reports(os.path.join(d, "reports.out"))
    r = r[r.step <= LAST_GOOD].reset_index(drop=True)
    trns = [rj.get("trn")] if rj.get("trn") else []
    import glob
    trns = sorted(glob.glob(cp.ROOT + r"\case2\logs\%s_2026*.trn" % RUN))
    txt = open(trns[-1], errors="ignore").read() if trns else ""
    m = re.search(r"(\d+) cells,\s+\d+ cell zone", txt); cells = int(m.group(1)) if m else 0
    t = r.step.values * dt
    ts = pd.DataFrame(dict(step=r.step, t_s=t, rev=t * RPM / 60, azimuth_deg=(360 * t * RPM / 60) % 360,
                           delta_deg=AMP * np.sin(W0 * t), torque_Nm=cp.NB * r.mz, thrust_N=cp.NB * r.fz,
                           M_oop_Nm=r.moop, M_ip_Nm=r.mip, hinge_moment_Nm=r.hinge))
    ts.to_csv(os.path.join(OUT, "data", "C2_timeseries_%s.csv" % RUN), index=False)
    nrev = ts.rev.iloc[-1]

    # quasi-steady gains from Case 1 (steady CFD, flap +-10, mean of last 500 it / final-iteration face export)
    I = pd.read_csv(os.path.join(C1, "C1_integrated.csv")).set_index("run")
    R = pd.read_csv(os.path.join(C1, "C1_root_moments.csv")).set_index("run")
    H = pd.read_csv(os.path.join(C1, "C1_hinge_torsion.csv")).set_index("run")
    qs = {"M_oop_Nm": (R.loc["C1-2", "M_oop_Nm"] - R.loc["C1-3", "M_oop_Nm"]) / 20,
          "thrust_N": (I.loc["C1-2", "thrust_N"] - I.loc["C1-3", "thrust_N"]) / 20,
          "torque_Nm": (I.loc["C1-2", "torque_Nm"] - I.loc["C1-3", "torque_Nm"]) / 20,
          "hinge_moment_Nm": (H.loc["C1-2", "hinge_moment_Nm"] - H.loc["C1-3", "hinge_moment_Nm"]) / 20}
    c1pts = {"M_oop_Nm": [R.loc[k, "M_oop_Nm"] for k in ("C1-3", "C1-1", "C1-2")],
             "thrust_N": [I.loc[k, "thrust_N"] for k in ("C1-3", "C1-1", "C1-2")],
             "torque_Nm": [I.loc[k, "torque_Nm"] for k in ("C1-3", "C1-1", "C1-2")],
             "hinge_moment_Nm": [H.loc[k, "hinge_moment_Nm"] for k in ("C1-3", "C1-1", "C1-2")]}

    # Theodorsen at mid-flap
    st = pd.read_csv(cp.ROOT + r"\inputs\FlapJacks_blade_stations_from_qpr.csv")
    c_mid = np.interp(R_MID, st.r_m, st.chord_mm) / 1000
    om = RPM * 2 * np.pi / 60; Wrel = np.hypot(V, om * R_MID); k = W0 * c_mid / 2 / Wrel
    th, th_c, Ck = theodorsen(k)
    th_tab = pd.DataFrame([dict(r_m=R_MID, chord_m=c_mid, W_m_s=Wrel, f_Hz=F, k=k, C_k_real=Ck.real, C_k_imag=Ck.imag,
                                amplitude_ratio=abs(th), phase_deg=np.degrees(np.angle(th)),
                                amplitude_ratio_circulatory=abs(th_c), phase_circulatory_deg=np.degrees(np.angle(th_c)),
                                hinge_xc=XC_H, source="Theodorsen (1935) thin airfoil, 2D; W without induction")])
    th_tab.to_csv(os.path.join(OUT, "data", "C2_theodorsen_%s.csv" % RUN), index=False)

    # fits
    win = (ts.step >= WIN[0]) & (ts.step <= WIN[1])
    cyc = [(WIN[0], WIN[0] + 179), (WIN[0] + 180, WIN[1])]
    rows, crow, fits = [], [], {}
    for q, lab in QTY:
        f, yf = fit(ts.t_s[win].values, ts[q][win].values); fits[q] = (f, yf)
        g = abs(f["H1"]) / AMP; ph = np.degrees(np.angle(f["H1"]))
        if qs[q] < 0:   # quasi-steady slope negative -> compare against the inverted input
            ph = (ph + 360) % 360 - 180
        rows.append(dict(quantity=q, amplitude_ratio=g / abs(qs[q]), phase_deg=ph, second_harmonic_pct=100 * abs(f["H2"]) / abs(f["H1"]),
                         third_harmonic_pct=100 * abs(f["H3"]) / abs(f["H1"]), gain_1P_per_deg=g, quasi_steady_gain_per_deg=qs[q],
                         amp_1P=abs(f["H1"]), amp_2P=abs(f["H2"]), mean=f["mean"], drift_per_rev=f["drift_per_rev"], fit_R2=f["R2"],
                         rms_residual=f["rms_resid"], window="steps %d-%d (rev %.2f-%.2f), 2 cycles" % (WIN[0], WIN[1], ts.rev[ts.step == WIN[0]].iloc[0], ts.rev[ts.step == WIN[1]].iloc[0]),
                         theodorsen_amplitude_ratio=abs(th), theodorsen_phase_deg=np.degrees(np.angle(th)),
                         source="CFD (C2-2, steps 0-531 before the k divergence); quasi-steady = Case 1 CFD (C1-2 - C1-3)/20 deg"))
        for i, (a, b) in enumerate(cyc):
            mm = (ts.step >= a) & (ts.step <= b)
            fc, _ = fit(ts.t_s[mm].values, ts[q][mm].values)
            crow.append(dict(quantity=q, cycle=i + 1, steps="%d-%d" % (a, b), amp_1P=abs(fc["H1"]), phase_1P_deg=np.degrees(np.angle(fc["H1"])),
                             second_harmonic_pct=100 * abs(fc["H2"]) / abs(fc["H1"]), mean=fc["mean"]))
    fitdf = pd.DataFrame(rows); fitdf.to_csv(os.path.join(OUT, "data", "C2_sine_fit_%s.csv" % RUN), index=False)
    cdf = pd.DataFrame(crow); cdf.to_csv(os.path.join(OUT, "data", "C2_sine_cycles_%s.csv" % RUN), index=False)
    print(th_tab.round(4).T.to_string()); print(fitdf.drop(columns=["source", "window"]).round(4).to_string()); print(cdf.round(4).to_string())

    extra = " · steps 0–531 (k divergence at step 532)"
    # full history
    fig, axs = plt.subplots(3, 1, figsize=hs.fs(11, 7), sharex=True)
    axs[0].plot(ts.rev, ts.delta_deg, color=ORANGE); axs[0].set_ylabel("δ, deg")
    axs[1].plot(ts.rev, ts.M_oop_Nm, color=BLUE); axs[1].set_ylabel("M_root,oop, N·m")
    axs[2].plot(ts.rev, ts.thrust_N, color=RED); axs[2].set_ylabel("thrust, N"); axs[2].set_xlabel("revolutions from start")
    for a in axs:
        a.axvspan(ts.rev[ts.step == WIN[0]].iloc[0], ts.rev.iloc[-1], color=GREEN, alpha=0.08); a.grid(alpha=0.3)
    axs[0].set_title("C2-2 ±10° flap at 1P (8.84 Hz): full history (CFD). Green = fit window (last 2 clean cycles)")
    cp.note(fig, cells, dt, nrev, extra); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "C2_sine_full_%s.png" % RUN), dpi=300); plt.close(fig)

    # response + fit
    fig, axs = plt.subplots(2, 1, figsize=hs.fs(11, 6.5), sharex=True)
    tw = ts[win]
    for a, q in zip(axs, ("M_oop_Nm", "thrust_N")):
        f, yf = fits[q]; fr = fitdf.set_index("quantity").loc[q]
        a2 = a.twinx(); a2.grid(False); a2.plot(tw.rev, tw.delta_deg, color=ORANGE, lw=1, alpha=0.7, label="δ (commanded)"); a2.set_ylabel("δ, deg", color=ORANGE)
        a.plot(tw.rev, tw[q], ".", ms=2.5, color=BLUE, label="CFD")
        a.plot(tw.rev, yf, color=RED, lw=1.3, label="least-squares fit (mean + drift + 1P/2P/3P): 1P amp %.4g, phase %+.1f°, 2P %.1f %%, R² %.4f"
               % (fr.amp_1P, fr.phase_deg, fr.second_harmonic_pct, fr.fit_R2))
        a.set_ylabel(dict(QTY)[q], color=BLUE, fontsize="small"); a.grid(alpha=0.3)
        h1, l1 = a.get_legend_handles_labels(); h2, l2 = a2.get_legend_handles_labels(); lo, hi = tw[q].min(), tw[q].max(); a.set_ylim(lo - 0.05 * (hi - lo), hi + 0.5 * (hi - lo)); a2.set_ylim(-11, 21)
        a2.legend(h1 + h2, l1 + l2, fontsize="small", loc="upper center", ncol=2, framealpha=0.95)
    axs[1].set_xlabel("revolutions from start")
    axs[0].set_title("C2-2: response over the fit window, steps %d–%d (2 cycles), with the sinusoid fit (CFD)" % WIN)
    cp.note(fig, cells, dt, nrev, extra); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "C2_sine_response_%s.png" % RUN), dpi=300); plt.close(fig)

    # hysteresis
    fig, axs = plt.subplots(1, 3, figsize=hs.fs(14, 4.6))
    last = ts[(ts.step >= cyc[1][0]) & (ts.step <= cyc[1][1])]; prev = ts[(ts.step >= cyc[0][0]) & (ts.step <= cyc[0][1])]
    for a, q in zip(axs, ("M_oop_Nm", "thrust_N", "torque_Nm")):
        a.plot(prev.delta_deg, prev[q], color=GREY, lw=0.9, label="cycle 1 of window (steps %d–%d)" % cyc[0])
        a.plot(last.delta_deg, last[q], color=BLUE, lw=1.4, label="cycle 2 (steps %d–%d)" % cyc[1])
        i = len(last) // 8
        a.annotate("", xy=(last.delta_deg.iloc[i + 3], last[q].iloc[i + 3]), xytext=(last.delta_deg.iloc[i], last[q].iloc[i]),
                   arrowprops=dict(arrowstyle="->", color=BLUE))
        a.plot([-10, 0, 10], c1pts[q], "s--", color=GREEN, ms=6, label="Case 1 steady (C1-3, C1-1, C1-2)")
        a.set_xlabel("flap angle δ, deg"); a.set_ylabel(dict(QTY)[q], fontsize="small"); a.grid(alpha=0.3); a.legend(fontsize="x-small")
    fig.suptitle("C2-2 hysteresis loops at 1P (CFD, integrated loads; arrow = direction of travel). "
                 "Strip Cl–δ loop not available: flap-surface snapshots only every 45 steps")
    cp.note(fig, cells, dt, nrev, extra); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "C2_hysteresis_%s.png" % RUN), dpi=300); plt.close(fig)

    # Theodorsen comparison
    kk = np.logspace(-3, 0, 200); tt = np.array([theodorsen(x)[0] for x in kk]); tc = np.array([theodorsen(x)[1] for x in kk])
    fig, axs = plt.subplots(1, 2, figsize=hs.fs(12, 4.6))
    axs[0].semilogx(kk, np.abs(tt), color="k", label="Theodorsen, flapped airfoil (total)")
    axs[0].semilogx(kk, np.abs(tc), color=GREY, ls="--", label="Theodorsen, circulatory part only")
    axs[1].semilogx(kk, np.degrees(np.angle(tt)), color="k", label="Theodorsen (total)")
    axs[1].semilogx(kk, np.degrees(np.angle(tc)), color=GREY, ls="--", label="Theodorsen, circulatory only")
    mk = {"M_oop_Nm": ("o", BLUE), "thrust_N": ("s", RED), "hinge_moment_Nm": ("^", GREEN)}
    for q, (sym, col) in mk.items():
        fr = fitdf.set_index("quantity").loc[q]
        axs[0].plot(k, fr.amplitude_ratio, sym, color=col, ms=8, label="CFD %s" % q)
        axs[1].plot(k, fr.phase_deg, sym, color=col, ms=8, label="CFD %s" % q)
    for a in axs:
        a.axvline(k, color=ORANGE, ls=":", lw=1); a.grid(alpha=0.3, which="both"); a.set_xlabel("reduced frequency k = ωb/W")
        a.legend(fontsize="x-small")
    axs[0].set_ylabel("amplitude ratio (1P gain / quasi-steady gain)"); axs[1].set_ylabel("phase vs δ, deg (− = lag)")
    axs[0].set_title("Amplitude ratio at 1P (k = %.3f at r = %.3f m)" % (k, R_MID))
    axs[1].set_title("Phase at 1P")
    fig.suptitle("C2-2 vs Theodorsen (2D thin airfoil, hinge x/c 0.794). CFD = rotor loads incl. 3D/wake effects; "
                 "quasi-steady gain from Case 1 steady CFD")
    cp.note(fig, cells, dt, nrev, extra); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "C2_theodorsen_%s.png" % RUN), dpi=300); plt.close(fig)

    for f in ("C2_sine_fit_%s.csv" % RUN, "C2_timeseries_%s.csv" % RUN):
        shutil.copy(os.path.join(OUT, "data", f), TF)
    json.dump(dict(run=RUN, cells=cells, dt=dt, steps_clean=LAST_GOOD, rev_clean=nrev, window=list(WIN),
                   diverged="step 532: AMG divergence in k, reversed flow on 100 % of the pressure outlet; FPE at step 535",
                   wall_min=rj.get("wall_min"), k=k, theodorsen=th_tab.iloc[0].to_dict(), fit=fitdf.drop(columns=["source"]).to_dict("records")),
              open(os.path.join(OUT, "data", "C2_summary_%s.json" % RUN), "w"), indent=1,
              default=lambda o: o.item() if hasattr(o, "item") else str(o))


if __name__ == "__main__":
    main()
