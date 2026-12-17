r"""Case 2 post-processing (C2-1 flap step) per docs\DELIVERABLES_Case2.md.

Inputs : data\case2\runs\<run>\reports.out (every time step: mz_sector, fz_sector = one blade / 120 deg sector;
         moop_root, mip_root about +x / +z at r = 0.060 m on the pitch axis, one blade; hinge = flap zone about the
         R3 hinge axis), run.json, the Fluent transcript (inner-iteration residuals), Case 1 data (C1_integrated.csv,
         C1_root_moments.csv) for the consistency and quasi-steady checks.
Outputs: results\course\Case2_moving_flap\{figures,data}\..., results\course\Case2_flap_TF\...
Usage  : python scripts\case2_post.py --run C2-1 [--hold 30 --ramp 5 --amp 10]
All numbers are CFD unless labelled otherwise.
"""
import argparse
import glob
import json
import os
import re
import shutil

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
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
OUT = ROOT + r"\results\course\Case2_moving_flap"
TF = ROOT + r"\results\course\Case2_flap_TF"
C1 = ROOT + r"\results\course\Case1_steady_rotor\data"
RPM = 530.5
NB = 3
SIL_GAIN = 0.0115
BLUE, RED, GREEN, GREY, ORANGE = "#0072B2", "#D55E00", "#009E73", "#7f7f7f", "#E69F00"


def read_reports(f):
    rows = []
    for line in open(f):
        p = line.split()
        if len(p) == 6 and re.match(r"^\d+$", p[0]):
            rows.append([int(p[0])] + [float(x) for x in p[1:]])
    df = pd.DataFrame(rows, columns=["step", "mz", "fz", "moop", "mip", "hinge"]).drop_duplicates("step", keep="last")
    return df.sort_values("step").reset_index(drop=True)


def read_residuals(trn_files):
    """Per time step: residuals at the start (the previous step's final iteration, i.e. right after the mesh moves)
    and at the end of the inner loop, and the inner-iteration count.
    Transcript layout: the inner loop of step k is printed BEFORE the line 'Flow time = ..., time step = k'; each loop
    starts by repeating the previous final iteration, and Fluent reprints the header every 10 lines."""
    rows = {}; names = None; nstep = 1; first_iter = None
    for f in trn_files:
        for line in open(f, errors="ignore"):
            if re.match(r"Flow time = .*time step = (\d+)", line):
                nstep = int(re.findall(r"time step = (\d+)", line)[0]) + 1; continue
            if line.strip().startswith("iter") and "continuity" in line:
                names = line.split()[1:-1]; continue
            p = line.split()
            if names and len(p) >= len(names) + 1 and re.match(r"^\d+$", p[0]):
                try:
                    it = int(p[0]); v = [float(x) for x in p[1:1 + len(names)]]
                except ValueError:
                    continue
                if first_iter is None:
                    first_iter = it
                if it not in rows:
                    rows[it] = (nstep, v)
    if not rows:
        return pd.DataFrame()
    its = sorted(rows)
    out = []
    by = {}
    for it in its:
        by.setdefault(rows[it][0], []).append(it)
    prev_last = first_iter
    for k in sorted(by):
        lst = [i for i in by[k] if i != first_iter]
        if not lst:
            continue
        a0 = rows[prev_last][1] if prev_last in rows else rows[lst[0]][1]
        a1 = rows[lst[-1]][1]; amax = np.max([rows[i][1] for i in lst], axis=0)
        out.append(dict(step=k, n_inner=len(lst), **{"%s_first" % n: max(a0[i], amax[i]) for i, n in enumerate(names)},
                        **{"%s_last" % n: a1[i] for i, n in enumerate(names)}))
        prev_last = lst[-1]
    return pd.DataFrame(out)


def note(fig, cells, dt, nrev, extra=""):
    fig.text(0.99, 0.01, "CFD · coarse mesh, Ansys Student licence (%s cells, dynamic-mesh flap) · dt = 2° of rotation = %.3f ms at "
             "%.1f rpm · %.2f rev · uniform axial inflow, no tilt or shear%s" % (format(cells, ","), dt * 1e3, RPM, nrev, extra),
             ha="right", fontsize="x-small", style="italic")


def fopdt(t, u_fun, K, tau, td):
    """y' = (K u(t - td) - y)/tau, exact for a piecewise-linear input sampled finely."""
    tt = np.arange(t[0], t[-1] + 1e-12, (t[1] - t[0]) / 20)
    u = u_fun(tt - td); y = np.zeros_like(tt); h = tt[1] - tt[0]; a = np.exp(-h / max(tau, 1e-6))
    for i in range(1, len(tt)):
        y[i] = a * y[i - 1] + (1 - a) * K * 0.5 * (u[i] + u[i - 1])
    return np.interp(t, tt, y)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", default="C2-1"); ap.add_argument("--hold", type=int, default=30)
    ap.add_argument("--ramp", type=int, default=5); ap.add_argument("--amp", type=float, default=10.0)
    ap.add_argument("--scheme", default="second-order implicit", help="time scheme text for the summary")
    ap.add_argument("--label", default="", help="name used in outputs (default: run)")
    ap.add_argument("--suffix", default="", help="added to the fixed output names; non-empty = secondary run (no the controls lead folder)")
    ap.add_argument("--settle-steps", type=int, default=60, help="last N steps = settled value")
    a = ap.parse_args()
    d = os.path.join(ROOT, r"data\case2\runs", a.run)
    L = a.label or a.run; X = a.suffix
    rj = os.path.join(d, "run.json")
    dt = json.load(open(rj))["dt"] if os.path.exists(rj) else 6.2834e-4   # run.json is written at the end of a run
    for sub in ("figures", "data", "scripts"):
        os.makedirs(os.path.join(OUT, sub), exist_ok=True)
    os.makedirs(TF, exist_ok=True)
    r = read_reports(os.path.join(d, "reports.out"))
    trns = sorted(glob.glob(ROOT + r"\case2\logs\%s_2026*.trn" % a.run))
    txt = open(trns[-1], errors="ignore").read() if trns else ""
    m = re.search(r"(\d+) cells,\s+\d+ cell zone", txt); cells = int(m.group(1)) if m else 0
    t = r.step.values * dt
    t0 = a.hold * dt; tr = a.ramp * dt
    dfun = lambda tt: a.amp * np.clip((np.asarray(tt) - t0) / tr, 0, 1)  # noqa: E731
    ts = pd.DataFrame(dict(step=r.step, t_s=t, rev=t * RPM / 60, azimuth_deg=(360 * t * RPM / 60) % 360, delta_deg=dfun(t),
                           torque_Nm=NB * r.mz, thrust_N=NB * r.fz, M_oop_Nm=r.moop, M_ip_Nm=r.mip, hinge_moment_Nm=r.hinge))
    ts.to_csv(os.path.join(OUT, "data", "C2_timeseries_%s.csv" % L), index=False)
    nrev = ts.rev.iloc[-1]
    print("steps %d, %.2f rev, cells %d" % (len(ts) - 1, nrev, cells))

    # ---- consistency: hold at delta 0 vs C1-1 ----
    c1 = pd.read_csv(os.path.join(C1, "C1_integrated.csv")).set_index("run").loc["C1-1"]
    rm = pd.read_csv(os.path.join(C1, "C1_root_moments.csv")).set_index("run")
    m_c1 = rm.loc["C1-1", "M_oop_Nm"]
    hold = ts[(ts.step >= 1) & (ts.step <= a.hold)]
    cons = []
    for q, ref, src in (("torque_Nm", c1.torque_Nm, "C1-1 mean of last 500 it"), ("thrust_N", c1.thrust_N, "C1-1 mean of last 500 it"),
                        ("M_oop_Nm", m_c1, "C1-1 final iteration (surface export)")):
        v = hold[q].mean(); cons.append(dict(quantity=q, C2_hold_mean=v, C2_hold_min=hold[q].min(), C2_hold_max=hold[q].max(), C1_1=ref,
                                             C1_1_source=src, diff_pct=100 * (v / ref - 1), within_2pct=abs(v / ref - 1) < 0.02))
    cons = pd.DataFrame(cons); cons.to_csv(os.path.join(OUT, "data", "C2_consistency" + X + ".csv"), index=False)
    print(cons.round(4).to_string())

    # ---- step response (root out-of-plane moment, one blade) ----
    base = ts[(ts.step > a.hold - 10) & (ts.step <= a.hold)].M_oop_Nm.mean()
    dM = ts.M_oop_Nm.values - base
    post = ts.step.values >= a.hold
    final = dM[-a.settle_steps:].mean()
    tp = (t - t0)[post]; yp = dM[post]

    def cross(frac):
        i = np.where(yp >= frac * final)[0] if final > 0 else np.where(yp <= frac * final)[0]
        if not len(i):
            return np.nan
        i = i[0]
        if i == 0:
            return tp[0]
        return tp[i - 1] + (frac * final - yp[i - 1]) * (tp[i] - tp[i - 1]) / (yp[i] - yp[i - 1])
    t63, t90 = cross(0.632), cross(0.90)
    overshoot = 100 * (yp.max() / final - 1) if final > 0 else 100 * (yp.min() / final - 1)
    # fit dM = K e^{-s td}/(tau s + 1) delta, delta = actual ramp
    fit_mask = ts.step.values >= a.hold - 10
    tf_, yf = t[fit_mask], dM[fit_mask]

    def res(p):
        return fopdt(tf_, dfun, p[0], p[1], p[2]) - yf
    best = None
    for tau0 in (0.5e-3, 3e-3, 15e-3):
        s = least_squares(res, [final / a.amp, tau0, 0.5e-3], bounds=([-1, 1e-5, 0], [1, 0.5, 0.05]))
        if best is None or s.cost < best.cost:
            best = s
    K, tau, td = best.x
    yfit = fopdt(tf_, dfun, K, tau, td)
    r2 = 1 - np.sum((yf - yfit) ** 2) / np.sum((yf - yf.mean()) ** 2)
    # second model (fast lag + dynamic-inflow lead-lag):
    #   dM/delta = K_ss (1 + b) ... at first, relaxing to K_ss:  K_ss * (1 + (b+1) tau_i s)/(1 + tau_i s) * 1/(tau_f s + 1)
    # u_f = fast-lagged flap (bound circulation + shed-wake build-up); the inflow term adds b*(u_f - lag(u_f, tau_i))
    def model2(p, tt):
        Kss, b, tauf, taui = p
        uf = fopdt(tt, dfun, 1.0, tauf, 0.0)
        ufun = lambda x: np.interp(x, tt, uf, left=0.0)  # noqa: E731
        return Kss * (uf + b * (uf - fopdt(tt, ufun, 1.0, taui, 0.0)))

    def res2(p):
        return model2(p, tf_) - yf
    best2 = None
    for ti0 in (0.03, 0.1, 0.3):
        s2 = least_squares(res2, [final / a.amp, 0.25, 3e-3, ti0], bounds=([-1, -0.9, 1e-5, 2e-3], [1, 5, 0.05, 2.0]))
        if best2 is None or s2.cost < best2.cost:
            best2 = s2
    K2, b2, tauf2, taui2 = best2.x
    yfit2 = model2(best2.x, tf_)
    r2b = 1 - np.sum((yf - yfit2) ** 2) / np.sum((yf - yf.mean()) ** 2)
    a2, tau2 = b2, tauf2   # names kept for the metrics table below
    drift = np.polyfit(t[-a.settle_steps:], dM[-a.settle_steps:], 1)[0] * 60 / RPM   # N.m per rev over the last steps
    metrics = pd.DataFrame([dict(run=L, final_dM_Nm=final, t63_ms=1e3 * t63, t90_ms=1e3 * t90, overshoot_pct=overshoot,
                                 K_Nm_per_deg=K, tau_ms=1e3 * tau, tau_d_ms=1e3 * td, fit_R2=r2,
                                 peak_dM_Nm=yp.max() if final > 0 else yp.min(), t_peak_ms=1e3 * tp[np.argmax(yp) if final > 0 else np.argmin(yp)],
                                 drift_last_Nm_per_rev=drift,
                                 model2_Kss_Nm_per_deg=K2, model2_initial_gain_Nm_per_deg=K2 * (1 + b2), model2_b=b2,
                                 model2_tau_fast_ms=1e3 * tauf2, model2_tau_inflow_ms=1e3 * taui2, model2_R2=r2b,
                                 baseline_M_oop_Nm=base,
                                 t_ref="from the start of the 5-step ramp (ramp lasts %.2f ms)" % (1e3 * tr), source="CFD")])
    metrics.to_csv(os.path.join(OUT, "data", "C2_step_metrics" + X + ".csv"), index=False)
    print(metrics.round(5).T.to_string())

    # ---- hinge ----
    hp = ts[ts.step > a.hold]
    hsum = pd.DataFrame([dict(run=L, window="after ramp start (steps %d-%d)" % (a.hold + 1, ts.step.iloc[-1]),
                              peak_Nm=hp.hinge_moment_Nm.abs().max(), peak_signed_Nm=hp.hinge_moment_Nm.iloc[hp.hinge_moment_Nm.abs().values.argmax()],
                              rms_Nm=np.sqrt(np.mean(hp.hinge_moment_Nm ** 2)), settled_mean_Nm=ts.hinge_moment_Nm.iloc[-a.settle_steps:].mean(),
                              hold_mean_Nm=hold.hinge_moment_Nm.mean(), source="CFD (aerodynamic only; no inertia or friction)")])
    hsum.to_csv(os.path.join(OUT, "data", "C2_hinge_summary" + X + ".csv"), index=False)

    # ---- quasi-steady ----
    c1_gain_p = (rm.loc["C1-2", "M_oop_Nm"] - m_c1) / 10; c1_gain_m = (m_c1 - rm.loc["C1-3", "M_oop_Nm"]) / 10
    qs = pd.DataFrame([dict(quantity="settled dM_oop / d(delta)", C2_1=final / a.amp, C1_steady_plus10=c1_gain_p, C1_steady_minus10=c1_gain_m,
                            C1_steady_mean=(c1_gain_p + c1_gain_m) / 2, SIL_model=SIL_GAIN,
                            diff_vs_C1_plus10_pct=100 * (final / a.amp / c1_gain_p - 1))])
    qs.to_csv(os.path.join(OUT, "data", "C2_quasisteady" + X + ".csv"), index=False)

    # ---- residuals ----
    rs = read_residuals(trns)
    if len(rs):
        rs = rs[(rs.step >= 1) & (rs.step <= ts.step.iloc[-1])]
        for n in ("continuity", "x-velocity", "k", "omega"):
            if n + "_first" in rs:
                rs[n + "_orders"] = np.log10(rs[n + "_first"] / rs[n + "_last"])
        rs.to_csv(os.path.join(OUT, "data", "C2_convergence_%s.csv" % L), index=False)

    # ---- figures ----
    tms = 1e3 * (t - t0)
    fig, ax = plt.subplots(figsize=hs.fs(10, 5)); ax2 = ax.twinx(); ax2.grid(False)
    ax.plot(tms, ts.delta_deg, color=ORANGE, lw=1.6, label="δ (commanded flap angle)")
    ax2.plot(tms, dM, color=BLUE, lw=1.4, label="ΔM_root,oop (one blade)")
    ax2.axhline(final, color=BLUE, ls=":", lw=0.9)
    for tx, lab in ((t63, "t63"), (t90, "t90")):
        if np.isfinite(tx):
            ax2.axvline(1e3 * tx, color=GREY, ls="--", lw=0.8); ax2.text(1e3 * tx, final * (0.15 if lab == "t63" else 0.5), " %s = %.1f ms" % (lab, 1e3 * tx), fontsize="small", rotation=90, va="bottom")
    ax2.text(tms[-1], final * 0.93, "settled %.3f N·m (last %d steps)\novershoot %.1f %%" % (final, a.settle_steps, overshoot), fontsize="small", ha="right", va="top", color=BLUE)
    ax.set_xlabel("time from ramp start, ms"); ax.set_ylabel("δ, deg", color=ORANGE); ax2.set_ylabel("ΔM_root,oop, N·m", color=BLUE)
    sec = ax.secondary_xaxis("top", functions=(lambda x: x / 1e3 * RPM / 60, lambda rv: rv * 60 / RPM * 1e3)); sec.set_xlabel("revolutions from ramp start")
    ax.grid(alpha=0.3); h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels(); ax.legend(h1 + h2, l1 + l2, loc="center right", fontsize="small")
    ax.set_title("C2-1 flap step 0 → +10°: root out-of-plane moment response (CFD)")
    note(fig, cells, dt, nrev); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "C2_step_response" + X + ".png"), dpi=300); plt.close(fig)

    fig, ax = plt.subplots(figsize=hs.fs(10, 5))
    ax.plot(1e3 * (tf_ - t0), yf, ".", color=BLUE, ms=3, label="CFD ΔM_root,oop")
    ax.plot(1e3 * (tf_ - t0), yfit, color=RED, lw=1.5, label="fit K·e^(−s·τd)/(τs+1) on the actual ramp: K = %.4f N·m/deg, τ = %.2f ms, τd = %.2f ms, R² = %.3f" % (K, 1e3 * tau, 1e3 * td, r2))
    ax.plot(1e3 * (tf_ - t0), yfit2, color=GREEN, lw=1.3, ls="--",
            label="fast lag + inflow lead-lag K_ss·(1+(1+b)τᵢs)/((1+τᵢs)(1+τ_f s)): K_ss = %.4f, initial %.4f N·m/deg,\nτ_f = %.1f ms, τᵢ = %.0f ms, R² = %.3f"
            % (K2, K2 * (1 + b2), 1e3 * tauf2, 1e3 * taui2, r2b))
    ax.set_title("C2-1: transfer-function fits to the root moment response (CFD)")
    ax.set_xlabel("time from ramp start, ms"); ax.set_ylabel("ΔM_root,oop, N·m"); ax.grid(alpha=0.3); ax.legend(fontsize="small")
    note(fig, cells, dt, nrev); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "C2_step_fit" + X + ".png"), dpi=300); plt.close(fig)

    fig, (a1, a2) = plt.subplots(2, 1, figsize=hs.fs(10, 6), sharex=True)
    a1.plot(ts.rev, ts.thrust_N, color=BLUE); a1.axhline(c1.thrust_N, color=GREY, ls="--", lw=0.9, label="C1-1 (δ 0, steady, last-500-it mean)")
    a1.axhline(c1.thrust_N * 0 + pd.read_csv(os.path.join(C1, "C1_integrated.csv")).set_index("run").loc["C1-2", "thrust_N"], color=GREEN, ls="--", lw=0.9, label="C1-2 (δ +10°, steady)")
    a1.set_ylabel("rotor thrust, N"); a1.legend(fontsize="small"); a1.grid(alpha=0.3)
    a2.plot(ts.rev, ts.torque_Nm, color=RED); a2.axhline(c1.torque_Nm, color=GREY, ls="--", lw=0.9)
    a2.axhline(pd.read_csv(os.path.join(C1, "C1_integrated.csv")).set_index("run").loc["C1-2", "torque_Nm"], color=GREEN, ls="--", lw=0.9)
    a2.set_ylabel("rotor torque, N·m"); a2.set_xlabel("revolutions from start"); a2.grid(alpha=0.3)
    for axx in (a1, a2):
        axx.axvspan(t0 * RPM / 60, (t0 + tr) * RPM / 60, color=ORANGE, alpha=0.25)
    a1.set_title("C2-1 thrust and torque (3 blades; CFD). Orange band = flap ramp 0 → +10°")
    note(fig, cells, dt, nrev); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "C2_thrust_torque_%s.png" % L), dpi=300); plt.close(fig)

    h = hsum.iloc[0]
    fig, ax = plt.subplots(figsize=hs.fs(10, 4.5))
    ax.plot(ts.rev, 1e3 * ts.hinge_moment_Nm, color=BLUE, label="hinge moment (flap, about the R3 hinge axis)")
    ax.axhline(1e3 * h.peak_signed_Nm, color=RED, ls="--", lw=0.9, label="peak |M| after ramp start = %.2f N·mm" % (1e3 * h.peak_Nm))
    ax.axhline(1e3 * h.rms_Nm, color=GREEN, ls=":", lw=0.9, label="RMS after ramp start = %.2f N·mm" % (1e3 * h.rms_Nm))
    ax.axhline(-1e3 * h.rms_Nm, color=GREEN, ls=":", lw=0.9)
    ax.axvspan(t0 * RPM / 60, (t0 + tr) * RPM / 60, color=ORANGE, alpha=0.25)
    ax.set_xlabel("revolutions from start"); ax.set_ylabel("hinge moment, N·mm"); ax.grid(alpha=0.3); ax.legend(fontsize="small")
    ax.set_title("C2-1 flap hinge moment, aerodynamic only (CFD) — for D131MW servo sizing")
    note(fig, cells, dt, nrev); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "C2_hinge_moment_%s.png" % L), dpi=300); plt.close(fig)

    fig, ax = plt.subplots(figsize=hs.fs(9, 4.5))
    labs = ["C2-1 settled\n(CFD, transient)", "C1 steady +10°\n(CFD)", "C1 steady −10°\n(CFD)", "SIL model\n(assumed)"]
    vals = [final / a.amp, c1_gain_p, c1_gain_m, SIL_GAIN]
    ax.bar(labs, vals, color=[BLUE, GREEN, GREEN, GREY])
    for i, v in enumerate(vals):
        ax.text(i, v, "%.4f" % v, ha="center", va="bottom", fontsize="small")
    ax.set_ylabel("ΔM_root,oop / Δδ, N·m/deg"); ax.grid(axis="y", alpha=0.3); ax.margins(y=0.1)
    ax.set_title("Quasi-steady check: settled C2-1 gain vs Case 1 steady slope (%+.1f %% vs C1 +10°)" % qs.diff_vs_C1_plus10_pct.iloc[0])
    note(fig, cells, dt, nrev); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "C2_quasisteady_check" + X + ".png"), dpi=300); plt.close(fig)

    if len(rs):
        fig, (a1, a2) = plt.subplots(2, 1, figsize=hs.fs(10, 6), sharex=True)
        for n, col in (("continuity", BLUE), ("x-velocity", RED), ("k", GREEN), ("omega", ORANGE)):
            if n + "_orders" in rs:
                a1.plot(rs.step, rs[n + "_orders"], color=col, lw=1, label=n)
        a1.axhline(2, color=GREY, ls="--", lw=0.8, label="2 orders (target 2–3)"); a1.set_ylabel("residual drop per step, orders"); a1.legend(fontsize="small", ncol=3); a1.grid(alpha=0.3)
        a2.plot(rs.step, rs.n_inner, color=BLUE); a2.set_ylabel("inner iterations"); a2.set_ylim(0, rs.n_inner.max() + 2); a2.set_xlabel("time step"); a2.grid(alpha=0.3)
        a1.set_title("C2-1 inner-iteration convergence (CFD, from the Fluent transcript)")
        note(fig, cells, dt, nrev); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(OUT, "figures", "C2_convergence" + X + ".png"), dpi=300); plt.close(fig)

    # ---- the controls lead folder ----
    mt = metrics.iloc[0]
    if not X: pd.DataFrame([dict(run=L, K_Nm_per_deg=K, tau_s=tau, tau_d_s=td, fit_R2=r2,
                       model2="K_ss*(1+(1+b)*tau_i*s)/((1+tau_i*s)*(1+tau_f*s))", K_ss_Nm_per_deg=K2, b=b2,
                       initial_gain_Nm_per_deg=K2 * (1 + b2), tau_f_s=tauf2, tau_i_s=taui2, model2_R2=r2b, t63_s=t63, t90_s=t90, overshoot_pct=overshoot,
                       output="root out-of-plane moment, one blade, about +x at r = 0.060 m on the pitch axis (+ = downwind)",
                       input="flap angle delta, aero sign (+ = TE toward pressure side)", step="0 -> +10 deg ramp over 5 time steps",
                       V_m_s=5.0, rpm=RPM, TSR=7.0, dt_s=dt, revolutions_after_step=ts.rev.iloc[-1] - t0 * RPM / 60, source="CFD")]
                 ).to_csv(os.path.join(TF, "transfer_function.csv"), index=False)
    if not X: shutil.copy(os.path.join(OUT, "data", "C2_timeseries_%s.csv" % L), TF)
    summ = dict(run=L, source_run=a.run, time_scheme=a.scheme, wall_min=(json.load(open(rj)).get("wall_min") if os.path.exists(rj) else None), cells=cells, dt=dt, rev=nrev, consistency=cons.to_dict("records"), metrics=mt.to_dict(), hinge=h.to_dict(),
                quasisteady=qs.iloc[0].to_dict(),
                residual_orders_median={n: float(rs[n + "_orders"].median()) for n in ("continuity", "x-velocity", "k", "omega") if len(rs) and n + "_orders" in rs},
                inner_iterations=int(rs.n_inner.median()) if len(rs) else None)
    json.dump(summ, open(os.path.join(OUT, "data", "C2_summary" + X + ".json"), "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    print(json.dumps(summ, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))[:3000])


if __name__ == "__main__":
    main()
