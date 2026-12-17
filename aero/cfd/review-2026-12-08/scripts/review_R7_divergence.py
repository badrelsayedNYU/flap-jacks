r"""Review R7 (7 Dec 2026 review): why C2-2 diverged (diagnosis only, no runs).

Inputs (read only): data\case2\runs\C2-2\fluent-20261206-221746-24432.trn (Fluent transcript), run.json,
                    data\case2\runs\C2-1\fluent-20261206-095022-16484.trn (for comparison),
                    results\course\Case2_moving_flap\data\C2_timeseries_C2-2.csv (M_oop etc. per step).
No field data exist at the divergence (the run saved no .dat after step 0), so k / omega / gamma in the wake can only
be followed through the equation residuals and Fluent's limiter / backflow messages.

Outputs: results\review\R7_C2-2_divergence\data\  R7_residuals_per_step.csv  (last-inner-iteration residuals, max
                                                   omega/k residual inside the step, limiter / backflow counts, delta)
                                                  R7_inner_iterations_529_533.csv
                                                  R7_events.csv (every limiter / backflow / divergence message)
                                                  R7_contamination_check.csv (1P fit with and without steps 500-531)
         results\review\R7_C2-2_divergence\figures\ R7_residual_history.png, R7_last_steps.png, R7_window_check.png
Usage : .venv\Scripts\python.exe scripts\review_R7_divergence.py
"""
import json
import os
import re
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
RUN = ROOT + r"\data\case2\runs\C2-2"
TRN = RUN + r"\fluent-20261206-221746-24432.trn"
TRN1 = ROOT + r"\data\case2\runs\C2-1\fluent-20261206-095022-16484.trn"
TS = ROOT + r"\results\course\Case2_moving_flap\data\C2_timeseries_C2-2.csv"
OUT = ROOT + r"\results\review\R7_C2-2_divergence"
FIG, DAT = OUT + r"\figures", OUT + r"\data"
EQ = ["continuity", "x-velocity", "y-velocity", "z-velocity", "k", "omega", "intermit", "retheta"]
AMP, F, DT = 10.0, 8.84, 0.00062834
NOTE = ("CFD transcript (Fluent 2026 R1, Ansys Student licence, coarse mesh M2 278,044 cells) · C2-2: 120° sector, "
        "Transition SST, 2nd-order implicit, dt 0.628 ms, 15 inner iterations, flap by UDF mesh morph")
ROW = re.compile(r"^\s*(\d+)\s+((?:[-+0-9.eE]+\s+){8})\d+:\d\d:\d\d\s+(\d+)\s*$")


def parse(path):
    rows, events, step = [], [], 0
    for ln, line in enumerate(open(path, encoding="utf-8", errors="replace")):
        m = ROW.match(line)
        if m:
            vals = [float(v) for v in m.group(2).split()]
            rows.append(dict(line=ln + 1, step=step + 1, iter=int(m.group(1)), left=int(m.group(3)), **dict(zip(EQ, vals))))
            continue
        m = re.search(r"time step = (\d+)", line)
        if m:
            step = int(m.group(1)); continue
        for pat, kind in ((r"limited to viscosity ratio of ([-+0-9.eE]+) in (\d+) cells", "mut_limited"),
                          (r"Reversed flow on (\d+) faces \(([\d.]+)% area\) of (.+)\.", "reversed_flow"),
                          (r"Divergence detected in AMG solver: (\S+)", "AMG_divergence"),
                          (r"floating point exception", "FPE")):
            m = re.search(pat, line)
            if m:
                events.append(dict(line=ln + 1, step=step + 1, kind=kind, text=line.strip()))
    R = pd.DataFrame(rows)
    R = R[R.left < 15]          # the first row printed after each step header repeats the previous step's last row
    return R, pd.DataFrame(events)


def basis(t, tm):
    w = 2 * np.pi * F
    return np.column_stack([np.ones_like(t), t - tm] + [f(n * w * t) for n in (1, 2, 3) for f in (np.sin, np.cos)])


def fit1p(t, y):
    X = basis(t, t.mean()); c, *_ = np.linalg.lstsq(X, y, rcond=None)
    H1 = complex(c[2], c[3])
    return abs(H1) / AMP, np.degrees(np.angle(H1)), y - X @ c


def main():
    os.makedirs(FIG, exist_ok=True); os.makedirs(DAT, exist_ok=True)
    R, E = parse(TRN)
    R1, E1 = parse(TRN1)
    info = json.load(open(RUN + r"\run.json"))
    # per-step summary (step n = the inner iterations that end with "time step = n")
    g = R.groupby("step")
    S = g.last()[EQ].add_suffix("_last")
    S["omega_max_in_step"] = g.omega.max(); S["k_max_in_step"] = g.k.max(); S["cont_max_in_step"] = g.continuity.max()
    S = S.reset_index()
    t_end = S.step * DT
    S["delta_deg"] = AMP * np.sin(2 * np.pi * F * t_end)
    S["ddelta_dt_deg_s"] = AMP * 2 * np.pi * F * np.cos(2 * np.pi * F * t_end)
    if len(E):
        cnt = E.groupby(["step", "kind"]).size().unstack(fill_value=0)
        S = S.merge(cnt, left_on="step", right_index=True, how="left").fillna({c: 0 for c in cnt.columns})
    S.to_csv(os.path.join(DAT, "R7_residuals_per_step.csv"), index=False)
    E.to_csv(os.path.join(DAT, "R7_events.csv"), index=False)
    R[R.step >= 529].to_csv(os.path.join(DAT, "R7_inner_iterations_529_533.csv"), index=False)
    g1 = R1.groupby("step")
    S1 = g1.last()[EQ].add_suffix("_last"); S1["omega_max_in_step"] = g1.omega.max(); S1 = S1.reset_index()

    # precursors: earlier steps whose omega / k residual inside the step rose well above the run's typical level
    ok = S[S.step <= 531]
    thr_w = 10 * ok.omega_max_in_step.median(); thr_k = 10 * ok.k_max_in_step.median()
    pre = ok[(ok.omega_max_in_step > thr_w) | (ok.k_max_in_step > thr_k)]
    first_ev = E.groupby("kind").step.min().to_dict() if len(E) else {}
    print("first event step per kind:", first_ev)
    print("median omega_max_in_step (steps 1-531) %.3e, threshold %.3e; median k_max %.3e" %
          (ok.omega_max_in_step.median(), thr_w, ok.k_max_in_step.median()))
    print("precursor steps (>10x median):", pre.step.tolist())
    print("C2-1 limiter events:", len(E1), "| C2-1 omega_max_in_step median %.3e max %.3e" %
          (S1.omega_max_in_step.median(), S1.omega_max_in_step.max()))
    print("trend, steps 400-531: omega_last median per 30-step block:")
    for a in range(400, 532, 30):
        b = ok[(ok.step >= a) & (ok.step < a + 30)]
        print("  %d-%d omega_last %.2e omega_max %.2e k_last %.2e cont_last %.2e" % (
            a, a + 29, b.omega_last.median(), b.omega_max_in_step.max(), b.k_last.median(), b.continuity_last.median()))
    print("delta at end of step 532: %.2f deg, rate %.0f deg/s" % tuple(S.loc[S.step == 532, ["delta_deg", "ddelta_dt_deg_s"]].values[0]))
    print("wall time %.1f min for %d steps -> %.2f s/step, %.3f s/inner iteration" % (
        info["wall_min"], 532, info["wall_min"] * 60 / 532, info["wall_min"] * 60 / 532 / info["inner"]))

    # contamination check on M_oop: 1P fit with windows ending before 500 vs at 531; residual size 500-531
    T = pd.read_csv(TS)
    rows = []
    for lab, a, b in (("reported window 172-531 (as reported)", 172, 531), ("one cycle earlier 172-351", 172, 351),
                      ("last cycle 352-531", 352, 531), ("2 cycles ending 499 (320-499 + 140-319)", 140, 499),
                      ("drop 500-531: 172-499", 172, 499)):
        w = T[(T.step >= a) & (T.step <= b)]
        for q in ("M_oop_Nm", "thrust_N"):
            gain, ph, res = fit1p(w.t_s.values, w[q].values)
            rows.append(dict(window=lab, first=a, last=b, quantity=q, gain_per_deg=gain, phase_deg=ph,
                             rms_resid=float(np.sqrt(np.mean(res ** 2))), source="CFD (fit)"))
    # residual of the 172-499 fit extrapolated into 500-531
    w = T[(T.step >= 172) & (T.step <= 499)]; X = basis(w.t_s.values, w.t_s.mean())
    c, *_ = np.linalg.lstsq(X, w.M_oop_Nm.values, rcond=None)
    tail = T[(T.step >= 500) & (T.step <= 531)]
    pred = basis(tail.t_s.values, w.t_s.mean()) @ c
    dev = tail.M_oop_Nm.values - pred
    rms_in = np.sqrt(np.mean((w.M_oop_Nm.values - X @ c) ** 2))
    print("M_oop: fit 172-499 rms resid %.2e N.m; steps 500-531 deviation from its extrapolation: rms %.2e, max %.2e N.m"
          % (rms_in, np.sqrt(np.mean(dev ** 2)), np.abs(dev).max()))
    C = pd.DataFrame(rows)
    C = pd.concat([C, pd.DataFrame([dict(window="extrapolate 172-499 fit into 500-531", first=500, last=531,
                                         quantity="M_oop_Nm", rms_resid=float(np.sqrt(np.mean(dev ** 2))),
                                         max_abs_dev=float(np.abs(dev).max()), rms_resid_in_fit=float(rms_in),
                                         source="CFD (fit)")])], ignore_index=True)
    C.to_csv(os.path.join(DAT, "R7_contamination_check.csv"), index=False)
    print(C.round(5).to_string())

    # figures
    fig, ax = plt.subplots(2, 1, figsize=hs.fs(13, 7.5), sharex=True)
    for q, col in (("continuity", "k"), ("k", "#D55E00"), ("omega", "#0072B2"), ("intermit", "#009E73"), ("retheta", "#CC79A7")):
        ax[0].semilogy(S.step, S[q + "_last"], color=col, lw=0.9, label=q)
    ax[0].semilogy(S.step, S.omega_max_in_step, color="#0072B2", lw=0.5, ls=":", label="omega, max inside the step")
    ax[0].semilogy(S1.step, S1.omega_max_in_step, color="#7f7f7f", lw=0.6, ls="--", label="C2-1 (step run, converged): omega max inside the step")
    ax[0].set_ylabel("scaled residual, last inner iteration"); ax[0].legend(fontsize="x-small", ncol=3, loc="upper left"); ax[0].grid(alpha=0.3)
    ax[0].set_ylim(1e-8, 1e4)
    ax[1].plot(T.step, T.M_oop_Nm, color="#0072B2", lw=1, label="M_oop root, 1 blade, N·m (CFD)")
    a2 = ax[1].twinx(); a2.grid(False); a2.plot(S.step, S.delta_deg, color="#E69F00", lw=0.8, label="δ, deg"); a2.set_ylabel("flap δ, deg")
    ax[1].axvspan(172, 531, color="#009E73", alpha=0.08, label="fit window 172-531")
    ax[1].axvspan(500, 531, color="#D55E00", alpha=0.12, label="steps 500-531")
    ax[1].axvline(532, color="#D55E00", lw=1); ax[1].text(531, 2.45, "532: k/ω blow-up ", color="#D55E00", fontsize="small", ha="right")
    ax[1].set_xlabel("time step"); ax[1].set_ylabel("M_oop, N·m"); ax[1].legend(fontsize="x-small", loc="upper left"); ax[1].grid(alpha=0.3)
    fig.suptitle("R7: C2-2 residual history (last inner iteration per step) and the M_oop signal up to the divergence")
    fig.text(0.99, 0.006, NOTE, ha="right", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.02, 1, 0.97)); fig.savefig(os.path.join(FIG, "R7_residual_history.png"), dpi=300); plt.close(fig)

    L = R[R.step >= 529].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=hs.fs(13, 5.5))
    for q, col in (("continuity", "k"), ("z-velocity", "#7f7f7f"), ("k", "#D55E00"), ("omega", "#0072B2"), ("intermit", "#009E73")):
        ax.semilogy(L.iter, L[q], "o-", ms=2.5, lw=1, color=col, label=q)
    for st in sorted(L.step.unique()):
        it0 = L[L.step == st].iter.min(); ax.axvline(it0 - 0.5, color="k", lw=0.4, ls=":")
        ax.text(it0, 1e40, " step %d" % st, fontsize="small")
    for j, (_, e) in enumerate(E[E.step >= 529].drop_duplicates("kind").iterrows()):
        it = R[R.line < e.line].iter.max()
        ax.annotate(e.kind.replace("_", " ") + " (first)", (it, 1e-3), xytext=(it - 16, 10.0 ** (30 - 7 * j)), fontsize="x-small",
                    arrowprops=dict(arrowstyle="->", lw=0.6))
    ax.set_xlabel("global iteration"); ax.set_ylabel("scaled residual"); ax.grid(alpha=0.3); ax.legend(fontsize="small", loc="upper left")
    ax.set_ylim(1e-8, 1e56)
    fig.suptitle("R7: inner iterations of steps 529-533 — ω departs first (inside step 532), then k; backflow at the outlet only after continuity ≈ 1e12")
    fig.text(0.99, 0.006, NOTE, ha="right", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.02, 1, 0.96)); fig.savefig(os.path.join(FIG, "R7_last_steps.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())
