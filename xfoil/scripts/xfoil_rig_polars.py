r"""XFOIL brief step 2 (9 Dec 2026): rig-condition polars and the laminar-bubble question.

The fan wall gives about 1.8-2 % turbulence relative to the blade (CFD Case 5 / review R3); Mack's relation
Ncrit = -8.43 - 2.4 ln(Tu) gives Ncrit 0.9-1.2, so Ncrit 1 is used (brief: "about 1").
(a) Polars for BEM at the rig: Ncrit 1, Re 20k / 30k / 40k / 46k / 50k, alpha -10..16 (same command file as the
    Ncrit 5 set). The rig blade spans Re 23k-47k at 3.3 m/s (BEM case F), wider than the brief's 46k-50k, so the
    lower Re are added. Files: xfoil\2 - XFOIL polars\sd7062_reNNk_n1.pol (+ command files).
(b) Bubble check: upper-surface laminar separation (first Cf < 0) and reattachment from the boundary-layer dump, at
    alpha 2 / 4 / 6 deg (the rig blade's working range, BEM case F), Re 30k / 46k / 50k, Ncrit 1 vs 5 vs 9.
    A bubble = separation followed by reattachment before the trailing edge; "open" = separated to the TE.
Outputs: xfoil\results\rig_polar_summary.csv, rig_bubble_check.csv; figures\rig_polars_ncrit1.png, rig_bubble_check.png
Source label: XFOIL.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
sys.path.insert(0, os.path.join(ROOT, "xfoil", "scripts")); sys.path.insert(0, os.path.join(ROOT, "scripts"))
import xfoil_polar_set as ps  # noqa: E402
import review_xfoil as rx  # noqa: E402

RES = ps.RES
rx.HINGE_XC = 0.794
RIG_RE = [20000, 30000, 40000, 46000, 50000]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})


def main():
    pols, summ = {}, []
    for Re in RIG_RE:
        d = ps.run(Re, 1, "_n1"); pols[Re] = d
        summ.append(dict(Re=Re, Ncrit=1, n_converged=len(d), CL_max=d.CL.max(), LD_max=(d.CL / d.CD).max(),
                         CL_at_4deg=np.interp(4, d.alpha, d.CL), CD_at_4deg=np.interp(4, d.alpha, d.CD),
                         source="XFOIL"))
    S = pd.DataFrame(summ); S.to_csv(os.path.join(RES, "rig_polar_summary.csv"), index=False)
    n5 = {Re: ps.read_pol(os.path.join(ps.OUT, "sd7062_re%dk.pol" % (Re // 1000))) for Re in (30000, 50000)}

    rows = []
    for Re in (30000, 46000, 50000):
        for a in (2.0, 4.0, 6.0):
            for n in (1.0, 5.0, 9.0):
                p = rx.point(a, Re, ncrit=n)
                sep, rea = p.get("sep_top", np.nan), p.get("reat_top", np.nan)
                xt = p.get("xtr_top", np.nan)
                if not p["conv"]:
                    state = "not converged"
                elif np.isnan(sep):
                    state = "no separation"
                elif sep > xt:
                    state = "turbulent TE separation"          # separates after transition: not a laminar bubble
                elif not np.isnan(rea) and rea < 0.99:
                    state = "bubble"
                else:
                    state = "open (no reattachment)"
                rows.append(dict(Re=Re, alpha=a, Ncrit=n, converged=p["conv"], CL=p.get("CL"), CD=p.get("CD"),
                                 xtr_top=p.get("xtr_top"), sep_xc=sep, reattach_xc=rea, state=state, source="XFOIL"))
    B = pd.DataFrame(rows); B.to_csv(os.path.join(RES, "rig_bubble_check.csv"), index=False)
    pd.set_option("display.width", 250)
    print(S.round(4).to_string()); print(B.drop(columns="source").round(4).to_string())

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
    cm = plt.get_cmap("plasma")
    for k, Re in enumerate(RIG_RE):
        d = pols[Re]; col = cm(k / len(RIG_RE))
        ax[0].plot(d.alpha, d.CL, color=col, lw=1.2, label="Ncrit 1, Re %dk" % (Re // 1000))
        ax[1].plot(d.alpha, d.CL / d.CD, color=col, lw=1.2)
    for Re, ls in ((30000, ":"), (50000, "--")):
        d = n5[Re]
        ax[0].plot(d.alpha, d.CL, color="0.4", ls=ls, lw=1, label="Ncrit 5, Re %dk" % (Re // 1000))
        ax[1].plot(d.alpha, d.CL / d.CD, color="0.4", ls=ls, lw=1)
    ax[0].set_ylabel("Cl"); ax[1].set_ylabel("Cl/Cd")
    for a in ax:
        a.set_xlabel("α, deg"); a.grid(alpha=0.3)
    ax[0].legend(fontsize=7)
    fig.suptitle("SD7062 at rig conditions: Ncrit 1 (≈ 2 % turbulence) vs Ncrit 5 (XFOIL 6.99)", fontsize=11)
    fig.text(0.01, 0.01, "XFOIL 6.99, Mach 0, free transition; Ncrit 1 from Mack's relation at Tu ≈ 1.8–2 % "
             "(rig turbulence relative to the blade, CFD Case 5). 2D, steady.", fontsize=7, style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(RES, "figures", "rig_polars_ncrit1.png"), dpi=300); plt.close(fig)

    fig, ax = plt.subplots(1, 3, figsize=(13, 4.2), sharey=True)
    for a_, Re in zip(ax, (30000, 46000, 50000)):
        for n, col in ((1.0, "#1f5fa8"), (5.0, "#e07b20"), (9.0, "#c0392b")):
            q = B[(B.Re == Re) & (B.Ncrit == n)]
            for _, r in q.iterrows():
                y = r.alpha + {1.0: -0.25, 5.0: 0, 9.0: 0.25}[n]
                if r.state in ("bubble", "open (no reattachment)", "turbulent TE separation"):
                    x1 = r.reattach_xc if r.state == "bubble" else 1.0
                    a_.plot([r.sep_xc, x1], [y, y], color=col, lw=(1.5 if r.state == "turbulent TE separation" else 4), solid_capstyle="butt")
                if r.xtr_top is not None and not np.isnan(r.xtr_top):
                    a_.plot(r.xtr_top, y, "|", color=col, ms=12, mew=2)
            a_.plot([], [], color=col, lw=4, label="Ncrit %g" % n)
        a_.set_xlim(0, 1); a_.set_title("Re %dk" % (Re // 1000)); a_.set_xlabel("x/c (bar = Cf < 0 region, tick = transition)")
        a_.grid(alpha=0.3)
    ax[0].set_ylabel("α, deg"); ax[0].set_yticks([2, 4, 6]); ax[0].legend(fontsize=8)
    fig.suptitle("Upper-surface laminar separation at rig conditions (XFOIL 6.99, SD7062)", fontsize=11)
    fig.text(0.01, 0.01, "XFOIL boundary-layer dump, first Cf < 0 to reattachment; thick bar to x/c 1 = open laminar separation, thin bar = turbulent TE separation (after transition). 2D, steady.",
             fontsize=7, style="italic")
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(os.path.join(RES, "figures", "rig_bubble_check.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
