r"""XFOIL brief step 6 (9 Dec 2026): clean SD7062 against the UIUC low-speed wind-tunnel data.

Data: UIUC Low-Speed Airfoil Tests, Volume 3 (Selig, Lyon, Giguere, Ninham, Guglielmo 1996), files SD7062B.LFT/.DRG
(clean model "B") downloaded 9 Dec 2026 with Badr's approval from https://m-selig.ae.illinois.edu/pd/pub/lsat/vol3/
into xfoil\data\raw\uiuc_lsat_vol3\ (unchanged; read as text only). Lift: alpha/Cl/Cm from balance; drag: wake rake,
mean of 4 spanwise stations. Nearest Re to the rotor: 60k and 100k.
XFOIL: same airfoil file and paneling as the polar set, at the tunnel Re, Ncrit 9 (low-turbulence tunnel, the usual
value for UIUC) and Ncrit 5 (the BEM set). Mach 0. The UIUC model is the as-built "B" model; XFOIL uses the true
SD7062 coordinates (as-built deviations not modelled).
Outputs: xfoil\results\validation_uiuc.csv (point-by-point at the tunnel alphas), figures\validation_uiuc.png
Data credit: "UIUC Low-Speed Airfoil Tests, Vol. 3" (conditions of use: state the source).
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import review_xfoil as rx  # noqa: E402

RAW = os.path.join(ROOT, "xfoil", "data", "raw", "uiuc_lsat_vol3")
RES = os.path.join(ROOT, "xfoil", "results")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})


def blocks(path):
    """Parse a UIUC .LFT/.DRG file into [(Re, array)] blocks (first 3 numeric columns)."""
    out, lines = [], open(path, encoding="ascii", errors="replace").read().splitlines()
    i = 0
    while i < len(lines):
        if lines[i].strip().startswith("Average Reynolds"):
            Re = float(lines[i + 1].split()[0]); n = int(lines[i + 3].split()[0])
            rows = [list(map(float, l.split()[:3])) for l in lines[i + 5:i + 5 + n]]
            out.append((Re, np.array(rows))); i += 5 + n
        else:
            i += 1
    return out


def main():
    lft, drg = blocks(os.path.join(RAW, "SD7062B.LFT")), blocks(os.path.join(RAW, "SD7062B.DRG"))
    rows = []
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.5))
    for j, Re_t in enumerate((60000, 100000)):
        L = min(lft, key=lambda b: abs(b[0] - Re_t)); D = min(drg, key=lambda b: abs(b[0] - Re_t))
        xf = {n: rx.polar(list(np.arange(-6, 14.01, 0.5)), D[0], ncrit=n) for n in (9.0, 5.0)}
        a_l, a_d = ax[0, j], ax[1, j]
        a_l.plot(L[1][:, 0], L[1][:, 1], "ko", ms=4, label="UIUC Vol 3, Re %.0fk (wind tunnel)" % (L[0] / 1000))
        a_d.plot(D[1][:, 2], D[1][:, 1], "ko", ms=4, label="UIUC Vol 3, Re %.0fk (wake rake)" % (D[0] / 1000))
        for n, col in ((9.0, "#1f5fa8"), (5.0, "#e07b20")):
            p = xf[n]
            a_l.plot(p[:, 0], p[:, 1], "-", color=col, label="XFOIL Ncrit %g" % n)
            a_d.plot(p[:, 2], p[:, 1], "-", color=col, label="XFOIL Ncrit %g" % n)
            for a, cl, cd in D[1]:
                if p[:, 0].min() <= a <= p[:, 0].max():
                    rows.append(dict(Re_tunnel=D[0], Ncrit=n, alpha=a, Cl_UIUC=cl, Cd_UIUC=cd,
                                     Cl_XFOIL=np.interp(a, p[:, 0], p[:, 1]), Cd_XFOIL=np.interp(a, p[:, 0], p[:, 2])))
        a_l.set_xlabel("α, deg"); a_l.set_ylabel("Cl"); a_d.set_xlabel("Cd"); a_d.set_ylabel("Cl")
        a_l.set_title("Re ≈ %.0fk" % (Re_t / 1000)); a_d.set_xlim(0, 0.08)
        for a_ in (a_l, a_d):
            a_.grid(alpha=0.3); a_.legend(fontsize=7)
    V = pd.DataFrame(rows)
    V["dCl"] = V.Cl_XFOIL - V.Cl_UIUC; V["Cd_ratio_XFOIL_over_UIUC"] = V.Cd_XFOIL / V.Cd_UIUC
    V["source"] = "UIUC LSAT Vol 3 (wind tunnel) vs XFOIL 6.99"
    V.to_csv(os.path.join(RES, "validation_uiuc.csv"), index=False)
    pd.set_option("display.width", 220)
    print(V.drop(columns="source").round(4).to_string())
    pre = V[(V.alpha > -3) & (V.alpha < 8)]
    print(pre.groupby(["Re_tunnel", "Ncrit"])[["dCl", "Cd_ratio_XFOIL_over_UIUC"]].agg(["mean", "min", "max"]).round(3).to_string())
    fig.suptitle("SD7062 clean: XFOIL 6.99 vs UIUC wind tunnel (Low-Speed Airfoil Tests, Vol. 3)", fontsize=11)
    fig.text(0.01, 0.005, "Experimental data: UIUC Low-Speed Airfoil Tests Vol. 3 (Selig et al. 1996), model SD7062 (B), clean. "
             "XFOIL: true SD7062 coordinates, Mach 0, free transition.", fontsize=7, style="italic")
    fig.tight_layout(rect=(0, 0.02, 1, 0.97))
    fig.savefig(os.path.join(RES, "figures", "validation_uiuc.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
