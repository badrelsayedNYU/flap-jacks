r"""BEM sensitivity (9 Dec 2026): what if the blade sections behave like the UIUC wind-tunnel SD7062 instead of XFOIL?

Not a tuning step: XFOIL step 6 found XFOIL over-predicts Cl and under-predicts Cd at Re 60k by a large margin
(xfoil\XFOIL_report.md), and the rotor sections run at Re 35k-71k. This bounds how much of the CFD-vs-BEM Cp gap
could come from the section data alone.
Polars: UIUC Low-Speed Airfoil Tests Vol. 3, SD7062 (B) clean, drag-run blocks (alpha, Cl, Cd) at Re 59.9k and 99.4k,
from xfoil\data\raw\uiuc_lsat_vol3\SD7062B.DRG (Viterna beyond the measured alpha range, as for XFOIL polars).
Below 60k the 60k polar is used (clamped); the true sections there are likely worse still.
Case: D7 (5 m/s), CFD blade (hub 0.130 m, +0.19 deg), rho 1.225, TSR 3-11, 60 elements. Compared with BEM case E
(XFOIL set) and CFD Case 1.
Outputs: bem\data\uiuc_sd7062_re60k.txt, _re99k.txt (derived plain alpha/Cl/Cd tables), bem\results\bem_uiuc_sensitivity.csv,
         bem\results\figures\bem_uiuc_sensitivity.png
Data credit: UIUC Low-Speed Airfoil Tests, Vol. 3 (Selig et al. 1996).
"""
import glob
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

ROOT = r"C:\FlapJacks_CFD"
sys.path.insert(0, os.path.join(ROOT, "inputs")); sys.path.insert(0, os.path.join(ROOT, "xfoil", "scripts"))
import flapjacks_bem as fb  # noqa: E402
import xfoil_validation_uiuc as xv  # noqa: E402

RES = os.path.join(ROOT, "bem", "results"); DAT = os.path.join(ROOT, "bem", "data")
BLADE = os.path.join(ROOT, "inputs", "FlapJacks_blade_stations_from_qpr.csv")
N5 = sorted(glob.glob(os.path.join(ROOT, "xfoil", "2 - XFOIL polars", "sd7062_re*k.pol")))
RHO, NU = 1.225, 1.5e-5
TSRS = np.arange(3.0, 11.01, 0.5)


def sweep(files_re, bl):
    r, c, tw, R, Rh = bl
    AR = min((R - Rh) / np.mean(c), 50.0); cdmax = 1.11 + 0.018 * AR
    ps = []
    for f, Re in files_re:
        a, cl, cd, Re_ = fb.read_polar(f, Re)
        ps.append(fb.Polar360(a, cl, cd, Re_, cdmax, os.path.basename(f)))
    P = fb.PolarSet(ps)
    return pd.DataFrame([{k: v for k, v in fb.run_rotor(r, c, tw, R, Rh, P, 5.0, t, 0.0, 3, RHO, NU, 60).items() if k != "span"}
                         for t in TSRS])


def main():
    os.makedirs(DAT, exist_ok=True)
    files = []
    for Re, arr in xv.blocks(os.path.join(xv.RAW, "SD7062B.DRG")):
        if Re > 110000 or len(arr) < 8:      # the 101.5k block is a 2-point repeat run: skip
            continue
        f = os.path.join(DAT, "uiuc_sd7062_re%dk.txt" % round(Re / 1000))
        with open(f, "w") as h:
            h.write("# UIUC LSAT Vol 3, SD7062 (B) clean, Re %.0f, drag run (alpha Cl Cd)\n" % Re)
            for a, cl, cd in arr:
                h.write("%.2f %.4f %.4f\n" % (a, cl, cd))
        files.append((f, Re))
    files = [min([x for x in files if x[1] < 80000], key=lambda x: x[1]), max(files, key=lambda x: x[1])]
    r, c, tw, R, Rh = fb.read_blade(BLADE, None, 0.130); bl = (r, c, tw + 0.19, R, Rh)
    U = sweep(files, bl); X = sweep([(f, None) for f in N5], bl)
    cfd = pd.read_csv(os.path.join(ROOT, r"results\course\Case1_steady_rotor\data\C1_tsr_curve.csv"))
    out = pd.DataFrame(dict(TSR=TSRS, Cp_BEM_XFOIL=X.Cp, Ct_BEM_XFOIL=X.Ct, Cp_BEM_UIUC=U.Cp, Ct_BEM_UIUC=U.Ct,
                            unsolved_UIUC=U.failed, source="BEM (rho 1.225); polars XFOIL set vs UIUC tunnel 60k+99k"))
    out.to_csv(os.path.join(RES, "bem_uiuc_sensitivity.csv"), index=False)
    print(out.drop(columns="source").round(4).to_string())
    for t, cp, ct in zip(cfd.TSR_BEM, cfd.Cp_CFD, cfd.Ct_CFD):
        q = out[np.isclose(out.TSR, t)].iloc[0]
        print("TSR %.0f: CFD %.3f/%.3f, BEM-XFOIL %.3f/%.3f, BEM-UIUC %.3f/%.3f" % (t, cp, ct, q.Cp_BEM_XFOIL, q.Ct_BEM_XFOIL, q.Cp_BEM_UIUC, q.Ct_BEM_UIUC))

    fig, ax = plt.subplots(1, 2, figsize=hs.fs(12, 4.6))
    for k, (a_, y) in enumerate(((ax[0], "Cp"), (ax[1], "Ct"))):
        a_.plot(out.TSR, out["%s_BEM_XFOIL" % y], "-", color="#0072B2", label="BEM, XFOIL polars (Ncrit 5, 30k–85k)")
        a_.plot(out.TSR, out["%s_BEM_UIUC" % y], "-", color="#D55E00", label="BEM, UIUC wind-tunnel polars (60k + 99k)")
        a_.plot(cfd.TSR_BEM, cfd["%s_CFD" % y], "ks", ms=7, label="CFD Case 1 (coarse mesh, Student licence)")
        a_.set_xlabel("TSR"); a_.set_ylabel(y); a_.grid(alpha=0.3)
    ax[0].axhline(0.30, color="#009E73", ls=":", lw=0.8); ax[1].axhspan(0.692, 0.846, color="#009E73", alpha=0.08)
    # one legend under both panels: inside, it covered the end of the wind-tunnel curve
    fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", bbox_to_anchor=(0.5, 0.045), ncol=3, fontsize="small")
    fig.suptitle("BEM sensitivity to section data at D7: XFOIL vs UIUC wind-tunnel SD7062 polars (BEM)")
    fig.text(0.01, 0.01, "BEM flapjacks_bem.py, CFD blade, ρ 1.225, 5 m/s. UIUC Low-Speed Airfoil Tests Vol. 3 (Selig et al. 1996), "
             "SD7062 (B) clean; 60k polar used below 60k.", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.1, 1, 1)); fig.savefig(os.path.join(RES, "figures", "bem_uiuc_sensitivity.png"), dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    main()
