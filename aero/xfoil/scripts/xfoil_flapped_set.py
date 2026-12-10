r"""XFOIL study, step 3 (9 Dec 2026): flapped SD7062 polars for BEM.

Re 30k / 40k / 50k / 60k / 70k / 85k (Ncrit 5, the BEM set) and the rig set Re 20k / 30k / 40k / 46k / 50k (Ncrit 1),
flap -10 to +10 deg in 2.5 deg steps (0 deg = the clean polars from xfoil_polar_set.py / xfoil_rig_polars.py).
Flap: GDES FLAP, hinge x/c 0.794 at mid-thickness (the R3 hinge-pin position the CFD used; the plans' 0.80 is the
nominal value), + = trailing edge down (pressure side), adds lift. Same alpha sweep and PACC format as step 1.
Files: xfoil\2 - XFOIL polars\flapped\sd7062_reNNk[_n1]_fSDD.d.pol  (S = p/m, e.g. f_m07.5 = -7.5 deg) + command files.
Outputs: xfoil\results\flapped_set_summary.csv (dCl/d delta at alpha 4 deg per Re, Ncrit; converged counts),
         xfoil\results\figures\flapped_set_alpha4.png
Source label: XFOIL.
"""
import os
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
sys.path.insert(0, os.path.join(ROOT, "xfoil", "scripts"))
import xfoil_polar_set as ps  # noqa: E402

OUT = os.path.join(ps.OUT, "flapped")
HINGE = 0.794
DELTAS = [-10, -7.5, -5, -2.5, 2.5, 5, 7.5, 10]
SETS = [(Re, 5, "") for Re in (30000, 40000, 50000, 60000, 70000, 85000)] + \
       [(Re, 1, "_n1") for Re in (20000, 30000, 40000, 46000, 50000)]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})


def ftag(d):
    return "f_%s%04.1f" % ("p" if d >= 0 else "m", abs(d))


def run(Re, ncrit, suf, d):
    pol = "sd7062_re%dk%s_%s.pol" % (Re // 1000, suf, ftag(d))
    base = ps.cmdfile(Re, pol, ncrit).split("\n")
    i = base.index("PANE")
    script = "\n".join(base[:i + 1] + ["GDES", "FLAP", "%.4f" % HINGE, "999", "0.5", "%.2f" % d, "X", "", "PANE"] + base[i + 1:])
    wd = tempfile.mkdtemp(prefix="xff_")
    shutil.copy(ps.AF, os.path.join(wd, "sd7062.dat"))
    subprocess.run([ps.XFOIL], input=script, capture_output=True, text=True, cwd=wd, timeout=1200)
    src = os.path.join(wd, pol)
    if os.path.exists(src):
        shutil.copy(src, os.path.join(OUT, pol))
    open(os.path.join(OUT, pol.replace(".pol", ".txt")), "w").write(script)
    shutil.rmtree(wd, ignore_errors=True)
    return (Re, ncrit, d, ps.read_pol(os.path.join(OUT, pol)) if os.path.exists(os.path.join(OUT, pol)) else None)


def clean(Re, suf):
    return ps.read_pol(os.path.join(ps.OUT, "sd7062_re%dk%s.pol" % (Re // 1000, suf)))


def main():
    os.makedirs(OUT, exist_ok=True)
    jobs = [(Re, n, s, d) for Re, n, s in SETS for d in DELTAS]
    with ThreadPoolExecutor(4) as ex:
        res = list(ex.map(lambda j: run(*j), jobs))
    P = {(Re, n, d): p for Re, n, d, p in res}
    rows = []
    for Re, n, s in SETS:
        P[(Re, n, 0)] = clean(Re, s)
        cl4 = {}
        for d in [0] + DELTAS:
            p = P[(Re, n, d)]
            ok = p is not None and len(p) and p.alpha.min() <= 4 <= p.alpha.max() and (np.abs(p.alpha - 4) < 0.26).any()
            cl4[d] = np.interp(4, p.alpha, p.CL) if ok else np.nan
            rows.append(dict(Re=Re, Ncrit=n, flap_deg=d, n_converged=0 if p is None else len(p),
                             CL_a4=cl4[d], CD_a4=np.interp(4, p.alpha, p.CD) if ok else np.nan,
                             CM_a4=np.interp(4, p.alpha, p.CM) if ok else np.nan, source="XFOIL"))
        for r in rows[-9:]:
            r["dCl_ddelta_pm10"] = (cl4[10] - cl4[-10]) / 20
            r["dCl_ddelta_pm5"] = (cl4[5] - cl4[-5]) / 10
            r["dCl_ddelta_plus_side"] = (cl4[10] - cl4[0]) / 10
            r["dCl_ddelta_minus_side"] = (cl4[0] - cl4[-10]) / 10
    S = pd.DataFrame(rows); S.to_csv(os.path.join(ps.RES, "flapped_set_summary.csv"), index=False)
    pd.set_option("display.width", 250)
    g = S.groupby(["Re", "Ncrit"]).first()[["dCl_ddelta_pm10", "dCl_ddelta_pm5", "dCl_ddelta_plus_side", "dCl_ddelta_minus_side"]]
    print(g.round(4).to_string())
    print(S.pivot_table(index=["Ncrit", "Re"], columns="flap_deg", values="n_converged").to_string())

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
    for a_, n, cmap in ((ax[0], 5, "viridis"), (ax[1], 1, "plasma")):
        sub = [x for x in SETS if x[1] == n]
        for k, (Re, _, _) in enumerate(sub):
            q = S[(S.Re == Re) & (S.Ncrit == n)].sort_values("flap_deg")
            a_.plot(q.flap_deg, q.CL_a4, "o-", ms=4, color=plt.get_cmap(cmap)(k / len(sub)), label="Re %dk" % (Re // 1000))
        a_.set_xlabel("flap δ, deg (+ = TE down)"); a_.set_ylabel("Cl at α = 4°"); a_.grid(alpha=0.3); a_.legend(fontsize=8)
        a_.set_title("Ncrit %d (%s)" % (n, "BEM set" if n == 5 else "rig, ≈ 2 % turbulence"))
    fig.suptitle("Flapped SD7062 (hinge x/c 0.794), Cl at α = 4° vs flap angle (XFOIL 6.99)", fontsize=11)
    fig.text(0.01, 0.01, "XFOIL 6.99, GDES FLAP at mid-thickness, no hinge gap, Mach 0. 2D, steady. Missing points = not converged.",
             fontsize=7, style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(ps.RES, "figures", "flapped_set_alpha4.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
