r"""XFOIL study, step 1 (9 Dec 2026): SD7062 polar set for BEM, Re 30k / 40k / 50k / 60k / 70k / 85k, Ncrit 5.

Same setup as the Nov 30 polars (inputs\xfoil_re70k.txt): XFOIL 6.99, PANE defaults, Mach 0, Ncrit 5, free transition,
ITER 200, alpha 0 -> 16 then INIT and -0.25 -> -10 in 0.25 deg steps (105 points). One .pol per Re in
xfoil\2 - XFOIL polars\, XFOIL's own PACC format, plus the command file used (xfoil_reNNk.txt).
Check: the 50k and 70k polars are rerun and compared with inputs\sd7062_re50k.pol / _re70k.pol (must match).
Outputs: xfoil\2 - XFOIL polars\sd7062_reNNk.pol, xfoil_reNNk.txt; xfoil\results\polar_set_summary.csv,
         polar_set_check_vs_nov30.csv; xfoil\results\figures\polar_set_ncrit5.png
Source label: XFOIL.
"""
import os
import shutil
import subprocess
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
XFOIL = r"C:\XFOIL\xfoil.exe"
AF = os.path.join(ROOT, "inputs", "sd7062.dat")
OUT = os.path.join(ROOT, "xfoil", "2 - XFOIL polars")
RES = os.path.join(ROOT, "xfoil", "results")
RES_LIST = [30000, 40000, 50000, 60000, 70000, 85000]
NCRIT = 5
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})


def cmdfile(Re, pol, ncrit=NCRIT):
    return "\n".join(["PLOP", "G", "", "LOAD sd7062.dat", "PANE", "OPER", "VISC %d" % Re, "MACH 0", "VPAR",
                      "N %g" % ncrit, "", "ITER 200", "PACC", pol, "", "ASEQ 0 16 0.25", "INIT",
                      "ASEQ -0.25 -10 -0.25", "PACC", "", "QUIT", ""])


def read_pol(f):
    rows = []
    for line in open(f):
        p = line.split()
        if len(p) == 7:
            try:
                rows.append([float(x) for x in p])
            except ValueError:
                pass
    return pd.DataFrame(rows, columns=["alpha", "CL", "CD", "CDp", "CM", "Top_Xtr", "Bot_Xtr"]).sort_values("alpha")


def run(Re, ncrit=NCRIT, suffix=""):
    tag = "re%dk%s" % (Re // 1000, suffix)
    pol, txt = "sd7062_%s.pol" % tag, "xfoil_%s.txt" % tag
    wd = tempfile.mkdtemp(prefix="xfps_")
    shutil.copy(AF, os.path.join(wd, "sd7062.dat"))
    script = cmdfile(Re, pol, ncrit)
    subprocess.run([XFOIL], input=script, capture_output=True, text=True, cwd=wd, timeout=900)
    shutil.copy(os.path.join(wd, pol), os.path.join(OUT, pol))
    open(os.path.join(OUT, txt), "w").write(script)
    shutil.rmtree(wd, ignore_errors=True)
    return read_pol(os.path.join(OUT, pol))


def main():
    os.makedirs(OUT, exist_ok=True); os.makedirs(os.path.join(RES, "figures"), exist_ok=True)
    pols, summ, chk = {}, [], []
    for Re in RES_LIST:
        d = run(Re); pols[Re] = d
        ld = d.CL / d.CD; i = ld.idxmax()
        summ.append(dict(Re=Re, Ncrit=NCRIT, n_converged=len(d), n_requested=105,
                         alpha_min=d.alpha.min(), alpha_max=d.alpha.max(), CL_max=d.CL.max(),
                         alpha_CLmax=d.alpha[d.CL.idxmax()], LD_max=ld.max(), alpha_LDmax=d.alpha[i],
                         CL_at_4deg=np.interp(4, d.alpha, d.CL), CD_at_4deg=np.interp(4, d.alpha, d.CD),
                         source="XFOIL"))
        old = os.path.join(ROOT, "inputs", "sd7062_re%dk.pol" % (Re // 1000))
        if os.path.exists(old):
            o = read_pol(old).set_index("alpha"); n = d.set_index("alpha")
            c = o.join(n, lsuffix="_nov30", rsuffix="_new", how="outer")
            chk.append(dict(Re=Re, n_nov30=len(o), n_new=len(n), n_common=int(c.dropna().shape[0]),
                            max_dCL=float((c.CL_new - c.CL_nov30).abs().max()),
                            max_dCD=float((c.CD_new - c.CD_nov30).abs().max()),
                            only_in_nov30=", ".join("%.2f" % a for a in c.index[c.CL_new.isna()]),
                            only_in_new=", ".join("%.2f" % a for a in c.index[c.CL_nov30.isna()]), source="XFOIL"))
    S = pd.DataFrame(summ); S.to_csv(os.path.join(RES, "polar_set_summary.csv"), index=False)
    C = pd.DataFrame(chk); C.to_csv(os.path.join(RES, "polar_set_check_vs_nov30.csv"), index=False)
    pd.set_option("display.width", 250)
    print(S.round(4).to_string()); print(C.to_string())

    fig, ax = plt.subplots(1, 3, figsize=(14, 4.6))
    cm = plt.get_cmap("viridis")
    for k, Re in enumerate(RES_LIST):
        d = pols[Re]; col = cm(k / (len(RES_LIST) - 1)); lab = "Re %dk" % (Re // 1000)
        ax[0].plot(d.alpha, d.CL, color=col, lw=1.2, label=lab)
        ax[1].plot(d.CD, d.CL, color=col, lw=1.2, label=lab)
        ax[2].plot(d.alpha, d.CL / d.CD, color=col, lw=1.2, label=lab)
    ax[0].set_xlabel("α, deg"); ax[0].set_ylabel("Cl"); ax[1].set_xlabel("Cd"); ax[1].set_ylabel("Cl")
    ax[1].set_xlim(0, 0.1); ax[2].set_xlabel("α, deg"); ax[2].set_ylabel("Cl/Cd")
    for a in ax:
        a.grid(alpha=0.3)
    ax[0].legend(fontsize=8)
    fig.suptitle("SD7062 polar set for BEM, Ncrit 5, free transition (XFOIL 6.99)", fontsize=11)
    fig.text(0.01, 0.01, "XFOIL 6.99, Mach 0, Ncrit 5, PANE defaults; unconverged points omitted. 2D, steady.",
             fontsize=7, style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(RES, "figures", "polar_set_ncrit5.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
