r"""2-D section study, step 1: SD7062 with the flap at 0, +10 and -10 deg.

Same flap definition as the XFOIL work: GDES FLAP, hinge x/c 0.794 at mid-thickness, + = trailing edge down.
XFOIL 6.99 writes the deflected shape (PSAV); the mesh script re-splines it.
Outputs: cfd2d\geometry\sd7062_f{p10,m10,00}.dat, figures\sec2d_geometry.png
"""
import os
import shutil
import subprocess
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

XFOIL = r"C:\XFOIL\xfoil.exe"
AIRFOIL = r"C:\FlapJacks_CFD\inputs\sd7062.dat"
ROOT = r"C:\FlapJacks_CFD\cfd2d"
HINGE = 0.794
TAG = {0.0: "00", 10.0: "p10", -10.0: "m10"}


def make(delta):
    wd = tempfile.mkdtemp(prefix="xf2d_")
    shutil.copy(AIRFOIL, os.path.join(wd, "af.dat"))
    cmds = ["PLOP", "G", "", "LOAD af.dat", "PPAR", "N", "320", "", "", "PANE"]
    if delta:
        cmds += ["GDES", "FLAP", "%.4f" % HINGE, "999", "0.5", "%.3f" % delta, "X", "", "PANE"]
    cmds += ["PSAV out.dat", "", "QUIT", ""]
    subprocess.run([XFOIL], input="\n".join(cmds), capture_output=True, text=True, cwd=wd, timeout=60)
    xy = np.loadtxt(os.path.join(wd, "out.dat"))  # PSAV writes coordinates only
    shutil.rmtree(wd, ignore_errors=True)
    return xy


def main():
    fig, ax = plt.subplots(figsize=(9, 3.2))
    for d, tag in TAG.items():
        xy = make(d)
        out = os.path.join(ROOT, "geometry", "sd7062_f%s.dat" % tag)
        np.savetxt(out, xy, fmt="%.7f", header="SD7062 flap %+.0f deg (XFOIL GDES FLAP, hinge x/c 0.794 mid-thickness)" % d,
                   comments="")
        print(tag, len(xy), "points, TE", xy[0], xy[-1], "x range", xy[:, 0].min(), xy[:, 0].max())
        ax.plot(xy[:, 0], xy[:, 1], lw=1, label="δ = %+.0f°" % d)
    ax.axvline(HINGE, color="gray", lw=0.6, ls=":")
    ax.set_aspect("equal"); ax.legend(fontsize=8); ax.grid(alpha=0.3)
    ax.set_xlabel("x/c"); ax.set_ylabel("y/c")
    ax.set_title("SD7062 section shapes for the 2-D CFD (hinge x/c 0.794, mid-thickness)", fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(ROOT, "results", "figures", "sec2d_geometry.png"), dpi=200)


if __name__ == "__main__":
    main()
