r"""2-D section study, step 4: XFOIL 6.99 at the 2-D CFD points, on the same three shapes.

alpha 4.09 deg; Re 69,903 (D7) and 46,600 (rig); Ncrit 9 (quiet) and 1.2 (rig turbulence). Shapes are the 320-point
files the meshes were built from (cfd2d\geometry), so geometry is identical. Writes Cp (CPWR) and the boundary-layer
dump (DUMP: Cf) for each point.
Outputs: cfd2d\results\data\xfoil_points.csv, xfoil_cp_<shape>_<Re>k_n<N>.csv, xfoil_bl_<...>.csv
"""
import os
import shutil
import subprocess
import tempfile

import numpy as np
import pandas as pd

XFOIL = r"C:\XFOIL\xfoil.exe"
ROOT = r"C:\FlapJacks_CFD\cfd2d"
OUT = os.path.join(ROOT, "results", "data")
ALPHA = 4.09
POINTS = [(69903, 9.0), (69903, 1.2), (46600, 9.0), (46600, 1.2)]
SHAPES = {"00": 0.0, "p10": 10.0, "m10": -10.0}


def run(shape, Re, ncrit):
    wd = tempfile.mkdtemp(prefix="xf2dp_")
    lines = open(os.path.join(ROOT, "geometry", "sd7062_f%s.dat" % shape)).read().splitlines()
    open(os.path.join(wd, "af.dat"), "w").write("SD7062 f%s\n" % shape + "\n".join(lines[1:]) + "\n")
    cmds = ["PLOP", "G", "", "LOAD af.dat", "PANE", "OPER", "VISC %d" % Re, "VPAR", "N %.2f" % ncrit, "",
            "ITER 300", "PACC", "pol.txt", "", "ALFA 0", "ALFA 2", "ALFA %.3f" % ALPHA, "CPWR cp.txt", "DUMP bl.txt",
            "PACC", "", "QUIT", ""]
    subprocess.run([XFOIL], input="\n".join(cmds), capture_output=True, text=True, cwd=wd, timeout=120)
    res = None
    try:
        rows = []
        for ln in open(os.path.join(wd, "pol.txt")).read().splitlines():
            t = ln.split()
            try:
                if len(t) >= 7 and abs(float(t[0]) - ALPHA) < 1e-3:
                    rows.append(t)
            except ValueError:
                continue
        if rows:
            a, cl, cd, cdp, cm, xt, xb = map(float, rows[-1][:7])
            res = dict(CL=cl, CD=cd, CDp=cdp, CM=cm, xtr_top=xt, xtr_bot=xb)
            cp = np.loadtxt(os.path.join(wd, "cp.txt"), comments="#", skiprows=2)
            bl = np.genfromtxt(os.path.join(wd, "bl.txt"), comments="#", invalid_raise=False)
            tag = "%s_%dk_n%g" % (shape, round(Re / 1000), ncrit)
            pd.DataFrame(cp[:, :3], columns=["x", "y", "Cp"]).to_csv(os.path.join(OUT, "xfoil_cp_%s.csv" % tag),
                                                                    index=False)
            pd.DataFrame(bl[:, :8], columns=["s", "x", "y", "Ue", "Dstar", "Theta", "Cf", "H"]).to_csv(
                os.path.join(OUT, "xfoil_bl_%s.csv" % tag), index=False)
    except (OSError, ValueError, IndexError):
        res = None
    shutil.rmtree(wd, ignore_errors=True)
    return res


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for shape, d in SHAPES.items():
        for Re, n in POINTS:
            r = run(shape, Re, n)
            rows.append(dict(shape=shape, flap_deg=d, Re=Re, ncrit=n, alpha=ALPHA, conv=r is not None, **(r or {}),
                             source="XFOIL 6.99"))
            print(rows[-1])
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "xfoil_points.csv"), index=False)


if __name__ == "__main__":
    main()
