r"""Small XFOIL 6.99 driver for the 7 Dec 2026 review (R2, R3, R4.2, R5.2).

XFOIL is C:\XFOIL\xfoil.exe (MIT, 6.99, installed 8 Dec 2026 with Bebo's approval). Each call runs XFOIL in a fresh
scratch folder with a keystroke script on stdin, graphics off (PLOP G). Airfoil: inputs\sd7062.dat (read-only).
Flap: GDES FLAP at (x/c 0.794, y/c 0 -> 'mid-camber' choice below), deflection + = trailing edge down (pressure side),
which is XFOIL's sign and the CFD's (+delta adds lift).
"""
import os
import shutil
import subprocess
import tempfile

import numpy as np

XFOIL = r"C:\XFOIL\xfoil.exe"
AIRFOIL = r"C:\FlapJacks_CFD\inputs\sd7062.dat"
HINGE_XC = 0.794


def _run(cmds, files=(), timeout=180):
    wd = tempfile.mkdtemp(prefix="xf_")
    shutil.copy(AIRFOIL, os.path.join(wd, "af.dat"))
    script = "\n".join(["PLOP", "G", "", "LOAD af.dat"] + cmds + ["", "QUIT", ""])
    p = subprocess.run([XFOIL], input=script, capture_output=True, text=True, cwd=wd, timeout=timeout)
    out = {f: (open(os.path.join(wd, f)).read() if os.path.exists(os.path.join(wd, f)) else "") for f in files}
    shutil.rmtree(wd, ignore_errors=True)
    return p.stdout, out


def _geom(flap_deg):
    c = ["PANE"]
    if flap_deg:
        # hinge y: 'insid' default answers -> enter y/c of hinge as fraction of local thickness (0.5 = mid-thickness)
        c += ["GDES", "FLAP", "%.4f" % HINGE_XC, "999", "0.5", "%.3f" % flap_deg, "X", "", "PANE"]
    return c


def _visc(Re, ncrit, xtr):
    c = ["OPER", "VISC %.0f" % Re, "MACH 0", "VPAR", "N %.3f" % ncrit]
    if xtr is not None:
        c += ["XTR %.3f %.3f" % (xtr, xtr)]
    return c + ["", "ITER 300"]


def point(alpha, Re, ncrit=9.0, xtr=None, flap_deg=0.0, warm=True):
    """One viscous point. Returns dict(CL, CD, CDp, CM, xtr_top, xtr_bot, sep_top, reat_top, cp=(x,cp), conv)."""
    cmds = _geom(flap_deg) + _visc(Re, ncrit, xtr) + ["PACC", "p.pol", ""]
    if warm:   # walk in from 0 deg for robustness
        for a in np.arange(0.0, alpha, 1.0 if alpha >= 0 else -1.0)[1:]:
            cmds += ["ALFA %.3f" % a]
    cmds += ["ALFA %.3f" % alpha, "PACC", "DUMP d.txt", "CPWR cp.txt"]
    so, f = _run(cmds, ("p.pol", "d.txt", "cp.txt"))
    rows = [l.split() for l in f["p.pol"].splitlines() if _isnum(l)]
    r = [x for x in rows if abs(float(x[0]) - alpha) < 1e-3]
    res = dict(alpha=alpha, Re=Re, ncrit=ncrit, xtr_forced=xtr, flap_deg=flap_deg, conv=bool(r))
    if r:
        v = list(map(float, r[-1]))
        res.update(CL=v[1], CD=v[2], CDp=v[3], CM=v[4], xtr_top=v[5], xtr_bot=v[6])
    if not r:
        f["d.txt"] = ""; f["cp.txt"] = ""      # stale dump from the last converged alpha: do not use
    d = np.array([list(map(float, l.split()[:8])) for l in f["d.txt"].splitlines() if _isnum(l)]) if f["d.txt"] else None
    if d is not None and len(d):
        ile = int(np.argmin(d[:, 1]))
        up = d[:ile + 1][::-1]          # LE -> TE, upper (suction) surface
        up = up[up[:, 1] <= 1.0]
        neg = up[:, 6] < 0
        if neg.any():
            i0 = int(np.argmax(neg)); i1 = i0 + int(np.argmax(~neg[i0:])) if (~neg[i0:]).any() else len(up) - 1
            res.update(sep_top=up[i0, 1], reat_top=(up[i1, 1] if (~neg[i0:]).any() else np.nan))
        else:
            res.update(sep_top=np.nan, reat_top=np.nan)
    cp = np.array([list(map(float, l.split()[:3])) for l in f["cp.txt"].splitlines() if _isnum(l)]) if f["cp.txt"] else None
    res["cp"] = None if cp is None or not len(cp) else (cp[:, 0], cp[:, 2])
    return res


def polar(alphas, Re, ncrit=9.0, xtr=None, flap_deg=0.0):
    """Alpha sweep from 0 up and from 0 down (with INIT between). Returns array [alpha, CL, CD, CM]."""
    up = [a for a in alphas if a >= 0]; dn = [a for a in alphas if a < 0]
    cmds = _geom(flap_deg) + _visc(Re, ncrit, xtr) + ["PACC", "p.pol", ""]
    cmds += ["ALFA %.3f" % a for a in sorted(up)] + ["INIT"] + ["ALFA %.3f" % a for a in sorted(dn, reverse=True)]
    _, f = _run(cmds, ("p.pol",), timeout=600)
    rows = np.array([list(map(float, l.split()[:5])) for l in f["p.pol"].splitlines() if _isnum(l)])
    if not len(rows):
        return np.zeros((0, 4))
    rows = rows[np.argsort(rows[:, 0])]
    return rows[:, [0, 1, 2, 4]]


def inviscid_cp(alpha):
    _, f = _run(["PANE", "OPER", "ALFA %.3f" % alpha, "CPWR cp.txt"], ("cp.txt",))
    cp = np.array([list(map(float, l.split()[:3])) for l in f["cp.txt"].splitlines() if _isnum(l)])
    return cp[:, 0], cp[:, 2]


def _isnum(line):
    s = line.split()
    if not s:
        return False
    try:
        float(s[0]); float(s[-1]); return len(s) >= 3
    except ValueError:
        return False
