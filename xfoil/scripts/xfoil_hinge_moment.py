r"""XFOIL brief step 4 (9 Dec 2026): flap hinge moment vs flap angle, compared with CFD Case 2.

2D: SD7062, Re 70k, Ncrit 5, alpha 4 deg, flap -10..+10 deg (2.5 deg steps), hinge x/c 0.794 at mid-thickness (the
R3 hinge-pin position the CFD used; brief nominal 0.80). Two estimates of the hinge-moment coefficient Ch = M'/(q c^2):
  - XFOIL FMOM (pressure only),
  - my own integration of the CPWR surface Cp over the flap (x > hinge), as a check.
Sign used here (XFOIL FMOM): + = moment that pushes the flap trailing edge UP (towards the suction side), i.e. against + flap.
  My own integration is written clockwise + (TE down), so Ch_own = -Ch_FMOM if they agree.
Dimensional (hand calc on XFOIL Ch): M = sum Ch * 0.5 rho W(r)^2 c(r)^2 dr over the flap span, with W(r) from BEM at
D7 (5 m/s, 530.5 rpm; BEM case E, rho 1.225, Badr 9 Dec): flap span r 0.46-0.57 m (73-91 % R, the CFD flap; brief corrected 9 Dec).
CFD reference (aerodynamic only): Case 2 ramp to +10 deg peak 0.96 N*mm, RMS 0.85; Case 1 steady at delta 0 / +10 / -10:
0.476 / 1.099 / 0.054 N*mm (all with the CFD's own sign, negative = trailing edge pushed up).
Outputs: xfoil\results\hinge_moment.csv, figures\hinge_moment.png. Source labels per column.
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
sys.path.insert(0, os.path.join(ROOT, "scripts")); sys.path.insert(0, os.path.join(ROOT, "inputs"))
import review_xfoil as rx  # noqa: E402
import flapjacks_bem as fb  # noqa: E402
import glob  # noqa: E402

RES = os.path.join(ROOT, "xfoil", "results")
rx.HINGE_XC = 0.794
RE, NCRIT, ALPHA = 70000, 5.0, 4.0
DELTAS = [-10, -7.5, -5, -2.5, 0, 2.5, 5, 7.5, 10]
CFD = {"C1 steady, delta 0": (0, 0.476), "C1 steady, delta +10": (10, 1.099), "C1 steady, delta -10": (-10, 0.054)}
CFD_C2_PEAK, CFD_C2_RMS = 0.96, 0.85
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})


def xfoil_ch(d):
    # delta 0: a 0.01 deg deflection, so XFOIL stores the hinge for FMOM (a 0 deg FLAP leaves it at y = 0)
    cmds = rx._geom(d if d else 0.01) + rx._visc(RE, NCRIT, None) + ["ALFA 1", "ALFA 2", "ALFA 3", "ALFA %.2f" % ALPHA]
    cmds += ["FMOM", "CPWR cp.txt", "DUMP d.txt"]
    so, f = rx._run(cmds, ("cp.txt",))
    fm = [l for l in so.splitlines() if "Hinge moment/span" in l]
    hy = [l for l in so.splitlines() if "Flap hinge x,y :" in l]
    ch_fmom = float(fm[-1].split("=")[1].split()[0]) if fm else np.nan
    xh, yh = map(float, hy[-1].split(":")[1].split()) if hy else (rx.HINGE_XC, np.nan)
    cp = np.array([list(map(float, l.split()[:3])) for l in f["cp.txt"].splitlines() if rx._isnum(l)])
    # own integration: panels between consecutive surface points (XFOIL order: TE -> upper -> LE -> lower -> TE)
    x, y, c = cp[:, 0], cp[:, 1], cp[:, 2]
    M = 0.0
    for i in range(len(x) - 1):
        xm, ym = 0.5 * (x[i] + x[i + 1]), 0.5 * (y[i] + y[i + 1])
        if xm < xh:
            continue
        dx, dy = x[i + 1] - x[i], y[i + 1] - y[i]
        nx, ny = dy, -dx                     # outward normal for clockwise-from-TE-over-the-top ordering
        cpm = 0.5 * (c[i] + c[i + 1])
        fx, fy = -cpm * nx, -cpm * ny
        M += (xm - xh) * fy - (ym - yh) * fx  # counter-clockwise +
    return dict(flap_deg=d, Ch_FMOM=ch_fmom, Ch_own=-M, hinge_y=yh,      # own: clockwise + = TE down
                CL=_cl(so))


def _cl(so):
    v = [l for l in so.splitlines() if l.strip().startswith("a =") and "CL =" in l]
    return float(v[-1].split("CL =")[1].split()[0]) if v else np.nan


def bem_qc2():
    """BEM case E at D7: returns r, W, c on 60 elements (BEM, rho 1.2)."""
    r, c, tw, R, Rhub = fb.read_blade(os.path.join(ROOT, "inputs", "FlapJacks_blade_stations_from_qpr.csv"), None, 0.130)
    files = sorted(glob.glob(os.path.join(ROOT, "xfoil", "2 - XFOIL polars", "sd7062_re*k.pol")))
    AR = min((R - Rhub) / np.mean(c), 50.0); cdmax = 1.11 + 0.018 * AR
    ps = []
    for f in files:
        a, cl, cd, Re = fb.read_polar(f, None); ps.append(fb.Polar360(a, cl, cd, Re, cdmax, f))
    s = fb.run_rotor(r, c, tw + 0.19, R, Rhub, fb.PolarSet(ps), 5.0, 7.0, 0.0, 3, 1.225, 1.5e-5, 60, True, True)
    Om = 7.0 * 5.0 / R
    sp = pd.DataFrame(s["span"])
    sp["W"] = np.sqrt((5.0 * (1 - sp.a)) ** 2 + (Om * sp.r * (1 + sp.ap)) ** 2)
    return sp


def dim(ch, sp, r0, r1, rho=1.225):
    """Hinge moment in N*mm over r0..r1 for a constant Ch (hand calc on XFOIL Ch and BEM W)."""
    rr = np.linspace(r0, r1, 200)
    W = np.interp(rr, sp.r, sp.W); c = np.interp(rr, sp.r, sp.chord)
    return ch * np.trapezoid(0.5 * rho * W ** 2 * c ** 2, rr) * 1000


def section_check():
    """Section check at r 0.516 m (the CFD flap mid-span): flap hinge moment from CFD C1-1 surface Cp (8 bins over the flap)
    vs XFOIL Cp at alpha 4 on the same bins. Thin-section estimate, Ch (+ = TE up) = int (Cp_lower - Cp_upper)(x - xh) dx."""
    t = pd.read_csv(os.path.join(ROOT, r"results\course\Case1_steady_rotor\data\C1_surface_cp_C1-1_r516.csv"))
    f = t[t.x_over_c > rx.HINGE_XC]
    xs = f.x_over_c.values
    _, ff = rx._run(rx._geom(0.01) + rx._visc(RE, NCRIT, None) + ["ALFA 2", "ALFA %.2f" % ALPHA, "CPWR cp.txt"], ("cp.txt",))
    cp = np.array([list(map(float, l.split()[:3])) for l in ff["cp.txt"].splitlines() if rx._isnum(l)])
    ile = int(np.argmin(cp[:, 0])); up = cp[:ile + 1][::-1]; lo = cp[ile:]
    cu = np.interp(xs, up[:, 0], up[:, 2]); cl = np.interp(xs, lo[:, 0], lo[:, 2])
    S = pd.DataFrame(dict(x_over_c=xs, Cp_upper_CFD=f.Cp_upper.values, Cp_lower_CFD=f.Cp_lower.values,
                          Cp_upper_XFOIL=cu, Cp_lower_XFOIL=cl))
    S.to_csv(os.path.join(RES, "hinge_section_check_r516.csv"), index=False)
    ch_cfd = np.trapezoid((S.Cp_lower_CFD - S.Cp_upper_CFD) * (xs - rx.HINGE_XC), xs)
    ch_xf = np.trapezoid((S.Cp_lower_XFOIL - S.Cp_upper_XFOIL) * (xs - rx.HINGE_XC), xs)
    print("Section check r 0.516 m, same 8 bins: Ch CFD C1-1 %.5f, XFOIL %.5f, ratio %.2f" % (ch_cfd, ch_xf, ch_cfd / ch_xf))
    print(S.round(3).to_string())


def main():
    rows = [xfoil_ch(d) for d in DELTAS]
    H = pd.DataFrame(rows)
    sp = bem_qc2()
    for lab, (r0, r1) in (("CFDspan", (0.46, 0.57)),):
        H["M_Nmm_%s" % lab] = [dim(ch, sp, r0, r1) for ch in H.Ch_FMOM]
    mid = sp.iloc[(sp.r - 0.515).abs().argmin()]
    H["source"] = "XFOIL (Ch); hand calc with BEM W (N*mm)"
    H.to_csv(os.path.join(RES, "hinge_moment.csv"), index=False)
    pd.set_option("display.width", 220)
    print(H.round(5).to_string())
    print("CFD/XFOIL ratio (CFD span): d0 %.2f, d+10 %.2f, d-10 %.2f" % (0.476 / H.M_Nmm_CFDspan[4], 1.099 / H.M_Nmm_CFDspan[8], 0.054 / H.M_Nmm_CFDspan[0]))
    print("BEM D7 at r 0.515 m: alpha %.2f deg, Re %.0f, W %.2f m/s, chord %.1f mm" % (mid.alpha, mid.Re, mid.W, mid.chord * 1000))

    section_check()

    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    ax.plot(H.flap_deg, H.M_Nmm_CFDspan, "o-", color="#1f5fa8", label="XFOIL Ch × BEM q c², flap r 0.46–0.57 m (73–91 % R); + = TE pushed up")
    for lab, (d, m) in CFD.items():
        ax.plot(d, m, "k^", ms=8)
    ax.plot([], [], "k^", label="CFD Case 1 steady (coarse mesh, Student licence)")
    ax.axhline(CFD_C2_PEAK, color="#c0392b", ls=":", lw=1.2, label="CFD Case 2 ramp to +10°: peak 0.96 N·mm")
    ax.axhline(CFD_C2_RMS, color="#e07b20", ls=":", lw=1.2, label="CFD Case 2: RMS 0.85 N·mm")
    ax.set_xlabel("flap δ, deg (+ = TE down)"); ax.set_ylabel("hinge moment, N·mm (+ = pushes TE up)")
    ax.grid(alpha=0.3); ax.legend(fontsize=7, loc="upper left")
    ax.set_title("Flap hinge moment: XFOIL (2D, α 4°, Re 70k) vs CFD (3D rotor, D7)", fontsize=10)
    fig.text(0.01, 0.01, "XFOIL 6.99 FMOM, hinge x/c 0.794 mid-thickness, no gap, pressure only. Dimensional: hand calc with BEM D7 "
             "relative speed (ρ 1.225). CFD: aerodynamic only.", fontsize=6.5, style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(RES, "figures", "hinge_moment.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
