r"""BEM step 7 (9 Dec 2026): full-scale validation of the in-house BEM solver on the NREL 5-MW reference rotor.

The solver (inputs\flapjacks_bem.solve_element, unchanged) is run on the public NREL 5-MW blade:
  - blade: OpenFAST r-test 5MW_Baseline\NRELOffshrBsline5MW_AeroDyn_blade.dat (twist, chord, airfoil ID per node),
    hub radius 1.5 m, tip radius 63 m, 3 blades, the 17 AeroDyn elements of Jonkman et al. (2009) Table 2-1
    (element centres at the AeroDyn v15 interior nodes, r = 1.5 m + BlSpn);
  - airfoils: OpenFAST r-test 5MW_Baseline\Airfoils\*.dat, 360-deg tables already corrected for rotational stall
    delay and Viterna-extended by NREL (Cylinder1, Cylinder2, DU40, DU35, DU30, DU25, DU21, NACA64; order from the
    AeroDyn primary file); one table per airfoil, no Re dependence;
  - Prandtl tip and hub loss, Buhl correction (as in all FlapJacks BEM runs); rho 1.225; pitch 0.
Reference values (Jonkman, Butterfield, Musial, Scott 2009, NREL/TP-500-38060):
  - peak power coefficient 0.482 at TSR 7.55, pitch 0.0 deg, from FAST with AeroDyn at 8 m/s (Section 7.1);
  - rated mechanical power 5.296610 MW at the rated rotor speed 12.1 rpm (rated wind 11.4 m/s; Table 1-1, Section 7).
Not modelled here: precone 2.5 deg, shaft tilt 5 deg, blade flexibility (all present in the FAST reference).
Raw files: bem\data\raw\nrel5mw_openfast\ (OpenFAST r-test, Apache-2.0) and bem\data\raw\nrel5mw_ref\ (report PDF).
Outputs: bem\results\bem_nrel5mw_validation.csv, bem\results\figures\bem_nrel5mw_validation.png
"""
import math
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
sys.path.insert(0, os.path.join(ROOT, "inputs"))
import flapjacks_bem as fb  # noqa: E402

RAW = os.path.join(ROOT, "bem", "data", "raw", "nrel5mw_openfast")
RES = os.path.join(ROOT, "bem", "results")
AF_ORDER = ["Cylinder1", "Cylinder2", "DU40_A17", "DU35_A17", "DU30_A17", "DU25_A17", "DU21_A17", "NACA64_A17"]
R, RHUB, B, RHO = 63.0, 1.5, 3, 1.225
REF_CP, REF_TSR = 0.482, 7.55          # Jonkman et al. 2009, Section 7.1 (FAST with AeroDyn, 8 m/s, pitch 0)
REF_PMECH, V_RATED, RPM_RATED = 5.296610e6, 11.4, 12.1   # rated mechanical power, Section 7 / Table 1-1


def read_blade():
    rows = []
    for line in open(os.path.join(RAW, "NRELOffshrBsline5MW_AeroDyn_blade.dat")):
        tok = line.split()
        if len(tok) >= 16 and re.match(r"^-?\d", tok[0]):
            rows.append([float(tok[0]), float(tok[4]), float(tok[5]), int(tok[6])])
    a = np.array(rows)
    a = a[np.unique(a[:, 0].round(3), return_index=True)[1]]   # drop the 61.4999/61.5 duplicate
    return a  # BlSpn, twist, chord, AFID


def read_af(name):
    lines = open(os.path.join(RAW, name + ".dat")).read().splitlines()
    i = next(k for k, l in enumerate(lines) if "NumAlf" in l)
    n = int(lines[i].split()[0])
    tab = []
    for l in lines[i + 1:]:
        tok = l.split()
        if not tok or tok[0].startswith("!"):
            continue
        tab.append([float(x) for x in tok[:3]])
        if len(tab) == n:
            break
    return np.array(tab)


class TablePolar:
    """(alpha_rad, Re) -> (cl, cd) from one 360-deg table; Re is ignored, as in the reference model."""

    def __init__(self, t):
        self.a, self.cl, self.cd = t[:, 0], t[:, 1], t[:, 2]

    def __call__(self, alpha_rad, Re):
        a = (math.degrees(alpha_rad) + 180.0) % 360.0 - 180.0
        return float(np.interp(a, self.a, self.cl)), float(np.interp(a, self.a, self.cd))


def elements(bl):
    """Jonkman 2009 Table 2-1 layout: centres at the interior AeroDyn nodes, widths from the 1.5 m hub to 63 m."""
    rm = RHUB + bl[1:-1, 0]
    edges = [RHUB]
    for r in rm:
        edges.append(2 * r - edges[-1])
    edges = np.array(edges)
    return rm, np.diff(edges), bl[1:-1, 2], bl[1:-1, 1], bl[1:-1, 3].astype(int), edges


def rotor(V, tsr, pitch_deg=0.0, n_fine=None):
    bl = read_blade()
    pol = {k + 1: TablePolar(read_af(n)) for k, n in enumerate(AF_ORDER)}
    rm, dr, c, tw, af, edges = elements(bl)
    if n_fine:  # sensitivity: finer elements, airfoil of the containing reference element
        e = RHUB + (R - RHUB) * np.linspace(0, 1, n_fine + 1)
        r2 = 0.5 * (e[1:] + e[:-1])
        idx = np.clip(np.searchsorted(edges, r2) - 1, 0, len(rm) - 1)
        rm, dr = r2, np.diff(e)
        c = np.interp(rm, RHUB + bl[:, 0], bl[:, 2])
        tw = np.interp(rm, RHUB + bl[:, 0], bl[:, 1])
        af = af[idx]
    Om = tsr * V / R
    T = Q = 0.0
    failed = 0
    for ri, dri, ci, ti, ai in zip(rm, dr, c, tw, af):
        s = fb.solve_element(ri, ci, math.radians(ti + pitch_deg), V, Om, B, R, RHUB, pol[ai], 1e6, True, True)
        if s is None:
            failed += 1
            continue
        W = math.hypot(V * (1 - s["a"]), Om * ri * (1 + s["ap"]))
        q = 0.5 * RHO * W * W * ci
        T += B * q * s["cn"] * dri
        Q += B * q * s["ct"] * ri * dri
    A = math.pi * R * R
    P = Q * Om
    return dict(V=V, tsr=tsr, rpm=Om * 60 / (2 * math.pi), Cp=P / (0.5 * RHO * V ** 3 * A),
                Ct=T / (0.5 * RHO * V ** 2 * A), P_W=P, T_N=T, failed=failed)


def main():
    bl = read_blade()
    rm, dr, *_ = elements(bl)
    assert abs(dr.sum() - (R - RHUB)) < 1e-3 and len(rm) == 17, (dr.sum(), len(rm))
    rows = [dict(case="17 el. (Jonkman layout)", **rotor(8.0, t)) for t in np.arange(3.0, 12.01, 0.25)]
    rows += [dict(case="60 el. (sensitivity)", **rotor(8.0, t, n_fine=60)) for t in np.arange(3.0, 12.01, 0.25)]
    df = pd.DataFrame(rows)
    rated_tsr = RPM_RATED * 2 * math.pi / 60 * R / V_RATED
    rated = rotor(V_RATED, rated_tsr)
    rated60 = rotor(V_RATED, rated_tsr, n_fine=60)
    df["source"] = "BEM (flapjacks_bem.solve_element) on NREL 5-MW OpenFAST tables, rho 1.225, pitch 0"
    df.to_csv(os.path.join(RES, "bem_nrel5mw_validation.csv"), index=False)

    out = []
    for case, g in df.groupby("case", sort=False):
        k = g.Cp.idxmax()
        tf = np.linspace(g.tsr.min(), g.tsr.max(), 2001)
        cpf = np.interp(tf, g.tsr, g.Cp)
        out.append((case, cpf.max(), tf[cpf.argmax()], int(g.failed.sum())))
        print(f"{case}: Cp max {cpf.max():.4f} at TSR {tf[cpf.argmax()]:.2f} (grid max {g.Cp[k]:.4f} at {g.tsr[k]:.2f}); "
              f"failed elements {int(g.failed.sum())}")
    print(f"rated: TSR {rated_tsr:.3f}, P {rated['P_W']/1e6:.4f} MW (60 el. {rated60['P_W']/1e6:.4f}), "
          f"T {rated['T_N']/1e3:.1f} kN, Cp {rated['Cp']:.4f}; reference P {REF_PMECH/1e6:.4f} MW "
          f"-> {100*(rated['P_W']/REF_PMECH-1):+.2f} %")
    cp17 = out[0][1]
    print(f"Cp max vs reference: {100*(cp17/REF_CP-1):+.2f} %; TSR at max {out[0][2]:.2f} vs {REF_TSR}")
    pd.DataFrame([dict(item="Cp max", BEM_17el=out[0][1], BEM_60el=out[1][1], reference=REF_CP),
                  dict(item="TSR at Cp max", BEM_17el=out[0][2], BEM_60el=out[1][2], reference=REF_TSR),
                  dict(item="Mechanical power at 11.4 m/s, 12.1 rpm, MW", BEM_17el=rated["P_W"] / 1e6,
                       BEM_60el=rated60["P_W"] / 1e6, reference=REF_PMECH / 1e6),
                  dict(item="Thrust at 11.4 m/s, 12.1 rpm, kN (BEM only)", BEM_17el=rated["T_N"] / 1e3,
                       BEM_60el=rated60["T_N"] / 1e3, reference=float("nan"))]
                 ).assign(source="BEM vs Jonkman et al. 2009 (NREL/TP-500-38060), FAST with AeroDyn"
                          ).to_csv(os.path.join(RES, "bem_nrel5mw_validation_summary.csv"), index=False)

    fig, (a1, a2) = plt.subplots(1, 2, figsize=hs.fs(11, 4.3))
    for case, g in df.groupby("case", sort=False):
        ls = "-" if case.startswith("17") else "--"
        a1.plot(g.tsr, g.Cp, ls, color="#0072B2", label=f"BEM, {case}")
        a2.plot(g.tsr, g.Ct, ls, color="#0072B2", label=f"BEM, {case}")
    a1.plot(REF_TSR, REF_CP, "ks", ms=8, label="NREL reference: Cp max 0.482 at TSR 7.55\n(FAST + AeroDyn, Jonkman et al. 2009)")
    a1.set_ylim(0, 0.55); a1.set_xlabel("TSR"); a1.set_ylabel("Cp"); a1.grid(alpha=0.3); a1.legend(fontsize="small", loc="lower center")
    a1.set_title("(a) Power coefficient, 8 m/s, pitch 0")
    a2.set_xlabel("TSR"); a2.set_ylabel("Ct"); a2.grid(alpha=0.3); a2.legend(fontsize="small", loc="lower right")
    a2.set_title("(b) Thrust coefficient (BEM only; no published curve used)")
    fig.text(0.01, 0.01, f"BEM: inputs\\flapjacks_bem.py solver, NREL 5-MW OpenFAST r-test blade and airfoil tables, rho 1.225, "
             f"no precone/tilt. Rated check: BEM {rated['P_W']/1e6:.3f} MW vs reference {REF_PMECH/1e6:.3f} MW mechanical at 11.4 m/s, 12.1 rpm.",
             fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(os.path.join(RES, "figures", "bem_nrel5mw_validation.png"), dpi=300)


if __name__ == "__main__":
    main()
