r"""Diagnostic for the Case 1 Cp deficit: split the CFD spanwise loads into "lift" and "drag" using the BEM
inflow (W, phi) at each radius, and compare with the BEM (XFOIL) Cl, Cd.

  Cl_eq = ( Fn cos(phi) + Ft sin(phi)) / (q c),   Cd_eq = ( Fn sin(phi) - Ft cos(phi)) / (q c),  q = 0.5 rho W^2
(the inverse of Ft = q c (Cl sin phi - Cd cos phi), Fn = q c (Cl cos phi + Cd sin phi)).

ASSUMPTION (label "CFD loads + BEM inflow"): the CFD inflow angle equals the BEM one. If the CFD induction is
stronger, phi is smaller and part of the apparent Cd_eq rise is really an inflow-angle difference; the
Cl_eq / Cd_eq values are therefore a diagnostic, not measured section coefficients.

Output: results\course\Case1_steady_rotor\data\C1_section_backout_<run>.csv (+ printed summary)
Usage : python scripts\case1_section_backout.py --run C1-1-M2 [C1-1-M3 ...]
"""
import argparse

import numpy as np
import pandas as pd

ROOT = r"C:\FlapJacks_CFD"
D = ROOT + r"\results\course\Case1_steady_rotor\data"
BEM_SPAN = ROOT + r"\case1\bem_rerun\bem_V5_p0_hub130_span_TSR7.csv"
RHO, V, RPM = 1.225, 5.0, 530.5


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--run", nargs="+", default=["C1-1-M2"]); a = ap.parse_args()
    b = pd.read_csv(BEM_SPAN)
    om = RPM * 2 * np.pi / 60
    for run in a.run:
        s = pd.read_csv(D + r"\C1_spanwise_%s.csv" % run)
        r = s.r_m.values
        m = (r >= b.r_m.min()) & (r <= b.r_m.max())
        r = r[m]; Fn = s.Fn_N_per_m.values[m]; Ft = s.Ft_N_per_m.values[m]
        c = np.interp(r, b.r_m, b.chord_mm) / 1000
        aa = np.interp(r, b.r_m, b.a); ap_ = np.interp(r, b.r_m, b.a_prime)
        ua, ut = V * (1 - aa), om * r * (1 + ap_)
        phi = np.arctan2(ua, ut); q = 0.5 * RHO * (ua ** 2 + ut ** 2)
        cl = (Fn * np.cos(phi) + Ft * np.sin(phi)) / (q * c)
        cd = (Fn * np.sin(phi) - Ft * np.cos(phi)) / (q * c)
        out = pd.DataFrame(dict(r_m=r, phi_deg_BEM=np.degrees(phi), Cl_eq_CFD_BEMinflow=cl, Cd_eq_CFD_BEMinflow=cd,
                                Cl_BEM_XFOIL=np.interp(r, b.r_m, b.Cl), Cd_BEM_XFOIL=np.interp(r, b.r_m, b.Cd),
                                Re_BEM=np.interp(r, b.r_m, b.Re)))
        out.to_csv(D + r"\C1_section_backout_%s.csv" % run, index=False)
        print(run); print(out.round(4).to_string(index=False))
        w = (r > 0.2) & (r < 0.6)
        print("r 0.2-0.6 m mean: Cl_eq %.3f vs BEM %.3f | Cd_eq %.4f vs BEM %.4f" % (
            cl[w].mean(), out.Cl_BEM_XFOIL[w].mean(), cd[w].mean(), out.Cd_BEM_XFOIL[w].mean()))


if __name__ == "__main__":
    main()
