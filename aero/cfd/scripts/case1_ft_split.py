r"""Diagnostic: spanwise tangential force per blade split into pressure and viscous (skin-friction) parts,
plus mean / max y+ per span bin. Same face data, area sign and binning as post_case1.py.

Output: results\course\Case1_steady_rotor\data\C1_ft_split_<run>.csv (+ printed table)
Usage : python scripts\case1_ft_split.py --run C1-1-M2 C1-1-M3
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import post_case1 as pc  # noqa: E402


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--run", nargs="+", required=True); a = ap.parse_args()
    for run in a.run:
        df = pc.load(run)
        X = df[["x-coordinate", "y-coordinate", "z-coordinate"]].values
        A = df[["x-face-area", "y-face-area", "z-face-area"]].values
        s = (X - pc.P0) @ pc.E_S
        a_sign = -1.0 if np.sum(((X - (pc.P0 + s[:, None] * pc.E_S)) * A).sum(1)) < 0 else 1.0
        X, A, Am, Fp, Fv = pc.forces(df, a_sign)
        edges = np.linspace(0.130, 0.629, 26)
        rows = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (s >= lo) & (s < hi); w = hi - lo
            rows.append(dict(r_m=0.5 * (lo + hi), Ft_pressure=-Fp[m, 0].sum() / w, Ft_viscous=-Fv[m, 0].sum() / w,
                             Fn_pressure=Fp[m, 2].sum() / w, Fn_viscous=Fv[m, 2].sum() / w,
                             yplus_mean=df["y-plus"].values[m].mean(), yplus_max=df["y-plus"].values[m].max()))
        t = pd.DataFrame(rows); t["Ft_total"] = t.Ft_pressure + t.Ft_viscous
        t.to_csv(os.path.join(pc.OUT, "C1_ft_split_%s.csv" % run), index=False)
        print(run); print(t.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
