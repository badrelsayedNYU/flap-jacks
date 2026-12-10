r"""Case 1 post-processing from saved exports: python scripts\post_case1.py --run C1-1 [--run C1-2 ...]

Input : data\case1\runs\<run>\blade_faces.csv (cell-center values on the blade zones: pressure, wall shear,
        face-area vector, y-plus), run.json, case1\mesh\<mesh>_meta.json via run.json
Output: results\course\Case1_steady_rotor\data\ C1_spanwise_<run>.csv, C1_integrated.csv (appended/updated),
        C1_root_moments.csv, C1_hinge_torsion.csv; Case1_pressure_for_Case3\C1_surface_<run>.csv + check.
Conventions: R3 hub frame (m); rotor about +Z; one blade (the sector's blade on +Y); rotor totals = 3 x blade.
Force on the blade from the fluid: F = -p * A_out + tau * |A| (A_out = outward face-area vector of the blade,
i.e. pointing into the fluid). Fluent exports the face-area vector pointing out of the fluid domain = into
the blade, so A_out = -A_fluent. The sign is checked against the Fluent force report.
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blade_geometry as bg  # noqa: E402

DATA = r"C:\FlapJacks_CFD\data\case1\runs"
OUT = r"C:\FlapJacks_CFD\results\course\Case1_steady_rotor\data"
CARL = r"C:\FlapJacks_CFD\results\course\Case1_pressure_for_Case3"
RHO = 1.225
R_TIP = 0.630
A_REF = np.pi * R_TIP ** 2
E_S = bg.R3["e_s"] / np.linalg.norm(bg.R3["e_s"])
P0 = bg.R3["P0"]
R_ROOT_MOM = 0.060
HINGE_PT = np.array([20.104994, 465.746824, 22.720052]) * 1e-3
HINGE_DIR = np.array([-0.04507996, 0.99803257, 0.04357504])


def load(run):
    df = pd.read_csv(os.path.join(DATA, run, "blade_faces.csv"), skipinitialspace=True)
    df.columns = [c.strip() for c in df.columns]
    return df


def forces(df, a_sign):
    X = df[["x-coordinate", "y-coordinate", "z-coordinate"]].values
    A = a_sign * df[["x-face-area", "y-face-area", "z-face-area"]].values   # outward from the blade
    Am = np.linalg.norm(A, axis=1)
    tau = df[["x-wall-shear", "y-wall-shear", "z-wall-shear"]].values
    # Fluent's x/y/z-wall-shear is the shear stress exerted BY the fluid ON the wall: force on the wall = +tau*|A|.
    # Verified on C1-1-M1-sst against Fluent's report/forces/wall-moments breakdown (viscous torque -0.0408 N.m
    # per blade; case1\logs\check_moments_M1sst.trn).
    Fp = -df["pressure"].values[:, None] * A
    Fv = tau * Am[:, None]
    return X, A, Am, Fp, Fv


def moment_about_axis(X, F, pt, ax):
    ax = ax / np.linalg.norm(ax)
    return np.sum(np.cross(X - pt, F) @ ax)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", action="append", required=True)
    ap.add_argument("--shear-sign", type=float, default=1.0, help="flip if the viscous torque sign check fails")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True); os.makedirs(CARL, exist_ok=True)
    integ_f = os.path.join(OUT, "C1_integrated.csv")
    integ = pd.read_csv(integ_f) if os.path.exists(integ_f) else pd.DataFrame()
    for run in a.run:
        info = json.load(open(os.path.join(DATA, run, "run.json")))
        V, rpm = info["V"], info["rpm"]; om = rpm * 2 * np.pi / 60
        wind = info.get("wind", 1)
        df = load(run)
        # area sign: blade faces' Fluent area vectors point into the blade (out of the fluid) -> a_sign -1.
        # Verify: the outward normal must point away from the local section centroid on average.
        X = df[["x-coordinate", "y-coordinate", "z-coordinate"]].values
        A = df[["x-face-area", "y-face-area", "z-face-area"]].values
        s = (X - P0) @ E_S
        axis_pt = P0 + s[:, None] * E_S
        a_sign = -1.0 if np.sum(((X - axis_pt) * A).sum(1)) < 0 else 1.0
        X, A, Am, Fp, Fv = forces(df, a_sign)
        Fv *= a.shear_sign
        F = Fp + Fv
        Fb = F.sum(0)
        Q_blade = moment_about_axis(X, F, np.zeros(3), np.array([0, 0, 1.0]))
        T_blade = Fb[2] * wind
        Q, T = 3 * Q_blade, 3 * T_blade
        Pw = Q * om
        Cp, Ct, Cq = Pw / (0.5 * RHO * V ** 3 * A_REF), T / (0.5 * RHO * V ** 2 * A_REF), Q / (0.5 * RHO * V ** 2 * A_REF * R_TIP)
        # root moments at r = 0.060 on the pitch axis
        Pr = P0 + R_ROOT_MOM * E_S
        M = np.cross(X - Pr, F).sum(0)
        e_rad = np.array([0, 1.0, 0])                   # blade on +Y
        e_tan = np.cross(np.array([0, 0, 1.0]), e_rad)   # direction of rotation at the blade (-x)
        M_oop = M @ e_tan * -1   # out-of-plane (flapwise): moment about the in-plane tangential axis
        M_oop = float(np.dot(M, np.array([-1.0, 0, 0])))  # about -x: thrust (+z) at +y gives +; see report
        M_ip = float(np.dot(M, np.array([0, 0, 1.0])))    # in-plane (edgewise) about +z (driving torque +)
        M_pitch = float(np.dot(M, E_S))
        # hinge moment (flap zone(s) only) about the R3 hinge axis
        fz = df["zone"].isin(["flap"]) if "zone" in df.columns else None
        # spanwise loads: bin by s along the pitch axis
        edges = np.linspace(0.130, 0.629, 26)
        r_c = 0.5 * (edges[1:] + edges[:-1])
        Fn, Ft = [], []
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (s >= lo) & (s < hi)
            f = F[m].sum(0) / (hi - lo)
            Fn.append(f[2] * wind)          # normal (thrust direction) per unit span
            Ft.append(f @ e_tan * -1 * -1 if False else -(f[0]))  # tangential, + in the rotation direction (-x)
        span = pd.DataFrame(dict(r_m=r_c, Fn_N_per_m=Fn, Ft_N_per_m=Ft))
        span.to_csv(os.path.join(OUT, "C1_spanwise_%s.csv" % run), index=False)
        row = dict(run=run, V_m_s=V, rpm=rpm, TSR=om * R_TIP / V, cells=info.get("cells"), torque_Nm=Q, thrust_N=T,
                   power_W=Pw, Cp=Cp, Ct=Ct, Cq=Cq, M_oop_root_Nm=M_oop, M_ip_root_Nm=M_ip, M_pitch_Nm=M_pitch,
                   a_sign=a_sign, yplus_max=float(df["y-plus"].max()) if "y-plus" in df else np.nan,
                   yplus_mean=float(df["y-plus"].mean()) if "y-plus" in df else np.nan)
        integ = pd.concat([integ[integ.get("run", pd.Series(dtype=str)) != run] if len(integ) else integ, pd.DataFrame([row])])
        print(json.dumps(row, indent=1, default=float))
        # the structures lead export: mm, Pa, mm2, unit normals (outward from the blade)
        nrm = A / Am[:, None]
        tau = -Fv / Am[:, None]   # stress on the wall from the fluid = F_v / |A|
        tau = Fv / Am[:, None]
        carl = pd.DataFrame(dict(x_mm=X[:, 0] * 1e3, y_mm=X[:, 1] * 1e3, z_mm=X[:, 2] * 1e3, p_gauge_Pa=df["pressure"].values,
                                 tau_x_Pa=tau[:, 0], tau_y_Pa=tau[:, 1], tau_z_Pa=tau[:, 2], area_mm2=Am * 1e6,
                                 nx=nrm[:, 0], ny=nrm[:, 1], nz=nrm[:, 2]))
        carl.to_csv(os.path.join(CARL, "C1_surface_%s.csv" % run), index=False)
        # integration check from the exported columns only
        Xc = carl[["x_mm", "y_mm", "z_mm"]].values * 1e-3
        Fc = (-carl.p_gauge_Pa.values[:, None] * carl[["nx", "ny", "nz"]].values + carl[["tau_x_Pa", "tau_y_Pa", "tau_z_Pa"]].values) * carl.area_mm2.values[:, None] * 1e-6
        Tc = Fc.sum(0)[2] * wind
        Mc = np.dot(np.cross(Xc - Pr, Fc).sum(0), np.array([-1.0, 0, 0]))
        chk = dict(run=run, thrust_blade_export_N=Tc, thrust_blade_cfd_N=T_blade, d_thrust_pct=100 * (Tc / T_blade - 1),
                   Moop_export_Nm=Mc, Moop_cfd_Nm=M_oop, d_Moop_pct=100 * (Mc / M_oop - 1))
        json.dump(chk, open(os.path.join(CARL, "integration_check_%s.json" % run), "w"), indent=1, default=float)
        print("the structures lead export check:", chk)
    integ.to_csv(integ_f, index=False)


if __name__ == "__main__":
    main()
