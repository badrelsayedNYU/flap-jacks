r"""Review R4.2-R4.4 (7 Dec 2026 review): strip-theory flap gain, Pitt-Peters dynamic inflow (collective vs cyclic),
rig-speed plant. Python only; no Fluent, no the controls lead files (R4.1 check of his Dec 7 package: review_R4_controls_check.py).

Inputs
  XFOIL (existing results, inputs\flap_results.csv): flapped SD7062, hinge x/c 0.794, alpha 4 deg, Re 50k / 70k, Ncrit 5
        (8 Dec: XFOIL 6.99 reproduces the file at Ncrit 5, not 9, although inputs\run70k.log prints Ncrit 9),
        delta -10 ... +10 deg -> dCl(delta). Ncrit-9 / 1.2 flap gains from XFOIL 6.99: review_R4_xfoil_flap.py; alpha 4 deg matches the BEM section alpha over the flap span (3.96-4.25 deg).
  BEM (case1\bem_rerun\bem_V5_p0_hub130_span_TSR7.csv; V 5, rho 1.225, hub 0.130, TSR 7, polars sd7062_re50k/70k.pol,
        which are XFOIL Ncrit 5): a, a', alpha, Cl per element -> W, phi, q.
  Lift slope a_alpha: from the same Ncrit-5 polars (Re-interpolated), +-1 deg around the BEM alpha.
  Geometry: flap span r = 0.460-0.572 m (blade_geometry.R3 flap_in / flap_out), moment reference r0 = 0.060 m.
Model (linear perturbation about the BEM D7 operating point; every result labelled "model")
  Element normal force per unit span f = k_d(r) delta_b - k_v(r) dv(r, psi_b),
     k_d = q c cos(phi) dCl/ddelta  (flap span only),  k_v = q c cos(phi) (a_alpha cos(phi) + 2 Cl sin(phi)) / W.
  Shed wake: k_d x Theodorsen flapped-aerofoil function (case2_sine.theodorsen, hinge 0.794), k_v x C(k); k = w c / 2W per
     element at the rotating-frame frequency w.
  Inflow (Pitt-Peters, axial flow chi = 0): dv = OmegaR [l0 + (r/R)(lc cos psi + ls sin psi)],
     L M dl/dpsi + l = L C,  L = (1/V_eff) diag(1/2, 2, 2),  M = diag(128/(75 pi), 64/(45 pi), 64/(45 pi))
     (Pitt & Peters 1981 / Peters & HaQuang 1988 as summarised in the BladeAD documentation; the classical
     impermeable-disc apparent masses 8/(3 pi), 16/(45 pi) are run as a sensitivity), C = (C_T, C_Mc, C_Ms) normalised by
     rho A (Omega R)^2 [R]; V_eff Omega R = V (1 - 2a) for perturbations of a wind turbine (momentum T = 2 rho A v (V - v)),
     a from the rotor C_T (BEM 0.826; CFD 0.901 as sensitivity).
  Closed forms (blade 0, phasors):
     collective G_col(w) = Kd_M - Kv0_M 3 g0 Kd_T / (i tau0 w + 1 + 3 g0 Kv0_T)
     cyclic     G_cyc(w) = Kd_M - Kv1_M 1.5 g1 Kd_r / (i tau1 (w - Omega) + 1 + 1.5 g1 Kv1_r)   (progressive cyclic:
                delta_b = delta sin(w t + 2 pi b / 3); at w = Omega the inflow harmonics are steady in the fixed frame)
     with g0 = 1/(2 rho A V(1-2a)), g1 = 2/(rho A R V(1-2a)), tau0 = M11/2 R/(V(1-2a)), tau1 = 2 M22 R/(V(1-2a)),
     K..._T = int k dr, K..._M = int k (r - r0) dr, K..._r = int k r dr, Kv1 with the extra (r/R) weight.
Validation check (review R4.3): model collective at 1P vs C2-2 (amplitude ratio 1.29 vs the Case 1 steady slope 0.0354,
phase -0.6 deg M_oop; thrust 1.28, -2.0 deg). A mismatch > 15 % is reported, not tuned away.
Outputs: results\review\R4_plant\data\  R4_strip_gain.csv, R4_model_summary.csv, bode_collective_cyclic.csv,
                                        R4_leadlag_fits.csv
         results\review\R4_plant\figures\ R4_bode_collective_cyclic.png, R4_strip_gain.png
Usage  : .venv\Scripts\python.exe scripts\review_R4_plant.py
"""
import os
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
from scipy.optimize import least_squares  # noqa: E402
from scipy.special import hankel2  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, r"C:\FlapJacks_CFD\case1\bem_rerun")
import blade_geometry as bg  # noqa: E402
import flapjacks_bem as fb  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
OUT = ROOT + r"\results\review\R4_plant"
FIG, DAT = OUT + r"\figures", OUT + r"\data"
RHO, R, R0, RHUB = 1.225, 0.630, 0.060, 0.130
A = np.pi * R ** 2
FL_IN, FL_OUT = bg.R3["flap_in"], bg.R3["flap_out"]
XC_H = 0.794
CFD = dict(steady_slope=0.0354, steady_up=0.03336, steady_dn=0.03736, oneP_gain=0.04570, oneP_phase=-0.64,
           ratio=1.29, thrust_ratio=1.28, thrust_phase=-2.0, Kss=0.029515, b=0.378707, tau_f=0.417e-3, tau_i=0.14735,
           thrust_steady=None)


def theod(k):
    """Theodorsen flapped-aerofoil lift / quasi-steady (Theodorsen 1935 T-functions) and C(k); k > 0."""
    c = 2 * XC_H - 1; s = np.sqrt(1 - c * c); ac = np.arccos(c)
    T1 = -s * (2 + c * c) / 3 + c * ac; T4 = -ac + c * s; T10 = s + ac; T11 = ac * (1 - 2 * c) + s * (2 - c)
    k = np.maximum(k, 1e-6)
    Ck = hankel2(1, k) / (hankel2(1, k) + 1j * hankel2(0, k))
    clb = np.pi * (k * k * T1 - 1j * k * T4) + Ck * (2 * T10 + 1j * k * T11)
    return clb / (2 * T10), Ck


def xfoil_flap(Re):
    f = pd.read_csv(ROOT + r"\inputs\flap_results.csv")
    v = f[(f.case == "viscous") & (f.Re == Re)].sort_values("flap_deg")
    return v.flap_deg.values, v.Cl.values, v.Cd.values


def polars():
    ps = []
    for p in ("sd7062_re50k.pol", "sd7062_re70k.pol"):
        a, cl, cd, Re = fb.read_polar(ROOT + r"\case1\bem_rerun\\" + p)
        ps.append((Re, a, cl))
    return ps


def lift_slope(ps, alpha, Re):
    out = []
    for Re_, a, cl in ps:
        out.append((np.interp(alpha + 1, a, cl) - np.interp(alpha - 1, a, cl)) / np.radians(2))
    w = np.clip((Re - ps[0][0]) / (ps[1][0] - ps[0][0]), 0, 1)
    return out[0] + w * (out[1] - out[0])


class Plant:
    def __init__(self, V=5.0, tsr=7.0, Re_flap=70000, a_mean=None, Ct=0.826, mass="PP", dcl_dd=None, label=""):
        self.V, self.tsr, self.label = V, tsr, label
        self.Om = tsr * V / R
        b = pd.read_csv(ROOT + r"\case1\bem_rerun\bem_V5_p0_hub130_span_TSR7.csv")   # dimensionless state at TSR 7
        r = np.linspace(RHUB, 0.629, 400); dr = np.gradient(r)
        I = lambda col: np.interp(r, b.r_m, b[col])  # noqa: E731
        c = I("chord_mm") / 1000; a = I("a"); ap = I("a_prime"); al = I("alpha_deg"); Cl = I("Cl")
        ua, ut = V * (1 - a), self.Om * r * (1 + ap)
        W = np.hypot(ua, ut); phi = np.arctan2(ua, ut); q = 0.5 * RHO * W ** 2
        Re = RHO * W * c / 1.8375e-5
        ps = polars(); aa = np.array([lift_slope(ps, x, y) for x, y in zip(al, Re)])
        fd, fcl, _ = xfoil_flap(Re_flap)
        if dcl_dd is None:
            dcl_dd = (np.interp(10, fd, fcl) - np.interp(-10, fd, fcl)) / np.radians(20)
        self.dcl_dd = dcl_dd
        flap = (r >= FL_IN) & (r <= FL_OUT)
        self.r, self.dr, self.c, self.W = r, dr, c, W
        self.kd0 = np.where(flap, q * c * np.cos(phi) * dcl_dd, 0.0)
        self.kv0 = q * c * np.cos(phi) * (aa * np.cos(phi) + 2 * Cl * np.sin(phi)) / W
        if a_mean is None:
            a_mean = (1 - np.sqrt(1 - Ct)) / 2
        self.a_mean = a_mean
        Vm = V * (1 - 2 * a_mean)
        M11, M22 = (128 / (75 * np.pi), 64 / (45 * np.pi)) if mass == "PP" else (8 / (3 * np.pi), 16 / (45 * np.pi))
        self.tau0 = M11 * 0.5 * R / Vm; self.tau1 = M22 * 2.0 * R / Vm
        self.g0 = 1 / (2 * RHO * A * Vm); self.g1 = 2 / (RHO * A * R * Vm)
        self.alpha_mean, self.aa_mean = al[flap].mean(), aa[flap].mean()

    def K(self, w):
        k = np.abs(w) * self.c / (2 * self.W)
        Tf, Ck = theod(k)
        if w < 0:
            Tf, Ck = np.conj(Tf), np.conj(Ck)
        kd, kv = self.kd0 * Tf, self.kv0 * Ck
        r, dr = self.r, self.dr
        return dict(dT=np.sum(kd * dr), dM=np.sum(kd * (r - R0) * dr), dr_=np.sum(kd * r * dr),
                    v0T=np.sum(kv * dr), v0M=np.sum(kv * (r - R0) * dr),
                    v1M=np.sum(kv * (r / R) * (r - R0) * dr), v1r=np.sum(kv * (r / R) * r * dr))

    def col(self, f, qty="M"):
        w = 2 * np.pi * f; K = self.K(w)
        u0 = 3 * self.g0 * K["dT"] / (1j * self.tau0 * w + 1 + 3 * self.g0 * K["v0T"])
        if qty == "T":
            return 3 * (K["dT"] - K["v0T"] * u0)
        return K["dM"] - K["v0M"] * u0

    def cyc(self, f, qty="M"):
        w = 2 * np.pi * f; K = self.K(w)
        uc = 1.5 * self.g1 * K["dr_"] / (1j * self.tau1 * (w - self.Om) + 1 + 1.5 * self.g1 * K["v1r"])
        if qty == "hub":
            return 1.5 * (K["dr_"] - K["v1r"] * uc)        # fixed-frame hub moment per rad, at w - Omega
        return K["dM"] - K["v1M"] * uc

    def frozen(self):
        K = self.K(1e-9); return K["dM"]


def leadlag(s, Kss, b, tf, ti):
    return Kss * (1 + (1 + b) * ti * s) / ((1 + ti * s) * (1 + tf * s))


def fit_leadlag(f, G):
    s = 2j * np.pi * f

    def res(p):
        e = leadlag(s, *p) / G - 1
        return np.r_[e.real, e.imag]
    p0 = [abs(G[0]), 0.4, 1e-3, 0.1]
    sol = least_squares(res, p0, bounds=([0, -0.99, 0, 1e-4], [1, 10, 0.05, 5]))
    return sol.x, float(np.sqrt(np.mean(sol.fun ** 2)))


def main():
    os.makedirs(FIG, exist_ok=True); os.makedirs(DAT, exist_ok=True)
    D = 1 / np.radians(1)          # per rad -> per deg
    P = Plant(label="D7, BEM C_T 0.826, M per Pitt-Peters/HaQuang")
    f1 = P.Om / 2 / np.pi
    # ---- R4.2 strip gain
    rows = []
    for Re_ in (50000, 70000):
        fd, fcl, fcd = xfoil_flap(Re_)
        cl0 = np.interp(0, fd, fcl)
        for d in (-10, -5, 5, 10):
            dcl = np.interp(d, fd, fcl) - cl0
            Pd = Plant(Re_flap=Re_, dcl_dd=dcl / np.radians(d))
            rows.append(dict(Re=Re_, delta_deg=d, dCl_XFOIL=dcl, dCl_per_deg=dcl / d,
                             frozen_wake_Nm_per_deg=float(np.real(Pd.frozen())) / D, quasi_steady_Nm_per_deg=abs(Pd.col(1e-6)) / D,
                             source="XFOIL (inputs\\flap_results.csv, alpha 4, Ncrit 5) + BEM strip model"))
    S = pd.DataFrame(rows); S.to_csv(os.path.join(DAT, "R4_strip_gain.csv"), index=False)
    # thin-aerofoil bound over the actual flap span, no induction (A3 recomputed)
    th = np.arccos(1 - 2 * XC_H); dcl_th = 2 * (np.pi - th + np.sin(th))
    stn = pd.read_csv(bg.INP + r"\FlapJacks_blade_stations_from_qpr.csv")
    rr = np.linspace(FL_IN, FL_OUT, 200); cc = np.interp(rr, stn.r_m, stn.chord_mm) / 1000
    Om = P.Om; qq = 0.5 * RHO * (5 ** 2 + (Om * rr) ** 2)
    bound = np.trapezoid(qq * cc * dcl_th * (rr - R0), rr) / D
    bound_A3 = 0.5 * RHO * (5 ** 2 + (Om * 0.516) ** 2) * 0.0362 * dcl_th * (0.95 - 0.70) * R * 0.456 / D
    print("thin-aerofoil dCl/ddelta %.4f /deg; bound over actual flap span %.4f N.m/deg (A3 recomputed with 0.70-0.95 R: %.4f)"
          % (dcl_th / D, bound, bound_A3))
    print(S.round(5).to_string())

    fig, ax = plt.subplots(figsize=hs.fs(12, 5))
    bars = [("old SIL (assumed)", 0.0115, "#7f7f7f"), ("CFD C2-1 K_ss", CFD["Kss"], "#0072B2"),
            ("CFD Case 1 +10°", CFD["steady_up"], "#0072B2"), ("CFD Case 1 −10°", CFD["steady_dn"], "#0072B2"),
            ("CFD Case 1 mean", CFD["steady_slope"], "#0072B2"), ("CFD C2-2 1P (collective)", CFD["oneP_gain"], "#0072B2")]
    s70 = S[S.Re == 70000]
    for d in (-10, -5, 5, 10):
        rw = s70[s70.delta_deg == d].iloc[0]
        bars.append(("model quasi-steady %+d°" % d, rw.quasi_steady_Nm_per_deg, "#009E73"))
    bars += [("model frozen wake ±10°", float(np.real(P.frozen())) / D, "#009E73"),
             ("thin aerofoil, actual flap span (hand calc)", bound, "#E69F00"), ("A3 bound, 0.70–0.95 R (hand calc)", bound_A3, "#E69F00")]
    ax.barh([b_[0] for b_ in bars], [b_[1] for b_ in bars], color=[b_[2] for b_ in bars])
    for i, b_ in enumerate(bars):
        ax.text(b_[1], i, " %.4f" % b_[1], va="center", fontsize="small")
    ax.margins(x=0.1)  # room for the value labels
    ax.set_xlabel("steady root M_oop gain, N·m/deg (1 blade, about r = 0.060 m)"); ax.grid(alpha=0.3, axis="x")
    ax.set_title("R4.2: flap gain, strip theory with XFOIL ΔCl (Re 70k, α 4°, Ncrit 5) and BEM induction vs CFD and bounds")
    fig.text(0.99, 0.006, "blue = CFD (coarse mesh, Ansys Student licence); green = model; orange = hand calc; grey = assumed",
             ha="right", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(FIG, "R4_strip_gain.png"), dpi=300); plt.close(fig)

    # ---- R4.3 dynamics
    summ = []
    variants = [("D7 nominal (BEM C_T, PP/HaQuang M)", P),
                ("D7, CFD C_T 0.901", Plant(Ct=0.901)),
                ("D7, classical apparent mass 8/3pi, 16/45pi", Plant(mass="classic")),
                ("rig 3.32 m/s, XFOIL Re 50k", Plant(V=3.32, Re_flap=50000))]
    for lab, pl in variants:
        f1 = pl.Om / 2 / np.pi
        g0 = pl.col(1e-6); g1 = pl.col(f1); gt0 = pl.col(1e-6, "T"); gt1 = pl.col(f1, "T")
        c1 = pl.cyc(f1); h1 = pl.cyc(f1, "hub")
        summ.append(dict(variant=lab, V=pl.V, rpm=pl.Om * 30 / np.pi, f1P_Hz=f1, a_mean=pl.a_mean, tau0_s=pl.tau0, tau1_s=pl.tau1,
                         tau0_closed_loop_s=pl.tau0 / (1 + 3 * pl.g0 * pl.K(0)["v0T"].real),
                         dCl_per_deg=pl.dcl_dd / D, frozen_Nm_deg=float(np.real(pl.frozen())) / D,
                         col_steady_Nm_deg=abs(g0) / D, col_1P_Nm_deg=abs(g1) / D, col_1P_phase_deg=np.degrees(np.angle(g1)),
                         col_ratio_1P_steady=abs(g1) / abs(g0), thrust_ratio_1P_steady=abs(gt1) / abs(gt0),
                         thrust_1P_phase_deg=np.degrees(np.angle(gt1)), thrust_1P_N_deg=abs(gt1) / D,
                         cyc_1P_Nm_deg=abs(c1) / D, cyc_1P_phase_deg=np.degrees(np.angle(c1)),
                         cyc_over_col_1P=abs(c1) / abs(g1), hub_tilt_yaw_Nm_per_deg=abs(h1) / D, source="model"))
    Sm = pd.DataFrame(summ); Sm.to_csv(os.path.join(DAT, "R4_model_summary.csv"), index=False)
    pd.set_option("display.width", 250); print(Sm.round(4).T.to_string())
    n = Sm.iloc[0]
    for nm, mv, cv in (("M_oop amplitude ratio", n.col_ratio_1P_steady, CFD["ratio"]),
                       ("thrust amplitude ratio", n.thrust_ratio_1P_steady, CFD["thrust_ratio"])):
        print("check %s: model %.3f vs CFD %.2f -> %+.1f %%" % (nm, mv, cv, 100 * (mv / cv - 1)))
    print("check phase M_oop: model %.2f deg vs CFD %.2f; thrust model %.2f vs CFD %.2f" % (
        n.col_1P_phase_deg, CFD["oneP_phase"], n.thrust_1P_phase_deg, CFD["thrust_phase"]))

    # ---- Bode + lead-lag fits
    f = np.logspace(-1, np.log10(30), 300)
    rows, fits = [], []
    for lab, pl in (("D7", P), ("rig", variants[3][1])):
        Gc = np.array([pl.col(x) for x in f]); Gy = np.array([pl.cyc(x) for x in f])
        for x, a_, b_ in zip(f, Gc, Gy):
            rows.append(dict(condition=lab, f_Hz=x, col_mag_Nm_deg=abs(a_) / D, col_phase_deg=np.degrees(np.angle(a_)),
                             cyc_mag_Nm_deg=abs(b_) / D, cyc_phase_deg=np.degrees(np.angle(b_)), source="model"))
        for mode, G in (("collective", Gc), ("cyclic", Gy)):
            p, err = fit_leadlag(f, G / D)
            fits.append(dict(condition=lab, mode=mode, K_ss=p[0], b=p[1], tau_f_s=p[2], tau_i_s=p[3], rms_rel_err=err,
                             f1P_Hz=pl.Om / 2 / np.pi, G1P_mag=abs(leadlag(2j * np.pi * pl.Om / 2 / np.pi, *p)),
                             source="model, fitted 0.1-30 Hz"))
    B = pd.DataFrame(rows); B.to_csv(os.path.join(DAT, "bode_collective_cyclic.csv"), index=False)
    Fi = pd.DataFrame(fits); Fi.to_csv(os.path.join(DAT, "R4_leadlag_fits.csv"), index=False)
    print(Fi.round(5).to_string())

    fig, ax = plt.subplots(2, 1, figsize=hs.fs(12, 8), sharex=True)
    for lab, ls in (("D7", "-"), ("rig", "--")):
        b = B[B.condition == lab]
        ax[0].semilogx(b.f_Hz, b.col_mag_Nm_deg, ls, color="#0072B2", label="collective, %s (model)" % lab)
        ax[0].semilogx(b.f_Hz, b.cyc_mag_Nm_deg, ls, color="#D55E00", label="cyclic, %s (model)" % lab)
        ax[1].semilogx(b.f_Hz, b.col_phase_deg, ls, color="#0072B2"); ax[1].semilogx(b.f_Hz, b.cyc_phase_deg, ls, color="#D55E00")
    ax[0].plot(8.84, CFD["oneP_gain"], "k*", ms=12, label="CFD C2-2 1P (collective), 0.0457")
    ax[0].plot(0.1, CFD["steady_slope"], "ks", ms=7, label="CFD Case 1 steady slope 0.0354")
    ax[0].plot(0.1, CFD["Kss"], "k^", ms=7, label="CFD C2-1 lead-lag K_ss 0.0295")
    ax[1].plot(8.84, CFD["oneP_phase"], "k*", ms=12)
    for a in ax:
        for x, t in ((8.84, "1P D7 8.84 Hz"), (5.87, "1P rig 5.87 Hz")):
            a.axvline(x, color="k", lw=0.6, ls=":")
        a.grid(alpha=0.3, which="both")
    ax[0].text(8.9, ax[0].get_ylim()[0], " 1P D7", fontsize="small"); ax[0].text(5.9, ax[0].get_ylim()[0], " 1P rig", fontsize="small")
    ax[0].set_ylabel("|M_oop / δ|, N·m/deg (1 blade, r0 0.060 m)"); ax[1].set_ylabel("phase, deg"); ax[1].set_xlabel("frequency in the rotating frame, Hz")
    ax[0].legend(fontsize="small", ncol=2)
    fig.suptitle("R4.3: flap → root M_oop, strip theory + Pitt–Peters inflow + Theodorsen (model), collective vs cyclic, D7 and rig")
    fig.text(0.99, 0.006, "model = BEM D7 state (Ncrit-5 polars) + XFOIL flapped ΔCl (α 4°, Ncrit 5, existing results) + Pitt–Peters "
             "(axial, χ = 0) + Theodorsen; CFD points: coarse mesh, Ansys Student licence", ha="right", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.02, 1, 0.96)); fig.savefig(os.path.join(FIG, "R4_bode_collective_cyclic.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
