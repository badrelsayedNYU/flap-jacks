r"""BEM study, step 6 (9 Dec 2026): unsteady, azimuth-stepped BEM with dynamic inflow (in-house; chosen over
OpenFAST on 9 Dec). Output: per-blade root out-of-plane moment time series and 1P / 2P / 3P amplitudes for the controls
lead (replaces the assumed 0.12 N*m disturbance) and load time series for the structures lead.

Model (built on inputs\flapjacks_bem.py, which is imported and unchanged):
- 3 blades, 30 elements (sine-spaced like run_rotor), CFD blade (hub 0.130 m, section angle = table twist + 0.19 deg).
- Quasi-steady induction per element from the steady BEM element solver (Prandtl tip/hub loss, Buhl), tabulated once per
  operating point over local axial wind u_n and in-plane tangential wind u_t, then interpolated at every step.
- Dynamic inflow: Oye two-time-constant filter on the axial induced velocity (Hansen, Aerodynamics of Wind Turbines,
  ch. 10): tau1 = 1.1/(1 - 1.3 a) R/V0, tau2 = (0.39 - 0.26 (r/R)^2) tau1, k = 0.6. Tangential induction quasi-steady.
- Yaw: wind component V sin(gamma) in the rotor plane; skewed-wake correction a(1 + 15 pi/32 tan(chi/2) r/R sin psi),
  chi = (0.6 a + 1) gamma.
- Section loads from the velocity triangle with the filtered induction; polars as tables at each element's mean Re.
- No tower, no blade or shaft flexibility, no dynamic stall, no rotor tilt, no flap motion (flap at 0).
Operating points: D7 (5.0 m/s, 530.5 rpm, Ncrit 5 polars); RIG 350 rpm (3.3 m/s, TSR 7) and RIG 320 rpm (TSR 6.4)
with the rig polars (Ncrit 1). rho 1.225, nu 1.5e-5. psi = 0 blade up; hub height 0.90 m (1:100 NREL 5-MW, and the
rig hub in CFD Case 5).
Cases: uniform (check: zero harmonics, mean = steady BEM), shear (power law 0.2, assumed IEC NTM exponent), yaw 10 / 20
deg, rig fan wall (CFD Case 5 C5-b-hi plane 1.5 m, disc mean 3.31 m/s; RIG points only), turbulence (frozen synthetic
von Karman field, random Fourier modes, longitudinal component only; TI 10.4 % (CFD Case 5 disc mean) and integral
length 0.2 m at RIG (assumed); TI 10 % and 3.4 m at D7 (1:100 IEC Kaimal length, assumed); 120 revolutions).
Harmonics (1P-4P; 4P matters for the 3 x 3 fan wall): deterministic cases from the last revolution (FFT); turbulent cases as equivalent amplitudes
sqrt(2 x band power) in +-0.25P bands of the Welch spectrum.
Outputs: bem\results\bem_unsteady_harmonics.csv, bem\results\timeseries\bem_ts_<op>_<case>.csv,
         figures\bem_unsteady_azimuth.png, bem_unsteady_turb_spectrum.png
"""
import glob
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
from scipy.interpolate import LinearNDInterpolator  # noqa: E402
from scipy.signal import welch  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
sys.path.insert(0, os.path.join(ROOT, "inputs"))
import flapjacks_bem as fb  # noqa: E402

RES = os.path.join(ROOT, "bem", "results"); TS = os.path.join(RES, "timeseries")
BLADE = os.path.join(ROOT, "inputs", "FlapJacks_blade_stations_from_qpr.csv")
POLS = os.path.join(ROOT, "xfoil", "2 - XFOIL polars")
FAN = os.path.join(ROOT, r"results\review\R6_rig\data\fluent\C5-b-hi_x1600.csv")
RHO, NU, B, NEL, ZHUB = 1.225, 1.5e-5, 3, 30, 0.90
DPSI = np.radians(5.0)
OPS = {"D7": dict(V=5.0, rpm=530.5, pol="sd7062_re*k.pol", TI=0.10, L=3.4),
       "RIG350": dict(V=3.3, rpm=350.1, pol="sd7062_re*k_n1.pol", TI=0.104, L=0.2),
       "RIG320": dict(V=3.3, rpm=320.0, pol="sd7062_re*k_n1.pol", TI=0.104, L=0.2)}


class Rotor:
    def __init__(self, op):
        self.op = op; V = op["V"]; self.V = V
        r, c, tw, R, Rh = fb.read_blade(BLADE, None, 0.130)
        self.R, self.Rh = R, Rh
        e = Rh + (R - Rh) * np.sin(np.linspace(0, np.pi / 2, NEL + 1))
        self.r = 0.5 * (e[1:] + e[:-1]); self.dr = np.diff(e)
        self.c = np.interp(self.r, r, c); self.th = np.radians(np.interp(self.r, r, tw) + 0.19)
        self.Om = op["rpm"] * np.pi / 30
        files = sorted(glob.glob(os.path.join(POLS, op["pol"])))
        AR = min((R - Rh) / np.mean(c), 50.0); cdmax = 1.11 + 0.018 * AR
        ps = []
        for f in files:
            a, cl, cd, Re = fb.read_polar(f, None); ps.append(fb.Polar360(a, cl, cd, Re, cdmax, f))
        self.pset = fb.PolarSet(ps)
        # steady solution: element Re and the reference loads
        s = fb.run_rotor(r, c, tw + 0.19, R, Rh, self.pset, V, self.Om * R / V, 0.0, B, RHO, NU, NEL)
        sp = pd.DataFrame(s["span"]); self.Re = sp.Re.values; self.steady = s
        self.M_steady = float((sp.dT / B * sp.r).sum())
        # polar tables at element Re
        self.ag = np.radians(np.arange(-180, 180.01, 0.25))
        self.cl = np.zeros((NEL, len(self.ag))); self.cd = np.zeros_like(self.cl)
        for j in range(NEL):
            for k, a in enumerate(self.ag):
                self.cl[j, k], self.cd[j, k] = self.pset(a, self.Re[j])
        # quasi-steady induction tables over (u_n, u_t)
        self.un_g = V * np.linspace(0.3, 1.7, 29); self.ut_g = V * np.linspace(-0.5, 0.5, 11)
        self.a_t = np.zeros((NEL, len(self.un_g), len(self.ut_g))); self.ap_t = np.zeros_like(self.a_t)
        for j in range(NEL):
            for i, un in enumerate(self.un_g):
                for k, ut in enumerate(self.ut_g):
                    Om_eff = (self.Om * self.r[j] + ut) / self.r[j]
                    q = fb.solve_element(self.r[j], self.c[j], self.th[j], un, Om_eff, B, R, Rh, self.pset, self.Re[j], True, True)
                    self.a_t[j, i, k], self.ap_t[j, i, k] = (q["a"], q["ap"]) if q else (0.0, 0.0)

    def qs(self, un, ut):
        """Bilinear interpolation of a, a' tables; un, ut arrays (..., NEL)."""
        fi = np.clip((un - self.un_g[0]) / (self.un_g[1] - self.un_g[0]), 0, len(self.un_g) - 1.001)
        fk = np.clip((ut - self.ut_g[0]) / (self.ut_g[1] - self.ut_g[0]), 0, len(self.ut_g) - 1.001)
        i0 = fi.astype(int); k0 = fk.astype(int); wi = fi - i0; wk = fk - k0
        J = np.broadcast_to(np.arange(NEL), un.shape)
        out = []
        for T in (self.a_t, self.ap_t):
            v = (T[J, i0, k0] * (1 - wi) * (1 - wk) + T[J, i0 + 1, k0] * wi * (1 - wk)
                 + T[J, i0, k0 + 1] * (1 - wi) * wk + T[J, i0 + 1, k0 + 1] * wi * wk)
            out.append(v)
        return out

    def polar(self, alpha):
        k = np.clip((alpha - self.ag[0]) / (self.ag[1] - self.ag[0]), 0, len(self.ag) - 1.001)
        k0 = k.astype(int); w = k - k0
        J = np.broadcast_to(np.arange(NEL), alpha.shape)
        return (self.cl[J, k0] * (1 - w) + self.cl[J, k0 + 1] * w, self.cd[J, k0] * (1 - w) + self.cd[J, k0 + 1] * w)

    def simulate(self, wind, nrev, yaw_deg=0.0):
        """wind(t, y, z) -> axial speed array. Returns time, psi (blade 1), M_oop (B,), thrust, torque per step."""
        V0, R, Om = self.V, self.R, self.Om
        dt = DPSI / Om; n = int(round(nrev * 2 * np.pi / DPSI))
        gam = np.radians(yaw_deg)
        w_prev = w_int = None; wqs_prev = None
        rr = self.r[None, :]
        out_t, out_psi, out_M, out_T, out_Q = [], [], [], [], []
        for it in range(n):
            t = it * dt; psi = Om * t + np.arange(B)[:, None] * 2 * np.pi / B           # (B,1)
            y = rr * np.sin(psi); z = ZHUB + rr * np.cos(psi)
            u = wind(t, y, z) * np.cos(gam)                                            # axial
            ut = -V0 * np.sin(gam) * np.cos(psi) * np.ones_like(rr)                     # in-plane, along the blade's motion
            a, ap = self.qs(u, ut)
            chi = (0.6 * a + 1) * gam
            skew = 1 + 15 * np.pi / 32 * np.tan(chi / 2) * rr / R * np.sin(psi)
            wqs = a * u * skew
            if w_prev is None:
                w_prev = w_int = wqs.copy(); wqs_prev = wqs.copy()
            tau1 = 1.1 / (1 - 1.3 * np.minimum(a, 0.5)) * R / V0
            tau2 = (0.39 - 0.26 * (rr / R) ** 2) * tau1
            H = wqs + 0.6 * tau1 * (wqs - wqs_prev) / dt
            w_int = H + (w_int - H) * np.exp(-dt / tau1)
            w = w_int + (w_prev - w_int) * np.exp(-dt / tau2)
            w_prev, wqs_prev = w, wqs
            vax = u - w; vt = Om * rr * (1 + ap) + ut
            phi = np.arctan2(vax, vt); W2 = vax ** 2 + vt ** 2
            cl, cd = self.polar(phi - self.th[None, :])
            q = 0.5 * RHO * W2 * self.c[None, :] * self.dr[None, :]
            Fn = q * (cl * np.cos(phi) + cd * np.sin(phi)); Ft = q * (cl * np.sin(phi) - cd * np.cos(phi))
            out_t.append(t); out_psi.append(psi[0, 0] % (2 * np.pi))
            out_M.append((Fn * rr).sum(axis=1)); out_T.append(Fn.sum()); out_Q.append((Ft * rr).sum())
        return np.array(out_t), np.array(out_psi), np.array(out_M), np.array(out_T), np.array(out_Q)


def turb_field(V, TI, L, seed, nmodes=600):
    """Frozen isotropic von Karman scalar field u'(x, y, z) from random Fourier modes, rms = TI*V (longitudinal only)."""
    rng = np.random.default_rng(seed)
    k = np.logspace(np.log10(0.05 / L), np.log10(300 / L), nmodes)
    dk = np.gradient(k)
    E = (k * L) ** 4 / (1 + (k * L) ** 2) ** (17 / 6)
    amp = np.sqrt(E * dk); amp *= TI * V / np.sqrt(0.5 * np.sum(amp ** 2))
    d = rng.normal(size=(nmodes, 3)); d /= np.linalg.norm(d, axis=1)[:, None]
    kv = d * k[:, None]; ph = rng.uniform(0, 2 * np.pi, nmodes)

    def f(t, y, z):
        x = -V * t                                                   # Taylor's frozen turbulence
        arg = kv[:, 0, None, None] * x + kv[:, 1, None, None] * y[None] + kv[:, 2, None, None] * z[None] + ph[:, None, None]
        return V + np.einsum("m,mij->ij", amp, np.cos(arg))
    return f


def fan_wall():
    d = pd.read_csv(FAN, skipinitialspace=True); d.columns = [x.strip() for x in d.columns]
    near = d[(d["y-coordinate"].abs() < 0.9) & ((d["z-coordinate"] - ZHUB).abs() < 0.9)]
    f = LinearNDInterpolator(near[["y-coordinate", "z-coordinate"]].values, near["x-velocity"].values)
    return lambda t, y, z: f(y, z)


def harmonics(psi, M, nrev_last=1):
    n = int(round(2 * np.pi / DPSI)); m = M[-n:]
    F = np.fft.rfft(m, axis=0) / n
    return [2 * np.abs(F[h]) for h in (1, 2, 3, 4)], m


def main():
    os.makedirs(TS, exist_ok=True); os.makedirs(os.path.join(RES, "figures"), exist_ok=True)
    rows, az_plot, spec_plot = [], {}, {}
    for opn, op in OPS.items():
        rot = Rotor(op); V = op["V"]; f1 = op["rpm"] / 60
        cases = {"uniform": (lambda t, y, z: V * np.ones_like(y), 0.0),
                 "shear 0.2": (lambda t, y, z: V * (np.maximum(z, 0.01) / ZHUB) ** 0.2, 0.0),
                 "yaw 10": (lambda t, y, z: V * np.ones_like(y), 10.0),
                 "yaw 20": (lambda t, y, z: V * np.ones_like(y), 20.0)}
        if opn.startswith("RIG"):
            fw = fan_wall()
            cases["fan wall C5-b-hi"] = (lambda t, y, z, fw=fw: fw(t, y, z), 0.0)
        for cname, (wind, yaw) in cases.items():
            t, psi, M, T, Q = rot.simulate(wind, 12, yaw)
            (h1, h2, h3, h4), m = harmonics(psi, M[:, 0])
            rows.append(dict(op=opn, V=V, rpm=op["rpm"], f1P_Hz=f1, case=cname, M_mean_Nm=float(m.mean()),
                             M_steady_BEM_Nm=rot.M_steady, amp_1P_Nm=h1, amp_2P_Nm=h2, amp_3P_Nm=h3, amp_4P_Nm=h4,
                             M_ptp_Nm=float(m.max() - m.min()), M_std_Nm=float(m.std()),
                             thrust_mean_N=float(T[-len(m):].mean()), power_mean_W=float(Q[-len(m):].mean() * rot.Om),
                             method="last revolution FFT", source="BEM (unsteady, Oye dynamic inflow)"))
            n = len(m)
            pd.DataFrame(dict(t_s=t[-2 * n:], psi1_deg=np.degrees(psi[-2 * n:]), M_oop_b1_Nm=M[-2 * n:, 0],
                              M_oop_b2_Nm=M[-2 * n:, 1], M_oop_b3_Nm=M[-2 * n:, 2], thrust_N=T[-2 * n:], torque_Nm=Q[-2 * n:])
                         ).to_csv(os.path.join(TS, "bem_ts_%s_%s.csv" % (opn, cname.replace(" ", "_"))), index=False)
            az_plot[(opn, cname)] = (np.degrees(psi[-n:]), m)
        # turbulence
        wind = turb_field(V, op["TI"], op["L"], seed=7)
        t, psi, M, T, Q = rot.simulate(wind, 120, 0.0)
        skip = int(round(4 * 2 * np.pi / DPSI)); m = M[skip:, 0]
        fs = 1 / (t[1] - t[0])
        fq, P = welch(m - m.mean(), fs=fs, nperseg=min(len(m), 8 * int(round(2 * np.pi / DPSI))))
        band = lambda h: np.sqrt(2 * np.trapezoid(P[(fq > (h - 0.25) * f1) & (fq < (h + 0.25) * f1)], fq[(fq > (h - 0.25) * f1) & (fq < (h + 0.25) * f1)]))
        rows.append(dict(op=opn, V=V, rpm=op["rpm"], f1P_Hz=f1, case="turbulence TI %.1f %%, L %.1f m" % (100 * op["TI"], op["L"]),
                         M_mean_Nm=float(m.mean()), M_steady_BEM_Nm=rot.M_steady, amp_1P_Nm=band(1), amp_2P_Nm=band(2), amp_3P_Nm=band(3), amp_4P_Nm=band(4),
                         M_ptp_Nm=float(m.max() - m.min()), M_std_Nm=float(m.std()), thrust_mean_N=float(T[skip:].mean()),
                         power_mean_W=float(Q[skip:].mean() * rot.Om), method="Welch, sqrt(2 x power in +-0.25P band), 116 rev",
                         source="BEM (unsteady, Oye dynamic inflow); synthetic turbulence (assumed TI, L)"))
        pd.DataFrame(dict(t_s=t[skip:], M_oop_b1_Nm=M[skip:, 0], M_oop_b2_Nm=M[skip:, 1], M_oop_b3_Nm=M[skip:, 2],
                          thrust_N=T[skip:], torque_Nm=Q[skip:])).to_csv(os.path.join(TS, "bem_ts_%s_turbulence.csv" % opn), index=False)
        spec_plot[opn] = (fq / f1, P)
        print(opn, "done; steady-BEM check: Cp %.4f Ct %.4f, M %.4f" % (rot.steady["Cp"], rot.steady["Ct"], rot.M_steady))

    H = pd.DataFrame(rows); H.to_csv(os.path.join(RES, "bem_unsteady_harmonics.csv"), index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 40)
    print(H.drop(columns=["source", "method"]).round(4).to_string())

    # plain names in one legend under the panels: legends inside covered the fan-wall and yaw 20 curves
    NAMES = {"uniform": "uniform inflow", "shear 0.2": "wind shear, exponent 0.2", "yaw 10": "yaw 10°", "yaw 20": "yaw 20°",
             "fan wall C5-b-hi": "fan-wall inflow (from the fan-wall CFD)"}
    STYLE = dict(zip(NAMES, zip(hs.SERIES, ("-", "--", "-.", ":", "-"))))
    TITLES = {"D7": "Design point", "RIG350": "Rig, tip-speed ratio 7", "RIG320": "Rig, tip-speed ratio 6.4"}
    fig, ax = plt.subplots(1, 3, figsize=hs.fs(12, 4.6), sharey=False)
    for a_, opn in zip(ax, OPS):
        for (o, cname), (ps, m) in az_plot.items():
            if o == opn:
                srt = np.argsort(ps); col, ls = STYLE[cname]
                a_.plot(ps[srt], m[srt], ls, color=col, label=NAMES[cname])
        a_.set_title("%s\n%.1f m/s, %.0f rpm" % (TITLES[opn], OPS[opn]["V"], OPS[opn]["rpm"]))
        a_.set_xlabel("blade azimuth ψ, deg (0 = up)"); a_.set_xticks([0, 90, 180, 270, 360]); a_.grid(alpha=0.3)
    ax[0].set_ylabel("blade root out-of-plane moment, N·m")
    h, lab = ax[-1].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", bbox_to_anchor=(0.5, 0.05), ncol=5, fontsize="small")
    fig.suptitle("Unsteady BEM: blade root out-of-plane moment over one revolution")
    fig.text(0.01, 0.01, "BEM with Øye dynamic inflow, CFD blade, ρ 1.225; shear exponent 0.2 (assumed); fan wall = CFD Case 5 at 1.5 m "
             "(coarse mesh, Student licence). No tower, no dynamic stall.", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.11, 1, 1)); fig.savefig(os.path.join(RES, "figures", "bem_unsteady_azimuth.png"), dpi=300); plt.close(fig)

    fig, ax = plt.subplots(figsize=hs.fs(7.5, 4.5))
    for opn, (x, P) in spec_plot.items():
        ax.semilogy(x, P, label=opn)
    for h in (1, 2, 3):
        ax.axvline(h, color="0.6", ls=":")
    ax.set_xlim(0, 5); ax.set_xlabel("frequency / 1P"); ax.set_ylabel("PSD of M_oop, (N·m)²/Hz"); ax.grid(alpha=0.3); ax.legend()
    ax.set_title("Root M_oop spectrum in synthetic turbulence (BEM)")
    fig.text(0.01, 0.01, "Synthetic frozen von Kármán field, longitudinal only; TI and length scale assumed (see CSV).", fontsize="x-small", style="italic")
    fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(RES, "figures", "bem_unsteady_turb_spectrum.png"), dpi=300); plt.close(fig)


if __name__ == "__main__":
    main()
