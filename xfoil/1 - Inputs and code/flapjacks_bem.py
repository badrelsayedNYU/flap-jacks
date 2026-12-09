#!/usr/bin/env python3
"""
flapjacks_bem.py -- steady BEM for the Flap Jacks 1:100 rotor (Cp and Ct vs TSR).

What it does
  1. Reads the blade station table (r, chord, twist) from a CSV.
  2. Reads one or more XFOIL polar files (PACC output, or plain alpha/Cl/Cd columns).
  3. Extends each polar to +/-180 deg with the Viterna method (like QBlade's 360 module).
  4. Runs blade-element momentum theory over a TSR sweep at a fixed wind speed:
       - Prandtl tip and hub loss
       - Buhl high-induction (Glauert) correction for the thrust coefficient
       - Ning (2014) solver: one residual in the inflow angle, bracketed, so it
         always converges where a solution exists
       - local Reynolds number on every element; polars are interpolated in Re
         when you give more than one
  5. Writes a sweep table, a spanwise table at TSR 7, and a Cp/Ct plot for slide 12.

Only numpy is required. matplotlib is optional (needed for the PNG).

Examples (Windows: use "python" or "py")
  python flapjacks_bem.py --blade FlapJacks_blade_stations_from_qpr.csv --polar sd7062_re70k.pol
  python flapjacks_bem.py --blade blade.csv --polar sd7062_re50k.pol --polar sd7062_re70k.pol
  python flapjacks_bem.py --blade blade.csv --polar sd7062_re70k.pol --ref-cp 0.46 --ref-ct 0.77
  python flapjacks_bem.py --blade blade.csv --polar sd7062_re70k.pol --ref-csv nrel_cp_ct.csv

  --ref-csv: a CSV with columns TSR, Cp, Ct (e.g. exported from a QBlade NREL 5-MW run).
  --ref-cp / --ref-ct: single NREL values to compare against at TSR 7.
"""

import argparse
import csv
import math
import os
import re
import sys

import numpy as np

# Defaults match the deck: 1:100 NREL 5-MW, TSR 7 at 600 rpm needs 5.7 m/s.
DEF_V = 5.7          # m/s
DEF_RHO = 1.2        # kg/m^3
DEF_NU = 1.5e-5      # m^2/s, air at about 20 C
DEF_B = 3

NAVY = "#2A5AA0"     # our rotor
GRAY = "#8C9196"     # NREL reference (gray = reference in the deck's color key)
INK = "#1F2328"      # text
GRID = "#E3E5E8"


# ----------------------------------------------------------------------------
# Input readers
# ----------------------------------------------------------------------------
def _floats(tokens):
    out = []
    for t in tokens:
        try:
            out.append(float(t))
        except ValueError:
            return None
    return out


def read_blade(path, R_override=None, hub_override=None):
    """Read r, chord, twist from a CSV. Detects columns by header name and mm vs m."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        rows = [r for r in csv.reader(f) if any(c.strip() for c in r)]
    if not rows:
        sys.exit(f"Blade file {path} is empty.")

    header = None
    if _floats([c.strip() for c in rows[0] if c.strip()]) is None:
        header = [c.strip().lower() for c in rows[0]]
        rows = rows[1:]
    data = []
    for r in rows:
        vals = _floats([c.strip() for c in r if c.strip()])
        if vals:
            data.append(vals)
    data = np.array(data, dtype=float)

    ir = ic = it = None
    if header:
        for j, h in enumerate(header):
            if "chord" in h and ic is None:
                ic = j
            elif "twist" in h and it is None:
                it = j
            elif ir is None and (h.startswith("r") or "pos" in h or "radius" in h or "span" in h) \
                    and "chord" not in h and "twist" not in h:
                ir = j
    if ir is None or ic is None or it is None:
        if data.shape[1] < 3:
            sys.exit("Blade CSV needs at least 3 columns: r, chord, twist.")
        ir, ic, it = 0, 1, 2
        print("  (no r/chord/twist headers found; using the first three columns)")

    r, c, tw = data[:, ir].copy(), data[:, ic].copy(), data[:, it].copy()
    hr = header[ir] if header else ""
    hc = header[ic] if header else ""

    nondim = "/r" in hr
    if not nondim and ("mm" in hr or r.max() > 5.0):
        r = r / 1000.0
    if "mm" in hc or c.max() > 1.0:
        c = c / 1000.0

    order = np.argsort(r)
    r, c, tw = r[order], c[order], tw[order]
    R = R_override if R_override else (r[-1] if not nondim else None)
    if nondim:
        if not R_override:
            sys.exit("r looks nondimensional (r/R); pass --R in meters.")
        r = r * R_override
    Rhub = hub_override if hub_override else r[0]
    return r, c, tw, R, Rhub


def read_polar(path, re_override=None):
    """Read alpha (deg), Cl, Cd from an XFOIL PACC file or a plain text table."""
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.readlines()
    Re = re_override
    if Re is None:
        for ln in lines:
            m = re.search(r"Re\s*=\s*([\d.]+)\s*e\s*([+-]?\d+)", ln)
            if m:
                Re = float(m.group(1)) * 10 ** int(m.group(2))
                break
    start = 0
    for i, ln in enumerate(lines):
        if ln.strip().startswith("------"):
            start = i + 1
    rows = []
    for ln in lines[start:]:
        vals = _floats(ln.replace(",", " ").split())
        if vals and len(vals) >= 3:
            rows.append(vals[:3])
    if len(rows) < 5:
        sys.exit(f"Polar {path}: found only {len(rows)} data rows. Did XFOIL converge?")
    a = np.array(rows)
    a = a[np.argsort(a[:, 0])]
    _, keep = np.unique(a[:, 0], return_index=True)
    a = a[keep]
    if Re is None:
        sys.exit(f"Polar {path}: no 'Re =' line found. Add the Re after the name, e.g. {path}:70000")
    return a[:, 0], a[:, 1], a[:, 2], Re


# ----------------------------------------------------------------------------
# 360-degree extension (Viterna), same idea as QBlade's 360 polar module
# ----------------------------------------------------------------------------
def _viterna(alpha, a_s, cl_s, cd_s, cdmax):
    """Viterna-Corrigan post-stall model for a_s < alpha <= 90 deg (radians)."""
    A1 = cdmax / 2.0
    A2 = (cl_s - cdmax * math.sin(a_s) * math.cos(a_s)) * math.sin(a_s) / math.cos(a_s) ** 2
    B2 = (cd_s - cdmax * math.sin(a_s) ** 2) / math.cos(a_s)
    s = np.sin(alpha)
    s = np.where(np.abs(s) < 1e-9, 1e-9, s)
    cl = A1 * np.sin(2 * alpha) + A2 * np.cos(alpha) ** 2 / s
    cd = cdmax * np.sin(alpha) ** 2 + B2 * np.cos(alpha)
    return cl, cd


def _extend_side(beta_deg, b_s, cl_s, cd_s, cdmax):
    """Values for beta > b_s (deg) out to 180, positive-side convention."""
    b = np.radians(beta_deg)
    bs = math.radians(b_s)
    cl = np.empty_like(b)
    cd = np.empty_like(b)
    m1 = beta_deg <= 90.0
    cl[m1], cd[m1] = _viterna(b[m1], bs, cl_s, cd_s, cdmax)
    m2 = (beta_deg > 90.0) & (beta_deg <= 180.0 - b_s)
    clr, cdr = _viterna(np.pi - b[m2], bs, cl_s, cd_s, cdmax)
    cl[m2], cd[m2] = -0.7 * clr, cdr
    m3 = beta_deg > 180.0 - b_s
    frac = (beta_deg[m3] - (180.0 - b_s)) / max(b_s, 1e-6)
    cl[m3] = -0.7 * cl_s * (1.0 - frac)
    cd[m3] = cd_s
    return cl, cd


class Polar360:
    def __init__(self, alpha_deg, cl, cd, Re, cdmax, name=""):
        self.Re = Re
        self.name = name
        self.amin, self.amax = alpha_deg[0], alpha_deg[-1]
        grid = np.arange(-180.0, 180.0001, 0.25)
        grid = np.unique(np.concatenate([grid, alpha_deg]))
        CL = np.interp(grid, alpha_deg, cl)
        CD = np.interp(grid, alpha_deg, cd)
        hi = grid > self.amax
        CL[hi], CD[hi] = _extend_side(grid[hi], self.amax, cl[-1], cd[-1], cdmax)
        lo = grid < self.amin
        cl_n, cd_n = _extend_side(-grid[lo], -self.amin, -cl[0], cd[0], cdmax)
        CL[lo], CD[lo] = -cl_n, cd_n
        self.grid, self.CL, self.CD = grid, CL, np.maximum(CD, 1e-4)

    def __call__(self, alpha_rad):
        a = (math.degrees(alpha_rad) + 180.0) % 360.0 - 180.0
        return (float(np.interp(a, self.grid, self.CL)),
                float(np.interp(a, self.grid, self.CD)))


class PolarSet:
    """Linear interpolation between polars in Reynolds number (clamped at the ends)."""

    def __init__(self, polars):
        self.p = sorted(polars, key=lambda q: q.Re)

    def __call__(self, alpha_rad, Re):
        p = self.p
        if len(p) == 1 or Re <= p[0].Re:
            return p[0](alpha_rad)
        if Re >= p[-1].Re:
            return p[-1](alpha_rad)
        for lo, hi in zip(p[:-1], p[1:]):
            if lo.Re <= Re <= hi.Re:
                w = (Re - lo.Re) / (hi.Re - lo.Re)
                cl0, cd0 = lo(alpha_rad)
                cl1, cd1 = hi(alpha_rad)
                return cl0 + w * (cl1 - cl0), cd0 + w * (cd1 - cd0)
        return p[-1](alpha_rad)

    def data_range(self, Re):
        q = min(self.p, key=lambda x: abs(x.Re - Re))
        return q.amin, q.amax


# ----------------------------------------------------------------------------
# BEM element solver (Ning 2014, Wind Energy 17:1327)
# ----------------------------------------------------------------------------
def _element_state(phi, r, c, theta, V, Om, B, R, Rhub, polar, Re, tiploss, hubloss):
    lam_r = Om * r / V
    sigma = B * c / (2 * math.pi * r)
    sphi, cphi = math.sin(phi), math.cos(phi)
    alpha = phi - theta
    cl, cd = polar(alpha, Re)
    cn = cl * cphi + cd * sphi
    ct = cl * sphi - cd * cphi

    F = 1.0
    asp = max(abs(sphi), 1e-9)
    if tiploss:
        f = B / 2.0 * (R - r) / (r * asp)
        F *= 2.0 / math.pi * math.acos(min(1.0, math.exp(-f)))
    if hubloss:
        f = B / 2.0 * (r - Rhub) / (Rhub * asp)
        F *= 2.0 / math.pi * math.acos(min(1.0, math.exp(-f)))
    F = max(F, 1e-6)

    k = sigma * cn / (4 * F * sphi * sphi)
    kp = sigma * ct / (4 * F * sphi * cphi) if abs(cphi) > 1e-12 else 0.0

    if phi > 0:  # momentum / empirical region
        if k <= 2.0 / 3.0:
            if abs(1 + k) < 1e-12:
                return None
            a = k / (1 + k)
        else:  # Buhl correction
            g1 = 2 * F * k - (10.0 / 9.0 - F)
            g2 = 2 * F * k - F * (4.0 / 3.0 - F)
            g3 = 2 * F * k - (25.0 / 9.0 - 2 * F)
            if abs(g3) < 1e-6:
                a = 1.0 - 1.0 / (2.0 * math.sqrt(g2))
            else:
                a = (g1 - math.sqrt(max(g2, 0.0))) / g3
        resid = sphi / (1 - a) - cphi / lam_r * (1 - kp) if abs(1 - a) > 1e-12 else 1e9
    else:  # propeller-brake region
        a = k / (k - 1) if k > 1 else 0.0
        resid = sphi * (1 - k) - cphi / lam_r * (1 - kp)
    ap = kp / (1 - kp) if abs(1 - kp) > 1e-12 else 0.0
    return dict(resid=resid, a=a, ap=ap, cl=cl, cd=cd, cn=cn, ct=ct, F=F, alpha=alpha)


def _bisect(fun, lo, hi, tol=1e-10, it=100):
    flo, fhi = fun(lo), fun(hi)
    if flo is None or fhi is None or flo * fhi > 0:
        return None
    for _ in range(it):
        mid = 0.5 * (lo + hi)
        fm = fun(mid)
        if fm is None:
            return None
        if flo * fm <= 0:
            hi, fhi = mid, fm
        else:
            lo, flo = mid, fm
        if hi - lo < tol:
            break
    return 0.5 * (lo + hi)


def solve_element(r, c, theta, V, Om, B, R, Rhub, polar, Re, tiploss, hubloss):
    eps = 1e-6

    def g(phi):
        s = _element_state(phi, r, c, theta, V, Om, B, R, Rhub, polar, Re, tiploss, hubloss)
        return None if s is None else s["resid"]

    for lo, hi in ((eps, math.pi / 2), (math.pi / 2, math.pi - eps), (-math.pi / 4, -eps)):
        phi = _bisect(g, lo, hi)
        if phi is not None:
            s = _element_state(phi, r, c, theta, V, Om, B, R, Rhub, polar, Re, tiploss, hubloss)
            s["phi"] = phi
            return s
    return None


def run_rotor(r_st, c_st, tw_st, R, Rhub, polars, V, tsr, pitch_deg=0.0, B=DEF_B,
              rho=DEF_RHO, nu=DEF_NU, n_el=60, tiploss=True, hubloss=True, re_iters=6):
    """Return integrated Cp, Ct, Cq, power, thrust, and the spanwise solution."""
    edges = Rhub + (R - Rhub) * np.sin(np.linspace(0, np.pi / 2, n_el + 1))  # denser at the tip
    rm = 0.5 * (edges[1:] + edges[:-1])
    dr = np.diff(edges)
    cm = np.interp(rm, r_st, c_st)
    thm = np.radians(np.interp(rm, r_st, tw_st) + pitch_deg)
    Om = tsr * V / R

    T = Q = 0.0
    span = []
    failed = 0
    for ri, ci, thi, dri in zip(rm, cm, thm, dr):
        Re = math.hypot(V, Om * ri) * ci / nu
        s = None
        for _ in range(re_iters):
            s = solve_element(ri, ci, thi, V, Om, B, R, Rhub, polars, Re, tiploss, hubloss)
            if s is None:
                break
            W = math.hypot(V * (1 - s["a"]), Om * ri * (1 + s["ap"]))
            Re_new = W * ci / nu
            if abs(Re_new - Re) / Re < 0.005:
                Re = Re_new
                break
            Re = Re_new
        if s is None:
            failed += 1
            span.append(dict(r=ri, chord=ci, alpha=float("nan"), Re=Re, a=float("nan"),
                             ap=float("nan"), cl=float("nan"), cd=float("nan"), F=float("nan"),
                             dT=0.0, dQ=0.0))
            continue
        W = math.hypot(V * (1 - s["a"]), Om * ri * (1 + s["ap"]))
        q = 0.5 * rho * W * W * ci
        dT = B * q * s["cn"] * dri
        dQ = B * q * s["ct"] * ri * dri
        T += dT
        Q += dQ
        span.append(dict(r=ri, chord=ci, alpha=math.degrees(s["alpha"]), Re=Re, a=s["a"],
                         ap=s["ap"], cl=s["cl"], cd=s["cd"], F=s["F"], dT=dT, dQ=dQ))

    A = math.pi * R * R
    P = Q * Om
    Cp = P / (0.5 * rho * V ** 3 * A)
    Ct = T / (0.5 * rho * V ** 2 * A)
    Cq = Q / (0.5 * rho * V ** 2 * A * R)
    return dict(tsr=tsr, rpm=Om * 60 / (2 * math.pi), Cp=Cp, Ct=Ct, Cq=Cq, P=P, T=T,
                span=span, failed=failed)


# ----------------------------------------------------------------------------
# Plot
# ----------------------------------------------------------------------------
def make_plot(sweep, out_png, label, ref=None, ref_pt=None, tsr_mark=7.0):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("  matplotlib not installed: skipped the PNG (pip install matplotlib).")
        return
    tsr = np.array([s["tsr"] for s in sweep])
    vals = {"Cp": np.array([s["Cp"] for s in sweep]), "Ct": np.array([s["Ct"] for s in sweep])}
    titles = {"Cp": "Power coefficient, Cp", "Ct": "Thrust coefficient, Ct"}

    plt.rcParams.update({"font.size": 12, "axes.edgecolor": "#9AA0A6", "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK, "text.color": INK})
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), dpi=200)
    for ax, key in zip(axes, ("Cp", "Ct")):
        y = vals[key]
        ymax_data = [y.max()]
        ax.axvline(tsr_mark, color="#C5C9CE", lw=1, ls=(0, (4, 3)), zorder=1)
        ax.plot(tsr, y, color=NAVY, lw=2, zorder=3, label=label, solid_capstyle="round")
        y7 = float(np.interp(tsr_mark, tsr, y))
        ax.plot([tsr_mark], [y7], "o", ms=8, color=NAVY, mec="white", mew=2, zorder=4)
        off = (12, 14) if key == "Cp" else (14, -24)
        ax.annotate(f"{key} = {y7:.3f} at TSR {tsr_mark:g}", (tsr_mark, y7), xytext=off,
                    textcoords="offset points", color=INK, fontsize=11, fontweight="bold", zorder=6,
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.9))

        if ref is not None:
            ax.plot(ref["TSR"], ref[key], color=GRAY, lw=2, ls=(0, (6, 3)), zorder=2,
                    label="NREL 5-MW")
            ymax_data.append(np.nanmax(ref[key]))
            ax.annotate("NREL 5-MW", (ref["TSR"][-1], ref[key][-1]), xytext=(4, 0),
                        textcoords="offset points", color=INK, fontsize=10, va="center")
            if key == "Ct":
                rv = float(np.interp(tsr_mark, ref["TSR"], ref["Ct"]))
                ax.plot([tsr_mark, tsr_mark], [0.9 * rv, 1.1 * rv], color=GRAY, lw=6, alpha=0.35,
                        solid_capstyle="butt", zorder=2)
                ax.annotate("NREL ±10%", (tsr_mark, rv), xytext=(-12, 0),
                            textcoords="offset points", ha="right", va="center", fontsize=9,
                            color=INK, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9))
        if ref_pt is not None and ref_pt.get(key) is not None:
            rv = ref_pt[key]
            ax.plot([ref_pt["tsr"]], [rv], "s", ms=8, color=GRAY, mec="white", mew=2, zorder=4,
                    label="NREL 5-MW (published)" if ref is None else None)
            ymax_data.append(rv)
            if key == "Ct":
                ax.plot([tsr_mark, tsr_mark], [0.9 * rv, 1.1 * rv], color=GRAY, lw=6, alpha=0.35,
                        solid_capstyle="butt", zorder=2)
                ax.annotate("NREL ±10%", (tsr_mark, rv), xytext=(-12, 0),
                            textcoords="offset points", ha="right", va="center", fontsize=9,
                            color=INK, bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.9))
        if key == "Cp":
            ax.axhline(0.30, color="#C5C9CE", lw=1, ls=(0, (1, 2)), zorder=1)
            ax.annotate("target 0.30", (0.3, 0.30), xytext=(0, 4), textcoords="offset points",
                        fontsize=9, color=INK)

        ax.annotate(label.split(" (")[0], (tsr[-1], y[-1]), xytext=(4, 0),
                    textcoords="offset points", color=INK, fontsize=10, va="center")
        ax.set_xlim(0, 12.8)
        ax.set_ylim(0, max(ymax_data) * 1.18)
        ax.set_xlabel("Tip-speed ratio")
        ax.set_title(titles[key], loc="left", fontsize=13, color=INK)
        ax.grid(True, color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    handles, labels = axes[0].get_legend_handles_labels()
    if len(handles) >= 2:
        fig.legend(handles, labels, loc="lower center", ncol=len(handles), frameon=False,
                   bbox_to_anchor=(0.5, -0.01))
        fig.tight_layout(rect=(0, 0.07, 1, 1))
    else:
        fig.tight_layout()
    fig.savefig(out_png, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  plot      -> {out_png}")


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Steady BEM, Cp and Ct vs TSR (Flap Jacks).")
    ap.add_argument("--blade", required=True, help="blade CSV with r, chord, twist")
    ap.add_argument("--polar", action="append", required=True,
                    help="XFOIL polar file; repeat for several Re. Optional ':Re' suffix")
    ap.add_argument("--V", type=float, default=DEF_V, help="wind speed, m/s (default 5.7)")
    ap.add_argument("--tsr", type=float, nargs=3, default=[3.0, 11.0, 0.5],
                    metavar=("START", "END", "STEP"))
    ap.add_argument("--pitch", type=float, default=0.0, help="collective pitch, deg")
    ap.add_argument("--B", type=int, default=DEF_B, help="number of blades")
    ap.add_argument("--R", type=float, default=None, help="tip radius, m (default: last station)")
    ap.add_argument("--hub", type=float, default=None, help="hub radius, m (default: first station)")
    ap.add_argument("--rho", type=float, default=DEF_RHO)
    ap.add_argument("--nu", type=float, default=DEF_NU, help="kinematic viscosity, m^2/s")
    ap.add_argument("--elements", type=int, default=60)
    ap.add_argument("--no-tiploss", action="store_true")
    ap.add_argument("--no-hubloss", action="store_true")
    ap.add_argument("--ref-csv", help="NREL reference CSV with columns TSR, Cp, Ct")
    ap.add_argument("--ref-cp", type=float, help="NREL Cp to compare at TSR 7")
    ap.add_argument("--ref-ct", type=float, help="NREL Ct to compare at TSR 7")
    ap.add_argument("--ref-tsr", type=float, default=7.0, help="TSR of the --ref-cp/--ref-ct point")
    ap.add_argument("--label", default=None, help="legend label for our rotor")
    ap.add_argument("--out", default="bem", help="output file prefix (default 'bem')")
    args = ap.parse_args()

    print("\nFlap Jacks BEM")
    r, c, tw, R, Rhub = read_blade(args.blade, args.R, args.hub)
    print(f"  blade: {len(r)} stations, r = {r[0]:.3f}-{R:.3f} m, hub {Rhub:.3f} m, "
          f"chord {c.min()*1000:.1f}-{c.max()*1000:.1f} mm, twist {tw.max():.2f} -> {tw.min():.2f} deg")
    print("  check these against the CSV before trusting anything below.")

    span_len = R - Rhub
    AR = min(span_len / np.mean(c), 50.0)
    cdmax = 1.11 + 0.018 * AR
    polars = []
    for spec in args.polar:
        path, re_o = spec, None
        m = re.match(r"^(.*):(\d+(?:\.\d+)?(?:[eE]\d+)?)$", spec)
        if m and not os.path.exists(spec):
            path, re_o = m.group(1), float(m.group(2))
        a, cl, cd, Re = read_polar(path, re_o)
        p = Polar360(a, cl, cd, Re, cdmax, os.path.basename(path))
        polars.append(p)
        i = int(np.argmax(cl / np.maximum(cd, 1e-6)))
        print(f"  polar {p.name}: Re {Re:,.0f}, alpha {a[0]:.1f} to {a[-1]:.1f} deg, "
              f"Cl max {cl.max():.3f}, best L/D {cl[i]/cd[i]:.1f} at {a[i]:.1f} deg")
    print(f"  Viterna extension: blade aspect ratio {AR:.1f}, Cd max {cdmax:.2f}")
    pset = PolarSet(polars)

    tsrs = np.arange(args.tsr[0], args.tsr[1] + 1e-9, args.tsr[2])
    if not np.any(np.isclose(tsrs, 7.0)):
        tsrs = np.sort(np.append(tsrs, 7.0))
    sweep = []
    print(f"\n  V = {args.V} m/s, pitch {args.pitch} deg, {args.B} blades, rho {args.rho}, nu {args.nu}")
    print(f"  {'TSR':>5} {'rpm':>7} {'Cp':>7} {'Ct':>7} {'P [W]':>7} {'T [N]':>7}")
    for t in tsrs:
        res = run_rotor(r, c, tw, R, Rhub, pset, args.V, t, args.pitch, args.B, args.rho,
                        args.nu, args.elements, not args.no_tiploss, not args.no_hubloss)
        sweep.append(res)
        flag = f"  ({res['failed']} elements unsolved)" if res["failed"] else ""
        print(f"  {t:5.2f} {res['rpm']:7.0f} {res['Cp']:7.3f} {res['Ct']:7.3f} "
              f"{res['P']:7.2f} {res['T']:7.2f}{flag}")

    with open(f"{args.out}_sweep.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["TSR", "rpm", "Cp", "Ct", "Cq", "power_W", "thrust_N"])
        for s in sweep:
            w.writerow([f"{s['tsr']:.3f}", f"{s['rpm']:.1f}", f"{s['Cp']:.5f}", f"{s['Ct']:.5f}",
                        f"{s['Cq']:.5f}", f"{s['P']:.4f}", f"{s['T']:.4f}"])
    s7 = next(s for s in sweep if abs(s["tsr"] - 7.0) < 1e-9)
    with open(f"{args.out}_span_TSR7.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["r_m", "chord_mm", "alpha_deg", "Re", "a", "a_prime", "Cl", "Cd", "F"])
        for e in s7["span"]:
            w.writerow([f"{e['r']:.4f}", f"{e['chord']*1000:.2f}", f"{e['alpha']:.3f}",
                        f"{e['Re']:.0f}", f"{e['a']:.4f}", f"{e['ap']:.4f}", f"{e['cl']:.4f}",
                        f"{e['cd']:.5f}", f"{e['F']:.4f}"])

    # Summary at TSR 7
    print(f"\n  At TSR 7 ({s7['rpm']:.0f} rpm, {args.V} m/s):  Cp = {s7['Cp']:.3f}   Ct = {s7['Ct']:.3f}"
          f"   power {s7['P']:.1f} W   thrust {s7['T']:.1f} N")
    Res = np.array([e["Re"] for e in s7["span"]])
    rs = np.array([e["r"] for e in s7["span"]])
    print(f"  local Re along the blade: {Res.min():,.0f} to {Res.max():,.0f}; "
          f"at 75% span {np.interp(0.75*R, rs, Res):,.0f}")
    outside = []
    for e in s7["span"]:
        lo, hi = pset.data_range(e["Re"])
        if not (lo <= e["alpha"] <= hi):
            outside.append(e["r"])
    if outside:
        print(f"  NOTE: {len(outside)} elements (r = {min(outside):.3f}-{max(outside):.3f} m) run at an "
              f"angle of attack outside the XFOIL data, so they use the Viterna extension.")
    print(f"  Cp target >= 0.30: {'MET' if s7['Cp'] >= 0.30 else 'NOT MET'}")

    ref = None
    if args.ref_csv:
        with open(args.ref_csv, newline="", encoding="utf-8-sig") as f:
            rd = csv.DictReader(f)
            rows = [{k.strip(): v for k, v in row.items()} for row in rd]
        key = {k.lower(): k for k in rows[0]}
        ref = {n: np.array([float(row[key[n.lower()]]) for row in rows]) for n in ("TSR", "Cp", "Ct")}
        o = np.argsort(ref["TSR"])
        ref = {k: v[o] for k, v in ref.items()}
        ref_ct7 = float(np.interp(7.0, ref["TSR"], ref["Ct"]))
        ref_cp7 = float(np.interp(7.0, ref["TSR"], ref["Cp"]))
    else:
        ref_ct7, ref_cp7 = args.ref_ct, args.ref_cp
    if ref_ct7:
        d = (s7["Ct"] - ref_ct7) / ref_ct7 * 100
        print(f"  Ct vs NREL ({ref_ct7:.3f}): {d:+.1f}%  -> "
              f"{'within' if abs(d) <= 10 else 'OUTSIDE'} the +/-10% spec")
    if ref_cp7:
        print(f"  Cp vs NREL ({ref_cp7:.3f}): {s7['Cp']/ref_cp7*100:.0f}% of NREL")

    ref_pt = None
    if ref is None and (args.ref_cp or args.ref_ct):
        ref_pt = dict(tsr=args.ref_tsr, Cp=args.ref_cp, Ct=args.ref_ct)
    label = args.label or ("Ours (SD7062, " + ", ".join(f"Re {p.Re/1000:.0f}k" for p in pset.p) + ")")
    print(f"\n  sweep     -> {args.out}_sweep.csv")
    print(f"  spanwise  -> {args.out}_span_TSR7.csv")
    make_plot(sweep, f"{args.out}_cp_ct.png", label, ref, ref_pt)
    print()


if __name__ == "__main__":
    main()
