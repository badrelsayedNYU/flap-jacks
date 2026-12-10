#!/usr/bin/env python3
"""
flap_authority_xfoil.py -- viscous flap authority of the SD7062 with XFOIL (slide 11).

For each flap angle, XFOIL deflects the aft part of the airfoil (GDES -> FLAP,
hinge at 80% chord, at mid-thickness), re-panels it, and runs a viscous polar
at each Reynolds number (default Re 50k and 70k, Ncrit 5). An inviscid XFOIL
run is done too, as the reference. The script then reads Cl at the chosen angle
of attack (default 4 deg) for every flap angle and fits the slope dCl/d(delta)
over the +/-5 deg operating range.

Outputs (in --outdir, default flap_runs/):
  flap_results.csv      Cl, Cd, Cm at the chosen alpha for every case and flap angle
  flap_summary.txt      slopes, viscous-to-inviscid ratio, suggested slide 11 lines
  flap_authority.png    Cl vs flap angle (slide 11 main chart)
  flap_cp_viscous.png   Cp at the chosen alpha, Re 70k, flap 0/+5/+10 deg
  xfoil logs and polar files for every run (so every number can be traced)

Needs numpy; matplotlib for the PNGs. Run from the folder that holds xfoil.exe
and sd7062.dat, for example:
  python flap_authority_xfoil.py
  python flap_authority_xfoil.py --xfoil C:\\XFOIL\\xfoil.exe --airfoil sd7062.dat --re 50000 70000
"""

import argparse
import csv
import math
import os
import re
import shutil
import subprocess
import sys

import numpy as np

# -----------------------------------------------------------------------------
# XFOIL command builders
# -----------------------------------------------------------------------------
def _fmt(v):
    return f"{v:g}"


def _case_tag(re_num, delta):
    re_tag = "inv" if re_num is None else f"r{int(round(re_num / 1000))}k"
    d_tag = ("p" if delta >= 0 else "m") + f"{abs(delta):04.1f}".replace(".", "")
    return f"{re_tag}_d{d_tag}"


def _geometry_block(airfoil_name, delta, hinge_x, hinge_yt):
    lines = ["PLOP", "G", "", f"LOAD {airfoil_name}", "PANE"]
    if abs(delta) > 1e-9:
        lines += ["GDES", "FLAP", _fmt(hinge_x), "999", _fmt(hinge_yt), _fmt(delta), "EXEC", "", "PANE"]
    return lines


def _oper_block(re_num, ncrit, iters):
    lines = ["OPER"]
    if re_num is not None:
        lines += [f"VISC {_fmt(re_num)}", "MACH 0", "VPAR", f"N {_fmt(ncrit)}", ""]
    lines += [f"ITER {iters}"]
    return lines


def polar_commands(airfoil_name, delta, re_num, a, pol_file):
    lines = _geometry_block(airfoil_name, delta, a.hinge, a.hinge_yt)
    lines += _oper_block(re_num, a.ncrit, a.iters)
    st = a.astep
    lines += ["PACC", pol_file, "",
              f"ASEQ 0 {_fmt(a.amax)} {_fmt(st)}",
              "INIT",
              f"ASEQ {_fmt(-st)} {_fmt(a.amin)} {_fmt(-st)}",
              "PACC", "", "QUIT", ""]
    return "\n".join(lines)


def cp_commands(airfoil_name, delta, re_num, a, cp_file, pol_file):
    lines = _geometry_block(airfoil_name, delta, a.hinge, a.hinge_yt)
    lines += _oper_block(re_num, a.ncrit, a.iters)
    lines += ["PACC", pol_file, "",
              (f"ASEQ 0 {_fmt(a.alpha)} 0.5" if a.alpha >= 0.5 else f"ALFA {_fmt(a.alpha)}"),
              "PACC", f"CPWR {cp_file}", "", "QUIT", ""]
    return "\n".join(lines)


def run_xfoil(xfoil, cmds, workdir, log_name, timeout):
    try:
        p = subprocess.run([xfoil], input=cmds, text=True, capture_output=True, cwd=workdir,
                           timeout=timeout)
        out = p.stdout + ("\n--- stderr ---\n" + p.stderr if p.stderr else "")
        ok = True
    except subprocess.TimeoutExpired as e:
        out = (e.stdout or "") if isinstance(e.stdout, str) else ""
        out += f"\n*** TIMEOUT after {timeout} s ***"
        ok = False
    with open(os.path.join(workdir, log_name), "w", encoding="utf-8", errors="replace") as f:
        f.write("=== commands ===\n" + cmds + "\n=== xfoil output ===\n" + out)
    return ok


# -----------------------------------------------------------------------------
# Readers
# -----------------------------------------------------------------------------
def _floats(tokens):
    try:
        return [float(t) for t in tokens]
    except ValueError:
        return None


def read_polar(path):
    """alpha, CL, CD, CM, Top_Xtr, Bot_Xtr from an XFOIL PACC file (sorted, de-duplicated)."""
    if not os.path.exists(path):
        return None
    lines = open(path, encoding="utf-8", errors="replace").read().splitlines()
    start = 0
    for i, ln in enumerate(lines):
        if ln.strip().startswith("------"):
            start = i + 1
    rows = []
    for ln in lines[start:]:
        v = _floats(ln.split())
        if v and len(v) >= 7:
            rows.append([v[0], v[1], v[2], v[4], v[5], v[6]])
        elif v and len(v) >= 5:
            rows.append([v[0], v[1], v[2], v[4], math.nan, math.nan])
    if not rows:
        return None
    a = np.array(rows)
    a = a[np.argsort(a[:, 0])]
    _, keep = np.unique(a[:, 0], return_index=True)
    return a[keep]


def value_at_alpha(pol, alpha, max_gap=1.0):
    """Cl, Cd, Cm, Top_Xtr, Bot_Xtr at alpha: exact point, else linear interpolation between
    neighbours no more than max_gap degrees away on each side; else NaN."""
    if pol is None:
        return (math.nan,) * 5, "no polar"
    al = pol[:, 0]
    hit = np.where(np.isclose(al, alpha, atol=1e-6))[0]
    if hit.size:
        r = pol[hit[0]]
        return tuple(float(r[k]) for k in (1, 2, 3, 4, 5)), "converged"
    lo = al[al < alpha]
    hi = al[al > alpha]
    if lo.size and hi.size and alpha - lo.max() <= max_gap and hi.min() - alpha <= max_gap:
        out = tuple(float(np.interp(alpha, al, pol[:, k])) for k in (1, 2, 3, 4, 5))
        return out, f"interpolated ({lo.max():g} to {hi.min():g} deg)"
    return (math.nan,) * 5, "not converged near alpha"


def read_cp(path):
    if not os.path.exists(path):
        return None
    rows = []
    for ln in open(path, encoding="utf-8", errors="replace"):
        v = _floats(ln.split())
        if v and len(v) >= 2:
            rows.append((v[0], v[-1]))
    if len(rows) < 10:
        return None
    a = np.array(rows)
    ile = int(np.argmin(a[:, 0]))
    return a[: ile + 1][::-1], a[ile:]          # upper (LE->TE), lower (LE->TE)


def thin_airfoil_flap_slope(hinge_x):
    """Thin-airfoil flap effectiveness dCl/d(delta) per degree, flap from hinge_x to TE."""
    th = math.acos(1.0 - 2.0 * hinge_x)
    return 2.0 * (math.pi - th + math.sin(th)) * math.pi / 180.0


# -----------------------------------------------------------------------------
# Plots
# -----------------------------------------------------------------------------
INK, MUTED, GRID, AXIS = "#1E293B", "#5B6B7F", "#E7E7E7", "#C2C2C2"
RE_COLORS = ["#519ced", "#1757ac"]                 # low Re -> high Re (one hue, light -> dark)
D_COLORS = ["#257de0", "#f47230", "#00b894"]      # flap angles in the Cp chart (separate chart)


def _style(plt):
    for f in ("/usr/share/fonts/opentype/inter/Inter-Regular.otf",):
        if os.path.exists(f):
            from matplotlib import font_manager as fm
            fm.fontManager.addfont(f)
            plt.rcParams["font.family"] = "Inter"
    plt.rcParams.update({"font.size": 12, "text.color": INK, "axes.labelcolor": INK,
                         "xtick.color": INK, "ytick.color": INK})


def plot_authority(res, slopes, a, out_png):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    _style(plt)
    fig, ax = plt.subplots(figsize=(6.04, 3.40), dpi=300)
    fig.subplots_adjust(left=0.12, right=0.97, top=0.95, bottom=0.17)
    ax.axvspan(-5, 5, color="#F1F4F8", zorder=0)
    ax.text(0, 0.03, "operating range ±5°", transform=ax.get_xaxis_transform(), ha="center",
            va="bottom", fontsize=10, color=MUTED)
    ymax = 0.0
    cases = [(None, "#9AA3AD", "XFOIL inviscid", (0, (5, 3)))]
    cases += [(r, RE_COLORS[min(i, len(RE_COLORS) - 1)] if len(a.re) > 1 else RE_COLORS[-1],
               f"Re {r/1000:g}k", "-") for i, r in enumerate(sorted(a.re))]
    for re_num, color, label, ls in cases:
        pts = sorted((d, v["cl"]) for (rn, d), v in res.items() if rn == re_num and not math.isnan(v["cl"]))
        if not pts:
            continue
        d, cl = np.array(pts).T
        s = slopes.get(re_num)
        tag = f"{label}: {s:.3f} per deg" if s is not None and not math.isnan(s) else label
        ax.plot(d, cl, color=color, lw=2, ls=ls, zorder=3, label=tag)
        ax.plot(d, cl, "o", ms=6, color=color, mec="white", mew=1.5, zorder=4)
        ymax = max(ymax, float(np.nanmax(cl)))
    ax.set_xlim(-10.5, 10.5)
    ax.set_ylim(0, max(ymax * 1.12, 0.5))
    ax.set_xlabel("Flap angle δ (deg, + down)")
    ax.set_ylabel(f"Lift coefficient at α = {a.alpha:g}°")
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for sd in ("top", "right"):
        ax.spines[sd].set_visible(False)
    for sd in ("left", "bottom"):
        ax.spines[sd].set_color(AXIS)
    ax.legend(loc="upper left", frameon=False, fontsize=10)
    fig.savefig(out_png, dpi=300, facecolor="white")
    plt.close(fig)


def plot_cp(cps, a, out_png):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    _style(plt)
    fig, ax = plt.subplots(figsize=(6.04, 3.40), dpi=300)
    fig.subplots_adjust(left=0.12, right=0.97, top=0.95, bottom=0.17)
    for i, (d, (up, lo)) in enumerate(sorted(cps.items())):
        c = D_COLORS[i % len(D_COLORS)]
        ax.plot(up[:, 0], up[:, 1], color=c, lw=2, label=f"δ = {d:+g}°")
        ax.plot(lo[:, 0], lo[:, 1], color=c, lw=1.6, ls=(0, (4, 2)))
    ax.axvline(a.hinge, color=AXIS, lw=1, ls=(0, (2, 2)))
    ax.text(a.hinge, 0.02, " hinge", transform=ax.get_xaxis_transform(), va="bottom", fontsize=10, color=MUTED)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xlabel("x/c")
    ax.set_ylabel("Pressure coefficient Cp")
    ax.grid(True, color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for sd in ("top", "right"):
        ax.spines[sd].set_visible(False)
    for sd in ("left", "bottom"):
        ax.spines[sd].set_color(AXIS)
    leg = ax.legend(loc="best", frameon=False, fontsize=10,
                    title=f"Re {a.cp_re/1000:g}k, α = {a.alpha:g}°; solid upper, dashed lower")
    leg.get_title().set_fontsize(9.5)
    fig.savefig(out_png, dpi=300, facecolor="white")
    plt.close(fig)


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description="Viscous flap authority of an airfoil with XFOIL.")
    ap.add_argument("--xfoil", default="xfoil.exe" if os.name == "nt" else "xfoil")
    ap.add_argument("--airfoil", default="sd7062.dat")
    ap.add_argument("--re", type=float, nargs="+", default=[50000, 70000])
    ap.add_argument("--ncrit", type=float, default=5)
    ap.add_argument("--alpha", type=float, default=None,
                    help="angle of attack for flap authority, deg (default 4, or from --bem-span)")
    ap.add_argument("--bem-span", default=None,
                    help="bem_span_TSR7.csv from flapjacks_bem.py: use the mean angle of attack over the flap span")
    ap.add_argument("--flap-span", type=float, nargs=2, default=[0.70, 0.90], help="flap span as r/R range")
    ap.add_argument("--deltas", type=float, nargs="+", default=[-10, -7.5, -5, -2.5, 0, 2.5, 5, 7.5, 10])
    ap.add_argument("--fit-range", type=float, default=5.0, help="fit slope over |delta| <= this")
    ap.add_argument("--hinge", type=float, default=0.8, help="hinge x/c (0.8 = 20%% chord flap)")
    ap.add_argument("--hinge-yt", type=float, default=0.5, help="hinge height as fraction of thickness")
    ap.add_argument("--amin", type=float, default=-8.0)
    ap.add_argument("--amax", type=float, default=14.0)
    ap.add_argument("--astep", type=float, default=0.25)
    ap.add_argument("--iters", type=int, default=300)
    ap.add_argument("--cp-deltas", type=float, nargs="+", default=[0, 5, 10])
    ap.add_argument("--cp-re", type=float, default=70000)
    ap.add_argument("--panel-slope", type=float, default=0.066, help="earlier inviscid panel result, per deg")
    ap.add_argument("--timeout", type=int, default=180, help="seconds per XFOIL run")
    ap.add_argument("--outdir", default="flap_runs")
    a = ap.parse_args()
    alpha_note = ""
    if a.alpha is None and a.bem_span:
        rows = list(csv.DictReader(open(a.bem_span, encoding="utf-8-sig")))
        rr = np.array([float(x["r_m"]) for x in rows]); al = np.array([float(x["alpha_deg"]) for x in rows])
        R = rr.max()
        m = (rr >= a.flap_span[0] * R) & (rr <= a.flap_span[1] * R) & np.isfinite(al)
        if not m.any():
            sys.exit("No BEM elements found in the flap span; check --bem-span.")
        a.alpha = round(float(al[m].mean()) * 4) / 4      # nearest 0.25 deg, a point XFOIL actually solves
        alpha_note = (f"alpha from BEM at TSR 7 over r/R {a.flap_span[0]:g}-{a.flap_span[1]:g}: "
                      f"{al[m].min():.2f} to {al[m].max():.2f} deg, mean {al[m].mean():.2f}, using {a.alpha:g} deg")
        print("  " + alpha_note)
    elif a.alpha is None:
        a.alpha = 4.0

    xf = shutil.which(a.xfoil) or (a.xfoil if os.path.exists(a.xfoil) else None)
    if xf:
        xf = os.path.abspath(xf)                  # XFOIL runs inside --outdir, so the path must be absolute
    if not xf:
        sys.exit(f"XFOIL not found: {a.xfoil}. Pass --xfoil with the full path to xfoil.exe.")
    if not os.path.exists(a.airfoil):
        sys.exit(f"Airfoil file not found: {a.airfoil}")
    os.makedirs(a.outdir, exist_ok=True)
    af_name = "airfoil.dat"                       # short name: XFOIL limits file-name length
    shutil.copyfile(a.airfoil, os.path.join(a.outdir, af_name))

    cases = [None] + sorted(a.re)                 # None = inviscid
    res = {}
    n = len(cases) * len(a.deltas)
    k = 0
    for re_num in cases:
        for d in a.deltas:
            k += 1
            tag = _case_tag(re_num, d)
            pol = f"{tag}.pol"
            pp = os.path.join(a.outdir, pol)
            if os.path.exists(pp):
                os.remove(pp)                      # XFOIL appends to an existing polar
            label = "inviscid" if re_num is None else f"Re {re_num:,.0f}"
            print(f"  [{k:2d}/{n}] {label:>10}, flap {d:+5.1f} deg ... ", end="", flush=True)
            ok = run_xfoil(xf, polar_commands(af_name, d, re_num, a, pol), a.outdir, f"{tag}.log", a.timeout)
            p = read_polar(pp)
            (cl, cd, cm, xt, xb), how = value_at_alpha(p, a.alpha)
            if not ok:
                how = "timeout; " + how
            res[(re_num, d)] = dict(cl=cl, cd=cd, cm=cm, xtr_top=xt, xtr_bot=xb, how=how,
                                    npts=0 if p is None else len(p))
            print(f"Cl = {cl:.4f}  ({how})" if not math.isnan(cl) else f"no Cl  ({how})")

    # Cp distributions
    cps = {}
    for d in a.cp_deltas:
        tag = "cp_" + _case_tag(a.cp_re, d)
        cpf, polf = f"{tag}.txt", f"{tag}.pol"
        for f in (cpf, polf):
            if os.path.exists(os.path.join(a.outdir, f)):
                os.remove(os.path.join(a.outdir, f))
        run_xfoil(xf, cp_commands(af_name, d, a.cp_re, a, cpf, polf), a.outdir, f"{tag}.log", a.timeout)
        _, how = value_at_alpha(read_polar(os.path.join(a.outdir, polf)), a.alpha, max_gap=0.0)
        cp = read_cp(os.path.join(a.outdir, cpf))
        if cp is not None and how == "converged":
            cps[d] = cp
        else:
            print(f"  Cp for flap {d:+g} deg skipped: alpha {a.alpha:g} did not converge in that run.")

    # Slopes over the operating range
    slopes = {}
    for re_num in cases:
        pts = [(d, v["cl"]) for (rn, d), v in res.items()
               if rn == re_num and abs(d) <= a.fit_range + 1e-9 and not math.isnan(v["cl"])]
        if len(pts) >= 3:
            dd, cc = np.array(pts).T
            slopes[re_num] = float(np.polyfit(dd, cc, 1)[0])
        else:
            slopes[re_num] = math.nan

    # Sign check: flap down must add lift
    warn = []
    for re_num in cases:
        c0 = res.get((re_num, 0.0), {}).get("cl", math.nan)
        c5 = res.get((re_num, 5.0), {}).get("cl", math.nan)
        if not math.isnan(c0) and not math.isnan(c5) and c5 <= c0:
            warn.append(f"flap +5 deg did not add lift for {'inviscid' if re_num is None else f'Re {re_num:g}'}: check the FLAP sign in the logs")

    # Outputs
    with open(os.path.join(a.outdir, "flap_results.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["case", "Re", "flap_deg", "alpha_deg", "Cl", "Cd", "Cm", "Top_Xtr", "Bot_Xtr",
                    "how", "polar_points"])
        for (re_num, d), v in sorted(res.items(), key=lambda t: (t[0][0] or 0, t[0][1])):
            w.writerow(["inviscid" if re_num is None else "viscous", "" if re_num is None else int(re_num),
                        d, a.alpha, f"{v['cl']:.5f}", f"{v['cd']:.5f}", f"{v['cm']:.5f}",
                        f"{v['xtr_top']:.4f}", f"{v['xtr_bot']:.4f}", v["how"], v["npts"]])

    thin = thin_airfoil_flap_slope(a.hinge)
    inv = slopes.get(None, math.nan)
    lines = [f"Flap authority, SD7062, flap {100*(1-a.hinge):g}% chord (hinge x/c = {a.hinge:g}), alpha = {a.alpha:g} deg, Ncrit = {a.ncrit:g}",
             f"Slope fitted over |delta| <= {a.fit_range:g} deg." + (f"  ({alpha_note})" if alpha_note else ""), "",
             f"  thin-airfoil theory     {thin:.4f} per deg",
             f"  your panel method       {a.panel_slope:.4f} per deg (inviscid)",
             f"  XFOIL inviscid          {inv:.4f} per deg"]
    for r in sorted(a.re):
        s = slopes.get(r, math.nan)
        ratio = s / inv if inv and not math.isnan(inv) and not math.isnan(s) else math.nan
        lines.append(f"  XFOIL viscous, Re {r/1000:g}k  {s:.4f} per deg   = {ratio*100:.0f}% of XFOIL inviscid, "
                     f"{s/a.panel_slope*100:.0f}% of the panel value; +/-5 deg gives +/-{5*s:.2f} in Cl")
    lines += ["", f"Drag and transition at alpha = {a.alpha:g} deg (viscous; x/c of upper-surface transition):"]
    for r in sorted(a.re):
        g = lambda d, key: res.get((r, d), {}).get(key, math.nan)
        cd0, cdp, cdm = g(0.0, "cd"), g(5.0, "cd"), g(-5.0, "cd")
        ld0, ldp = g(0.0, "cl") / cd0 if cd0 else math.nan, g(5.0, "cl") / cdp if cdp else math.nan
        lines.append(f"  Re {r/1000:g}k: Cd {cd0:.4f} at 0 deg, {cdp:.4f} at +5 ({(cdp/cd0-1)*100:+.0f}%), "
                     f"{cdm:.4f} at -5 ({(cdm/cd0-1)*100:+.0f}%); L/D {ld0:.0f} -> {ldp:.0f} at +5")
        lines.append(f"           upper transition x/c: {g(-5.0, 'xtr_top'):.3f} at -5, {g(0.0, 'xtr_top'):.3f} at 0, "
                     f"{g(5.0, 'xtr_top'):.3f} at +5 deg")
    failed = [f"{'inviscid' if rn is None else f'Re {rn:g}'} flap {d:+g}" for (rn, d), v in res.items() if math.isnan(v["cl"])]
    if failed:
        lines += ["", "No Cl at alpha for: " + "; ".join(failed)]
    if warn:
        lines += ["", "WARNING: " + "; ".join(warn)]
    s70 = slopes.get(max(a.re), math.nan)
    if not math.isnan(s70):
        lines += ["", "Suggested slide 11 lines (check before using):",
                  f"  Title: At Re {max(a.re)/1000:g}k, a 20%-chord flap changes the lift coefficient by about {s70:.3f} per degree",
                  f"  Found: +/-5 deg of flap gives about +/-{5*s70:.2f} in lift coefficient (viscous, XFOIL).",
                  f"  Limits: static 2D; XFOIL's e^N transition model; flap gap and hinge leakage not modeled."]
    txt = "\n".join(lines)
    open(os.path.join(a.outdir, "flap_summary.txt"), "w", encoding="utf-8").write(txt + "\n")
    print("\n" + txt)

    try:
        plot_authority(res, slopes, a, os.path.join(a.outdir, "flap_authority.png"))
        if cps:
            plot_cp(cps, a, os.path.join(a.outdir, "flap_cp_viscous.png"))
        print(f"\n  plots -> {a.outdir}/flap_authority.png" + (", flap_cp_viscous.png" if cps else ""))
    except ImportError:
        print("\n  matplotlib not installed: skipped the plots (pip install matplotlib).")


if __name__ == "__main__":
    main()
