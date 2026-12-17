r"""Stage 1, step 1 + 5: measure the R3 single-blade STEP (tessellated by stage1_sc_export.py)
and compare it with the station table.

Inputs : geometry\r3\single_faces.csv (analytic cylinder axes), geometry\r3\single_tess\*.txt
Outputs: geometry\r3_measurements.json, geometry\r3_sections.csv, geometry\r3_vs_table.csv,
         results\course\Stage1_geometry\figures\S1_overlay_r*.png
Frames : R3 hub frame, mm. Shaft axis = +Z. Blade (module 0 deg) along +Y.
Run    : .venv\Scripts\python.exe scripts\stage1_measure_r3.py
"""
import glob
import json
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402
sys.path.insert(0, next(str(p / "plot_style") for p in Path(__file__).resolve().parents
                        if (p / "plot_style").is_dir()))
import house_style as hs  # noqa: E402
hs.use("web")
plt.rcParams["figure.constrained_layout.use"] = False  # layout done below with tight_layout

G = r"C:\FlapJacks_CFD\geometry"
INP = r"C:\FlapJacks_CFD\inputs"
FIG = r"C:\FlapJacks_CFD\results\course\Stage1_geometry\figures"
os.makedirs(FIG, exist_ok=True)


def load_tess(pattern):
    tris = []
    for fn in glob.glob(os.path.join(G, "r3", "single_tess", pattern)):
        with open(fn) as f:
            lines = f.read().split("\n")
        i = 0
        while i < len(lines):
            ln = lines[i].strip()
            if ln.startswith("F "):
                nv, nf = (int(a) for a in ln.split()[1:])
                v = np.loadtxt(lines[i + 1:i + 1 + nv], ndmin=2)
                t = np.loadtxt(lines[i + 1 + nv:i + 1 + nv + nf], dtype=int, ndmin=2)
                tris.append(v[t])
                i += 1 + nv + nf
            else:
                i += 1
    return np.concatenate(tris) if tris else np.zeros((0, 3, 3))


def cut(tris, p0, n):
    """Intersect triangles (m,3,3) with plane (p0, n): returns segment end points (k,2,3)."""
    d = (tris - p0) @ n
    segs = []
    for a, b in ((0, 1), (1, 2), (2, 0)):
        pass
    s = np.sign(d)
    mask = (s.max(1) > 0) & (s.min(1) < 0)
    T, D = tris[mask], d[mask]
    out = []
    for tri, dd in zip(T, D):
        pts = []
        for a, b in ((0, 1), (1, 2), (2, 0)):
            if dd[a] * dd[b] < 0:
                w = dd[a] / (dd[a] - dd[b])
                pts.append(tri[a] + w * (tri[b] - tri[a]))
        if len(pts) == 2:
            out.append(pts)
    return np.array(out)


def sd7062():
    xy = np.loadtxt(os.path.join(INP, "sd7062.dat"), skiprows=1)
    return xy


def main():
    faces = pd.read_csv(os.path.join(G, "r3", "single_faces.csv"))
    cyl = faces[faces.kind == "Cylinder"]
    ps = cyl[cyl.path.str.contains("Pitch_Shaft_Integral")].sort_values("area", ascending=False).iloc[0]
    hp = cyl[cyl.path.str.contains("Headed_hinge_pin")].sort_values("area", ascending=False).iloc[0]
    e_s = np.array([ps.dx, ps.dy, ps.dz]); e_s /= np.linalg.norm(e_s)
    if e_s[1] < 0:
        e_s = -e_s
    pa_pt = np.array([ps.ox, ps.oy, ps.oz])
    # point of the pitch axis closest to the shaft axis (Z axis)
    t = -(pa_pt[:2] @ e_s[:2]) / (e_s[:2] @ e_s[:2])
    P0 = pa_pt + t * e_s
    precone = np.degrees(np.arcsin(e_s[2]))
    e_h = np.array([hp.dx, hp.dy, hp.dz]); e_h /= np.linalg.norm(e_h)
    if e_h[1] < 0:
        e_h = -e_h
    h_pt = np.array([hp.ox, hp.oy, hp.oz])

    blade = np.concatenate([load_tess("*Shell_segment_*"), load_tess("*ATEF*")])
    flap = load_tess("*ATEF*")
    e_x = np.array([1.0, 0, 0])
    e_n = np.cross(e_x, e_s); e_n /= np.linalg.norm(e_n)   # ~ +Z (shaft direction)
    e_x = np.cross(e_s, e_n)

    st = pd.read_csv(os.path.join(INP, "FlapJacks_blade_stations_from_qpr.csv"))
    radii = sorted(set(list(np.arange(140, 621, 10)) + [150, 300, 450, 550]))
    rows = []
    sec_store = {}
    upwind_sign = None
    for r in radii:
        p0 = P0 + r * e_s
        sg = cut(blade, p0, e_s)
        if len(sg) < 10:
            continue
        pts = sg.reshape(-1, 3) - p0
        X, N = pts @ e_x, pts @ e_n
        P = np.column_stack([X, N])
        # chord = farthest pair
        from scipy.spatial import ConvexHull
        h = P[ConvexHull(P).vertices]
        dm = np.linalg.norm(h[:, None] - h[None], axis=2)
        i, j = np.unravel_index(dm.argmax(), dm.shape)
        A, B = h[i], h[j]
        c = dm[i, j]
        # LE = end with the larger nose radius: the TE end is thin. Measure thickness 2% chord from each end.
        u = (B - A) / c
        v = np.array([-u[1], u[0]])
        s_ = (P - A) @ u
        w_ = (P - A) @ v

        def th(at):
            m = np.abs(s_ - at) < 0.02 * c
            return w_[m].max() - w_[m].min() if m.any() else 0
        if th(0.03 * c) < th(0.97 * c):
            A, B = B, A
            u = -u; v = -v
            s_ = (P - A) @ u; w_ = (P - A) @ v
        LE, TE = A, B
        # camber sign: mean of w over the section (relative to chord line) -> suction side direction
        mid = (s_ > 0.2 * c) & (s_ < 0.6 * c)
        camber_dir = np.sign((w_[mid].max() + w_[mid].min()))   # + -> suction side on +v
        suction_n = camber_dir * v[1]                              # N component of suction-side normal
        if upwind_sign is None:
            upwind_sign = -np.sign(suction_n)                       # upwind = opposite suction side (in N)
        # twist: LE upwind of TE by theta, measured from the rotor plane
        dX, dN = LE[0] - TE[0], LE[1] - TE[1]
        twist = np.degrees(np.arctan2(upwind_sign * dN, abs(dX)))
        te_m = s_ > c - 0.3
        te_thick = (w_[te_m].max() - w_[te_m].min()) if te_m.sum() > 1 else np.nan
        rows.append(dict(r_mm=r, chord_mm=c, twist_deg=twist, LE_x=LE[0], LE_n=LE[1], TE_x=TE[0], TE_n=TE[1],
                         pitch_axis_xc=float(np.hypot(*LE) / c), te_thick_mm=te_thick, n_pts=len(P)))
        sec_store[r] = P
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(G, "r3_sections.csv"), index=False)

    # rotation direction: LE leads. LE_x sign at mid-span
    le_sign = np.sign(df.LE_x.median() - df.TE_x.median())
    rot = "about -Z (clockwise seen from +Z)" if le_sign > 0 else "about +Z (counter-clockwise seen from +Z)"
    upwind = "+Z" if upwind_sign * e_n[2] > 0 else "-Z"

    # compare with the table at check radii
    chk = []
    for r in (150, 300, 450, 550):
        row = df[df.r_mm == r].iloc[0]
        ct = np.interp(r / 1000, st.r_m, st.chord_mm)
        tt = np.interp(r / 1000, st.r_m, st.twist_deg)
        chk.append(dict(r_mm=r, chord_R3=row.chord_mm, chord_table=ct, d_chord=row.chord_mm - ct,
                        twist_R3=row.twist_deg, twist_table=tt, d_twist=row.twist_deg - tt,
                        pass_chord=abs(row.chord_mm - ct) <= 0.5, pass_twist=abs(row.twist_deg - tt) <= 0.3,
                        LE_x=row.LE_x, LE_n=row.LE_n, TE_x=row.TE_x, TE_n=row.TE_n,
                        pitch_axis_xc=row.pitch_axis_xc, te_thick_mm=row.te_thick_mm))
    chk = pd.DataFrame(chk)
    chk.to_csv(os.path.join(G, "r3_vs_table.csv"), index=False)

    # flap extents along the hinge axis
    fv = flap.reshape(-1, 3)
    sh = (fv - h_pt) @ e_h
    hinge_r0 = (h_pt - P0) @ e_s
    # hinge chordwise position (x/c) at flap mid-span
    rmid = hinge_r0 + 0.5 * (sh.min() + sh.max())
    rowm = df.iloc[(df.r_mm - rmid).abs().argmin()]
    hp_at = h_pt + ((P0 + rmid * e_s - h_pt) @ e_s) * e_h
    hx = (hp_at - (P0 + rowm.r_mm * e_s)) @ e_x
    hn = (hp_at - (P0 + rowm.r_mm * e_s)) @ e_n
    LE = np.array([rowm.LE_x, rowm.LE_n]); TE = np.array([rowm.TE_x, rowm.TE_n])
    hinge_xc = float((np.array([hx, hn]) - LE) @ (TE - LE) / np.linalg.norm(TE - LE) ** 2)
    meas = dict(
        pitch_axis=dict(point_mm=P0.tolist(), direction=e_s.tolist(), x_mm=float(P0[0]),
                        note="from the largest cylinder of B1_Pitch_Shaft_Integral_Inboard_Shoulder (r 5 mm)"),
        precone_deg=float(precone), precone_note="angle of the pitch axis above the XY rotor plane, toward +Z",
        hinge_axis=dict(point_mm=h_pt.tolist(), direction=e_h.tolist(),
                        sweep_vs_pitch_axis_deg=float(np.degrees(np.arccos(e_h @ e_s))),
                        x_over_c_at_flap_midspan=hinge_xc, r_mid_mm=float(rmid),
                        note="largest cylinder (r 1 mm) of Headed_hinge_pin"),
        flap_span_mm=dict(inboard=float(hinge_r0 + sh.min()), outboard=float(hinge_r0 + sh.max()),
                          note="ATEF_with_control_horn extent along the hinge axis, measured from the pitch-axis origin; includes the control horn"),
        flap_cove_gap_mm=0.55, flap_end_play_mm=0.30, gap_source="Mechanical_review_notes.txt (nominal); sealed in the course track",
        te_thickness_mm=dict(median=float(df.te_thick_mm.median()), by_check_radius=chk.te_thick_mm.tolist()),
        tip_r_mm=float(df.r_mm.max()),
        rotation=rot, upwind_side=upwind,
        module0_azimuth="blade along +Y (module at 0 deg); others at 120 and 240 deg about Z",
    )
    with open(os.path.join(G, "r3_measurements.json"), "w") as f:
        json.dump(meas, f, indent=1)
    print(json.dumps(meas, indent=1))
    print(chk.to_string())

    # overlay plots
    af = sd7062()
    for r in (150, 300, 450, 550):
        P = sec_store[r]
        row = df[df.r_mm == r].iloc[0]
        ct = np.interp(r / 1000, st.r_m, st.chord_mm)
        tt = np.radians(np.interp(r / 1000, st.r_m, st.twist_deg))
        # table section: chord ct, LE at the R3 LE position, rotated by table twist, same orientation as R3
        LE = np.array([row.LE_x, row.LE_n]); TE = np.array([row.TE_x, row.TE_n])
        dirx = np.sign(TE[0] - LE[0])
        ang = np.arctan2(TE[1] - LE[1], TE[0] - LE[0])
        # build table section in chord frame then rotate to (R3 chord angle - (twist_R3 - twist_table))
        ang_t = ang + dirx * upwind_sign * 0  # placeholder for same frame
        dtw = np.radians(row.twist_deg) - tt
        ang_t = ang + dirx * upwind_sign * dtw * (1 if dirx > 0 else -1) * 0 + 0
        # camber orientation from R3 section: flip the airfoil y if needed so it matches
        best = None
        for flip in (1, -1):
            xy = af.copy(); xy[:, 1] *= flip
            xy *= ct
            rot_m = np.array([[np.cos(ang), -np.sin(ang)], [np.sin(ang), np.cos(ang)]])
            q = xy @ rot_m.T + LE
            from scipy.spatial import cKDTree
            dd = cKDTree(P).query(q)[0].mean()
            if best is None or dd < best[0]:
                best = (dd, q, flip)
        fig, ax = plt.subplots(figsize=hs.fs(10, 5.6))
        ax.plot(P[:, 0], P[:, 1], ".", ms=1.5, color="0.3", label="R3 CAD section (tessellated)")
        ax.plot(best[1][:, 0], best[1][:, 1], "-", color="#D55E00", lw=1.2,
                label="Station table + SD7062, chord %.1f mm (R3 chord line)" % ct)
        ax.plot(0, 0, "k+", ms=12, label="pitch axis")
        ax.set_aspect("equal")
        ax.set_xlabel("x in rotor plane, mm (R3 hub frame)", fontsize="large")
        ax.set_ylabel("n along shaft axis, mm", fontsize="large")
        ax.set_title("r = %d mm: chord R3 %.2f vs table %.2f mm; twist R3 %.2f vs table %.2f deg" % (
            r, row.chord_mm, ct, row.twist_deg, np.degrees(tt)), fontsize="large")
        ax.legend(fontsize="medium", loc="best")
        ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(FIG, "S1_overlay_r%d.png" % r), dpi=300)
        plt.close(fig)
    # chord / twist distributions
    fig, ax = plt.subplots(1, 2, figsize=hs.fs(10, 5.6))
    ax[0].plot(df.r_mm, df.chord_mm, ".-", label="R3 CAD (measured)")
    ax[0].plot(st.r_m * 1000, st.chord_mm, "o", label="Station table")
    ax[0].set_xlabel("r, mm", fontsize="large"); ax[0].set_ylabel("chord, mm", fontsize="large"); ax[0].legend()
    ax[1].plot(df.r_mm, df.twist_deg, ".-", label="R3 CAD (measured)")
    ax[1].plot(st.r_m * 1000, st.twist_deg, "o", label="Station table")
    ax[1].set_xlabel("r, mm", fontsize="large"); ax[1].set_ylabel("twist, deg", fontsize="large"); ax[1].legend()
    for a in ax:
        a.grid(alpha=0.3)
    fig.suptitle("R3 CAD vs station table")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "S1_chord_twist_R3_vs_table.png"), dpi=300)


if __name__ == "__main__":
    main()
