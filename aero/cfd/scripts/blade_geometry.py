r"""Stage 1: clean aerodynamic blade (and Case 1 sector domain) as triangulated surfaces.

Blade: SD7062 sections from the station table (linear chord/twist interpolation, as BEM), stacked on
the R3 pitch axis (x/c 0.3026, precone 2.50 deg, through (0,0,-2.62) mm in the R3 hub frame),
TE thickened to 0.3 mm (R3 TE is sharp), flat root cap at r_root (R3 shell starts at 129.7 mm) and
flat tip cap at r_tip. Flap: aft of the hinge line x/c = 0.794 (R3 hinge pin), spanwise between the
R3 flap ends; deflection delta in the AERO sign (+ = TE toward the pressure side, adds lift).
Course track: hinge cove and flap-end gaps SEALED (smooth morph over a short band) - logged deviation.

twist_sense: +1 = turbine-correct (LE upwind, keeps the R3 camber direction: suction side toward
+Z, wind blowing toward +Z); -1 = as built in R3 (see RUN_LOG stop-and-ask, 4 Dec).
Rotation: LE leads at -x for the blade on +Y -> rotor turns about +Z.

All lengths in metres in the output. Frame = R3 hub frame (x, y, z) with the module at 0 deg on +Y.
"""
import numpy as np
import pandas as pd

INP = r"C:\FlapJacks_CFD\inputs"
R3 = dict(P0=np.array([0.0, 0.0, -2.619656e-3]),
          e_s=np.array([0.0, 0.9990482214640349, 0.04361939006392115]),
          xc_pitch=0.3026, xc_hinge=0.794, flap_in=0.460, flap_out=0.572,
          r_root=0.130, r_tip=0.629, te_thick=0.3e-3)


def airfoil_halves(n_side, xc_hinge=None):
    """SD7062 upper/lower surfaces resampled at common x stations (cosine + hinge clustering)."""
    xy = np.loadtxt(INP + r"\sd7062.dat", skiprows=1)
    ile = np.argmin(xy[:, 0])
    up = xy[:ile + 1][::-1]
    lo = xy[ile:]
    beta = np.linspace(0, np.pi, n_side)
    # 60 % full cosine (LE + TE clustering) + 40 % half cosine (LE only): TE spacing ~1.8 % c instead of 0.2 % c,
    # which keeps the TE / tip-cap triangles from becoming slivers (Fluent prism growth stalled on them)
    x = 0.6 * 0.5 * (1 - np.cos(beta)) + 0.4 * (1 - np.cos(0.5 * beta))
    if xc_hinge is not None:   # pull a few points toward the hinge
        # add hinge points only where they are >= 0.45 local spacings from existing points (no sliver triangles)
        for xh in xc_hinge + np.array([-0.03, -0.015, -0.006, 0, 0.006, 0.015, 0.03]):
            k = np.searchsorted(x, xh)
            loc = x[min(k, len(x) - 1)] - x[max(k - 1, 0)]
            if np.min(np.abs(x - xh)) >= 0.45 * loc:
                x = np.sort(np.append(x, xh))
    yu = np.interp(x, up[:, 0], up[:, 1])
    yl = np.interp(x, lo[:, 0], lo[:, 1])
    return x, yu, yl


def smooth(t):
    t = np.clip(t, 0, 1)
    return t * t * (3 - 2 * t)


def build_blade(n_side=70, n_span=90, delta_deg=0.0, pitch_deg=0.0, twist_sense=+1, cove_band=0.02,
                end_band=0.003, geo=R3):
    st = pd.read_csv(INP + r"\FlapJacks_blade_stations_from_qpr.csv")
    e_s = geo["e_s"] / np.linalg.norm(geo["e_s"])
    e_x = np.array([1.0, 0, 0]); e_n = np.cross(e_x, e_s); e_n /= np.linalg.norm(e_n); e_x = np.cross(e_s, e_n)
    x, yu, yl = airfoil_halves(n_side, geo["xc_hinge"])
    # TE thickness: add linearly with x so the TE is te_thick thick (per unit chord: te/c)
    # spanwise stations: clustered at root, tip, flap ends
    key = [geo["r_root"], geo["flap_in"] - end_band, geo["flap_in"], geo["flap_in"] + end_band,
           geo["flap_out"] - end_band, geo["flap_out"], geo["flap_out"] + end_band, geo["r_tip"]]
    u_ = np.linspace(0, 1, n_span)
    base = geo["r_root"] + (geo["r_tip"] - geo["r_root"]) * (0.6 * u_ + 0.4 * 0.5 * (1 - np.cos(np.pi * u_)))
    s_all = np.unique(np.round(np.concatenate([base, key,
                                               np.linspace(geo["flap_in"] - 3 * end_band, geo["flap_in"] + 3 * end_band, 7),
                                               np.linspace(geo["flap_out"] - 3 * end_band, geo["flap_out"] + 3 * end_band, 7)]), 7))
    s_all = s_all[(s_all >= geo["r_root"]) & (s_all <= geo["r_tip"])]
    # remove near-duplicates
    keep = [s_all[0]]
    for s in s_all[1:]:
        if s - keep[-1] > 0.4e-3:
            keep.append(s)
    s_all = np.array(keep)
    nx = len(x)
    secs = []
    zone_w = []
    for s in s_all:
        c = np.interp(s, st.r_m, st.chord_mm) * 1e-3
        th = np.radians(np.interp(s, st.r_m, st.twist_deg) + pitch_deg)
        th_eff = twist_sense * th
        tt = geo["te_thick"] / c
        yuu = yu + 0.5 * tt * x
        yll = yl - 0.5 * tt * x
        # loop: TE(upper) -> LE -> TE(lower), closed polygon without duplicating LE
        X = np.concatenate([x[::-1], x[1:]])
        Y = np.concatenate([yuu[::-1], yll[1:]])
        # flap morph (aero sign: + moves TE toward the pressure side = -Y in airfoil coords)
        ws = smooth((s - geo["flap_in"]) / end_band) * smooth((geo["flap_out"] - s) / end_band)
        wx = smooth((X - geo["xc_hinge"] + cove_band) / (2 * cove_band))
        a = -np.radians(delta_deg) * ws * wx
        hx = geo["xc_hinge"]; hy = 0.5 * (np.interp(hx, x, yuu) + np.interp(hx, x, yll))
        Xr = hx + (X - hx) * np.cos(a) - (Y - hy) * np.sin(a)
        Yr = hy + (X - hx) * np.sin(a) + (Y - hy) * np.cos(a)
        xi = (Xr - geo["xc_pitch"]) * c
        eta = Yr * c
        d = np.cos(th_eff) * e_x + np.sin(th_eff) * e_n
        m = -np.sin(th_eff) * e_x + np.cos(th_eff) * e_n
        P = geo["P0"] + s * e_s + xi[:, None] * d + eta[:, None] * m
        secs.append(P)
        zone_w.append((np.full_like(X, ws), wx))
    secs = np.array(secs)   # (ns, np, 3)
    ns, npnt, _ = secs.shape
    nodes = secs.reshape(-1, 3)
    idx = np.arange(ns * npnt).reshape(ns, npnt)
    tris, zones = [], []
    for i in range(ns - 1):
        for j in range(npnt):
            j2 = (j + 1) % npnt
            a0, a1, b0, b1 = idx[i, j], idx[i, j2], idx[i + 1, j], idx[i + 1, j2]
            ws = 0.5 * (zone_w[i][0][j] + zone_w[i + 1][0][j])
            wx = 0.5 * (zone_w[i][1][j] + zone_w[i][1][j2])
            if j == npnt - 1:
                z = "blade_te"          # blunt TE face (0.3 mm): own zone, no prisms grown from it
            elif ws > 0.999 and wx > 0.999:
                z = "flap"
            elif ws > 0.999 and wx > 0.001:
                z = "cove"
            elif ws > 0.001 and wx > 0.001:
                z = "flap_ends"
            else:
                z = "blade_main"
            tris += [(a0, a1, b1), (a0, b1, b0)]
            zones += [z, z]
    # caps: pair upper[k] with lower[k] (same x) -> strip triangulation; TE edge closes the loop
    nxu = nx  # upper indices 0..nx-1 run TE->LE, lower nx..2nx-2 run LE+1 -> TE
    def cap(i, zone, flip):
        out = []
        up_i = [idx[i, k] for k in range(nx)][::-1]            # LE -> TE upper
        lo_i = [idx[i, 0 + 0]]                                   # placeholder
        lo_i = [idx[i, nx - 1]] + [idx[i, nx - 1 + k] for k in range(1, nx)]  # LE -> TE lower
        for k in range(nx - 1):
            u0, u1, l0, l1 = up_i[k], up_i[k + 1], lo_i[k], lo_i[k + 1]
            if k == 0:
                t = [(u0, u1, l1)]
            else:
                t = [(u0, u1, l1), (u0, l1, l0)]
            out += [tt[::-1] if flip else tt for tt in t]
        # TE edge: upper TE = idx[i,0], lower TE = idx[i,npnt-1]
        return out
    for t in cap(0, "root", True):
        tris.append(t); zones.append("root")
    for t in cap(ns - 1, "tip", False):
        tris.append(t); zones.append("tip")
    tris = np.array(tris)
    # orient all triangles outward (normal away from the pitch axis line / blade interior)
    cen = nodes[tris].mean(1)
    nrm = np.cross(nodes[tris[:, 1]] - nodes[tris[:, 0]], nodes[tris[:, 2]] - nodes[tris[:, 0]])
    # interior reference: the section centroid at the same span
    sproj = (cen - geo["P0"]) @ e_s
    ci = np.clip(np.searchsorted(s_all, sproj), 0, ns - 1)
    sec_c = secs.mean(1)[ci]
    out_dir = cen - sec_c
    capm = np.isin(np.array(zones), ["root", "tip"])
    out_dir[capm] = (e_s * np.where(np.array(zones)[capm] == "tip", 1, -1)[:, None])
    flip = (nrm * out_dir).sum(1) < 0
    tris[flip] = tris[flip][:, ::-1]
    return dict(nodes=nodes, tris=tris, zones=np.array(zones), s=s_all, secs=secs, n_side=nx,
                e_s=e_s, e_x=e_x, e_n=e_n)


def blade_report(b):
    n = b["nodes"]; t = b["tris"]
    A = 0.5 * np.linalg.norm(np.cross(n[t[:, 1]] - n[t[:, 0]], n[t[:, 2]] - n[t[:, 0]]), axis=1)
    # closedness: every edge shared by exactly two triangles
    e = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
    _, cnt = np.unique(e, axis=0, return_counts=True)
    vol = np.sum(np.einsum("ij,ij->i", n[t[:, 0]], np.cross(n[t[:, 1]], n[t[:, 2]]))) / 6
    return dict(n_tris=len(t), area_m2=float(A.sum()), min_area=float(A.min()),
                open_edges=int((cnt == 1).sum()), nonmanifold=int((cnt > 2).sum()), volume_m3=float(vol),
                zones={z: int((b["zones"] == z).sum()) for z in np.unique(b["zones"])})

