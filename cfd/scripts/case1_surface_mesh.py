r"""Case 1: write the boundary (surface) mesh of the 120 deg sector + blade in Fluent .msh format, for
Fluent Meshing to fill (prisms on the blade, tets/polys elsewhere).

Domain (project plan §9): 120 deg sector about +Z, theta 30..150 deg (blade on +Y at 90 deg); inlet 2D
upstream, outlet 5D downstream, outer radius 2D (D = 1.26 m); hub cylinder r = 0.060 m along the axis
(no-slip over the R3 hub length |z| <= 30 mm -> zone hub_wall, free-slip elsewhere -> hub_slip).
Periodic sides: periodic_a (theta 30) and periodic_b (theta 150) carry IDENTICAL node layouts
(b = a rotated by +120 deg) so that the solver can make them conformal rotational-periodic.
Wind blows toward +Z for twist_sense +1 (inlet at z = -2D), toward -Z for twist_sense -1.

Usage: python case1_surface_mesh.py --level M1|M2|M3 --delta 0 --pitch 0 --out case1\mesh\<name>_surf.msh
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blade_geometry as bg  # noqa: E402
from fluent_hexmesh import stretch, join, uniform  # noqa: E402

D = 1.26
R_HUB, R_OUT = 0.060, 2 * D
LEVELS = {  # blade surface resolution and domain spacing; ~1.3x refinement per level
    "M1": dict(n_side=36, n_span=110, h_rot=0.030, n_theta=20),
    "M2": dict(n_side=44, n_span=140, h_rot=0.024, n_theta=26),
    "M3": dict(n_side=52, n_span=170, h_rot=0.018, n_theta=32),
}


def dist_r(h):
    return join(uniform(R_HUB, 0.12, h / 3), uniform(0.12, 0.75, h), stretch(0.75, R_OUT, h, 1.2))


# Slip "spinner / tail cone" (5 Dec, deviation): the 0.060 m slip cylinder ran the full 8.8 m length of the
# domain, and the far-field cells (up to 0.3 m) wrapped around it gave hundreds of near-degenerate poly cells
# (orthogonal quality ~0, negative volumes) along the hub -> solver divergence on M2. The slip hub now keeps
# r = 0.060 m from 0.25 m upstream to 0.30 m downstream of the rotor plane and widens smoothly (cubic) to
# R_FAR on cones of 1.25 m (upstream) and 1.30 m (downstream) length.
R_FAR = 0.25
Z_HUB_UP, Z_HUB_DN, L_UP, L_DN = -0.25, 0.30, 1.25, 1.30
DZ_MAX = 0.25   # cap on the axial spacing (keeps the hub / periodic faces near the axis from very high aspect ratio)


def r_hub(z, wind):
    zz = np.asarray(z) * wind
    t_up = np.clip((Z_HUB_UP - zz) / L_UP, 0, 1)
    t_dn = np.clip((zz - Z_HUB_DN) / L_DN, 0, 1)
    s = lambda t: t * t * (3 - 2 * t)  # noqa: E731
    return R_HUB + (R_FAR - R_HUB) * np.maximum(s(t_up), s(t_dn))


def map_r(r, rh):
    """Radial node r (built for hub radius R_HUB) mapped to a hub radius rh, keeping R_OUT fixed."""
    return rh + (r - R_HUB) * (R_OUT - rh) / (R_OUT - R_HUB)


def cap_spacing(a, dmax):
    out = [a[0]]
    for b in a[1:]:
        n = int(np.ceil(abs(b - out[-1]) / dmax))
        out += list(np.linspace(out[-1], b, n + 1)[1:])
    return np.array(out)


def dist_z(h, up):
    """z nodes from inlet (z = -2D*up) to outlet (+5D*up); fine band around the rotor and 1D wake."""
    a = join(stretch(-0.25, -2 * D, h, 1.2)[::-1], uniform(-0.25, 1.35, h), stretch(1.35, 5 * D, h, 1.15))
    a = cap_spacing(a, DZ_MAX)
    return a if up > 0 else -a[::-1]


def grid_tris(P, flip=False):
    """P: (ni, nj, 3) structured nodes -> triangles indices into P.reshape(-1,3)."""
    ni, nj = P.shape[:2]
    idx = np.arange(ni * nj).reshape(ni, nj)
    a, b, c, d = idx[:-1, :-1], idx[1:, :-1], idx[1:, 1:], idx[:-1, 1:]
    t = np.concatenate([np.stack([a, b, c], -1).reshape(-1, 3), np.stack([a, c, d], -1).reshape(-1, 3)])
    return t[:, ::-1] if flip else t


def build_domain(level, wind):
    L = LEVELS[level]
    r = dist_r(L["h_rot"])
    z = dist_z(L["h_rot"], wind)
    th = np.radians(np.linspace(30, 150, L["n_theta"] + 1))
    surfs = []
    # periodic a (theta 30) and b (theta 150): nodes (r, z)
    rh = r_hub(z, wind)
    for name, t0 in (("periodic_a", th[0]), ("periodic_b", th[-1])):
        Rg, Zg = np.meshgrid(r, z, indexing="ij")
        Rg = map_r(Rg, rh[None, :])
        P = np.stack([Rg * np.cos(t0), Rg * np.sin(t0), Zg], -1)
        surfs.append((name, P))
    # hub (r = r_hub(z)) and outer (r = R_OUT): nodes (theta, z)
    for name in ("hub", "outer"):
        Tg, Zg = np.meshgrid(th, z, indexing="ij")
        rr = np.broadcast_to(rh[None, :], Tg.shape) if name == "hub" else R_OUT
        surfs.append((name, np.stack([rr * np.cos(Tg), rr * np.sin(Tg), Zg], -1)))
    # inlet / outlet: nodes (theta, r)
    for name, zz, rhe in (("inlet", z[0], rh[0]), ("outlet", z[-1], rh[-1])):
        Tg, Rg = np.meshgrid(th, map_r(r, rhe), indexing="ij")
        surfs.append((name, np.stack([Rg * np.cos(Tg), Rg * np.sin(Tg), np.full_like(Tg, zz)], -1)))
    return surfs


def merge(blade, surfs):
    """Merge all surfaces into one node list (welding coincident nodes on shared domain edges)."""
    allP, allT, allZ = [], [], []
    off = 0
    for name, P in surfs:
        T = grid_tris(P)
        Pf = P.reshape(-1, 3)
        if name == "hub":   # split hub into no-slip (|z|<=30 mm) and slip
            cz = Pf[T].mean(1)[:, 2]
            Z = np.where(np.abs(cz) <= 0.030, "hub_wall", "hub_slip")
        else:
            Z = np.full(len(T), name, dtype=object)
        allP.append(Pf); allT.append(T + off); allZ.append(Z); off += len(Pf)
    P = np.concatenate(allP); T = np.concatenate(allT); Z = np.concatenate(allZ)
    # weld domain nodes
    key = np.round(P / 1e-7).astype(np.int64)
    _, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
    P = P[first]; T = first_inverse = inv.ravel()[T]
    # blade (separate closed surface)
    nb = len(P)
    P = np.concatenate([P, blade["nodes"]])
    T = np.concatenate([T, blade["tris"] + nb])
    Z = np.concatenate([Z, blade["zones"].astype(object)])
    return P, T, Z


def orient_domain(P, T, Z, wind):
    """Fluent boundary faces: make the domain faces point INTO the fluid (consistent), blade faces point
    into the fluid as well (outward from the blade solid). Fluent Meshing re-orients anyway; this keeps
    the file tidy."""
    C = P[T].mean(1)
    N = np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]])
    inward = np.zeros_like(C)
    rr = np.hypot(C[:, 0], C[:, 1]) + 1e-30
    radial = np.column_stack([C[:, 0] / rr, C[:, 1] / rr, np.zeros(len(C))])
    m = np.isin(Z, ["hub_wall", "hub_slip"]); inward[m] = radial[m]
    m = Z == "outer"; inward[m] = -radial[m]
    m = Z == "inlet"; inward[m] = [0, 0, wind]
    m = Z == "outlet"; inward[m] = [0, 0, -wind]
    for name, t0 in (("periodic_a", np.radians(30)), ("periodic_b", np.radians(150))):
        m = Z == name
        tang = np.array([-np.sin(t0), np.cos(t0), 0.0])
        inward[m] = tang if name == "periodic_a" else -tang
    dom = np.isin(Z, ["hub_wall", "hub_slip", "outer", "inlet", "outlet", "periodic_a", "periodic_b"])
    flip = dom & ((N * inward).sum(1) < 0)
    T[flip] = T[flip][:, ::-1]
    return T


def write_boundary_msh(path, P, T, Z, title):
    names = list(dict.fromkeys(Z))
    order = np.argsort([names.index(z) for z in Z], kind="stable")
    T, Z = T[order], Z[order]
    with open(path, "w") as f:
        f.write('(0 "%s")\n(2 3)\n' % title)
        f.write("(10 (0 1 %x 0 3))\n" % len(P))
        f.write("(13 (0 1 %x 0))\n" % len(T))
        f.write("(10 (1 1 %x 1 3)(\n" % len(P))
        np.savetxt(f, P, fmt="%.9e")
        f.write("))\n")
        first, zid = 1, 3
        zids = {}
        for nm in names:
            m = Z == nm
            rows = np.column_stack([T[m] + 1, np.zeros((m.sum(), 2), int)])
            # bc type: 3 = wall for everything; zone types are set in the solver
            f.write("(13 (%x %x %x 3 3)(\n" % (zid, first, first + m.sum() - 1))
            np.savetxt(f, rows, fmt="%x")
            f.write("))\n")
            zids[nm] = zid
            first += m.sum(); zid += 1
        for nm in names:
            f.write("(45 (%d wall %s)())\n" % (zids[nm], nm))
    return {nm: int((Z == nm).sum()) for nm in names}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--level", default="M2")
    ap.add_argument("--delta", type=float, default=0.0)
    ap.add_argument("--pitch", type=float, default=0.0)
    ap.add_argument("--twist-sense", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    L = LEVELS[a.level]
    blade = bg.build_blade(n_side=L["n_side"], n_span=L["n_span"], delta_deg=a.delta, pitch_deg=a.pitch,
                           twist_sense=a.twist_sense)
    rep = bg.blade_report(blade)
    wind = 1 if a.twist_sense > 0 else -1
    surfs = build_domain(a.level, wind)
    P, T, Z = merge(blade, surfs)
    T = orient_domain(P, T, Z, wind)
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    zc = write_boundary_msh(a.out, P, T, Z, "FlapJacks Case1 %s delta %+g pitch %+g" % (a.level, a.delta, a.pitch))
    meta = dict(level=a.level, delta=a.delta, pitch=a.pitch, twist_sense=a.twist_sense, wind_dir_z=wind,
                blade=rep, zones=zc, nodes=len(P), faces=len(T), R_HUB=R_HUB, R_OUT=R_OUT, D=D,
                hub_profile=dict(R_FAR=R_FAR, z_up=Z_HUB_UP, z_dn=Z_HUB_DN, L_up=L_UP, L_dn=L_DN, dz_max=DZ_MAX))
    json.dump(meta, open(os.path.splitext(a.out)[0] + "_meta.json", "w"), indent=1)
    print(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()

