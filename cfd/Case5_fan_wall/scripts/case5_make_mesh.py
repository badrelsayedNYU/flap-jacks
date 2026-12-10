r"""Case 5 (fan wall) mesh: structured hex, Fluent .msh with named zones.

Frame: x = downstream (fan exit plane x = 0), y = lateral (wall centred on y = 0), z = up (floor z = 0).
Fan wall: 3 x 3 (or 4 x 4) 20-inch box fans, housings 20.5 x 21.75 in (0.5207 x 0.5525 m),
centred on hub height 0.90 m. Each fan outlet = annulus r_hub < r < r_tip on the x = 0 plane
(velocity inlet, one zone per fan so each can have its own swirl axis). Motor hubs and the
housing frame are walls. Behind-the-wall plane outside the wall footprint is an ambient
pressure inlet (entrainment). Straightener (egg-crate + screen) = porous cell zone
0 < x < L_STR over the wall footprint. Sides and top are pressure-outlet openings (default
room: floor, open sides and top), outlet far downstream.

Usage: python case5_make_mesh.py [--grid 3|4] [--h 0.035] [--out case5\mesh\c5_3x3.msh]
"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fluent_hexmesh import join, stretch, uniform, write_msh  # noqa: E402

IN = 0.0254
HOUSING_W, HOUSING_H = 20.5 * IN, 21.75 * IN     # 0.5207 x 0.5525 m (project plan §0.4)
R_TIP = 10.0 * IN                                # 20-inch blade -> 0.254 m
R_HUB = 0.06                                     # assumed motor-hub blockage radius (flagged)
Z_HUB = 0.90                                     # rotor hub height (project plan §5.6)
L_STR = 0.10                                     # straightener depth (assumed, flagged)
X_PLANES = (L_STR + 1.5, L_STR + 2.0)            # rotor planes 1.5 m and 2.0 m from straightener exit


def geometry(ngrid):
    W, H = ngrid * HOUSING_W, ngrid * HOUSING_H
    offs = (np.arange(ngrid) - (ngrid - 1) / 2)
    centres = [(oy * HOUSING_W, Z_HUB + oz * HOUSING_H) for oz in offs[::-1] for oy in offs]
    z0 = Z_HUB - H / 2
    if z0 < 0:  # 4 x 4 wall would hit the floor: raise it to sit on the floor (flagged)
        shift = -z0
        centres = [(c[0], c[1] + shift) for c in centres]
        z0 = 0.0
    return dict(W=W, H=H, y0=-W / 2, y1=W / 2, z0=z0, z1=z0 + H, centres=centres)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--grid", type=int, default=3)
    ap.add_argument("--h", type=float, default=0.035, help="core cell size, m")
    ap.add_argument("--out", default=r"C:\FlapJacks_CFD\case5\mesh\c5_3x3.msh")
    a = ap.parse_args()
    g = geometry(a.grid)
    h = a.h
    ymax = g["y1"] + 1.75          # >= 1.5 m clearance from the jet edge
    zmax = g["z1"] + 1.6
    xmax = X_PLANES[1] + 4.4       # outlet ~4.4 m past the far rotor plane
    ycore = g["y1"] + 0.25
    zcore = g["z1"] + 0.25
    xcore = X_PLANES[1] + 0.5

    x = join(uniform(0.0, L_STR, 0.02), uniform(L_STR, xcore, h), stretch(xcore, xmax, h, 1.15))
    yh = join(uniform(0.0, ycore, h), stretch(ycore, ymax, h, 1.18))
    y = np.concatenate([-yh[::-1], yh[1:]])
    z = join(stretch(0.0, 0.03, 0.01, 1.2), uniform(0.03, zcore, h), stretch(zcore, zmax, h, 1.18))

    in_wall_yz = lambda yy, zz: (yy > g["y0"]) & (yy < g["y1"]) & (zz > g["z0"]) & (zz < g["z1"])

    def cell_zone(X, Y, Z):
        out = np.full(X.shape, "fluid", dtype=object)
        out[(X < L_STR) & in_wall_yz(Y, Z)] = "straightener"
        return out

    def bface(side, xc, yc, zc):
        n = len(xc)
        if side == "xmin":
            lab = np.full(n, "entrain_back", dtype=object)
            typ = {"entrain_back": "pressure-inlet", "fanwall_housing": "wall", "motor_hubs": "wall"}
            lab[in_wall_yz(yc, zc)] = "fanwall_housing"
            for i, (cy, cz) in enumerate(g["centres"]):
                r = np.hypot(yc - cy, zc - cz)
                lab[(r < R_TIP) & (r >= R_HUB)] = "fan_%d" % (i + 1)
                lab[r < R_HUB] = "motor_hubs"
                typ["fan_%d" % (i + 1)] = "velocity-inlet"
            return [(s, typ[s]) for s in lab]
        if side == "xmax":
            return [("outlet", "pressure-outlet")] * n
        if side == "zmin":
            return [("floor", "wall")] * n
        if side == "zmax":
            return [("top_open", "pressure-outlet")] * n
        return [("sides_open", "pressure-outlet")] * n

    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    s = write_msh(a.out, x, y, z, cell_zone, bface, title="FlapJacks Case5 fan wall %dx%d" % (a.grid, a.grid))
    # exact face areas of each fan zone (staircase approximation of the annulus)
    yc, zc = 0.5 * (y[1:] + y[:-1]), 0.5 * (z[1:] + z[:-1])
    dy, dz = np.diff(y), np.diff(z)
    YC, ZC = np.meshgrid(yc, zc, indexing="ij")
    A = np.outer(dy, dz)
    fan_area = {}
    for i, (cy, cz) in enumerate(g["centres"]):
        r = np.hypot(YC - cy, ZC - cz)
        fan_area["fan_%d" % (i + 1)] = float(A[(r < R_TIP) & (r >= R_HUB)].sum())
    meta = dict(summary=s, grid=a.grid, h=h, nx=len(x) - 1, ny=len(y) - 1, nz=len(z) - 1,
                domain=dict(xmax=xmax, ymax=ymax, zmax=zmax), wall=g, R_TIP=R_TIP, R_HUB=R_HUB,
                L_STR=L_STR, X_PLANES=X_PLANES, fan_area_m2=fan_area,
                annulus_exact_m2=float(np.pi * (R_TIP ** 2 - R_HUB ** 2)))
    with open(os.path.splitext(a.out)[0] + "_meta.json", "w") as f:
        json.dump(meta, f, indent=1, default=str)
    print(json.dumps({k: meta[k] for k in ("nx", "ny", "nz", "fan_area_m2", "annulus_exact_m2")}, indent=1))
    print("cells", s["cells"], "zones", s["cell_zones"])
    for k, v in s["face_zones"].items():
        print("  ", k, v)


if __name__ == "__main__":
    main()
