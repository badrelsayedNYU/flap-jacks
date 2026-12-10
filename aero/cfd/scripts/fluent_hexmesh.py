"""Write a rectilinear (non-uniform) hex mesh in Fluent ASCII .msh format with named zones.

Generalises stage0_make_box_msh.py (same face-orientation convention, verified on the laptop:
the right-hand-rule normal of a face's node list points toward c0).

Usage (from another script):
    from fluent_hexmesh import write_msh
    write_msh(path, x, y, z, cell_zone_fn, bface_zone_fn, iface_zone_fn=None, title="...")

x, y, z           1-D node coordinate arrays (strictly increasing)
cell_zone_fn      f(xc, yc, zc) -> array of cell-zone names (str) for cell centres
bface_zone_fn     f(side, xc, yc, zc) -> array of (name, type) per boundary face on that side.
                  side in {'xmin','xmax','ymin','ymax','zmin','zmax'}; type is a Fluent bc name
                  ('wall','pressure-inlet','pressure-outlet','velocity-inlet','symmetry').
iface_zone_fn     optional f(direction, xc, yc, zc) -> array of names or None for internal faces
                  (to turn selected internal faces into baffles etc.). Not used yet.
Internal faces between two different cell zones go to 'int_<zoneA>_<zoneB>', others to
'interior-<zone>'.
"""
import numpy as np

BC_CODE = {"interior": 2, "wall": 3, "pressure-inlet": 4, "pressure-outlet": 5,
           "symmetry": 7, "velocity-inlet": 10, "mass-flow-inlet": 20}


def write_msh(path, x, y, z, cell_zone_fn, bface_zone_fn, title="hex mesh"):
    x, y, z = (np.asarray(a, float) for a in (x, y, z))
    nx, ny, nz = len(x) - 1, len(y) - 1, len(z) - 1
    ncells = nx * ny * nz

    def nid(i, j, k):
        return 1 + i + (nx + 1) * (j + (ny + 1) * k)

    # ---- cell zones, renumber cells so each zone is contiguous
    xc, yc, zc = 0.5 * (x[1:] + x[:-1]), 0.5 * (y[1:] + y[:-1]), 0.5 * (z[1:] + z[:-1])
    XC, YC, ZC = np.meshgrid(xc, yc, zc, indexing="ij")          # (nx,ny,nz)
    czone = np.asarray(cell_zone_fn(XC, YC, ZC), dtype=object)
    cz_names = list(dict.fromkeys(["fluid"] + sorted(set(czone.ravel()) - {"fluid"})))
    cz_names = [c for c in cz_names if (czone == c).any()]
    newid = np.zeros((nx, ny, nz), dtype=np.int64)
    cell_ranges = {}
    start = 1
    for c in cz_names:
        m = czone == c
        n = int(m.sum())
        # order cells within a zone by the original (i fastest) index for locality
        lin = np.argwhere(m.transpose(2, 1, 0))  # (k,j,i)
        kk, jj, ii = lin[:, 0], lin[:, 1], lin[:, 2]
        newid[ii, jj, kk] = np.arange(start, start + n)
        cell_ranges[c] = (start, start + n - 1)
        start += n

    zones = {}  # name -> (type, list of row arrays)

    def push(name, typ, rows):
        if len(rows) == 0:
            return
        zones.setdefault(name, (typ, []))[1].append(rows)

    def handle(nodes, ip, im, jp, jm, kp, km, hasp, hasm, side_m, side_p, fc):
        """nodes: (m,4) with normal toward + side. (ip,jp,kp) cell on + side, (im,jm,km) on - side."""
        inter = hasp & hasm
        # internal faces
        if inter.any():
            cp = newid[ip[inter], jp[inter], kp[inter]]
            cm = newid[im[inter], jm[inter], km[inter]]
            zp = czone[ip[inter], jp[inter], kp[inter]]
            zm = czone[im[inter], jm[inter], km[inter]]
            rows = np.column_stack([nodes[inter], cp, cm])
            pair = np.array(["interior-" + a if a == b else "int_" + "_".join(sorted((a, b)))
                             for a, b in zip(zp, zm)], dtype=object)
            for nm in np.unique(pair):
                push(nm, "interior", rows[pair == nm])
        # boundary on - side (no - cell): c0 = + cell, normal already toward +
        bm = hasp & ~hasm
        if bm.any():
            c0 = newid[ip[bm], jp[bm], kp[bm]]
            rows = np.column_stack([nodes[bm], c0, np.zeros_like(c0)])
            lab = bface_zone_fn(side_m, *(f[bm] for f in fc))
            _push_labelled(rows, lab)
        bp = hasm & ~hasp
        if bp.any():
            c0 = newid[im[bp], jm[bp], km[bp]]
            rows = np.column_stack([nodes[bp][:, ::-1], c0, np.zeros_like(c0)])
            lab = bface_zone_fn(side_p, *(f[bp] for f in fc))
            _push_labelled(rows, lab)

    def _push_labelled(rows, lab):
        names = np.array([a for a, _ in lab], dtype=object)
        types = {a: t for a, t in lab}
        for nm in np.unique(names):
            push(nm, types[nm], rows[names == nm])

    # x-faces
    i, j, k = (a.ravel() for a in np.meshgrid(np.arange(nx + 1), np.arange(ny), np.arange(nz), indexing="ij"))
    nodes = np.column_stack([nid(i, j, k), nid(i, j + 1, k), nid(i, j + 1, k + 1), nid(i, j, k + 1)])
    fc = (x[i], yc[j], zc[k])
    handle(nodes, np.minimum(i, nx - 1), np.maximum(i - 1, 0), j, j, k, k, i < nx, i > 0, "xmin", "xmax", fc)
    # y-faces
    i, j, k = (a.ravel() for a in np.meshgrid(np.arange(nx), np.arange(ny + 1), np.arange(nz), indexing="ij"))
    nodes = np.column_stack([nid(i, j, k), nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j, k)])
    fc = (xc[i], y[j], zc[k])
    handle(nodes, i, i, np.minimum(j, ny - 1), np.maximum(j - 1, 0), k, k, j < ny, j > 0, "ymin", "ymax", fc)
    # z-faces
    i, j, k = (a.ravel() for a in np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz + 1), indexing="ij"))
    nodes = np.column_stack([nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k)])
    fc = (xc[i], yc[j], z[k])
    handle(nodes, i, i, j, j, np.minimum(k, nz - 1), np.maximum(k - 1, 0), k < nz, k > 0, "zmin", "zmax", fc)

    nnodes = (nx + 1) * (ny + 1) * (nz + 1)
    Z, Y, X = np.meshgrid(z, y, x, indexing="ij")
    xyz = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

    # zone ids: cells 2.., faces after
    zid = 2
    czid = {}
    for c in cz_names:
        czid[c] = zid
        zid += 1
    fz_order = sorted(zones, key=lambda n: (zones[n][0] != "interior", n))
    nf = sum(sum(len(r) for r in zones[n][1]) for n in fz_order)

    summary = {"cells": ncells, "nodes": nnodes, "faces": nf, "cell_zones": {}, "face_zones": {}}
    with open(path, "w") as f:
        f.write('(0 "%s")\n(2 3)\n' % title)
        f.write("(10 (0 1 %x 0 3))\n" % nnodes)
        f.write("(12 (0 1 %x 0))\n" % ncells)
        f.write("(13 (0 1 %x 0))\n" % nf)
        f.write("(10 (1 1 %x 1 3)(\n" % nnodes)
        np.savetxt(f, xyz, fmt="%.7e")
        f.write("))\n")
        for c in cz_names:
            a, b = cell_ranges[c]
            f.write("(12 (%x %x %x 1 4))\n" % (czid[c], a, b))
            summary["cell_zones"][c] = b - a + 1
        first = 1
        fzid = {}
        for n in fz_order:
            typ, parts = zones[n]
            rows = np.vstack(parts)
            fzid[n] = zid
            f.write("(13 (%x %x %x %x 4)(\n" % (zid, first, first + len(rows) - 1, BC_CODE[typ]))
            np.savetxt(f, rows, fmt="%x")
            f.write("))\n")
            summary["face_zones"][n] = (typ, len(rows))
            first += len(rows)
            zid += 1
        for c in cz_names:
            f.write("(45 (%d fluid %s)())\n" % (czid[c], c))
        for n in fz_order:
            f.write("(45 (%d %s %s)())\n" % (fzid[n], zones[n][0], n))
    return summary


def stretch(a, b, h0, ratio, hmax=None):
    """Nodes from a to b (a<b or a>b), first spacing h0 at a, growing geometrically by ratio,
    capped at hmax; the last spacing is absorbed by uniform rescaling."""
    sgn = 1 if b > a else -1
    L = abs(b - a)
    hs, s, h = [], 0.0, h0
    while s + h < L - 1e-12:
        hs.append(h)
        s += h
        h = h * ratio if hmax is None else min(h * ratio, hmax)
    hs.append(L - s)
    if hs[-1] < 0.5 * hs[-2] and len(hs) > 1:
        hs[-2] += hs[-1]
        hs.pop()
    hs = np.array(hs) * (L / sum(hs))
    return a + sgn * np.concatenate([[0.0], np.cumsum(hs)])


def uniform(a, b, h):
    n = max(1, int(round(abs(b - a) / h)))
    return np.linspace(a, b, n + 1)


def join(*segs):
    out = [segs[0]]
    for s in segs[1:]:
        assert abs(s[0] - out[-1][-1]) < 1e-9, (s[0], out[-1][-1])
        out.append(s[1:])
    return np.concatenate(out)
