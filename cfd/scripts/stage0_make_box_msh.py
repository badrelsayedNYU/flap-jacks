"""Stage 0: write a structured hex box mesh in Fluent ASCII .msh format.

Used only to probe the Ansys Student cell limit. Not a CFD mesh.
Usage: python stage0_make_box_msh.py NX NY NZ out.msh [--flip]
--flip reverses every face's node order (to test the orientation convention).
Convention used without --flip: right-hand-rule normal of the face nodes points toward c0.
"""
import sys
import numpy as np


def main():
    nx, ny, nz = (int(a) for a in sys.argv[1:4])
    out = sys.argv[4]
    flip = "--flip" in sys.argv

    def nid(i, j, k):
        return 1 + i + (nx + 1) * (j + (ny + 1) * k)

    def cid(i, j, k):
        return 1 + i + nx * (j + ny * k)

    blocks_int, blocks_bnd = [], []

    def add(n, cp, cm, hasp, hasm):
        # n: (m,4) nodes with normal toward +side; cp/cm: cell ids on +/- side
        n = n.copy()
        c0 = np.where(hasp, cp, cm)
        c1 = np.where(hasp & hasm, cm, 0)
        rev = ~hasp  # boundary face on + side: normal must point to the - cell
        n[rev] = n[rev][:, ::-1]
        if flip:
            n = n[:, ::-1]
        rows = np.column_stack([n, c0, c1])
        inter = hasp & hasm
        blocks_int.append(rows[inter])
        blocks_bnd.append(rows[~inter])

    # x-faces
    i, j, k = np.meshgrid(np.arange(nx + 1), np.arange(ny), np.arange(nz), indexing="ij")
    i, j, k = i.ravel(), j.ravel(), k.ravel()
    n = np.column_stack([nid(i, j, k), nid(i, j + 1, k), nid(i, j + 1, k + 1), nid(i, j, k + 1)])
    add(n, cid(np.minimum(i, nx - 1), j, k), cid(np.maximum(i - 1, 0), j, k), i < nx, i > 0)
    # y-faces
    i, j, k = np.meshgrid(np.arange(nx), np.arange(ny + 1), np.arange(nz), indexing="ij")
    i, j, k = i.ravel(), j.ravel(), k.ravel()
    n = np.column_stack([nid(i, j, k), nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j, k)])
    add(n, cid(i, np.minimum(j, ny - 1), k), cid(i, np.maximum(j - 1, 0), k), j < ny, j > 0)
    # z-faces
    i, j, k = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz + 1), indexing="ij")
    i, j, k = i.ravel(), j.ravel(), k.ravel()
    n = np.column_stack([nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k)])
    add(n, cid(i, j, np.minimum(k, nz - 1)), cid(i, j, np.maximum(k - 1, 0)), k < nz, k > 0)

    fi = np.vstack(blocks_int)
    fb = np.vstack(blocks_bnd)
    nnodes = (nx + 1) * (ny + 1) * (nz + 1)
    ncells = nx * ny * nz
    nf = len(fi) + len(fb)

    # node coords, ordering consistent with nid (i fastest)
    x = np.linspace(0, 1, nx + 1)
    y = np.linspace(0, 1, ny + 1)
    z = np.linspace(0, 1, nz + 1)
    Z, Y, X = np.meshgrid(z, y, x, indexing="ij")
    xyz = np.column_stack([X.ravel(), Y.ravel(), Z.ravel()])

    with open(out, "w") as f:
        f.write('(0 "Stage0 box probe %dx%dx%d")\n(2 3)\n' % (nx, ny, nz))
        f.write("(10 (0 1 %x 0 3))\n" % nnodes)
        f.write("(12 (0 1 %x 0))\n" % ncells)
        f.write("(13 (0 1 %x 0))\n" % nf)
        f.write("(10 (1 1 %x 1 3)(\n" % nnodes)
        np.savetxt(f, xyz, fmt="%.6e")
        f.write("))\n")
        f.write("(12 (2 1 %x 1 4))\n" % ncells)
        f.write("(13 (3 1 %x 2 4)(\n" % len(fi))
        np.savetxt(f, fi, fmt="%x")
        f.write("))\n")
        f.write("(13 (4 %x %x 3 4)(\n" % (len(fi) + 1, nf))
        np.savetxt(f, fb, fmt="%x")
        f.write("))\n")
        f.write("(45 (2 fluid fluid)())\n(45 (3 interior interior-fluid)())\n(45 (4 wall walls)())\n")
    print("wrote", out, "cells", ncells, "nodes", nnodes, "faces", nf, "flip", flip)


if __name__ == "__main__":
    main()
