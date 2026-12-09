r"""Probe Fluent Meshing 2026 R1 TUI (objects / prisms / auto-mesh) on the test surface mesh. Needs the
licence free (no solver session running). Writes case1\logs\mesh_probe.txt (+ .trn)."""
import os
import traceback
import ansys.fluent.core as pyfluent

D = r"C:\FlapJacks_CFD\case1"
os.makedirs(D + r"\logs", exist_ok=True)
out = open(D + r"\logs\mesh_probe.txt", "w")


def P(*a):
    print(*a, flush=True)
    out.write(" ".join(str(x) for x in a) + "\n"); out.flush()


def get(root, path):
    obj = root
    for p in path.split("."):
        obj = getattr(obj, p)
    return obj


try:
    m = pyfluent.launch_fluent(mode="meshing", precision="double", processor_count=4, ui_mode="no_gui", cwd=D)
    P("meshing session launched")
    m.transcript.start(D + r"\logs\mesh_probe.trn")
    for path in ("file", "objects", "objects.volumetric_regions", "mesh", "mesh.prism", "mesh.prism.controls",
                 "mesh.scoped_prisms", "mesh.tet", "mesh.poly", "mesh.cell_zone_conditions" if False else "mesh",
                 "boundary", "boundary.manage", "size_functions", "scoped_sizing", "report"):
        try:
            obj = get(m.tui, path)
            P("==", path, [c for c in dir(obj) if not c.startswith("_")])
        except Exception as e:  # noqa: BLE001
            P("==", path, "N/A", e)
    for path in ("objects.create", "objects.volumetric_regions.compute", "mesh.auto_mesh", "mesh.scoped_prisms.create",
                 "file.read_mesh", "file.write_mesh", "mesh.prism.controls.zone_specific_growth", "size_functions.create",
                 "scoped_sizing.create", "mesh.tet.controls", "mesh.poly.controls", "report.cell_quality_limits",
                 "mesh.check_mesh", "objects.merge", "mesh.prepare_for_solve"):
        try:
            P("DOC", path, ":", get(m.tui, path).__doc__)
        except Exception as e:  # noqa: BLE001
            P("DOC", path, "N/A", e)
    try:
        m.tui.file.read_mesh(D + r"\mesh\test_M2_surf.msh")
        P("read_mesh OK")
    except Exception:  # noqa: BLE001
        P("read_mesh fail", traceback.format_exc())
    # candidate object + auto-mesh sequence (first guess; errors are logged)
    seqs = [
        ("objects.create", ("fluid", "fluid", "3", "*", "()", "mesh")),
    ]
    for path, args in seqs:
        try:
            r = get(m.tui, path)(*args)
            P("CALL", path, args, "->", r)
        except Exception:  # noqa: BLE001
            P("CALL FAIL", path, args, traceback.format_exc()[-800:])
    try:
        P("objects list:", m.tui.objects.list())
    except Exception:  # noqa: BLE001
        pass
    m.exit()
except Exception:  # noqa: BLE001
    P("FAIL", traceback.format_exc())
out.close()
