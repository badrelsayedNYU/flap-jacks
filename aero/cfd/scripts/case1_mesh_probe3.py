r"""Probe 3: verify object creation and find the volumetric-region / scoped-prism / auto-mesh arguments."""
import inspect
import traceback
import ansys.fluent.core as pyfluent

D = r"C:\FlapJacks_CFD\case1"
out = open(D + r"\logs\mesh_probe3.txt", "w")


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); out.write(s + "\n"); out.flush()


m = pyfluent.launch_fluent(mode="meshing", precision="double", processor_count=4, ui_mode="no_gui", cwd=D)
m.transcript.start(D + r"\logs\mesh_probe3.trn")
mu = m.meshing_utilities
try:
    for fn in ("get_objects", "get_all_objects", "get_regions", "get_cell_zone_count", "get_face_zones_of_object"):
        try:
            P("SIG", fn, inspect.signature(getattr(mu, fn)), (getattr(mu, fn).__doc__ or "")[:400].replace("\n", " "))
        except Exception as e:  # noqa: BLE001
            P("SIG", fn, "ERR", e)
    for cmd in ("/objects/create ?", "/objects/volumetric-regions/compute ?", "/mesh/scoped-prisms/create ?",
                "/mesh/auto-mesh ?", "/objects/volumetric-regions/scoped-prism ?"):
        try:
            P("EXEC", cmd, "->", m.execute_tui(cmd))
        except Exception as e:  # noqa: BLE001
            P("EXEC", cmd, "ERR", str(e)[:200])
    m.tui.file.read_mesh(D + r"\mesh\surf_M1_d0.msh")
    zl = "(periodic_a periodic_b hub_slip hub_wall outer inlet outlet blade_main flap_ends flap cove root tip)"
    for v in (("fluid", "fluid", "1", zl, "()", "mesh"),):
        try:
            P("create", v, "->", m.tui.objects.create(*v))
        except Exception as e:  # noqa: BLE001
            P("create ERR", str(e)[:300])
    for call in ("mu.get_all_objects()", "mu.get_objects(type_name='mesh')", "mu.get_objects(type_name='geom')",
                 "mu.get_regions(object_name='fluid')"):
        try:
            P(call, "->", eval(call))
        except Exception as e:  # noqa: BLE001
            P(call, "ERR", str(e)[:200])
    for path, args in (("objects.volumetric_regions.compute", ("fluid", "no")),
                       ("objects.volumetric_regions.compute", ("fluid",))):
        try:
            o = m.tui
            for p in path.split("."):
                o = getattr(o, p)
            P("CALL", path, args, "->", o(*args))
            break
        except Exception as e:  # noqa: BLE001
            P("CALL", path, args, "ERR", str(e)[:300])
    try:
        P("regions ->", mu.get_regions(object_name="fluid"))
    except Exception as e:  # noqa: BLE001
        P("regions ERR", str(e)[:200])
except Exception:  # noqa: BLE001
    P("FAIL", traceback.format_exc())
m.exit()
out.close()
