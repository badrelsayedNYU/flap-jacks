r"""Probe 2: find the working objects/create argument order and the meshing utilities in 2026 R1.
Writes case1\logs\mesh_probe2.txt"""
import traceback
import ansys.fluent.core as pyfluent

D = r"C:\FlapJacks_CFD\case1"
out = open(D + r"\logs\mesh_probe2.txt", "w")


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True); out.write(s + "\n"); out.flush()


m = pyfluent.launch_fluent(mode="meshing", precision="double", processor_count=4, ui_mode="no_gui", cwd=D)
m.transcript.start(D + r"\logs\mesh_probe2.trn")
try:
    P("session attrs:", [x for x in dir(m) if not x.startswith("_")])
    mu = getattr(m, "meshing_utilities", None)
    P("meshing_utilities:", [x for x in dir(mu) if not x.startswith("_")] if mu else None)
    for path in ("objects", "mesh", "report", "objects.volumetric_regions", "mesh.scoped_prisms"):
        o = m.tui
        try:
            for p in path.split("."):
                o = getattr(o, p)
            P("menu", path, "->", type(o).__name__, [x for x in o.__dict__.keys()][:5])
            try:
                P("  children:", o._get_children() if hasattr(o, "_get_children") else "n/a")
            except Exception as e:  # noqa: BLE001
                P("  children err", e)
        except Exception as e:  # noqa: BLE001
            P("menu", path, "ERR", e)
    m.tui.file.read_mesh(D + r"\mesh\surf_M1_d0.msh")

    def objs(tag):
        res = {}
        for ty in ("mesh", "geom"):
            try:
                res[ty] = mu.get_object_name_list_of_type(type_name=ty)
            except Exception as e:  # noqa: BLE001
                res[ty] = "ERR %s" % str(e)[:120]
        P("   objects after", tag, res)

    zl = "(periodic_a periodic_b hub_slip hub_wall outer inlet outlet blade_main flap_ends flap cove root tip)"
    variants = [
        ("o1", "1", "fluid", zl, "()", "mesh"),
        ("o2", "fluid", "1", zl, "()", "mesh"),
        ("o3", "1", "fluid", "(*)", "()", "mesh"),
        ("o4", "mesh", "fluid", "1", zl, "()"),
    ]
    for v in variants:
        try:
            r = m.tui.objects.create(*v)
            P("create", v[0], v[1:3], "->", r)
        except Exception as e:  # noqa: BLE001
            P("create", v[0], "ERR", str(e)[:200])
        objs(v[0])
    # convert any geom object to mesh as a fallback
    try:
        m.tui.objects.change_object_type("(o1 o2 o3 o4)", "mesh", "yes")
        P("change_object_type OK")
    except Exception as e:  # noqa: BLE001
        P("change_object_type ERR", str(e)[:200])
    objs("after change")
    # help strings via scheme if available
    for cmd in ('(ti-menu-load-string "/objects/create ?")',):
        try:
            P("scheme", m.scheme_eval.scheme_eval(cmd))
        except Exception as e:  # noqa: BLE001
            P("scheme ERR", str(e)[:200])
except Exception:  # noqa: BLE001
    P("FAIL", traceback.format_exc())
m.exit()
out.close()
