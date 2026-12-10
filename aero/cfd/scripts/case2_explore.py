r"""Case 2 set-up exploration (no solving): read the C1-1-M2 case/data and print the dynamic-mesh settings tree,
so that case2_run.py can be written against the API of this Fluent version.
Usage: python scripts\case2_explore.py   (log: case2\logs\explore.txt)
"""
import os
import time

import ansys.fluent.core as pyfluent

ROOT = r"C:\FlapJacks_CFD"
RUN = ROOT + r"\data\case1\runs\C1-1-M2\C1-1-M2"
LOG = ROOT + r"\case2\logs"
os.makedirs(LOG, exist_ok=True)
out = open(os.path.join(LOG, "explore.txt"), "w")


def p(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n"); out.flush()


def tree(obj, depth=0, maxd=4):
    try:
        kids = obj.child_names
    except Exception:  # noqa: BLE001
        kids = []
    for k in kids:
        try:
            c = getattr(obj, k)
        except Exception as e:  # noqa: BLE001
            p("  " * depth + k, "<err %s>" % str(e)[:60]); continue
        extra = ""
        try:
            av = c.allowed_values()
            if av:
                extra = " allowed=%s" % av[:12]
        except Exception:  # noqa: BLE001
            pass
        try:
            st = c.get_state()
            if not isinstance(st, dict):
                extra += " state=%s" % str(st)[:80]
        except Exception:  # noqa: BLE001
            pass
        p("  " * depth + k + extra)
        if depth < maxd:
            tree(c, depth + 1, maxd)


s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double", processor_count=4, ui_mode="no_gui",
                           cwd=ROOT + r"\data\case1")
s.transcript.start(os.path.join(LOG, "explore_%s.trn" % time.strftime("%Y%m%d_%H%M%S")))
s.settings.file.read_case_data(file_name=RUN + ".cas.h5")
p("version", s.get_fluent_version())
s.settings.setup.general.solver.time.set_state("unsteady-2nd-order-bounded") if "unsteady-2nd-order-bounded" in \
    s.settings.setup.general.solver.time.allowed_values() else s.settings.setup.general.solver.time.set_state("unsteady-2nd-order")
p("time =", s.settings.setup.general.solver.time.get_state())
dm = s.settings.setup.dynamic_mesh
p("== dynamic_mesh"); tree(dm, 0, 3)
try:
    dm.enabled.set_state(True)
    p("enabled dynamic mesh")
except Exception as e:  # noqa: BLE001
    p("enable failed", e)
p("== dynamic_mesh after enable"); tree(dm, 0, 4)
p("== frame motion of the cell zone")
cz = s.settings.setup.cell_zone_conditions.fluid
for n in cz.get_object_names():
    p(n, str(cz[n].reference_frame.get_state())[:400] if hasattr(cz[n], "reference_frame") else str(cz[n].get_state())[:400])
s.exit()
