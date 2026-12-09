r"""Case 2 exploration, part 4 (no solving; zone types set): create the flap rigid-body zone from the profile and a deforming
cove zone, and print their settings trees.  Usage: python scripts\case2_explore4.py  (log: case2\logs\explore4.txt)
"""
import os
import time

import ansys.fluent.core as pyfluent

ROOT = r"C:\FlapJacks_CFD"
RUN = ROOT + r"\data\case1\runs\C1-1-M2\C1-1-M2"
LOG = ROOT + r"\case2\logs"
out = open(os.path.join(LOG, "explore4.txt"), "w")


def p(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n"); out.flush()


def tree(obj, depth=0, maxd=5):
    for k in getattr(obj, "child_names", []):
        try:
            c = getattr(obj, k)
        except Exception as e:  # noqa: BLE001
            p("  " * depth + k, "<err>"); continue
        extra = ""
        try:
            av = c.allowed_values()
            if av:
                extra = " allowed=%s" % av[:15]
        except Exception:  # noqa: BLE001
            pass
        try:
            st = c.get_state()
            if not isinstance(st, dict):
                extra += " state=%s" % str(st)[:100]
        except Exception:  # noqa: BLE001
            extra += " <inactive>"
        p("  " * depth + k + extra)
        if depth < maxd:
            tree(c, depth + 1, maxd)


s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double", processor_count=4, ui_mode="no_gui",
                           cwd=ROOT + r"\data\case1")
s.transcript.start(os.path.join(LOG, "explore4_%s.trn" % time.strftime("%Y%m%d_%H%M%S")))
s.settings.file.read_case(file_name=RUN + ".cas.h5")
s.settings.setup.general.solver.time.set_state("transient")
s.settings.file.read_profile(file_name=ROOT + r"\case2\profiles\flap_smoke.prof")
dm = s.settings.setup.dynamic_mesh
dm.enabled.set_state(True)
dz = dm.dynamic_zones
for z in ("flap", "cove"):
    try:
        dz.create(zone=z)
        p("created", z)
    except Exception as e:  # noqa: BLE001
        p("create", z, "failed", str(e)[:300])
dz["dynamic-zone-1"].type.set_state("rigid-body"); dz["dynamic-zone-2"].type.set_state("deforming")
p("names", dz.get_object_names() if hasattr(dz, "get_object_names") else "?")
for z in dz.get_object_names():
    p("== zone", z); tree(dz[z])
p("== full state"); p(str(dz.get_state())[:3000])
s.exit()

