r"""Case 2 exploration, part 2 (no solving): the dynamic_zones API and the profile reader.
Usage: python scripts\case2_explore2.py   (log: case2\logs\explore2.txt)
"""
import os
import time

import ansys.fluent.core as pyfluent

ROOT = r"C:\FlapJacks_CFD"
RUN = ROOT + r"\data\case1\runs\C1-1-M2\C1-1-M2"
LOG = ROOT + r"\case2\logs"
out = open(os.path.join(LOG, "explore2.txt"), "w")


def p(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n"); out.flush()


s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double", processor_count=4, ui_mode="no_gui",
                           cwd=ROOT + r"\data\case1")
s.transcript.start(os.path.join(LOG, "explore2_%s.trn" % time.strftime("%Y%m%d_%H%M%S")))
s.settings.file.read_case(file_name=RUN + ".cas.h5")
s.settings.setup.general.solver.time.set_state("transient")
dm = s.settings.setup.dynamic_mesh
dm.enabled.set_state(True)
dz = dm.dynamic_zones
p("dynamic_zones type", type(dz), "children", getattr(dz, "child_names", None), "commands", getattr(dz, "command_names", None))
for c in getattr(dz, "command_names", []):
    cmd = getattr(dz, c)
    p("command", c, "args", getattr(cmd, "argument_names", None))
    for a in getattr(cmd, "argument_names", []):
        try:
            arg = getattr(cmd, a)
            p("   ", a, "allowed", arg.allowed_values() if hasattr(arg, "allowed_values") else None)
        except Exception as e:  # noqa: BLE001
            p("   ", a, "<%s>" % str(e)[:80])
f = s.settings.file
p("file commands", [c for c in getattr(f, "command_names", []) if "profile" in c], [c for c in f.child_names if "profile" in c])
try:
    p("tui dynamic-mesh zones", s.tui.define.dynamic_mesh.zones.__dir__()[:40])
except Exception as e:  # noqa: BLE001
    p("tui err", e)
s.exit()
