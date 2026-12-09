r"""Case 2 view data from Fluent (no solving): read the final case+data of the delivered C2-1 run (dynamic-mesh flap
at +10 deg, end of the run) from its run folder (so libudf loads) and export, at cell centres,
  - plane y = 0.516 m (mid-flap section): pressure, velocity magnitude, cell volume  -> C2-1_end_sec516.csv
into data\case2\views\. Drawn by scripts\case2_shots.py.
Usage: python scripts\case2_export_views.py --run C2-1-2o   (one Fluent session; ~3 min)
"""
import argparse
import os
import sys
import time
import traceback

import ansys.fluent.core as pyfluent

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from case1_fluent_export_views import exp  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
OUT = ROOT + r"\data\case2\views"
LOG = ROOT + r"\case2\logs"


def log(*a):
    s = time.strftime("%Y-%m-%d %H:%M:%S ") + " ".join(str(x) for x in a)
    print(s, flush=True); open(os.path.join(LOG, "export_views.log"), "a").write(s + "\n")


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--run", default="C2-1-2o"); ap.add_argument("--label", default="C2-1")
    a = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    d = os.path.join(ROOT, "data", "case2", "runs", a.run)
    os.environ.pop("NoDefaultCurrentDirectoryInExePath", None)
    s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double", processor_count=4, ui_mode="no_gui", cwd=d)
    s.transcript.start(os.path.join(LOG, "export_views_%s.trn" % time.strftime("%Y%m%d_%H%M%S")))
    try:
        cas = os.path.join(d, a.run + ".cas.h5")
        s.settings.file.read_case_data(file_name=cas); log("read", cas)
        ps = s.settings.results.surfaces.plane_surface
        if "sec516" not in ps.get_object_names():
            ps.create(name="sec516")
        ps["sec516"].method.set_state("zx-plane"); ps["sec516"].y.set_state(0.516)
        exp(s, os.path.join(OUT, "%s_end_sec516.csv" % a.label), ["sec516"], ["pressure", "velocity-magnitude", "cell-volume"])
    except Exception:  # noqa: BLE001
        log("FAILED\n" + traceback.format_exc())
    finally:
        s.exit()


if __name__ == "__main__":
    main()
