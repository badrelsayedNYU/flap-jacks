r"""Review R6.2 (7 Dec 2026 review): read-only export of the Case 5 rotor planes for an azimuth-resolved BEM.
Reads the saved C5-a-hi and C5-b-hi case + data (no iterations) and exports, at cell centres on the yz-planes
x = 1.6 m and 2.1 m (1.5 m and 2.0 m from the straightener exit; case5_make_mesh.X_PLANES), the x/y/z velocity and k.
The existing C5_grid_*.csv maps are only 5 x 5 points over +-0.445 m, which does not cover the 0.63 m rotor radius.
Output: results\review\R6_rig\data\fluent\<run>_x<mm>.csv;  log: case5\logs\review_R6_export.log
Usage : .venv\Scripts\python.exe scripts\review_R6_case5_export.py
"""
import os
import time
import traceback

import ansys.fluent.core as pyfluent

ROOT = r"C:\FlapJacks_CFD"
RUNS = ("C5-a-hi", "C5-b-hi")
PLANES = (1.6, 2.1)
OUT = ROOT + r"\results\review\R6_rig\data\fluent"
LOG = ROOT + r"\case5\logs"
Q = ["x-velocity", "y-velocity", "z-velocity", "turb-kinetic-energy"]


def log(*a):
    s = time.strftime("%Y-%m-%d %H:%M:%S ") + " ".join(str(x) for x in a)
    print(s, flush=True); open(os.path.join(LOG, "review_R6_export.log"), "a", encoding="utf-8").write(s + "\n")


def main():
    os.makedirs(OUT, exist_ok=True)
    s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double", processor_count=4, ui_mode="no_gui", cwd=OUT)
    s.transcript.start(os.path.join(LOG, "review_R6_export_%s.trn" % time.strftime("%Y%m%d_%H%M%S")))
    try:
        for run in RUNS:
            cas = ROOT + r"\case5\runs\%s\%s.cas.h5" % (run, run)
            s.settings.file.read_case_data(file_name=cas)
            log("read", cas, "(no iterations run)")
            ps = s.settings.results.surfaces.plane_surface
            for x0 in PLANES:
                nm = "rv_x%04d" % round(x0 * 1000)
                if nm not in ps.get_object_names():
                    ps.create(name=nm)
                ps[nm].method.set_state("yz-plane"); ps[nm].x.set_state(x0)
                f = os.path.join(OUT, "%s_x%04d.csv" % (run, round(x0 * 1000)))
                s.settings.file.export.ascii(file_name=f, surface_name_list=[nm], delimiter="comma", quantities=Q,
                                             location="cell-center")
                log("exported", os.path.basename(f), Q)
    except Exception:  # noqa: BLE001
        log("FAILED\n" + traceback.format_exc())
    finally:
        s.exit()


if __name__ == "__main__":
    main()
