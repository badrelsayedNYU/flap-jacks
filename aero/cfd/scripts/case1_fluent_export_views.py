r"""Case 1 view data from Fluent (no solving): for C1-1, C1-2, C1-3 read case+data and export, at cell centres,
  - plane y = 0.516 m (mid-flap section, normal to the blade's span direction to within the 2.5 deg precone):
    pressure, velocity magnitude (absolute), relative velocity magnitude, cell volume
  - plane x = 0 (meridional plane through the blade): cell volume (mesh overview)   [C1-1 only]
  - plane z = +0.15 m (downstream of the rotor plane): vorticity magnitude, axial velocity  [C1-1 only]
  - blade zones: y-plus
into data\case1\views\<run>_<name>.csv. Drawn by scripts\case1_shots_views.py.
Usage: python scripts\case1_fluent_export_views.py   (one Fluent session; ~5 min)
"""
import os
import time
import traceback

import ansys.fluent.core as pyfluent

ROOT = r"C:\FlapJacks_CFD"
RUNS = {"C1-1": ROOT + r"\data\case1\runs\C1-1-M2\C1-1-M2.cas.h5", "C1-2": ROOT + r"\data\case1\runs\C1-2\C1-2.cas.h5",
        "C1-3": ROOT + r"\data\case1\runs\C1-3\C1-3.cas.h5"}
OUT = ROOT + r"\data\case1\views"
LOG = ROOT + r"\case1\logs"
BLADE = ["blade_main", "blade_te", "cove", "flap", "flap_ends", "root", "tip"]


def log(*a):
    s = time.strftime("%Y-%m-%d %H:%M:%S ") + " ".join(str(x) for x in a)
    print(s, flush=True); open(os.path.join(LOG, "export_views.log"), "a").write(s + "\n")


def main():
    os.makedirs(OUT, exist_ok=True)
    s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double", processor_count=4, ui_mode="no_gui", cwd=OUT)
    s.transcript.start(os.path.join(LOG, "export_views_%s.trn" % time.strftime("%Y%m%d_%H%M%S")))
    try:
        for run, cas in RUNS.items():
            s.settings.file.read_case_data(file_name=cas)
            log("read", cas)
            ps = s.settings.results.surfaces.plane_surface
            planes = [("sec516", "zx-plane", "y", 0.516)]
            if run == "C1-1":
                planes += [("merid", "yz-plane", "x", 0.0), ("wake015", "xy-plane", "z", 0.15)]
            for nm, meth, ax, v in planes:
                if nm not in ps.get_object_names():
                    ps.create(name=nm)
                ps[nm].method.set_state(meth); getattr(ps[nm], ax).set_state(v)
            want = {"sec516": ["pressure", "velocity-magnitude", "relative-velocity-magnitude", "cell-volume"],
                    "merid": ["cell-volume"], "wake015": ["vorticity-mag", "z-velocity"]}
            for nm, _, _, _ in planes:
                exp(s, os.path.join(OUT, "%s_%s.csv" % (run, nm)), [nm], want[nm])
            exp(s, os.path.join(OUT, "%s_yplus.csv" % run), BLADE, ["y-plus", "pressure"])
        # probe (for Case 2): where the transient time-discretisation setting lives in 2026 R1
        try:
            s.settings.setup.general.solver.time.set_state("transient")
            me = s.settings.solution.methods
            log("methods children:", me.child_names)
            for k in me.child_names:
                if any(w in k for w in ("unsteady", "transient", "time")):
                    log("  %s: %s" % (k, str(getattr(me, k).get_state())[:400]))
                    try:
                        for kk in getattr(me, k).child_names:
                            o = getattr(getattr(me, k), kk)
                            log("    %s allowed=%s" % (kk, o.allowed_values() if hasattr(o, "allowed_values") else "?"))
                    except Exception:  # noqa: BLE001
                        pass
        except Exception:  # noqa: BLE001
            log("probe failed\n" + traceback.format_exc()[-500:])
    except Exception:  # noqa: BLE001
        log("FAILED\n" + traceback.format_exc())
    finally:
        s.exit()


def exp(s, f, surfs, qs):
    """export what works: drop quantities Fluent rejects one at a time"""
    qs = list(qs)
    while qs:
        try:
            s.settings.file.export.ascii(file_name=f, surface_name_list=surfs, delimiter="comma", quantities=qs, location="cell-center")
            log("exported", os.path.basename(f), qs); return
        except Exception as e:  # noqa: BLE001
            log("export %s with %s failed: %s" % (os.path.basename(f), qs, str(e)[:200]))
            bad = [x for x in qs if "(%s)" % x in str(e)]
            qs = [x for x in qs if x not in bad] if bad else qs[:-1]


if __name__ == "__main__":
    main()
