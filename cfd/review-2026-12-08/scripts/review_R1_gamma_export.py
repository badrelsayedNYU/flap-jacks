r"""Review R1.4 / R3.1 (7 Dec 2026 review): read-only Fluent export, NO iterations.
Reads C1-1 (= C1-1-M2, Transition SST) and C1-6 (k-omega SST) case + data and exports, at cell centres, on the
spanwise-cut planes y = 0.35, 0.516, 0.60 m (zx-planes; the blade lies along +Y with 2.5 deg precone, as in
case1_fluent_export_views.py):
  intermittency (Transition SST only), turbulence intensity, k, omega, viscosity ratio, wall distance,
  velocity magnitude (absolute) and relative velocity magnitude, pressure.
The planes run from the inlet to the outlet, so the same files give Tu upstream of the leading edge (R3.1).
Output: results\review\R1_bubble\data\fluent\<run>_y<mm>.csv, fields_<run>.txt (available scalar field names)
Log   : case1\logs\review_R1_export.log + Fluent transcript in the same folder.
Usage : .venv\Scripts\python.exe scripts\review_R1_gamma_export.py   (one Fluent session, ~5-10 min)
"""
import os
import re
import sys
import time
import traceback

import ansys.fluent.core as pyfluent

ROOT = r"C:\FlapJacks_CFD"
RUNS = {"C1-1": ROOT + r"\data\case1\runs\C1-1-M2\C1-1-M2.cas.h5", "C1-6": ROOT + r"\data\case1\runs\C1-6\C1-6.cas.h5",
        "C1-1-M1": ROOT + r"\data\case1\runs\C1-1-M1\C1-1-M1.cas.h5", "C1-1-M3": ROOT + r"\data\case1\runs\C1-1-M3\C1-1-M3.cas.h5"}
# python review_R1_gamma_export.py C1-1-M1 C1-1-M3   picks runs by name (default: C1-1 and C1-6)
RUNS = {k: v for k, v in RUNS.items() if k in (sys.argv[1:] or ["C1-1", "C1-6"])}
OUT = ROOT + r"\results\review\R1_bubble\data\fluent"
LOG = ROOT + r"\case1\logs"
RADII = (0.35, 0.516, 0.60)
WANT = ["intermit", "turb-intensity", "turb-kinetic-energy", "specific-diss-rate", "viscosity-ratio",
        "cell-wall-distance", "velocity-magnitude", "relative-velocity-magnitude", "pressure"]


def log(*a):
    s = time.strftime("%Y-%m-%d %H:%M:%S ") + " ".join(str(x) for x in a)
    print(s, flush=True); open(os.path.join(LOG, "review_R1_export.log"), "a", encoding="utf-8").write(s + "\n")


def main():
    os.makedirs(OUT, exist_ok=True)
    s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double", processor_count=4, ui_mode="no_gui", cwd=OUT)
    s.transcript.start(os.path.join(LOG, "review_R1_export_%s.trn" % time.strftime("%Y%m%d_%H%M%S")))
    try:
        for run, cas in RUNS.items():
            if not os.path.exists(cas):
                log("missing", cas); continue
            s.settings.file.read_case_data(file_name=cas)
            log("read", cas, "(no iterations run)")
            names = []
            try:
                names = sorted(s.settings.file.export.ascii.quantities.allowed_values())
            except Exception:  # noqa: BLE001
                log("field list failed: " + traceback.format_exc()[-300:])
            open(os.path.join(OUT, "fields_%s.txt" % run), "w").write("\n".join(names))
            extra = [n for n in names if any(w in n.lower() for w in ("intermit", "retheta", "re-theta", "transition"))]
            log(run, "transition-related names allowed for export:", extra)
            qs = [q for q in WANT if not names or q in names] + [n for n in extra if n not in WANT]
            log(run, "quantities", qs, "| not available:", [q for q in WANT if names and q not in names])
            ps = s.settings.results.surfaces.plane_surface
            for r0 in RADII:
                nm = "rv_y%03d" % round(r0 * 1000)
                if nm not in ps.get_object_names():
                    ps.create(name=nm)
                ps[nm].method.set_state("zx-plane"); ps[nm].y.set_state(r0)
                exp(s, os.path.join(OUT, "%s_y%03d.csv" % (run, round(r0 * 1000))), [nm], qs)
    except Exception:  # noqa: BLE001
        log("FAILED\n" + traceback.format_exc())
    finally:
        s.exit()


def exp(s, f, surfs, qs):
    """export what works: drop quantities Fluent rejects one at a time"""
    qs = list(qs)
    while qs:
        try:
            s.settings.file.export.ascii(file_name=f, surface_name_list=surfs, delimiter="comma", quantities=qs,
                                         location="cell-center")
            log("exported", os.path.basename(f), qs); return
        except Exception as e:  # noqa: BLE001
            log("export %s with %s failed: %s" % (os.path.basename(f), qs, str(e)[:200]))
            m = re.search(r"Error Object: \(([^)]*)\)", str(e))
            bad = [x for x in qs if m and x in m.group(1).split()]
            qs = [x for x in qs if x not in bad] if bad else qs[:-1]


if __name__ == "__main__":
    main()
