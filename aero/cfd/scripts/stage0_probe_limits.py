"""Stage 0: probe Ansys Student limits (cores, cells) with box meshes from stage0_make_box_msh.py.

Run: C:\\FlapJacks_CFD\\.venv\\Scripts\\python.exe C:\\FlapJacks_CFD\\scripts\\stage0_probe_limits.py NPROC
Transcripts go to C:\\FlapJacks_CFD\\scratch_stage0\\probe_<NPROC>p_*.trn
"""
import sys
import time
import ansys.fluent.core as pyfluent

D = r"C:\FlapJacks_CFD\scratch_stage0"
NPROC = int(sys.argv[1])
MESHES = sys.argv[2:] or ["tiny_a", "box_499k", "box_525k", "box_1000k", "box_1061k"]


def launch():
    return pyfluent.launch_fluent(mode="solver", dimension=3, precision="double",
                                  processor_count=NPROC, ui_mode="no_gui", cwd=D)


t0 = time.time()
try:
    s = launch()
except Exception as e:  # noqa: BLE001
    print(f"LAUNCH FAILED with {NPROC} processes: {e!r}")
    sys.exit(1)
print(f"Launched with {NPROC} processes in {time.time() - t0:.0f} s")

for m in MESHES:
    trn = rf"{D}\probe_{NPROC}p_{m}.trn"
    try:
        s.transcript.start(trn)
        s.tui.file.read_case(rf"{D}\{m}.msh")
        s.tui.mesh.check()
        s.transcript.stop()
        print(f"{m}: read + check returned (see {trn})")
    except Exception as e:  # noqa: BLE001
        print(f"{m}: EXCEPTION {e!r}")
        try:
            s.exit()
        except Exception:  # noqa: BLE001
            pass
        time.sleep(10)
        for attempt in range(3):
            try:
                s = launch()
                break
            except Exception as e2:  # noqa: BLE001
                print(f"relaunch attempt {attempt + 1} failed: {e2!r}")
                time.sleep(20)
        else:
            sys.exit(2)
try:
    s.exit()
except Exception:  # noqa: BLE001
    pass
print(f"Done in {time.time() - t0:.0f} s")
