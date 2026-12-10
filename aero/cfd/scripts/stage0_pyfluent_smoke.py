"""Stage 0: launch Fluent (no GUI) via PyFluent, report versions, close.

Run: C:\\FlapJacks_CFD\\.venv\\Scripts\\python.exe C:\\FlapJacks_CFD\\scripts\\stage0_pyfluent_smoke.py
"""
import time
import ansys.fluent.core as pyfluent

t0 = time.time()
print("PyFluent", pyfluent.__version__)
solver = pyfluent.launch_fluent(
    mode="solver",
    dimension=3,
    precision="double",
    processor_count=2,
    ui_mode="no_gui",
    cwd=r"C:\FlapJacks_CFD\scripts",
)
print("Fluent version:", solver.get_fluent_version())
print("Launch time [s]: %.1f" % (time.time() - t0))
solver.exit()
print("Closed OK, total [s]: %.1f" % (time.time() - t0))
