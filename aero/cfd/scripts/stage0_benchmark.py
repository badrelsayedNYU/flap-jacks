"""Stage 0: per-iteration wall time for a 1.0M-cell hex mesh, 4 cores, Student licence.

Settings mimic the Case 1 course setup: Transition SST, pressure-based coupled, double precision,
second order. Box with an initial 10 m/s field decaying against walls (exercises every equation).
Run: C:\\FlapJacks_CFD\\.venv\\Scripts\\python.exe C:\\FlapJacks_CFD\\scripts\\stage0_benchmark.py [model]
model: transition-sst (default) or k-omega
"""
import os
import sys
import time
import ansys.fluent.core as pyfluent

D = r"C:\FlapJacks_CFD\scratch_stage0"
model = sys.argv[1] if len(sys.argv) > 1 else "transition-sst"

s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double",
                           processor_count=4, ui_mode="no_gui", cwd=D)
s.transcript.start(rf"{D}\bench_{model}_{os.getpid()}.trn")
s.settings.file.read_case(file_name=rf"{D}\box_1000k.msh")
v = s.settings.setup.models.viscous
v.model = model
if model == "k-omega":
    v.k_omega_model = "sst"
print("viscous model:", v.model())
s.settings.solution.methods.p_v_coupling.flow_scheme = "Coupled"
print("scheme:", s.settings.solution.methods.p_v_coupling.flow_scheme())
s.settings.solution.initialization.defaults["x-velocity"] = 10.0
s.settings.solution.initialization.standard_initialize()

rc = s.settings.solution.run_calculation
rc.iterate(iter_count=5)  # warm-up
t0 = time.time()
rc.iterate(iter_count=30)
dt = time.time() - t0
print(f"RESULT model={model} cells=1000000 cores=4 sec_per_iter={dt / 30:.2f}")
s.transcript.stop()
s.exit()
