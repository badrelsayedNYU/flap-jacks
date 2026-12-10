"""Read a 2-D C-mesh in Fluent (2ddp) and run the mesh check: orientation and quality smoke test."""
import os
import sys

import ansys.fluent.core as pyfluent

mesh = sys.argv[1]
s = pyfluent.launch_fluent(mode="solver", dimension=2, precision="double", processor_count=4, ui_mode="no_gui",
                           cwd=r"C:\FlapJacks_CFD\cfd2d\runs")
trn = os.path.join(r"C:\FlapJacks_CFD\cfd2d\logs", "smoke_" + os.path.basename(mesh).split(".")[0] + ".trn")
s.transcript.start(trn)
try:
    s.tui.file.read_case(mesh)
    s.settings.mesh.check()
    s.settings.mesh.quality()
finally:
    s.exit()
