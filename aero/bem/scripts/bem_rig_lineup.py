r"""BEM at the exact CFD rig operating points (3.32 m/s at 352.3 rpm and 320 rpm), so the BEM line in the
rig-speed CFD table matches to the decimal. Same blade, polars and flap model as bem_steps_4to5.py (imported).
Ncrit 1 rig polars (the baseline) and the Ncrit 5 set (quiet inflow), flap 0 and +-10 deg on r 0.46-0.57 m.
Output: bem/results/bem_rig_lineup.csv
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
import bem_steps_4to5 as s45  # noqa: E402

V, R = 3.32, 0.63
rows = []
bl = s45.blade(0.130, 0.19)
for pname, files, suffix in (("Ncrit 1 rig set", s45.N1, "_n1"), ("Ncrit 5 set", s45.N5, "")):
    ps = s45.pset(files, *bl[:2], *bl[3:])
    for rpm in (352.3, 320.0):
        tsr = rpm * 2 * np.pi / 60 * R / V
        res = {}
        for d in (-10, 0, 10):
            fp = ps if d == 0 else s45.pset(s45.flapped_files(suffix, d), *bl[:2], *bl[3:])
            res[d] = s45.run(bl, ps, V, 0.0, (0.46, 0.57, fp), tsr)
        rows.append(dict(polars=pname, V=V, rpm=rpm, TSR=tsr, Cp=res[0]["Cp"], Ct=res[0]["Ct"], M0_Nm=res[0]["M_oop"],
                         gain_plus=(res[10]["M_oop"] - res[0]["M_oop"]) / 10, gain_minus=(res[0]["M_oop"] - res[-10]["M_oop"]) / 10,
                         gain_mean=(res[10]["M_oop"] - res[-10]["M_oop"]) / 20,
                         dP_plus10_pct=100 * (res[10]["P"] / res[0]["P"] - 1), dP_minus10_pct=100 * (res[-10]["P"] / res[0]["P"] - 1),
                         source="BEM"))
T = pd.DataFrame(rows)
T.to_csv(os.path.join(s45.RES, "bem_rig_lineup.csv"), index=False)
print(T.drop(columns="source").round(4).to_string())
