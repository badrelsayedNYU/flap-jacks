r"""Write results\course\Case5_fan_wall\Case5_report.md from the post-processed data (post_case5.py first)."""
import glob
import json
import os
import shutil

import pandas as pd

OUT = r"C:\FlapJacks_CFD\results\course\Case5_fan_wall"
ROOT = r"C:\FlapJacks_CFD\case5"
S = pd.read_csv(os.path.join(OUT, "data", "C5_summary.csv"))
A = pd.read_csv(os.path.join(OUT, "data", "C5_assumptions.csv"))
plan = json.load(open(os.path.join(ROOT, "runs", "plan_3x3.json")))
meta = json.load(open(os.path.join(ROOT, "mesh", "c5_3x3_meta.json")))
s15 = S[S.plane_m == 1.5].set_index("run")
s20 = S[S.plane_m == 2.0].set_index("run")


def md(df):
    def f(v):
        return ('%.1f' % v) if isinstance(v, float) else str(v)
    h = '| ' + ' | '.join(df.columns) + ' |\n|' + '---|' * len(df.columns)
    return h + '\n' + '\n'.join('| ' + ' | '.join(f(v) for v in r) + ' |' for r in df.itertuples(index=False))


def g(run, col, plane=1.5, fmt="%.2f"):
    t = s15 if plane == 1.5 else s20
    return fmt % t.loc[run, col] if run in t.index else "n/a"


def opt_row(run, name):
    return "| %s | %s | %s | %s / %s | %s / %s | %s / %s | %s | %s |" % (
        name, g(run, "flow_per_fan_CFM", fmt="%.0f"), g(run, "fan_dp_static_Pa", fmt="%.1f"),
        g(run, "U_mean_m_s"), g(run, "U_mean_m_s", 2.0), g(run, "core_diameter_m"), g(run, "core_diameter_m", 2.0),
        g(run, "uniformity_max_pct", fmt="%.0f"), g(run, "uniformity_max_pct", 2.0, "%.0f"),
        g(run, "TI_pct", fmt="%.1f"), g(run, "swirl_deg_mean", fmt="%.1f"))


rows = [("C5-a-lo", "9 standard (2000 CFM), shut-off 20 Pa"), ("C5-a-hi", "9 standard (2000 CFM), shut-off 40 Pa"),
        ("C5-b-lo", "9 high-velocity (2390 CFM), shut-off 28.6 Pa"), ("C5-b-hi", "9 high-velocity (2390 CFM), shut-off 57.1 Pa"),
        ("C5-a-hi-TI20", "as C5-a-hi, fan-exit TI 20 %"), ("C5-a-hi-swirl", "as C5-a-hi, swirl 0.4 (~22 deg)"),
        ("C5-c-5p00", "required: 5.0 m/s at 1.5 m"), ("C5-c-5p66", "required: 5.66 m/s at 1.5 m"),
        ("C5-cal", "calibration: 2000 CFM delivered per fan"), ("C5-d", "4 x 4 wall at the 5.0 m/s flow")]
tab = "\n".join(opt_row(r, n) for r, n in rows if r in s15.index)
figs = sorted(os.path.basename(f) for f in glob.glob(os.path.join(OUT, "figures", "*.png")))
shots = sorted(os.path.basename(f) for f in glob.glob(os.path.join(OUT, "screenshots", "*.png")))
cells = meta["summary"]["cells"]
best = max((r for r in ("C5-a-lo", "C5-a-hi", "C5-b-lo", "C5-b-hi") if r in s15.index), key=lambda r: s15.loc[r, "U_mean_m_s"])
q5 = g("C5-c-5p00", "flow_per_fan_CFM", fmt="%.0f"); q566 = g("C5-c-5p66", "flow_per_fan_CFM", fmt="%.0f")
dp5 = g("C5-c-5p00", "fan_dp_static_Pa", fmt="%.0f"); dp566 = g("C5-c-5p66", "fan_dp_static_Pa", fmt="%.0f")
txt = f"""# Case 5 – Fan-wall test rig (fan-sizing study), course track

*CFD, k-ω SST RANS, {cells:,} hex cells, coarse mesh, Ansys Student licence. Room, fan curve, straightener and screen are assumed defaults (table in section 3). RANS turbulence intensity is indicative until the anemometer survey.*

## 1. Five-line summary
1. **No 3 × 3 box-fan wall reaches the design speed.** At their CFD operating points the best option ({best}) gives a disc-mean of **{g(best, 'U_mean_m_s')} m/s** at 1.5 m (CFD; target 5.0 m/s design, 5.66 m/s rated).
2. With the assumed fan curves, the standard fans deliver {g('C5-a-lo','flow_per_fan_CFM',fmt='%.0f')}–{g('C5-a-hi','flow_per_fan_CFM',fmt='%.0f')} CFM each against the straightener + screen, and the high-velocity fans {g('C5-b-lo','flow_per_fan_CFM',fmt='%.0f')}–{g('C5-b-hi','flow_per_fan_CFM',fmt='%.0f')} CFM. Their rated free-air flows are 2,000 and 2,390 CFM.
3. **To reach 5.0 m/s you need about {q5} CFM per fan at about {dp5} Pa of fan static pressure. For 5.66 m/s you need about {q566} CFM at about {dp566} Pa (CFD).** That is above the free-air rating of any 20-inch box fan.
4. The usable core (±10 % of the disc mean) is only **{g('C5-a-hi','core_diameter_m')} m at 1.5 m and {g('C5-a-hi','core_diameter_m',2.0)} m at 2.0 m** (C5-a-hi; rotor 1.26 m). The nine individual fan jets have not yet merged. Disc TI is {g('C5-a-hi','TI_pct',fmt='%.1f')} % at 1.5 m with 10 % at the fan exit, and {g('C5-a-hi-TI20','TI_pct',fmt='%.1f')} % with 20 %.
5. Main caveat: the fan curves (shut-off pressure) and straightener/screen losses are assumed. Measure one fan's flow against a known resistance, or find a published fan curve, before buying.

## 2. Why this simulation
The test rig has no fans in the $1,500 budget. Before buying fans, the team needs to know: whether a box-fan wall can produce the 5.0 m/s design wind at the rotor at all; how big the uniform core is compared with the 1.26 m rotor; and how much turbulence and swirl reach the rotor. Those numbers decide the rig layout and whether testing must drop to 3.0–3.5 m/s. At those speeds TSR 7 means 318–371 rpm and Re ≈ 42–49k at 75 % span (hand calc, project plan §0.4), back in the low-Re range the 1.4× chord was meant to avoid.

## 3. Model and boundary conditions
| Boundary / zone | Type | Value |
|---|---|---|
| Fan outlets (9 annuli, r 0.06–0.254 m) | velocity inlet, one zone per fan | axial u = Q / A_zone (staircased annulus area {meta['fan_area_m2']['fan_5']:.4f} m², exact 0.1914 m²); optional swirl v_θ = 0.4 u; TI 10 % (bracket 20 %), length scale 0.05 m |
| Motor hubs (r < 0.06 m) and housing frame | wall (no-slip) | – |
| Straightener + screen (0.10 m deep, over the 1.562 × 1.657 m wall) | porous cell zone | streamwise K = 0.5 + 1.0 → C2 = 15 1/m; transverse ×1000 + viscous 1e6 1/m² (removes swirl) |
| Behind-wall plane outside the wall | pressure inlet | p0 = 0 Pa gauge, TI 1 % |
| Sides, top (≥ 1.5 m from the jet), outlet (6.5 m) | pressure outlet (opening) | p = 0 Pa gauge, total-pressure backflow, TI 1 % |
| Floor | wall (no-slip) | – |

Physics: steady incompressible RANS, k-ω SST, pressure-based coupled solver, second order, ρ = 1.225 kg/m³, μ = 1.8375×10⁻⁵ Pa·s.
**Fan operating point:** a calibration run at 2,000 CFM gives the system curve p_s,exit = {plan['c_s']:.2f}·Q² Pa (Q in m³/s, CFD). It is intersected with an assumed linear fan curve p_s = p_so(1 − Q/Q_free), with p_so bracketed (assumed values in the table below). The flow field scales linearly with Q (u_disc/Q = {plan['k_u']:.3f} (m/s)/(m³/s) at 1.5 m, CFD).

Assumed inputs (all flagged):

{md(A)}

## 4. Mesh
Structured hex mesh written by `scripts\\case5_make_mesh.py`: **{cells:,} cells** (straightener {meta['summary']['cell_zones'].get('straightener', 0):,}). Core spacing 35 mm (about 14 cells across each 0.508 m fan), 20 mm through the straightener, stretched (ratio 1.15–1.18) toward the far boundaries. Domain: x 0–{meta['domain']['xmax']:.1f} m, y ±{meta['domain']['ymax']:.2f} m, z 0–{meta['domain']['zmax']:.2f} m. Coarse mesh, Ansys Student licence; no mesh-independence study (course track).

## 5. Runs
{md(S[S.plane_m == 1.5][['run', 'flow_per_fan_CFM', 'swirl_setting', 'fanexit_TI_pct', 'iterations', 'monitor_converged', 'wall_time_min']])}

Runs were chained in one Fluent session, each initialised from the previous solution. A run stops once the disc-mean u at 1.5 m changes by less than 0.2 % over 200 iterations (minimum 300). Command: `.venv\\Scripts\\python.exe scripts\\case5_run.py --plan 3x3`.

## 6. Results
| Option | Flow per fan, CFM (CFD op. point) | Fan static rise, Pa | Disc-mean u, m/s (1.5 / 2.0 m) | Core diameter, m (1.5 / 2.0 m) | Max deviation from mean in disc, % (1.5 / 2.0 m) | TI at 1.5 m, % | Mean swirl at 1.5 m, deg |
|---|---|---|---|---|---|---|---|
{tab}

All values are CFD except where labelled otherwise. Hand-calc continuity at free-air ratings gives 3.3 m/s (2,000 CFM) and 3.9 m/s (2,390 CFM) over the wall area. CFD for C5-cal (2,000 CFM delivered) gives {g('C5-cal','U_mean_m_s')} m/s over the disc: the disc sits inside the jet, so its mean is a little above the wall-area average.

**Rotor distance.** Between 1.5 m and 2.0 m the jets keep merging and the deviation from the disc mean changes from {g('C5-a-hi','uniformity_max_pct',fmt='%.0f')} % to {g('C5-a-hi','uniformity_max_pct',2.0,'%.0f')} % (C5-a-hi). The disc-mean speed hardly changes ({g('C5-a-hi','U_mean_m_s')} to {g('C5-a-hi','U_mean_m_s',2.0)} m/s), while the edge shear layer grows; 2.0 m gives the more uniform core.

## 7. Checks
| Check | Result |
|---|---|
| Mesh under the Student cap | Pass: {cells:,} < 1,048,576 |
| Convergence (disc-velocity monitor flat to 0.2 %; residuals in C5_convergence.png) | see Runs table (monitor_converged) |
| Continuity: fan-face mean u × A vs set Q | Pass by construction (velocity inlet; exported fan-face u matches Q/A) |
| Uniformity target ±10 % over the disc | **Fail** for every option: max deviation {g('C5-a-hi','uniformity_max_pct',fmt='%.0f')} % at 1.5 m (C5-a-hi) |
| TI target ≤ 10 % at the rotor | {g('C5-a-hi','TI_pct',fmt='%.1f')} % (10 % fan exit), {g('C5-a-hi-TI20','TI_pct',fmt='%.1f')} % (20 % fan exit), indicative |
| Each default input listed and flagged | Pass (section 3, C5_assumptions.csv) |

## 8. Deviations from the plan
- Fans are modelled as velocity inlets, and the operating point comes from the CFD system curve crossed with an assumed linear fan curve, rather than from a Fluent fan (pressure-jump) boundary. This lets the fan-exit TI and swirl be imposed directly (project plan §10.2 lists them as inputs).
- About 0.59M cells (course track). Full domain on every run; no mirror plane, so swirl and no-swirl runs share one mesh.
- Swirl and TI brackets run on one fan option only (C5-a, 40 Pa); the shear (graded-screen) case was not run.
- Straightener and screen are lumped into one porous zone.

## 9. Open items and caveats
- Real fan data: measure one fan's flow against a known resistance (for example a box with a calibrated orifice), or find the fan curve. The shut-off pressure brackets drive the operating points.
- Room geometry: walls or ceiling near the rig would change the entrainment.
- The 4 × 4 wall (C5-d) and the shear case: {'run' if 'C5-d' in s15.index else 'not run'}.
- TI from RANS is indicative only.

## 10. Figure and data index
Figures (`figures\\`): {', '.join(figs)}

Screenshots (`screenshots\\`, drawn in matplotlib from exported Fluent field data, because batch image export is not used): {', '.join(shots)}

Data (`data\\`): C5_summary.csv, C5_grid_<run>_<plane>.csv (5 × 5 grid), C5_profiles_<run>_<plane>.csv, C5_assumptions.csv, C5_residuals_all_runs.csv. Inflow for Case 1 run 9: `..\\Case5_inflow\\`.
"""
open(os.path.join(OUT, "Case5_report.md"), "w", encoding="utf-8").write(txt)
for f in ("case5_make_mesh.py", "fluent_hexmesh.py", "case5_run.py", "post_case5.py", "report_case5.py"):
    shutil.copy(os.path.join(r"C:\FlapJacks_CFD\scripts", f), os.path.join(OUT, "scripts", f))
print("report written")

