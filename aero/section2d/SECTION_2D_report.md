# 2-D section CFD at r 0.516 m: how much of the 3-D CFD's section drag, flap gain and hinge moment is the airfoil?

**What was run (9–10 Dec 2026):**
- SD7062 section at r 0.516 m: chord 36.2 mm, α 4.09°. That is the D7 section angle with BEM inflow, the same point as the 8 Dec review (R2).
- Flap at 0, +10 and −10° (hinge x/c 0.794 at mid-thickness, + = trailing edge down). The shapes come from XFOIL `GDES FLAP`, the same definition as the XFOIL and BEM work.
- Two Reynolds numbers:
  - D7: Re 69,903, quiet inflow (Tu 0.5 %, viscosity ratio 5);
  - rig: Re 46,600, Tu 2.7 % at the inlet (viscosity ratio 100).
- Ansys Fluent 2026 R1 (Student), 2-D double precision, Transition SST, pressure-based coupled. Air ρ 1.225 kg/m³, μ 1.8375e-5 Pa·s, as in the 3-D CFD.
- Structured C-grid built in-house (`scripts\sec2d_mesh.py`):
  - first cell 1e-4 c, growth 1.08, outer boundary 25 c;
  - minimum orthogonal quality 0.405, no negative cells.
- Three meshes at flap 0°, D7:

  | Mesh | Cells per surface side | Cells | Note |
  |---|---|---|---|
  | coarse | 45 | 34,830 | about the 3-D mesh M2 on the suction side (43–45 cells) |
  | fine | 260 | 97,782 | |
  | extra fine | 400 | 135,708 | |

  The flapped and rig cases use the fine mesh.

**Why URANS and not steady:**
- The steady solve never settled: Cl swung between 0.2 and 0.8 from one block of iterations to the next.
- So every run is time-accurate:
  - 300 first-order steady iterations to start;
  - then second-order URANS at Δt = c/W/50, for 16 convective times, with 10 inner iterations per step.
- Forces are averaged over the last 4 c/W. Wall data come from the snapshots in that window.
- On the fine and extra-fine meshes the flow turns out steady: Cl rms ≤ 0.005. On the coarse mesh it sheds: Cl rms 0.078 at Strouhal ≈ 1.5 on chord.

XFOIL 6.99 was run on the same 320-point shapes at the same α and Re, at Ncrit 9 (quiet) and 1.2 (rig turbulence) (`scripts\sec2d_xfoil.py`). The hinge moment is integrated the same way for both codes: pressure (and, for CFD, shear) on the flap surface aft of the hinge, about the hinge point. On XFOIL's own Cp that integral reproduces XFOIL's Cl and Cm to 4 digits. On the CFD wall data it reproduces Fluent's force reports to within 0.05 % (steady runs).

Every number below is labelled CFD 2-D, CFD 3-D, XFOIL or UIUC (wind tunnel).

## 1. Results

**Flap 0°, D7 (Re 70k), mesh study:**

| | Cl | Cd | Cd pressure / friction | Cm c/4 | Ch hinge | Separation → reattachment, x/c |
|---|---|---|---|---|---|---|
| CFD 2-D, 45 per side | 0.770 | 0.0350 | 0.024 / 0.008 | −0.071 | −0.0028 | sheds (bubble not steady) |
| CFD 2-D, 260 per side | 0.728 | 0.0342 | 0.026 / 0.008 | −0.076 | −0.0027 | 0.29 → 0.73 |
| CFD 2-D, 400 per side | **0.758** | **0.0313** | 0.023 / 0.008 | −0.076 | −0.0028 | 0.28 → 0.71 |
| XFOIL Ncrit 9 | 0.838 | 0.0287 | 0.019 / 0.009 | −0.079 | −0.0022 | transition 0.57 |
| XFOIL Ncrit 1.2 | 0.798 | 0.0212 | 0.009 / 0.012 | −0.064 | −0.0021 | transition 0.34 |
| CFD 3-D section (C1-1, backed out) | 0.888 | 0.063 | | | | 0.375 → 0.716 |
| UIUC tunnel, Re 60k, 3.9° | 0.528 | 0.058 | | | | |

- Cl on the 260-cell mesh was still rising (+0.009 between the two halves of the averaging window). The 400-cell run had settled (−0.001), so read the 400-cell row as the converged value.
- **Mesh effect on the 2-D section:** from 45 to 400 cells per side, Cd changes by 0.004 (12 %), Cl by 0.01–0.04, and the hinge moment not at all.

**Flapped, fine mesh:**

| | δ | CFD 2-D Cl | XFOIL Ncrit 9 Cl | XFOIL Ncrit 1.2 Cl | CFD 2-D Ch | XFOIL Ch (N9 / N1.2) |
|---|---|---|---|---|---|---|
| D7, Re 70k | +10° | 1.131 | 1.317 | 1.163 | −0.0073 | −0.0060 / −0.0056 |
| | 0° | 0.728 | 0.838 | 0.798 | −0.0027 | −0.0022 / −0.0021 |
| | −10° | 0.467 | 0.530 | 0.368 | +0.0001 | −0.0004 / +0.0016 |
| | **ΔCl/δ, per deg** | **0.0332** | 0.0393 | 0.0398 | | |
| Rig, Re 46.6k | +10° | 1.095 | 0.900 | 1.089 | −0.0074 | −0.0062 / −0.0057 |
| | 0° | 0.742 | 0.547 | 0.752 | −0.0027 | −0.0023 / −0.0019 |
| | −10° | 0.439 | 0.427 | 0.409 | +0.0007 | −0.0011 / +0.0010 |
| | **ΔCl/δ, per deg** | **0.0328** | 0.0237 | 0.0340 | | |

Ch is the hinge-moment coefficient M_h/(q c²), nose-up positive, on the full chord.

Drag with the flap (CFD 2-D, fine): D7 0.039 / 0.031 at +10 / −10°; rig 0.042 / 0.029.

Data: `results\data\sec2d_summary.csv`, `xfoil_points.csv`, `sec2d_cp_<run>.csv`, `sec2d_cf_<run>.csv`. Figures: `results\figures\sec2d_cp.png` (2-D CFD, XFOIL and 3-D CFD Cp at each flap angle), `sec2d_mesh_study.png`, `sec2d_cf.png`, `sec2d_history.png`, `mesh_*.png`.

## 2. What it says about the three 3-D CFD gaps

The 3-D CFD (Case 1, coarse mesh) gave a section drag 2.2× XFOIL's, a flap gain 1.7× the BEM's (1.9× with both moments about r = 0.060 m; on-flap section response 1.6×), and a hinge moment 2.6–2.7× the XFOIL hand calc. The open question was how much of each is the mesh.

| Gap | 3-D CFD vs XFOIL/BEM | 2-D CFD vs XFOIL | 2-D mesh effect (45 → 400 per side) |
|---|---|---|---|
| Section drag | 2.2× | **1.1×** (converged), 1.2× (45 per side) | −12 % |
| Flap gain (on-flap section response) | 1.6–1.7× | **0.84×** (Ncrit 9), 0.83× (Ncrit 1.2) | not run flapped on the coarse mesh |
| Hinge moment | 2.6–2.7× | **1.2–1.3×** | none (−0.0028 on both) |

- **None of the three gaps is in the section aerodynamics, and the chordwise resolution doesn't create them.** With the same 45 cells per side as the 3-D suction side, the 2-D section gives Cd 0.035, not 0.063, and the same hinge moment as the fine meshes.
- **The 2-D CFD has a weaker flap than XFOIL, not a stronger one.** It has 0.85× XFOIL's ΔCl/δ, because Transition SST puts a longer bubble (separation 0.28–0.33, reattachment 0.62–0.83) in front of the hinge.
- **The 3-D CFD's Cp at r 0.516 m carries much more load over the aft 40 % than either 2-D code** (`sec2d_cp.png`). With the flap at +10° the 3-D suction side is still at Cp ≈ −0.5 just aft of the hinge, where the 2-D CFD and XFOIL are at about −0.3. That extra aft load is what raises the 3-D flap gain and hinge moment.
- **So the remaining gaps are 3-D.** Candidates:
  - flow around the flap ends: the CFD flap spans only 0.11 m, and its sealed edges spill load;
  - the 120° sector and rotation (rotational augmentation of the separated aft flow);
  - the 3-D mesh in directions a 2-D section can't test: spanwise spacing at the flap ends, and prism layers with y+ up to 40;
  - for drag only, how the section Cd was backed out of the 3-D loads. That back-out divides the tangential load by the inflow angle from BEM, and a 1° error in φ moves Cd by about 0.015 at this Cl.
- Separating these needs a finer 3-D mesh, which the Student licence's 1M-cell limit rules out.

**For the rig (Re 46.6k, Tu 2.7 % at the inlet):** the 2-D CFD lands on XFOIL Ncrit 1.2 (Cl 0.74 against 0.75, flap gain 0.97×), not on quiet-flow Ncrit 9 or UIUC 60k (whose low-lift state it does not reproduce). That supports using the Ncrit 1 rig polars in the BEM. The upstream turbulence probe export failed in every run, so the turbulence intensity actually reaching the airfoil after decay over the 25 c domain is not known. Treat "matches Ncrit 1.2" as indicative.

## 3. Checks

| Check | Result |
|---|---|
| Meshes: negative cells, orthogonal quality (Fluent) | 0; min 0.405 |
| Wall integral vs Fluent force reports | Within 0.05 % (steady runs); coarse run 3.6 % (6 snapshots of a shedding flow) |
| Hinge integral on XFOIL Cp vs XFOIL Cl, Cm | Matches to 4 digits |
| Time convergence (Cl drift over the last 4 c/W) | ≤ 0.003 except fine flap 0° (0.009) and coarse (0.010, shedding) |
| Mesh convergence (Cd, 260 → 400 per side) | −8 % |
| XFOIL shapes = CFD shapes | Same 320-point files |

## 4. Limitations
- 2-D: no rotation, no flap ends, no spanwise flow.
- Transition SST at Re 47–70k is itself uncertain: it gives a longer bubble and 10 % less lift than XFOIL. Neither has been checked against a measured flapped SD7062.
- The flap has no hinge gap (as in the 3-D CFD and XFOIL).
- The turbulence reaching the airfoil in the rig runs is unknown (probe failed).
- Steady inflow; the time-accurate runs only resolve the section's own unsteadiness.

Scripts (in order): `scripts\sec2d_geometry.py`, `sec2d_mesh.py`, `sec2d_smoke.py`, `sec2d_run.py`, `sec2d_xfoil.py`, `sec2d_post.py`. Log: `logs\sec2d_run.log`.
