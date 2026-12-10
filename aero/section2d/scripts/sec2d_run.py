r"""2-D section study, step 3: Fluent URANS runs on the SD7062 section (r = 0.516 m, chord 36.2 mm).

Transition SST, pressure-based coupled, double precision. 300 steady first-order iterations, then second-order URANS
(dt = c/W/50, 16 convective times, 10 inner iterations); forces averaged over the last 8 c/W, wall data saved as
10 snapshots (airfoil_NN.csv) over the same window. The steady solve does not settle at these Re. Air rho 1.225, mu 1.8375e-5 (same as the 3-D CFD; mu/rho = 1.5e-5, so Re = W c / 1.5e-5).
Free stream +x (the mesh is rotated by alpha). Forces per metre of span; coefficients use chord x 1 m.

Usage: python sec2d_run.py RUN [RUN ...]    (runs defined in RUNS below; one Fluent session per run, in order)
Outputs: cfd2d\runs\<RUN>\ run.json (history, settings), airfoil.csv (wall face data), probe.csv (Tu upstream),
         <RUN>.cas.h5 / .dat.h5
Converged when Cl and Cd each stay within 0.2 % over the last 400 iterations (after at least 1000).
"""
import json
import os
import sys
import time
import traceback

import numpy as np
import ansys.fluent.core as pyfluent

ROOT = r"C:\FlapJacks_CFD\cfd2d"
RHO, MU, CHORD = 1.225, 1.8375e-5, 0.0362
NU = MU / RHO
W70 = 69903 * NU / CHORD   # D7 section Re (3-D CFD C1-1 back-out at r 0.516 m)
W47 = 46600 * NU / CHORD   # rig section Re (3.32 m/s, 352 rpm)

# quiet = the 3-D CFD inlet (Tu 0.5 %, viscosity ratio 5; decays to ~0.1 % at the blade)
# rig   = inlet Tu 2.7 %, viscosity ratio 100, so that ~2 % reaches the section (decay hand calc; probe checks it)
RUNS = {
    "R70_f00_fine":   dict(mesh="s2d_f00_fine",   W=W70, tu=0.005, tvr=5.0),
    "R70_fp10_fine":  dict(mesh="s2d_fp10_fine",  W=W70, tu=0.005, tvr=5.0),
    "R70_fm10_fine":  dict(mesh="s2d_fm10_fine",  W=W70, tu=0.005, tvr=5.0),
    "R70_f00_coarse": dict(mesh="s2d_f00_coarse", W=W70, tu=0.005, tvr=5.0),
    "R70_f00_xfine":  dict(mesh="s2d_f00_xfine",  W=W70, tu=0.005, tvr=5.0),
    "R47_f00_fine":   dict(mesh="s2d_f00_fine",   W=W47, tu=0.027, tvr=100.0),
    "R47_fp10_fine":  dict(mesh="s2d_fp10_fine",  W=W47, tu=0.027, tvr=100.0),
    "R47_fm10_fine":  dict(mesh="s2d_fm10_fine",  W=W47, tu=0.027, tvr=100.0),
}
LOGF = os.path.join(ROOT, "logs", "sec2d_run.log")


def log(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(LOGF, "a") as f:
        f.write(line + "\n")


def sv(obj, v):
    obj.set_state(v)


def set_list(obj, vals):
    try:
        obj.set_state([float(v) for v in vals])
    except Exception:  # noqa: BLE001
        obj.set_state([{"option": "value", "value": float(v)} for v in vals])


STEPS_PER_CONV, INNER, N_CONV, N_AVG0, N_SNAP = 50, 10, 16, 8, 10


def run(name, cfg, first_order=300):
    d = os.path.join(ROOT, "runs", name)
    os.makedirs(d, exist_ok=True)
    mesh = os.path.join(ROOT, "mesh", cfg["mesh"] + ".msh")
    for attempt in range(4):  # the previous session can still hold the port or licence for a while
        try:
            s = pyfluent.launch_fluent(mode="solver", dimension=2, precision="double", processor_count=4,
                                       ui_mode="no_gui", cwd=d)
            break
        except Exception:  # noqa: BLE001
            log("%s launch attempt %d failed, retrying in 60 s" % (name, attempt + 1))
            time.sleep(60)
    else:
        raise RuntimeError("Fluent did not start")
    trn = os.path.join(d, name + ".trn")
    s.transcript.start(trn)
    hist, status, t0 = [], "started", time.time()
    W = cfg["W"]
    q = 0.5 * RHO * W ** 2 * CHORD
    try:
        s.tui.file.read_case(mesh)
        s.settings.mesh.check()
        v = s.settings.setup.models.viscous
        try:
            sv(v.model, "transition-sst")
        except Exception:  # noqa: BLE001
            sv(v.model, "k-omega"); sv(v.k_omega_model, "sst")
            for tm in ("gamma-re-theta", "transition-sst"):
                try:
                    sv(v.transition_model, tm); break
                except Exception:  # noqa: BLE001
                    continue
        log("%s viscous: %s" % (name, str(v.get_state())[:200]))
        air = s.settings.setup.materials.fluid["air"]
        sv(air.density.value, RHO); sv(air.viscosity.value, MU)
        bc = s.settings.setup.boundary_conditions
        vi = bc.velocity_inlet["inlet"]
        sv(vi.momentum.velocity_specification_method, "Components")
        set_list(vi.momentum.velocity_components, [W, 0.0])
        ts = vi.turbulence.turbulence_specification
        allowed = list(ts.allowed_values())
        sv(ts, [a for a in allowed if "Viscosity Ratio" in a][0])
        sv(vi.turbulence.turbulent_intensity, cfg["tu"])
        sv(vi.turbulence.turbulent_viscosity_ratio, cfg["tvr"])
        po = bc.pressure_outlet["outlet"]
        sv(po.momentum.gauge_pressure.value, 0.0)
        try:
            sv(po.turbulence.backflow_turbulent_intensity, cfg["tu"])
            sv(po.turbulence.backflow_turbulent_viscosity_ratio, cfg["tvr"])
        except Exception:  # noqa: BLE001
            log("%s outlet backflow turbulence left at defaults" % name)
        meth = s.settings.solution.methods
        sv(meth.p_v_coupling.flow_scheme, "Coupled")
        try:
            sv(s.settings.solution.monitor.residual.options.criterion_type, "none")
        except Exception:  # noqa: BLE001
            pass
        rd = s.settings.solution.report_definitions
        for nm, vec in (("fx", [1, 0]), ("fy", [0, 1])):
            rd.force.create(name=nm)
            sv(rd.force[nm].zones, ["airfoil"])
            set_list(rd.force[nm].force_vector, vec)
            try:
                al = list(rd.force[nm].report_output_type.allowed_values())
                sv(rd.force[nm].report_output_type, [a for a in al if "oefficient" not in a][0])
            except Exception:  # noqa: BLE001
                pass
        ds = meth.spatial_discretization.discretization_scheme
        final = {}
        for k, val in ds.get_state().items():
            if k != "pressure" and isinstance(val, str):
                final[k] = "second-order-upwind"
                try:
                    sv(ds[k], "first-order-upwind")
                except Exception:  # noqa: BLE001
                    final.pop(k)
        try:
            sv(s.settings.solution.run_calculation.pseudo_time_settings.time_step_method.length_scale_methods,
               "conservative")
        except Exception:  # noqa: BLE001
            pass
        ini = s.settings.solution.initialization
        sv(ini.initialization_type, "standard")
        ini.compute_defaults(from_zone_type="velocity-inlet", from_zone_name="inlet")
        ini.standard_initialize()
        # steady first-order start, then 2-D URANS: the steady solve does not settle at these Re (laminar separation
        # and shedding make Cl swing 0.2-0.8 between blocks), so forces are averaged over time instead.
        s.settings.solution.run_calculation.iterate(iter_count=first_order)
        st = s.settings
        st.setup.general.solver.time.set_state("transient")
        for k, val in final.items():
            try:
                sv(ds[k], val)
            except Exception:  # noqa: BLE001
                log("%s discretization %s not set" % (name, k))
        try:
            sv(meth.transient_formulation, "unsteady-2nd-order-bounded")
        except Exception:  # noqa: BLE001
            sv(meth.transient_formulation, "unsteady-2nd-order")
        tconv = CHORD / W
        dt = tconv / STEPS_PER_CONV
        tc = st.solution.run_calculation.transient_controls
        sv(tc.time_step_size, dt)
        try:
            sv(tc.max_iter_per_time_step, INNER)
        except Exception:  # noqa: BLE001
            pass
        mon = st.solution.monitor.report_files
        mon.create(name="forces")
        rf = mon["forces"]; sv(rf.report_defs, ["fx", "fy"])
        sv(rf.file_name, os.path.join(d, "forces.out"))
        try:
            sv(rf.frequency_of, "time-step")
        except Exception:  # noqa: BLE001
            pass
        nsteps = int(round(N_CONV * STEPS_PER_CONV)); navg0 = int(round(N_AVG0 * STEPS_PER_CONV))
        snap_every = max(1, (nsteps - navg0) // N_SNAP)
        log("%s URANS: dt %.3e s (c/W/%d), %d steps (%g c/W), %d inner, snapshots every %d steps after step %d"
            % (name, dt, STEPS_PER_CONV, nsteps, N_CONV, INNER, snap_every, navg0))
        n = 0; status = "done"; snaps = 0
        while n < nsteps:
            blk = min(snap_every if n >= navg0 else navg0 - n, nsteps - n)
            st.solution.run_calculation.dual_time_iterate(time_step_count=blk, max_iter_per_step=INNER)
            n += blk
            r = {}
            for item in rd.compute(report_defs=["fx", "fy"]):
                for k, val in item.items():
                    r[k] = val[0] if isinstance(val, (list, tuple)) else val
            cd, cl = r["fx"] / q, r["fy"] / q
            hist.append(dict(step=n, t=n * dt, Fx=r["fx"], Fy=r["fy"], Cd=cd, Cl=cl))
            log("%s step %d/%d (t = %.1f c/W): Cl %.4f Cd %.5f" % (name, n, nsteps, n / STEPS_PER_CONV, cl, cd))
            if not (np.isfinite(cl) and abs(cl) < 20):
                status = "diverged"
                break
            if n >= navg0:
                snaps += 1
                try:
                    st.file.export.ascii(file_name=os.path.join(d, "airfoil_%02d.csv" % snaps),
                                         surface_name_list=["airfoil"], delimiter="comma",
                                         quantities=["pressure", "x-wall-shear", "y-wall-shear", "wall-shear",
                                                     "y-plus", "skin-friction-coef"], location="node")
                except Exception:  # noqa: BLE001
                    log("%s snapshot export failed: %s" % (name, traceback.format_exc()[-300:]))
        log("%s %s at step %d (%.1f min)" % (name, status, n, (time.time() - t0) / 60))
        s.settings.file.write(file_type="case-data", file_name=os.path.join(d, name))
        for qq in (["pressure", "x-wall-shear", "y-wall-shear", "wall-shear", "y-plus", "skin-friction-coef"],
                   ["pressure", "x-wall-shear", "y-wall-shear", "wall-shear", "y-plus"]):
            try:
                s.settings.file.export.ascii(file_name=os.path.join(d, "airfoil.csv"), surface_name_list=["airfoil"],
                                             delimiter="comma", quantities=qq, location="node")
                break
            except Exception:  # noqa: BLE001
                log("%s export failed with %s: %s" % (name, qq, traceback.format_exc()[-300:]))
        # upstream turbulence probe: a line from 3 c to 0.2 c ahead of the leading edge, at y = 0
        try:
            ls = s.settings.results.surfaces.line_surface
            ls.create(name="probe")
            set_list(ls["probe"].p0, [-3 * CHORD + 0.25 * CHORD, 0.0])
            set_list(ls["probe"].p1, [-0.2 * CHORD, 0.0])
            s.settings.file.export.ascii(file_name=os.path.join(d, "probe.csv"), surface_name_list=["probe"],
                                         delimiter="comma", quantities=["turb-intensity", "x-velocity"],
                                         location="node")
        except Exception:  # noqa: BLE001
            log("%s probe failed: %s" % (name, traceback.format_exc()[-400:]))
    except Exception:  # noqa: BLE001
        status = "failed"
        log("%s FATAL\n%s" % (name, traceback.format_exc()))
    finally:
        json.dump(dict(run=name, status=status, minutes=(time.time() - t0) / 60, W=W, Re=W * CHORD / NU,
                       chord=CHORD, rho=RHO, mu=MU, **{k: v for k, v in cfg.items() if k != "W"}, hist=hist),
                  open(os.path.join(d, "run.json"), "w"), indent=1)
        try:
            s.exit()
        except Exception:  # noqa: BLE001
            pass


if __name__ == "__main__":
    for nm in sys.argv[1:]:
        if os.path.exists(os.path.join(ROOT, "runs", nm, "run.json")):
            log("%s already done, skipped" % nm)
            continue
        run(nm, RUNS[nm])
        time.sleep(30)
