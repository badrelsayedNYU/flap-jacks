r"""Case 5 (fan wall, course track): chained steady k-omega SST runs in ONE Fluent session.

Fan model (course track, see RUN_LOG deviations): each fan outlet annulus is a velocity inlet
(axial velocity = Q / zone area; optional swirl as a constant tangential velocity in each fan's
local cylindrical frame; fan-exit TI and length scale imposed directly). The fan operating point
comes from intersecting the CFD system curve (fan-exit static pressure p_s = c_s * Q^2, from
the calibration run) with an assumed linear fan static-pressure curve
p_s = p_so * (1 - Q / Q_free), Q_free = rated free-air flow, p_so = assumed shut-off pressure
(bracketed). Straightener + screen = porous zone (directional inertial + viscous resistance).

Usage:
  python case5_run.py --mesh case5\mesh\c5_3x3.msh --plan 3x3      (calibration + a/b/brackets/c)
  python case5_run.py --mesh case5\mesh\c5_4x4.msh --plan 4x4 --q4 <m3/s per fan>
Outputs per run in case5\runs\<ID>\ : exports (CSV), run.json, case/data (.cas.h5/.dat.h5).
"""
import argparse
import json
import os
import time
import traceback

import numpy as np
import pandas as pd
import ansys.fluent.core as pyfluent

ROOT = r"C:\FlapJacks_CFD\case5"
CFM = 0.000471947443          # m3/s per CFM
RHO, MU = 1.225, 1.8375e-5    # project plan §4
# ---- assumed inputs (all flagged in outputs; C5_assumptions.csv)
K_STRAIGHTENER = 0.5          # egg-crate / honeycomb loss coefficient (Mehta & Bradshaw 1979 range 0.2-0.5)
K_SCREEN = 1.0                # one fine screen, ~0.35 solidity (Idelchik; Laws & Livesey 1978 order 1)
TRANSVERSE_FACTOR = 1000.0    # transverse/streamwise resistance ratio for the egg-crate (removes swirl)
TI_LEN = 0.05                 # fan-exit turbulence length scale, m (project plan §10.2)
SWIRL_S = 0.4                 # swirl ratio v_theta / v_axial at fan exit when swirl is on (~22 deg), assumed
FANS = {"a": dict(label="standard 20-in box fan", q_free_cfm=2000.0, pso=(20.0, 40.0)),
        "b": dict(label="high-velocity 20-in fan (Lasko Wind Tunnel class)", q_free_cfm=2390.0,
                  pso=(20.0 * (2390 / 2000) ** 2, 40.0 * (2390 / 2000) ** 2))}


def log(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(os.path.join(ROOT, "logs", "case5_run.log"), "a") as f:
        f.write(line + "\n")


def setv(obj, val):
    obj.set_state(val)


def set_list(obj, vals):
    """List settings are either Real items or {option,value} groups depending on the object."""
    try:
        obj.set_state([{"option": "value", "value": float(v)} for v in vals])
    except Exception:  # noqa: BLE001
        obj.set_state([float(v) for v in vals])


class Case5:
    def __init__(self, mesh, meta):
        self.meta = meta
        self.s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double",
                                        processor_count=4, ui_mode="no_gui", cwd=ROOT)
        s = self.s
        s.transcript.start(os.path.join(ROOT, "logs", "case5_%s.trn" % time.strftime("%Y%m%d_%H%M%S")))
        s.settings.file.read_case(file_name=mesh)
        s.settings.mesh.check()
        self.setup_static()

    # ------------------------------------------------------------------ static setup
    def setup_static(self):
        s, m = self.s, self.meta
        v = s.settings.setup.models.viscous
        setv(v.model, "k-omega")
        setv(v.k_omega_model, "sst")
        try:
            air = s.settings.setup.materials.fluid["air"]
            setv(air.density.value, RHO)
            setv(air.viscosity.value, MU)
        except Exception:  # noqa: BLE001
            log("material via settings failed, using TUI\n" + traceback.format_exc())
            s.tui.define.materials.change_create("air", "air", "yes", "constant", RHO, "no", "no",
                                                 "yes", "constant", MU, "no", "no", "no")
        log("air: " + json.dumps(s.settings.setup.materials.fluid["air"].get_state(), default=str)[:400])
        bc = s.settings.setup.boundary_conditions
        for name in ("outlet", "sides_open", "top_open"):
            po = bc.pressure_outlet[name]
            setv(po.momentum.gauge_pressure.value, 0.0)
            setv(po.turbulence.turbulence_specification, "Intensity and Viscosity Ratio")
            setv(po.turbulence.backflow_turbulent_intensity, 0.01)
            setv(po.turbulence.backflow_turbulent_viscosity_ratio, 1.0)
        pi = bc.pressure_inlet["entrain_back"]
        setv(pi.momentum.gauge_total_pressure.value, 0.0)
        setv(pi.turbulence.turbulent_intensity, 0.01)
        setv(pi.turbulence.turbulent_viscosity_ratio, 1.0)
        # straightener + screen porous zone
        cz = s.settings.setup.cell_zone_conditions.fluid["straightener"]
        L = m["L_STR"]
        c2x = (K_STRAIGHTENER + K_SCREEN) / L
        setv(cz.porous_zone.porous, True)
        pz = cz.porous_zone
        set_list(pz.direction_1_vector, [1, 0, 0])
        set_list(pz.direction_2_vector, [0, 1, 0])
        set_list(pz.viscous_resistance, [0.0, 1e6, 1e6])
        set_list(pz.inertial_resistance, [c2x, c2x * TRANSVERSE_FACTOR, c2x * TRANSVERSE_FACTOR])
        log("porous: " + json.dumps({k: pz.get_state().get(k) for k in
                                     ("porous", "direction_1_vector", "direction_2_vector",
                                      "viscous_resistance", "inertial_resistance")}, default=str))
        # numerics
        meth = s.settings.solution.methods
        setv(meth.p_v_coupling.flow_scheme, "Coupled")
        # no auto-stop on residuals: we control stopping on the disc-velocity monitor
        try:
            setv(s.settings.solution.monitor.residual.options.criterion_type, "none")
        except Exception:  # noqa: BLE001
            try:
                eqs = s.settings.solution.monitor.residual.equations
                for e in eqs.keys():
                    setv(eqs[e].check_convergence, False)
            except Exception:  # noqa: BLE001
                log("could not disable residual stop:\n" + traceback.format_exc())
        # surfaces for export
        surf = s.settings.results.surfaces.plane_surface
        for nm, x in (("x_1p5", m["X_PLANES"][0]), ("x_2p0", m["X_PLANES"][1])):
            surf.create(name=nm)
            setv(surf[nm].method, "yz-plane")
            setv(surf[nm].x, x)
        surf.create(name="y_mid")
        setv(surf["y_mid"].method, "zx-plane")
        try:
            setv(surf["y_mid"].y, 0.0)
        except Exception:  # noqa: BLE001
            log("y_mid plane: " + json.dumps(surf["y_mid"].get_state(), default=str))
        surf.create(name="z_hub")
        setv(surf["z_hub"].method, "xy-plane")
        setv(surf["z_hub"].z, 0.90)
        self.initialised = False

    # ------------------------------------------------------------------ per run
    def set_fans(self, q_per_fan, swirl, ti):
        bc = self.s.settings.setup.boundary_conditions
        for name, area in self.meta["fan_area_m2"].items():
            i = int(name.split("_")[1]) - 1
            cy, cz = self.meta["wall"]["centres"][i]
            va = q_per_fan / area
            vi = bc.velocity_inlet[name]
            setv(vi.momentum.velocity_specification_method, "Components")
            setv(vi.momentum.coordinate_system, "Local Cylindrical (Radial, Tangential, Axial)")
            set_list(vi.momentum.axis_origin, [0.0, cy, cz])
            set_list(vi.momentum.axis_direction, [1.0, 0.0, 0.0])
            set_list(vi.momentum.velocity_components, [0.0, swirl * va, va])
            setv(vi.turbulence.turbulence_specification, "Intensity and Length Scale")
            setv(vi.turbulence.turbulent_intensity, ti)
            setv(vi.turbulence.turbulent_length_scale, TI_LEN)
        if not self.__dict__.get("_logged_vi"):
            log("fan_1 state: " + json.dumps(bc.velocity_inlet["fan_1"].get_state(), default=str))
            self._logged_vi = True

    def export(self, d, tag):
        q = ["x-velocity", "y-velocity", "z-velocity", "turb-kinetic-energy",
             "specific-diss-rate", "pressure", "total-pressure"]
        f = os.path.join(d, "%s.csv" % tag)
        surfs = {"planes": ["x_1p5", "x_2p0"], "mid": ["y_mid", "z_hub"],
                 "fans": list(self.meta["fan_area_m2"])}[tag]
        self.s.settings.file.export.ascii(file_name=f, surface_name_list=surfs, delimiter="comma",
                                          quantities=q, location="cell-center")
        return f

    def disc_stats(self, f):
        df = pd.read_csv(f, skipinitialspace=True)
        df.columns = [c.strip() for c in df.columns]
        x0 = self.meta["X_PLANES"][0]
        p = df[np.isclose(df["x-coordinate"], x0, atol=1e-6)]
        r = np.hypot(p["y-coordinate"], p["z-coordinate"] - 0.90)
        d = p[r < 0.63]
        return float(d["x-velocity"].mean()), len(d)

    def run(self, rid, q, swirl=0.0, ti=0.10, it_min=300, it_max=1500, block=100, tol=0.002):
        d = os.path.join(ROOT, "runs", rid)
        os.makedirs(d, exist_ok=True)
        log("RUN %s start: Q=%.4f m3/s (%.0f CFM) per fan, swirl %.2f, TI %.2f" % (rid, q, q / CFM, swirl, ti))
        t0 = time.time()
        self.set_fans(q, swirl, ti)
        if not self.initialised:
            self.s.settings.solution.initialization.hybrid_initialize()
            self.initialised = True
        hist, n = [], 0
        while n < it_max:
            self.s.settings.solution.run_calculation.iterate(iter_count=block)
            n += block
            u, npts = self.disc_stats(self.export(d, "planes"))
            hist.append((n, u))
            log("  %s it %d: disc-mean u(1.5 m) = %.4f m/s (%d pts)" % (rid, n, u, npts))
            if n >= it_min and len(hist) >= 3:
                u1, u2, u3 = hist[-3][1], hist[-2][1], hist[-1][1]
                if max(abs(u3 - u2), abs(u3 - u1)) / max(abs(u3), 1e-6) < tol:
                    break
        conv = n < it_max
        self.export(d, "mid")
        self.export(d, "fans")
        try:
            self.s.settings.file.write(file_type="case-data", file_name=os.path.join(d, rid))
        except Exception:  # noqa: BLE001
            log("write case-data failed:\n" + traceback.format_exc())
        fans = pd.read_csv(os.path.join(d, "fans.csv"), skipinitialspace=True)
        fans.columns = [c.strip() for c in fans.columns]
        info = dict(id=rid, q_m3s=q, q_cfm=q / CFM, swirl=swirl, ti=ti, ti_len=TI_LEN, iters=n,
                    converged_monitor=conv, monitor_hist=hist, wall_s=time.time() - t0,
                    disc_u_1p5=hist[-1][1],
                    fan_exit_static_Pa=float(fans["pressure"].mean()),
                    fan_exit_total_Pa=float(fans["total-pressure"].mean()),
                    fan_exit_u_mean=float(fans["x-velocity"].mean()),
                    K_straightener=K_STRAIGHTENER, K_screen=K_SCREEN)
        with open(os.path.join(d, "run.json"), "w") as f:
            json.dump(info, f, indent=1)
        log("RUN %s done: %d it, %.0f s, disc u=%.3f, p_s,exit=%.2f Pa, p_t,exit=%.2f Pa, monitor-converged=%s" % (
            rid, n, info["wall_s"], info["disc_u_1p5"], info["fan_exit_static_Pa"], info["fan_exit_total_Pa"], conv))
        return info

    def close(self):
        try:
            self.s.transcript.stop()
        except Exception:  # noqa: BLE001
            pass
        self.s.exit()


def op_point(c_s, q_free, pso):
    """Solve c_s Q^2 = pso (1 - Q/q_free) for Q > 0."""
    a, b, c = c_s, pso / q_free, -pso
    return (-b + np.sqrt(b * b - 4 * a * c)) / (2 * a)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mesh", default=os.path.join(ROOT, "mesh", "c5_3x3.msh"))
    ap.add_argument("--plan", default="3x3")
    ap.add_argument("--q4", type=float, default=None)
    ap.add_argument("--only", default=None, help="comma list of run IDs to run (debug)")
    a = ap.parse_args()
    meta = json.load(open(os.path.splitext(a.mesh)[0] + "_meta.json"))
    meta["wall"]["centres"] = [tuple(c) for c in meta["wall"]["centres"]]
    os.makedirs(os.path.join(ROOT, "logs"), exist_ok=True)
    c5 = Case5(a.mesh, meta)
    results = {}
    plan_file = os.path.join(ROOT, "runs", "plan_%s.json" % a.plan)
    try:
        if a.plan == "4x4":
            results["C5-d"] = c5.run("C5-d", a.q4)
        else:
            qa = FANS["a"]["q_free_cfm"] * CFM
            cal = c5.run("C5-cal", qa)
            results["C5-cal"] = cal
            c_s = cal["fan_exit_static_Pa"] / qa ** 2
            k_u = cal["disc_u_1p5"] / qa
            ops = {}
            for key, fan in FANS.items():
                for j, pso in enumerate(fan["pso"]):
                    ops["C5-%s-%s" % (key, "lo" if j == 0 else "hi")] = (op_point(c_s, fan["q_free_cfm"] * CFM, pso), pso, key)
            json.dump(dict(c_s=c_s, k_u=k_u, ops=ops), open(plan_file, "w"), indent=1)
            log("system curve c_s=%.3f Pa/(m3/s)^2, u/Q=%.4f; operating points: %s" % (
                c_s, k_u, {k: "%.0f CFM" % (v[0] / CFM) for k, v in ops.items()}))
            order = ["C5-a-hi", "C5-a-lo", "C5-b-hi", "C5-b-lo"]
            for rid in order:
                results[rid] = c5.run(rid, ops[rid][0])
            # brackets on fan option a (hi shut-off): TI 20 %, swirl on
            qah = ops["C5-a-hi"][0]
            results["C5-a-hi-TI20"] = c5.run("C5-a-hi-TI20", qah, ti=0.20)
            results["C5-a-hi-swirl"] = c5.run("C5-a-hi-swirl", qah, swirl=SWIRL_S)
            # C5-c: required flow for 5.0 and 5.66 m/s at 1.5 m (no swirl, TI 10 %)
            for tgt, rid in ((5.0, "C5-c-5p00"), (5.66, "C5-c-5p66")):
                q = tgt / k_u
                r = c5.run(rid, q)
                if abs(r["disc_u_1p5"] / tgt - 1) > 0.01:
                    q *= tgt / r["disc_u_1p5"]
                    r = c5.run(rid, q, it_min=200)
                results[rid] = r
    except Exception:  # noqa: BLE001
        log("FATAL\n" + traceback.format_exc())
    finally:
        json.dump(results, open(os.path.join(ROOT, "runs", "summary_%s.json" % a.plan), "w"), indent=1)
        c5.close()
        log("session closed")


if __name__ == "__main__":
    main()
