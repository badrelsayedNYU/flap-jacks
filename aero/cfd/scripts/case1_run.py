r"""Case 1 (steady rotor, course track): 120 deg periodic sector, whole domain in the rotating frame,
Transition SST, pressure-based coupled, pseudo-transient, double precision, second order.

Usage:
  python case1_run.py --mesh data\case1\mesh\<name>.msh.h5 --run C1-1 --V 5.0 --rpm 530.5 [--iters 2500]
                      [--init-from data\case1\runs\<prev>\<prev>.dat.h5] [--tu-inlet 0.005] [--model transition-sst]
  A chain: --chain chain.json  (list of {run, mesh, V, rpm, iters, init_from_previous})

Frame: R3 hub frame (m). Rotor turns about +Z (LE leads at -x for the blade on +Y). Wind toward +Z
(twist_sense +1 geometry; mesh meta tells wind_dir_z). Blade zones: blade_main, flap, cove, flap_ends, tip, root.
Outputs per run in data\case1\runs\<run>\ : case/data, blade face export (CSV), reports (JSON), residual
history from the transcript.
"""
import argparse
import json
import os
import time
import traceback

import numpy as np
import ansys.fluent.core as pyfluent

ROOT = r"C:\FlapJacks_CFD"
DATA = ROOT + r"\data\case1"
LOG = ROOT + r"\case1\logs"
RHO, MU = 1.225, 1.8375e-5
BLADE = ["blade_main", "blade_te", "flap", "cove", "flap_ends", "tip", "root"]
R_TIP, A_REF = 0.630, np.pi * 0.630 ** 2


def log(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(os.path.join(LOG, "case1_run.log"), "a") as f:
        f.write(line + "\n")


def sv(obj, v):
    obj.set_state(v)


def set_list(obj, vals):
    # plain reals first: a RealList (e.g. the frame axis) silently accepts the option/value form and then fails in
    # the solver ("transform-vector-to-global: wta(real)"); profile-capable vectors need the option/value form
    try:
        obj.set_state([float(v) for v in vals])
    except Exception:  # noqa: BLE001
        obj.set_state([{"option": "value", "value": float(v)} for v in vals])
    log("set %s = %s" % (getattr(obj, "path", "?"), str(obj.get_state())[:160]))


PT_SCALE = float(os.environ.get("C1_PT_SCALE", "0.5"))   # pseudo-time step scale for the first-order start


class Case1:
    def __init__(self, mesh, meta):
        os.makedirs(LOG, exist_ok=True)
        self.meta = meta
        self.wind = meta.get("wind_dir_z", 1)
        self.s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double", processor_count=4,
                                        ui_mode="no_gui", cwd=DATA)
        s = self.s
        self.trn = os.path.join(LOG, "case1_%s.trn" % time.strftime("%Y%m%d_%H%M%S"))
        self.trn_pos = 0
        s.transcript.start(self.trn)
        if mesh.endswith(".cas.h5") or mesh.endswith(".cas"):
            s.settings.file.read_case(file_name=mesh)
        else:
            s.settings.file.read_mesh(file_name=mesh) if hasattr(s.settings.file, "read_mesh") else s.tui.file.read_case(mesh)
        s.settings.mesh.check()
        # meshing leaves a few left-handed faces / non-positive cells near the hub: repair, then improve quality
        # (M2: improve_quality raised the left-handed faces from 57 to 156; env C1_SOLVER_REPAIR selects the steps)
        steps = [x for x in os.environ.get("C1_SOLVER_REPAIR", "repair,improve_quality").split(",") if x]
        log("solver mesh repair steps: %s" % steps)
        for cmd in [("mesh", "repair_improve", x) for x in steps]:
            try:
                o = s.tui
                for p in cmd:
                    o = getattr(o, p)
                o()
                log("TUI %s done" % "/".join(cmd))
            except Exception as e:  # noqa: BLE001
                log("TUI %s failed: %s" % ("/".join(cmd), str(e)[:200]))
        s.settings.mesh.check()

    def setup(self, V, rpm, tu_inlet=0.005, tvr_inlet=5.0, model="transition-sst"):
        s = self.s
        bc = s.settings.setup.boundary_conditions
        zt = s.settings.setup.boundary_conditions.set_zone_type if hasattr(bc, "set_zone_type") else None
        # zone types (meshing writes everything as walls)
        names = list(bc.wall.get_state().keys()) if hasattr(bc, "wall") else []
        log("wall zones at start: %s" % names)
        if "periodic_a" in names:
            # 120 deg rotational periodic about +Z (b = a rotated +120 deg). Conformal first; the poly fill can leave
            # the two sides with different face layouts, so fall back to a non-conformal periodic interface.
            mz = s.settings.mesh.modify_zones
            tries = [
                ("conformal make_periodic", lambda: mz.make_periodic(zone_name="periodic_a", shadow_zone_name="periodic_b",
                                                                     rotate_periodic=True, create=True)),
                ("conformal interface", lambda: mz.create_periodic_interface(
                    periodic_method="conformal", interface_name="per_ab", zone_name="periodic_a",
                    shadow_zone_name="periodic_b", rotate_periodic=True, new_axis=False, auto_angle=True,
                    create_periodic=True)),
            ] + [("non-conformal interface %+g deg" % ang, (lambda ang=ang: mz.create_periodic_interface(
                    periodic_method="non-conformal", interface_name="per_ab", zone_name="periodic_a",
                    shadow_zone_name="periodic_b", rotate_periodic=True, new_axis=False,
                    nonconformal_angle=ang, create_matching=False, nonconformal_create_periodic=True)))
                 for ang in (120.0, -120.0)]
            ok = False
            for label, fn in tries:
                try:
                    fn()
                    left = list(s.settings.setup.boundary_conditions.wall.get_state().keys())
                    if "periodic_a" in left:
                        raise RuntimeError("periodic_a still a wall after the call")
                    log("periodic set up: " + label)
                    self.periodic = label
                    ok = True
                    break
                except Exception:  # noqa: BLE001
                    log("periodic via %s failed:\n%s" % (label, traceback.format_exc()[-500:]))
            if not ok:
                raise RuntimeError("could not set up the 120 deg periodic pair")
        for z, t in (("inlet", "velocity-inlet"), ("outlet", "pressure-outlet"), ("outer", "symmetry"),
                     ("hub_slip", "wall")):
            try:
                bc.set_zone_type(zone_list=[z], new_type=t)
            except Exception:  # noqa: BLE001
                s.tui.define.boundary_conditions.zone_type(z, t)
        # blade zones as they exist after meshing (Fluent Meshing may suffix names, e.g. blade_main:12)
        walls = list(bc.wall.get_state().keys())
        self.blade = [w for w in walls if w.split(":")[0] in BLADE]
        log("blade zones: %s" % self.blade)
        if not any(w.split(":")[0] == "blade_main" for w in self.blade):
            raise RuntimeError("blade_main not found among walls %s" % walls)
        # models
        v = s.settings.setup.models.viscous
        if model == "transition-sst":
            try:
                sv(v.model, "transition-sst")
            except Exception as e:  # noqa: BLE001  (2026 R1: SST k-omega + transition_model)
                log("model transition-sst not accepted (%s); using k-omega SST + transition_model" % str(e)[:200])
                sv(v.model, "k-omega"); sv(v.k_omega_model, "sst")
                try:
                    log("transition_model allowed: %s" % v.transition_model.allowed_values())
                except Exception:  # noqa: BLE001
                    pass
                for tm in ("gamma-re-theta", "transition-sst", "gamma-transport-eqn", "gamma-algebraic"):
                    try:
                        sv(v.transition_model, tm); log("transition_model = " + tm); break
                    except Exception:  # noqa: BLE001
                        continue
                else:
                    raise RuntimeError("no transition model accepted")
        else:
            sv(v.model, "k-omega"); sv(v.k_omega_model, "sst")
        air = s.settings.setup.materials.fluid["air"]
        sv(air.density.value, RHO); sv(air.viscosity.value, MU)
        # rotating frame: whole fluid zone
        omega = rpm * 2 * np.pi / 60
        for cz in s.settings.setup.cell_zone_conditions.fluid.keys():
            rf = s.settings.setup.cell_zone_conditions.fluid[cz].reference_frame
            sv(rf.frame_motion, True)
            set_list(rf.reference_frame_axis_origin, [0, 0, 0])
            set_list(rf.reference_frame_axis_direction, [0, 0, 1])
            try:
                sv(rf.mrf_omega.value, omega)
            except Exception:  # noqa: BLE001
                log("mrf_omega path: " + json.dumps(rf.get_state(), default=str)[:800])
                raise
        # inlet: absolute velocity along the wind direction
        vi = bc.velocity_inlet["inlet"]
        sv(vi.momentum.velocity_specification_method, "Components")
        sv(vi.momentum.reference_frame, "Absolute")
        sv(vi.momentum.coordinate_system, "Cartesian (X, Y, Z)")
        set_list(vi.momentum.velocity_components, [0, 0, self.wind * V])
        ts = vi.turbulence.turbulence_specification
        try:
            allowed = list(ts.allowed_values())
        except Exception:  # noqa: BLE001
            allowed = []
        pick = [v for v in allowed if "Viscosity Ratio" in v] or ["Intensity and Viscosity Ratio"]
        log("inlet turbulence spec allowed %s -> %s" % (allowed, pick[0]))
        sv(ts, pick[0])
        sv(vi.turbulence.turbulent_intensity, tu_inlet)
        sv(vi.turbulence.turbulent_viscosity_ratio, tvr_inlet)
        po = bc.pressure_outlet["outlet"]
        sv(po.momentum.gauge_pressure.value, 0.0)
        try:
            sv(po.momentum.backflow_reference_frame, "Absolute")
        except Exception:  # noqa: BLE001
            pass
        try:
            sv(po.turbulence.backflow_turbulent_intensity, tu_inlet)
            sv(po.turbulence.backflow_turbulent_viscosity_ratio, tvr_inlet)
        except Exception:  # noqa: BLE001
            log("outlet backflow turbulence left at defaults\n" + traceback.format_exc()[-300:])
        # hub: no-slip over the R3 hub length, slip elsewhere (both rotate with the frame)
        try:
            sv(bc.wall["hub_slip"].momentum.shear_condition, "Specified Shear")
        except Exception:  # noqa: BLE001
            log("hub_slip specified shear failed (left no-slip)\n" + traceback.format_exc()[-400:])
        # numerics
        meth = s.settings.solution.methods
        sv(meth.p_v_coupling.flow_scheme, "Coupled")
        try:
            sv(meth.pseudo_time_method.formulation.coupled_solver, "global-time-step")
        except Exception:  # noqa: BLE001
            pass
        try:
            sv(s.settings.solution.monitor.residual.options.criterion_type, "none")
        except Exception:  # noqa: BLE001
            pass
        # reports: torque about +Z (whole rotor = 3 x sector), thrust along the wind
        rd = s.settings.solution.report_definitions
        rd.moment.create(name="mz_sector")
        sv(rd.moment["mz_sector"].zones, self.blade)
        set_list(rd.moment["mz_sector"].mom_center, [0, 0, 0])
        set_list(rd.moment["mz_sector"].mom_axis, [0, 0, 1])
        # the moment report defaults to the moment COEFFICIENT (Cm with reference values rho 1.225, v 1, A 1, L 1);
        # runs before 23:20 on 4 Dec logged Cm as torque (x 1/0.6125). Ask for the dimensional moment and check.
        mrd = rd.moment["mz_sector"]
        try:
            allowed = list(mrd.report_output_type.allowed_values())
        except Exception:  # noqa: BLE001
            allowed = []
        pick = [v for v in allowed if "oefficient" not in v] or ["Moment"]
        sv(mrd.report_output_type, pick[0])
        log("moment report output type allowed %s -> %s" % (allowed, mrd.report_output_type.get_state()))
        rd.force.create(name="fz_sector")
        sv(rd.force["fz_sector"].zones, self.blade)
        set_list(rd.force["fz_sector"].force_vector, [0, 0, self.wind])
        mon = s.settings.solution.monitor.report_files
        mon.create(name="forces_file")
        sv(mon["forces_file"].report_defs, ["mz_sector", "fz_sector"])
        self.V, self.rpm, self.omega = V, rpm, omega

    def stable_start(self):
        """Robust start for the rotating sector: first-order convection, conservative pseudo time step, standard
        initialisation from the inlet in the absolute frame (hybrid init in a rotating frame diverged on M1)."""
        s = self.s
        ds = s.settings.solution.methods.spatial_discretization.discretization_scheme
        self.disc_final = {}
        try:
            st = ds.get_state()
            for k, v in st.items():
                if k in ("pressure",) or not isinstance(v, str):
                    continue
                self.disc_final[k] = v if "upwind" in v or "quick" in v.lower() else "second-order-upwind"
                try:
                    sv(ds[k], "first-order-upwind")
                except Exception:  # noqa: BLE001
                    self.disc_final.pop(k, None)
            log("discretization start (first order): %s; final %s" % (str(ds.get_state())[:300], self.disc_final))
        except Exception:  # noqa: BLE001
            log("first-order start not set\n" + traceback.format_exc()[-300:])
        # poor-mesh numerics: the poly mesh keeps ~170 cells with orthogonal quality < 0.013 (hub / periodic
        # sides); without this the k equation blows up within 100 iterations (C1-1-M1-sst, 22:35)
        pm = s.settings.solution.methods.poor_mesh_numerics
        for nm, v in (("cell_quality_based", True), ("quality_threshold", 0.05), ("solution_and_quality_based", True),
                      ("turbulence_production_term", True), ("enhanced_pmn", True)):
            try:
                sv(getattr(pm, nm), v); log("poor mesh numerics %s = %s" % (nm, v))
            except Exception as e:  # noqa: BLE001
                log("poor mesh numerics %s not set: %s" % (nm, str(e)[:150]))
        try:
            pr = s.settings.solution.methods.poor_mesh_robustness.poor_mesh_numerics
            sv(pr.enable, True); log("poor mesh robustness enabled: %s" % str(pr.get_state())[:300])
        except Exception as e:  # noqa: BLE001
            log("poor mesh robustness not set: %s" % str(e)[:150])
        tsm = s.settings.solution.run_calculation.pseudo_time_settings.time_step_method
        for label, fn in (("length scale conservative", lambda: sv(tsm.length_scale_methods, "conservative")),
                          ("time step scale %s" % PT_SCALE, lambda: sv(tsm.time_step_size_scale_factor, PT_SCALE))):
            try:
                fn(); log("pseudo time: " + label)
            except Exception:  # noqa: BLE001
                log("pseudo time %s not set: %s" % (label, traceback.format_exc()[-200:]))
        ini = s.settings.solution.initialization
        try:
            sv(ini.initialization_type, "standard")
            ini.compute_defaults(from_zone_type="velocity-inlet", from_zone_name="inlet")
            sv(ini.reference_frame, "absolute")
            ini.standard_initialize()
            log("standard initialisation from the inlet (absolute frame)")
        except Exception:  # noqa: BLE001
            log("standard init failed, hybrid\n" + traceback.format_exc()[-400:])
            ini.hybrid_initialize()

    def second_order(self):
        ds = self.s.settings.solution.methods.spatial_discretization.discretization_scheme
        for k, v in getattr(self, "disc_final", {}).items():
            try:
                sv(ds[k], v)
            except Exception:  # noqa: BLE001
                log("discretization %s -> %s failed" % (k, v))
        try:
            sv(self.s.settings.solution.run_calculation.pseudo_time_settings.time_step_method.time_step_size_scale_factor, 1.0)
        except Exception:  # noqa: BLE001
            pass
        log("switched to second order: %s" % str(ds.get_state())[:300])

    def iterate(self, n):
        self.s.settings.solution.run_calculation.iterate(iter_count=n)
        # a floating-point exception stops Fluent's iterations silently (C1-1-M2, 5 Dec): look in the transcript
        time.sleep(2)
        try:
            with open(self.trn, errors="replace") as f:
                f.seek(self.trn_pos); new = f.read(); self.trn_pos = f.tell()
        except OSError:
            new = ""
        if "floating point exception" in new.lower():
            raise RuntimeError("Fluent stopped: floating point exception in this block (see %s)" % self.trn)

    def tu_probe(self, V, zs=(-2.4, -1.5, -0.6, -0.3)):
        """Free-stream turbulence decay: area-averaged k on planes z = const upstream of the rotor,
        Tu = sqrt(2k/3)/V. Returns {z: Tu} (empty if the planes or reports cannot be made)."""
        s = self.s
        out = {}
        for z in zs:
            nm = "tu_z%03d" % int(round(-100 * z))
            try:
                if nm not in s.settings.results.surfaces.plane_surface.keys():
                    s.settings.results.surfaces.plane_surface[nm] = {"method": "xy-plane", "z": float(z)}
                rd = s.settings.solution.report_definitions.surface
                if nm not in rd.keys():
                    rd[nm] = {"report_type": "surface-areaavg", "field": "turb-kinetic-energy", "surface_names": [nm]}
                r = s.settings.solution.report_definitions.compute(report_defs=[nm])
                k = None
                for item in r:
                    for kk, v in item.items():
                        k = v[0] if isinstance(v, (list, tuple)) else v
                out[z] = float(np.sqrt(2.0 * float(k) / 3.0) / V)
            except Exception:  # noqa: BLE001
                log("tu probe at z %.2f failed\n%s" % (z, traceback.format_exc()[-500:]))
        log("free-stream Tu by z: %s" % {k: round(v, 4) for k, v in out.items()})
        return out

    def compute(self):
        r = self.s.settings.solution.report_definitions.compute(report_defs=["mz_sector", "fz_sector"])
        out = {}
        for item in r:
            for k, v in item.items():
                out[k] = v[0] if isinstance(v, (list, tuple)) else v
        return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mesh", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--V", type=float, default=5.0)
    ap.add_argument("--rpm", type=float, default=530.5)
    ap.add_argument("--iters", type=int, default=2000)
    ap.add_argument("--block", type=int, default=100)
    ap.add_argument("--tu-inlet", type=float, default=0.005)
    ap.add_argument("--tvr-inlet", type=float, default=5.0)
    ap.add_argument("--tu-check-iters", type=int, default=0,
                    help="only run this many first-order iterations, report the free-stream Tu decay and stop")
    ap.add_argument("--model", default="transition-sst")
    ap.add_argument("--min-iters", type=int, default=800)
    ap.add_argument("--first-order-iters", type=int, default=300)
    a = ap.parse_args()
    meta = json.load(open(a.mesh.split(".msh")[0].split(".cas")[0] + "_meta.json"))
    c = Case1(a.mesh, meta)
    d = os.path.join(DATA, "runs", a.run)
    os.makedirs(d, exist_ok=True)
    hist = []
    tu = {}
    try:
        c.setup(a.V, a.rpm, a.tu_inlet, tvr_inlet=a.tvr_inlet, model=a.model)
        c.stable_start()
        if a.tu_check_iters > 0:
            c.iterate(a.tu_check_iters)
            tu = c.tu_probe(a.V)
            json.dump(dict(run=a.run, V=a.V, rpm=a.rpm, tu_inlet=a.tu_inlet, tvr_inlet=a.tvr_inlet,
                           iters=a.tu_check_iters, tu_by_z={str(k): v for k, v in tu.items()}),
                      open(os.path.join(d, "tu_check.json"), "w"), indent=1)
            a.iters = 0
        n = 0
        while n < a.iters:
            if n == a.first_order_iters:
                c.second_order()
            t_blk = time.time()
            c.iterate(a.block); n += a.block
            dt_blk = time.time() - t_blk
            # a floating-point exception stops the solver silently: the next iterate calls return at once
            if n > a.block and dt_blk < 0.1 * getattr(c, "dt_ref", dt_blk):
                raise RuntimeError("solver stopped at about it %d (block took %.1f s; floating point exception?)" % (n - a.block, dt_blk))
            c.dt_ref = max(getattr(c, "dt_ref", 0.0), dt_blk)
            r = c.compute()
            Q, T = 3 * r.get("mz_sector", np.nan), 3 * r.get("fz_sector", np.nan)
            P = Q * c.omega
            hist.append(dict(iter=n, torque_Nm=Q, thrust_N=T, Cp=P / (0.5 * RHO * a.V ** 3 * A_REF),
                             Ct=T / (0.5 * RHO * a.V ** 2 * A_REF)))
            log("%s it %d: torque %.4f N.m thrust %.3f N Cp %.4f Ct %.4f" % (a.run, n, Q, T, hist[-1]["Cp"], hist[-1]["Ct"]))
            if not np.isfinite(hist[-1]["Cp"]) or abs(hist[-1]["Cp"]) > 50:
                raise RuntimeError("diverged at it %d (Cp %.3g)" % (n, hist[-1]["Cp"]))
            # converged: torque and thrust change < 0.3 % over the last 300 iterations (after >= 800)
            if n >= max(800, a.min_iters) and len(hist) >= 4:
                q3 = [h["torque_Nm"] for h in hist[-4:]]; t3 = [h["thrust_N"] for h in hist[-4:]]
                if (max(q3) - min(q3)) <= 0.003 * abs(q3[-1]) and (max(t3) - min(t3)) <= 0.003 * abs(t3[-1]):
                    log("%s converged at it %d (torque/thrust band < 0.3%% over 300 it)" % (a.run, n))
                    break
        if a.tu_check_iters > 0:
            return
        try:
            tu = c.tu_probe(a.V)
        except Exception:  # noqa: BLE001
            tu = {}
        c.s.settings.file.write(file_type="case-data", file_name=os.path.join(d, a.run))
        q = ["pressure", "x-wall-shear", "y-wall-shear", "z-wall-shear", "x-face-area", "y-face-area", "z-face-area",
             "y-plus", "wall-shear"]
        for qq in (q, ["pressure", "x-wall-shear", "y-wall-shear", "z-wall-shear", "y-plus", "wall-shear"]):
            try:
                c.s.settings.file.export.ascii(file_name=os.path.join(d, "blade_faces.csv"), surface_name_list=c.blade,
                                               delimiter="comma", quantities=qq, location="cell-center")
                log("exported blade_faces.csv with %s" % qq); break
            except Exception:  # noqa: BLE001
                log("export failed with %s\n%s" % (qq, traceback.format_exc()[-400:]))
    except Exception:  # noqa: BLE001
        log("FATAL\n" + traceback.format_exc())
    finally:
        json.dump(dict(run=a.run, V=a.V, rpm=a.rpm, wind=c.wind, mesh=a.mesh, model=a.model, tu_inlet=a.tu_inlet, tvr_inlet=a.tvr_inlet,
                       tu_by_z={str(k): v for k, v in tu.items()},
                       cells=meta.get("cells"), periodic=getattr(c, "periodic", None), hist=hist), open(os.path.join(d, "run.json"), "w"), indent=1)
        c.s.exit()


if __name__ == "__main__":
    main()
