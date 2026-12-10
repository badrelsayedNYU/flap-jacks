r"""Case 2 (course track): transient moving flap on the Case 1 sector, rotating frame kept (project plan §11),
flap moved by DYNAMIC MESH. Working method (6 Dec, smoke test passed): --udf with --volume-morph --smoothing off =
a compiled DEFINE_GRID_MOTION (case2_udf.py) turns the flap about the R3 hinge axis with smooth blending into the
cove / flap ends and an explicit fade-out through the volume mesh. (Rigid-body flap + diffusion/linelast smoothing,
the first tries, failed: SIGSEGV / negative cell volume at step 1.) Overset is not usable on the course-track blade because the hinge cove and flap-end gaps are
sealed (the flap shares its edges with the main blade; overset needs a physical gap) -> the plan's dynamic-mesh
fallback (section 11 'Start').

Start: C1-1-M2 case + data (steady D7 solution, 254k cells; checkpoint 4 option 1 uses M2 for all variants).
Reports every time step (one blade): torque about +Z, thrust along the wind, root out-of-plane moment (about +x at
r = 0.060 m on the pitch axis; + = downwind), root in-plane moment (about +z at the same point), hinge moment (flap
zone, about the R3 hinge axis through HINGE_PT along HINGE_DIR).

Usage:
  python case2_run.py --run C2-smoke --profile case2\profiles\flap_smoke.prof --steps 20 --inner 10 --snap 0,5,10,20
  python case2_run.py --run C2-1 --profile case2\profiles\flap_ramp.prof --steps 305 --inner 15 --snap 0,30,35,305
Outputs: data\case2\runs\<run>\ : report file (per time step), flap/cove/flap_ends face exports at the snapshot
steps, case/data at the end, run.json. Log: case2\logs\case2_run.log
"""
import argparse
import json
import os
import sys
import time
import traceback

import numpy as np
import ansys.fluent.core as pyfluent

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import post_case1 as pc  # noqa: E402

ROOT = r"C:\FlapJacks_CFD"
BASE = ROOT + r"\data\case1\runs\C1-1-M2\C1-1-M2.cas.h5"
DATA = ROOT + r"\data\case2\runs"
LOG = ROOT + r"\case2\logs"
BLADE = ["blade_main", "blade_te", "flap", "cove", "flap_ends", "tip", "root"]
FLAPZ = ["flap", "cove", "flap_ends"]
HD = pc.HINGE_DIR / np.linalg.norm(pc.HINGE_DIR)
PR = pc.P0 + pc.R_ROOT_MOM * pc.E_S


def log(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(os.path.join(LOG, "case2_run.log"), "a") as f:
        f.write(line + "\n")


def set_list(obj, vals):
    try:
        obj.set_state([float(v) for v in vals])
    except Exception:  # noqa: BLE001
        obj.set_state([{"option": "value", "value": float(v)} for v in vals])


def first_ok(label, fns):
    for fn in fns:
        try:
            fn(); log("%s: ok" % label); return True
        except Exception as e:  # noqa: BLE001
            last = str(e)[:200]
    log("%s: FAILED (%s)" % (label, last)); return False


class Case2:
    def __init__(self, a):
        os.makedirs(LOG, exist_ok=True)
        self.a = a
        self.d = os.path.join(DATA, a.run); os.makedirs(self.d, exist_ok=True)
        # this shell sets NoDefaultCurrentDirectoryInExePath=1, so cmd will not run libudf\...\scons.bat from its own
        # folder ("'scons.bat' is not recognized"); clear it for the Fluent child process only
        os.environ.pop("NoDefaultCurrentDirectoryInExePath", None)
        self.s =pyfluent.launch_fluent(mode="solver", dimension=3, precision="double", processor_count=4,
                                        ui_mode="no_gui", cwd=self.d)
        self.trn = os.path.join(LOG, "%s_%s.trn" % (a.run, time.strftime("%Y%m%d_%H%M%S"))); self.trn_pos = 0
        self.s.transcript.start(self.trn)
        self.s.settings.file.read_case_data(file_name=a.base)
        log("%s: read %s" % (a.run, a.base))

    def setup(self):
        s, a = self.s, self.a
        st = s.settings
        st.setup.general.solver.time.set_state("transient")
        uf = st.solution.methods
        # reports (one blade); the case already has mz_sector (torque) and fz_sector (thrust)
        rd = st.solution.report_definitions
        def moment(name, zones, center, axis):
            rd.moment.create(name=name)
            m = rd.moment[name]; m.zones.set_state(zones); set_list(m.mom_center, center); set_list(m.mom_axis, axis)
            allowed = list(m.report_output_type.allowed_values())
            m.report_output_type.set_state([v for v in allowed if "oefficient" not in v][0])
        moment("moop_root", BLADE, PR, [1, 0, 0])
        moment("mip_root", BLADE, PR, [0, 0, 1])
        moment("hinge", ["flap"], pc.HINGE_PT, HD)
        names = ["mz_sector", "fz_sector", "moop_root", "mip_root", "hinge"]
        mon = st.solution.monitor.report_files
        mon.create(name="c2_reports")
        rf = mon["c2_reports"]; rf.report_defs.set_state(names)
        rf.file_name.set_state(os.path.join(self.d, "reports.out"))
        first_ok("report file every time step", [lambda: rf.frequency_of.set_state("time-step")])
        self.names = names
        # flap motion: profile + rigid body about the hinge; volume mesh: diffusion smoothing
        st.file.read_profile(file_name=a.profile)
        dm = st.setup.dynamic_mesh
        dm.enabled.set_state(True)
        sm = dm.methods.smoothing
        if a.smoothing == "off":
            sm.enabled.set_state(False)
        else:
            sm.enabled.set_state(True); sm.method.set_state(a.smoothing)
            if a.smoothing == "diffusion":
                sm.diffusion_settings.diffusion_coeff_function.set_state("boundary-distance")
                sm.diffusion_settings.diffusion_coeff_parameter.set_state(a.diff_param)
        if a.no_frame:   # debug only: switch the rotating frame off
            for n in st.setup.cell_zone_conditions.fluid.get_object_names():
                st.setup.cell_zone_conditions.fluid[n].reference_frame.frame_motion.set_state(False)
            log("DEBUG: frame motion switched off")
        if a.udf:
            self.udf_zones(dm)
        else:
            dm.dynamic_zones.create(zone="flap")
            z = [n for n in dm.dynamic_zones.get_object_names() if dm.dynamic_zones[n].zone.get_state() == "flap"][0]
            fz = dm.dynamic_zones[z]
            fz.type.set_state("rigid-body")
            fz.motion.motion_def.set_state(a.profile_name)
            set_list(fz.motion.rigid_body_properties.cg_position, pc.HINGE_PT)
        log("dynamic mesh: %s" % str(dm.get_state())[:1500])
        # time scheme, set AFTER the dynamic mesh is on. Bounded 2nd order is not compatible with dynamic mesh: Fluent
        # falls back to 1st order with only a warning (C2-1-2nd, 6 Dec, bit-identical to C2-1). Use plain 2nd-order
        # implicit and stop if it does not stick.
        o = uf.transient_formulation; av = list(o.allowed_values() or [])
        o.set_state(a.time_scheme); got = o.get_state()
        log("transient_formulation = %s (allowed %s)" % (got, av))
        if got != a.time_scheme:
            raise RuntimeError("time scheme %s not accepted (got %s)" % (a.time_scheme, got))
        tc = st.solution.run_calculation.transient_controls
        tc.time_step_size.set_state(a.dt)
        first_ok("max inner iterations %d" % a.inner, [lambda: tc.max_iter_per_time_step.set_state(a.inner)])

    def udf_zones(self, dm):
        """Compile + load the flap-morph UDF (built-in compiler) and give the flap, cove, flap_ends and blade_te
        zones user-defined motion from it (blade_te: the 0.3 mm TE face runs through the flap span)."""
        s, a = self.s, self.a
        src = os.path.basename(a.udf)
        import shutil
        shutil.copy(a.udf, os.path.join(self.d, src))
        cf = s.tui.define.user_defined.compiled_functions
        try:
            cf("compile", "libudf", "yes", src, "", "")
        except Exception as e:  # noqa: BLE001
            log("compile call raised: %s" % str(e)[:300])
        cf("load", "libudf")
        bad, txt = self.check_trn()
        log("UDF compile/load transcript tail:\n" + txt[-1500:])
        if "error" in txt.lower() and "libudf" in txt.lower() and "done" not in txt.lower()[-400:]:
            raise RuntimeError("UDF compile/load failed (see %s)" % self.trn)
        zones = [(zn, "flap_morph") for zn in ("flap", "cove", "flap_ends", "blade_te")]
        if a.volume_morph:   # the fluid cell zone too: explicit volume morph, smoothing off
            zones += [(n, "flap_morph_vol") for n in s.settings.setup.cell_zone_conditions.fluid.get_object_names()]
        for zn, fn in zones:
            dm.dynamic_zones.create(zone=zn)
            n = [k for k in dm.dynamic_zones.get_object_names() if dm.dynamic_zones[k].zone.get_state() == zn][0]
            z = dm.dynamic_zones[n]
            z.type.set_state("user-defined")
            st = z.get_state()
            log("zone %s user-defined state: %s" % (zn, str(st)[:600]))
            done = False
            for path in (("motion", "udf"), ("motion", "motion_udf"), ("motion", "motion_def"), ("motion", "udf_name")):
                try:
                    o = z
                    for p_ in path:
                        o = getattr(o, p_)
                    av = list(o.allowed_values() or [])
                    pick = [v for v in av if v.split("::")[0] == fn]
                    o.set_state(pick[0] if pick else fn + "::libudf")
                    log("zone %s: %s = %s (allowed %s)" % (zn, ".".join(path), o.get_state(), av[:6]))
                    done = True; break
                except Exception as e:  # noqa: BLE001
                    last = str(e)[:150]
            if not done:
                raise RuntimeError("could not hook the UDF on zone %s (%s); state %s" % (zn, last, str(z.get_state())[:400]))

    def check_trn(self):
        try:
            with open(self.trn, errors="replace") as f:
                f.seek(self.trn_pos); new = f.read(); self.trn_pos = f.tell()
        except OSError:
            new = ""
        low = new.lower()
        bad = [k for k in ("floating point exception", "negative cell volume", "negative volume",
                           "switch to 1st-order") if k in low]
        return bad, new

    def snap(self, k):
        f = os.path.join(self.d, "flapfaces_step%04d.csv" % k)
        self.s.settings.file.export.ascii(file_name=f, surface_name_list=FLAPZ, delimiter="comma",
                                          quantities=["pressure"], location="cell-center")
        log("snapshot step %d -> %s" % (k, f))

    def run(self):
        a, s = self.a, self.s
        snaps = sorted(int(x) for x in a.snap.split(",") if x)
        if 0 in snaps:
            self.snap(0)
        done = 0
        stops = [k for k in snaps if k > 0] + [a.steps]
        for target in sorted(set(stops)):
            n = target - done
            while n > 0:
                blk = min(n, a.block)
                t0 = time.time()
                s.settings.solution.run_calculation.dual_time_iterate(time_step_count=blk, max_iter_per_step=a.inner)
                done += blk; n -= blk
                bad, _ = self.check_trn()
                log("%s: step %d/%d (%.1f s/step)%s" % (a.run, done, a.steps, (time.time() - t0) / blk,
                                                        "  PROBLEM: %s" % bad if bad else ""))
                if bad:
                    raise RuntimeError("stopped at step %d: %s (see %s)" % (done, bad, self.trn))
            if target in snaps:
                self.snap(target)
        s.settings.file.write(file_type="case-data", file_name=os.path.join(self.d, a.run))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True); ap.add_argument("--profile", required=True)
    ap.add_argument("--profile-name", default="flapmotion"); ap.add_argument("--base", default=BASE)
    ap.add_argument("--steps", type=int, required=True); ap.add_argument("--inner", type=int, default=15)
    ap.add_argument("--dt", type=float, default=6.2834e-4, help="2 deg of rotation at 530.5 rpm")
    ap.add_argument("--block", type=int, default=5); ap.add_argument("--snap", default="")
    ap.add_argument("--diff-param", type=float, default=1.5)
    ap.add_argument("--smoothing", default="diffusion", help="diffusion | spring | linelast | radial | off")
    ap.add_argument("--no-frame", action="store_true", help="debug: no rotating frame")
    ap.add_argument("--volume-morph", action="store_true", help="also hook flap_morph_vol on the fluid cell zone (use --smoothing off)")
    ap.add_argument("--udf", default="",help="flap-morph UDF source (case2_udf.py); replaces the rigid-body flap")
    ap.add_argument("--time-scheme", default="unsteady-2nd-order",
                    help="solution.methods.transient_formulation; bounded 2nd order is refused with dynamic mesh")
    a = ap.parse_args()
    a.profile = os.path.abspath(a.profile); a.base = os.path.abspath(a.base)   # Fluent runs in the run folder
    if a.udf:
        a.udf = os.path.abspath(a.udf)
    t0 = time.time(); ok = False
    c = Case2(a)
    try:
        c.setup(); c.run(); ok = True
    except Exception:  # noqa: BLE001
        log("FATAL\n" + traceback.format_exc())
    finally:
        json.dump(dict(run=a.run, profile=a.profile, steps=a.steps, inner=a.inner, dt=a.dt, base=a.base, ok=ok,
                       wall_min=(time.time() - t0) / 60, smoothing=a.smoothing, udf=a.udf, volume_morph=a.volume_morph,
                       time_scheme=a.time_scheme,
                       method=("dynamic mesh: user-defined morph (UDF flap_morph on flap/cove/flap_ends/blade_te"
                               + (" + flap_morph_vol on the fluid zone, explicit volume morph" if a.volume_morph else "")
                               + ") about the R3 hinge axis, smoothing %s" % a.smoothing) if a.udf else
                       "dynamic mesh: rigid-body flap about the R3 hinge axis, smoothing %s" % a.smoothing),
                  open(os.path.join(c.d, "run.json"), "w"), indent=1)
        c.s.exit()
    log("%s finished, ok=%s" % (a.run, ok))


if __name__ == "__main__":
    main()
