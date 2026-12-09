"""Case 5: read the mesh in a fresh session, check it, and dump the settings state of the zones
we will set (to pin down PyFluent 0.45 / Fluent 2026 R1 settings names). Then a 5-iteration
smoke solve and a test ASCII export on a plane. Throwaway: writes only into case5\\logs."""
import json
import traceback
import ansys.fluent.core as pyfluent

D = r"C:\FlapJacks_CFD\case5"
s = pyfluent.launch_fluent(mode="solver", dimension=3, precision="double", processor_count=4,
                           ui_mode="no_gui", cwd=D)
s.transcript.start(rf"{D}\logs\probe_api.trn")
s.settings.file.read_case(file_name=rf"{D}\mesh\c5_3x3.msh")
s.tui.mesh.check()
out = {}


def tryit(key, fn):
    try:
        out[key] = fn()
    except Exception:  # noqa: BLE001
        out[key] = "ERROR " + traceback.format_exc()


tryit("viscous_before", lambda: s.settings.setup.models.viscous.get_state())
s.settings.setup.models.viscous.model = "k-omega"
tryit("komega_sst", lambda: setattr(s.settings.setup.models.viscous, "k_omega_model", "sst"))
bc = s.settings.setup.boundary_conditions
tryit("vi", lambda: bc.velocity_inlet["fan_1"].get_state())
tryit("po", lambda: bc.pressure_outlet["outlet"].get_state())
tryit("pi", lambda: bc.pressure_inlet["entrain_back"].get_state())
tryit("wall", lambda: bc.wall["floor"].get_state())
tryit("cz", lambda: s.settings.setup.cell_zone_conditions.fluid["straightener"].get_state())
tryit("viscous", lambda: s.settings.setup.models.viscous.get_state())
tryit("methods", lambda: s.settings.solution.methods.get_state())
tryit("surfaces_children", lambda: list(s.settings.results.surfaces.child_names))
tryit("plane_make", lambda: s.settings.results.surfaces.plane_surface.create(name="p_test"))
tryit("plane_state", lambda: s.settings.results.surfaces.plane_surface["p_test"].get_state())
tryit("iso_make", lambda: s.settings.results.surfaces.iso_surface.create(name="iso_test"))
tryit("iso_state", lambda: s.settings.results.surfaces.iso_surface["iso_test"].get_state())
tryit("report_defs_children", lambda: list(s.settings.solution.report_definitions.child_names))
tryit("monitor_children", lambda: list(s.settings.solution.monitor.child_names))
tryit("init", lambda: s.settings.solution.initialization.hybrid_initialize())
tryit("iter", lambda: s.settings.solution.run_calculation.iterate(iter_count=5))
tryit("export", lambda: s.settings.file.export.ascii(file_name=rf"{D}\logs\probe_export.csv",
                                                     surface_name_list=["fan_5"], delimiter="comma",
                                                     quantities=["x-velocity", "turb-kinetic-energy"],
                                                     location="cell-center"))
tryit("awa", lambda: s.settings.results.report.surface_integrals.area_weighted_avg(
    surface_names=["fan_5"], report_of="total-pressure"))
with open(rf"{D}\logs\probe_api.json", "w") as f:
    json.dump(out, f, indent=1, default=str)
s.transcript.stop()
s.exit()
print("probe done")
