r"""Case 1 volume mesh with Fluent Meshing 2026 R1 in batch (journal), using the prompt sequence found by the
journal probes (case1\logs\jou_probe*.trn):

  read boundary mesh -> mesh object "fluid" over all face zones -> volumetric regions -> blade-interior region
  set to dead -> scoped prisms (uniform, first height, layers, rate) on the blade surfaces (not the blunt TE
  face or the end caps) -> auto-mesh: grow scoped prisms, pyramids, poly fill, merge -> check -> write.

Usage: python case1_volume_mesh.py --surf case1\mesh\surf_M1_d0.msh --name M1_d0 [--first 8e-6 --layers 15
       --rate 1.2 --fill poly --timeout-min 150]
Output: data\case1\mesh\<name>.msh, <name>_meta.json; case1\jou\vmesh_<name>.jou; case1\logs\vmesh_<name>.trn,
        vmesh_<name>_status.json (ok, cells, quality). Exit 0 if a mesh with 1000 < cells < 1,048,576 was written.
"""
import argparse
import json
import os
import re
import subprocess
import time

ROOT = r"C:\FlapJacks_CFD"
LOGD = ROOT + r"\case1\logs"
JOUD = ROOT + r"\case1\jou"
OUTD = ROOT + r"\data\case1\mesh"
FLUENT = r"D:\ANSYS Inc\ANSYS Student\v261\fluent\ntbin\win64\fluent.exe"
CAP = 1048576
ALL = "periodic_a periodic_b hub_slip hub_wall outer inlet outlet blade_main blade_te flap_ends flap cove root tip"
PRISM_ZONES = "blade_main flap cove flap_ends"


def fwd(p):
    return p.replace("\\", "/")


def journal(surf, out, trn, a):
    return "\n".join([
        '/file/start-transcript "%s"' % fwd(trn),
        '/file/read-mesh "%s"' % fwd(surf),
        "/objects/create", "fluid", "fluid", "1", "(%s)" % ALL, "()", "mesh", "yes",
        "/objects/volumetric-regions/compute", "fluid", "",
        "/objects/volumetric-regions/list", "fluid", "(*)",
        "/objects/volumetric-regions/change-type", "fluid", "(fluid:1)", "dead",
        "/mesh/scoped-prisms/growth-options", "no", "0.5", "5000", "skewness", "0.99",
        "/mesh/scoped-prisms/create", "blade_bl", "uniform", "%g" % a.first, "%d" % a.layers, "%g" % a.rate,
        "fluid", "fluid-regions", "selected-face-zones", '"%s"' % PRISM_ZONES,
        "/mesh/scoped-prisms/list",
        "/mesh/tet/controls/cell-sizing", "geometric", "%g" % a.vgrowth,
        "/mesh/tet/controls/max-cell-length", "%g" % a.max_len,
        "/mesh/tet/controls/use-max-cell-size?", "yes",
        "/mesh/auto-mesh", "fluid", "no", "scoped", "pyramids", a.fill, "yes",
        # negative-volume poly cells near the hub (M2, 5 Dec: 11 cells, fatal in the solver): repair before writing
        "/mesh/modify/repair-negative-volume-cells", "(*)", "50", "120", "yes", "3",
        "/mesh/modify/repair-negative-volume-cells", "(*)", "100", "150", "no", "3",
        '/file/write-mesh "%s"' % fwd(out),
        "/mesh/check-mesh",
        "/file/stop-transcript",
        "/exit", "yes", ""])


def count_cells(msh):
    n = 0
    with open(msh, "r", errors="replace") as f:
        for i, line in enumerate(f):
            m = re.match(r"\s*\(12\s+\(0\s+([0-9a-fA-F]+)\s+([0-9a-fA-F]+)", line)
            if m:
                return int(m.group(2), 16) - int(m.group(1), 16) + 1
            if i > 2000000:
                break
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--surf", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--first", type=float, default=8e-6)
    ap.add_argument("--layers", type=int, default=15)
    ap.add_argument("--rate", type=float, default=1.2)
    ap.add_argument("--fill", default="poly")
    ap.add_argument("--vgrowth", type=float, default=1.35, help="tet volume growth (Fluent default 1.6)")
    ap.add_argument("--max-len", type=float, default=0.3, help="max cell length, m")
    ap.add_argument("--timeout-min", type=float, default=150)
    a = ap.parse_args()
    for d in (LOGD, JOUD, OUTD):
        os.makedirs(d, exist_ok=True)
    surf = a.surf if os.path.isabs(a.surf) else os.path.join(ROOT, a.surf)
    out = os.path.join(OUTD, a.name + ".msh")
    trn = os.path.join(LOGD, "vmesh_%s.trn" % a.name)
    jou = os.path.join(JOUD, "vmesh_%s.jou" % a.name)
    for p in (out, out + ".h5", trn):
        if os.path.exists(p):
            os.remove(p)
    open(jou, "w", newline="\r\n").write(journal(surf, out, trn, a))
    t0 = time.time()
    status = dict(name=a.name, surf=surf, ok=False, cells=0, fill=a.fill, first=a.first, layers=a.layers, rate=a.rate,
                  vgrowth=a.vgrowth, max_len=a.max_len)
    proc = subprocess.Popen([FLUENT, "3ddp", "-meshing", "-g", "-t4", "-hidden", "-i", jou], cwd=JOUD)
    # fluent.exe hands off to the solver processes; wait for the transcript to close (or time out)
    done = False
    while time.time() - t0 < a.timeout_min * 60:
        time.sleep(20)
        if os.path.exists(trn):
            txt = open(trn, errors="replace").read()
            if "Transcript Stop Time" in txt:
                done = True
                break
            if "Halting due to end of file" in txt:
                break
    status["wall_min"] = round((time.time() - t0) / 60, 1)
    if not done:
        status["error"] = "timeout or journal error; see %s" % trn
        subprocess.run(["taskkill", "/F", "/IM", "fl_mpi2610.exe"], capture_output=True)
        subprocess.run(["taskkill", "/F", "/IM", "fl2610.exe"], capture_output=True)
        subprocess.run(["taskkill", "/F", "/IM", "cx2610.exe"], capture_output=True)
    txt = open(trn, errors="replace").read() if os.path.exists(trn) else ""
    for key, pat in (("min_orth_quality", r"Minimum Orthogonal Quality\s*=\s*([0-9.eE+-]+)"),
                     ("max_skewness", r"[Mm]aximum [Ss]kewness\s*=\s*([0-9.eE+-]+)"),
                     ("max_aspect_ratio", r"Maximum Aspect Ratio\s*=\s*([0-9.eE+-]+)")):
        m = re.findall(pat, txt)
        if m:
            status[key] = float(m[-1])
    status["journal_errors"] = re.findall(r"Error: (.*)", txt)[:10]
    # cell count: from the poly conversion summary in the transcript (prism poly + poly cells); ASCII file if any
    pc = re.findall(r"(\d+) prism poly cells created", txt); qc = re.findall(r"(\d+) poly cells created", txt)
    est = (int(pc[-1]) if pc else 0) + (int(qc[-1]) if qc else 0)
    f = out if os.path.exists(out) else (out + ".h5" if os.path.exists(out + ".h5") else None)
    status["file"] = f
    if f:
        status["cells"] = count_cells(f) if f.endswith(".msh") else 0
        if not status["cells"]:
            status["cells"] = est
        status["ok"] = 1000 < status["cells"] < CAP
    meta_src = surf[:-4] + "_meta.json"
    if os.path.exists(meta_src):
        meta = json.load(open(meta_src))
        meta.update(cells=status["cells"], fill=a.fill, vgrowth=a.vgrowth, max_len=a.max_len, prism_first_m=a.first, prism_layers=a.layers,
                    prism_rate=a.rate, surf=surf, prism_zones=PRISM_ZONES)
        json.dump(meta, open(os.path.join(OUTD, a.name + "_meta.json"), "w"), indent=1)
    json.dump(status, open(os.path.join(LOGD, "vmesh_%s_status.json" % a.name), "w"), indent=1)
    print(json.dumps(status, indent=1))
    raise SystemExit(0 if status["ok"] else 2)


if __name__ == "__main__":
    main()
