r"""Finish a case1_volume_mesh.py job whose watcher was stopped before Fluent Meshing finished
(M2, 5 Dec: the 150-min watcher limit was about to kill a mesh that was still smoothing).

Waits until the Fluent processes have exited, then writes the same status/meta files the watcher would have.
Usage: python case1_vmesh_finish.py --surf case1\mesh\surf_M2_d0.msh --name M2_d0 --vgrowth 1.25
"""
import argparse
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import case1_volume_mesh as vm  # noqa: E402
import json, re  # noqa: E401,E402


def fluent_running():
    out = subprocess.run(["tasklist", "/FI", "IMAGENAME eq fl_mpi2610.exe"], capture_output=True, text=True).stdout
    return "fl_mpi2610" in out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--surf", required=True); ap.add_argument("--name", required=True)
    ap.add_argument("--first", type=float, default=8e-6); ap.add_argument("--layers", type=int, default=15)
    ap.add_argument("--rate", type=float, default=1.2); ap.add_argument("--fill", default="poly")
    ap.add_argument("--vgrowth", type=float, default=1.35); ap.add_argument("--max-len", type=float, default=0.3)
    ap.add_argument("--t0", type=float, default=None, help="job start (epoch s) for wall time")
    a = ap.parse_args()
    while fluent_running():
        time.sleep(30)
    time.sleep(10)
    surf = a.surf if os.path.isabs(a.surf) else os.path.join(vm.ROOT, a.surf)
    out = os.path.join(vm.OUTD, a.name + ".msh")
    trn = os.path.join(vm.LOGD, "vmesh_%s.trn" % a.name)
    txt = open(trn, errors="replace").read() if os.path.exists(trn) else ""
    status = dict(name=a.name, surf=surf, ok=False, cells=0, fill=a.fill, first=a.first, layers=a.layers, rate=a.rate,
                  vgrowth=a.vgrowth, max_len=a.max_len, finished_by="case1_vmesh_finish.py")
    if a.t0:
        status["wall_min"] = round((time.time() - a.t0) / 60, 1)
    for key, pat in (("min_orth_quality", r"Minimum Orthogonal Quality\s*=\s*([0-9.eE+-]+)"),
                     ("max_skewness", r"[Mm]aximum [Ss]kewness\s*=\s*([0-9.eE+-]+)")):
        m = re.findall(pat, txt)
        if m:
            status[key] = float(m[-1])
    status["journal_errors"] = re.findall(r"Error: (.*)", txt)[:10]
    pc = re.findall(r"(\d+) prism poly cells created", txt); qc = re.findall(r"(\d+) poly cells created", txt)
    est = (int(pc[-1]) if pc else 0) + (int(qc[-1]) if qc else 0)
    f = out if os.path.exists(out) else (out + ".h5" if os.path.exists(out + ".h5") else None)
    status["file"] = f
    status["transcript_closed"] = "Transcript Stop Time" in txt
    if f:
        status["cells"] = est
        status["ok"] = 1000 < est < vm.CAP
    meta_src = surf[:-4] + "_meta.json"
    if os.path.exists(meta_src):
        meta = json.load(open(meta_src))
        meta.update(cells=status["cells"], fill=a.fill, vgrowth=a.vgrowth, max_len=a.max_len, prism_first_m=a.first,
                    prism_layers=a.layers, prism_rate=a.rate, surf=surf, prism_zones=vm.PRISM_ZONES)
        json.dump(meta, open(os.path.join(vm.OUTD, a.name + "_meta.json"), "w"), indent=1)
    json.dump(status, open(os.path.join(vm.LOGD, "vmesh_%s_status.json" % a.name), "w"), indent=1)
    print(json.dumps(status, indent=1))


if __name__ == "__main__":
    main()
