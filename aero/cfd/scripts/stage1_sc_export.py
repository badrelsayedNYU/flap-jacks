# Python Script, API Version = V251
# Stage 1: SpaceClaim batch script. Opens an R3 STEP (read-only), and for every design body writes
#  - name, parent component path, bounding box (mm) -> <out>_bodies.csv
#  - every cylindrical / conical / planar face: axis origin+direction, radius -> <out>_faces.csv
#  - a triangle tessellation of selected bodies (blade shells, flap, hinge pin, pitch shaft, hub)
#    as ASCII "body,x,y,z" vertex lists and facet index lists -> <out>_tess\<body>.txt
# Nothing is modified or saved back to the STEP.
# Run: SpaceClaim.exe /RunScript="stage1_sc_export.py" /ScriptAPI=251 /Headless=True /Splash=False
#      /Welcome=False /ExitAfterScript=True   with env FJ_STEP, FJ_OUT
import os

STEP = os.environ.get("FJ_STEP", r"C:\FlapJacks_CFD\inputs\Single_blade_D131_drive_R3.step")
OUT = os.environ.get("FJ_OUT", r"C:\FlapJacks_CFD\geometry\r3_single")
KEEP = ["Shell_segment", "ATEF", "Headed_hinge_pin", "Pitch_Shaft", "Hub_Front", "Hub_Rear",
        "Precone_Wedge", "Root_Carrier", "CF_spar"]

log = open(OUT + "_sc_log.txt", "w")


def L(msg):
    log.write(str(msg) + "\n")
    log.flush()


try:
    DocumentOpen.Execute(STEP)
    L("opened " + STEP)
    root = GetRootPart()
    bodies = []

    def walk(part, path, trans):
        for b in part.Bodies:
            bodies.append((path, b, trans))
        for c in part.Components:
            nm = c.Name
            try:
                if not nm:
                    nm = c.Template.Name
                elif c.Template.Name and c.Template.Name != nm:
                    nm = nm + "|" + c.Template.Name
            except Exception:
                pass
            walk(c.Template, path + "/" + nm, trans * c.Placement)

    walk(root, "root", Matrix.Identity)
    L("bodies %d" % len(bodies))
    fb = open(OUT + "_bodies.csv", "w")
    fb.write("idx,path,body,xmin,ymin,zmin,xmax,ymax,zmax\n")
    ff = open(OUT + "_faces.csv", "w")
    ff.write("idx,path,body,face,kind,ox,oy,oz,dx,dy,dz,radius,area\n")
    tdir = OUT + "_tess"
    if not os.path.isdir(tdir):
        os.makedirs(tdir)
    for i, (path, b, T) in enumerate(bodies):
        shp = b.Shape
        try:
            bb = shp.GetBoundingBox(T)
            mn, mx = bb.MinCorner, bb.MaxCorner
            fb.write("%d,%s,%s,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n" % (
                i, path, b.Name, mn.X * 1e3, mn.Y * 1e3, mn.Z * 1e3, mx.X * 1e3, mx.Y * 1e3, mx.Z * 1e3))
        except Exception as e:
            L("bbox fail %s %s" % (path, e))
        for j, f in enumerate(shp.Faces):
            g = f.Geometry
            kind = g.GetType().Name
            ox = oy = oz = dx = dy = dz = rad = 0.0
            try:
                if kind in ("Cylinder", "Cone"):
                    ax = g.Axis
                    o = T * ax.Origin
                    d = T * ax.Direction
                    ox, oy, oz = o.X * 1e3, o.Y * 1e3, o.Z * 1e3
                    dx, dy, dz = d.X, d.Y, d.Z
                    rad = g.Radius * 1e3
                elif kind == "Plane":
                    fr = g.Frame
                    o = T * fr.Origin
                    d = T * fr.DirZ
                    ox, oy, oz = o.X * 1e3, o.Y * 1e3, o.Z * 1e3
                    dx, dy, dz = d.X, d.Y, d.Z
            except Exception as e:
                L("face geom fail %s %s" % (b.Name, e))
            ff.write("%d,%s,%s,%d,%s,%.6f,%.6f,%.6f,%.8f,%.8f,%.8f,%.6f,%.6f\n" % (
                i, path, b.Name, j, kind, ox, oy, oz, dx, dy, dz, rad, f.Area * 1e6))
        if any(k in path or k in b.Name for k in KEEP):
            try:
                tess = None
                errs = []
                TessellationOptions = None
                for ns in ("SpaceClaim.Api.V251.Modeler", "SpaceClaim.Api.V251", "SpaceClaim.Api.V23.Modeler"):
                    try:
                        mod = __import__(ns, fromlist=["TessellationOptions"])
                        TessellationOptions = getattr(mod, "TessellationOptions")
                        break
                    except Exception as e3:
                        errs.append(ns + ": " + str(e3))
                for attempt in range(4):
                    try:
                        if attempt == 0:
                            tess = shp.GetTessellation(shp.Faces, TessellationOptions(0.00002, 0.08))
                        elif attempt == 1:
                            tess = shp.GetTessellation(None, TessellationOptions(0.00002, 0.08))
                        elif attempt == 2:
                            tess = shp.GetTessellation(shp.Faces)
                        else:
                            tess = shp.GetTessellation()
                        break
                    except Exception as e2:
                        errs.append(str(e2))
                if tess is None:
                    raise Exception(" || ".join(errs) + " || methods: " + ", ".join(
                        [m for m in dir(shp) if "Tess" in m]))
                fname = os.path.join(tdir, "%03d_%s.txt" % (i, (path.split("/")[-1] + "_" + b.Name).replace(" ", "_").replace(":", "_")))
                ft = open(fname, "w")
                for kv in tess:
                    ftess = kv.Value if hasattr(kv, "Value") else kv[1]
                    ft.write("F %d %d\n" % (ftess.Vertices.Count, ftess.Facets.Count))
                    for v in ftess.Vertices:
                        p = T * v.Position
                        ft.write("%.6f %.6f %.6f\n" % (p.X * 1e3, p.Y * 1e3, p.Z * 1e3))
                    for fc in ftess.Facets:
                        ft.write("%d %d %d\n" % (fc.Vertex0, fc.Vertex1, fc.Vertex2))
                ft.close()
            except Exception as e:
                L("tess fail %s %s" % (b.Name, e))
    fb.close()
    ff.close()
    L("done")
except Exception as e:
    import traceback
    L("FATAL " + traceback.format_exc())
log.close()
