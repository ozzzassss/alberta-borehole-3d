"""Step 3: layered 3D DXF. Usage: python 03_build_dxf.py [vertical_exaggeration]"""
import sys, numpy as np, pandas as pd, ezdxf
from ezdxf.acis import api as acis
from ezdxf.render import MeshBuilder, forms
from ezdxf.colors import rgb2int
from matplotlib.tri import Triangulation, LinearTriInterpolator
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from config import *
from geom import closed_solid, boundary_edges, loops

ve = float(sys.argv[1]) if len(sys.argv) > 1 else VE
ids = {"Location ID": str}
loc = pd.read_csv(CSV / "Location Details.csv", dtype=ids)
qc = pd.read_csv(CSV / "collar_rl_qc.csv", dtype=ids); loc["Source_ID"] = qc.Source_ID
runs = pd.read_csv(CSV / "merged_runs.csv", dtype=ids).merge(loc, on="Location ID")
dem, sm = np.load(SURF / "local_dem.npz"), np.load(SURF / "strata_meshes.npz")
codes = [c for c in COLUMN if f"{c}_V" in sm]
doc = ezdxf.new("R2013", setup=True); doc.units = 6; ms = doc.modelspace()

def layer(name, rgb=None, transparency=0.0):
    if name not in doc.layers:      # colour 7 prints black on paper and shows white on screen
        doc.layers.add(name, color=7, true_color=rgb2int(rgb) if rgb and min(rgb) < 255 else None).transparency = transparency
    return {"layer": name}

def solid3d(P, T, attribs):
    mb = MeshBuilder(); mb.vertices = [ezdxf.math.Vec3(p) for p in P]; mb.faces = [tuple(t) for t in T]
    acis.export_dxf(ms.add_3dsolid(dxfattribs=attribs), [acis.body_from_mesh(mb)])

def text(s, p, h, a):
    ms.add_text(s, height=h, dxfattribs=a).set_placement(p)

# 01 ground
x, y, z = dem["x"], dem["y"], dem["z"]; nx, ny = len(x), len(y)
mb = MeshBuilder(); mb.vertices = [ezdxf.math.Vec3(x[i], y[j], z[j, i] * ve) for j in range(ny) for i in range(nx)]
for j in range(ny - 1):
    for i in range(nx - 1):
        a = j * nx + i; mb.faces += [(a, a + nx, a + nx + 1), (a, a + nx + 1, a + 1)]
mb.render_mesh(ms, dxfattribs=layer("01_DEM_SURFACE", (120, 150, 100), 0.6))
cs = plt.contour(x, y, z, levels=np.arange(np.floor(z.min() / CONTOUR) * CONTOUR, z.max(), CONTOUR))
for lv, segs in zip(cs.levels, cs.allsegs):
    for s in segs:
        if len(s) > 1: ms.add_lwpolyline(s, dxfattribs=layer("01_DEM_CONTOURS", (150, 130, 90)) | {"elevation": lv * ve})

# 02 collars, 03 plan strips, 04 cylinders
for h in loc.itertuples():
    X, Y, G, D, name = h.Easting, h.Northing, h._5, h._6, h._1
    a = layer("02_BH_COLLARS", (255, 60, 60))
    ms.add_circle((X, Y, G * ve), CYL_RADIUS * 1.3, dxfattribs=a)
    text(f"{name}  RL {G:.1f}", (X + CYL_RADIUS * 1.5, Y, G * ve), 60, layer("02_BH_LABELS"))
    k = STRIP_VE * STRIP_SCALE; x0 = X + STRIP_OFFSET
    for r in runs[runs["Location ID"] == name].itertuples():
        c, t, b = r._2, r._3, r._4
        q = [(x0, Y - t * k), (x0 + STRIP_WIDTH, Y - t * k), (x0 + STRIP_WIDTH, Y - b * k), (x0, Y - b * k)]
        ha = ms.add_hatch(color=256, dxfattribs=layer(f"03_BH_PLAN_STRIPS_{c}", COLORS[c])); ha.paths.add_polyline_path(q, is_closed=True)
        cyl = forms.cylinder(CYL_SIDES, CYL_RADIUS, top_center=(0, 0, (b - t) * ve), caps=True).translate(X, Y, (G - b) * ve)
        acis.export_dxf(ms.add_3dsolid(dxfattribs=layer(f"04_BH_3D_CYLINDERS_{c}", COLORS[c])), [acis.body_from_mesh(cyl)])
    ms.add_lwpolyline([(x0, Y), (x0 + STRIP_WIDTH, Y), (x0 + STRIP_WIDTH, Y - D * k), (x0, Y - D * k)], close=True, dxfattribs=layer("03_BH_PLAN_STRIPS"))

# 05 surfaces, 06 boundaries, 08 solids
for c in codes:
    V, F = sm[f"{c}_V"], sm[f"{c}_F"]
    for face, k in (("TOP", 2), ("BASE", 3)):
        a = layer(f"05_STRATA_SURFACES_{c}_{face}", hcolor(c), 0.3)
        for f in F: ms.add_3dface([(V[i, 0], V[i, 1], V[i, k] * ve) for i in (*f, f[2])], dxfattribs=a)
        for q in loops(boundary_edges(F)):
            ms.add_polyline3d([(V[i, 0], V[i, 1], V[i, k] * ve) for i in q], close=True, dxfattribs=layer(f"06_PINCHOUT_BOUNDARIES_{c}_{face}", hcolor(c)))
    solid3d(*closed_solid(V, F, ve), layer(f"08_3D_STRATA_SOLIDS_{c}", hcolor(c)))
ms.add_lwpolyline(sm["hide"], close=True, dxfattribs=layer("06_PINCHOUT_BOUNDARIES_HIDE", (255, 0, 0)))

# 07 section: csv/section_line.csv (E,N per row) if present, else the straightest line of boreholes
elk = loc[loc.Source_ID == MODEL_SOURCE_ID].drop_duplicates(["Easting", "Northing"]); xy = elk[["Easting", "Northing"]].to_numpy(float)
user = CSV / "section_line.csv"
if user.exists():
    line = pd.read_csv(user, header=None).to_numpy(float)
else:
    best = (0, None)
    for th in np.radians(np.arange(0, 180, 3)):
        u, n = np.array([np.cos(th), np.sin(th)]), np.array([-np.sin(th), np.cos(th)]); d = xy @ n
        for c in d:
            s = np.flatnonzero(abs(d - c) < 500); s = s[np.argsort(xy[s] @ u)]
            keep = [s[0]]
            for i in s[1:]:
                if (xy[i] - xy[keep[-1]]) @ u > 400: keep.append(i)
            if len(keep) > best[0]: best = (len(keep), xy[keep])
    line = best[1]
    if line[0, 0] > line[-1, 0]: line = line[::-1]
seg = np.linalg.norm(np.diff(line, axis=0), axis=1); ch = np.r_[0, seg.cumsum()]
s = np.unique(np.r_[np.arange(0, ch[-1], 50), ch]); px, py = np.interp(s, ch, line[:, 0]), np.interp(s, ch, line[:, 1])
O = xy.min(0)
def sample(V, F, k): return np.ma.filled(LinearTriInterpolator(Triangulation(V[:, 0] - O[0], V[:, 1] - O[1], F), V[:, k])(px - O[0], py - O[1]), np.nan)
prof = {c: (sample(sm[f"{c}_V"], sm[f"{c}_F"], 2), sample(sm[f"{c}_V"], sm[f"{c}_F"], 3)) for c in codes}
from scipy.interpolate import RegularGridInterpolator
ground = RegularGridInterpolator((y[::-1], x), z[::-1])(np.c_[py, px])
proj = []                                       # boreholes within the buffer
for h in elk.itertuples():
    p = np.array([h.Easting, h.Northing], float); bst = None
    for i in range(len(seg)):
        u = (line[i + 1] - line[i]) / seg[i]; t = np.clip((p - line[i]) @ u, 0, seg[i]); off = np.linalg.norm(p - line[i] - t * u)
        if bst is None or off < bst[0]: bst = (off, ch[i] + t)
    if bst[0] <= SECTION_BUFFER: proj.append((h._1, bst[1], bst[0], h._5, h._6))
lows = [np.nanmin(b) for _, b in prof.values() if not np.isnan(b).all()] + [g - d for *_, g, d in proj]
datum = np.floor(min(lows) / 10) * 10 - 10; top = np.ceil(max(ground.max(), max(g for *_, g, _ in proj)) / 10) * 10 + 10
ox, oy = x.max() + 4000, y.min(); S = lambda a, r: (ox + a, oy + (r - datum) * SECTION_VE); A = layer("07_SECTION_AA")
for c in sorted(prof, key=lambda c: -np.nansum(prof[c][0] - prof[c][1])):
    t, b = prof[c]; ok = ~np.isnan(t)
    for r in np.split(np.arange(len(s)), np.flatnonzero(np.diff(ok.astype(int))) + 1):
        if ok[r[0]] and len(r) > 1 and (t[r] - b[r]).max() > .01:
            ha = ms.add_hatch(color=256, dxfattribs=layer(f"07_SECTION_AA_{c}", hcolor(c), 0.25)); ha.paths.add_polyline_path([S(s[i], t[i]) for i in r] + [S(s[i], b[i]) for i in r[::-1]], is_closed=True)
ms.add_lwpolyline([S(a, g) for a, g in zip(s, ground)], dxfattribs=layer("07_SECTION_AA_GROUND", (60, 160, 60)))
ms.add_lwpolyline([S(0, datum), S(ch[-1], datum), S(ch[-1], top), S(0, top)], close=True, dxfattribs=A)
for r in np.arange(datum, top + 1, 10): text(f"{r:.0f}", S(-900, r), 200, A); ms.add_line(S(-150, r), S(0, r), dxfattribs=A)
for a in np.arange(0, ch[-1], 2000): text(f"{a / 1000:.0f} km", (ox + a, oy - 400), 200, A)
for name, a, off, G, D in proj:
    for r in runs[runs["Location ID"] == name].itertuples():
        ha = ms.add_hatch(color=256, dxfattribs=layer(f"07_SECTION_AA_BH_{r._2}", COLORS[r._2])); ha.paths.add_polyline_path([S(a - 50, G - r._3), S(a + 50, G - r._3), S(a + 50, G - r._4), S(a - 50, G - r._4)], is_closed=True)
    ms.add_lwpolyline([S(a - 50, G), S(a + 50, G), S(a + 50, G - D), S(a - 50, G - D)], close=True, dxfattribs=A)
    ms.add_text(name, height=140, rotation=90, dxfattribs=A).set_placement(S(a + 60, G + 2))
text(f"SECTION A-A'   elevations in metres, vertical exaggeration {SECTION_VE}x", (ox, S(0, top)[1] + 300), 300, A)
ms.add_lwpolyline(line, dxfattribs=layer("07_SECTION_AA_LINE", (255, 0, 255)))
for t, p in (("A", line[0]), ("A'", line[-1])): text(t, p, 400, layer("07_SECTION_AA_LINE"))

# Layout "Three: Left" with legend
pl = doc.layout("Layout1"); doc.layouts.rename("Layout1", "Three_Left"); pl.page_setup(size=(841, 594), margins=(10, 10, 10, 10), units="mm")
names = [l.dxf.name for l in doc.layers]; pick = lambda *p: [n for n in names if n.startswith(p)]
cx, cy = xy.mean(0); w, h = np.ptp(x), np.ptp(y); cz = float(z.mean()) * ve; layer("VIEWPORTS")
v1 = pl.add_viewport((195, 310), (370, 500), (cx, cy), max(h, w * 500 / 370) * 0.98, dxfattribs={"layer": "VIEWPORTS"}); v1.frozen_layers = pick("04", "05", "08", "01_DEM_SURFACE")
sh = (top - datum) * SECTION_VE
v2 = pl.add_viewport((595, 440), (410, 240), (ox + ch[-1] / 2 - 300, oy + sh / 2 + 200), max(sh + 2000, (ch[-1] + 2500) * 240 / 410), dxfattribs={"layer": "VIEWPORTS"})
v3 = pl.add_viewport((595, 180), (410, 240), (0, 0), w * 0.78, dxfattribs={"layer": "VIEWPORTS"}); v3.frozen_layers = pick("03", "05", "06", "07", "02_BH_LABELS")
v3.dxf.view_direction_vector = (-1, -1.4, .9); v3.dxf.view_target_point = (cx, cy, cz); v3.dxf.render_mode = 4
v3.dxf.visual_style_handle = doc.rootdict["ACAD_VISUALSTYLE"]["Realistic"].dxf.handle
pt = lambda s, p, hh: pl.add_text(s, height=hh, dxfattribs={"layer": "VIEWPORTS"}).set_placement(p)
pt(f"Elk Island borehole model   NAD83 / Alberta 10TM (EPSG:3400)   3D vertical exaggeration {ve:g}x", (10, 565), 6)
pt("PLAN", (14, 551), 5); pt("SECTION A-A'", (394, 551), 5); pt("3D VIEW", (394, 291), 5)

def legend(pl):
    for i, c in enumerate(COLORS):
        X, Y = 14 + (i % 8) * 47, 38 - (i // 8) * 14
        pl.add_hatch(dxfattribs={"true_color": rgb2int(COLORS[c])}).paths.add_polyline_path([(X, Y), (X + 8, Y), (X + 8, Y + 6), (X, Y + 6)], is_closed=True)
        pl.add_text(c, height=3.5, dxfattribs={"layer": "VIEWPORTS"}).set_placement((X + 10, Y + 1))
legend(pl)
for name, src, title in (("3D_View", v3, f"3D strata solids and boreholes, vertical exaggeration {ve:g}x"), ("Section_AA", v2, f"Section A-A', vertical exaggeration {SECTION_VE}x")):
    p2 = doc.layouts.new(name); p2.page_setup(size=(841, 594), margins=(10, 10, 10, 10), units="mm")
    height = w * 0.72 if src is v3 else max(sh + 2000, (ch[-1] + 2500) * 490 / 800)
    v = p2.add_viewport((410, 310), (800, 490), src.dxf.view_center_point, height, dxfattribs={"layer": "VIEWPORTS"})
    for k in ("view_direction_vector", "view_target_point", "render_mode", "visual_style_handle"):
        if src.dxf.hasattr(k): v.dxf.set(k, src.dxf.get(k))
    v.frozen_layers = pick("01", "02_BH_LABELS", "03", "05", "06", "07") if src is v3 else []
    p2.add_text(title, height=7, dxfattribs={"layer": "VIEWPORTS"}).set_placement((10, 562)); legend(p2)
for l in doc.layouts:
    if l.name != "Model": l.dxf.plot_configuration_file = "DWG To PDF.pc3"; l.dxf.paper_size = "ISO_full_bleed_A1_(841.00_x_594.00_MM)"; l.dxf.shade_plot_resolution_level = 5; l.dxf.shade_plot_custom_dpi = 300
doc.set_modelspace_vport(max(h, w) * 1.1, (cx, cy)); CAD.mkdir(exist_ok=True)
aud = doc.audit(); assert not aud.has_errors, aud.errors[:3]
out = CAD / f"Borehole3D_Model_Stratigraphic_VE{ve:g}.dxf"; doc.saveas(out, fmt="bin")   # binary keeps it under 25 MB
np.savez(SURF / "section.npz", s=s, ground=ground, line=line, ch=ch, names=[p[0] for p in proj], pa=[p[1:] for p in proj], **{f"{c}_t": v[0] for c, v in prof.items()}, **{f"{c}_b": v[1] for c, v in prof.items()})
print(out.name, round(out.stat().st_size / 1e6, 1), "MB;", len(ms.query("3DSOLID")), "solids;", len(names), "layers; section", round(ch[-1] / 1000, 1), "km,", len(proj), "holes")
