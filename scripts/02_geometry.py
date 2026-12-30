"""Step 2: 3D intervals, local DEM, strata surfaces and pinch-out boundaries (true elevations)."""
import json, numpy as np, pandas as pd, rasterio, ezdxf
from collections import Counter
from rasterio.warp import reproject, Resampling
from rasterio.transform import from_origin
from scipy.spatial import Delaunay, ConvexHull
from config import *
from geom import *

ids = {"Location ID": str}
loc = pd.read_csv(CSV / "Location Details.csv", dtype=ids)
fgd = pd.read_csv(CSV / "Field Geological Descriptions.csv", dtype=ids)
src = pd.read_csv(CSV / "collar_rl_qc.csv", dtype=ids)[["Location ID", "Source_ID"]]
loc = loc.merge(src)
m = fgd.merge(loc, on="Location ID")
m["Z_top"], m["Z_base"] = m["Ground Level"] - m["Depth Top"], m["Ground Level"] - m["Depth Base"]
m = m.rename(columns={"Easting": "X", "Northing": "Y"})   # vertical holes: X,Y constant with depth
m[["Location ID", "Geology Code", "X", "Y", "Z_top", "Z_base", "Depth Top", "Depth Base", "Source_ID"]].round(3).to_csv(CSV / "borehole_3d_intervals.csv", index=False)

# --- Local DEM -----------------------------------------------------------
e = loc[loc.Source_ID == MODEL_SOURCE_ID].drop_duplicates(["Easting", "Northing"]).reset_index(drop=True)
xy, gl = e[["Easting", "Northing"]].to_numpy(float), e["Ground Level"].to_numpy(float)
lo, hi = xy.min(0) - DEM_BUFFER, xy.max(0) + DEM_BUFFER
nx, ny = (np.ceil((hi - lo) / DEM_CELL) + 1).astype(int)
tr = from_origin(lo[0], lo[1] + ny * DEM_CELL, DEM_CELL, DEM_CELL); g = np.full((ny, nx), np.nan, "f4")
with rasterio.open(DEM) as s:
    reproject(rasterio.band(s, 1), g, dst_transform=tr, dst_crs=EPSG, resampling=Resampling.bilinear, dst_nodata=np.nan)
assert not np.isnan(g).any()
gx = tr.c + (np.arange(nx) + .5) * DEM_CELL; gy = tr.f - (np.arange(ny) + .5) * DEM_CELL
SURF.mkdir(exist_ok=True)
np.savez(SURF / "local_dem.npz", x=gx, y=gy, z=g)
pd.DataFrame({"E": np.tile(gx, ny), "N": np.repeat(gy, nx), "Z": g.ravel()}).round(2).to_csv(SURF / "DEM_ElkIsland_500m.xyz", index=False, header=False)

# --- Strata --------------------------------------------------------------
tris = Delaunay(xy).simplices
L = np.max([np.linalg.norm(xy[tris[:, k]] - xy[tris[:, (k + 1) % 3]], axis=1) for k in range(3)], axis=0)
tris = tris[L <= MAX_EDGE]
runs = pd.read_csv(CSV / "merged_runs.csv", dtype=ids)
runs["th"] = runs["Depth Base"] - runs["Depth Top"]
runs = runs[runs["Location ID"].isin(e["Location ID"])]
thick = runs.sort_values(["th", "Depth Top"], ascending=[False, True]).drop_duplicates(["Location ID", "Geology Code"])

# Clay and sand go above or below the hole's till. Holes without till count as below, the commoner case.
dep = {k: thick.pivot(index="Location ID", columns="Geology Code", values=k).reindex(e["Location ID"]) for k in ("Depth Top", "Depth Base")}
def horizon(h, k):
    code, _, side = h.partition("_"); d = dep[k][code].to_numpy(float)
    if not side: return d
    up = dep["Depth Top"][code].to_numpy(float) < dep["Depth Top"]["TILL"].to_numpy(float)
    return np.where(up == (side == "UPPER"), d, np.nan)
skipped = [c for c in COLORS if c != "NO_DATA" and thick["Geology Code"].eq(c).sum() >= MIN_HOLES and c not in {h.split("_")[0] for h in COLUMN}]
assert not skipped, f"Add to COLUMN in config.py: {skipped}"
top, base = (np.array([horizon(h, k) for h in COLUMN]) for k in ("Depth Top", "Depth Base"))
pts, faces, ZT, ZB, cut = stack_mesh(xy, gl, top, base, tris)
pd.DataFrame([(e["Location ID"][j], COLUMN[u], base[u, j] - top[u, j], cut[u, j]) for u, j in zip(*np.nonzero(cut > .01))],
             columns=["Location ID", "Horizon", "Logged_m", "Clipped_m"]).round(2).to_csv(SURF / "clipped_at_holes.csv", index=False)
meta, meshes = [], {}
bd = ezdxf.new("R2013"); bd.units = 6; ms = bd.modelspace()
hull = xy[ConvexHull(xy).vertices]; c0 = hull.mean(0); hide = hull + (hull - c0) / np.linalg.norm(hull - c0, axis=1)[:, None] * 500
for u, code in enumerate(COLUMN):
    dt, db = top[u], base[u]; n = int((~np.isnan(dt)).sum())
    V, F = unit_mesh(pts, faces, ZT[u], ZB[u]); P, S = closed_solid(V, F)
    vol = volume(P, S)
    if vol <= 0 or not is_closed(S): raise SystemExit(f"{code}: solid is not watertight")
    fd = e["Final Depth"].to_numpy(float)
    absent = np.isnan(dt); short = absent & (fd < np.nanmedian(dt)); unproven = ~absent & (db >= fd - .05)
    meshes[code] = (V, F)
    area = sum(abs(np.linalg.det([V[b, :2] - V[a, :2], V[c, :2] - V[a, :2]])) / 2 for a, b, c in F) / 1e6
    meta.append(dict(Code=code, Holes=n, Triangles=len(F), Area_km2=area, Volume_Mm3=vol / 1e6, Mean_thickness=vol / 1e6 / area,
                     Base_not_reached=int(unproven.sum()), Absent_but_hole_short=int(short.sum())))
    for face, k in (("Top", 2), ("Base", 3)):
        d = ezdxf.new("R2013"); d.units = 6; d.layers.add(f"{code}_{face}", true_color=ezdxf.colors.rgb2int(hcolor(code)))
        for f in F: d.modelspace().add_3dface([tuple(V[i, [0, 1, k]]) for i in (*f, f[2])], dxfattribs={"layer": f"{code}_{face}"})
        d.saveas(SURF / f"{code}_{face}.dxf")
    for face, k in (("Top", 2), ("Base", 3)):
        lay = f"PINCH_{code}_{face}"; bd.layers.add(lay, true_color=ezdxf.colors.rgb2int(hcolor(code)))
        for q in loops(boundary_edges(F)): ms.add_polyline3d([tuple(V[i, [0, 1, k]]) for i in q], close=True, dxfattribs={"layer": lay})
bd.layers.add("SITE_HIDE_BOUNDARY", color=1); ms.add_polyline3d([(*p, 0) for p in hide], close=True, dxfattribs={"layer": "SITE_HIDE_BOUNDARY"})
bd.saveas(SURF / "pinchout_boundaries.dxf")
np.savez(SURF / "strata_meshes.npz", hide=hide, xy=xy, all_xy=pts, all_F=faces, **{f"{c}_V": v for c, (v, _) in meshes.items()}, **{f"{c}_F": f for c, (_, f) in meshes.items()})
md = pd.DataFrame(meta).round(2); md.to_csv(SURF / "surface_summary.csv", index=False)

# --- Independent check on a 100 m grid: units must not share space ---------
from matplotlib.tri import Triangulation, LinearTriInterpolator
X, Y = np.meshgrid(np.arange(lo[0], hi[0], 100), np.arange(lo[1], hi[1], 100)); Z = {}
for c, (V, F) in meshes.items():
    tt = Triangulation(V[:, 0] - lo[0], V[:, 1] - lo[1], F)
    Z[c] = [np.ma.filled(LinearTriInterpolator(tt, V[:, k])(X - lo[0], Y - lo[1]), np.nan) for k in (2, 3)]
cr = []
for i, a in enumerate(meshes):
    for b in list(meshes)[i + 1:]:
        both = ~np.isnan(Z[a][0]) & ~np.isnan(Z[b][0]); ov = np.minimum(Z[a][0], Z[b][0]) - np.maximum(Z[a][1], Z[b][1])
        cr.append((a, b, both.sum() / 100, (both & (ov > .1)).sum() / 100))
cr = pd.DataFrame(cr, columns=["A", "B", "Shared_km2", "Overlap_km2"]); cr.to_csv(SURF / "surface_overlap_check.csv", index=False)
assert cr.Overlap_km2.sum() == 0, cr[cr.Overlap_km2 > 0]
print(len(xy), "model collars,", len(tris), "triangles; DEM", g.shape, g.min(), g.max()); print(md.to_string()); print("overlap: none; clipped at holes:"); print(pd.read_csv(SURF / "clipped_at_holes.csv").to_string())
