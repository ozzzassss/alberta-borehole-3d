"""Step 1: raw AGS tables -> validated Geotechnical Modeler CSVs + QC tables."""
import numpy as np, pandas as pd, rasterio
from pyproj import Transformer
from config import *

rd = lambda f: pd.read_csv(IN / f, sep="\t", encoding="latin1", dtype={"Name": str, "Borehole_Name": str})
b, iv = rd("Boreholes.txt"), rd("Intervals.txt")
b["Name"], iv["Borehole_Name"] = b.Name.str.strip(), iv.Borehole_Name.str.strip()
fixes = []

# --- Collars -------------------------------------------------------------
x, y = Transformer.from_crs(4269, EPSG, always_xy=True).transform(b.Long_NAD83, b.Lat_NAD83)
shift = np.hypot(x - b.E_10TM83, y - b.N_10TM83)
assert shift.max() < 5, "Easting/Northing do not match lat/long: wrong CRS"
with rasterio.open(DEM) as s:
    b["dem"] = [float(v[0]) for v in s.sample(zip(b.Long_NAD83, b.Lat_NAD83))]
b["GL"] = b.El_DR_masl.fillna(b.dem)
p, q = (b.index[b.Name == n][0] for n in ("PL01-1", "PL01-2"))
b.loc[p, "GL"], b.loc[q, "GL"] = b.GL[q], b.GL[p]
fixes += [(n, "Ground Level swapped between PL01-1 and PL01-2 (each matched the other's DEM elevation)") for n in ("PL01-1", "PL01-2")]

# --- Intervals -----------------------------------------------------------
orphans = sorted(set(iv.Borehole_Name) - set(b.Name))
fixes += [(o, "Excluded: has a log but no location") for o in orphans]
iv = iv[iv.Borehole_Name.isin(b.Name)].copy()
iv["T"], iv["B"] = iv[["From_Depth_mbgs", "To_Depth_mbgs"]].min(axis=1), iv[["From_Depth_mbgs", "To_Depth_mbgs"]].max(axis=1)
iv["code"], iv["seq"], iv["split"] = iv.Pri_Material.map(geology_code), range(len(iv)), False
out = []
for hole, g in iv.sort_values(["T", "B", "seq"]).groupby("Borehole_Name", sort=False):
    prev = 0.0
    for (t, base), k in g.groupby(["T", "B"], sort=True):
        t = max(t, prev)                      # trim overlaps
        if base - t <= 0.0005:
            fixes.append((hole, f"Dropped {len(k)} interval(s) lying fully inside the layer above, base {base} m")); continue
        edges = np.linspace(t, base, len(k) + 1)   # equal split of a shared core run
        for r, a, z in zip(k.itertuples(), edges, edges[1:]):
            out.append((hole, a, z, r.code, r.Pri_Material, str(r.Full_Text if pd.notna(r.Full_Text) else r.Pri_Material).strip(), len(k) > 1))
        prev = base
f = pd.DataFrame(out, columns=["Location ID", "Depth Top", "Depth Base", "Geology Code", "Geology Code 2", "Description", "split"])
f[["Depth Top", "Depth Base"]] = f[["Depth Top", "Depth Base"]].round(3)
n_split = int(f.split.sum())

deep = b.Name.map(f.groupby("Location ID")["Depth Base"].max())
b["FD"] = np.maximum(b.Total_Depth_m, deep)
for r, d in zip(b.itertuples(), deep):
    if d > r.Total_Depth_m + 0.05:
        fixes.append((r.Name, f"Final Depth {r.Total_Depth_m} -> {d:.2f} m (log is deeper than stated depth)"))

# --- Validate and write --------------------------------------------------
prev = f.groupby("Location ID")["Depth Base"].shift()
assert not (f["Depth Top"] < prev - 1e-9).any() and (f["Depth Base"] > f["Depth Top"]).all()
assert set(f["Location ID"]) == set(b.Name) and b.Name.is_unique
CSV.mkdir(exist_ok=True)
loc = pd.DataFrame({"Location ID": b.Name, "Location Type": "BH", "Easting": b.E_10TM83, "Northing": b.N_10TM83,
                    "Ground Level": b.GL.round(2), "Final Depth": b.FD.round(3)})
loc.to_csv(CSV / "Location Details.csv", index=False)
f["Description"] = np.where(f.split, "[depths estimated: shared core run] ", "") + f.Description.str.replace(r"\s+", " ", regex=True)
f["Legend Code"] = f["BGS Lexicon"] = ""
f[["Location ID", "Depth Top", "Depth Base", "Legend Code", "Geology Code", "Geology Code 2", "BGS Lexicon", "Description"]].to_csv(
    CSV / "Field Geological Descriptions.csv", index=False)
qc = pd.DataFrame({"Location ID": b.Name, "Source_ID": b.Source_ID, "Recorded RL": b.El_DR_masl, "RL used": b.GL, "DEM RL": b.dem.round(2),
                   "Difference": (b.GL - b.dem).round(2), "Elevation method": b.Elev_Method, "XY precision m": b.Spatial_Precision})
qc["Flag"] = np.where(qc.Difference.abs() > QC_TOL, "CHECK", "")
qc.to_csv(CSV / "collar_rl_qc.csv", index=False)
pd.DataFrame(fixes, columns=["Location ID", "Change"]).to_csv(CSV / "data_fixes.csv", index=False)
iv.groupby(["Pri_Material", "code"]).size().rename("Intervals").reset_index().to_csv(CSV / "code_mapping.csv", index=False)

# --- Strata summary: whole dataset and model area ------------------------
def runs(d):
    """Merge touching intervals of the same code into one run."""
    d = d.sort_values(["Location ID", "Depth Top"])
    new = (d["Location ID"] != d["Location ID"].shift()) | (d["Geology Code"] != d["Geology Code"].shift()) | (d["Depth Top"] > d["Depth Base"].shift() + 0.01)
    return d.groupby(new.cumsum()).agg({"Location ID": "first", "Geology Code": "first", "Depth Top": "min", "Depth Base": "max"}).reset_index(drop=True)
r = runs(f); r.to_csv(CSV / "merged_runs.csv", index=False)
r = r.merge(b[["Name", "Source_ID", "GL"]], left_on="Location ID", right_on="Name")
rows = []
for area, d, n in (("All", r, len(b)), ("Elk Island", r[r.Source_ID == MODEL_SOURCE_ID], (b.Source_ID == MODEL_SOURCE_ID).sum())):
    for c in COLORS:
        g = d[d["Geology Code"] == c]
        if g.empty: continue
        h, th, tp, bs = g["Location ID"].nunique(), g["Depth Base"] - g["Depth Top"], g.GL - g["Depth Top"], g.GL - g["Depth Base"]
        multi = int((g.groupby("Location ID").size() > 1).sum())
        rows.append((area, c, h, tp.min(), tp.max(), bs.min(), bs.max(), th.min(), th.max(), "yes" if h < n else "no", multi))
sm = pd.DataFrame(rows, columns=["Area", "Geology Code", "Location Count", "Top Min", "Top Max", "Base Min", "Base Max", "Thickness Min", "Thickness Max",
                                 "Discontinuous", "Holes with repeats"]).round(2)
sm.to_csv(CSV / "strata_summary.csv", index=False)
print(f"{len(b)} holes, {len(f)} intervals ({n_split} with estimated depths), {len(r)} merged runs, {len(fixes)} fixes; CRS check max {shift.max():.2f} m")
print("collar vs DEM: median %.2f, >10 m: %d, >20 m: %d" % (qc.Difference.median(), (qc.Difference.abs() > 10).sum(), (qc.Difference.abs() > 20).sum()))
print(sm.to_string(index=False)); print(pd.DataFrame(fixes).to_string())
