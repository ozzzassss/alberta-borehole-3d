"""Leapfrog Geo exchange.
  python 07_leapfrog.py            write import files and our solids as OBJ
  python 07_leapfrog.py compare    compare volumes exported from Leapfrog to leapfrog/from_leapfrog/<HORIZON>.obj"""
import sys, numpy as np, pandas as pd
from config import *
from geom import *

LF = ROOT / "leapfrog"; BACK = LF / "from_leapfrog"; ids = {"Location ID": str}

def write_obj(path, P, T):
    path.write_text("".join(f"v {x:.3f} {y:.3f} {z:.3f}\n" for x, y, z in P) + "".join(f"f {a + 1} {b + 1} {c + 1}\n" for a, b, c in T))

def read_obj(path):
    P, T = [], []
    for ln in path.read_text().splitlines():
        w = ln.split()
        if w[:1] == ["v"]: P.append([float(v) for v in w[1:4]])
        if w[:1] == ["f"]:
            i = [int(v.split("/")[0]) for v in w[1:]]; i = [v - 1 if v > 0 else len(P) + v for v in i]; T += [(i[0], i[k], i[k + 1]) for k in range(1, len(i) - 1)]
    return np.array(P), np.array(T)

def thickness(P, T, X, Y):
    """Vertical thickness of a closed mesh at each grid node: upward faces add their z, downward faces subtract it."""
    out = np.zeros(X.shape); x, y = X[0], Y[:, 0]
    for a, b, c in P[T]:
        det = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        if abs(det) < 1e-9: continue
        i = slice(*np.searchsorted(x, [min(a[0], b[0], c[0]), max(a[0], b[0], c[0])])); j = slice(*np.searchsorted(y, [min(a[1], b[1], c[1]), max(a[1], b[1], c[1])]))
        px, py = X[j, i], Y[j, i]
        u = ((px - a[0]) * (c[1] - a[1]) - (py - a[1]) * (c[0] - a[0])) / det; v = ((b[0] - a[0]) * (py - a[1]) - (b[1] - a[1]) * (px - a[0])) / det
        out[j, i] += np.where((u >= 0) & (v >= 0) & (u + v <= 1), np.sign(det) * (a[2] + u * (b[2] - a[2]) + v * (c[2] - a[2])), 0)
    return out

def solids():
    s = np.load(SURF / "strata_meshes.npz"); return {c: closed_solid(s[f"{c}_V"], s[f"{c}_F"]) for c in COLUMN if f"{c}_V" in s}, s["xy"]

def compare(folder):
    ours, xy = solids(); lo, hi = xy.min(0) + .37, xy.max(0); X, Y = np.meshgrid(np.arange(lo[0], hi[0], 100), np.arange(lo[1], hi[1], 100)); rows = []   # offset keeps nodes off mesh edges
    for c, (P, T) in ours.items():
        f = folder / f"{c}.obj"
        if not f.exists(): continue
        A, B = thickness(P, T, X, Y), thickness(*read_obj(f), X, Y); e = B - A; either = (A > .01) | (B > .01)
        rows.append(dict(Horizon=c, TIN_Mm3=A.sum() / 100, Leapfrog_Mm3=B.sum() / 100, Difference_pct=100 * (B.sum() / A.sum() - 1), Thickness_RMSE_m=np.sqrt((e[either]**2).mean()), Footprint_agreement_pct=100 * ((A > .01) & (B > .01)).sum() / either.sum()))
    return pd.DataFrame(rows).round(2)

if __name__ == "__main__":
    if sys.argv[1:] == ["compare"]:
        r = compare(BACK)
        if r.empty: sys.exit(f"No <HORIZON>.obj files in {BACK}. Expected names: {', '.join(COLUMN)}")
        r.to_csv(LF / "comparison.csv", index=False); print(r.to_string()); sys.exit()
    loc = pd.read_csv(CSV / "Location Details.csv", dtype=ids); q = pd.read_csv(CSV / "collar_rl_qc.csv", dtype=ids); loc = loc[q.Source_ID == MODEL_SOURCE_ID]
    r = pd.read_csv(CSV / "merged_runs.csv", dtype=ids); r = r[r["Location ID"].isin(loc["Location ID"])].copy()
    r["th"] = r["Depth Base"] - r["Depth Top"]; main = r.sort_values(["th", "Depth Top"], ascending=[False, True]).drop_duplicates(["Location ID", "Geology Code"]); r["main"] = r.index.isin(main.index)
    till = main[main["Geology Code"] == "TILL"].set_index("Location ID")["Depth Top"]
    def horizon(x):
        c = x["Geology Code"]
        if f"{c}_UPPER" in COLUMN: c += "_UPPER" if x["Depth Top"] < till.get(x["Location ID"], -1) else "_LOWER"
        return c if x.main and c in COLUMN else ""
    r["Horizon"] = r.apply(horizon, axis=1); LF.mkdir(exist_ok=True); BACK.mkdir(exist_ok=True); (LF / "our_solids").mkdir(exist_ok=True)
    loc[["Location ID", "Easting", "Northing", "Ground Level", "Final Depth"]].set_axis(["HoleID", "X", "Y", "Z", "MaxDepth"], axis=1).to_csv(LF / "collar.csv", index=False)
    pd.DataFrame({"HoleID": loc["Location ID"], "Depth": 0, "Azimuth": 0, "Dip": 90}).to_csv(LF / "survey.csv", index=False)
    r[["Location ID", "Depth Top", "Depth Base", "Geology Code", "Horizon"]].set_axis(["HoleID", "From", "To", "Lithology", "Horizon"], axis=1).to_csv(LF / "lithology.csv", index=False)
    pd.read_csv(SURF / "DEM_ElkIsland_500m.xyz", header=None).set_axis(["X", "Y", "Z"], axis=1).to_csv(LF / "topography_points.csv", index=False)
    for c, (P, T) in solids()[0].items(): write_obj(LF / "our_solids" / f"{c}.obj", P, T)
    t = compare(LF / "our_solids"); assert (t.Thickness_RMSE_m < .01).all() and (t.Footprint_agreement_pct > 99.9).all(), t     # comparing the model with itself must agree
    print(len(loc), "holes,", len(r), "intervals;", (r.Horizon != "").sum(), "carry a horizon"); print(t.to_string())
