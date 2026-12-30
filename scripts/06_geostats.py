"""Variography, ordinary kriging and leave-one-out validation of till thickness (Elk Island).
Till is the only unit logged in enough holes (139 of 150); others are mostly absent or end below the hole."""
import warnings, numpy as np, pandas as pd, gstools as gs
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import LinearNDInterpolator
from config import *

UNIT = "TILL"; GEO = ROOT / "geostats"; GEO.mkdir(exist_ok=True); ids = {"Location ID": str}
loc = pd.read_csv(CSV / "Location Details.csv", dtype=ids); q = pd.read_csv(CSV / "collar_rl_qc.csv", dtype=ids)
r = pd.read_csv(CSV / "merged_runs.csv", dtype=ids); r["th"] = r["Depth Base"] - r["Depth Top"]
t = r[r["Geology Code"] == UNIT].groupby("Location ID").th.max()          # same run the TIN model uses
d = loc[q.Source_ID == MODEL_SOURCE_ID].drop_duplicates(["Easting", "Northing"]).copy(); d["th"] = d["Location ID"].map(t).fillna(0)
xy = d[["Easting", "Northing"]].to_numpy(float).T; o = xy.mean(axis=1, keepdims=True); p = (xy - o) / 1000; z = d.th.to_numpy(); n = len(z)   # km

# Experimental variogram: all directions, then N-S / E-W to look for anisotropy
bins = np.arange(.8, 12.1, 1.6)   # centred on multiples of the 1.6 km hole spacing; stops at about half the site
h, g, cnt = gs.vario_estimate(p, z, bins, return_counts=True)
dirs = {k: gs.vario_estimate(p, z, bins, direction=[v], angles_tol=np.pi / 8, return_counts=True)[1:] for k, v in (("E-W", (1, 0)), ("N-S", (0, 1)))}
fits = {}
for name in ("Spherical", "Exponential", "Gaussian"):
    m = getattr(gs, name)(dim=2); m.set_arg_bounds(len_scale=[.5, 20], var=[0, 200], nugget=[0, 50])   # range cannot exceed the site
    m.fit_variogram(h, g, nugget=True, weights=np.sqrt(cnt), max_eval=20000, init_guess={"default": "current", "len_scale": 6.0, "var": float(z.var()), "nugget": 5.0}); fits[name] = m

def loo(predict): return np.array([predict(np.arange(n) != i, i) for i in range(n)])
def ok(m):
    def f(k, i):
        v, s = gs.krige.Ordinary(m, p[:, k], z[k], exact=True)((p[:1, i], p[1:, i]), return_var=True); return v[0], s[0]
    return f
def tin(k, i):
    v = LinearNDInterpolator(p[:, k].T, z[k])(p[:, i])[0]; return v
cv = {f"Kriging, {k.lower()}": loo(ok(m)) for k, m in fits.items()}
base = {"Linear TIN": loo(tin), "Average of other holes": loo(lambda k, i: z[k].mean())}
inside = ~np.isnan(base["Linear TIN"])                                    # a TIN cannot predict beyond the outer holes
rows = []
for k, v in {**{k: v[:, 0] for k, v in cv.items()}, **base}.items():
    e = (v - z)[inside]; row = dict(Method=k, Holes=int(inside.sum()), RMSE_m=np.sqrt((e**2).mean()), MAE_m=abs(e).mean(), Bias_m=e.mean(), R2=1 - (e**2).sum() / ((z[inside] - z[inside].mean())**2).sum())
    if k in cv: row["RMSE_all_holes_m"] = np.sqrt(((v - z)**2).mean()); row["Std_error_ratio"] = np.sqrt((((v - z) / np.sqrt(cv[k][:, 1]))**2).mean())
    rows.append(row)
res = pd.DataFrame(rows).round(3); best = min(fits, key=lambda k: res.set_index("Method").RMSE_m[f"Kriging, {k.lower()}"]); M = fits[best]
pd.DataFrame([dict(Model=k, Nugget=m.nugget, Partial_sill=m.var, Total_sill=m.sill, Practical_range_km=m.percentile_scale(.95) if k != "Spherical" else m.len_scale, Chosen=k == best) for k, m in fits.items()]).round(3).to_csv(GEO / "variogram_models.csv", index=False)
pd.DataFrame({"lag_km": h, "semivariance": g, "pairs": cnt, **{f"{k} semivariance": v[0] for k, v in dirs.items()}, **{f"{k} pairs": v[1] for k, v in dirs.items()}}).round(3).to_csv(GEO / "variogram_experimental.csv", index=False)
res.to_csv(GEO / "loocv_summary.csv", index=False)
b = cv[f"Kriging, {best.lower()}"]; d["predicted"], d["error"], d["kriging_sd"] = b[:, 0], b[:, 0] - z, np.sqrt(b[:, 1])
d[["Location ID", "Easting", "Northing", "th", "predicted", "error", "kriging_sd"]].round(3).to_csv(GEO / "loocv_holes.csv", index=False)

# Kriged map on the TIN model's footprint, and volume comparison
S = np.load(SURF / "strata_meshes.npz"); from matplotlib.tri import Triangulation, LinearTriInterpolator
cell = .25; X, Y = np.meshgrid(np.arange(p[0].min(), p[0].max(), cell), np.arange(p[1].min(), p[1].max(), cell))
v, s = gs.krige.Ordinary(M, p, z, exact=True)((X.ravel(), Y.ravel()), return_var=True); K, SD = np.maximum(v, 0).reshape(X.shape), np.sqrt(s).reshape(X.shape)
V, F = S["TILL_V"], S["TILL_F"]; T = LinearTriInterpolator(Triangulation(V[:, 0] / 1000 - o[0] / 1000, V[:, 1] / 1000 - o[1] / 1000, F), V[:, 2] - V[:, 3])(X, Y)
A = S["all_xy"] / 1000 - o[:, 0] / 1000; site = ~np.ma.getmaskarray(LinearTriInterpolator(Triangulation(A[:, 0], A[:, 1], S["all_F"]), np.ones(len(A)))(X, Y))
T0 = np.ma.filled(T, 0); vol = pd.DataFrame([("TIN model", T0[site].sum() * cell**2), ("Ordinary kriging", K[site].sum() * cell**2)], columns=["Method", "Till_volume_million_m3"]).round(1); vol.to_csv(GEO / "volume_comparison.csv", index=False)
pd.DataFrame({"E": (X[site] * 1000 + o[0]).round(1), "N": (Y[site] * 1000 + o[1]).round(1), "thickness_m": K[site].round(3), "kriging_sd_m": SD[site].round(3), "TIN_thickness_m": T0[site].round(3)}).to_csv(GEO / "till_kriged_grid.csv", index=False)

f, a = plt.subplots(1, 2, figsize=(11, 4)); x = np.linspace(0, 11, 200)
a[0].scatter(h, g, s=cnt / 12, c="k", zorder=3, label="All directions (size = pairs)")
for (k, u), mk in zip(dirs.items(), "^v"): a[0].plot(h, u[0], mk + ":", ms=5, lw=.8, label=k)
for k, m in fits.items(): a[0].plot(x, m.variogram(x), lw=2 if k == best else .9, label=k + (" (chosen)" if k == best else ""))
a[0].axhline(z.var(), c="grey", ls="--", lw=.8); a[0].set(xlabel="Distance between holes (km)", ylabel="Semivariance (m²)", title="Till thickness variogram", ylim=0); a[0].legend(fontsize=7)
a[1].scatter(z, b[:, 0], s=14, c="#aa7846"); q = [0, max(z.max(), b[:, 0].max())]; a[1].plot(q, q, "k--", lw=.8); a[1].set(xlabel="Logged thickness (m)", ylabel="Predicted without that hole (m)", title="Leave-one-out check")
f.tight_layout(); f.savefig(GEO / "variogram_loocv.png", dpi=250); plt.close(f)
f, a = plt.subplots(1, 3, figsize=(13, 4.4)); vm = T0.max(); mk = lambda q: np.where(site, q, np.nan)
for ax, q, tt, c, mx in zip(a, (T0, K, SD), ("TIN model thickness (m)", "Kriged thickness (m)", "Kriging standard deviation (m)"), ("YlOrBr", "YlOrBr", "Blues"), (vm, vm, None)):
    i = ax.pcolormesh(X, Y, mk(q), cmap=c, vmin=0 if mx else None, vmax=mx); ax.plot(*p, "k.", ms=2); ax.set(aspect="equal", title=tt, xticks=[], yticks=[]); f.colorbar(i, ax=ax, shrink=.8)
f.tight_layout(); f.savefig(GEO / "till_maps.png", dpi=250); plt.close(f)
print(pd.read_csv(GEO / "variogram_models.csv").to_string()); print(pd.read_csv(GEO / "variogram_experimental.csv").to_string()); print(res.to_string()); print(vol.to_string(), "variance", z.var().round(1), "max", z.max())
