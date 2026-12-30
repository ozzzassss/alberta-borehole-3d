"""Collect and draw the README images in docs/images/."""
import shutil, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from config import *

IMG = DOCS / "images"; IMG.mkdir(exist_ok=True)
for src, dst in ((ROOT / "geostats/till_maps.png", "till_maps.png"), (ROOT / "geostats/variogram_loocv.png", "variogram_loocv.png"), (REP / "map.png", "study_area_collars.png")):
    shutil.copyfile(src, IMG / dst)

q = pd.read_csv(ROOT / "db/qaqc_summary.csv"); before = pd.read_csv(DOCS / "data/overlap_before_fix.csv"); after = pd.read_csv(SURF / "surface_overlap_check.csv")
err, warn = q[q.severity == "ERROR"], q[q.severity == "WARN"]; RAW, CLEAN, WARN = "#b5402a", "#2b7a5b", "#c9922e"
LABEL = {"collar_dem_tolerance": "Collar over 10 m from DEM", "missing_elevation": "Missing elevation", "duplicate_hole_id": "Duplicate hole ID", "shared_location": "Shared location",
         "from_not_less_than_to": "From ≥ To", "overlapping_intervals": "Overlapping intervals", "gap_in_log": "Gap in log", "max_depth_exceeds_td": "Log deeper than total depth",
         "orphan_interval": "Log without a collar", "collar_without_log": "Collar without a log"}
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.bottom": False})
f, a = plt.subplots(1, 3, figsize=(16, 5.6), width_ratios=[1.35, 1, 1])

def bars(ax, d, colour, title):
    d = d.iloc[::-1]; y = range(len(d)); ax.barh([i + .2 for i in y], d.raw, .36, color=RAW, label="Raw"); ax.barh([i - .2 for i in y], d.clean, .36, color=colour, label="Clean")
    for i, (r, c) in enumerate(zip(d.raw, d.clean)): ax.text(r, i + .2, f" {r}", va="center"); ax.text(c, i - .2, f" {c}", va="center", color=colour, weight="bold")
    ax.set_yticks(y, [LABEL[c] for c in d.check]); ax.set_xticks([]); ax.minorticks_off(); ax.tick_params(length=0); ax.set_title(title, loc="left", weight="bold"); ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(.4, 0), ncol=2)
a[0].set_xscale("symlog", linthresh=10); bars(a[0], err, CLEAN, f"SQL errors: {err.raw.sum()} → {err.clean.sum()}")
bars(a[1], warn, WARN, f"SQL warnings kept for review: {warn.clean.sum()}")
v = [before.Overlap_km2.sum(), after.Overlap_km2.sum()]; n = [int((d.Overlap_km2 > 0).sum()) for d in (before, after)]
a[2].bar(["Separate surfaces", "Stacked horizons"], v, .55, color=[RAW, CLEAN])
for i in (0, 1): a[2].text(i, v[i] + 1.5, f"{v[i]:.0f} km²\n{n[i]} pairs overlap", ha="center", weight="bold")
a[2].set_ylim(0, v[0] * 1.2); a[2].set_yticks([]); a[2].spines["left"].set_visible(False); a[2].tick_params(length=0); a[2].set_title("Overlap between strata", loc="left", weight="bold")
f.text(.01, .01, "Error bars use a log scale. Overlap is summed over pairs of units where they share more than 0.1 m, on a 100 m grid.", fontsize=9, color="#555")
f.tight_layout(rect=(0, .04, 1, 1)); f.savefig(IMG / "qaqc_before_after.png", dpi=220); print(err.raw.sum(), err.clean.sum(), warn.clean.sum(), v, n)
