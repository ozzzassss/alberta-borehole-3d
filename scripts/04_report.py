"""Step 4: PDF report from the CSVs, surfaces and any screenshots in report/."""
import numpy as np, pandas as pd, textwrap, rasterio
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
from matplotlib.patches import Patch, Rectangle
from reportlab.lib.pagesizes import A4
from reportlab.lib import colors
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.platypus import *
from config import *
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
C = {k: tuple(v / 255 for v in c) for k, c in COLORS.items()}
rd = lambda p: pd.read_csv(p, dtype={"Location ID": str}, keep_default_na=False, na_values=[""])
loc, qc, fix, mp, st = (rd(CSV / f) for f in ("Location Details.csv", "collar_rl_qc.csv", "data_fixes.csv", "code_mapping.csv", "strata_summary.csv"))
fgd, runs, su, ov = rd(CSV / "Field Geological Descriptions.csv"), rd(CSV / "merged_runs.csv"), rd(SURF / "surface_summary.csv"), rd(SURF / "surface_overlap_check.csv")
dem, sm, sec = np.load(SURF / "local_dem.npz"), np.load(SURF / "strata_meshes.npz"), np.load(SURF / "section.npz")
cl, vm, vol = rd(SURF / "clipped_at_holes.csv"), rd(ROOT / "geostats" / "variogram_models.csv"), rd(ROOT / "geostats" / "volume_comparison.csv")
qa, cv = pd.read_csv(ROOT / "db" / "qaqc_summary.csv"), pd.read_csv(ROOT / "geostats" / "loocv_summary.csv").set_index("Method")
chosen = vm[vm.Chosen.astype(str) == "True"].iloc[0]; best = cv.loc[f"Kriging, {chosen.Model.lower()}"]
codes = list(su.Code); elk = loc[qc.Source_ID == MODEL_SOURCE_ID]; REP.mkdir(exist_ok=True)
def save(f, n): f.savefig(REP / n, dpi=250, bbox_inches="tight"); plt.close(f); return str(REP / n)

# Figures
f, a = plt.subplots(1, 2, figsize=(9, 5.6), width_ratios=[1, 1.5])
oth = loc[qc.Source_ID != MODEL_SOURCE_ID]
a[0].scatter(oth.Easting / 1e3, oth.Northing / 1e3, s=12, c="#4a6fa5", label="Other boreholes (116)"); a[0].scatter(elk.Easting / 1e3, elk.Northing / 1e3, s=12, c="#c0392b", label="Elk Island (150)")
a[0].set(aspect="equal", title="All boreholes", xlabel="Easting (km)", ylabel="Northing (km)"); a[0].legend(fontsize=7, loc="lower left")
cs = a[1].contour(dem["x"] / 1e3, dem["y"] / 1e3, dem["z"], levels=range(650, 740, 10), colors="#9a8866", linewidths=.7); a[1].clabel(cs, fontsize=7, fmt="%d")
a[1].scatter(elk.Easting / 1e3, elk.Northing / 1e3, s=10, c="#c0392b"); L = sec["line"] / 1e3; a[1].plot(L[:, 0], L[:, 1], c="m", lw=1.5)
a[1].text(*L[0], "A ", ha="right", weight="bold"); a[1].text(*L[-1], " A'", weight="bold"); a[1].set(aspect="equal", title="Elk Island model area, ground contours in m", xlabel="Easting (km)")
f.tight_layout(); F1 = save(f, "map.png")
f, a = plt.subplots(2, 5, figsize=(11.5, 5.2)); a = a.ravel()
for ax, c in zip(a, codes):
    V, F = sm[f"{c}_V"], sm[f"{c}_F"]; t = ax.tripcolor(Triangulation(V[:, 0] / 1e3, V[:, 1] / 1e3, F), V[:, 2] - V[:, 3], shading="gouraud", cmap="YlOrBr")
    ax.plot(elk.Easting / 1e3, elk.Northing / 1e3, ".", c="k", ms=1.5); ax.set(aspect="equal", xticks=[], yticks=[]); ax.set_title(c, fontsize=9); f.colorbar(t, ax=ax, shrink=.75).ax.tick_params(labelsize=7)
for ax in a[len(codes):]: ax.axis("off")
f.tight_layout(); F2 = save(f, "thickness.png")
f, ax = plt.subplots(figsize=(14, 6.2)); s = sec["s"] / 1e3
for c in sorted(codes, key=lambda c: -np.nansum(sec[f"{c}_t"] - sec[f"{c}_b"])): ax.fill_between(s, sec[f"{c}_b"], sec[f"{c}_t"], color=C[c.split("_")[0]], alpha=.6, lw=0)
ax.plot(s, sec["ground"], c="green", lw=1); used = set()
for n, (x, off, g, d) in zip(sec["names"], sec["pa"]):
    for r in runs[runs["Location ID"] == n].itertuples(): ax.add_patch(Rectangle((x / 1e3 - .08, g - r._4), .16, r._4 - r._3, fc=C[r._2], ec="k", lw=.4)); used.add(r._2)
    ax.text(x / 1e3, max(g, np.interp(x, sec["s"], sec["ground"])) + 1, n, weight="bold", ha="center", va="bottom", fontsize=7)
ax.grid(axis="y", lw=.4, alpha=.5); ax.set_axisbelow(True); ax.set(xlabel="Distance along A-A' (km)", ylabel="Elevation (m)", ylim=(None, 722)); ax.legend(handles=[Patch(fc=C[c], ec="k", lw=.4, label=c) for c in COLORS if c in used | {x.split("_")[0] for x in codes}], fontsize=7, ncol=5, loc="upper right"); F3 = save(f, "section.png")

# PDF
fx = fix.assign(Change=fix.Change.str.replace(r"^Dropped.*", "Dropped thin interval(s) inside the layer above (each listed in csv/data_fixes.csv)", regex=True)).drop_duplicates()
fx = fx.groupby("Change", sort=False)["Location ID"].agg(", ".join).reset_index()[["Location ID", "Change"]]
ss = getSampleStyleSheet(); B = ParagraphStyle("b", parent=ss["BodyText"], fontSize=10, leading=14); H = ss["Heading2"]; H3 = ss["Heading3"]; K = ParagraphStyle("k", fontSize=7.2, leading=8.6)
P = lambda t: Paragraph(t, B); bl = lambda xs: ListFlowable([ListItem(P(x)) for x in xs], bulletType="bullet", leftIndent=14)
esc = lambda v: str(v).replace("&", "&amp;").replace("<", "&lt;")
def tab(df, widths=None):
    d = [[Paragraph(f"<b>{esc(c)}</b>", K) for c in df.columns]] + [[Paragraph("" if pd.isna(v) else f"{v:g}" if isinstance(v, float) else esc(v), K) for v in r] for r in df.itertuples(index=False)]
    t = Table(d, colWidths=widths, repeatRows=1); t.setStyle([("GRID", (0, 0), (-1, -1), .3, colors.lightgrey), ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e6ebf1")), ("VALIGN", (0, 0), (-1, -1), "TOP"), ("TOPPADDING", (0, 0), (-1, -1), 2), ("BOTTOMPADDING", (0, 0), (-1, -1), 2)]); return t
def img(p, w=500, hmax=330):
    h, wd = plt.imread(p).shape[:2]; k = min(w / wd, hmax / h); return Image(str(p), wd * k, h * k)
flag = qc[qc.Flag == "CHECK"].drop(columns="Flag").sort_values("Difference", key=abs, ascending=False)
d = qc.Difference; big = d.abs() > 20
S = [Paragraph("3D Borehole and Subsurface Model, Alberta", ss["Title"]),
 P(f"{len(loc)} boreholes and {len(fgd):,} logged intervals, with strata surfaces and solids for the 150-hole Elk Island cluster. NAD83 / Alberta 10TM (EPSG:3400), metres."),
 Paragraph("Summary", H), bl([
  f"<b>Collar elevations agree with the terrain.</b> The median difference from the DEM is {d.median():.1f} m. {(d.abs() > QC_TOL).sum()} holes differ by more than {QC_TOL} m and {big.sum()} by more than 20 m.",
  "<b>Till dominates Elk Island.</b> It occurs in 139 of 150 holes and averages %.1f m thick in the model, with clay, sand and shale as thinner, patchy units." % su.set_index("Code").Mean_thickness["TILL"],
  f"<b>The strata no longer overlap.</b> Nine horizons are stacked in a fixed order, so their volumes add up: {su.Volume_Mm3.sum():,.0f} million m3 in total. Civil 3D 2027 read every solid as valid, with matching volumes.",
  f"<b>The clean database passes every SQL error check.</b> The raw data had {int(qa[qa.severity == 'ERROR'].raw.sum())} findings, mostly overlapping intervals.",
  f"<b>Kriging predicts till thickness better than the TIN.</b> Leaving out one hole at a time, the typical error (RMSE) is {best.RMSE_m:.1f} m for kriging, {cv.RMSE_m['Linear TIN']:.1f} m for the TIN and {cv.RMSE_m['Average of other holes']:.1f} m for a plain average.",
  "<b>Use it as a first draft.</b> The strata are drawn from holes about 1.5 to 2 km apart, so they are not suitable for design or quantities without geological review."]),
 Paragraph("What to know before using the model", H), bl([
  "<b>One layer per horizon.</b> Many holes log the same material at several depths. Each horizon uses the thickest occurrence in each hole. The logs and cylinders keep every occurrence.",
  "<b>Clay and sand are split into upper and lower horizons.</b> They lie above the till in some holes and below it in others. Holes without till are counted as lower, the more common case, which is an assumption.",
  f"<b>{len(cl)} logged layers were clipped</b> in {cl['Location ID'].nunique()} holes because they sit out of order. They are listed below and need a geologist's decision.",
  "<b>Shale and bedrock bases are mostly unknown.</b> Most holes stop inside these units, so their thickness is a minimum.",
  "<b>Pinch-outs are placed halfway</b> between a hole with the unit and a hole without it. Some holes without it may simply be too shallow to have reached it.",
  "<b>Ground is coarse.</b> The DEM (NOAA ETOPO 2022, about 450 m cells) shows regional shape, not site detail.",
  f"<b>{int(fgd.Description.str.startswith('[depths estimated').sum())} intervals have estimated depths.</b> The source gives several materials for one shared depth range; these were split evenly in logged order and are marked in the Description column."]),
 PageBreak(), Paragraph("Boreholes and model area", H), img(F1), P("The section line A-A' runs through 13 boreholes."),
 Paragraph("Data fixes", H), P("The original files were not changed. Dropped rows were thin layers whose depths lay fully inside the layer above."), Spacer(1, 4), tab(fx, [120, 380]),
 PageBreak(), Paragraph("Collars that differ from the DEM by more than 10 m", H), P("Likely causes are valley slopes that the DEM smooths out, approximate borehole positions, or wrong recorded elevations."), Spacer(1, 4), tab(flag),
 Paragraph("Geology codes", H), tab(mp.groupby("code", sort=False).agg(Intervals=("Intervals", "sum"), Raw=("Pri_Material", lambda x: ", ".join(x))).reindex(COLORS).reset_index().rename(columns={"code": "Code", "Raw": "Source materials"}), [75, 50, 375]),
 PageBreak(), Paragraph("Strata summary", H), P("Top and base are elevations in metres. Thickness is per continuous run. 'Holes with repeats' counts holes where the unit occurs at more than one level.")]
for area in ("Elk Island", "All"): S += [Paragraph(area, H3), tab(st[st.Area == area].drop(columns="Area"))]
S += [PageBreak(), Paragraph("Strata surfaces, Elk Island", H), P("Modelled thickness in metres. Dots are boreholes."), img(F2),
 tab(su.rename(columns={"Area_km2": "Area km2", "Volume_Mm3": "Volume million m3", "Mean_thickness": "Mean thickness m", "Base_not_reached": "Holes ending in unit", "Absent_but_hole_short": "Absent, hole may be too short"})),
 Paragraph("How the strata are stacked", H3), P("Order, youngest first: " + ", ".join(h.lower().replace("_", " ") for h in COLUMN) + ". All horizons share one triangle mesh, and each is clipped by those above it. A 100 m grid check found no two horizons sharing space. Civil 3D's own interference test could not run, because it fails on solids that share a contact face."),
 Paragraph("Logged layers clipped", H3), tab(cl.rename(columns={"Logged_m": "Logged m", "Clipped_m": "Clipped m"})),
 PageBreak(), Paragraph("Database checks", H), P(f"Raw and cleaned tables are loaded into a DuckDB database (db/boreholes.duckdb) and tested with SQL. The clean tables also enforce keys, so orphans and reversed intervals are refused. Collar tolerance is {QC_TOL} m."), Spacer(1, 4),
 tab(qa.rename(columns={"check": "Check", "severity": "Severity", "raw": "Raw findings", "clean": "Clean findings"})), P("Warnings are real features of the source data that need judgement: holes far from the DEM, twinned holes, and gaps in the logs."),
 Paragraph("Leapfrog Geo comparison", H3), P("Not done yet: it needs a Leapfrog Geo licence. The leapfrog/ folder holds ready-to-import tables, our solids as OBJ files, and a script that compares volumes exported from Leapfrog with this model."),
 PageBreak(), Paragraph("Geostatistics: till thickness", H), P("Till is the only unit logged in enough holes to analyse. Shale and bedrock thicknesses are cut short by hole depth, and the rest are absent from most holes."),
 img(str(ROOT / "geostats" / "variogram_loocv.png")), img(str(ROOT / "geostats" / "till_maps.png")), tab(cv.reset_index().rename(columns=lambda c: c.replace("_", " ")).round(2)), Spacer(1, 6), tab(vm.rename(columns=lambda c: c.replace("_", " "))),
 bl([f"<b>Volume:</b> the TIN model gives {vol.Till_volume_million_m3[0]:,.0f} and kriging {vol.Till_volume_million_m3[1]:,.0f} million m3, a difference of {100 * (vol.Till_volume_million_m3[1] / vol.Till_volume_million_m3[0] - 1):.1f}%.",
  "<b>No clear range:</b> the variogram keeps rising across the site, because till thickens toward the west and south-west. The fitted range sits at the 20 km site-size limit, so do not quote it as a real correlation length.",
  "<b>Large local uncertainty:</b> kriging smooths the extremes and under-predicts the thickest till. The standard deviation is about 4 m nearly everywhere between holes.",
  "<b>Model choice:</b> spherical and exponential perform the same. TIN accuracy can only be tested on the 134 holes inside the outer ring, so all RMSE values use those holes."]),
 PageBreak(), Paragraph("Section A-A'", H), img(F3), P("Vertical scale strongly exaggerated. Green is the DEM ground line; it can sit a few metres off the recorded collars."), ]
for n, cap in (("cad_layout.png", "The Three_Left layout in Civil 3D 2027: plan, section and 3D view."), ("cad_3d.png", "Strata solids and borehole cylinders in Civil 3D 2027, 75x vertical exaggeration. The ground surface is hidden.")):
    if (REP / n).exists(): S += [KeepTogether([img(REP / n, 500, 340), P(cap)])]
layers = pd.DataFrame([("01_DEM_SURFACE, 01_DEM_CONTOURS", "Ground mesh (60% transparent) and 10 m contours"), ("02_BH_COLLARS, 02_BH_LABELS", "Collar markers, hole ID and elevation"),
 ("03_BH_PLAN_STRIPS_*", "Log strips beside each collar in plan"), ("04_BH_3D_CYLINDERS_*", "Borehole solids by geology code, all 266 holes"), ("05_STRATA_SURFACES_*", "Top and base faces per unit"),
 ("06_PINCHOUT_BOUNDARIES_*", "Closed boundaries per unit and the outer hide boundary"), ("07_SECTION_AA*", "Section A-A' and its line in plan"), ("08_3D_STRATA_SOLIDS_*", "Watertight strata solids")], columns=["Layer", "Contents"])
files = pd.DataFrame([("cad/Borehole3D_Model_Stratigraphic.dwg", "Main model, checked in Civil 3D. 75x vertical exaggeration"), ("cad/Borehole3D_Model_Stratigraphic_VE75.dxf", "The same model as DXF."), ("csv/", "Geotechnical Modeler import files, QC tables, 3D intervals, strata summary"),
 ("surfaces/", "Top and base DXF per unit, pinch-out boundaries, local DEM. True elevations"), ("autolisp/BUILD_BH3D.lsp", "BH3D, MAKE_STRATA_SOLID, BH_PICK_SECTION, BH_3VIEW"), ("db/, sql/, geostats/, leapfrog/", "Database and SQL checks, kriging results, Leapfrog import files"), ("scripts/", "Python pipeline; all settings in config.py"), ("docs/CIVIL3D_AND_LEAPFROG_GUIDE.md", "Civil 3D import steps and rebuild commands")], columns=["File", "Contents"])
S += [PageBreak(), Paragraph("Using the model", H), P("Open <b>cad/Borehole3D_Model_Stratigraphic.dwg</b>. Elevations are multiplied by 75, so divide any height or volume read from it by 75. The CSVs and the files in surfaces/ hold true elevations."), Spacer(1, 6), tab(layers, [190, 310]), Spacer(1, 10), tab(files, [190, 310]),
 Paragraph("Display settings", H3), bl(["<b>Strip scale:</b> log strips use the 3x exaggeration and a further 10x enlargement. At true size they would be too small to see across 20 km.", "<b>Section:</b> drawn at 150x. The 20 m buffer is kept because the line runs from borehole to borehole.", "<b>Legend Code</b> is blank in the import file, because unrecognised codes can stop the Civil 3D import. Colour by Geology Code."]),
 Paragraph("Not tested", H3), P("The Geotechnical Modeler import, BH_PICK_SECTION and BH_3VIEW were not run. BH3D and MAKE_STRATA_SOLID (on SANDSTONE) were run in Civil 3D 2027 on the earlier model."),
 Paragraph("Data sources", H3), P("Alberta Energy Regulator / Alberta Geological Survey, Digital Data DIG 2014-0012, compiled by E.J. Waters and L.D. Andriashek (2014). Contains information licensed under the Open Government Licence - Alberta."), P("NOAA National Centers for Environmental Information, ETOPO 2022 15 Arc-Second Global Relief Model. DOI 10.25921/fd45-gt74."),
 PageBreak(), Paragraph("Appendix: all borehole collars", H), tab(loc.drop(columns="Location Type").assign(**{"DEM RL": qc["DEM RL"], "Difference": qc.Difference, "Area": np.where(qc.Source_ID == MODEL_SOURCE_ID, "Elk Island", "")}))]
foot = lambda c, d: (c.setFont("Helvetica", 8), c.drawRightString(A4[0] - 45, 25, f"Page {d.page}"))
SimpleDocTemplate(str(DOCS / "Borehole3D_Report.pdf"), pagesize=A4, leftMargin=45, rightMargin=45, topMargin=42, bottomMargin=42, title="3D Borehole and Subsurface Model, Alberta", author="Somil Gupta").build(S, onFirstPage=foot, onLaterPages=foot)
