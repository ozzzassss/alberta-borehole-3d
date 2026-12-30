"""All settings for the Borehole3D pipeline. Lengths are metres, CRS is EPSG:3400."""
from pathlib import Path
import re
ROOT = Path(__file__).resolve().parents[1]
IN, CSV, SURF, CAD, REP, DOCS = (ROOT / d for d in ("input", "csv", "surfaces", "cad", "report", "docs"))
EPSG = 3400                 # NAD83 / Alberta 10-TM (Forest) = Civil 3D CANA83-10TM115
DEM = IN / "exportImage.tiff"   # NOAA ETOPO 2022, 15 arc-second, EPSG:4326
MODEL_SOURCE_ID = 1         # Elk Island cluster: the only one dense enough for surfaces
DEM_BUFFER, DEM_CELL, CONTOUR = 2000, 500, 10
VE = 5.0                    # vertical exaggeration; override: 03_build_dxf.py 75
CYL_RADIUS, CYL_SIDES = 60, 6
STRIP_VE, STRIP_SCALE, STRIP_WIDTH, STRIP_OFFSET = 3.0, 10.0, 60, 100
MIN_HOLES = 5               # a code needs this many holes before it gets a surface
MAX_EDGE = 4000             # do not join holes further apart than this
SECTION_BUFFER, SECTION_VE = 20, 150   # section line runs hole to hole
QC_TOL = 10                 # flag collars this far from the DEM
COLORS = {"FILL": (120, 120, 120), "TOPSOIL": (85, 55, 30), "TILL": (170, 120, 70),
          "DIAMICTON": (205, 160, 110), "CLAY": (70, 130, 180), "SILT": (150, 200, 150),
          "SAND": (245, 215, 90), "GRAVEL": (240, 140, 40), "SHALE": (90, 100, 110),
          "SILTSTONE": (140, 150, 120), "SANDSTONE": (225, 190, 120), "CARBONATE": (110, 190, 220),
          "EVAPORITE": (230, 150, 200), "BEDROCK": (60, 60, 60), "NO_DATA": (255, 255, 255)}
# Stratigraphic column, youngest first. Each horizon is clipped by everything above it.
# Clay and sand occur on both sides of the till, so one position each would delete logged layers.
COLUMN = ["FILL", "CLAY_UPPER", "SAND_UPPER", "TILL", "SAND_LOWER", "CLAY_LOWER", "SANDSTONE", "SHALE", "BEDROCK"]
hcolor = lambda horizon: COLORS[horizon.split("_")[0]]
# First match position in the raw text wins, so "sand and gravel" -> SAND.
NOUNS = {"FILL": "fill", "TOPSOIL": "topsoil|organic|organics|loam", "TILL": "till",
         "DIAMICTON": "diamicton|diamict", "CLAY": "clay|clayey material|bentonite", "SILT": "silt", "SAND": "sand",
         "GRAVEL": "gravel|cobble|boulders?|rocks|stones|clasts|pebbles",
         "SHALE": "shale|mudstone|claystone", "SILTSTONE": "siltstone|siderite|concretion|nodule",
         "SANDSTONE": "sandstone", "CARBONATE": "dolomite|limestone|calcite",
         "EVAPORITE": "gypsum|anhydrite", "BEDROCK": "bedrock|coal",
         "NO_DATA": r"no recovery|no data|no sample|not logged|not indicated|undetermined|overburden|\?"}


def geology_code(raw):
    hits = [(m.start(), c) for c, p in NOUNS.items()
            if (m := re.search(rf"(?<![a-z])(?:{p})(?![a-z])", raw.lower()))]
    if not hits:
        raise ValueError(f"Unmapped material: {raw!r}")
    return min(hits)[1]


if __name__ == "__main__":
    for raw, want in {"sand and gravel": "SAND", "silty till": "TILL", "till (?)": "TILL", "sandy clay": "CLAY",
                      "?": "NO_DATA", "clayey sandstone": "SANDSTONE", "sandy loam": "TOPSOIL"}.items():
        assert geology_code(raw) == want, (raw, geology_code(raw))
    print("mapping ok")
