# Loading the data in Civil 3D 2027

Units are metres. Set the drawing to NAD83 / Alberta 10TM (`CANA83-10TM115`).

## Option A: the finished model
Open `cad/Borehole3D_Model_Stratigraphic.dwg` (75x vertical exaggeration).

## Option B: Geotechnical Modeler
1. Save the drawing first.
2. Run `GM_ManageData`, connect to or create a project, and choose CSV import.
3. Add `csv/Location Details.csv`, then `csv/Field Geological Descriptions.csv`. Do not rename the files or their headers.
   No orientation file is needed: the source data records no inclined holes.
4. Colour the logs by **Geology Code**. Legend Code is left blank because unrecognised codes stop the import.
5. For strata, run `GM_BuildSurfaces` with **only the Elk Island holes** (`Source_ID` 1 in `csv/collar_rl_qc.csv`).
   Selecting every hole would join layers across hundreds of undrilled kilometres.
6. Add `surfaces/pinchout_boundaries.dxf`: use the PINCH_* polylines as Show boundaries and SITE_HIDE_BOUNDARY as the outer limit.
7. Run `GM_SubsurfaceProfiles` along an alignment.

The command names in steps 2, 5 and 7 are planned steps and have not been run.

## AutoLISP tools
Load `autolisp/BUILD_BH3D.lsp` with APPLOAD and enter the repository folder when asked.

## Leapfrog Geo comparison
1. In Leapfrog Geo, import `leapfrog/collar.csv`, `survey.csv` and `lithology.csv` as drillhole data. Dip is +90 = straight down, Leapfrog's default convention.
2. Import `leapfrog/topography_points.csv` as points for the topography. Set the project boundary to the Elk Island holes.
3. Build a geological model on the `Horizon` column. Blank rows are repeat layers left out of our model, so ignore them.
   Chronology, youngest first: FILL, CLAY_UPPER, SAND_UPPER, TILL, SAND_LOWER, CLAY_LOWER, SANDSTONE, SHALE, BEDROCK.
4. Export each output volume as OBJ to `leapfrog/from_leapfrog/`, named after its horizon, e.g. `TILL.obj`.
5. Run `python scripts/07_leapfrog.py compare`. It writes `leapfrog/comparison.csv`: volume difference, thickness RMSE and shared footprint.
   Leapfrog extends units below the holes and out to the boundary, so clip it to the same area or expect larger volumes, above all for SHALE and BEDROCK.
