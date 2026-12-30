"""Load raw and cleaned tables into DuckDB and run the SQL QA/QC checks. Fails if the clean data has an ERROR."""
import re, sys, duckdb, pandas as pd
from config import *

SQL = ROOT / "sql"; DB = ROOT / "db" / "boreholes.duckdb"
CHECKS = re.findall(r"-- name: (\w+) \| (\w+)\n(.*?);", (SQL / "qaqc.sql").read_text(), re.S)

def run_checks(con, schema):
    out = []
    for name, level, q in CHECKS:
        d = con.sql(q.format(s=schema, tol=QC_TOL)).df(); d.insert(0, "check", name); d.insert(1, "severity", level); out.append(d)
    return pd.concat(out, ignore_index=True)

def self_test():
    """Plant one fault per ERROR check and confirm each is caught."""
    con = duckdb.connect(); con.execute((SQL / "schema.sql").read_text())
    con.execute("INSERT INTO raw.collar VALUES ('A',1,0,0,100,150,5),('A',1,9,9,100,100,5),('B',1,1,1,NULL,100,9),('C',1,2,2,100,100,9),('D',1,2,2,100,100,9)")
    con.execute("INSERT INTO raw.interval VALUES ('A',0,3,'x'),('A',2,8,'x'),('B',4,4,'x'),('Z',0,1,'x'),('D',0,1,'x'),('D',3,4,'x')")
    missed = {n for n, *_ in CHECKS} - set(run_checks(con, "raw").check); assert not missed, f"checks that caught nothing: {missed}"

if __name__ == "__main__":
    self_test()
    ids = {"Location ID": str, "Name": str, "Borehole_Name": str}
    rd = lambda f: pd.read_csv(IN / f, sep="\t", encoding="latin1", dtype=ids)
    b, i = rd("Boreholes.txt"), rd("Intervals.txt"); b["Name"] = b.Name.str.strip(); i["Borehole_Name"] = i.Borehole_Name.str.strip()
    loc, f, qc = (pd.read_csv(CSV / n, dtype=ids, keep_default_na=False) for n in ("Location Details.csv", "Field Geological Descriptions.csv", "collar_rl_qc.csv"))
    raw_c = b[["Name", "Source_ID", "E_10TM83", "N_10TM83", "El_DR_masl"]].merge(qc[["Location ID", "DEM RL"]], left_on="Name", right_on="Location ID").drop(columns="Location ID").merge(b[["Name", "Total_Depth_m"]])
    raw_i = i[["Borehole_Name", "From_Depth_mbgs", "To_Depth_mbgs", "Pri_Material"]]
    cl_c = loc.merge(qc[["Location ID", "Source_ID", "DEM RL"]])[["Location ID", "Source_ID", "Easting", "Northing", "Ground Level", "DEM RL", "Final Depth"]]
    cl_i = f[["Location ID", "Depth Top", "Depth Base", "Geology Code", "Geology Code 2", "Description"]]
    DB.parent.mkdir(exist_ok=True); DB.unlink(missing_ok=True); con = duckdb.connect(str(DB)); con.execute((SQL / "schema.sql").read_text())
    for t, d in (("raw.collar", raw_c), ("raw.interval", raw_i), ("clean.collar", cl_c), ("clean.interval", cl_i)): con.execute(f"INSERT INTO {t} SELECT * FROM d")
    res = pd.concat([run_checks(con, s).assign(dataset=s) for s in ("raw", "clean")]).sort_values(["dataset", "check", "hole_id", "detail"])   # stable order for Git
    con.execute("CREATE TABLE qaqc_findings AS SELECT dataset, severity, \"check\", hole_id, detail FROM res")
    s = res.groupby(["check", "dataset"]).size().unstack(fill_value=0).reindex([n for n, *_ in CHECKS], fill_value=0).reindex(columns=["raw", "clean"], fill_value=0)
    s.insert(0, "severity", [l for _, l, _ in CHECKS]); s.to_csv(ROOT / "db" / "qaqc_summary.csv"); res.to_csv(ROOT / "db" / "qaqc_findings.csv", index=False)
    con.close(); print(len(cl_c), "collars,", len(cl_i), "intervals\n", s.to_string())
    if ((s.severity == "ERROR") & (s.clean > 0)).any(): sys.exit("Clean data has errors")
