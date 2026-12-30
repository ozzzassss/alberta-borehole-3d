"""Rebuild everything from the raw files: python run_all.py"""
import subprocess, sys, time
from pathlib import Path

SCRIPTS = Path(__file__).resolve().parent / "scripts"
STEPS = [("01_clean_qc.py",), ("02_geometry.py",), ("03_build_dxf.py", "75"), ("05_database.py",), ("06_geostats.py",),
         ("07_leapfrog.py",), ("04_report.py",), ("08_images.py",)]   # 04 reads the results of 05 and 06

results = []
for step in STEPS:
    t = time.time(); r = subprocess.run([sys.executable, *step], cwd=SCRIPTS, capture_output=True, text=True, encoding="utf-8", errors="replace")
    results.append((step[0], r.returncode == 0, time.time() - t)); print(f"{'PASS' if results[-1][1] else 'FAIL'}  {step[0]:<18} {results[-1][2]:6.1f} s", flush=True)
    if r.returncode: print(r.stdout[-1500:], r.stderr[-3000:]); break      # later steps need this one
print(f"\n{sum(ok for _, ok, _ in results)} of {len(STEPS)} steps passed")
sys.exit(not (len(results) == len(STEPS) and all(ok for _, ok, _ in results)))
