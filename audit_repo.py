"""Pre-upload check: python audit_repo.py. Needs Git installed; does not create a repository."""
import re, subprocess, sys, tempfile
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parent; bad, warn = [], []
with tempfile.TemporaryDirectory() as t:           # a throwaway index, so .gitignore is applied exactly as Git will
    subprocess.run(["git", "init", "-q", "--bare", t], check=True)
    out = subprocess.run(["git", f"--git-dir={t}", f"--work-tree={ROOT}", "ls-files", "-o", "-z", "--exclude-standard"], cwd=ROOT, check=True, capture_output=True).stdout
files = sorted(f for f in out.decode("utf-8").split("\0") if f); size = {f: (ROOT / f).stat().st_size / 1e6 for f in files}

for f, mb in size.items():
    if mb > 50: bad.append(f"over 50 MB: {f} ({mb:.1f} MB)")
    elif mb > 20: warn.append(f"over 20 MB: {f} ({mb:.1f} MB)")

docs = {n: (ROOT / n).read_text(encoding="utf-8") for n in ("README.md",)}; links = 0
for n, text in docs.items():
    for link in re.findall(r"\]\(([^)#]+)\)", text):
        if link.startswith("http"): continue
        links += 1; p = ((ROOT / n).parent / link).resolve()
        if not p.is_relative_to(ROOT) or p.relative_to(ROOT).as_posix() not in size: bad.append(f"{n} links to a file Git will not upload: {link}")
if re.search(r"Borehole3D_Model_(HQ|VE75|VE5)\b", docs["README.md"]): bad.append("README.md mentions a deleted model")
bad += [f"deprecated file present: {f}" for f in files if re.search(r"Borehole3D_Model_(HQ|VE75|VE5)\b|surfaces/(CLAY|SAND)_(Top|Base)", f)]

q, s, cv = (pd.read_csv(ROOT / f) for f in ("db/qaqc_summary.csv", "surfaces/surface_summary.csv", "geostats/loocv_summary.csv")); e = q.severity == "ERROR"; cv = cv.set_index("Method")
facts = {"raw errors": q.raw[e].sum(), "clean warnings": q.clean[~e].sum(), "total volume": f"{s.Volume_Mm3.sum():,.0f}",
         "kriging RMSE": f"{cv.RMSE_m['Kriging, spherical']:.2f}", "TIN RMSE": f"{cv.RMSE_m['Linear TIN']:.2f}"}
bad += [f"{n} does not state the current {k} ({v})" for n, text in docs.items() for k, v in facts.items() if str(v) not in text]

tree = {}
for f in files: tree.setdefault(f.rpartition("/")[0] or ".", []).append(f.rpartition("/")[2])
for d, fs in sorted(tree.items()): print(f"{d}/  ({sum(size[f if d == '.' else d + '/' + f] for f in fs):.1f} MB)"); [print("   ", f) for f in fs]
print(f"\n{len(files)} files, {sum(size.values()):.1f} MB; {links} links and {len(facts)} headline numbers checked")
for w in warn: print("WARN ", w)
for b in bad: print("FAIL ", b)
print("AUDIT FAILED" if bad else "AUDIT PASSED")
if not bad: print("""
Create an empty repository named alberta-borehole-3d on GitHub (no README or licence), then run:
  git init -b main
  git add .
  git commit -m "3D borehole and stratigraphic model, Alberta"
  git remote add origin https://github.com/ozzzassss/alberta-borehole-3d.git
  git push -u origin main""")
sys.exit(bool(bad))
