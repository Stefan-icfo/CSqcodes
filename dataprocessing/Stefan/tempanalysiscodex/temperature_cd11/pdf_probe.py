import importlib.util
import json
import shutil
from collections import Counter
from pathlib import Path

OUT = Path(__file__).resolve().parent
for name in ("reportlab", "pypdf", "pdfplumber", "fitz", "matplotlib"):
    print("PACKAGE", name, bool(importlib.util.find_spec(name)))
for name in ("pdftoppm", "pdflatex", "pdfinfo"):
    print("BINARY", name, shutil.which(name))
rows = json.loads((OUT / "run_details.json").read_text(encoding="utf-8"))
maps = [r for r in rows if r["experiment"].startswith("spectrum") and "aux" not in r["experiment"] and r.get("n_psd", 0)]
print("MAPS", len(maps), Counter("thermal" if "thermal" in r["experiment"] else "crosscap" if "crosscap" in r["experiment"] else "driven" for r in maps))
for r in rows:
    if r.get("n_conductance", 0):
        print("G", r["run_id"], r["start_local"], r["n_conductance"], r.get("gate_min"), r.get("gate_max"))
