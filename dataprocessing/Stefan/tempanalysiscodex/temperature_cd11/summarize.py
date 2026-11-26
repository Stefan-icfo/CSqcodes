import json
import numpy as np
from pathlib import Path

OUT = Path(__file__).resolve().parent
rows = json.loads((OUT / "run_details.json").read_text(encoding="utf-8"))


def setting(r, end):
    return next((v for k, v in r["settings"].items() if k.endswith(end)), None)


for r in rows:
    if "thermal" in r["experiment"] and r["experiment"].startswith("spectrum") and "aux" not in r["experiment"]:
        print("THERM", r["run_id"], r["nominal_mK"], r.get("n_psd", 0), "gateamp", r["metadata"].get("gateampatinstr"), "gate_on", setting(r, "zurich_sigouts1/parameters/on"), "demod3", {k.rsplit("/", 1)[-1]: v for k, v in r["settings"].items() if "zurich_demods3/parameters/" in k}, "ratio", r.get("psd_voltage_ratio"), "tmax", r.get("time_max"), flush=True)
    if "G" in r["columns"]:
        print("CONDUCTANCE", r["run_id"], r["start_local"][:19], r["experiment"], "n", r.get("n_conductance", 0), "peak_uS", r.get("G_max_S", 0) * 1e6, "gate", r.get("gate_at_G_max"), flush=True)
    temps = {k: v for k, v in r["settings"].items() if "temp" in k.lower() and "overtemperature" not in k.lower()}
    if temps:
        print("TEMPERATURE", r["run_id"], temps, flush=True)

z = np.load(OUT / "preview_data.npz")
for rid in [2794, 2795, 2836, 2861, 2881, 2909, 2925, 2970]:
    x, g = z[f"r{rid}_gate"], z[f"r{rid}_G"]
    baseline = float(np.median(g[np.abs(x - x[np.argmax(g)]) > .0012]))
    half = baseline + (g.max() - baseline) / 2
    ii = np.where(g > half)[0]
    lo = max(ii[0] - 1, 0)
    hi = min(ii[-1] + 1, len(x) - 1)
    xlo = float(np.interp(half, g[lo:lo + 2], x[lo:lo + 2]))
    xhi = float(np.interp(half, g[hi - 1:hi + 1][::-1], x[hi - 1:hi + 1][::-1]))
    print("FWHM", rid, "mV", 1000 * (xhi - xlo), flush=True)
