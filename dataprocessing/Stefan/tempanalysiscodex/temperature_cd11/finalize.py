import csv
import json
import re
import sqlite3

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from inspect_runs import DB, OUT
from preview import ident, temperature

rows = json.loads((OUT / "run_details.json").read_text(encoding="utf-8"))
index = {r["run_id"]: r for r in rows}
z = np.load(OUT / "preview_data.npz")

groups = {
    50: {"thermal": [2752, 2754, 2762, 2764, 2766, 2768], "before": [2751], "standalone": [2743, 2794, 2795], "label": "inferred from surrounding runs"},
    100: {"thermal": [2802, 2804, 2808, 2820, 2822], "before": [2801], "standalone": [2836], "label": "2802/2804/2808 inferred; 2820/2822 explicit"},
    200: {"thermal": [2839, 2841, 2843], "before": [2838], "standalone": [2861], "label": "explicit"},
    400: {"thermal": [2864, 2866], "before": [2863], "standalone": [2881], "label": "explicit"},
    700: {"thermal": [2890, 2892, 2898, 2900, 2910, 2912], "before": [2889, 2895], "standalone": [2909, 2925], "label": "explicit; split 16/17 October configurations"},
    30: {"thermal": [2934, 2936, 2938, 2940], "before": [2931], "standalone": [2970], "label": "explicit; preceding calibration labeled cooling around 50 mK"},
}

for r in rows:
    r["nominal_mK"] = temperature(r["experiment"])
    r["temperature_label_candidates_mK"] = [int(s) for s in re.findall(r"(\d+)m[kK]", r["experiment"])]
    if r["run_id"] in groups[50]["thermal"]:
        r.update(context_mK=50, temperature_assignment="inferred from surrounding runs")
    if r["run_id"] in [2802, 2804, 2808]:
        r.update(context_mK=100, temperature_assignment="inferred from preceding 100 mK mechanical sweep")
(OUT / "run_details.json").write_text(json.dumps(rows, indent=2), encoding="utf-8")

fig, axes = plt.subplots(2, 3, figsize=(14, 8), constrained_layout=True)
for ax, temp in zip(axes.flat, [50, 100, 200, 400, 700, 30]):
    for rid in groups[temp]["thermal"]:
        if rid in [2934, 2936]:
            continue
        style = "--" if rid in [2910, 2912] else "-"
        label = str(rid) + ("*" if index[rid]["nominal_mK"] is None else "")
        ax.plot(z[f"r{rid}_freq"] / 1000, z[f"r{rid}_psd"] / 1e-15, style, label=label, alpha=.9)
    title = f"T = {temp} mK" + (" (inferred)" if temp == 50 else "")
    limits = (-4.5, -1.5) if temp == 30 else (-3, 5.5) if temp == 700 else (-3, 3)
    ax.set(title=title, xlabel="Stored frequency offset (kHz)", ylabel="Stored PSD (fW/Hz)", xlim=limits)
    ax.legend(fontsize=8, ncol=2)
    ax.grid(alpha=.2)
fig.savefig(OUT / "thermal_spectra.png", dpi=160)
plt.close(fig)

fig, ax = plt.subplots(figsize=(8, 4.5), constrained_layout=True)
for rid in groups[30]["thermal"]:
    ax.semilogy(z[f"r{rid}_freq"] / 1000, z[f"r{rid}_psd"], label=str(rid))
ax.set(title="T = 30 mK: narrow-spike acquisitions and later spectra", xlabel="Stored frequency offset (kHz)", ylabel="Stored PSD (W/Hz)", xlim=(-5, 1))
ax.legend()
ax.grid(alpha=.2)
fig.savefig(OUT / "30mK_anomalies.png", dpi=160)
plt.close(fig)

calibrations = {}
aux_grid = {}
with sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True) as c:
    c.execute("PRAGMA query_only=ON")
    for temp, group in groups.items():
        for rid in group["before"]:
            name = c.execute("SELECT result_table_name FROM runs WHERE run_id=?", (rid,)).fetchone()[0]
            a = np.array(c.execute(f"SELECT drive_mag,QDAC_ch06_dc_constant_V,G FROM {ident(name)} WHERE G IS NOT NULL ORDER BY id").fetchall(), dtype=float)
            drive = a[-1, 0]
            a = a[a[:, 0] == drive]
            calibrations[str(rid)] = {"context_mK": temp, "recorded_temperature_label": index[rid]["nominal_mK"], "final_drive_parameter": float(drive), "points": len(a), "peak_G_S": float(a[:, 2].max()), "gate_at_peak_V": float(a[np.argmax(a[:, 2]), 1]), "gate_V": a[:, 1].tolist(), "G_S": a[:, 2].tolist()}
            print("PRECEDING", rid, temp, "mK context", len(a), "points; peak", a[:, 2].max() * 1e6, "uS", flush=True)
        for rid in group["thermal"][:1]:
            aux = rid + 1
            name = c.execute("SELECT result_table_name FROM runs WHERE run_id=?", (aux,)).fetchone()[0]
            a = np.array(c.execute(f"SELECT time_param,freq_param,Voltage_fft FROM {ident(name)} WHERE Voltage_fft IS NOT NULL ORDER BY id LIMIT 3").fetchall(), dtype=float)
            aux_grid[str(aux)] = {"raw_df_Hz": float(a[1, 1] - a[0, 1]), "first_freq_Hz": float(a[0, 1]), "voltage_parameter": "Voltage_fft", "temperature_context_mK": temp}
            print("RAW AUX", aux, aux_grid[str(aux)], flush=True)
(OUT / "preceding_conductance.json").write_text(json.dumps(calibrations, indent=2), encoding="utf-8")
(OUT / "selection.json").write_text(json.dumps({"database": str(DB), "dates": ["2024-10-16", "2024-10-17"], "groups": groups, "raw_aux_grid": aux_grid, "empty_thermal_runs": [2818, 2932], "anomalous_thermal_runs": [2934, 2936]}, indent=2), encoding="utf-8")

fig, axes = plt.subplots(2, 3, figsize=(12, 7), constrained_layout=True)
for ax, temp in zip(axes.flat, [50, 100, 200, 400, 700, 30]):
    for rid in groups[temp]["before"]:
        r = calibrations[str(rid)]
        ax.plot(r["gate_V"], np.array(r["G_S"]) * 1e6, label=str(rid))
    ax.set(title=f"T = {temp} mK" + (" (cooling context)" if temp == 30 else ""), xlabel="Gate 6 voltage (V)", ylabel="Stored conductance (µS)", xlim=(-1.230, -1.226))
    ax.legend(fontsize=8)
    ax.grid(alpha=.2)
fig.savefig(OUT / "preceding_conductance.png", dpi=160)
plt.close(fig)

with (OUT / "run_index.csv").open("w", newline="", encoding="utf-8") as f:
    cols = ["run_id", "start_local", "nominal_mK", "context_mK", "temperature_assignment", "experiment", "n_psd", "n_spectra", "n_freq", "floor_W_Hz", "peak_W_Hz", "peak_offset_Hz", "n_conductance", "G_max_S", "gate_at_G_max"]
    w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
