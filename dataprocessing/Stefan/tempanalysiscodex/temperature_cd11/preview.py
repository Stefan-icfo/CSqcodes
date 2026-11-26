import csv
import json
import re
import sqlite3
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from inspect_runs import DB, OUT


def walk(obj, path=""):
    if isinstance(obj, dict):
        if "value" in obj and not isinstance(obj["value"], (dict, list)):
            yield path, obj["value"]
        for k, v in obj.items():
            if k != "value":
                yield from walk(v, path + "/" + str(k))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from walk(v, path + "/" + str(i))


def ident(name):
    return '"' + name.replace('"', '""') + '"'


def temperature(name):
    hits = re.findall(r"(\d+)m[kK]", name)
    return int(hits[0]) if hits else None


def main():
    runs = json.loads((OUT / "target_runs.json").read_text(encoding="utf-8"))
    targets = [r for r in runs if r["start_local"][:10] in ("2024-10-16", "2024-10-17") and (r["experiment"].startswith("spectrum") or r["experiment"].startswith("Conductance") or "mechanics_power_sweep" in r["experiment"])]
    stats, arrays = [], {}
    with sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True) as c:
        c.execute("PRAGMA query_only=ON")
        c.row_factory = sqlite3.Row
        allcols = [r[1] for r in c.execute("PRAGMA table_info(runs)")]
        meta_cols = [n for n in allcols if any(s in n.lower() for s in ("temp", "freq", "amp", "rbw", "burst", "reps", "filter", "sit", "dc_constant", "att", "script"))]
        for r in targets:
            rid, name = r["run_id"], r["experiment"]
            table = ident(r["result_table_name"])
            md = dict(c.execute("SELECT " + ",".join(map(ident, meta_cols)) + ",snapshot,run_description FROM runs WHERE run_id=?", (rid,)).fetchone())
            snap = json.loads(md.pop("snapshot") or "{}")
            desc = json.loads(md.pop("run_description") or "{}")
            md = {k: v for k, v in md.items() if v is not None}
            vals = dict(walk(snap))
            settings = {k: v for k, v in vals.items() if any(s in k.lower() for s in ("temperature", "triton", "dc_constant_v")) or ("oscs" in k and k.endswith("/freq")) or ("demods" in k and k.rsplit("/", 1)[-1] in ("freq", "rate", "timeconstant", "order", "oscselect", "enable")) or ("sigouts" in k and any(s in k for s in ("amplitudes", "enables", "/on")))}
            cols = [v[1] for v in c.execute(f"PRAGMA table_info({table})")]
            d = {"run_id": rid, "experiment": name, "start_local": r["start_local"], "end_local": r["end_local"], "nominal_mK": temperature(name), "metadata": md, "settings": settings, "columns": cols, "description": desc}
            if "psd" in cols:
                data = np.array(c.execute(f"SELECT time_param,freq_param,psd FROM {table} WHERE psd IS NOT NULL ORDER BY id").fetchall(), dtype=float)
                if data.size:
                    f = np.unique(data[:, 1])
                    p = np.array([data[data[:, 1] == v, 2].mean() for v in f])
                    arrays[f"r{rid}_freq"] = f
                    arrays[f"r{rid}_psd"] = p
                    t = np.unique(data[:, 0])
                    floor = np.median(p[np.abs(f) > 4000])
                    imax = np.argmax(p)
                    d.update(n_psd=len(data), n_spectra=len(t), n_freq=len(f), freq_min=float(f.min()), freq_max=float(f.max()), df=float(np.median(np.diff(f))), time_min=float(t.min()), time_max=float(t.max()), floor_W_Hz=float(floor), peak_W_Hz=float(p[imax]), peak_offset_Hz=float(f[imax]))
                    voltage = np.array(c.execute(f"SELECT time_param,freq_param,Voltage_fft_avg FROM {table} WHERE Voltage_fft_avg IS NOT NULL ORDER BY id").fetchall(), dtype=float)
                    if voltage.shape == data.shape:
                        assert np.array_equal(voltage[:, :2], data[:, :2])
                        rbw = float(md.get("rbw", 1))
                        d["psd_voltage_ratio"] = float(np.median(data[:, 2] * 50 * rbw / voltage[:, 2] ** 2))
            if "G" in cols:
                gate = next((v for v in cols if "dc_constant_V" in v), None)
                if gate:
                    data = np.array(c.execute(f"SELECT {ident(gate)},G FROM {table} WHERE G IS NOT NULL ORDER BY id").fetchall(), dtype=float)
                    if data.size:
                        arrays[f"r{rid}_gate"] = data[:, 0]
                        arrays[f"r{rid}_G"] = data[:, 1]
                        d.update(n_conductance=len(data), gate_parameter=gate, gate_min=float(data[:, 0].min()), gate_max=float(data[:, 0].max()), G_max_S=float(data[:, 1].max()), gate_at_G_max=float(data[np.argmax(data[:, 1]), 0]))
            stats.append(d)
            print(rid, name, {k: v for k, v in d.items() if k in ("n_psd", "n_spectra", "n_freq", "floor_W_Hz", "peak_W_Hz", "peak_offset_Hz", "psd_voltage_ratio", "G_max_S", "gate_at_G_max")}, "META", md, flush=True)
            (OUT / "run_details.json").write_text(json.dumps(stats, indent=2), encoding="utf-8")
            np.savez_compressed(OUT / "preview_data.npz", **arrays)
    thermal = [r for r in stats if "thermal" in r["experiment"] and not r["experiment"].endswith("aux") and "n_psd" in r]
    fig, axes = plt.subplots(2, 3, figsize=(14, 8), constrained_layout=True)
    for ax, temp in zip(axes.flat, [None, 100, 200, 400, 700, 30]):
        for r in thermal:
            if r["nominal_mK"] == temp:
                ax.plot(arrays[f"r{r['run_id']}_freq"] / 1000, arrays[f"r{r['run_id']}_psd"] / 1e-15, label=str(r["run_id"]))
        ax.set(title=f"T = {temp if temp else 'unlabeled (50 mK context)'} mK", xlabel="Stored frequency offset (kHz)", ylabel="Stored PSD (fW/Hz)", xlim=(-3, 3))
        ax.legend(fontsize=8, ncol=2)
        ax.grid(alpha=.2)
    fig.savefig(OUT / "thermal_spectra.png", dpi=160)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
    for r in stats:
        if r["experiment"].startswith("Conductance") and "n_conductance" in r:
            ax.plot(arrays[f"r{r['run_id']}_gate"], arrays[f"r{r['run_id']}_G"] * 1e6, label=f"{r['nominal_mK']} mK / {r['run_id']}")
    ax.set(xlabel="Gate 6 voltage (V)", ylabel="Conductance (µS)", title="Conductance: T = 30–700 mK")
    ax.legend(fontsize=8, ncol=2)
    ax.grid(alpha=.2)
    fig.savefig(OUT / "conductance.png", dpi=160)
    plt.close(fig)
    with (OUT / "run_index.csv").open("w", newline="", encoding="utf-8") as f:
        cols = ["run_id", "start_local", "nominal_mK", "experiment", "n_psd", "n_spectra", "n_freq", "floor_W_Hz", "peak_W_Hz", "peak_offset_Hz", "n_conductance", "G_max_S", "gate_at_G_max"]
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(stats)


if __name__ == "__main__":
    main()
