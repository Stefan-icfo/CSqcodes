import json
import math
import sqlite3
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np

from inspect_runs import DB, OUT
from preview import ident, walk

ROOT = OUT.parents[2]
PDF_DIR = ROOT / "output" / "pdf"
PDF_PATH = PDF_DIR / "CD11_D7_C1_spectra_CB_positions_2024-10-16_17_raw_numbered.pdf"
CACHE = OUT / "maps_cache"
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "pdf.fonttype": 42, "font.family": "DejaVu Sans"})


def setting(settings, ch):
    suffix = f"/ch{ch:02d}/parameters/dc_constant_V"
    values = [v for k, v in settings.items() if "QDAC" in k and k.endswith(suffix)]
    if len(values) != 1:
        raise ValueError(f"Expected one snapshot gate {ch}: {values}")
    return float(values[0])


def category(r):
    name = r["experiment"]
    return "Thermal" if "thermal" in name else "Cross-cap" if "crosscap" in name else "Driven"


def stamp(text):
    return datetime.fromisoformat(text).strftime("%d Oct %H:%M")


def age_label(delta):
    side = "after" if delta > 0 else "before"
    minutes = abs(delta) / 60
    return f"{minutes:.1f} min {side}" if minutes < 90 else f"{minutes / 60:.1f} h {side}"


def load_raw(c, r, times):
    rid = r["run_id"] + 1
    table, experiment = c.execute("SELECT r.result_table_name,e.name FROM runs r JOIN experiments e ON e.exp_id=r.exp_id WHERE r.run_id=?", (rid,)).fetchone()
    assert experiment == r["experiment"] + "_aux", (rid, experiment, r["experiment"])
    path = CACHE / f"raw_map_{rid}.npz"
    if path.exists():
        with np.load(path) as data:
            freq, raw_times, voltage = data["freq"], data["time"], data["voltage"]
    else:
        a = np.array(c.execute(f"SELECT time_param,freq_param,Voltage_fft FROM {ident(table)} WHERE Voltage_fft IS NOT NULL ORDER BY id").fetchall(), dtype=float)
        raw_times, it = np.unique(a[:, 0], return_inverse=True)
        freq, jf = np.unique(a[:, 1], return_inverse=True)
        assert len(a) == len(raw_times) * len(freq)
        assert len(np.unique(it * len(freq) + jf)) == len(a)
        voltage = np.full((len(raw_times), len(freq)), np.nan)
        voltage[it, jf] = a[:, 2]
        assert np.all(np.isfinite(voltage)) and np.all(voltage >= 0)
        np.savez_compressed(path, freq=freq, time=raw_times, voltage=voltage)
    assert np.array_equal(times, raw_times)
    assert np.allclose(np.diff(freq), np.median(np.diff(freq)), rtol=1e-7, atol=1e-7)
    assert np.allclose(np.diff(raw_times), np.median(np.diff(raw_times)))
    print("RAW", rid, voltage.shape, "df_Hz", float(np.median(np.diff(freq))), flush=True)
    return {"raw_run": rid, "raw_freq": freq, "raw_voltage": voltage}


def load_data(rows, temp):
    CACHE.mkdir(exist_ok=True)
    candidates, spectra = [], []
    with sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True) as c:
        c.execute("PRAGMA query_only=ON")
        for r in rows:
            rid = r["run_id"]
            if not (r.get("n_conductance", 0) or (r["experiment"].startswith("spectrum") and "aux" not in r["experiment"] and r.get("n_psd", 0))):
                continue
            table, snap = c.execute("SELECT result_table_name,snapshot FROM runs WHERE run_id=?", (rid,)).fetchone()
            settings = dict(walk(json.loads(snap)))
            gates = {ch: setting(settings, ch) for ch in range(1, 7)}
            thermal = temp[rid]
            base = {"run_id": rid, "experiment": r["experiment"], "start_local": r["start_local"], "start_ts": thermal["run_start_utc_s"], "gates": gates, "temperature": thermal, "table": table}
            if r.get("n_conductance", 0):
                cols = r["columns"]
                if "drive_mag" in cols:
                    a = np.array(c.execute(f"SELECT drive_mag,QDAC_ch06_dc_constant_V,G FROM {ident(table)} WHERE G IS NOT NULL ORDER BY id").fetchall(), dtype=float)
                    level = a[-1, 0]
                    a = a[a[:, 0] == level]
                    x, y = a[:, 1], a[:, 2]
                    source = f"auxiliary scan, final drive slice {level * 1e6:.2f} uV"
                else:
                    a = np.array(c.execute(f"SELECT QDAC_ch06_dc_constant_V,G FROM {ident(table)} WHERE G IS NOT NULL ORDER BY id").fetchall(), dtype=float)
                    x, y = a.T
                    source = "standalone conductance scan"
                order = np.argsort(x)
                x, y = x[order], y[order]
                assert np.all(np.diff(x) > 0)
                peak = int(np.argmax(y))
                complete = bool(0 < peak < len(y) - 1 and max(y[0], y[-1]) < .5 * y[peak])
                tmin, tmax = thermal["T_min_mK"], thermal["T_max_mK"]
                tmean = thermal["T_mean_mK"]
                stable = tmean is not None and thermal["valid_completion_timestamp"] and tmax - tmin <= max(2, .01 * tmean)
                end = datetime.fromisoformat(thermal["end_local"]).timestamp() if thermal["valid_completion_timestamp"] else base["start_ts"]
                candidates.append({**base, "x": x, "y": y, "peak": peak, "complete": complete, "stable": stable, "source": source, "end_ts": end})
            else:
                path = CACHE / f"map_{rid}.npz"
                if path.exists():
                    data = np.load(path)
                    freq, times, matrix = data["freq"], data["time"], data["psd"]
                else:
                    a = np.array(c.execute(f"SELECT time_param,freq_param,psd FROM {ident(table)} WHERE psd IS NOT NULL ORDER BY id").fetchall(), dtype=float)
                    times, it = np.unique(a[:, 0], return_inverse=True)
                    freq, jf = np.unique(a[:, 1], return_inverse=True)
                    assert len(a) == len(times) * len(freq)
                    flat = it * len(freq) + jf
                    assert len(np.unique(flat)) == len(a)
                    matrix = np.full((len(times), len(freq)), np.nan)
                    matrix[it, jf] = a[:, 2]
                    assert np.all(np.isfinite(matrix)) and np.all(matrix >= 0)
                    np.savez_compressed(path, freq=freq, time=times, psd=matrix)
                assert len(freq) == r["n_freq"] and len(times) == r["n_spectra"]
                raw = load_raw(c, r, times)
                spectra.append({**base, "freq": freq, "time": times, "psd": matrix, **raw, "category": category(r)})
    pairs = []
    for s in spectra:
        ts = s["start_ts"]
        tg = s["temperature"]["T_mean_mK"]
        voltage = s["gates"][6]
        eligible = []
        for g in candidates:
            same_gates = max(abs(s["gates"][ch] - g["gates"][ch]) for ch in range(1, 6)) <= .0001
            same_temp = g["temperature"]["T_mean_mK"] is not None and abs(g["temperature"]["T_mean_mK"] - tg) <= max(2, .01 * tg)
            contains = g["x"][0] <= voltage <= g["x"][-1]
            if g["complete"] and g["stable"] and same_gates and same_temp and contains:
                distance = max(g["start_ts"] - ts, ts - g["end_ts"], 0)
                midpoint = .5 * (g["start_ts"] + g["end_ts"])
                eligible.append((distance, abs(midpoint - ts), g))
        if not eligible:
            raise ValueError(f"No complete, stable same-temperature CB peak for spectrum {s['run_id']} at {tg} mK, gate {voltage} V")
        eligible.sort(key=lambda v: (v[0], v[1], v[2]["run_id"]))
        g = eligible[0][2]
        value = float(np.interp(voltage, g["x"], g["y"]))
        gp, xp = float(g["y"][g["peak"]]), float(g["x"][g["peak"]])
        delta = .5 * (g["start_ts"] + g["end_ts"]) - ts
        notes = []
        if s["run_id"] in (2934, 2936):
            notes.append("Anomalous near-zero spike; retained as recorded.")
        if not s["temperature"]["valid_completion_timestamp"]:
            notes.append("Spectrum temperature uses run start; completion timestamp is inconsistent.")
        if abs(delta) > 6 * 3600:
            notes.append("CB peak is from the previous day; overnight charge drift may shift its position.")
        if s["temperature"]["nominal_label_mK"] is not None and abs(s["temperature"]["nominal_label_mK"] - tg) > max(3, .05 * tg):
            notes.append(f"Run-name temperature {s['temperature']['nominal_label_mK']} mK differs from the minute log.")
        pairs.append({"spectrum": s, "conductance": g, "G_at_snapshot_S": value, "G_fraction": value / gp, "delta_gate_uV": (voltage - xp) * 1e6, "delta_time_s": delta, "notes": notes})
        print("PAIR", s["run_id"], f"T={tg:.2f}", "CB", g["run_id"], f"T={g['temperature']['T_mean_mK']:.2f}", "ch06", voltage, "fraction", round(value / gp, 3), age_label(delta), flush=True)
    return pairs, candidates


def frequency_limits(s):
    f = s["freq"] / 1000
    p = s["psd"].mean(axis=0)
    smooth = np.convolve(np.pad(p, (3, 3), mode="edge"), np.ones(7) / 7, mode="valid")
    floor = np.percentile(smooth, 25)
    contrast = smooth.max() - floor
    mask = smooth > floor + .22 * contrast
    edges = np.diff(np.r_[False, mask, False].astype(int))
    segments = [(a, b) for a, b in zip(np.where(edges == 1)[0], np.where(edges == -1)[0]) if smooth[a:b].max() >= floor + .5 * contrast]
    active = np.concatenate([f[a:b] for a, b in segments]) if segments else np.array([])
    if not len(active):
        return float(f[0]), float(f[-1])
    lo, hi = float(active.min() - .65), float(active.max() + .65)
    if hi - lo < 2:
        mid = .5 * (lo + hi)
        lo, hi = mid - 1, mid + 1
    return max(float(f[0]), lo), min(float(f[-1]), hi)


def footer(fig, page, section):
    fig.text(.06, .028, "CD11_D7_C1.db | 16-17 October 2024 | MC plate minute log", fontsize=7, color="0.4")
    fig.text(.94, .028, f"{section} | {page}", ha="right", fontsize=7, color="0.4")


def cover(pdf, pairs, candidates):
    fig = plt.figure(figsize=(11.69, 8.27))
    fig.text(.07, .91, "CD11_D7_C1: spectra and Coulomb-blockade positions", fontsize=18, weight="bold", color="#17344d")
    fig.text(.07, .855, "16-17 October 2024 | 72 spectrum maps paired with 1D conductance peaks", fontsize=11)
    lines = [
        "Spectra are numbered 1-72 in page order. Titles and the index retain the main and raw auxiliary run IDs.",
        "Maps use raw auxiliary Voltage_fft at full frequency resolution (0.419 Hz), preserving all saved time rows.",
        "The red line and dot mark snapshot ch06. G/G_peak is interpolated on the measured conductance curve.",
        "Temperatures come from the minute MC plate log, aligned in UTC. Colors show raw FFT voltage in uV, linearly.",
        "Pairing chooses the closest complete, stable-temperature peak with matching gates 1-5 (within 0.1 mV).",
        "Temperature agreement: within 2 mK or 1%, whichever is larger. Mixed-temperature conductance scans are excluded.",
        "Auxiliary conductance runs are plotted as 1D final-drive slices. All conductances use their stored normalization.",
    ]
    for i, line in enumerate(lines):
        fig.text(.07, .795 - .030 * i, line, fontsize=9)
    ax = fig.add_axes([.07, .31, .86, .23])
    ax.axis("off")
    table = ax.table(cellText=[
        ["~50 mK", "45.89 mK", "16 Oct"], ["100 mK", "99.97-100.06 mK", "16 Oct"],
        ["200 mK", "199.74-199.88 mK", "16 Oct"], ["400 mK", "399.14-399.40 mK", "16 Oct"],
        ["700 mK", "699.63-700.37 mK", "16-17 Oct"], ["30 mK", "30.29-30.49 mK", "17 Oct"],
    ], colLabels=["Nominal thermal block", "Measured MC plate during spectra", "Date"], cellLoc="left", colLoc="left", bbox=[0, 0, 1, 1])
    style_table(table, 9)
    notes = [
        "Matching notes: the first auxiliary scan (2751) lacks a full peak; the 45.9 mK maps use complete standalone peaks.",
        "The 30 mK maps use run 2970 at 29.0 mK. Earlier run 2931 was still at 42-45 mK during cooldown.",
        "At 700 mK on 17 Oct, the nearest stable-temperature peak is run 2909 from the previous afternoon.",
        "Run 2925 is closer in time but cools from 700 to 653 mK. The previous-day peak is explicitly flagged on each map.",
        "Runs 2934/2936 with anomalous narrow spikes are included. Empty spectrum tables have no map and are omitted.",
    ]
    for i, line in enumerate(notes):
        fig.text(.07, .25 - .032 * i, line, fontsize=8.5, color="0.3")
    footer(fig, 1, "Overview")
    pdf.savefig(fig)
    plt.close(fig)


def style_table(table, size):
    table.auto_set_font_size(False)
    table.set_fontsize(size)
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor("#d4dde3")
        cell.set_linewidth(.35)
        if row == 0:
            cell.set_facecolor("#17344d")
            cell.set_text_props(color="white", weight="bold")
        else:
            cell.set_facecolor("#f0f4f7" if row % 2 else "white")


def map_page(pdf, chunk, page, label):
    fig = plt.figure(figsize=(11.69, 8.27))
    fig.text(.07, .956, f"{label} spectra | frequency-time maps and CB operating positions", fontsize=13, weight="bold", color="#17344d")
    for row, pair in enumerate(chunk):
        s, g = pair["spectrum"], pair["conductance"]
        bottom = .62 if row == 0 else .19
        ax = fig.add_axes([.07, bottom, .48, .235])
        cx = fig.add_axes([.71, bottom, .235, .235])
        cbax = fig.add_axes([.566, bottom, .013, .235])
        tm = s["temperature"]["T_mean_mK"]
        gt = g["temperature"]["T_mean_mK"]
        lo, hi = frequency_limits(s)
        raw_freq = s["raw_freq"] / 1000
        df = float(np.median(np.diff(raw_freq)))
        visible = (raw_freq + df / 2 >= lo) & (raw_freq - df / 2 <= hi)
        f = raw_freq[visible]
        dt = float(np.median(np.diff(s["time"])))
        extent = [f[0] - df / 2, f[-1] + df / 2, s["time"][0] - dt / 2, s["time"][-1] + dt / 2]
        mesh = ax.imshow(s["raw_voltage"][:, visible] * 1e6, origin="lower", aspect="auto", interpolation="none", extent=extent, cmap="inferno", vmin=0, vmax=float(s["raw_voltage"].max() * 1e6))
        ax.set(xlim=(lo, hi), xlabel="Frequency offset (kHz)", ylabel="Saved time_param (s)")
        ax.set_title(f"Spectrum {pair['spectrum_number']} | runs {s['run_id']}/{s['raw_run']} | T_MC = {tm:.2f} mK\n{stamp(s['start_local'])} | {s['category']} | raw df = {df * 1000:.3f} Hz", loc="left", pad=8)
        colorbar = fig.colorbar(mesh, cax=cbax)
        colorbar.set_label(r"Raw FFT voltage ($\mu$V)", fontsize=8)
        colorbar.ax.tick_params(labelsize=7)
        voltage = s["gates"][6]
        peak_g = g["y"][g["peak"]]
        cx.plot(g["x"], g["y"] * 1e6, color="#247394", lw=1.3)
        cx.axvline(voltage, color="#c72c38", lw=1, ls="--")
        cx.scatter([voltage], [pair["G_at_snapshot_S"] * 1e6], color="#c72c38", s=24, zorder=4)
        peak_x = g["x"][g["peak"]]
        span = max(.0008, (g["x"][-1] - g["x"][0]) * .48)
        cx.set(xlim=(max(g["x"][0], min(peak_x - span, voltage - .0002)), min(g["x"][-1], max(peak_x + span, voltage + .0002))), ylim=(-.04 * peak_g * 1e6, 1.15 * peak_g * 1e6), xlabel="Gate 6 voltage (V)", ylabel=r"Stored conductance ($\mu$S)")
        cx.ticklabel_format(axis="x", useOffset=False, style="plain")
        cx.locator_params(axis="x", nbins=4)
        cx.grid(alpha=.18)
        cx.set_title(f"CB peak {g['run_id']} | T_MC = {gt:.2f} mK\n{stamp(g['start_local'])} | {age_label(pair['delta_time_s'])}", loc="left", pad=8)
        flank = "rising flank" if pair["delta_gate_uV"] < 0 else "falling flank" if pair["delta_gate_uV"] > 0 else "peak"
        fig.text(.07, bottom - .076, f"Snapshot ch06 = {voltage:.7f} V | G/G_peak = {pair['G_fraction']:.3f} | delta V from peak = {pair['delta_gate_uV']:+.0f} uV ({flank})", fontsize=8.5)
        fig.text(.07, bottom - .104, f"CB temperature {g['temperature']['T_min_mK']:.2f}-{g['temperature']['T_max_mK']:.2f} mK | {g['source']}", fontsize=8, color="0.3")
        if pair["notes"]:
            fig.text(.07, bottom - .131, " ".join(pair["notes"]), fontsize=7.7, color="#9e2633")
        pair["pdf_page"] = page
    footer(fig, page, label)
    pdf.savefig(fig)
    plt.close(fig)


def index_pages(pdf, pairs, first):
    for k in range(0, len(pairs), 24):
        page = first + k // 24
        fig = plt.figure(figsize=(11.69, 8.27))
        fig.text(.07, .92, "Spectrum numbers, run index and operating positions", fontsize=16, weight="bold", color="#17344d")
        fig.text(.07, .865, "G/G_peak is interpolated on the paired measured curve. Temps are MC plate values; gate 6 is from the spectrum snapshot.", fontsize=9)
        data = []
        for p in pairs[k:k + 24]:
            s, g = p["spectrum"], p["conductance"]
            data.append([str(p["spectrum_number"]), str(s["run_id"]), str(s["raw_run"]), s["category"], f"{s['temperature']['T_mean_mK']:.2f}", str(g["run_id"]), f"{g['temperature']['T_mean_mK']:.2f}", age_label(p["delta_time_s"]), f"{s['gates'][6]:.7f}", f"{p['G_fraction']:.3f}", str(p["pdf_page"])])
        ax = fig.add_axes([.07, .14, .87, .67])
        ax.axis("off")
        table = ax.table(cellText=data, colLabels=["No.", "Run", "Raw run", "Type", "T (mK)", "CB run", "CB T (mK)", "CB time", "ch06 (V)", "G/G_peak", "Page"], colWidths=[.04, .06, .07, .085, .075, .065, .095, .165, .13, .105, .045], cellLoc="left", colLoc="left", bbox=[0, 0, 1, 1])
        style_table(table, 7.5)
        footer(fig, page, "Run index")
        pdf.savefig(fig)
        plt.close(fig)


def main():
    rows = json.loads((OUT / "run_details.json").read_text(encoding="utf-8"))
    check = json.loads((OUT / "temperature_check.json").read_text(encoding="utf-8"))
    temp = {r["run_id"]: r for r in check["runs"]}
    pairs, candidates = load_data(rows, temp)
    rank = {"Thermal": 0, "Driven": 1, "Cross-cap": 2}
    pairs.sort(key=lambda p: (rank[p["spectrum"]["category"]], p["spectrum"]["start_ts"]))
    for number, pair in enumerate(pairs, 1):
        pair["spectrum_number"] = number
    PDF_DIR.mkdir(parents=True, exist_ok=True)
    with PdfPages(PDF_PATH, metadata={"Title": "CD11_D7_C1 numbered raw spectra and CB operating positions", "Author": "Scientific analysis", "Subject": "16-17 October 2024; full-resolution raw auxiliary FFT voltage; minute MC plate temperatures; QCoDeS snapshot ch06"}) as pdf:
        cover(pdf, pairs, candidates)
        page = 2
        for label in ("Thermal", "Driven", "Cross-cap"):
            group = [p for p in pairs if p["spectrum"]["category"] == label]
            for k in range(0, len(group), 2):
                map_page(pdf, group[k:k + 2], page, label)
                print("PAGE", page, label, [p["spectrum"]["run_id"] for p in group[k:k + 2]], flush=True)
                page += 1
        index_pages(pdf, pairs, page)
        page_count = pdf.get_pagecount()
    assert len(pairs) == 72 and len({p["spectrum"]["run_id"] for p in pairs}) == 72
    serial = []
    for p in pairs:
        s, g = p["spectrum"], p["conductance"]
        serial.append({"spectrum_number": p["spectrum_number"], "spectrum_run": s["run_id"], "raw_run": s["raw_run"], "raw_channel": "Voltage_fft", "raw_frequency_bins": len(s["raw_freq"]), "raw_bin_spacing_Hz": float(np.median(np.diff(s["raw_freq"]))), "time_rows": len(s["time"]), "kind": s["category"], "T_spectrum_mK": s["temperature"]["T_mean_mK"], "snapshot_ch06_V": s["gates"][6], "conductance_run": g["run_id"], "T_conductance_mK": g["temperature"]["T_mean_mK"], "T_conductance_min_mK": g["temperature"]["T_min_mK"], "T_conductance_max_mK": g["temperature"]["T_max_mK"], "G_at_snapshot_S": p["G_at_snapshot_S"], "G_fraction": p["G_fraction"], "delta_gate_uV": p["delta_gate_uV"], "delta_time_s": p["delta_time_s"], "pdf_page": p["pdf_page"], "notes": p["notes"]})
    audit = {"pdf": str(PDF_PATH), "database_read_only": str(DB), "maps": len(pairs), "pdf_pages": page_count, "rejected_conductance_runs": [{"run_id": g["run_id"], "complete_peak": g["complete"], "stable_temperature": g["stable"], "T_min_mK": g["temperature"]["T_min_mK"], "T_max_mK": g["temperature"]["T_max_mK"]} for g in candidates if not (g["complete"] and g["stable"])], "pairs": serial}
    (OUT / "atlas_pairing.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    print("OUTPUT", str(PDF_PATH), "pages", page_count, "bytes", PDF_PATH.stat().st_size, flush=True)


if __name__ == "__main__":
    main()
