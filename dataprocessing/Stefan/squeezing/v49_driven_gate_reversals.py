"""Reproduce the v49 common-gate survey from the QCoDeS database (read-only).

Peak windows below identify features checked against full-band sweeps and the
available drive ladders. Frequencies are driven amplitude maxima. The direction
column describes the group of traces at one operating point, including its
strong-drive edge and, when available, the change in peak frequency with drive.
"""
import csv
import re
import sqlite3
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.ndimage import gaussian_filter1d


ROOT = Path(__file__).resolve().parents[3]
DB = Path("D:/databases CD12_B5_F4/CD12_B5_F4v49_15_12_25.db")
OUT = ROOT / "output" / "plots" / "v49_driven_gate"
STEM = "v49_frequency_vs_gate"
HARD, SOFT, GREY = "#a74914", "#11647e", "#64717a"
COLORS = {"hardening": HARD, "softening": SOFT, "undetermined": GREY}

# (accepted run IDs, peak search center and half-width in MHz, group direction).
# All rows of a ladder refer to the same feature. The wide -2 V response
# requires a larger search window than the other resonances.
GROUPS = [
    ((337, 338, 339, 340), 139.65, .21, "hardening"),
    ((343, 344, 345, 346), 139.65, .21, "hardening"),
    ((370, 371, 372, 373), 137.60, .18, "softening"),
    ((378, 379, 380, 381), 136.912, .026, "hardening"),
    ((386, 387, 388, 389), 136.419, .020, "undetermined"),
    ((394, 395, 396, 397), 134.945, .045, "hardening"),
    ((412, 414, 415), 138.705, .014, "undetermined"),
    ((425, 426, 427, 428), 137.66, .065, "hardening"),
    ((433, 434, 435, 436), 136.28, .030, "hardening"),
    ((441, 442, 443), 135.005, .045, "hardening"),
    ((448, 449, 450, 451), 134.85, .075, "hardening"),
    ((477,), 151.82, .65, "hardening"),
    ((492,), 158.407, .018, "undetermined"),
    ((521,), 151.82, .65, "hardening"),
    ((537, 538, 539, 540), 149.60, .13, "softening"),
    ((593,), 151.82, .65, "hardening"),
    ((609, 610, 611, 612), 149.90, .13, "softening"),
    ((637, 638, 639), 156.353, .022, "undetermined"),
    ((679, 680), 155.318, .025, "undetermined"),
]


def extract():
    lookup = {r: group for group in GROUPS for r in group[0]}
    traces, rows = {}, {}
    gates = ", ".join(f"r.qdac_ch{i:02d}_dc_constant_V" for i in range(1, 7))
    query = f"""SELECT r.run_id, r.result_table_name, e.name, {gates}
        FROM runs r JOIN experiments e ON e.exp_id = r.exp_id
        WHERE r.run_id BETWEEN 337 AND 681 AND r.parameters LIKE '%zurich_oscs0_freq%'
        ORDER BY r.run_id"""
    with sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True) as db:
        for rid, table, name, g1, g2, g3, g4, g5, gcs in db.execute(query):
            if not np.allclose([g3, g4, g5], g1, atol=1e-4):
                continue
            drive = float(re.search(r"simple_mech__([\d.]+)mV", name)[1])
            band = "lower" if rid < 477 or 513 <= rid <= 516 else "upper"
            note = "no independently resolved peak"
            if 513 <= rid <= 516:
                note = "separate +2 V revisit, sensor at 1.729 V, outside stepped lower-band sweep"
            row = dict(database=DB.stem, run_id=rid, band=band, common_gate_V=round(g1, 2),
                       g1_V=g1, g2_V=g2, g3_V=g3, g4_V=g4, g5_V=g5, sensor_gate_V=gcs,
                       drive_mV_at_instrument=drive, peak_MHz="", ladder_first_run="",
                       ladder_direction="", plotted_on_frequency_map=False, note=note)
            rows[rid] = row
            if rid not in lookup:
                continue
            runs, center, half_width, direction = lookup[rid]
            f, v = np.asarray(db.execute(
                f'SELECT zurich_oscs0_freq, V_r FROM "{table}" WHERE V_r IS NOT NULL ORDER BY id'
            ).fetchall()).T
            assert np.all(np.diff(f) > 0) and np.isfinite(v).all()
            # The acquisition programs the mechanical drive at the stored frequency.
            f = f / 1e6
            df = np.median(np.diff(f))
            y = gaussian_filter1d(v, max(.6, .0006 / df), mode="nearest")
            peak = np.argmax(np.where(abs(f - center) < half_width, y, -np.inf))
            peak_note = "isolated candidate, single survey" if rid == 492 else "resolved peak"
            row.update(peak_MHz=round(float(f[peak]), 7), ladder_first_run=runs[0],
                       ladder_direction=direction, plotted_on_frequency_map=(rid == runs[-1]),
                       note=peak_note)
            traces[rid] = f, y, peak
    assert set(lookup) == set(traces)
    return rows, traces


def frequency_map(ax, rows, band):
    intervals = [(1.2, 1.4), (1.4, 2.0)] if band == "lower" else [(-2.0, -1.4)]
    for (left, right), fill in zip(intervals, ["#eae4f2", "#f3eef7"]):
        ax.axvspan(left, right, color=fill, zorder=0)
        ax.plot([left, left, right, right], [.92, .95, .95, .92],
                transform=ax.get_xaxis_transform(), color="#806b94", lw=1.1)
    if band == "lower":
        ax.axvline(1.4, lw=.8, color="#ac99bc", linestyle=":", zorder=1)
    pts = [r for r in rows.values() if r["band"] == band and r["plotted_on_frequency_map"]]
    for r in pts:
        col = COLORS[r["ladder_direction"]]
        high_only = r["drive_mV_at_instrument"] == 75
        ax.plot(r["common_gate_V"], r["peak_MHz"], marker="D" if high_only else "o",
                ms=5.5, mec=col, mew=1.35, mfc="white" if high_only else col, zorder=3)
    ax.set_xlim(-2.18, 2.17)
    ax.set_ylim((133.85, 140.65) if band == "lower" else (148.15, 160.65))
    ax.set_yticks([134, 136, 138, 140] if band == "lower" else [150, 152, 154, 156, 158, 160])
    ticks = [-2, -1.4, -.8, -.4, 0, .4, .8, 1.2, 1.4, 2]
    ax.set_xticks(ticks, [f"{v:g}".replace("-", "\N{MINUS SIGN}") for v in ticks])
    ax.set_ylabel("Peak frequency (MHz)")
    ax.grid(axis="y", color="#dfe4e6", lw=.65, zorder=-1)
    ax.set_axisbelow(True)


def example(ax, traces, rows, strong, weak, limits, ticks, show_y=False):
    f0 = rows[strong]["peak_MHz"]
    col = COLORS[rows[strong]["ladder_direction"]]
    ax.axvline(0, color="#d3dadd", lw=.8, zorder=0)
    for rid in [weak, strong]:
        if rid is None:
            continue
        f, y, ipk = traces[rid]
        # Per-trace off-resonant voltage floor, measured at both sweep ends.
        n = max(4, len(y) // 20)
        bg = np.median(np.r_[y[:n], y[-n:]])
        x = (f - f0) * 1e3
        inside = (x > limits[0] - 3) & (x < limits[1] + 3)
        ax.plot(x[inside], ((y - bg) / (y[ipk] - bg))[inside],
                lw=1.4 if rid == strong else 1.1,
                ls="-" if rid == strong else "--", color=col if rid == strong else "#48555e")
    ax.set(xlim=limits, ylim=(-.12, 1.13), xticks=ticks, yticks=[0, .5, 1])
    ax.tick_params(labelleft=show_y)
    ax.set_title(f'{rows[strong]["common_gate_V"]:+.1f} V'.replace("-", "\N{MINUS SIGN}"),
                 color=col, fontweight="bold", fontsize=11, pad=5)
    run_text = f"Run {strong}" if weak is None else f"Runs {strong} / {weak}"
    ax.text(.95, .91, run_text, transform=ax.transAxes, ha="right", fontsize=8,
            color="#4c575c", bbox=dict(facecolor="white", edgecolor="none", alpha=.85, pad=1))


def plot(rows, traces):
    plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans",
                         "axes.spines.right": False, "axes.spines.top": False,
                         "axes.edgecolor": "#65747b", "axes.labelcolor": "#202e34",
                         "xtick.color": "#425158", "ytick.color": "#425158",
                         "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
                         "pdf.fonttype": 42, "axes.linewidth": .8})
    fig = plt.figure(figsize=(12.9, 7.5))
    grid = fig.add_gridspec(2, 2, left=.075, right=.985, bottom=.22, top=.80,
                            width_ratios=[1, 1.37], wspace=.23, hspace=.58)
    fig.text(.075, .941, "Driven mode frequency and Duffing reversals", fontsize=22,
             color="#18292f", weight="bold")
    fig.text(.075, .894, "CD12_B5_F4  ·  v49  ·  Common voltage on gates 1, 3, 4 and 5",
             fontsize=11, color="#45565e")
    for i, band in enumerate(["lower", "upper"]):
        ax = fig.add_subplot(grid[i, 0])
        frequency_map(ax, rows, band)
        ax.set_title("Lower-frequency sweep" if i == 0 else "Higher-frequency surveys",
                     loc="left", fontsize=13, fontweight="bold", pad=22)
        caption = ("Reversal intervals   +1.2 to +1.4 V   /   +1.4 to +2.0 V" if i == 0
                   else "Reversal interval   −2.0 to −1.4 V")
        ax.text(0, 1.034, caption, transform=ax.transAxes, fontsize=9, color="#695379")
        if i:
            ax.set_xlabel("Common gate voltage (V)")
        sub = grid[i, 1].subgridspec(1, 3 if i == 0 else 2, wspace=.20)
        configs = ([(379, 381, (-20, 20), [-20, 0, 20]),
                    (371, 373, (-100, 145), [-80, 0, 80]),
                    (344, 346, (-165, 55), [-150, -75, 0])]
                   if i == 0 else [(521, None, (-1050, 160), [-1000, -500, 0]),
                                    (610, 612, (-75, 135), [-50, 0, 50, 100])])
        for j, config in enumerate(configs):
            a = fig.add_subplot(sub[0, j])
            example(a, traces, rows, *config, show_y=(j == 0))
            if j == 0:
                a.set_ylabel("Normalized amplitude")
    fig.text(.723, .145, "Frequency relative to the solid trace’s peak (kHz)", ha="center",
             color="#202e34", fontsize=10)
    handles = [Line2D([], [], marker="o", ls="", color=HARD, label="Hardening"),
               Line2D([], [], marker="o", ls="", color=SOFT, label="Softening"),
               Line2D([], [], marker="o", ls="", color=GREY, label="Sign unresolved"),
               Line2D([], [], marker="D", ls="", color=GREY, mfc="white", label="75 mV peak only"),
               Patch(facecolor="#eae4f2", edgecolor="#806b94", label="Reversal interval")]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(.068, .092),
               ncol=5, frameon=False, handlelength=1.2, handletextpad=.45,
               columnspacing=1.4, fontsize=9.5)
    fig.text(.075, .036, "Maps use the weakest resolved drive at each setting.   "
             "Traces show 37.5 mV (solid) and 5 mV (dashed), with 75 mV alone at −2.0 V.",
             color="#435159", fontsize=10)
    fig.savefig(OUT / (STEM + ".png"), dpi=230, facecolor="white")
    fig.savefig(ROOT / "output" / "pdf" / (STEM + ".pdf"), facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True, parents=True)
    (ROOT / "output" / "pdf").mkdir(exist_ok=True, parents=True)
    rows, traces = extract()
    with (OUT / "v49_driven_runs.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(next(iter(rows.values()))))
        writer.writeheader()
        writer.writerows(rows.values())
    plot(rows, traces)
