import csv
import json
import re
from bisect import bisect_left
from collections import Counter
from datetime import datetime
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np

from survey import local, TZ

OUT = Path(__file__).resolve().parent
TEMP_LOG = Path(r"C:\Users\sforstner\Downloads\MC_plate_minute_grid_2024-10-16_to_2024-10-17.csv")


def main():
    with TEMP_LOG.open(newline="", encoding="utf-8-sig") as f:
        raw = list(csv.DictReader(f))
    samples = []
    for r in raw:
        if r["status"] != "ok":
            continue
        ts = datetime.fromisoformat(r["sample_timestamp_utc"]).timestamp()
        assert ts == datetime.fromisoformat(r["sample_timestamp_barcelona"]).timestamp()
        assert ts == datetime.fromisoformat(r["sample_timestamp_logger_local"]).timestamp()
        samples.append((ts, 1000 * float(r["mc_plate_T_K"])))
    samples.sort()
    times, temps = np.array(samples, dtype=float).T
    assert np.all(np.diff(times) > 0)
    print("LOG", len(raw), "rows", dict(Counter(r["status"] for r in raw)), "largest valid sample gap", np.diff(times).max(), "s", flush=True)

    def at(ts):
        i = bisect_left(times, ts)
        if i < len(times) and ts == times[i]:
            return float(temps[i])
        if i == 0 or i == len(times) or times[i] - times[i - 1] > 90:
            return None
        return float(np.interp(ts, times[i - 1:i + 1], temps[i - 1:i + 1]))

    runs = json.loads((OUT / "target_runs.json").read_text(encoding="utf-8"))
    selection = json.loads((OUT / "selection.json").read_text(encoding="utf-8"))
    main_spectra = {rid: int(temp) for temp, g in selection["groups"].items() for rid in g["thermal"]}
    before = {rid: int(temp) for temp, g in selection["groups"].items() for rid in g["before"]}
    result = []
    for r in runs:
        if r["start_local"][:10] not in ("2024-10-16", "2024-10-17"):
            continue
        start, end = r["run_timestamp"], r["completed_timestamp"]
        good_end = end is not None and start <= end <= start + 6 * 3600
        finish = end if good_end else start
        t0, t1 = at(start), at(finish)
        interior = temps[(times >= start) & (times <= finish)]
        observed = [float(v) for v in interior] + [v for v in (t0, t1) if v is not None]
        knots_t = np.r_[start, times[(times > start) & (times < finish)], finish]
        knots_v = np.array([at(float(v)) for v in knots_t], dtype=object)
        if finish > start and all(v is not None for v in knots_v) and np.max(np.diff(knots_t)) <= 90:
            mean = float(np.trapz(knots_v.astype(float), knots_t) / (finish - start))
            statistic = "time-weighted mean over acquisition"
        else:
            mean = t0
            statistic = "start time only"
        candidates = [int(v) for v in re.findall(r"(\d+)m[kK]", r["experiment"])]
        nominal = candidates[0] if candidates else None
        d = {"run_id": r["run_id"], "experiment": r["experiment"], "start_local": r["start_local"], "end_local": r["end_local"], "run_start_utc_s": start, "nominal_label_mK": nominal, "all_label_values_mK": candidates, "previous_context_mK": main_spectra.get(r["run_id"], before.get(r["run_id"])), "T_start_mK": t0, "T_end_mK": t1 if good_end else None, "T_mean_mK": mean, "T_min_mK": min(observed) if observed else None, "T_max_mK": max(observed) if observed else None, "valid_completion_timestamp": good_end, "temperature_statistic": statistic}
        if nominal is not None and mean is not None:
            d["difference_from_label_mK"] = mean - nominal
            d["label_consistent_with_3mK_or_5percent_tolerance"] = abs(mean - nominal) <= max(3, .05 * nominal)
        result.append(d)
        if r["run_id"] in main_spectra or r["run_id"] in before or r["experiment"].startswith("Conductance"):
            fmt = lambda v: f"{v:.2f}" if v is not None else "missing"
            print("CHECK", r["run_id"], r["start_local"][:19], "label", nominal, "context", d["previous_context_mK"], "T", fmt(mean), "range", fmt(d["T_min_mK"]), fmt(d["T_max_mK"]), "end_valid", good_end, flush=True)

    lookup = {r["run_id"]: r for r in result}
    summaries = []
    for temp, group in selection["groups"].items():
        for date in ("2024-10-16", "2024-10-17"):
            rr = [lookup[rid] for rid in group["thermal"] if lookup[rid]["start_local"][:10] == date]
            if not rr:
                continue
            summary = {"nominal_context_mK": int(temp), "date": date, "run_ids": [r["run_id"] for r in rr], "T_mean_of_run_means_mK": float(np.mean([r["T_mean_mK"] for r in rr if r["T_mean_mK"] is not None])), "T_min_mK": min(r["T_min_mK"] for r in rr if r["T_min_mK"] is not None), "T_max_mK": max(r["T_max_mK"] for r in rr if r["T_max_mK"] is not None)}
            summaries.append(summary)
            print("GROUP", summary, flush=True)
    mismatch = [r for r in result if r.get("label_consistent_with_3mK_or_5percent_tolerance") is False and "aux" not in r["experiment"] and (r["experiment"].startswith("spectrum") or "mechanics_power_sweep" in r["experiment"])]
    print("MISMATCHES", [(r["run_id"], r["nominal_label_mK"], round(r["T_mean_mK"], 2), r["experiment"]) for r in mismatch], flush=True)
    (OUT / "temperature_check.json").write_text(json.dumps({"source_temperature_csv": str(TEMP_LOG), "database": selection["database"], "time_alignment": "CSV actual sample_timestamp_utc matched to QCoDeS Unix run timestamps; no timezone shift fitted", "log_status_counts": dict(Counter(r["status"] for r in raw)), "interpolation": "linear between valid samples at most 90 seconds apart; no extrapolation", "summaries": summaries, "runs": result}, indent=2), encoding="utf-8")

    fig, axes = plt.subplots(2, 1, figsize=(12, 7), constrained_layout=True)
    for ax, date in zip(axes, ("2024-10-16", "2024-10-17")):
        local_times = [datetime.fromtimestamp(t, TZ) for t in times]
        keep = [i for i, t in enumerate(local_times) if t.date().isoformat() == date]
        ax.plot([local_times[i] for i in keep], temps[keep], color="0.35", lw=1, label="MC plate minute log")
        rr = [r for r in result if r["run_id"] in main_spectra and r["start_local"][:10] == date and r["T_start_mK"] is not None]
        ax.scatter([datetime.fromisoformat(r["start_local"]) for r in rr], [r["T_start_mK"] for r in rr], c="tab:blue", s=28, label="Thermal spectrum starts", zorder=3)
        rr = [r for r in result if (r["run_id"] in before or r["experiment"].startswith("Conductance")) and r["start_local"][:10] == date and r["T_start_mK"] is not None]
        ax.scatter([datetime.fromisoformat(r["start_local"]) for r in rr], [r["T_start_mK"] for r in rr], c="tab:orange", s=25, marker="s", label="Conductance / calibration starts", zorder=3)
        ax.set(title=f"{date}: MC plate temperature, T = 30–700 mK", ylabel="MC plate temperature (mK)", xlabel="Barcelona / Paris local time (UTC+2)", xlim=(datetime.fromisoformat(date + "T09:00:00+02:00"), datetime.fromisoformat(date + "T18:00:00+02:00")))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M", tz=TZ))
        ax.legend(fontsize=8, loc="upper left")
        ax.grid(alpha=.2)
    fig.savefig(OUT / "temperature_timeline.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
