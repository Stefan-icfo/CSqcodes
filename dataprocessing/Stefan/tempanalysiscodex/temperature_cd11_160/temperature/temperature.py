"""Exact MC plate log alignment for the 2025-01-02..04 160 MHz analysis.

Importing this module performs no file access. Call ``load()`` once, then use
``log.at(unix_seconds)`` and ``log.acquisition(start, end)``. Temperatures are mK.
Only valid actual sample timestamps are used; grid-minute timestamps are audited
but are never substituted for sample timestamps. No extrapolation is allowed.
"""
from __future__ import annotations

import csv
import json
import re
from collections import Counter
from datetime import datetime, timedelta, timezone
from pathlib import Path
from zoneinfo import ZoneInfo

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = Path(r"C:\Users\sforstner\Downloads\MC_plate_minute_grid_2025-01-01_to_2025-01-05.csv")
TZ = ZoneInfo("Europe/Paris")
MAX_GAP_S = 90.0


def timestamp(value):
    """Return Unix seconds; reject ambiguous naive datetime strings."""
    if isinstance(value, (int, float, np.number)):
        return float(value)
    if isinstance(value, str):
        value = datetime.fromisoformat(value.replace("Z", "+00:00"))
    if value.tzinfo is None:
        raise ValueError("Temperature matching requires a timezone-aware timestamp")
    return float(value.timestamp())


def local(ts):
    return datetime.fromtimestamp(float(ts), timezone.utc).astimezone(TZ).isoformat()


class TemperatureLog:
    def __init__(self, times, temps, audit=None):
        self.times = np.asarray(times, dtype=float)
        self.temps = np.asarray(temps, dtype=float)
        self.audit = audit or {}
        if len(self.times) < 2 or not np.all(np.diff(self.times) > 0):
            raise ValueError("Valid sample timestamps must be unique and increasing")
        if not np.all(np.isfinite(self.temps)):
            raise ValueError("Valid temperatures must be finite")

    def at(self, ts):
        """Linear interpolation across valid gaps <=90 s, with no extrapolation."""
        ts = timestamp(ts)
        i = int(np.searchsorted(self.times, ts))
        if i < len(self.times) and self.times[i] == ts:
            return float(self.temps[i])
        if i == 0 or i == len(self.times):
            return None
        if self.times[i] - self.times[i - 1] > MAX_GAP_S:
            return None
        return float(np.interp(ts, self.times[i - 1:i + 1], self.temps[i - 1:i + 1]))

    def acquisition(self, start, end=None, max_duration_s=21600.0):
        """Time-weighted acquisition statistics, valid-coverage fraction and flags.

        T_mean_mK is only supplied for complete coverage. A partial-coverage mean
        is explicitly separate so it cannot silently replace a full-run mean.
        A flagged variation refers only to the plate log, not mode thermalization.
        """
        start = timestamp(start)
        reported_end = timestamp(end) if end is not None else None
        valid_end = reported_end is not None and np.isfinite(reported_end) and reported_end >= start
        if valid_end and max_duration_s is not None:
            valid_end = reported_end - start <= max_duration_s
        finish = timestamp(end) if valid_end else start
        t0, t1 = self.at(start), self.at(finish)
        duration = finish - start
        flags = []
        if end is None:
            flags.append("missing_completion_timestamp")
        elif not valid_end:
            flags.append("invalid_completion_timestamp")
        if not valid_end:
            flags.append("acquisition_duration_unknown")
        if duration == 0:
            values = [] if t0 is None else [t0]
            coverage_s, integral = 0.0, 0.0
            coverage_fraction = 1.0 if t0 is not None else 0.0
            mean = t0
            partial_mean = t0
            statistic = "start time only"
        else:
            lo = np.maximum(self.times[:-1], start)
            hi = np.minimum(self.times[1:], finish)
            valid = (hi > lo) & (np.diff(self.times) <= MAX_GAP_S)
            left, right = lo[valid], hi[valid]
            p0, p1 = self.times[:-1][valid], self.times[1:][valid]
            v0, v1 = self.temps[:-1][valid], self.temps[1:][valid]
            vl = v0 + (v1 - v0) * (left - p0) / (p1 - p0)
            vr = v0 + (v1 - v0) * (right - p0) / (p1 - p0)
            lengths = right - left
            coverage_s = float(np.sum(lengths))
            integral = float(np.sum(lengths * (vl + vr) / 2.0))
            coverage_fraction = coverage_s / duration
            partial_mean = integral / coverage_s if coverage_s else None
            mean = partial_mean if coverage_fraction >= 1.0 - 1e-9 else None
            values = list(vl) + list(vr)
            values.extend(self.temps[(self.times >= start) & (self.times <= finish)].tolist())
            values.extend(v for v in (t0, t1) if v is not None)
            statistic = "time-weighted mean over acquisition" if mean is not None else "incomplete temperature coverage"
        if coverage_fraction < 1.0 - 1e-9:
            flags.append("incomplete_log_coverage")
        tmin, tmax = (float(min(values)), float(max(values))) if values else (None, None)
        reference = mean if mean is not None else partial_mean
        variation = tmax - tmin if values else None
        variation_limit = max(3.0, 0.05 * reference) if reference is not None else None
        varying = variation is not None and variation > variation_limit
        if varying:
            flags.append("plate_temperature_varies_during_acquisition")
        drift = t1 - t0 if t0 is not None and t1 is not None else None
        # A separate lookback metric identifies acquisitions soon after a step.
        prior = self.temps[(self.times >= start - 1200.0) & (self.times <= start)]
        prior_span = float(np.ptp(prior)) if len(prior) else None
        recent_step = prior_span is not None and variation_limit is not None and prior_span > variation_limit
        if recent_step:
            flags.append("plate_step_within_preceding_20_minutes")
        return {
            "run_start_utc_s": start, "run_end_utc_s": finish if valid_end else None,
            "reported_completion_utc_s": reported_end,
            "reported_completion_local": local(reported_end) if reported_end is not None and np.isfinite(reported_end) else None,
            "start_local": local(start), "end_local": local(finish) if valid_end else None,
            "duration_s": duration, "valid_completion_timestamp": bool(valid_end),
            "T_start_mK": t0, "T_end_mK": t1 if valid_end else None,
            "T_mean_mK": mean, "T_covered_mean_mK": partial_mean,
            "T_min_mK": tmin, "T_max_mK": tmax, "T_range_mK": variation,
            "T_end_minus_start_mK": drift, "covered_seconds": coverage_s,
            "log_coverage_fraction": coverage_fraction, "temperature_statistic": statistic,
            "plate_varying_during_acquisition": bool(varying),
            "preceding_20min_temperature_range_mK": prior_span,
            "plate_step_within_preceding_20min": bool(recent_step),
            "plate_stable_during_acquisition": bool(valid_end and not varying and coverage_fraction >= 1.0 - 1e-9),
            "plate_stable_with_20min_lookback": bool(valid_end and not varying and not recent_step and coverage_fraction >= 1.0 - 1e-9),
            "variation_flag_threshold_mK": variation_limit, "flags": flags,
        }


def load(source=SOURCE):
    """Load and audit the source CSV; no files are created by this function."""
    source = Path(source)
    with source.open(newline="", encoding="utf-8-sig") as f:
        raw = list(csv.DictReader(f))
    valid, minutes, offsets, discrepancies, invalid = [], [], [], [], []
    status_counts = Counter(r["status"] for r in raw)
    for i, row in enumerate(raw, start=2):
        minute_values = [timestamp(row[k]) for k in ("minute_utc", "minute_barcelona", "minute_logger_local")]
        if max(minute_values) != min(minute_values):
            discrepancies.append({"csv_line": i, "kind": "minute_timezone_mismatch"})
        minutes.append(minute_values[0])
        if row["status"] != "ok":
            invalid.append({"csv_line": i, "minute_local": local(minute_values[0]), "status": row["status"]})
            continue
        sample_values = [timestamp(row[k]) for k in ("sample_timestamp_utc", "sample_timestamp_barcelona", "sample_timestamp_logger_local")]
        if max(sample_values) != min(sample_values):
            discrepancies.append({"csv_line": i, "kind": "sample_timezone_mismatch"})
        temp = 1000.0 * float(row["mc_plate_T_K"])
        if not np.isfinite(temp) or temp <= 0:
            invalid.append({"csv_line": i, "minute_local": local(minute_values[0]), "status": "invalid_temperature"})
            continue
        valid.append((sample_values[0], temp))
        offsets.append(sample_values[0] - minute_values[0])
    valid.sort()
    times, temps = np.asarray(valid, dtype=float).T
    gaps = np.diff(times)
    if not np.all(gaps > 0):
        raise ValueError("Duplicate or decreasing actual sample timestamps")
    target_lo = timestamp("2025-01-02T00:00:00+01:00")
    target_hi = timestamp("2025-01-05T00:00:00+01:00")
    long_gaps = [{"start_local": local(times[i]), "end_local": local(times[i+1]), "duration_s": float(gaps[i]), "overlaps_target_dates": bool(times[i] < target_hi and times[i+1] > target_lo)} for i in np.flatnonzero(gaps > MAX_GAP_S)]
    audit = {
        "source_temperature_csv": str(source), "rows": len(raw), "valid_samples": len(valid),
        "status_counts": dict(status_counts), "timestamp_timezone_discrepancies": discrepancies,
        "utc_alignment": "Actual sample_timestamp_utc matches Barcelona/Paris and logger-local timestamps exactly; no fitted shift.",
        "logger_timezone": "UTC+0 in this CSV", "acquisition_display_timezone": "Europe/Paris, UTC+1 in January 2025",
        "interpolation": "Linear between actual valid samples at most 90 seconds apart; no extrapolation.",
        "grid_minute_step_counts_s": dict(Counter(str(float(v)) for v in np.diff(minutes))),
        "actual_sample_gap_min_s": float(gaps.min()), "actual_sample_gap_max_s": float(gaps.max()),
        "sample_offset_from_grid_minute_range_s": [float(min(offsets)), float(max(offsets))],
        "first_valid_sample_utc": datetime.fromtimestamp(times[0], timezone.utc).isoformat(),
        "last_valid_sample_utc": datetime.fromtimestamp(times[-1], timezone.utc).isoformat(),
        "first_valid_sample_local": local(times[0]), "last_valid_sample_local": local(times[-1]),
        "invalid_rows": invalid, "gaps_longer_than_90s": long_gaps,
        "temperature_range_mK": [float(temps.min()), float(temps.max())],
        "settling_flags": "Plate-log variation only: range exceeds max(3 mK, 5% mean) during acquisition or preceding 20 minutes. This does not establish mode thermalization.",
    }
    return TemperatureLog(times, temps, audit)


def plateau_summary(log):
    """Contiguous approximate temperature steps, retaining transitions separately."""
    # This log uses finer steps than the older October standard temperatures.
    # These labels describe actual approximate plate plateaus, not DB names.
    targets = np.array([55, 60, 70, 80, 90, 100, 120, 140, 160, 180], dtype=float)
    result = []
    for day in ("2025-01-02", "2025-01-03", "2025-01-04"):
        lo = timestamp(day + "T00:00:00+01:00")
        hi = lo + 86400
        ids = np.flatnonzero((log.times >= lo) & (log.times < hi))
        if not len(ids):
            continue
        nearest = np.argmin(abs(log.temps[ids, None] - targets), axis=1)
        labels = targets[nearest]
        tolerances = np.maximum(3.0, 0.02 * labels)
        labels[abs(log.temps[ids] - labels) > tolerances] = -1
        starts = np.r_[0, np.flatnonzero((np.diff(labels) != 0) | (np.diff(log.times[ids]) > MAX_GAP_S)) + 1]
        ends = np.r_[starts[1:], len(ids)]
        for first, last in zip(starts, ends):
            indices = ids[first:last]
            if len(indices) < 5:
                continue
            result.append({"date": day, "approximate_step_mK": float(labels[first]) if labels[first] > 0 else None,
                           "start_local": local(log.times[indices[0]]), "end_local": local(log.times[indices[-1]]),
                           "samples": len(indices), "duration_min": float((log.times[indices[-1]] - log.times[indices[0]]) / 60.0),
                           "T_median_mK": float(np.median(log.temps[indices])),
                           "T_min_mK": float(log.temps[indices].min()), "T_max_mK": float(log.temps[indices].max())})
    return result


def match_runs(log, runs):
    result = []
    for run in runs:
        start = run.get("run_timestamp", run.get("run_start_utc_s"))
        if start is None:
            continue
        end = run.get("acquisition_end_utc_s", run.get("completed_timestamp", run.get("run_end_utc_s")))
        if run.get("acquisition_duration_s") is not None:
            end = start + float(run["acquisition_duration_s"])
        stats = log.acquisition(start, end)
        exp = run.get("experiment", "") or ""
        # Include both the old "200mK" and spaced/decimal nominal-label styles.
        names = exp + " " + (run.get("name", "") or "")
        labels = [float(x) for x in re.findall(r"(?<![\d.])(\d+(?:\.\d+)?)\s*m[kK](?![A-Za-z\d])", names)]
        nominal = labels[0] if labels else None
        record = {"run_id": int(run["run_id"]), "experiment": exp,
                  "run_name": run.get("name"), "nominal_label_mK": nominal,
                  "all_label_values_mK": labels, **stats}
        if nominal is not None and stats["T_mean_mK"] is not None:
            difference = stats["T_mean_mK"] - nominal
            record["difference_from_label_mK"] = difference
            record["label_consistent_with_3mK_or_5percent_tolerance"] = abs(difference) <= max(3.0, 0.05 * nominal)
        result.append(record)
    return result


def timeline(log, matches=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(3, 1, figsize=(13.5, 9.5), constrained_layout=True)
    for ax, day in zip(axes, ("2025-01-02", "2025-01-03", "2025-01-04")):
        lo = timestamp(day + "T00:00:00+01:00")
        hi = lo + 86400
        selected = np.flatnonzero((log.times >= lo) & (log.times <= hi))
        values = log.temps[selected].copy()
        values[np.r_[False, np.diff(log.times[selected]) > MAX_GAP_S]] = np.nan
        ax.plot([datetime.fromtimestamp(t, TZ) for t in log.times[selected]], values, color="#40576b", lw=1.1, label="MC plate actual minute samples")
        if matches:
            for label, predicate, marker, color in (
                ("Spectrum starts", lambda r: "spectr" in r["experiment"].lower() and "aux" not in r["experiment"].lower(), "o", "#2181a4"),
                ("Conductance starts", lambda r: "conduct" in r["experiment"].lower() or "gvg" in r["experiment"].lower(), "s", "#d68732"),
                ("Ringup/down starts", lambda r: "ringup" in r["experiment"].lower() and "ringdown" in r["experiment"].lower(), "^", "#83539d"),
            ):
                chosen = [r for r in matches if lo <= r["run_start_utc_s"] < hi and r["T_start_mK"] is not None and predicate(r)]
                if chosen:
                    ax.scatter([datetime.fromtimestamp(r["run_start_utc_s"], TZ) for r in chosen], [r["T_start_mK"] for r in chosen], marker=marker, s=14, c=color, alpha=.7, label=label, zorder=3)
        ax.set(title=day, ylabel="MC plate temperature (mK)", xlim=(datetime.fromtimestamp(lo, TZ), datetime.fromtimestamp(hi, TZ)), ylim=(0, max(100.0, float(log.temps[selected].max()) * 1.06)))
        ax.xaxis.set_major_locator(mdates.HourLocator(interval=3, tz=TZ))
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M", tz=TZ))
        ax.grid(alpha=.18)
        ax.legend(loc="lower left", fontsize=8)
    axes[-1].set_xlabel("Paris / Barcelona local time (UTC+1)")
    fig.suptitle("160 MHz temperature analysis: exact MC plate log, 2–4 January 2025", fontsize=16)
    fig.savefig(HERE / "temperature_timeline.png", dpi=160)
    fig.savefig(HERE / "temperature_timeline.pdf")
    plt.close(fig)


def main():
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    log = load()
    log.audit["target_three_day_coverage"] = log.acquisition("2025-01-02T00:00:00+01:00", "2025-01-05T00:00:00+01:00", max_duration_s=None)
    log.audit["approximate_plateaus"] = plateau_summary(log)
    np.savez_compressed(HERE / "temperature_samples.npz", times_utc_s=log.times, temperature_mK=log.temps)
    (HERE / "temperature_audit.json").write_text(json.dumps(log.audit, indent=2), encoding="utf-8")
    matches = None
    if args.manifest:
        content = json.loads(args.manifest.read_text(encoding="utf-8"))
        runs = content if isinstance(content, list) else content["runs"]
        matches = match_runs(log, runs)
        (HERE / "temperature_matches.json").write_text(json.dumps(matches, indent=2), encoding="utf-8")
        (HERE / "per_run_temperatures.json").write_text(json.dumps(matches, indent=2), encoding="utf-8")
    timeline(log, matches)
    print(json.dumps({k: log.audit[k] for k in ("rows", "valid_samples", "status_counts", "actual_sample_gap_max_s", "sample_offset_from_grid_minute_range_s", "temperature_range_mK", "target_three_day_coverage")}, indent=2))
    print("Plateaus:", [(p["date"], p["approximate_step_mK"], round(p["T_median_mK"],2), p["start_local"][11:16], p["end_local"][11:16]) for p in log.audit["approximate_plateaus"]])
    if matches is not None:
        print("Matched runs:", len(matches), "incomplete coverage:", sum(r["log_coverage_fraction"] < 1-1e-9 for r in matches), "varying plate:", sum(r["plate_varying_during_acquisition"] for r in matches))


if __name__ == "__main__":
    main()
