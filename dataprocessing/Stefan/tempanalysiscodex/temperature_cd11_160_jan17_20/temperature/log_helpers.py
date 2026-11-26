"""Exact MC plate log matching for17-20January2025; CSV path is required."""
from __future__ import annotations

import csv

import json

import re

from collections import Counter

from datetime import datetime, timedelta, timezone

from pathlib import Path

from zoneinfo import ZoneInfo

import numpy as np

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

def load(source):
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
    target_lo = timestamp("2025-01-17T00:00:00+01:00")
    target_hi = timestamp("2025-01-21T00:00:00+01:00")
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
