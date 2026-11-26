"""Compact review of temperature alignment and primary spectrum acquisition flags."""
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from temperature import HERE, TemperatureLog, load


def main():
    log = load()
    assert not log.audit["timestamp_timezone_discrepancies"]
    assert log.at(log.times[0] - 1.0) is None
    assert log.at(log.times[-1] + 1.0) is None
    assert log.at(log.times[12]) == float(log.temps[12])
    assert np.isclose(log.at((log.times[12] + log.times[13]) / 2), (log.temps[12] + log.temps[13]) / 2)
    synthetic = TemperatureLog([0, 60, 180], [10, 20, 40])
    assert synthetic.at(30) == 15.0
    assert synthetic.at(120) is None
    whole = synthetic.acquisition(0, 60)
    assert whole["T_mean_mK"] == 15.0 and whole["log_coverage_fraction"] == 1.0
    partial = synthetic.acquisition(0, 180)
    assert partial["T_mean_mK"] is None and np.isclose(partial["log_coverage_fraction"], 1/3)
    stale = synthetic.acquisition(0, 1000000)
    assert not stale["valid_completion_timestamp"] and not stale["plate_stable_during_acquisition"]

    matches = json.loads((HERE / "per_run_temperatures.json").read_text(encoding="utf-8"))
    primary = [r for r in matches if "drive_nodrive_spectrum" in r["experiment"] and "_1D" not in r["experiment"] and r["start_local"][:10] in ("2025-01-02", "2025-01-03", "2025-01-04")]
    print("Primary spectra:", len(primary))
    for r in primary:
        mean = r["T_mean_mK"]
        print(f"{r['run_id']}: {r['start_local'][:16]} | {mean:.2f} mK | {r['T_min_mK']:.2f}..{r['T_max_mK']:.2f} | {r['duration_s']/60:.1f} min | {'FULL' if r['valid_completion_timestamp'] else 'START ONLY'} | stable={r['plate_stable_during_acquisition']} | {','.join(r['flags'])}")
    groups = defaultdict(list)
    targets = np.array([54, 60, 70, 80, 90, 100, 120, 140, 160, 180])
    for r in primary:
        if r["T_mean_mK"] is None:
            continue
        label = int(targets[np.argmin(abs(targets - r["T_mean_mK"]))])
        groups[label].append(r)
    summaries = []
    for label, records in sorted(groups.items()):
        summaries.append({"approximate_plate_step_mK": label,
            "run_ids": [r["run_id"] for r in records],
            "mean_of_primary_run_means_mK": float(np.mean([r["T_mean_mK"] for r in records])),
            "min_across_primary_runs_mK": min(r["T_min_mK"] for r in records),
            "max_across_primary_runs_mK": max(r["T_max_mK"] for r in records),
            "duration_unknown_run_ids": [r["run_id"] for r in records if not r["valid_completion_timestamp"]],
            "plate_varying_during_acquisition_run_ids": [r["run_id"] for r in records if r["plate_varying_during_acquisition"]],
            "recent_plate_step_run_ids": [r["run_id"] for r in records if r["plate_step_within_preceding_20min"]],
            "nominal_label_mK": sorted({r["nominal_label_mK"] for r in records if r["nominal_label_mK"] is not None})})
    result = {
        "primary_spectra": primary,
        "groups_by_approximate_measured_plate_temperature": summaries,
        "invalid_completion_run_ids": [r["run_id"] for r in matches if not r["valid_completion_timestamp"]],
        "primary_invalid_completion_run_ids": [r["run_id"] for r in primary if not r["valid_completion_timestamp"]],
        "primary_plate_varying_during_acquisition_run_ids": [r["run_id"] for r in primary if r["plate_varying_during_acquisition"]],
        "name_mismatch_run_ids": [r["run_id"] for r in matches if r.get("label_consistent_with_3mK_or_5percent_tolerance") is False],
        "notes": [
            "Some database completion timestamps occur months/years after acquisition, and others are absent; intervals exceeding6h are rejected, and acquisition temperature falls back explicitly to start time.",
            "A primary spectrum is one experiment containing drive_nodrive_spectrum without the _1D partner suffix.",
            "Approximate temperature groups are descriptive; all calculations should use the actual continuous logged temperature, with any per-slice timestamps if available.",
            "Plate stability does not establish resonator thermalization, and minute sampling cannot resolve subminute excursions."
        ],
        "numerical_checks": {"UTC_local_logger_timestamp_identity": True, "actual_sample_interpolation": True, "no_extrapolation": True, "reject_long_gaps": True, "analytic_linear_time_weighted_mean": True, "partial_coverage_not_reported_as_full_mean": True, "reject_implausible_completion": True},
    }
    (HERE / "primary_temperature_summary.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print("GROUPS:", json.dumps(summaries, indent=2))


if __name__ == "__main__":
    main()
