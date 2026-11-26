from pathlib import Path
import json
import math

import matplotlib.pyplot as plt
import numpy as np
from qcodes import initialise_or_create_database_at
from scipy.optimize import least_squares


DATABASE = r"D:\databases CD12_B5_F4\CD12_B5_F4v37_26_11_25.db"
initialise_or_create_database_at(DATABASE)

import dataprocessing.extract_fkts as extract_fkts

initialise_or_create_database_at(DATABASE)

_qcodes_load = extract_fkts.qc.load_by_id


class ParameterView:
    def __init__(self, dataset):
        self.dataset = dataset

    def __getattr__(self, name):
        return getattr(self.dataset, name)

    def get_parameter_data(self, name):
        self.name = name
        self.data = self.dataset.get_parameter_data(name)
        return self.data

    def to_pandas_dataframe_dict(self):
        return {self.name: self.data[self.name][self.name]}


extract_fkts.qc.load_by_id = lambda run_id: ParameterView(_qcodes_load(run_id))
extract_1d = extract_fkts.extract_1d

RUN_IDS = range(492, 595)
BURST = 4
GRID = np.arange(-0.003, 0.060001, 0.00005)
FIT_WINDOW = (0.001, 0.035)
ROOT = Path(__file__).resolve().parents[2]
OUTPUT = ROOT / "outputs" / "ringupdown_fits"
CACHE = OUTPUT / "extract_cache"
TEMP_FILE = ROOT / "minmaxtemp_triton2_CD12_B5_F4.txt"
DATE = "2025-11-26"
RNG = np.random.default_rng(20260820)


def block_average(t, y, n=10):
    order = np.argsort(t)
    t, y = t[order], y[order]
    size = len(t) // n * n
    return t[:size].reshape(-1, n).mean(1), y[:size].reshape(-1, n).mean(1)


def load(run_id, name):
    cache = CACHE / f"{run_id}_{name}.npz"
    if cache.exists():
        saved = np.load(cache)
        return saved["t"], saved["y"]
    result = extract_1d(run_id, name, "time_param", False, name == "v_r_avg")
    if name == "v_r_avg":
        experiment, t, y = result
        if experiment != "142MHz120Khzfilter40mVSl7mVdrive":
            raise ValueError(f"unexpected experiment {experiment}")
    else:
        t, y = result
    keep = (t >= BURST) & (t < BURST + 0.1)
    t, y = block_average(t[keep] - BURST, y[keep])
    np.savez_compressed(cache, t=t, y=y)
    return t, y


def proxy_edge(t, x, y):
    z = x + 1j * y
    search = np.flatnonzero((t[:-1] >= 0.001) & (t[:-1] <= 0.025))
    i = search[np.argmax(np.abs(np.diff(z))[search])]
    coarse = (t[i] + t[i + 1]) / 2
    pre = (t >= coarse - 0.003) & (t <= coarse - 0.0007)
    post = (t >= coarse + 0.0015) & (t <= coarse + 0.004)
    z0 = np.median(z[pre].real) + 1j * np.median(z[pre].imag)
    step = np.median(z[post].real) + 1j * np.median(z[post].imag) - z0
    projected = np.real((z - z0) * np.conj(step)) / abs(step) ** 2
    near = np.flatnonzero((t >= coarse - 0.002) & (t <= coarse + 0.002))
    edge = t[near[np.argmin(abs(projected[near] - 0.5))]]
    return edge, abs(step), projected


def prepare(run_id):
    tm, mechanical = load(run_id, "v_r_avg")
    tp, x = load(run_id, "x_proxy")
    ty, y = load(run_id, "y_proxy")
    if len(tp) != len(ty) or not np.allclose(tp, ty, atol=1e-9):
        y = np.interp(tp, ty, y)
    edge, step, proxy = proxy_edge(tp, x, y)
    trace = np.interp(GRID, tm - edge, mechanical, left=np.nan, right=np.nan)
    high = np.nanmedian(trace[(GRID >= -0.003) & (GRID <= -0.0005)])
    baseline = np.nanmedian(trace[(GRID >= 0.040) & (GRID <= 0.060)])
    amplitude = high - baseline
    if amplitude <= 0:
        raise ValueError("mechanical trace does not decay")
    if not 20e-6 <= step <= 80e-6:
        raise ValueError(f"proxy step {step * 1e6:.1f} uV outside 20-80 uV")
    if not 0.002 <= edge <= 0.020:
        raise ValueError(f"proxy edge {edge * 1e3:.1f} ms outside 2-20 ms")
    if not 50e-6 <= amplitude <= 800e-6:
        raise ValueError(f"mechanical amplitude {amplitude * 1e6:.1f} uV outside 50-800 uV")
    normalized = (trace - baseline) / amplitude
    if np.isfinite(normalized).sum() < 0.95 * len(GRID):
        raise ValueError("insufficient common-time coverage")
    aligned_proxy = np.interp(GRID, tp - edge, proxy, left=np.nan, right=np.nan)
    return normalized, aligned_proxy


def model(t, offset, amplitude, tau):
    return offset + amplitude * np.exp(-t / tau)


def fit(y):
    selected = (GRID >= FIT_WINDOW[0]) & (GRID <= FIT_WINDOW[1]) & np.isfinite(y)
    t, values = GRID[selected], y[selected]

    def residual(p):
        return model(t, p[0], p[1], math.exp(p[2])) - values

    result = least_squares(
        residual, [0, max(values[0], 0.2), math.log(0.001)],
        bounds=([-0.3, 0.05, math.log(5e-5)], [0.3, 1.6, math.log(0.05)]),
        loss="soft_l1", f_scale=0.02,
    )
    p = result.x[0], result.x[1], math.exp(result.x[2])
    fitted = model(t, *p)
    r2 = 1 - np.sum((values - fitted) ** 2) / np.sum((values - values.mean()) ** 2)
    return t, fitted, p, r2


def temperature():
    rows = np.genfromtxt(TEMP_FILE, names=True, dtype=None, encoding="utf-8")
    row = rows[rows["date"] == DATE][0]
    return float(row["min_temperature_K"]), float(row["max_temperature_K"])


def main():
    CACHE.mkdir(parents=True, exist_ok=True)
    traces, proxies, accepted, rejected = [], [], [], []
    for i, run_id in enumerate(RUN_IDS, 1):
        try:
            trace, proxy = prepare(run_id)
            traces.append(trace)
            proxies.append(proxy)
            accepted.append(run_id)
        except Exception as exc:
            rejected.append({"run_id": run_id, "reason": str(exc)})
        if i % 1 == 0:
            print(f"{i}/{len(RUN_IDS)} accepted={len(traces)} rejected={len(rejected)}", flush=True)

    traces, proxies = np.asarray(traces), np.asarray(proxies)
    mean = np.nanmean(traces, axis=0)
    sem = np.nanstd(traces, axis=0, ddof=1) / np.sqrt(len(traces))
    mean_proxy = np.nanmean(proxies, axis=0)
    fit_t, fitted, parameters, r2 = fit(mean)
    taus = []
    for _ in range(300):
        sample = np.nanmean(traces[RNG.integers(0, len(traces), len(traces))], axis=0)
        taus.append(fit(sample)[2][2])
    low, high = np.percentile(taus, [16, 84])
    tmin, tmax = temperature()
    temp_label = f"Triton {tmin * 1e3:.1f}-{tmax * 1e3:.1f} mK ({DATE})"

    ms = GRID * 1e3
    fig, axes = plt.subplots(3, 1, figsize=(10, 10), constrained_layout=True)
    axes[0].fill_between(ms, mean - sem, mean + sem, color="#F5C38D", alpha=.55, label="mean +/- SEM")
    axes[0].plot(ms, mean, color="#D97706", lw=1.4, label=f"proxy-aligned mean (n={len(traces)})")
    axes[0].axvspan(0, FIT_WINDOW[0] * 1e3, color="#9CA3AF", alpha=.18, label="excluded transient")
    axes[0].axvline(0, color="#374151", ls="--")
    axes[0].set(xlim=(-3, 12), ylabel="Normalized amplitude", title=f"Averaged v37 burst-4 ringdown; {temp_label}")
    axes[0].legend(frameon=False, fontsize=9)

    axes[1].fill_between(ms, mean - sem, mean + sem, color="#F5C38D", alpha=.55)
    axes[1].plot(ms, mean, color="#D97706", lw=1.4, label="averaged tail")
    axes[1].plot(fit_t * 1e3, fitted, color="#7C2D12", lw=2.8,
                 label=f"tau={parameters[2] * 1e3:.3f} ms (+{(high-parameters[2])*1e3:.3f}/-{(parameters[2]-low)*1e3:.3f}), R2={r2:.4f}")
    axes[1].set(xlim=np.array(FIT_WINDOW) * 1e3, ylim=(-.08, .10), ylabel="Normalized amplitude", title="Slow tail after feedthrough removal")
    axes[1].legend(frameon=False, fontsize=9)

    axes[2].plot(ms, mean_proxy, color="#167D9A", lw=1.5)
    axes[2].axvline(0, color="#374151", ls="--", label="proxy 50% edge")
    axes[2].set(xlim=(-3, 35), ylim=(-.15, 1.15), xlabel="Time relative to proxy edge (ms)", ylabel="Mean normalized proxy")
    axes[2].legend(frameon=False)
    for axis in axes:
        axis.grid(alpha=.2)

    figure = OUTPUT / "proxy_aligned_averaged_ringdown.png"
    fig.savefig(figure, dpi=180)
    plt.close(fig)
    payload = {
        "database": DATABASE, "temperature_date": DATE,
        "temperature_min_max_mK": [tmin * 1e3, tmax * 1e3],
        "candidate_runs": len(RUN_IDS), "accepted_runs": len(accepted),
        "accepted_run_ids": accepted, "rejected_runs": rejected,
        "fit_window_ms": (np.array(FIT_WINDOW) * 1e3).tolist(),
        "tau_ms": parameters[2] * 1e3,
        "tau_bootstrap_16_84_ms": [low * 1e3, high * 1e3],
        "r_squared": r2,
    }
    (OUTPUT / "proxy_aligned_averaged_ringdown.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    np.savez_compressed(OUTPUT / "proxy_aligned_averaged_ringdown_data.npz", time_s=GRID,
                        normalized_traces=traces, normalized_proxy_traces=proxies,
                        mean_trace=mean, sem_trace=sem, mean_proxy=mean_proxy)
    print(json.dumps({k: payload[k] for k in ("accepted_runs", "temperature_min_max_mK", "tau_ms", "tau_bootstrap_16_84_ms", "r_squared")}, indent=2))


if __name__ == "__main__":
    main()
