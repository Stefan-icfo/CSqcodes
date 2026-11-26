"""Single thermal reference spectra next to the driven sitpos ladders: thermal Kerr fit (cached), f0, Gamma,
area, K_th, T.  Written to rowdata/thermal_points.csv for backbone_soft.py."""
import os, csv, multiprocessing, datetime, numpy as np, qcodes as qc
from scipy.constants import h, k as kB
from kerr_fit import load_psd, temp_range_K, fit_thermal_kerr_cached

R = r"D:\databases CD12_B5_F4"
HERE = os.path.dirname(os.path.abspath(__file__))
# tag: (db, thermal run, background run, ch06 mV).  Run 225's own background (227) is empty: 255 has the same window.
# Left out: v6 298 (mode at 137.98 MHz; the v7 15-44 ladder 5 h later finds it at 137.70), v7 390/411 (mode at
# 136.81 MHz, below the 136.90-137.00 MHz sweeps), v8 640 (only a weak line 35 kHz off the next day's mode)
POINTS = {"g2_v8_225": ("v8", 225, 255, 864.5), "g2_v8_253": ("v8", 253, 255, 864.9), "B_v8_1156": ("v8", 1156, 1158, 821.9)}
WIN_KHZ = 40


def one(tag):
    ver, th, bg, v = POINTS[tag]
    qc.initialise_or_create_database_at(os.path.join(R, "CD12_B5_F4%s.db" % ver))
    x, y, ds = load_psd(th)
    xb, yb, _ = load_psd(bg)
    n = min(len(y), len(yb))
    x, z = x[:n], y[:n] - yb[:n]
    i = np.argmax(np.convolve(z, np.ones(51) / 51, "same"))
    m = abs(x - x[i]) < WIN_KHZ * 1e-3              # fit window around the mode: the full span costs hours
    r = fit_thermal_kerr_cached("pt_" + tag, x[m], z[m])
    lo, hi = temp_range_K(ds.run_timestamp_raw)
    T = 0.5 * (lo + hi)
    return dict(tag=tag, ver=ver, run=th, bg=bg, V_mV=v, T_mK=T * 1e3, f0_MHz=r["f0"] / 1e6, Gamma_Hz=r["Gamma"],
                area_fW=r["area_W"] * 1e15, K_th_Hz=r["beta"] * h * r["f0"] / (kB * T),
                date=datetime.datetime.fromtimestamp(ds.run_timestamp_raw).strftime("%Y-%m-%d %H:%M"))


if __name__ == "__main__":
    with multiprocessing.Pool(len(POINTS)) as p:
        res = p.map(one, list(POINTS))
    with open(os.path.join(HERE, "rowdata", "thermal_points.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(res[0])); w.writeheader(); w.writerows(res)
    for r in res:
        print(r)
