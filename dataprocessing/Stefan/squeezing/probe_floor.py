# -*- coding: utf-8 -*-
"""Background noise floor vs probe amplitude (v5 `thermal_vs_sl`, runs 166-246): onset of shot noise?
Probe on the source at osc0, readout through the 1.25 MHz RLC tank (IF = |f_mode - osc0|).
Sweep A (168-206) osc0 = 136.74 MHz, sweep B (208-246) osc0 = 139.24 MHz: same IF band, mirrored axis."""
import os, re, sqlite3, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import qcodes as qc

DB = r"D:\databases CD12_B5_F4\CD12_B5_F4v5.db"
HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "probe_floor_cache.npz")
FC, T = 137.985e6, "T = 33.9-35.0 mK (2025-08-07)"


def load():
    if os.path.exists(CACHE):
        return dict(np.load(CACHE))
    qc.initialise_or_create_database_at(DB)
    c = sqlite3.connect(f"file:{DB}?mode=ro", uri=True)
    rows = c.execute("select r.run_id, e.name, r.run_timestamp from runs r join experiments e on r.exp_id=e.exp_id "
                     "where e.name like '%thermal_vs_sl_1D%' order by r.run_id").fetchall()
    out = dict(rid=[], V=[], ts=[], f=[], psd=[], vfft=[])
    for rid, n, ts in rows:
        d = qc.load_by_id(rid).get_parameter_data()
        f = np.ravel(d["avg_avg_psd_nodrive"]["freq_param"]); o = np.argsort(f)
        out["rid"].append(rid); out["ts"].append(ts)
        out["V"].append(float(re.search(r"outputsource=([\d.]+)", n).group(1)) * 1e3)
        out["f"].append(f[o]); out["psd"].append(np.ravel(d["avg_avg_psd_nodrive"]["avg_avg_psd_nodrive"])[o])
        out["vfft"].append(np.ravel(d["V_fft_avg_avg"]["V_fft_avg_avg"])[o])
        print(rid, out["V"][-1], len(f), flush=True)
    out = {k: np.array(v) for k, v in out.items()}
    np.savez(CACHE, **out)
    return out


def binned(x, y, b=256):
    n = len(x) // b * b
    return x[:n].reshape(-1, b).mean(1), np.median(y[:n].reshape(-1, b), 1)


if __name__ == "__main__":
    D = load()
    x, P, V, rid = (D["f"][0] - FC) / 1e3, D["psd"], D["V"], D["rid"]
    SW = {"A: osc0 136.74 MHz": (rid >= 168) & (rid <= 206), "B: osc0 139.24 MHz": rid >= 208}
    edges = {"low edge": x < -40, "high edge": x > 40}
    res = {}
    for k, s in SW.items():
        i = np.where(s)[0]; ref = np.median(P[i[:3]], 0)
        fl = np.array([[np.median(P[j][m] / ref[m]) for m in edges.values()] for j in i])
        x0 = np.average(x, weights=np.clip(P[i[-4]] - ref, 0, None))           # mode position on this axis
        pk = np.abs(x - x0) < 15
        area = np.array([np.trapz((P[j] - fl[n].mean() * ref)[pk], x[pk]) for n, j in enumerate(i)])
        res[k] = (i, ref, fl, area)
        print(k, "mode at %+.1f kHz" % x0)
        for n, j in enumerate(i):
            print("  %4d %5.1f mV  floor %.3f %.3f  area/V^2 %.3g" % (rid[j], V[j], *fl[n], area[n] / V[j] ** 2))

    fig, ax = plt.subplots(1, 4, figsize=(21, 4.6))
    for a, (k, (i, ref, fl, area)) in zip(ax[:2], res.items()):
        for j in i:
            a.semilogy(*binned(x, P[j]), lw=.8, color=plt.cm.viridis(np.log(V[j] / 2) / np.log(32)))
        for m in edges.values():
            a.axvspan(x[m][0], x[m][-1], color="0.85", zorder=0)
        a.set_title(k + "  (grey: floor bands)", fontsize=9); a.set_xlabel("f - 137.985 MHz (kHz)")
    ax[0].set_ylabel("avg_avg_psd_nodrive (W/Hz)")
    sm = plt.cm.ScalarMappable(cmap="viridis", norm=matplotlib.colors.LogNorm(2, 64)); sm.set_array([])
    fig.colorbar(sm, ax=ax[1], label="probe amplitude (mV)")
    for (k, (i, ref, fl, area)), c in zip(res.items(), ("C3", "C0")):
        ax[2].semilogx(V[i], fl[:, 0], "o-", color=c, ms=4, label=k + ", low edge")
        ax[2].semilogx(V[i], fl[:, 1], "s--", color=c, ms=4, mfc="none", label=k + ", high edge")
        ok = area > 0
        ax[3].loglog(V[i][ok], area[ok] / np.median(area[(V[i] > 8) & (V[i] < 13)]), "o-", color=c, ms=4, label=k)
    vv = np.geomspace(5, 40)
    ax[2].semilogx(vv, 1 + 0.02 * vv / 5, ":", color="0.4", label=r"shot-like: $1+bV$ (2 % at 5 mV)")
    ax[2].axhline(1, color="0.7", lw=.8)
    ax[2].set_xlabel("probe amplitude (mV)"); ax[2].set_ylabel("floor / floor(2-2.9 mV)")
    ax[2].set_title("off-peak floor vs probe", fontsize=9); ax[2].legend(fontsize=6.5)
    ax[3].loglog(vv, (vv / 10.3) ** 2, ":", color="0.4", label=r"$\propto V^2$")
    ax[3].set_xlabel("probe amplitude (mV)"); ax[3].set_ylabel("mode area (norm. at 8-13 mV)")
    ax[3].set_title("mode area: gain / transduction check", fontsize=9); ax[3].legend(fontsize=7)
    for a in ax: a.grid(alpha=.3)
    fig.suptitle("v5 CD12_B5_F4: noise floor away from the 137.98 MHz mode vs probe amplitude, " + T, fontsize=11)
    fig.tight_layout()
    p = os.path.join(HERE, "figs", "probe_floor.png")
    fig.savefig(p, dpi=120); print("wrote", p)
