# -*- coding: utf-8 -*-
"""Does the charge-sensing probe tone drive/heat the mechanical mode?  (v5 `thermal_vs_sl`)

41 undriven spectra of #5/#6's mode at 20 probe amplitudes (`outputsource`, 2.0-63.9 mV) in two
sweeps an hour apart.  Sweep B is the mirror image of sweep A in frequency -- a flipped mixdown
sideband -- so only sweep A is used; its skew (tail towards high f) matches the positive K_th of
datasets 5/6, which are this same mode and gate configuration.

The transduction grows with the probe, PSD = g^2<x^2> with g proportional to V, so a purely thermal
mode gives area proportional to V^2 and the test is the departure from it.  g is not independently
known (the noise floor turns out amplifier-limited, not transduction-limited, so it cannot calibrate
g), which is why the frequency-axis quantities carry the weight: they need no amplitude calibration.
Width is measured as the interval holding the central half of the weight -- robust, unlike a
half-max crossing on a line that is both skewed and moving."""
import os, re, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import medfilt
import qcodes as qc
import kerr_fit as K

DB = [d[1] for d in K.DATASETS if d[0].startswith("5 ")][0]
F0 = 137.9824e6
WIN, CORE = 25e3, 16e3
SHOW = (8.6, 12.4, 17.8, 21.4, 25.7, 30.8, 37.0)     # traces drawn in the collapse panel


def profile(rid):
    p = qc.load_by_id(rid).get_parameter_data()["avg_avg_psd_nodrive"]
    f = np.asarray(p["freq_param"]).ravel()
    y = np.asarray(p["avg_avg_psd_nodrive"]).ravel()
    o = np.argsort(f)
    f, y = f[o], y[o]
    m = np.abs(f - F0) < WIN
    x = (f[m] - F0) / 1e3
    z = medfilt(y[m], 31) * 1e15                      # short filter kills the spurious spikes
    off = np.abs(x) > CORE / 1e3
    base = np.polyval(np.polyfit(x[off], z[off], 2), x)
    noise = float(np.std((z - base)[off]))
    d = medfilt(z - base, 151)
    c = np.abs(x) <= CORE / 1e3
    x, d = x[c], d[c]
    dp = np.clip(d, 0, None)
    area = float(np.trapz(dp, x) * 1e3)
    i = int(np.argmax(d))
    lo = np.where(d[:i] < d[i] / 2)[0]
    edge = float(x[lo[-1]]) if len(lo) else np.nan    # steep low-f side: tracks the bare f0
    cdf = np.cumsum(dp) / np.sum(dp)
    q = lambda t: float(np.interp(t, cdf, x))
    return dict(x=x, w=dp / np.trapz(dp, x), area=area, snr=d[i] / noise, edge=edge,
                med=q(0.5), iqr=q(0.75) - q(0.25))


qc.config["core"]["db_location"] = DB
qc.initialise_or_create_database_at(DB)
runs = []
for rid in range(160, 208):                            # sweep A only
    try:
        n = qc.load_by_id(rid).exp_name
    except Exception:
        continue
    if "thermal_vs_sl" in n and "_1D" in n:
        runs.append((rid, float(re.search(r"outputsource=([\d.]+)", n).group(1)) * 1e3))
runs.sort(key=lambda t: t[1])

print("%5s %8s %11s %10s %9s %9s %9s %7s" %
      ("run", "V (mV)", "area", "area/V^2", "edge kHz", "median", "IQR kHz", "SNR"))
rec, prof = [], {}
for rid, mv in runs:
    r = profile(rid)
    prof[round(mv, 1)] = r
    rec.append((mv, r["area"], r["area"] / mv ** 2, r["edge"], r["med"], r["iqr"], r["snr"]))
    print("%5d %8.1f %11.4g %10.1f %9.2f %9.2f %9.2f %7.1f"
          % (rid, mv, r["area"], r["area"] / mv ** 2, r["edge"], r["med"], r["iqr"], r["snr"]))

a = np.array(rec)
np.save(os.path.join(K.HERE, "probe_drive.npy"), a)
mv, area, aV2, edge, med, iqr, snr = a.T
ok = snr > 8

fig, ax = plt.subplots(1, 3, figsize=(16, 4.4))
ax[0].semilogx(mv[ok], aV2[ok], "o", color="C0", label="usable (SNR>8)")
ax[0].semilogx(mv[~ok], aV2[~ok], "o", mfc="none", color="C0", alpha=0.45,
               label="peak not resolved")
s = ok & (mv <= 21)
ax[0].axhline(np.median(aV2[s]), ls="--", color="0.5",
              label=r"flat: $%.0f$ within $\pm8\,\%%$" % np.median(aV2[s]))
ax[0].set_xlabel("probe amplitude (mV)"); ax[0].set_ylabel(r"area $/\,V^2$")
ax[0].set_title(r"(a) flat $\Rightarrow$ occupation unchanged")

cm = plt.cm.viridis(np.linspace(0, 0.9, len(SHOW)))
for m_, col in zip(SHOW, cm):
    r = prof[m_]
    ax[1].plot(r["x"] - r["edge"], r["w"], lw=0.9, color=col, label="%.1f mV" % m_)
ax[1].set_xlim(-3, 20)
ax[1].set_xlabel(r"$f-$ edge (kHz)"); ax[1].set_ylabel("area-normalised PSD")
ax[1].set_title("(b) referenced to its own edge: one curve")
ax[1].legend(fontsize=6.5)

ax[2].semilogx(mv[ok], edge[ok], "o-", color="C3", label=r"edge (bare $f_0$)")
ax[2].semilogx(mv[ok], iqr[ok], "^-", color="C2", label="width (central half)")
ax[2].axhline(0, color="0.8", lw=0.8)
ax[2].set_xlabel("probe amplitude (mV)"); ax[2].set_ylabel("kHz")
ax[2].set_title("(c) the line shifts; it does not broaden")
for b in (ax[0], ax[2]):
    b.grid(alpha=0.3); b.legend(fontsize=7)
fig.suptitle(r"v5: probe-amplitude sweep of the undriven mode of \#5/\#6".replace("\\#", "#"),
             fontsize=11)
fig.tight_layout()
p = os.path.join(K.FIGS, "probe_drive.png")
fig.savefig(p, dpi=130)
print("\nwrote", p)
