"""RLC tank response measured directly: v43 run 1537 (4 Dec 2025, Zurich sweeper on osc0 = probe on the sensor source, demod0 R and phase;
the curve of arXiv:2607.28313 Fig. 1d; found by the database search of 20 Dec 2026). Fit |V| = |A/(1 + iQ(f/f0 - f0/f)) + B| over 1.0-1.5 MHz
(B complex: a few % coherent crosstalk); FWHM of |Z|^2 = f0/Q. Then the #1 background run 1187 refitted with this tank fixed (lock-in
order 8, bandwidth free, noise past the tank B, floor c, +-rate images), and the signal transfer tank x lock-in against the background shape.
usage: python tank_sweep.py -> out_filter/tank_sweep.json, tank_sweep.png"""
import os, sqlite3, json, datetime, numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import median_filter
HERE = os.path.dirname(os.path.abspath(__file__)); OUTD = os.path.join(HERE, "out_filter"); os.makedirs(OUTD, exist_ok=True)
import fe_data as FD
DB43 = "D:/databases CD12_B5_F4/CD12_B5_F4v43_04_12_25_repaired.db"
con = sqlite3.connect("file:%s?mode=ro" % DB43, uri=True)
d = np.array(con.execute('SELECT zurich_oscs0_freq, V_r, Phase FROM "results-1586-1" ORDER BY id').fetchall(), dtype=float)
f = d[~np.isnan(d[:, 1]), 0]; R = d[~np.isnan(d[:, 1]), 1]
u = lambda ff, f0, Q: Q * (ff / f0 - f0 / ff)
k = (f > 1.0e6) & (f < 1.5e6)
mag = lambda p, ff: np.abs(p[0] / (1 + 1j * u(ff, p[1], p[2])) + (p[3] + 1j * p[4]))
fit = least_squares(lambda p: (mag(p, f[k]) - R[k]) / R[k].max(), [R.max(), 1.24e6, 13.0, 0.0, 0.0], x_scale=[R.max(), 1e3, 1.0, R.max() * 0.05, R.max() * 0.05])
A, f0, Q, br, bi = fit.x; FW = f0 / Q
pure = least_squares(lambda p: (np.abs(p[0] / (1 + 1j * u(f[k], p[1], p[2]))) - R[k]) / R[k].max(), [R.max(), 1.24e6, 13.0], x_scale=[R.max(), 1e3, 1.0]).x
print("tank (v43 run 1537): f0 %.5f MHz, FWHM %.2f kHz, Q %.2f, |B|/A %.3f;  pure RLC: f0 %.5f MHz, FWHM %.2f kHz;  rms %.4f of peak" % (
    f0 / 1e6, FW / 1e3, Q, np.hypot(br, bi) / A, pure[1] / 1e6, pure[1] / pure[2] / 1e3, np.sqrt(np.mean(fit.fun ** 2))))
# the #1 background with this tank fixed
FS, F0, NORD = 219726.5625, 1.25e6, 8
x, rows, C = FD.data(None, with_bursts=False); N = C["N"]; X = x * 1e3; good = abs(N / median_filter(N, 41, mode="nearest") - 1) < 0.25
L = lambda ff: 1 / (1 + u(ff, f0, Q) ** 2)
def parts(p):
    H2 = lambda xx: 1 / (1 + (2 * np.pi * xx * p[3]) ** 2) ** NORD
    return (sum(np.exp(p[0]) * L(F0 + X + j * FS) * H2(X + j * FS) for j in (-1, 0, 1)), sum(np.exp(p[1]) * H2(X + j * FS) for j in (-1, 0, 1)),
            np.full(len(X), np.exp(p[2])), H2)
tc0 = np.sqrt(2 ** (1 / NORD) - 1) / (2 * np.pi * 50e3)
g = least_squares(lambda p: np.log(sum(parts(p)[:3])[good]) - np.log(N[good]), [1.0, -4.0, -6.0, tc0], bounds=([-5, -15, -15, tc0 / 3], [5, 5, 5, tc0 * 3]),
                  x_scale=[1, 1, 1, tc0 * 0.1])
a, b, c, H2 = parts(g.x); bw = np.sqrt(2 ** (1 / NORD) - 1) / (2 * np.pi * g.x[3]); rms = float(np.sqrt(np.mean(g.fun ** 2)))
hm = L(F0 + X) * H2(X); hm = hm / np.interp(0, x, hm)                                       # signal transfer: measured tank x lock-in
he = median_filter(N, 41, mode="nearest"); he = he / np.interp(0, x, he)                       # background shape
print("#1 background with this tank: lock-in bandwidth %.1f kHz (order %d), rms %.3f, past the tank %.2f at the tone / %.2f at +30 kHz" % (
    bw / 1e3, NORD, rms, np.interp(0, x, b) / np.interp(0, x, a + b + c), np.interp(30, x, b) / np.interp(30, x, a + b + c)))
print("h_meas / h_emp: " + "  ".join("%+.0f:%.3f" % (v, np.interp(v, x, hm) / np.interp(v, x, he)) for v in (-15, -10, -5, 5, 10, 15, 20, 25, 30)))
json.dump(dict(run="CD12_B5_F4v43_04_12_25_repaired.db run 1537", f0_MHz=f0 / 1e6, fwhm_kHz=FW / 1e3, Q=Q, B_over_A=float(np.hypot(br, bi) / A),
               pure_f0_MHz=pure[1] / 1e6, pure_fwhm_kHz=pure[1] / pure[2] / 1e3, lockin_order=NORD, lockin_bw_kHz=bw / 1e3, bg_rms_log=rms,
               x=x.tolist(), h_meas=hm.tolist(), h_emp=he.tolist()), open(os.path.join(OUTD, "tank_sweep.json"), "w"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(17, 4.6))
ax[0].plot(f / 1e6, (R / R.max()) ** 2, color="0.5", lw=0.8, label="v43 run 1537, $|V|^2$ (normalised)")
ax[0].plot(f[k] / 1e6, (mag(fit.x, f[k]) / R.max()) ** 2, color="C3", lw=1.2, label="tank + 4 %% crosstalk: %.4f MHz, %.1f kHz" % (f0 / 1e6, FW / 1e3))
ax[0].axvline(1.25, color="k", lw=0.8, ls=":", label="demodulation 1.25 MHz"); ax[0].set(xlim=(1.0, 1.5), xlabel="probe frequency (MHz)", ylabel="$|V|^2$",
                                                                                      title="tank response (Fig. 1d of arXiv:2607.28313)")
ax[0].legend(fontsize=8)
for a_, (lo, hi) in ((ax[1], (-60, 60)), (ax[2], (-20, 40))):
    if a_ is ax[1]:
        a_.plot(x, he, color="k", lw=1.2, label="#1 background shape (run 1187, smoothed)"); a_.plot(x, hm, color="C3", lw=1.2, ls="--", label="measured tank x lock-in (%.0f kHz, order %d)" % (bw / 1e3, NORD))
        a_.set(ylabel="readout gain, normalised at the tone", ylim=(0, 1.1))
    else:
        a_.plot(x, hm / he, color="C3", lw=1.2); a_.axhline(1, color="0.5", lw=0.8); a_.set(ylabel="measured tank x lock-in / background shape", ylim=(0.85, 1.05))
    a_.axvspan(-15, 30, color="C0", alpha=0.08, lw=0); a_.set(xlim=(lo, hi), xlabel="offset from drive frequency (kHz)")
ax[1].legend(fontsize=8, loc="lower center"); ax[1].set_title("signal transfer: two estimates"); ax[2].set_title("their ratio (shaded: fit window)")
for a_ in ax:
    a_.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(OUTD, "tank_sweep.png"), dpi=110)
