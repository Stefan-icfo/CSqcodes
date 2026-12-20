"""#1 readout filter: model of the background run 1187 as noise through the RLC tank and the lock-in demodulator.
RLC (arXiv:2607.28313, Fig. 1d): parallel tank at f_RLC = 1.25 MHz, bandwidth 90 kHz (L 66 uH, R 10 kOhm, C_p 246 pF); the drive (137.977 MHz)
and probe (136.727 MHz) mix to 1.25 MHz + x. Lock-in (run snapshot): demodulator 3 at 1.25 MHz, 3rd-order low-pass, time constant 1.6228 us
(50 kHz bandwidth), rate 219.7 kHz, so the +-1 rate images alias into the +-110 kHz grid. Products of the transfer functions (filters in series):
  N(x) = sum_{k=-1,0,1} [A L(1.25 MHz + x_k) + B] |H(x_k)|^2 + c,   x_k = x + k F_s,
  L(f) = |Z/R|^2 = 1 / (1 + Q^2 (f/f_R - f_R/f)^2),  Q = f_R/df,  f_R = 1.25 MHz + x_R;   |H(x)|^2 = (1 + (2 pi x tc)^2)^-3.
A: noise shaped by the tank (current noise into Z), B: noise added after it (amplifier voltage noise), c: white floor after the filter.
The signal sees L |H|^2; h_sig = L |H|^2 normalised at the tone. Fit of log N over the bins without narrow lines.
The snapshot records order 3, but the background prefers a steeper filter (order 5-8) with the same 50 kHz bandwidth: option order=.
usage: python readout_filter.py [order=3] [tc] -> out_filter/readout_filter_o<order>[_tcfree].json, .png
       (tc: time constant free; fixed: the snapshot value at order 3, else the value giving 50 kHz at that order)"""
import os, sys, json, datetime, numpy as np
from scipy.optimize import least_squares
from scipy.ndimage import median_filter
HERE = os.path.dirname(os.path.abspath(__file__)); OUTD = os.path.join(HERE, "out_filter"); os.makedirs(OUTD, exist_ok=True)
import fe_data as FD
OPT = dict(a.split("=") for a in sys.argv[1:] if "=" in a); TCFREE, NORD, FS, F0 = "tc" in sys.argv[1:], int(OPT.get("order", 3)), 219726.5625, 1.25e6
TC = 1.6228154890995938e-06 if NORD == 3 else np.sqrt(2 ** (1 / NORD) - 1) / (2 * np.pi * 50e3)   # snapshot (order 3) or 50 kHz at this order
SUF = "_o%d%s" % (NORD, "_tcfree" if TCFREE else "")
x, rows, C = FD.data(None, with_bursts=False); N = C["N"]; X = x * 1e3
L = lambda f, fR, df: 1 / (1 + ((fR / df) * (f / fR - fR / f)) ** 2)
H2 = lambda xx, tc: 1 / (1 + (2 * np.pi * xx * tc) ** 2) ** NORD


def parts(p, xx):
    lA, lB, lc, xR, df, tc = p
    rlc = sum(np.exp(lA) * L(F0 + xx + k * FS, F0 + xR, df) * H2(xx + k * FS, tc) for k in (-1, 0, 1))
    amp = sum(np.exp(lB) * H2(xx + k * FS, tc) for k in (-1, 0, 1))
    return rlc, amp, np.full(len(xx), np.exp(lc))


model = lambda p, xx: sum(parts(p, xx))
good = abs(N / median_filter(N, 41, mode="nearest") - 1) < 0.25          # drop narrow lines (e.g. 17.12 kHz)
p0 = [np.log(2.4), np.log(0.05), np.log(0.005), 0.0, 90e3, TC]
lo, hi = [-10, -15, -15, -60e3, 20e3, TC * (1 / 3 if TCFREE else 0.999999)], [5, 5, 5, 60e3, 400e3, TC * (3 if TCFREE else 1.000001)]
fit = least_squares(lambda p: np.log(model(p, X[good])) - np.log(N[good]), p0, bounds=(lo, hi), x_scale=[1, 1, 1, 1e4, 1e4, TC * 0.1])
p = fit.x; res = np.log(model(p, X[good])) - np.log(N[good]); J = fit.jac; cov = np.linalg.pinv(J.T @ J) * np.mean(res ** 2)
err = np.sqrt(np.diag(cov)); rlc, amp, flo = parts(p, X)
hs = L(F0 + X, F0 + p[3], p[4]) * H2(X, p[5]); hs = hs / np.interp(0, x, hs)              # signal transfer, normalised at the tone
he = median_filter(N, 41, mode="nearest"); he = he / np.interp(0, x, he)                   # empirical: smoothed background
w = (x > -15) & (x < 30)
out = dict(A=float(np.exp(p[0])), B=float(np.exp(p[1])), c=float(np.exp(p[2])), x_R_kHz=float(p[3] / 1e3), x_R_err_kHz=float(err[3] / 1e3),
           df_kHz=float(p[4] / 1e3), df_err_kHz=float(err[4] / 1e3), tc_us=float(p[5] * 1e6), tc_free=TCFREE, rms_log=float(np.sqrt(np.mean(res ** 2))),
           B_share_at_0=float(np.interp(0, x, amp) / np.interp(0, x, rlc + amp + flo)), B_share_at_30=float(np.interp(30, x, amp) / np.interp(30, x, rlc + amp + flo)),
           h_sig_over_h_emp_window=[float(v) for v in (hs[w] / he[w]).min(keepdims=True).tolist() + (hs[w] / he[w]).max(keepdims=True).tolist()],
           x=x.tolist(), h_sig=hs.tolist(), h_emp=he.tolist(), nbins=int(good.sum()))
out.update(order=NORD, bw3_kHz=float(np.sqrt(2 ** (1 / NORD) - 1) / (2 * np.pi * p[5]) / 1e3))
json.dump(out, open(os.path.join(OUTD, "readout_filter%s.json" % SUF), "w"))
print("RLC centre x_R = %+.2f kHz (f_R = %.4f MHz), width %.1f kHz (paper: 1.25 MHz, 90 kHz); lock-in order %d, tc %.4f us%s = %.1f kHz bandwidth" % (
    out["x_R_kHz"], (F0 + p[3]) / 1e6, out["df_kHz"], NORD, out["tc_us"], " (free)" if TCFREE else " (fixed)", out["bw3_kHz"]))
print("A %.3f  B %.4f  c %.5f fW/Hz;  B share of N at the tone %.3f, at +30 kHz %.3f;  rms of log residual %.3f over %d bins" % (
    out["A"], out["B"], out["c"], out["B_share_at_0"], out["B_share_at_30"], out["rms_log"], out["nbins"]))
print("h_sig / h_emp in the fit window: %.3f .. %.3f" % tuple(out["h_sig_over_h_emp_window"]))
print("h_sig: " + "  ".join("%+.0f:%.3f" % (v, np.interp(v, x, hs)) for v in (-90, -60, -30, -15, -8, 0, 10, 20, 30, 60, 90)))
print("h_emp: " + "  ".join("%+.0f:%.3f" % (v, np.interp(v, x, he)) for v in (-90, -60, -30, -15, -8, 0, 10, 20, 30, 60, 90)))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
DAY = datetime.datetime.fromtimestamp(FD.ladder()[0]["t_start"]).strftime("%Y-%m-%d")
TL = next("fridge %.0f mK" % (1e3 * float(l.split()[2])) for l in open(os.path.join(FD.HERE, *[".."] * 4, "minmaxtemp_triton2_CD12_B5_F4.txt")) if l.split()[0] == DAY)
fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
ax[0].semilogy(x, N, color="0.65", lw=0.5, label="background run 1187")
ax[0].semilogy(x, rlc + amp + flo, color="k", lw=1.3, label="model")
ax[0].semilogy(x, rlc, color="C3", lw=1, ls="--", label="through RLC and lock-in")
ax[0].semilogy(x, amp, color="C0", lw=1, ls="--", label="after RLC, through lock-in (B)")
ax[0].semilogy(x, flo, color="C2", lw=1, ls=":", label="white floor (c)")
ax[0].set(xlabel="offset from drive frequency (kHz)", ylabel="fW/Hz", xlim=(-110, 110), ylim=(1e-3, 5),
          title="RLC %.4f MHz, %.0f kHz wide; lock-in order %d, %.0f kHz" % ((F0 + p[3]) / 1e6, p[4] / 1e3, NORD, out["bw3_kHz"]))
ax[0].legend(fontsize=8, loc="lower center")
ax[1].plot(x, N / (rlc + amp + flo), color="0.4", lw=0.5); ax[1].plot(x, median_filter(N, 41, mode="nearest") / (rlc + amp + flo), color="k", lw=1.2)
ax[1].axhline(1, color="C3", lw=0.8); ax[1].set(xlabel="offset from drive frequency (kHz)", ylabel="data / model", xlim=(-110, 110), ylim=(0.8, 1.2),
                                                title="residual (grey: per bin; black: 41-bin running median)")
ax[2].plot(x, he, color="k", lw=1.2, label="empirical: smoothed background / its value at the tone")
ax[2].plot(x, hs, color="C3", lw=1.2, ls="--", label="model: signal transfer, RLC x lock-in")
ax[2].axvspan(-15, 30, color="C0", alpha=0.08, lw=0, label="fit window"); ax[2].set(xlabel="offset from drive frequency (kHz)", ylabel="h", xlim=(-110, 110),
                                                                                     ylim=(0, 1.1), title="readout gain for the signal, normalised at the tone")
ax[2].legend(fontsize=8, loc="lower center")
for a in ax:
    a.grid(alpha=0.3, which="both")
fig.suptitle("#1, %s: model of the background run" % TL, fontsize=10); fig.tight_layout()
fig.savefig(os.path.join(OUTD, "readout_filter%s.png" % SUF), dpi=110)
