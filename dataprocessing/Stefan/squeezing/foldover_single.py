"""K from the single highest-drive foldover trace (run 1160).  When the nonlinear shift greatly
exceeds the linewidth the upper branch hugs the backbone, so one trace maps out f = f0 + c V^2 by
itself, instead of contributing one point to a multi-drive fit."""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import foldover_fit as F

RID = 1160
lab, db, ids, th_id, bg_id, memo = [x for x in F.DATASETS if x[0] == "B v8 1160"][0]
F.qc.config["core"]["db_location"] = db
r = F.load_drive(RID)
f, V = np.asarray(r["f"], float), np.abs(np.asarray(r["c"]))
o = np.argsort(f); f, V = f[o], V[o]

th = F.thermal(db, th_id, bg_id)
lo, hi = F.temp_range_K(th["ts"])
T = 0.5 * (lo + hi)
nbar = 1.0 / np.expm1(F.h * th["f0"] / (F.kB * T))
s = 50.0 * th["area_W"] / (nbar + 0.5)

i_top = int(np.argmax(V))
print("run %d  drive=%.4g mV   peak |V_r|=%.1f uV at %.6f MHz" % (RID, r["amp"], V[i_top] * 1e6, f[i_top] / 1e6))
print("thermal f0=%.6f MHz  Gamma=%.0f Hz  nbar=%.1f" % (th["f0"] / 1e6, th["Gamma"], nbar))
print("nonlinear shift at the jump: %.1f kHz = %.0f linewidths"
      % ((f[i_top] - th["f0"]) / 1e3, (f[i_top] - th["f0"]) / th["Gamma"]))

# The trace is not a single Duffing branch: a deep null at ~151.34 MHz splits it.  Take only the
# segment that ends in the jump-down, i.e. back from the peak to the last minimum before it.
i_min = i_top - int(np.argmin(V[:i_top + 1][::-1]))
br = np.zeros_like(V, bool)
br[i_min:i_top + 1] = True
run_max = 0.0
for i in np.where(br)[0]:                       # keep the monotonically rising envelope
    br[i] = V[i] >= run_max * 0.98
    run_max = max(run_max, V[i])
fb, Vb = f[br], V[br]
print("null before the jump at %.6f MHz (|V_r|=%.1f uV)" % (f[i_min] / 1e6, V[i_min] * 1e6))
print("upper branch: %d points, %.6f-%.6f MHz, |V_r| %.1f-%.1f uV"
      % (br.sum(), fb.min() / 1e6, fb.max() / 1e6, Vb.min() * 1e6, Vb.max() * 1e6))

u = (Vb * 1e6) ** 2
f0, c, ce, r2 = F._lin(u, fb)
K, Ke = c * 1e12 * s, ce * 1e12 * s
print("\nsingle-trace backbone fit  f_pk = f0 + c V^2 :")
print("   f0   = %.6f MHz   (thermal fit %.6f, diff %+.2f kHz)"
      % (f0 / 1e6, th["f0"] / 1e6, (th["f0"] - f0) / 1e3))
print("   R^2  = %.5f" % r2)
print("   K    = %.4g +- %.2g Hz  (fit error only)" % (K, Ke))
print("   n_d at jump = %.4g phonons" % ((Vb.max() ** 2) / (50.0 * th["area_W"]) * (nbar + 0.5)))

# f0 forced to the thermal value: the slope is then the only free parameter
c2 = np.sum((u - u.mean()) * (fb - th["f0"])) / np.sum((u - u.mean()) ** 2) if len(u) > 2 else np.nan
cc = np.sum(u * (fb - th["f0"])) / np.sum(u * u)
print("   with f0 pinned to the thermal value: K = %.4g Hz" % (cc * 1e12 * s))

fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3))
ax[0].plot(f / 1e6, V * 1e6, lw=0.7, color="0.6", label="run %d, %.3g mV" % (RID, r["amp"]))
ax[0].plot(fb / 1e6, Vb * 1e6, "r.", ms=3, label="upper branch used")
ax[0].axvline(th["f0"] / 1e6, color="g", ls="--", lw=1, label=r"thermal $f_0$")
ax[0].set_xlabel("drive frequency (MHz)"); ax[0].set_ylabel(r"$|V_r|$ ($\mu$V)")
ax[0].legend(fontsize=8); ax[0].set_title("(a) single foldover trace", fontsize=10)

ax[1].plot(u, fb / 1e6, "r.", ms=3, label="upper branch")
xx = np.linspace(0, u.max() * 1.05, 50)
ax[1].plot(xx, (f0 + c * xx) / 1e6, "b-", lw=1.2, label=r"fit, $R^2$=%.4f, $K$=%.2f Hz" % (r2, K))
ax[1].axhline(th["f0"] / 1e6, color="g", ls="--", lw=1, label=r"thermal $f_0$")
ax[1].set_xlabel(r"$V_{pk}^2$ ($\mu$V$^2$)"); ax[1].set_ylabel(r"$f$ (MHz)")
ax[1].legend(fontsize=8); ax[1].set_title("(b) backbone from this trace alone", fontsize=10)
plt.tight_layout()
p = os.path.join(F.FIGS, "foldover_single_1160.png")
plt.savefig(p, dpi=140); print("\nwrote", p)
