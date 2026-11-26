"""Memo figure: dataset 7's foldover backbone, restricted to the drives where the charge sensor still
transduces linearly.  (a) traces, (b) the saturation that sets the cut, (c) the backbone fit."""
import os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import foldover_fit as F

LAB, NLOW = "B v8 1160", 5
lab, db, ids, th_id, bg_id, memo = [x for x in F.DATASETS if x[0] == LAB][0]
F.qc.config["core"]["db_location"] = db

rows, rids = [], []
for i in ids:
    r = F.load_drive(i)
    if r:
        rows.append(r); rids.append(i)
pk = [F.peak(r) for r in rows]
keep = [j for j, p in enumerate(pk) if p[4] > 6.0]
rows, pk, rids = [rows[j] for j in keep], [pk[j] for j in keep], [rids[j] for j in keep]
amp = np.array([r["amp"] for r in rows])
fpk = np.array([p[0] for p in pk])
Rpk = np.array([p[1] for p in pk])
o = np.argsort(Rpk)
amp, fpk, Rpk = amp[o], fpk[o], Rpk[o]
rows, pk, rids = [rows[i] for i in o], [pk[i] for i in o], [rids[i] for i in o]
used = np.zeros(len(Rpk), bool); used[:NLOW] = True

th = F.thermal(db, th_id, bg_id)
lo, hi = F.temp_range_K(th["ts"])
T = 0.5 * (lo + hi)
nbar = 1.0 / np.expm1(F.h * th["f0"] / (F.kB * T))
s = 50.0 * th["area_W"] / (nbar + 0.5)
u = (Rpk * 1e6) ** 2
f0, b, be, r2 = F._lin(u[used], fpk[used])
K, Ke = b * 1e12 * s, be * 1e12 * s

fig, ax = plt.subplots(1, 3, figsize=(16, 4.3))
cm = plt.cm.viridis(np.linspace(0, 1, len(rows)))
for c, p, uu in zip(cm, pk, used):
    ax[0].plot(p[2] / 1e6, p[3] * 1e6, color=c, lw=1.0 if uu else 0.5,
               alpha=1.0 if uu else 0.45)
ax[0].plot(fpk[used] / 1e6, Rpk[used] * 1e6, "r.-", ms=7, lw=1.1, label="backbone, used")
ax[0].plot(fpk[~used] / 1e6, Rpk[~used] * 1e6, "x", ms=6, color="0.45", label="sensor saturated")
ax[0].set_xlabel("drive frequency (MHz)"); ax[0].set_ylabel(r"$|V_r|$ ($\mu$V)")
ax[0].legend(fontsize=8, loc="upper left")
ax[0].set_title("(a) foldover traces, runs %d-%d" % (min(rids), max(rids)), fontsize=10)

ax[1].loglog(amp[used], (Rpk / amp * 1e3)[used], "o", ms=6, label="used (runs %s)"
             % ", ".join(str(r) for r in sorted(np.array(rids)[used])))
ax[1].loglog(amp[~used], (Rpk / amp * 1e3)[~used], "x", ms=7, color="0.45", label="excluded")
ax[1].axhline(np.median((Rpk / amp * 1e3)[used]), color="r", ls="--", lw=1,
              label="linear transduction")
ax[1].set_xlabel("drive at instrument (mV)")
ax[1].set_ylabel(r"$V_{pk}/$drive ($\mu$V/mV)")
ax[1].legend(fontsize=7)
ax[1].set_title("(b) transduction: flat = linear, falling = saturated", fontsize=10)

ax[2].plot(u[used], fpk[used] / 1e6, "o", ms=6, label="used (%d)" % used.sum())
ax[2].plot(u[~used], fpk[~used] / 1e6, "x", ms=7, color="0.45", label="excluded (%d)" % (~used).sum())
xx = np.linspace(0, u[used].max() * 1.1, 100)
ax[2].plot(xx, (f0 + b * xx) / 1e6, "r-", lw=1.2, label=r"fit, $R^2$=%.5f" % r2)
ax[2].axhline(th["f0"] / 1e6, color="g", ls="--", lw=1,
              label=r"thermal $f_0$ (%+.2f kHz)" % ((th["f0"] - f0) / 1e3))
ax[2].set_xlim(0, u[used].max() * 1.1)
ax[2].set_ylim(fpk[used].min() / 1e6 - 0.0005, max(fpk[used].max(), th["f0"]) / 1e6 + 0.0005)
ax[2].set_xlabel(r"$V_{pk}^2$ ($\mu$V$^2$)"); ax[2].set_ylabel(r"$f_{pk}$ (MHz)")
ax[2].legend(fontsize=7.5, loc="lower right")
ax[2].set_title(r"(c) backbone: $K=%.2f$ Hz (fit err $\pm%.2f$)" % (K, Ke), fontsize=10)
plt.tight_layout()
p = os.path.join(F.FIGS, "foldover_backbone_7.png")
plt.savefig(p, dpi=140); print("wrote", p)
print("runs used: %s" % sorted(np.array(rids)[used]))
print("K = %.4g +- %.2g Hz (fit only)  f0_bb=%.6f  f0_th=%.6f  diff=%+.2f kHz  R2=%.5f"
      % (K, Ke, f0 / 1e6, th["f0"] / 1e6, (th["f0"] - f0) / 1e3, r2))
