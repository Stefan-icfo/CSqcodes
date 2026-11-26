"""Are v2 runs 871/921/922/925 a usable foldover ladder for dataset 1?
Checks sit position, then the two things that decide usability: linear transduction
(V_pk/V_drive flat) and whether f_pk vs V_pk^2 extrapolates to the thermal f0."""
import os, re, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import qcodes as qc
import kerr_fit as K
import foldover_fit as F

V2 = [d[1] for d in K.DATASETS if d[0].startswith("1 ")][0]
qc.config["core"]["db_location"] = V2
qc.initialise_or_create_database_at(V2)
RUNS = (871, 921, 922, 925)
amp_re = re.compile(r"_([\d.]+)mV on gate")
gcs_re = re.compile(r"gcs=([\d.]+)")

# dataset 1's own thermal calibration
lab, db, bg, ids, th_id, grp, opts = [d for d in K.DATASETS if d[0].startswith("1 ")][0]
x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, list(ids), th_id)
th = K.fit_thermal_kerr_cached(lab, x_th, y_th)
T_lo, T_hi = K.temp_range_K(ts)
T = 0.5 * (T_lo + T_hi)
nbar = 1.0 / np.expm1(K.h * th["f0"] / (K.kB * T))
s = 50.0 * th["area_W"] / (nbar + 0.5)
print("dataset 1 thermal: f0=%.6f MHz  Gamma=%.0f Hz  T=%.1f mK  nbar=%.2f  Area=%.4g W"
      % (th["f0"] / 1e6, th["Gamma"], T * 1e3, nbar, th["area_W"]))
print("dataset 1 sit position: ch06 = 0.96665 V\n")

rows = []
for rid in RUNS:
    ds = qc.load_by_id(rid)
    en = ds.exp_name
    p = ds.get_parameter_data()
    if "V_r" not in p:
        print("%5d  no V_r" % rid); continue
    k = [c for c in p["V_r"] if c != "V_r"][0]
    f = np.asarray(p["V_r"][k]).ravel()
    V = np.abs(np.asarray(p["V_r"]["V_r"]).ravel())
    o = np.argsort(f); f, V = f[o], V[o]
    a = float(amp_re.search(en).group(1))
    g = float(gcs_re.search(en).group(1))
    i = int(np.argmax(V))
    rows.append(dict(rid=rid, amp=a, gcs=g, f=f, V=V, fpk=f[i], Vpk=V[i], n=len(f)))
    print("%5d  drive=%5.2f mV  gcs=%.5f  n=%4d  span %.4f-%.4f MHz  V_pk=%8.2f uV at %.6f MHz"
          % (rid, a, g, len(f), f.min() / 1e6, f.max() / 1e6, V[i] * 1e6, f[i] / 1e6))

use = [r for r in rows if abs(r["gcs"] - 0.96665) < 1e-5]
print("\nat dataset 1's sit position: runs %s" % [r["rid"] for r in use])
print("%5s %9s %10s %12s %14s" % ("run", "drive_mV", "V_pk_uV", "V_pk/drive", "f_pk_MHz"))
for r in sorted(use, key=lambda q: q["amp"]):
    print("%5d %9.2f %10.2f %12.4f %14.6f"
          % (r["rid"], r["amp"], r["Vpk"] * 1e6, r["Vpk"] * 1e6 / r["amp"], r["fpk"] / 1e6))

# order-of-magnitude K per run: K ~ (f_pk - f0) / n_d, n_d from the same thermal calibration.
# No multi-point fit, so a single trace suffices; valid only if f_pk - f0 really is the Kerr shift.
print("\norder-of-magnitude K per run  (K = (f_pk - f0)/n_d, dataset 1 thermal calibration):")
print("%5s %9s %10s %12s %10s %11s" % ("run", "drive_mV", "V_pk_uV", "f_pk-f0_Hz", "n_d", "K_Hz"))
for r in sorted(rows, key=lambda q: q["amp"]):
    nd = (r["Vpk"] ** 2) / (50.0 * th["area_W"]) * (nbar + 0.5)
    df = r["fpk"] - th["f0"]
    print("%5d %9.2f %10.2f %12.1f %10.4g %11.4g%s"
          % (r["rid"], r["amp"], r["Vpk"] * 1e6, df, nd, df / nd,
             "   <- different gcs AND resonance" if abs(r["gcs"] - 0.96665) > 1e-5 else ""))

if len(use) >= 3:
    u = np.array([(r["Vpk"] * 1e6) ** 2 for r in use])
    y = np.array([r["fpk"] for r in use])
    o = np.argsort(u); u, y = u[o], y[o]
    f0, c, ce, r2 = F._lin(u, y)
    print("\nbackbone on %d points: f0=%.6f MHz (thermal %.6f, miss %+.2f kHz)  R2=%.5f  K=%.4g Hz"
          % (len(u), f0 / 1e6, th["f0"] / 1e6, (th["f0"] - f0) / 1e3, r2, c * 1e12 * s))
    cc = np.sum(u * (y - th["f0"])) / np.sum(u * u)
    print("f0 pinned to thermal:  K = %.4g Hz" % (cc * 1e12 * s))

fig, ax = plt.subplots(1, 3, figsize=(16.5, 4.3))
for r in rows:
    st = "-" if abs(r["gcs"] - 0.96665) < 1e-5 else "--"
    ax[0].plot(r["f"] / 1e6, r["V"] * 1e6, st, lw=1.0,
               label="%d: %.2f mV, gcs=%.5f" % (r["rid"], r["amp"], r["gcs"]))
ax[0].axvline(th["f0"] / 1e6, color="g", ls=":", lw=1.2, label=r"thermal $f_0$")
ax[0].set_xlabel("drive frequency (MHz)"); ax[0].set_ylabel(r"$|V_r|$ ($\mu$V)")
ax[0].legend(fontsize=7); ax[0].set_title("(a) v2 mechanical sweeps", fontsize=10)
ax[1].loglog([r["amp"] for r in rows], [r["Vpk"] * 1e6 for r in rows], "o", ms=7)
for r in rows:
    ax[1].annotate(str(r["rid"]), (r["amp"], r["Vpk"] * 1e6), fontsize=7,
                   textcoords="offset points", xytext=(4, 3))
ax[1].set_xlabel("drive (mV)"); ax[1].set_ylabel(r"$V_{pk}$ ($\mu$V)")
ax[1].set_title("(b) response vs drive", fontsize=10)

# (c) the two runs at dataset 1's sit position, each on its own: this is where the quoted K
# comes from, one trace at a time, since two drives cannot make a backbone
pair = sorted([r for r in rows if r["rid"] in (921, 925)], key=lambda q: q["amp"])
lo = min([th["f0"]] + [r["fpk"] for r in pair]) - 12e3
hi = max([th["f0"]] + [r["fpk"] for r in pair]) + 12e3
txt = []
for r, col in zip(pair, ("C1", "C3")):
    m = (r["f"] >= lo) & (r["f"] <= hi)
    ax[2].plot((r["f"][m] - th["f0"]) / 1e3, r["V"][m] * 1e6, "-", lw=0.8, color=col, alpha=0.85,
               label="%d, %.2f mV" % (r["rid"], r["amp"]))
    nd = (r["Vpk"] ** 2) / (50.0 * th["area_W"]) * (nbar + 0.5)
    df = r["fpk"] - th["f0"]
    ax[2].plot(df / 1e3, r["Vpk"] * 1e6, "v", color=col, ms=9, mec="k", mew=0.6, zorder=5)
    txt.append((col, r"%d:  $\Delta f$=%.1f kHz,  $n_d$=%.1f,  $K$=%.0f Hz"
                % (r["rid"], df / 1e3, nd, df / nd)))
for i, (col, s_) in enumerate(txt):
    ax[2].text(0.03, 0.96 - 0.075 * i, s_, transform=ax[2].transAxes, color=col, fontsize=8,
               va="top", bbox=dict(fc="white", ec="none", alpha=0.75, pad=1.5))
ax[2].axvline(0, color="g", ls=":", lw=1.2, label=r"thermal $f_0$")
ax[2].set_xlabel(r"$f - f_0$ (kHz)"); ax[2].set_ylabel(r"$|V_r|$ ($\mu$V)")
ax[2].legend(fontsize=7, loc="lower right")
ax[2].set_title(r"(c) the two usable runs: $K=(f_{pk}-f_0)/n_d$ each", fontsize=10)
plt.tight_layout()
p = os.path.join(K.FIGS, "foldover_v2_check.png")
plt.savefig(p, dpi=140); print("\nwrote", p)
