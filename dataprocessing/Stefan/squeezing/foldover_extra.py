"""Foldover K from drive ladders found by the database sweep, using the linear-transduction cut:
V_pk/V_drive must be flat (a Duffing peak amplitude is set by damping, so it stays linear in drive
however nonlinear the mechanics); where it falls off, the charge sensor is saturating."""
import os, sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import qcodes as qc
import kerr_fit as K
import foldover_fit as F

ROOT = r"D:\databases CD12_B5_F4"
# label, db, run range, thermal id, bg id, satellite-route K for comparison
JOBS = [
    # thermal 3030 is at gcs 0.95685 (dataset 10's sit); the ladder is at 0.95748, the other flank
    ("v11 ladder, ds10 thermal (gcs mismatched)", "CD12_B5_F4v11", range(3034, 3082), 3030, 3032, 91.0),
    # thermal 2712 is at gcs 0.957482, matching the ladder; nearest background is 2885 (0.9568)
    ("v11 ladder, own-gcs thermal 2712", "CD12_B5_F4v11", range(3034, 3082), 2712, 2885, 91.0),
]


def run_job(label, dbn, ids, th_id, bg_id, k_sat, flat_tol=0.6):
    db = os.path.join(ROOT, dbn + ".db")
    qc.config["core"]["db_location"] = db
    qc.initialise_or_create_database_at(db)
    rows = [r for r in (F.load_drive(i) for i in ids) if r]
    if not rows:
        print("  no loadable runs"); return
    pk = [F.peak(r) for r in rows]
    keep = [j for j, p in enumerate(pk) if p[4] > 6.0]
    rows, pk = [rows[j] for j in keep], [pk[j] for j in keep]
    amp = np.array([r["amp"] for r in rows])
    fpk = np.array([p[0] for p in pk])
    Rpk = np.array([p[1] for p in pk])
    o = np.argsort(amp)
    amp, fpk, Rpk = amp[o], fpk[o], Rpk[o]
    rids = [rows[i]["rid"] for i in o]

    th = F.thermal(db, th_id, bg_id)
    lo, hi = F.temp_range_K(th["ts"])
    T = 0.5 * (lo + hi)
    nbar = 1.0 / np.expm1(F.h * th["f0"] / (F.kB * T))
    s = 50.0 * th["area_W"] / (nbar + 0.5)
    print("  %d usable sweeps, drives %.3g-%.3g mV" % (len(amp), amp.min(), amp.max()))
    print("  thermal run %d - bg %d: f0=%.6f MHz  Gamma=%.0f Hz  T=%.1f mK  nbar=%.2f"
          % (th_id, bg_id, th["f0"] / 1e6, th["Gamma"], T * 1e3, nbar))

    ratio = Rpk / (amp * 1e-3)
    ref = np.max(ratio)                        # transduction gain at the most linear (lowest) end
    lin = ratio >= flat_tol * ref
    if lin.sum() < 3:
        lin = np.argsort(-ratio) < max(4, int(0.3 * len(ratio)))
    print("  linear-transduction window: %d of %d sweeps, drives %.3g-%.3g mV (runs %d-%d)"
          % (lin.sum(), len(lin), amp[lin].min(), amp[lin].max(),
             min(np.array(rids)[lin]), max(np.array(rids)[lin])))

    u = (Rpk * 1e6) ** 2
    f0, c, ce, r2 = F._lin(u[lin], fpk[lin])
    Kf, Ke = c * 1e12 * s, ce * 1e12 * s
    nd = Rpk ** 2 / (50.0 * th["area_W"]) * (nbar + 0.5)
    print("  backbone: f0=%.6f MHz (thermal %.6f, miss %+.2f kHz)  R2=%.5f" %
          (f0 / 1e6, th["f0"] / 1e6, (th["f0"] - f0) / 1e3, r2))
    print("  K_foldover = %.4g +- %.2g Hz (fit only)   n_d = %.3g .. %.3g" %
          (Kf, Ke, nd[lin].min(), nd[lin].max()))
    print("  satellite route K = %.4g Hz   ->  satellites / foldover = %.2f" % (k_sat, k_sat / Kf))

    fig, ax = plt.subplots(1, 3, figsize=(16, 4.2))
    cm = plt.cm.viridis(np.linspace(0, 1, len(rows)))
    for c_, p, uu in zip(cm, [pk[i] for i in o], lin):
        ax[0].plot(p[2] / 1e6, p[3] * 1e6, color=c_, lw=1.0 if uu else 0.4, alpha=1.0 if uu else 0.4)
    ax[0].plot(fpk[lin] / 1e6, Rpk[lin] * 1e6, "r.-", ms=5, lw=1.0, label="backbone, used")
    ax[0].plot(fpk[~lin] / 1e6, Rpk[~lin] * 1e6, "x", ms=5, color="0.45", label="saturated")
    ax[0].axvline(th["f0"] / 1e6, color="g", ls=":", lw=1.2, label=r"thermal $f_0$")
    ax[0].set_xlabel("drive frequency (MHz)"); ax[0].set_ylabel(r"$|V_r|$ ($\mu$V)")
    ax[0].legend(fontsize=7); ax[0].set_title("(a) %s" % label, fontsize=9)

    ax[1].loglog(amp[lin], ratio[lin] * 1e3, "o", ms=5, label="used")
    ax[1].loglog(amp[~lin], ratio[~lin] * 1e3, "x", ms=6, color="0.45", label="saturated")
    ax[1].axhline(ref * 1e3, color="r", ls="--", lw=1, label="linear transduction")
    ax[1].set_xlabel("drive (mV)"); ax[1].set_ylabel(r"$V_{pk}/$drive")
    ax[1].legend(fontsize=7); ax[1].set_title("(b) transduction test", fontsize=9)

    ax[2].plot(u[lin], fpk[lin] / 1e6, "o", ms=5, label="used (%d)" % lin.sum())
    xx = np.linspace(0, u[lin].max() * 1.05, 60)
    ax[2].plot(xx, (f0 + c * xx) / 1e6, "r-", lw=1.2, label=r"$R^2$=%.4f" % r2)
    ax[2].axhline(th["f0"] / 1e6, color="g", ls="--", lw=1,
                  label=r"thermal $f_0$ (%+.2f kHz)" % ((th["f0"] - f0) / 1e3))
    ax[2].set_xlim(0, u[lin].max() * 1.05)
    ax[2].set_xlabel(r"$V_{pk}^2$ ($\mu$V$^2$)"); ax[2].set_ylabel(r"$f_{pk}$ (MHz)")
    ax[2].legend(fontsize=7)
    ax[2].set_title(r"(c) $K=%.3g$ Hz vs satellites %.3g Hz" % (Kf, k_sat), fontsize=9)
    plt.tight_layout()
    p = os.path.join(K.FIGS, "foldover_extra_%s.png" % dbn.replace("CD12_B5_F4", ""))
    plt.savefig(p, dpi=140); plt.close(fig)
    print("  wrote %s" % os.path.basename(p))


for j in JOBS:
    print("\n=== %s ===" % j[0])
    try:
        run_job(*j)
    except Exception as e:
        print("  FAILED: %r" % (e,))
