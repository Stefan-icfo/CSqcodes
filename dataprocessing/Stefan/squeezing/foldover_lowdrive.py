"""Dataset 7 foldover: per-run numbers, and K as a function of how many of the LOWEST drives are kept.
The charge sensor's transduction goes nonlinear at high drive, so the backbone is only trustworthy
where f_pk - f0 is still quadratic in V_pk; this shows where that holds."""
import numpy as np, foldover_fit as F

LAB = "B v8 1160"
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
ts = np.array([r["ts"] for r in rows], float)
fpk = np.array([p[0] for p in pk])
Rpk = np.array([p[1] for p in pk])
o = np.argsort(Rpk)
amp, ts, fpk, Rpk, rids = amp[o], ts[o], fpk[o], Rpk[o], [rids[i] for i in o]

th = F.thermal(db, th_id, bg_id)
lo, hi = F.temp_range_K(th["ts"])
T = 0.5 * (lo + hi)
nbar = 1.0 / np.expm1(F.h * th["f0"] / (F.kB * T))
v2 = 50.0 * th["area_W"]
s = v2 / (nbar + 0.5)

print("thermal run %d, bg %d:  f0=%.6f MHz  Gamma=%.0f Hz  T=%.1f mK  nbar=%.1f  avg_num=%.2f"
      % (th_id, bg_id, th["f0"] / 1e6, th["Gamma"], T * 1e3, nbar, th["avg_num"]))
print("\n%5s %10s %10s %11s %12s %10s" % ("run", "drive_mV", "V_pk_uV", "V_pk^2_uV2", "f_pk_MHz", "n_d"))
nd = Rpk ** 2 / v2 * (nbar + 0.5)
for r, a, R, f, n in zip(rids, amp, Rpk, fpk, nd):
    print("%5d %10.4g %10.1f %11.4g %12.6f %10.4g" % (r, a, R * 1e6, (R * 1e6) ** 2, f / 1e6, n))

print("\nK from the k lowest-amplitude drives (f_pk = f0 + c V_pk^2):")
print("%3s %-22s %12s %10s %9s %10s" % ("k", "runs", "f0_MHz", "R2", "K_Hz", "K_err"))
for k in range(3, len(Rpk) + 1):
    u = (Rpk[:k] * 1e6) ** 2
    a, b, be, r2 = F._lin(u, fpk[:k])
    K, Ke = b * 1e12 * s, be * 1e12 * s
    print("%3d %-22s %12.6f %10.5f %9.3f %10.3f"
          % (k, "%d..%d" % (rids[0], rids[k - 1]), a / 1e6, r2, K, Ke))
print("\nthermal-fit f0 = %.6f MHz (backbone f0 should agree if the sweep is linear-transduced)"
      % (th["f0"] / 1e6))
