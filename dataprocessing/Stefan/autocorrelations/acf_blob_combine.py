# -*- coding: utf-8 -*-
"""Combine whole run-blocks into one dataset to push down the asymmetry noise floor.

S = |<z^2>|/<|z|^2> has a floor ~1/sqrt(N_eff) for a circular Gaussian, so combining M runs
lowers it by sqrt(M).  <z^2> is complex, so runs are combined COHERENTLY (sum numerators and
denominators).  Its argument is the orientation of the blob: arg = 0 means sx > sy, arg = pi
means sy > sx, and arg = +-pi/2 means the elongation lies at 45 deg, i.e. a pure <xy>
correlation -- which is what a quadrature (I/Q) phase error in the demodulator produces.

Reported per block:
  S_coh   coherent estimate and its significance against the floor
  arg     orientation of the coherent <z^2>; the same value in unrelated databases would mark
          it as an instrument constant rather than anything physical
  R       phase coherence across runs (1 = locked, ~0 = random)
  sx/sy   variance ratio, which responds to a gain imbalance but not to a phase error

Blocks are named by their key in acf_groups.json.
"""
import sys, json, time, numpy as np
import acf_core as A

GROUPS = "acf_groups.json"
OUT = "acf_blob_combine.json"
NLAG = 3000
BLOCKS = [
    "CD12_B5_F4v24_01_11_25.db|_demodtimetrace",
    "CD12_B5_F4v39_29_11_25.db|_demodtimetrace",
    "CD12_B5_F4v38_28_11_25.db|_demodtimetrace",
    "CD12_B5_F4v19_211025.db|_demodtimetrace",
    "CD12_B5_F4v46_07_12_25.db|_demodtimetrace",
]

groups = json.load(open(GROUPS))
try:
    out = json.load(open(OUT))
except Exception:
    out = {}

for key in BLOCKS:
    if key not in groups:
        print("missing group: %s" % key)
        continue
    runs = groups[key]
    db = key.split("|", 1)[0]
    print("\n=== %s   (%d runs, %d..%d)" % (key, len(runs), runs[0], runs[-1]))
    Z2, P, NEFF, per, t0 = 0j, 0.0, 0.0, [], time.time()
    for i, run in enumerate(runs):
        try:
            d = A.load_fast(db, run)
            if len(d["x"]) < 20000:
                continue
            z = d["x"] + 1j * d["y"]
            C = np.abs(A.acf_stack(z, d["bursts"], NLAG).mean(0))
            tc = A.t_1e(np.arange(NLAG) * d["dt"], C)
            if not np.isfinite(tc) or tc <= 0:
                tc = d["dt"]
            dz = z - z.mean()
            z2, p, n = np.mean(dz ** 2), np.mean(np.abs(dz) ** 2), len(dz)
            if not (np.isfinite(p) and p > 0 and np.isfinite(z2)):
                continue
            neff = max(1.0, n * d["dt"] / (2 * tc))
            Z2 += z2 * n
            P += p * n
            NEFF += neff
            per.append(dict(run=run, S=float(abs(z2) / p), floor=float(1 / np.sqrt(neff)),
                            phase=float(np.angle(z2)), sx=float(np.std(dz.real)),
                            sy=float(np.std(dz.imag)), neff=float(neff), tau_c=float(tc)))
        except Exception:
            continue
        if i % 25 == 0:
            el = (time.time() - t0) / 60.0
            print("   [%d/%d, %.1f min, ~%.0f min left]"
                  % (i, len(runs), el, el * (len(runs) - i) / max(1, i)))
            sys.stdout.flush()
    if not per:
        print("   no usable runs")
        continue
    S_coh, floor = abs(Z2) / P, 1 / np.sqrt(NEFF)
    s = np.array([v["S"] for v in per])
    f = np.array([v["floor"] for v in per])
    ph = np.array([v["phase"] for v in per])
    rat = np.array([v["sx"] / v["sy"] for v in per])
    R = abs(np.mean(np.exp(1j * ph)))
    S_inc = float(np.sqrt(max(0.0, np.mean(s ** 2 - f ** 2))))
    print("   %d runs used, N_eff = %.3g, %.1f min" % (len(per), NEFF, (time.time()-t0)/60))
    print("   S_coh = %.6f  floor %.6f  ->  %.1f sigma   arg = %+.3f rad (%+.1f deg)"
          % (S_coh, floor, S_coh / floor, np.angle(Z2), np.degrees(np.angle(Z2))))
    print("   S_inc = %.6f   R = %.3f   sx/sy = %.5f +- %.5f"
          % (S_inc, R, rat.mean(), rat.std() / np.sqrt(len(rat))))
    out[key] = dict(nruns=len(per), neff=float(NEFF), S_coh=float(S_coh), floor=float(floor),
                    sigma=float(S_coh / floor), arg=float(np.angle(Z2)), S_inc=S_inc,
                    phase_coherence=float(R), ratio_mean=float(rat.mean()),
                    ratio_sem=float(rat.std() / np.sqrt(len(rat))), per_run=per)
    json.dump(out, open(OUT, "w"), indent=1)
json.dump(out, open(OUT, "w"), indent=1)
print("\nwrote", OUT)
print("\n%-56s %8s %9s %8s %9s" % ("block", "S_coh", "floor", "sigma", "arg(deg)"))
for k, v in out.items():
    print("%-56s %8.5f %9.5f %8.1f %9.1f"
          % (k[:56], v["S_coh"], v["floor"], v["sigma"], np.degrees(v["arg"])))
