# -*- coding: utf-8 -*-
"""Scan every demodulated time-domain trace for an asymmetric phase-space blob.

Undriven, [H] PRX Sec. V requires a circular Gaussian: phi_j = 0, <dx1^2> = <dx2^2>, <z^2> = 0.
A non-zero <z^2> needs a phase reference, i.e. a coherent/driven component (or squeezing about
it); free thermal motion detuned from the demod rotates and averages <z^2> to zero.  So

    S = |<z^2>| / <|z|^2>

is the asymmetry statistic: 0 for a circular blob, 1 for a fully one-dimensional one.  For a
circular Gaussian with N_eff independent samples the estimator has a noise floor ~1/sqrt(N_eff),
so runs are ranked by S/floor rather than by S.

Grouping: experiment names embed gate voltages, drive levels and timings, so nearly every run
lands in its own experiment.  Digit runs are collapsed to '#', and a group is kept only if its
result table really has time_param/x/y -- that is what separates the 78 genuine time-trace groups
(8398 runs) from the ~750 spectra, conductance sweeps and stability maps whose names happen to
match.  Run acf_groups.json's builder (enum) first; this reads that file.
"""
import os, sys, json, time, numpy as np
import acf_core as A

MAXSAMP = 400000
PER_GROUP = 6
GROUPS = "acf_groups.json"
OUT = "acf_blob_scan.json"
DRIVEN = ("driven", "fidelity", "signalto", "decaytime", "ringdown", "ringup")


def stats(db, run):
    d = A.load_fast(db, run, maxsamp=MAXSAMP)
    if len(d["x"]) < 20000:
        raise ValueError("too short: %d" % len(d["x"]))
    z = d["x"] + 1j * d["y"]
    C = np.abs(A.acf_stack(z, d["bursts"], 3000).mean(0))
    tc = A.t_1e(np.arange(3000) * d["dt"], C)
    if not np.isfinite(tc) or tc <= 0:
        tc = d["dt"]
    mu = z.mean()
    dz = z - mu
    p = np.mean(np.abs(dz) ** 2)
    z2 = np.mean(dz ** 2)
    neff = max(1.0, len(z) * d["dt"] / (2 * tc))
    return dict(name=d["name"], T_mK=d["T_mK"], dt=d["dt"], n=len(z), tau_c_s=float(tc),
                sx=float(np.std(dz.real)), sy=float(np.std(dz.imag)),
                ratio=float(np.std(dz.real) / np.std(dz.imag)), S=float(abs(z2) / p),
                arg=float(np.angle(z2)), mean_over_sigma=float(abs(mu) / np.sqrt(p)),
                neff=float(neff), floor=float(1 / np.sqrt(neff)),
                sig=float(abs(z2) / p * np.sqrt(neff)))


groups = {tuple(k.split("|", 1)): v for k, v in json.load(open(GROUPS)).items()}
print("%d groups, %d runs; scanning up to %d per group\n" % (
    len(groups), sum(len(v) for v in groups.values()), PER_GROUP))
res, t0, ng = {}, time.time(), len(groups)
print("%-3s %-24s %-30s %6s %3s %7s %8s %9s %8s %7s"
      % ("#", "db", "experiment (normalised)", "run", "drv", "ratio", "S", "floor", "S/floor",
         "arg"))
for gi, ((db, en), rs) in enumerate(sorted(groups.items())):
    drv = any(k in en.lower() for k in DRIVEN)
    for run in rs[::max(1, len(rs) // PER_GROUP)][:PER_GROUP]:
        try:
            r = stats(db, run)
        except Exception as e:
            print("%-3d %-24s %-30s %6d %3s  skipped (%s)"
                  % (gi, db[:24], en[:30], run, "D" if drv else "-", str(e)[:40]))
            continue
        r.update(db=db, exp=en, run=run, nruns=len(rs), runs=rs, driven=bool(drv))
        res["%s|%s|%d" % (db, en, run)] = r
        print("%-3d %-24s %-30s %6d %3s %7.4f %8.5f %9.5f %8.1f %7.2f"
              % (gi, db[:24], en[:30], run, "D" if drv else "-", r["ratio"], r["S"],
                 r["floor"], r["sig"], r["arg"]))
        sys.stdout.flush()
    if gi % 5 == 0:
        json.dump(res, open(OUT, "w"), indent=1)
        if gi:
            el = (time.time() - t0) / 60.0
            print("   [%d/%d groups, %.1f min, ~%.0f min left]" % (gi, ng, el, el * (ng - gi) / gi))
json.dump(res, open(OUT, "w"), indent=1)
print("\nelapsed %.1f min; wrote %s" % ((time.time() - t0) / 60.0, OUT))

v = list(res.values())
und = [r for r in v if not r["driven"]]
dr = [r for r in v if r["driven"]]
for lab, g in (("undriven", und), ("driven", dr)):
    if not g:
        continue
    s = np.array([r["S"] for r in g])
    print("\n%s: %d runs, S median %.5f, 90th pct %.5f, max %.5f"
          % (lab, len(g), np.median(s), np.percentile(s, 90), s.max()))
print("\nmost asymmetric (S/floor):")
for r in sorted(v, key=lambda r: -r["sig"])[:30]:
    print("  %8.1f  S=%.4f ratio=%7.3f arg=%+.2f  %s  %s / %s run %d"
          % (r["sig"], r["S"], r["ratio"], r["arg"], "DRIVEN" if r["driven"] else "      ",
             r["db"], r["exp"][:30], r["run"]))
