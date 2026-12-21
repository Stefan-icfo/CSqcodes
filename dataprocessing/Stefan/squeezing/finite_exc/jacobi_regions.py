"""#1: where the orbit (Jacobi) fits with delta per slice miss, by region, as filter_regions.py: misfit per bin and model/data signal area
((P - N - floor)/h), on the seven fitted slices, for v5 and the four orbit fits (fit_JBd_<B|V>[_peaks].json).
usage: python jacobi_regions.py  (FE_FILTER=emp for the fits with h) -> out_filter/emp/jacobi/jacobi_regions[_nofilter].json and printout"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["jacobi_fit.py", "fit"]
import jacobi_fit as J
T, DF, FD = J.T, J.DF, J.FD
REG = [("weak side", -15, -0.7), ("0.7-10", 0.7, 10), ("10-20", 10, 20), ("20-30", 20, 30)]
x, bw, use, tw, R, IV = T.prepare(); g = lambda r: 1.0 if r.get("h") is None else r["h"]
F = dict(v5=J.V5, **{k: json.load(open(os.path.join(FD.JOUT, "fit_JBd_%s.json" % k))) for k in ("V", "V_peaks", "B", "B_peaks")})
out = {}
for k, E in F.items():
    out[k] = []
    for i, r in enumerate(R):
        mu = DF.mu_of(E["params"], r, np.asarray(E["model"][i]["S"]), x); u = r["use"]
        j = np.where(u)[0]; j = j[:len(j) // 2 * 2].reshape(-1, 2); j = j[j[:, 1] - j[:, 0] == 1]
        Pm, mm, vm = r["P"][j].mean(1), np.maximum(mu[j].mean(1), 1e-6), r["var"][j].mean(1) / 2; dev = mm ** 2 / vm * (np.log(mm / Pm) + Pm / mm - 1); xp = x[j].mean(1)
        sd, sm = (r["P"] - r["N"] - r["floor"]) / g(r), (mu - r["N"] - r["floor"]) / g(r)
        q = dict(label=r["label"], misfit=float(dev.mean()))
        for lab, a, b in REG:
            kk = u & (x > a) & (x < b); q[lab] = dict(misfit=float(dev[(xp > a) & (xp < b)].mean()), ratio=float(sm[kk].sum() / sd[kk].sum()))
        out[k].append(q)
    print("%s (%s): misfit per bin and model/data area by region" % (k, FD.FILT or "no filter"))
    for q in out[k]:
        print("  %-9s %5.1f | " % (q["label"], q["misfit"]) + " | ".join("%s %5.1f %.2f" % (l, q[l]["misfit"], q[l]["ratio"]) for l, _, _ in REG))
D = FD.JOUT if FD.FILT else os.path.join(HERE, "out_filter", "emp", "jacobi")          # never into out_jacobi
json.dump(dict(filt=FD.FILT, regions=REG, fits=out), open(os.path.join(D, "jacobi_regions%s.json" % ("" if FD.FILT else "_nofilter")), "w"), indent=1)
if FD.FILT:                                         # rows of the memo table (readout_filter_fits_v2): ranges over the seven slices
    rg = lambda v, f: (f + "--" + f) % (min(v), max(v))
    with open(os.path.join(D, "jacobi_regions_table.tex"), "w") as fh:
        for k, lab in (("v5", "v5 (stochastic, common $\\delta$)"), ("V", "orbits V"), ("V_peaks", "orbits V, side peaks $\\times10$"), ("B", "orbits B"),
                       ("B_peaks", "orbits B, side peaks $\\times10$")):
            Q = out[k]; fh.write("%s & %s & " % (lab, rg([q["misfit"] for q in Q], "%.1f")) + " & ".join(rg([q[l]["ratio"] for q in Q], "%.2f") for l, _, _ in REG) + " \\\\\n")
