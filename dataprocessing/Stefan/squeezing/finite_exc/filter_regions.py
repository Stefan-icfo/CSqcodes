"""#1: where a whole-spectrum fit misses, by frequency region: misfit per bin and model/data signal area (input-referred, (P - N - floor)/h).
Reads OUT/all_NAME.json (slices_all.py run, or thermal_duffing_fit dfree for TDflatd); the model is rebuilt with d2fit.mu_of (flat background re-fitted).
usage: python filter_regions.py NAME [NAME ...]  (FE_FILTER=emp for the filtered fits) -> out_filter/<FE_FILTER>/v1/regions_NAME.json (no filter: out_filter/emp/v1/regions_NAME_nofilter.json)"""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); NAMES = sys.argv[1:] or ["TDflatd"]
import fe_data as FD
sys.path.insert(0, os.path.normpath(os.path.join(HERE, "..", "..", "..", "simulations")))
DR = [r["drive_uV"] for r in FD.ladder() if r["drive_uV"] != 3418]
sys.argv = ["thermal_duffing_fit.py", "all", "rows=" + ",".join(map(str, DR)), "bg=flat", "both"]
import thermal_duffing_fit as T
DF = T.DF
REG = [("weak side", -15, -0.7), ("0.7-10", 0.7, 10), ("10-20", 10, 20), ("20-30", 20, 30)]
x, bw, use, tw, R, IV = T.prepare(); g = lambda r: 1.0 if r.get("h") is None else r["h"]
for NAME in NAMES:
    E = json.load(open(os.path.join(FD.OUT, "all_%s.json" % NAME))); out = []
    for r, o in zip(R, E["rows"]):
        p = dict(E["params"], delta=o.get("delta", E["params"].get("delta"))); mu = DF.mu_of(p, r, np.asarray(o["S"]), x); u = r["use"]
        i = np.where(u)[0]; i = i[:len(i) // 2 * 2].reshape(-1, 2); i = i[i[:, 1] - i[:, 0] == 1]
        Pm, mm, vm = r["P"][i].mean(1), np.maximum(mu[i].mean(1), 1e-6), r["var"][i].mean(1) / 2; dev = mm ** 2 / vm * (np.log(mm / Pm) + Pm / mm - 1); xp = x[i].mean(1)
        sd, sm = (r["P"] - r["N"] - r["floor"]) / g(r), (mu - r["N"] - r["floor"]) / g(r)
        q = dict(label=r["label"], uV=o["uV"], fit=o["uV"] in E["fit_rows"], misfit=float(dev.sum() / len(dev)))
        for lab, a, b in REG:
            k, kk = (xp > a) & (xp < b), u & (x > a) & (x < b)
            q[lab] = dict(misfit=float(dev[k].mean()), ratio=float(sm[kk].sum() / sd[kk].sum()))
        out.append(q)
    json.dump(dict(name=NAME, filt=FD.FILT, regions=REG, rows=out), open(os.path.join(FD.OUT if FD.FILT else os.path.join(HERE, "out_filter", "emp", "v1"), "regions_%s%s.json" % (NAME, "" if FD.FILT else "_nofilter")), "w"), indent=1)
    print("%s (%s): misfit per bin and model/data area by region" % (NAME, FD.FILT or "no filter"))
    for q in out:
        if q["uV"] >= 107:
            print("  %-9s %s %5.1f | " % (q["label"], "*" if q["fit"] else " ", q["misfit"]) + " | ".join("%s %5.1f %.2f" % (l, q[l]["misfit"], q[l]["ratio"]) for l, _, _ in REG))
