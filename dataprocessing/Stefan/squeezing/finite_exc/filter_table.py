"""#1 Block 1 of the readout-filter reanalysis: every fit before (out_v1, out_jacobi) and with h divided out (out_filter/emp): shared
parameters, misfit per pair-bin on the seven fitted slices (no tone term) and the median over all 37 slices (all_NAME.json, if run).
usage: python filter_table.py -> printout and out_filter/emp/v1/filter_table.tex (LaTeX rows)"""
import os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D = dict(old=(os.path.join(HERE, "out_v1"), os.path.join(HERE, "out_jacobi")),
                                                             new=(os.path.join(HERE, "out_filter", "emp", "v1"), os.path.join(HERE, "out_filter", "emp", "jacobi")))
FITS = [("stochastic, one $\\delta$ (v5)", 0, "TDflat7", "TDflat7"), ("stochastic, $\\delta$ per slice", 0, "TDflatd", "TDflatd"),
        ("stochastic, $K_2$ free", 0, "TD2flat7", None), ("stochastic, noise $\\propto V^{p}$", 0, "TDnflat7", "TDnflat7"),
        ("orbits V, $\\delta$ per slice", 1, "JBd_V", "JBd_V"), ("orbits V, side peaks $\\times10$", 1, "JBd_V_peaks", "JBd_V_peaks"),
        ("orbits B, $\\delta$ per slice", 1, "JBd_B", None), ("orbits B, side peaks $\\times10$", 1, "JBd_B_peaks", None)]


def load(which, k, name, allname):
    f = os.path.join(D[which][k], "fit_%s.json" % name)
    if not os.path.exists(f):
        return None
    F = json.load(open(f)); p = F["params"]
    if "misfit" in F:                                            # orbit fits (jacobi_dfree)
        mis = F["misfit"]
    elif "whittle_per_bin" in F:                                 # delta per slice (thermal_duffing_fit dfree)
        mis = F["whittle_per_bin"]
    else:
        mis = sum(q["whittle"] for q in F["parts"]) / sum(q["nbins"] for q in F["parts"])
    d = F.get("deltas") or F.get("delta") or p.get("delta")
    dl = "%.2f" % d if isinstance(d, float) else "%.2f--%.2f" % (min(d.values() if isinstance(d, dict) else d), max(d.values() if isinstance(d, dict) else d)) if d else "--"
    a = os.path.join(D[which][k], "all_%s.json" % allname) if allname else None
    med = float(np.median([o["misfit"] for o in json.load(open(a))["rows"] if o["misfit"] is not None])) if a and os.path.exists(a) else None
    return dict(delta=dl, k1=p.get("k1"), k2=p.get("k2"), gamma=p.get("gamma"), c=p.get("c"), A_T=p.get("A_T"), pn=p.get("pn"), mis=mis, med=med)


f2 = lambda v, fmt="%.2f": "--" if v is None else fmt % v
L = []
for lab, k, name, allname in FITS:
    for which in ("old", "new"):
        q = load(which, k, name, allname)
        tag = "before" if which == "old" else "with $h$"
        if q is None:
            L.append("%s & %s & \\multicolumn{8}{c}{(not run yet)}\\\\" % (lab if which == "old" else "", tag)); continue
        L.append("%s & %s & %s & %s & %s & %s & %s & %s & %s & %s\\\\" % (lab if which == "old" else "", tag, q["delta"], f2(q["k1"]),
                 f2(q["k2"], "%.4f") if name == "TD2flat7" else f2(q["pn"]) if name == "TDnflat7" else "--", f2(q["gamma"], "%.3f"), f2(q["c"]),
                 f2(q["A_T"], "%.0f"), f2(q["mis"], "%.1f"), f2(q["med"], "%.1f")))
        print("%-38s %-16s delta %-11s k1 %-6s k2/pn %-7s gamma %-6s c %-5s A_T %-4s misfit7 %-5s median37 %s" % (lab, which, q["delta"], f2(q["k1"]),
              f2(q["k2"], "%.4f") if name == "TD2flat7" else f2(q["pn"]), f2(q["gamma"], "%.3f"), f2(q["c"]), f2(q["A_T"], "%.0f"), f2(q["mis"], "%.1f"), f2(q["med"], "%.1f")))
    L.append("\\midrule")
open(os.path.join(D["new"][0], "filter_table.tex"), "w").write("\n".join(L[:-1]) + "\n")
