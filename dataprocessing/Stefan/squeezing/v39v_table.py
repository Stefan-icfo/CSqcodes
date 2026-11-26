"""v39 g2 = -2.49 V: K_th per slice with the background subtracted in power (P - P_bg) and in voltage ((V - V_bg)^2, the
acquisition's stored spectrum), both fits with the floor held >= 0 (thermal_forced.py caches, fmin = 0); LaTeX table."""
import os, pickle, numpy as np
import backbone_soft as B

HERE = os.path.dirname(os.path.abspath(__file__))


def load(tag):
    z = np.loadtxt(os.path.join(HERE, "rowdata", "softening_%s.csv" % tag), delimiter=",")
    C = pickle.load(open(os.path.join(HERE, "cache", "thermal_forced_softening_%s_f0.pkl" % tag), "rb"))
    out = {}
    for k, c in C.items():
        K, dK, held = (c["Kp"], c["dKp"], True) if (c["Rp"] < 1) else (c["K"], c["dK"], False)
        out[round(z[k, 0], 3)] = dict(K=K, dK=dK, Kp=c["Kp"], A=z[k, 7], lm=held)
    return out


def fmt(s):
    if s is None:
        return "--"
    f = "%.1f" if max(abs(s["K"]), s["dK"]) < 100 else "%.0f"
    t = ("$%s" + f + "\\pm" + f + "$") % ("+" if s["K"] >= 0 else "-", abs(s["K"]), s["dK"])
    return t + (" [%.1f]" % s["Kp"] if s["K"] < 0 else "") + ("$^{\\rm lm}$" if s["lm"] else "")


def table():
    P, Vv = load("v39_490"), load("v39v_490")
    top = B.thermal("softening_v39_490", 0.2)["top"]
    L = ["\\begin{tabular}{@{}rrllr@{}}", "\\toprule",
         "$V_{ch06}$ (mV) & $V-V_{top}$ (mV) & $K_{\\rm th}$, power (Hz) & $K_{\\rm th}$, voltage (Hz) & area ratio\\\\", "\\midrule"]
    for v in sorted(set(P) | set(Vv)):
        p, q = P.get(v), Vv.get(v)
        ratio = "%.2f" % (q["A"] / p["A"]) if p and q and p["A"] > 0 else "--"
        L.append("%.3f & $%+.3f$ & %s & %s & %s\\\\" % (v, v - top, fmt(p), fmt(q), ratio))
    L += ["\\bottomrule", "\\end{tabular}"]
    return "\n".join(L), P, Vv


if __name__ == "__main__":
    t, P, Vv = table()
    print(t)
    common = sorted(set(P) & set(Vv))
    print("slices: power %d, voltage %d, common %d" % (len(P), len(Vv), len(common)))
    print("median K power %.1f, voltage %.1f Hz; median area ratio %.3f" % (np.median([P[v]["K"] for v in P]), np.median([Vv[v]["K"] for v in Vv]),
                                                                           np.median([Vv[v]["A"] / P[v]["A"] for v in common if P[v]["A"] > 0])))
