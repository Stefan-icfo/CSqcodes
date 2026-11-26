"""LaTeX tables of K_th per slice against sensor position for the v39 softening series (memo sec. O): free thermal Kerr fit
with its error; [..]: the K >= 0 value where the free fit is negative; (lm): free fit in a local minimum, K >= 0 solution
used (thermal_forced.py caches)."""
import os, pickle, numpy as np
import backbone_soft as B

HERE = os.path.dirname(os.path.abspath(__file__))
G2 = {"v39_646": (-0.427, "646--747"), "v39_16": (-0.644, "16--161"), "v39_174": (-1.615, "174--319"),
      "v39_332": (-2.055, "332--477"), "v39_490": (-2.49, "490--635")}


def rows(tag):
    z = np.loadtxt(os.path.join(HERE, "rowdata", "softening_%s.csv" % tag), delimiter=",")
    C = pickle.load(open(os.path.join(HERE, "cache", "thermal_forced_softening_%s.pkl" % tag), "rb"))
    top = B.thermal("softening_" + tag, 0.2)["top"]
    ok = np.isfinite(z[:, 3]) & (z[:, 4] < 3 * abs(z[:, 3]) + 50) & (z[:, 5] < 1e4)
    out = []
    for k in np.where(ok)[0]:
        c = C[k]
        K, dK, note = z[k, 3], z[k, 4], ""
        if c["Rp"] < 1:
            K, dK, note = c["Kp"], c["dKp"], "$^{\\rm lm}$"
        f = "%.1f" if max(abs(K), dK) < 100 else "%.0f"
        s = ("$%s" + f + "\\pm" + f + "$") % ("+" if K >= 0 else "-", abs(K), dK) + note
        if K < 0:
            s += (" [" + ("%.1f" if c["Kp"] < 100 else "%.0f") + "]") % c["Kp"]
        out.append(("%.3f" % z[k, 0], "$%+.3f$" % (z[k, 0] - top), s))
    return out, top


def table(tags, label, caption):
    R = {t: rows(t) for t in tags}
    n = max(len(R[t][0]) for t in tags)
    spec = ("@{\\hspace{12pt}}".join(["rrl"] * len(tags)))
    L = ["\\begin{table}[p]", "\\centering\\scriptsize", "\\setlength{\\tabcolsep}{3pt}",
         "\\begin{tabular}{@{}%s@{}}" % spec, "\\toprule",
         " & ".join("\\multicolumn{3}{c}{$g_2=%g$\\,V, runs %s, top %.3f\\,mV}" % (G2[t][0], G2[t][1], R[t][1]) for t in tags) + "\\\\",
         " ".join("\\cmidrule(lr){%d-%d}" % (3 * i + 1, 3 * i + 3) for i in range(len(tags))),
         " & ".join(["$V_{ch06}$ (mV) & $V-V_{top}$ & $K_{\\rm th}$ (Hz)"] * len(tags)) + "\\\\", "\\midrule"]
    for i in range(n):
        L.append(" & ".join(" & ".join(R[t][0][i]) if i < len(R[t][0]) else " & & " for t in tags) + "\\\\")
    L += ["\\bottomrule", "\\end{tabular}", "\\caption{\\label{%s}%s}" % (label, caption), "\\end{table}"]
    return "\n".join(L)


CAP = ("$K_{\\rm th}$ per slice of the %s \\texttt{v39} series (%s), from the free thermal Kerr fit, with its fit error, "
       "against sensor position; $V_{top}$: top of the sensor peak. [\\,]: the value with $K\\geq0$ forced, where the free fit is "
       "negative%s. 200--202\\,mK, $\\bar n+\\frac12\\approx27$.")
A = table(["v39_174", "v39_332", "v39_490"], "tab:v39K1", CAP % ("three narrow-line", "Fig.~\\ref{fig:v39maps}", ""))
Bt = table(["v39_646", "v39_16"], "tab:v39K2", CAP % ("two broad-line", "Fig.~\\ref{fig:v39maps2}",
                                                   "; $^{\\rm lm}$: the free fit had stopped in a local minimum, the better "
                                                   "$K\\geq0$ solution is given"))
if __name__ == "__main__":
    print(A[:1500]); print("...")
