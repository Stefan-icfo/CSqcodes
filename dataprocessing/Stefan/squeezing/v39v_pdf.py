"""Short PDF: v39 g2 = -2.49 V softening with the background subtracted in voltage (the acquisition's (V - V_bg)^2), its
example fits, and K_th per slice against the power-subtracted analysis (both with the fitted floor held >= 0)."""
import os, shutil, subprocess
import v39v_table as VT

HERE = os.path.dirname(os.path.abspath(__file__))
M = os.path.join(HERE, "memos")
FD = os.path.join(M, "figs_v39v")
os.makedirs(FD, exist_ok=True)
for f in ("softening_v39v_490.png", "thermal_slices_v39v_490_f0.png"):
    shutil.copy(os.path.join(HERE, "figs", f), os.path.join(FD, f))
tab, P, Vv = VT.table()
TEX = r"""\documentclass[10pt]{article}
\usepackage[a4paper,margin=1.2cm]{geometry}
\usepackage{graphicx,booktabs}
\setlength{\parindent}{0pt}
\begin{document}
\textbf{v39, $g_2=-2.49$\,V} (runs 490--635, background 489, 202\,mK), background subtracted in voltage: the acquisition's
own $(V-V_{bg})^2/50\,\mathrm{RBW}$ spectrum; fitted floor held $\geq0$.
\begin{center}\includegraphics[width=\textwidth]{figs_v39v/softening_v39v_490.png}\end{center}
{\small Same series as in the memo (power subtraction, Fig.~39 there); %(ntr)d of 37 slices tracked and fitted here.}

\clearpage
\begin{center}\includegraphics[width=\textwidth]{figs_v39v/thermal_slices_v39v_490_f0.png}\end{center}
{\small Example slices, voltage-subtracted: free fit (colour), $K\geq0$ (dashed, where the free one is negative), $K=0$ (dotted).}

\clearpage
\begin{center}\footnotesize
%(tab)s
\end{center}
{\small $K_{\rm th}$ per slice, power ($P-P_{bg}$) against voltage ($(V-V_{bg})^2$) subtraction, both with the floor held $\geq0$;
[\,]: $K\geq0$ value where the free fit is negative; lm: free fit in a local minimum, $K\geq0$ solution given. Area ratio:
fitted line area, voltage over power. Medians: %(mp).1f\,Hz (power), %(mv).1f\,Hz (voltage).}
\end{document}
"""
if __name__ == "__main__":
    import numpy as np
    s = TEX % dict(tab=tab, ntr=len(Vv), mp=np.median([v["K"] for v in P.values()]), mv=np.median([v["K"] for v in Vv.values()]))
    open(os.path.join(M, "v39_voltage_check.tex"), "w", encoding="utf-8").write(s)
    for _ in range(2):
        subprocess.run(["pdflatex", "-interaction=nonstopmode", "v39_voltage_check.tex"], cwd=M, capture_output=True)
    print(open(os.path.join(M, "v39_voltage_check.log"), encoding="latin-1").read().count("\n!"), "errors")
