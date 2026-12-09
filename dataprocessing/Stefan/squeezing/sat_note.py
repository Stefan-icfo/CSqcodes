"""Builds memos/satellite_strong_weak.tex (and the PDF) from memos/figs_satsw, rowdata/sat_table.json, rowdata/sat_model_table.json"""
import os, json, subprocess, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
M = os.path.join(HERE, "memos")
T = json.load(open(os.path.join(HERE, "rowdata", "sat_table.json")))
MT = json.load(open(os.path.join(HERE, "rowdata", "sat_model_table.json")))
TMK = {"1 v2 951": 34, "3 v4 29": 34, "4 v4 152": 34, "5 v5 4": 34, "6 v5 66": 34, "7 v8 1074": 133, "8 v8 1381": 137,
       "9 v8 1708": 137, "10 v11 2948": 157}
sg = lambda v, d=2: "$%+.*f$" % (d, round(v, d) + 0.0) if np.isfinite(v) else "--"


def row(lab):
    o = T[lab]
    f = lambda v, e: sg(v) + ((r"\,{\scriptsize$\pm$%.2f}" % e) if np.isfinite(e) else "")
    side = "equal" if abs(np.log(o["hr"])) < 0.5 else o["strong"]
    return (r"\#%s & %s & %d & %d & %.2f--%.2f & %s & %.0f & %.0f & %s & %s & %s & %s\\" % (
        lab.split()[0], o["group"], TMK[lab], o["rows"], o["ratio"][0], o["ratio"][1], side, o["hr"], o["coth2"],
        f(o["step_s"], o["step_s_e"]), sg(o["lin_s"]), f(o["step_w"], o["step_w_e"]), sg(o["lin_w"])))


def mrow(name, fac):
    c = []
    for lab in ("4 v4 152", "1 v2 951"):
        r = [q for q in MT if q["lab"] == lab and abs(q["fac"] - (1.0 if fac is None else fac)) < 1e-6][0]
        m, G = (r["data"] if fac is None else r["model"]), r["G"]
        gone = m["shift"] / G > 1
        c += ["%.2f" % r["ratio"] if fac != 0 else r"$\to0$", sg(m["shift"] / G, 1), "%.2f" % (m["g"] / G),
              "--" if gone else "%.0f" % m["hr"], "--" if gone else sg(m["step_s"])]
    return name + " & " + " & ".join(c) + r"\\"


TABLE = "\n".join(row(l) for l in T)
MTABLE = "\n".join([mrow("data", None), r"\midrule", mrow("model, measured ratio", 1.0), mrow(r"model, ratio $\times0.3$", 0.3),
                    mrow(r"model, ratio $\times0.1$", 0.1), mrow(r"model, ratio $\times0.03$", 0.03), mrow("exact linear [H]", 0.0)])

TEX = r"""\documentclass[10pt]{article}
\usepackage[a4paper,margin=1.6cm]{geometry}
\usepackage{graphicx,booktabs,amsmath,amssymb}
\setlength{\parindent}{0pt}\setlength{\parskip}{4pt}
\makeatletter\newcommand{\captionof}[1]{\def\@captype{#1}\caption}\makeatother
\setlength{\abovecaptionskip}{2pt}
\newcommand{\fig}[3][\textwidth]{\par\begin{center}\small\includegraphics[width=#1]{figs/figs_satsw/#2}\captionof{figure}{#3}\end{center}}
\pagestyle{plain}
\begin{document}
{\Large\textbf{The strong and the weak satellite: lineshapes in all nine datasets}}\\[3pt]
{\small\sloppy CD12\_B5\_F4, the satellite ladders \#1--\#10 of the Kerr memo. [H] = Huber \emph{et al.}, PRX \textbf{10}, 021066 (2020).
Scripts in \texttt{dataprocessing/Stefan/squeezing}: \texttt{sat\_strong\_weak.py}, \texttt{sat\_strong\_weak\_figs.py}, \texttt{sat\_table.py},
\texttt{sat\_orbits.py}, \texttt{sat\_langevin.py}, \texttt{sat\_langevin\_scan.py}, \texttt{sat\_note.py}.\par}

\textbf{Question.} The satellite of \#1 is not a Lorentzian. Is that true of the strongly transduced satellite only, and in which
datasets?

\textbf{Answer.}
\begin{itemize}\itemsep1pt
\item \textbf{Group A (\#1, \#3--\#6, 34\,mK): only the strong satellite departs from its expected lineshape} (Fig.~\ref{fig:all}).
It carries a raised level that starts at the satellite and continues outward, 5--12\,\%% of its height (Fig.~\ref{fig:steps}),
and moves with the satellite from row to row (Fig.~\ref{fig:overlay}): it belongs to the satellite, not to a fixed background. In
\#3 the strong satellite, and the step with it, is the lower one, although \#3 and \#4 share gates, sensor point and $\delta\omega$.
\item \textbf{The weak satellite follows the exact linear lineshape} of [H] (without the two-Lorentzian approximation), which is
itself lopsided, steeper outward than inward; that is its small negative step. The same theory gives the strong satellite no step.
\item \textbf{Groups B--D (\#7--\#10, 133--157\,mK): both satellites follow the linear lineshape}, no step.
\item Within group A the step grows with the thermal-to-driven energy ratio $(\bar n+\tfrac12)/n_d$ (Fig.~\ref{fig:steps}); B--D
sit mostly at $0.02$--$0.4$. The ratio alone does not decide: \#3 has the step at $0.2$--$0.6$, \#10 not at $0.1$--$0.4$.
\item \textbf{Thermal noise on the Duffing resonator does not explain it} (p.~\pageref{sec:model}): at the measured ratio the model's
satellites are much broader and more lopsided than measured; at the ratio that reproduces the measured satellites (3--30$\times$
lower) the model has no step. This also questions $n_d$, and hence $K$, of group A.
\item Caveat: in a single fit window a sloped baseline takes up most of the step (Fig.~\ref{fig:base}); the evidence is the
comparison between satellites and between rows.
\item Side observation: \#1, \#4, \#5, \#6 sit on a broad ($\pm$50--100\,kHz) background, higher on the strong side, in \#1, \#5,
\#6 also without drive (Fig.~\ref{fig:bg}). Groups B--D have none.
\end{itemize}

\begin{center}
\footnotesize
\setlength{\tabcolsep}{3.5pt}
\begin{tabular}{@{}lllrrcrrrrrr@{}}
\toprule
 & grp & $T$ & rows & $(\bar n+\frac12)/n_d$ & strong & \multicolumn{2}{c}{$A_s/A_w$} & \multicolumn{2}{c}{strong: step / height} & \multicolumn{2}{c}{weak: step / height}\\
\cmidrule(lr){7-8}\cmidrule(lr){9-10}\cmidrule(l){11-12}
 & & (mK) & & & side & meas. & $\coth^2\varphi_j$ & data & exact lin. & data & exact lin.\\
\midrule
%(TABLE)s
\bottomrule
\end{tabular}
\captionof{table}{\label{tab:sum}Rows: resolved rows ($\omega_j>4\Gamma_{\rm sat}$) with both satellites fitted; the ratio range is
over these (\#9: one row at 6.4, the others $\le0.8$). $A_s/A_w$: measured height ratio (median over rows) and [H, Eq.~12]'s
$\coth^2\varphi_j$, $\varphi_j=\frac14\ln[(3u-\delta\omega)/(u-\delta\omega)]$, from each row's $u$ and $\delta\omega$; [H] put the
stronger satellite at the upper frequency for a hardening mode. Step: median level just outside the satellite ($3$--$8\gamma$) minus
just inside ($-8$ to $-3\gamma$, kept $>3$\,kHz from the tone), over the satellite height; median over the rows where the inside
region exists, $\pm$ half the interquartile range. Exact lin.: the same on [H]'s linear spectrum at each row's $u$, $\delta\omega$,
$\Gamma$.}
\end{center}

\textbf{Method.} Each resolved row, each satellite on its own: window $\pm6\gamma$ about $\pm\omega_j$ (at most $0.45\omega_j$),
rebinned to ${\approx}\gamma/6$; outward coordinate $u=s(f-f_F)-\omega_j$, $s$ the side. Baseline from the two edge strips of the
window; Lorentzian fitted to the core ($|u-u_0|<1.5\gamma$) only, so the wings are free to differ from it; profile normalised to that
height and width, rows averaged with noise weights. The weak satellite is fitted at the mirror position even where the row fit of the
memo set its height to zero (\#1, \#4, \#5): it is there in every row, 5--30$\times$ below the strong one. The exact linear spectrum
(\texttt{sat\_langevin.linear}) is the Langevin equation below, linearised about the driven state, solved in frequency space, and
put through the identical analysis.

\clearpage
\fig[0.93\textwidth]{lineshapes.png}{\label{fig:all}Both satellites of all nine datasets, each normalised to its own height and width
and averaged over rows (band: standard error), in the outward coordinate; constant baseline, i.e.\ the usual Lorentzian-plus-offset
view. Dashed: [H]'s exact linear spectrum at each row's $u$, $\delta\omega$, $\Gamma$, through the same analysis. It makes the weak
satellite lopsided (broad inward, steep outward) and leaves the strong one nearly symmetric. Group A: the weak satellite follows it, the
strong one is steep inward and raised outward. Groups B--D: data and theory agree. Narrow side peaks in \#7 and \#8 are the
second-order arc at ${\approx}2\omega_j$ and fixed lines.}

\fig{steps.png}{\label{fig:steps}The same without any fit: level just outside minus just inside each satellite, over its height,
per row (small) and per dataset (large, median), against the thermal-to-driven energy ratio; diamonds: the exact linear spectrum.
Strong satellite: linear theory $0$ everywhere; data $0$ in groups B--D, $+0.05$ to $+0.12$ in group A, rising with the ratio. Weak
satellite: data and theory both slightly negative.}

\clearpage
\fig{overlay.png}{\label{fig:overlay}Four rows of a ladder on one axis, light to dark with drive; triangles mark both satellites of
each row. In \#4 and \#1 (strong side upper) the level beyond each strong satellite is several times higher than between the tone
and the satellite, and at a fixed frequency it drops once the satellite has moved past it: the raised level begins at the satellite
and moves out with it as the drive grows. The weak side stays flat. \#3 is the mirror image (strong side lower). \#7 (group B) has nothing of the kind.}

\fig{baselines.png}{\label{fig:base}Baseline dependence. Top: constant baseline (as Fig.~\ref{fig:all}). Bottom: straight line through
the two window edges. The line removes any smooth slope, which straightens the weak satellite, but it also takes up most of a step, so
the strong satellite of \#4 now looks almost Lorentzian too; \#1 keeps its departure. \#10: the two satellites are the same under
either baseline.}

\clearpage
\fig{background.png}{\label{fig:bg}Full span, one driven row (blue) and the undriven reference run (grey) of every dataset. \#1,
\#5, \#6: a broad background, higher on the strong side, the same with and without drive (\#5: lower without). \#4: there with
drive only; its reference (run 117) was taken before the ladder. \#3: no broad background, many narrow lines. Groups B--D: no
lopsided background (\#10's driven rows sit on a raised, flat floor); the grey peaks away from $f_F$ in \#8, \#9 are the thermal peak
of the reference.}

\clearpage
\textbf{\large Is it the thermal motion about the driven state?}\label{sec:model}

Forward model, no free parameter: the Duffing resonator in the frame of the drive [H, Eq.~4] with white thermal noise, at each row's
measured $u=Kn_d$, $\delta\omega$, $\Gamma$ and $(\bar n+\frac12)/n_d$:
\[\dot x_1=-\Gamma x_1+(ur^2-\delta\omega)\,x_2+\xi_1,\qquad \dot x_2=-\Gamma x_2-(ur^2-\delta\omega)\,x_1+f+\xi_2,\qquad
\langle\xi_i(t)\xi_j(t')\rangle=\Gamma\,\frac{\bar n+\frac12}{n_d}\,\delta_{ij}\,\delta(t-t'),\]
$r^2=x_1^2+x_2^2$, amplitudes in units of the driven one ($r=1$ is the driven state; undriven, $\langle r^2\rangle=(\bar n+\frac12)/n_d$).
Spectrum of $x_1-ix_2$ from 128 trajectories (stochastic Heun), then the same analysis as for the data. In the linear limit it gives
[H]: widths $\Gamma$ and $A_s/A_w=\coth^2\varphi_j$ to 2\,\%%.

Mechanism in the model: an excursion far from the driven state precesses faster than $\omega_j$ and on a nearly circular orbit, so
its power lands outward of the strong satellite and hardly at the weak one (\texttt{sat\_orbits.py}, \#4: for an orbit of rms
$1.3\times$ the driven amplitude the weak-side share falls from $\tanh^2\varphi_j=0.06$ to $0.01$; at $1.9\times$ the orbit frequency is
$1.5\,\omega_j$). That is the one-sidedness of the data. The question is whether it comes with the right size.

\fig{model.png}{\label{fig:model}One row each, data (black) and model, normalised to the strong satellite's peak; triangles: measured
$\pm\omega_j$. The model has no detector floor or background; compare the satellites. \#7: model and data agree (the model satellite
sits 4\,\%% inside $\omega_j$: the thermal pull that the linear inversion for $u$ ignores). \#4, \#1 at the measured ratio (solid): broad
strong satellite, weak one too small; in \#1 the pair turns into one broad hump moved outward. At a tenth of the ratio (dashed) the
satellites match the data, but nothing like the raised level outward of the strong satellite.}

\begin{center}
\footnotesize
\setlength{\tabcolsep}{4pt}
\begin{tabular}{@{}lrrrrrrrrrr@{}}
\toprule
 & \multicolumn{5}{c}{\#4, 5907\,$\mu$V} & \multicolumn{5}{c}{\#1, 5907\,$\mu$V}\\
\cmidrule(lr){2-6}\cmidrule(l){7-11}
 & $(\bar n+\frac12)/n_d$ & shift/$\Gamma$ & $\gamma/\Gamma$ & $A_s/A_w$ & step & $(\bar n+\frac12)/n_d$ & shift/$\Gamma$ & $\gamma/\Gamma$ & $A_s/A_w$ & step\\
\midrule
%(MTABLE)s
\bottomrule
\end{tabular}
\captionof{table}{\label{tab:model}Strong satellite of one row, measured and modelled, through the same analysis. Shift: strong peak
minus $\omega_j$; $\gamma$: fitted half width; step as in Table~\ref{tab:sum}. Exact linear: [H] without the Lorentzian approximation.
\#1 at the measured ratio: no weak satellite, no step defined (--). The 1978\,$\mu$V rows behave the same.}
\end{center}

\begin{itemize}\itemsep1pt
\item \#7 (group B, ratio 0.06): model and data agree, $A_s/A_w=5.2$ against $4.7$, same widths.
\item Group A at the measured ratio: model satellites $1.5$--$1.9\Gamma$ wide (data $0.7$--$0.9\Gamma$), the weak one 2--6$\times$
too small (\#4) or absent (\#1), and in \#1 the strong one moved out by $2\Gamma$. None of this is in the data.
\item Lowering the ratio by 3--10 (\#4) or 10--30 (\#1) recovers the measured satellites. There the model has no step ($-0.10$ to
$-0.01$; data $+0.08$, $+0.10$). No ratio gives both: Gaussian thermal noise on a Duffing resonator does not make the step.
\item Consequence for $K$: the group A satellites look as if the fluctuations about the driven state were 3--30$\times$ smaller than
$(\bar n+\frac12)/n_d$ says. $n_d$ = tone area / thermal-peak area $\times(\bar n+\frac12)$; if the error sits there (tone power lost
to its skirt, or a thermal reference that does not represent the mode during the ladder), $K=u/n_d$ of group A is too large by the
same factor. Otherwise the resonator is not a Duffing with white thermal noise. To be checked.
\item What could make the step: it needs large excursions, while the narrow satellites forbid frequent ones. Rare large kicks (e.g.\
charge switching) that decay back along fast, circular orbits would add power outward of the strong satellite only. Testable in the
demodulated time traces (bursts above $f_F+\omega_j$).
\end{itemize}
\end{document}
"""


def build():
    s = TEX % dict(TABLE=TABLE, MTABLE=MTABLE)
    open(os.path.join(M, "satellite_strong_weak.tex"), "w", encoding="utf-8").write(s)
    for _ in range(2):
        subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "satellite_strong_weak.tex"], cwd=M,
                       capture_output=True, timeout=300)
    log = open(os.path.join(M, "satellite_strong_weak.log"), encoding="latin-1").read()
    print(log.count("\n!"), "errors;", [l for l in log.splitlines() if "Output written" in l or "undefined" in l.lower()])


if __name__ == "__main__":
    build()
