"""Strong against weak satellite, #1 and #10 only: figures memos/figs_satsw/s110_*.png and memos/satellite_1_10.pdf."""
import os, subprocess, numpy as np
from scipy.optimize import least_squares
import sat_strong_weak as S
from sat_strong_weak_figs import linD, nbar, plt, FD, STRONG, WEAK, INK, MUTED, T_MK

DMAX = {"1 v2 951": 1e9, "10 v11 2948": 30000}          # #10 above 30 mV: satellites irregular, off the fitted w_j
EX = {"1 v2 951": 2849, "10 v11 2948": 29533}            # example rows
REF = {"1 v2 951": 1185, "10 v11 2948": 3030}            # undriven reference runs
TT = np.linspace(-8, 8, 321)
SIDE = (("weak", -1, WEAK), ("strong", +1, STRONG))      # both datasets: strong satellite upper


def fitsat(D, k, s):
    """Lorentzian + constant, robust, symmetric window about the satellite (inner side kept 3 kHz from the tone)"""
    w, g0, y = D["w"][k], max(D["g"][k], 0.6 * D["G"]), D["Y"][k]
    u = s * D["df"] - w
    f = (np.abs(u) < min(8 * g0, w - max(3.0, 4 * D["G"]))) & ~D["bad"]
    c0 = np.median(y[f & (np.abs(u) > 3 * g0)])
    dd = np.diff(y[f]); sig = 1.4826 * np.median(np.abs(dd - np.median(dd))) / np.sqrt(2)
    return least_squares(lambda p: p[3] + S.lor(u[f], *p[:3]) - y[f], [y[f].max() - c0, 0, g0, c0], loss="soft_l1", f_scale=2 * sig,
                         bounds=([0, -g0, 0.3 * g0, -np.inf], [np.inf, g0, 3 * g0, np.inf])).x


def profile(D, k, s):
    A, u0, g, c = fitsat(D, k, s)
    u = s * D["df"] - D["w"][k]
    m = (u > -(D["w"][k] - max(3.0, 4 * D["G"]))) & ~D["bad"]
    o = np.argsort(u[m])
    return np.interp(TT, ((u[m] - u0) / g)[o], ((D["Y"][k][m] - c) / A)[o], left=np.nan, right=np.nan)


def collect(lab):
    D = S.load(lab)
    dth = (D["x_th"] - D["fF"]) * 1e3; o = np.argsort(dth)
    D["Yth"] = np.interp(D["df"], dth[o], D["y_th"][o])
    st = [q for q in S.steps(D) if np.isfinite(q["strong"]) and q["drive"] <= DMAX[lab]]
    ks = [int(np.argmin(np.abs(D["drive"] - q["drive"]))) for q in st]
    lt = {round(q["drive"]): q for q in S.steps(linD(D))}
    th = {round(q["drive"]): q for q in S.steps(dict(D, Y=np.tile(D["Yth"], (len(D["rows"]), 1))))}
    P = {nm: np.array([profile(D, k, s) for k in ks]) for nm, s, _ in SIDE}
    return dict(D=D, st=st, ks=ks, P=P, lt=[lt[round(q["drive"])] for q in st], th=[th[round(q["drive"])] for q in st])


def fig_profiles(C, lin=False):
    fig, ax = plt.subplots(2, 2, figsize=(8.6, 5.4 if lin else 6.3), sharey=True)
    ya = 0.5 if lin else 0.05
    for a2, (lab, c) in zip(ax, C.items()):
        for a, (nm, s, col) in zip(a2, SIDE):
            P = c["P"][nm]
            y = np.where(np.isfinite(P).sum(0) >= 2, np.nanmedian(np.where(np.isfinite(P), P, np.nan), 0), np.nan)
            pl = a.plot if lin else a.semilogy
            pl(s * TT, y if lin else np.clip(y, 1e-3, None), color=col, lw=1.6, label="data")
            pl(s * TT, 1 / (1 + TT ** 2), ":", color=INK, lw=1.1, label="Lorentzian")
            if lin:
                a.axhline(0, color=MUTED, lw=0.6)
            a.set(xlim=(-8, 8), ylim=(-0.15, 1.1) if lin else (5e-3, 1.6), title="%s (%d mK): %s satellite, $f_F%s\\omega_j$" % (
                "#" + lab.split()[0], T_MK[lab], nm, "+" if s > 0 else "-"), xlabel=r"$(f-f_F%s\omega_j)/\gamma$" % ("-" if s > 0 else "+"))
            a.annotate("", xy=(0.5 - 0.42 * s, ya), xytext=(0.5 - 0.22 * s, ya), xycoords="axes fraction",
                       arrowprops=dict(arrowstyle="->", color=MUTED, lw=0.9))
            a.text(0.5 - 0.32 * s, ya + 0.025, "tone", transform=a.transAxes, ha="center", fontsize=8, color=MUTED)
        a2[0].set_ylabel("normalised PSD")
    for a in ax[0]:
        a.legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(FD, "s110_profiles%s.png" % ("_lin" if lin else "")))


def fig_rows(C):
    fig, ax = plt.subplots(2, 2, figsize=(8.6, 6.0))
    for a2, (lab, c) in zip(ax, C.items()):
        D = c["D"]; k = int(np.argmin(np.abs(D["drive"] - EX[lab])))
        w, g0 = D["w"][k], max(D["g"][k], 0.6 * D["G"])
        nb = max(1, int(round(2.0 / abs(D["df"][1] - D["df"][0]))))
        yth = np.convolve(D["Yth"], np.ones(nb) / nb, "same")
        for a, (nm, s, col) in zip(a2, SIDE):
            A, u0, g, c0 = fitsat(D, k, s)
            u = s * D["df"] - w
            m = np.abs(u) < min(12 * g0, w - max(3.0, 4 * D["G"]))
            a.semilogy(D["df"][m], np.clip(yth[m], 1e-2, None), color=MUTED, lw=1.2, label="no drive")
            a.semilogy(D["df"][m], D["Y"][k][m], color=col, lw=1.0, label="driven")
            a.semilogy(D["df"][m], c0 + S.lor(u[m], A, u0, g), ":", color=INK, lw=1.1, label="Lorentzian + constant")
            a.set(title="%s (%d mK), %.1f mV: %s satellite" % ("#" + lab.split()[0], T_MK[lab], D["drive"][k] / 1e3, nm),
                  xlabel=r"$f-f_F$ (kHz)")
        a2[0].set_ylabel("PSD (fW/Hz)")
        lo, hi = min(a.get_ylim()[0] for a in a2), max(a.get_ylim()[1] for a in a2)
        for a in a2:
            a.set_ylim(max(lo, 1e-2), hi * 4)
    ax[0, 0].legend(loc="upper left", fontsize=7.5); ax[0, 1].legend(loc="upper right", fontsize=7.5)
    fig.tight_layout()
    fig.savefig(os.path.join(FD, "s110_rows.png"))


def fig_steps(C):
    fig, ax = plt.subplots(1, 2, figsize=(8.6, 2.9), sharey=True)
    for a, (lab, c) in zip(ax, C.items()):
        x = np.array([q["drive"] for q in c["st"]]) / 1e3
        for nm, _, col in SIDE[::-1]:
            a.plot(x, [q[nm] for q in c["lt"]], "-", color=col, lw=1.0, alpha=0.8, label="%s, exact linear [H]" % nm)
            a.plot(x, [q[nm] for q in c["st"]], "o" if nm == "strong" else "s", color=col, ms=5.5, mec="white", mew=0.7, label="%s, data" % nm)
        a.axhline(0, color=INK, lw=0.6)
        a.set(xlabel="drive (mV)", title="%s (%d mK)" % ("#" + lab.split()[0], T_MK[lab]))
    ax[0].set_ylabel("step / height")
    ax[1].legend(loc="upper right", fontsize=7.5, ncol=2)
    fig.tight_layout()
    fig.savefig(os.path.join(FD, "s110_steps.png"))


def numbers(C):
    L = {}
    for lab, c in C.items():
        r = nbar(lab) / np.array([q["nd"] for q in c["st"]])
        for nm, _, _ in SIDE[::-1]:
            g = lambda Q, key: np.array([q[nm + key] for q in Q])
            L[lab, nm] = dict(n=len(c["st"]), h=np.median(g(c["st"], "_h")), rel=g(c["st"], ""), lin=np.median(g(c["lt"], "")),
                              i=np.median(g(c["st"], "_in")), o=np.median(g(c["st"], "_out")), r=(r.min(), r.max()),
                              ti=np.median(g(c["th"], "_in")), to=np.median(g(c["th"], "_out")),
                              d=(c["st"][0]["drive"] / 1e3, c["st"][-1]["drive"] / 1e3))
    keys = [(l, nm) for l in C for nm in ("strong", "weak")]
    v = lambda x: "%.1f" % x if x >= 1 else "%.2f" % x
    rows = [("rows", lambda o: "%d" % o["n"]), ("height (fW/Hz)", lambda o: "%.1f" % o["h"]),
            ("level in $\\to$ out (fW/Hz)", lambda o: "%s $\\to$ %s" % (v(o["i"]), v(o["o"]))),
            ("\\quad no drive", lambda o: "%s $\\to$ %s" % (v(o["ti"]), v(o["to"]))),
            ("step / height", lambda o: r"$%+.2f$ {\scriptsize($%+.2f$ to $%+.2f$)}" % (np.median(o["rel"]), o["rel"].min(), o["rel"].max())),
            ("\\quad exact linear [H]", lambda o: "$%+.2f$" % (round(o["lin"], 2) + 0.0))]
    return "\n".join(nm + " & " + " & ".join(f(L[k]) for k in keys) + r"\\" for nm, f in rows), L


TEX = r"""\documentclass[10pt]{article}
\usepackage[a4paper,margin=1.7cm]{geometry}
\usepackage{graphicx,booktabs,amsmath,amssymb}
\setlength{\parindent}{0pt}\setlength{\parskip}{4pt}
\makeatletter\newcommand{\captionof}[1]{\def\@captype{#1}\caption}\makeatother
\setlength{\abovecaptionskip}{2pt}
\newcommand{\fig}[3][\textwidth]{\par\begin{center}\small\includegraphics[width=#1]{figs/figs_satsw/#2}\captionof{figure}{#3}\end{center}}
\pagestyle{plain}
\begin{document}
{\Large\textbf{Strong and weak satellite: \#1 against \#10}}\\[3pt]
{\small\sloppy CD12\_B5\_F4. \#1: drive ladder v2 runs 951--1025, no-drive reference run 1185, 34\,mK. \#10: v11 runs 2948--3028,
reference run 3030, 157\,mK. In both the strong satellite is the upper one, $f_F+\omega_j$. [H] = Huber \emph{et al.}, PRX
\textbf{10}, 021066 (2020). Script: \texttt{sat\_1\_10.py}.\par}

\textbf{Conclusion: not equally asymmetric. In \#1 only the strong satellite is asymmetric; in \#10 neither is.}
\begin{itemize}\itemsep1pt
\item \textbf{\#1, strong satellite:} just outside it the spectrum is %(x1)s higher than just inside (%(o1)s against
%(i1)s\,fW/Hz), a step of %(s1)s of its height, in all %(n1)d rows (%(s1lo)s to %(s1hi)s).
\item \textbf{\#1, weak satellite:} Lorentzian on both flanks, the same floor on both sides (%(i1w)s and %(o1w)s\,fW/Hz). Its step,
%(w1)s (%(w1lo)s to %(w1hi)s), is below the strong one's in every row. The strong satellite's step (%(a1)s\,fW/Hz) is twice the
whole weak satellite (%(h1w)s\,fW/Hz high), so an equal one could not hide in its noise.
\item \textbf{\#10, both satellites:} Lorentzian on both flanks down to ${\approx}5$\,\%% of their height. The slightly negative steps
(%(s10)s, %(w10)s) are consistent with the floor, which falls off away from the tone on both sides.
\item \textbf{What the step of \#1 is.} Without drive the spectrum of \#1 is already one-sided. At the strong satellite's frequencies
it is %(t1)s\,fW/Hz, %(tr)s the lower side (%(t1w)s\,fW/Hz): the thermal peak, Kerr-broadened towards higher frequency. With drive this
level is gone between the tone and the strong satellite (%(i1)s\,fW/Hz) and begins at the satellite; everywhere else the drive raises
the floor by %(rise)s. The weak satellite sits on the lower side, where there is no such tail.
\item \textbf{Linear theory [H]}, exact (without the two-Lorentzian approximation), at each row's $u$, $\delta\omega$, $\Gamma$: strong
satellite symmetric (step $\le0.01$), weak one slightly steeper outward (%(l1w)s in \#1, %(l10w)s in \#10). The weak satellites agree;
the step of the strong satellite of \#1 is not in it.
\item \textbf{Why \#1 and not \#10:} in \#1 the thermal energy exceeds the driven one, $(\bar n+\frac12)/n_d=%(r1)s$ (\#10:
$%(r10)s$). Large excursions about the driven state precess faster than $\omega_j$ on nearly circular orbits, which have no mirror
image, so their power lands beyond the strong satellite only (previous note; the Langevin model gets this one-sidedness, not its size).
\end{itemize}

\fig[0.84\textwidth]{s110_profiles.png}{\label{fig:prof}Each satellite in its own panel: weak (left, lower frequency) and strong (right, upper),
the tone between them. Per row: Lorentzian + constant fitted symmetrically about the satellite; the constant is subtracted, and
frequency and PSD are scaled by the fitted width $\gamma$ and height. Median over the rows of Table~\ref{tab:n}. \#1, strong: the
constant lies between the low floor inside and the high floor outside, so the data fall below the Lorentzian on the tone side and
stay above it outward. \#1 weak and both satellites of \#10: on the Lorentzian.}

\clearpage
\fig[0.82\textwidth]{s110_profiles_lin.png}{\label{fig:lin}Fig.~\ref{fig:prof} on a linear scale. \#1, strong: above the
Lorentzian outward, below zero on the tone side (the fitted constant lies between the two floors). \#1 weak and both satellites of
\#10: on the Lorentzian within the noise, on both flanks.}

\begin{center}
\small
\begin{tabular}{@{}lcccc@{}}
\toprule
 & \multicolumn{2}{c}{\#1, 34\,mK} & \multicolumn{2}{c}{\#10, 157\,mK}\\
\cmidrule(lr){2-3}\cmidrule(l){4-5}
 & strong & weak & strong & weak\\
\midrule
%(TABLE)s
\bottomrule
\end{tabular}
\captionof{table}{\label{tab:n}Levels: median PSD just inside ($3$--$8\gamma$ towards the tone, $>3$\,kHz from it) and just
outside ($3$--$8\gamma$ away) each satellite; no drive: the reference run at the same frequencies. Step: outside minus inside,
over the satellite height (peak above the mean of the two levels), no fit. Medians over rows, in brackets the range. Exact
linear [H]: the same on [H]'s linear spectrum at each row's $u$, $\delta\omega$, $\Gamma$. Rows: \#1 %(d1)s\,mV
($\omega_j=4.8$--$11$\,kHz); \#10 %(d10)s\,mV ($\omega_j=13$--$27$\,kHz). Above 30\,mV both satellites of \#10 are broad and irregular
and not at the fitted $\omega_j$; they are left out.}
\end{center}

\fig[0.86\textwidth]{s110_steps.png}{\label{fig:steps}Step over height per row (symbols) and from the exact linear theory (lines). \#1: strong
%(s1lo)s to %(s1hi)s, theory near $0$; weak scattered about the theory. \#10: both at or slightly below the theory.}

\fig[0.86\textwidth]{s110_rows.png}{\label{fig:rows}One row of each dataset as measured, both panels of a row on the same PSD
axis; grey: the no-drive reference at the same frequencies (smoothed over 2\,kHz). \#1, strong: between the tone and the satellite
the driven spectrum is below the no-drive level, beyond it above; around the weak satellite both are flat. \#10: no such feature,
and no thermal spectrum this far from $f_F$; the narrow lines (e.g.\ $\pm21.6$\,kHz) sit at fixed frequencies and are not part of
the satellites.}
\end{document}
"""


if __name__ == "__main__":
    C = {lab: collect(lab) for lab in DMAX}
    fig_profiles(C); fig_profiles(C, lin=True); fig_rows(C); fig_steps(C)
    TABLE, L = numbers(C)
    a, b, c, d = (L[k] for k in (("1 v2 951", "strong"), ("1 v2 951", "weak"), ("10 v11 2948", "strong"), ("10 v11 2948", "weak")))
    p = lambda v: "$%+.2f$" % v
    rise = [a["o"] / a["to"], b["i"] / b["ti"], b["o"] / b["to"]]
    s = TEX % dict(TABLE=TABLE, x1="%.1f$\\times$" % (a["o"] / a["i"]), o1="%.1f" % a["o"], i1="%.1f" % a["i"], s1=p(np.median(a["rel"])),
                   n1=a["n"], s1lo=p(a["rel"].min()), s1hi=p(a["rel"].max()), i1w="%.1f" % b["i"], o1w="%.1f" % b["o"],
                   w1=p(np.median(b["rel"])), w1lo=p(b["rel"].min()), w1hi=p(b["rel"].max()), a1="%.1f" % (a["o"] - a["i"]),
                   h1w="%.1f" % b["h"], s10=p(np.median(c["rel"])), w10=p(np.median(d["rel"])), t1="%.1f" % a["ti"],
                   tr="%.0f$\\times$" % (a["ti"] / b["ti"]), t1w="%.1f" % b["ti"], rise="%.1f--%.1f$\\times$" % (min(rise), max(rise)),
                   l1w=p(b["lin"]), l10w=p(d["lin"]), r1="%.1f$--$%.1f" % a["r"], r10="%.2f$--$%.2f" % c["r"],
                   d1="%.1f--%.1f" % a["d"], d10="%.1f--%.1f" % c["d"])
    M = os.path.join(S.HERE, "memos")
    open(os.path.join(M, "satellite_1_10.tex"), "w", encoding="utf-8").write(s)
    for _ in range(2):
        subprocess.run(["pdflatex", "-interaction=nonstopmode", "satellite_1_10.tex"], cwd=M, capture_output=True, timeout=300)
    log = open(os.path.join(M, "satellite_1_10.log"), encoding="latin-1").read()
    print(log.count("\n!"), "errors;", [l for l in log.splitlines() if "Output written" in l or "Overfull" in l])
    for k, o in L.items():
        print(k, o["n"], "h %.2f in %.2f out %.2f | th in %.2f out %.2f | rel %+.3f (%+.3f..%+.3f) lin %+.3f  ratio %.2f-%.2f" % (
            o["h"], o["i"], o["o"], o["ti"], o["to"], np.median(o["rel"]), o["rel"].min(), o["rel"].max(), o["lin"], *o["r"]))
