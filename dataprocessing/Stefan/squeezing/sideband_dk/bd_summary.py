"""B-D ladders (#7-#10): sideband ratio R against the Duffing prediction, area test theta. Uses sb_dk_<label>.json (sb_dk_fit.py)
and kerr_v37/rowdata. Writes bd_fits.png, bd_summary.png, bd_summary.json here."""
import os, sys, csv, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import sb_dk_fit as SB
HERE, SQ = SB.HERE, SB.SQ
LABS = ["7 v8 1074", "8 v8 1381", "9 v8 1708", "10 v11 2948"]
LABS = [l for l in LABS if l.split()[0] in sys.argv[1:]] or LABS               # e.g. "python bd_summary.py 10": one dataset
SUF = "" if len(LABS) == 4 else "_" + "_".join(l.split()[0] for l in LABS)
IRR = {"10 v11 2948": 29.6}                                                    # mV above which the satellites are irregular (main text)
GRP = {"7": "B", "8": "C", "9": "C", "10": "D"}
TT = {r["label"]: (float(r["T_lo_mK"]), float(r["T_hi_mK"])) for r in csv.DictReader(open(os.path.join(SQ, "kerr_summary.csv")))}
DG = np.arange(-60, 60.001, 0.01)
VAR = "lor"                                                                    # a_j = 0: Lorentzian sidebands


def u_of(w, d):
    return (2 * d + np.sqrt(d * d + 3 * w * w)) / 3


def R_duff(w, d):
    r = (3 * u_of(w, d) - d) / (u_of(w, d) - d)
    return ((np.sqrt(r) + 1) / (np.sqrt(r) - 1)) ** 2


def d_of(w, R):
    s = (np.sqrt(R) + 1) / (np.sqrt(R) - 1)
    return w * (s - 3 / s) / 2




def sp(w, d, tn):
    u = u_of(w, d)
    return np.std(np.log(u / tn)) if (u > 0).all() else np.inf


def get(lab):
    D = json.load(open(os.path.join(HERE, "sb_dk_%s.json" % lab.replace(" ", "_"))))
    hd, rd = SB.rows_csv(lab)
    tone = {int(q["drive_uV"]): float(q["area_tone_fW"]) for q in rd}
    rows = []
    for q in D["rows"]:
        f = q["fits"][VAR]
        if f["r_snr"] < 3:
            continue
        w, G, Ap, r = f["p"][0], f["p"][1], f["p"][3], f["p"][4]
        rows.append(dict(q=q, f=f, V=q["drive"] / 1e3, w=w, G=G, R=f["R"], sR=f["R"] / f["r_snr"], bound=r > 0.999 * SB.OPTS.get(lab, {}).get("rmax", 0.95), c=abs(f["c"]),
                         th=Ap * (1 + r) / (f["c"] ** 2 * hd["Area_th"]) if abs(np.log(f["R"])) > 0.1 else np.nan, P=f["p"][6], tone=tone[q["drive"]]))
    w, R, sl = (np.array([x[k] for x in rows]) for k in ("w", "R", "sR"))
    sl = np.hypot(sl / R, 0.1)                                                 # sigma of ln R, 10 % floor
    ok = ~np.array([x["bound"] for x in rows]) & (R > 1.001)
    chi = np.array([np.sum(((np.log(R) - np.log(R_duff(w, d))) / sl)[ok] ** 2) for d in DG])
    ib = int(np.argmin(chi)); db = DG[ib]; dl = DG[chi <= chi[ib] + chi[ib] / max(ok.sum() - 1, 1)]   # dw range: chi2 +1 x (chi2/dof)
    tn = np.array([x["tone"] for x in rows]); vt = np.array([sp(w, d, tn) for d in DG]); dt = DG[int(np.argmin(vt))]
    dt = dt if abs(dt) < DG[-1] - 0.1 and np.isfinite(vt.min()) else np.nan
    dlo = dhi = dref = dt if np.isfinite(dt) else hd["dw"]                    # reference detuning for the deviation D = R/R_Duffing
    if np.isfinite(dt):                                                        # bootstrap over rows: uncertainty of dw_tone
        with np.errstate(invalid="ignore", divide="ignore"):
            L = np.log(np.where(u_of(w[None, :], DG[:, None]) > 0, u_of(w[None, :], DG[:, None]), np.nan)) - np.log(tn)[None, :]
            rng = np.random.default_rng(0)
            bs = [DG[np.argmin(np.nan_to_num(L[:, i].std(1), nan=np.inf))] for i in (rng.integers(0, len(w), len(w)) for _ in range(300))]
        dlo, dhi = np.percentile(bs, [16, 84])
    for x in rows:
        RD = R_duff(x["w"], dt); x["R_t"] = RD; x["thD"] = x["th"] * x["c"] ** 2 / ((RD + 1) / (RD - 1)) ** 2
        x["R_ref"] = R_duff(x["w"], dref); b = sorted([R_duff(x["w"], dlo), R_duff(x["w"], dhi), x["R_ref"]])
        x["R_lo"], x["R_hi"] = b[0], b[-1]; x["Dv"] = x["R"] / x["R_ref"]; x["tA"] = x["tone"] / hd["Area_th"]
        x["sD"] = np.hypot(x["sR"] / x["R"], 0.5 * np.log(x["R_hi"] / x["R_lo"]))                     # sigma of ln D
    o = dict(D=D, hd=hd, rows=rows, dw=hd["dw"], dref=dref, dt_lo=dlo, dt_hi=dhi, db=db, db_lo=dl.min(), db_hi=dl.max(), chi_dof=chi[ib] / max(ok.sum() - 1, 1),
             chi_main=np.sum(((np.log(R) - np.log(R_duff(w, hd["dw"]))) / sl)[ok] ** 2) / ok.sum(), dt=dt, chi_tone=np.sum(((np.log(R) - np.log(R_duff(w, dt))) / sl)[ok] ** 2) / ok.sum(),
             spread=dict(main=sp(w, hd["dw"], tn), best=sp(w, db, tn), tone=vt.min()), n_ok=int(ok.sum()))
    return o


def tl(lab):
    a, b = TT[lab]
    return "#%s (%s), %.0f-%.0f mK" % (lab.split()[0], GRP[lab.split()[0]], a, b)


O = {lab: get(lab) for lab in LABS}
# ---- summary figure: R, dw, theta against drive ----
n = len(LABS)
fig, ax = plt.subplots(4, n, figsize=(15, 12.5), squeeze=False) if n > 1 else plt.subplots(2, 2, figsize=(13, 8.4))
ax = ax if n > 1 else ax.reshape(4, 1)                                        # panels: R, R/R_Duffing, dw_R, theta
for j, lab in enumerate(LABS):
    vv = [x["V"] for x in O[lab]["rows"]]
    for i in range(4):
        ax[i, j].set_xlim(min(vv) / 1.25, max(vv) * 1.25)
        if lab in IRR:
            ax[i, j].axvspan(IRR[lab], max(vv) * 1.25, color="0.92", lw=0)
    o = O[lab]; rr = o["rows"]; V = np.array([x["V"] for x in rr]); w = np.array([x["w"] for x in rr])
    R = np.array([x["R"] for x in rr]); sR = np.array([x["sR"] for x in rr]); bd = np.array([x["bound"] for x in rr])
    a = ax[0, j]
    a.errorbar(V[~bd], R[~bd], sR[~bd], fmt="o", color="C3", ms=4, label="measured $R$")
    a.plot(V[bd], R[bd], "v", color="C3", mfc="none", ms=5, label="at fit bound ($R$=1.05)")
    a.plot(V, R_duff(w, o["dw"]), "s", color="0.5", mfc="none", ms=5, label=r"Duffing, $\delta\omega_{\rm th}$=%+.1f kHz" % o["dw"])
    if np.isfinite(o["dt"]):
        a.plot(V, R_duff(w, o["dt"]), "-", color="C0", lw=1.4, label=r"Duffing, $\delta\omega_{\rm tone}$=%+.1f kHz" % o["dt"])
        a.fill_between(V, [x["R_lo"] for x in rr], [x["R_hi"] for x in rr], color="C0", alpha=0.2, lw=0,
                       label=r"$\delta\omega_{\rm tone}$ range %+.1f to %+.1f kHz" % (o["dt_lo"], o["dt_hi"]))
    a.plot(V, R_duff(w, o["db"]), "--", color="k", lw=1, label=r"Duffing, best single $\delta\omega$=%+.1f kHz" % o["db"])
    a.axhline(13.93, color="0.6", ls=":", lw=1)
    a.set(xscale="log", yscale="log", title=tl(lab), ylabel="$R=A_+/A_-$" if j == 0 else None)
    a.legend(fontsize=6.5)
    a = ax[1, j]                                                               # where R departs from the Duffing value
    Dv, sD, tA = (np.array([x[k] for x in rr]) for k in ("Dv", "sD", "tA"))
    a.axhspan(1 / 1.2, 1.2, color="C0", alpha=0.12, lw=0, label=r"$\pm20\,\%$")
    a.errorbar(V[~bd], Dv[~bd], Dv[~bd] * sD[~bd], fmt="o", color="C3", ms=4,
               label=r"$R/R_{\rm Duffing}$ at $\delta\omega_{%s}$" % ("tone" if np.isfinite(o["dt"]) else "th"))
    a.plot(V[bd], Dv[bd], "v", color="C3", mfc="none", ms=5)
    a.axhline(1, color="0.4", lw=1)
    k = np.where((tA[:-1] < 1) & (tA[1:] >= 1))[0]                         # first upward crossing of tone area = A_th
    if len(k):
        i = k[0]; vx = np.exp(np.interp(0, np.log(tA[i:i + 2]), np.log(V[i:i + 2])))
        a.axvline(vx, color="k", ls=":", lw=1, label="tone area = undriven line area")
    a.set(xscale="log", yscale="log", ylabel=r"$R/R_{\rm Duffing}$" if j == 0 else None)
    a.legend(fontsize=6.5)
    a = ax[2, j]
    a.plot(V[~bd], d_of(w, R)[~bd], "o", color="C3", ms=4, label=r"$\delta\omega_R$ (from $R$, $\omega_j$)")
    a.axhline(o["dw"], color="0.5", ls="--", lw=1, label=r"$\delta\omega_{\rm th}$ (thermal $f_0$)")
    a.axhline(o["db"], color="k", ls="--", lw=1, label=r"best single $\delta\omega$ (from $R$)")
    a.axhline(o["dt"], color="C0", ls="-.", lw=1.2, label=r"$\delta\omega_{\rm tone}$ ($\omega_j$ vs tone power)")
    a.set(xscale="log", ylabel=r"$\delta\omega$ (kHz)" if j == 0 else None)
    if lab.startswith("8"):
        a.set_ylim(-250, 400); a.text(0.03, 0.03, "one row off scale (+5700 kHz)", transform=a.transAxes, fontsize=7)
    a.legend(fontsize=6.5)
    a = ax[3, j]
    th = np.array([x["th"] for x in rr])
    a.plot(V[~bd], th[~bd], "o", color="C3", ms=4, label=r"$\theta$")
    a.plot(V, [x["thD"] for x in rr], "s", color="C0", mfc="none", ms=5, label=r"$\theta$ with $c$ from the Duffing $R$ at $\delta\omega_{\rm tone}$")
    a.legend(fontsize=6.5)
    a.axhline(1, color="0.6", ls=":", lw=1)
    a.set(xscale="log", xlabel="drive (mV)", ylabel=r"$\theta=(A_++A_-)/(c^2A_{\rm th})$" if j == 0 else None, ylim=(0, max(2.5, 1.1 * np.nanmax(th))))
    if n == 1:
        for i in range(4):
            ax[i, 0].set_xlabel("drive (mV)")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "bd_summary%s.png" % SUF), dpi=130); plt.close(fig)
# ---- example fits: 4 rows per ladder (8 for a single ladder) ----
NE = 4 if n > 1 else 8
fig, ax = plt.subplots(4, 4, figsize=(15, 11)) if n > 1 else plt.subplots(2, 4, figsize=(15, 6.2))
for i, lab in enumerate(LABS):
    o = O[lab]; D = o["D"]; x, spec = SB.load(lab)[:2]; df = (x - D["fF"]) * 1e3; rr = o["rows"]
    for j, k in enumerate(np.unique(np.linspace(0, len(rr) - 1, NE).round().astype(int))):
        q, f = rr[k]["q"], rr[k]["f"]; w, G = f["p"][0], f["p"][1]; a = ax[i, j] if n > 1 else ax.flat[j]; p = list(f["p"]); p[2] = 0.0 if VAR == "lor" else p[2]
        m = np.abs(df) < 2 * w + 4 * G; y = spec[q["k"]] * 1e15
        a.plot(df[m], y[m], color="0.6", lw=0.6)
        a.plot(df[m], SB.make_model(D["gt"], D["fF"], D["f0"], 0.0 if VAR == "lor" else None)(df[m], *p), color="C3", lw=1.1)
        a.axvspan(-q["cut"], q["cut"], color="0.85")
        a.set(yscale="log", title="%s  %.2f mV: $\\omega_j$=%.1f kHz, $R$=%.1f" % (tl(lab) if j == 0 else "#" + lab.split()[0], q["drive"] / 1e3, w, f["R"]))
        a.title.set_fontsize(8)
        if i == n - 1 and (n > 1 or j >= NE // 2): a.set_xlabel(r"$f-f_F$ (kHz)")
        if j % (4 if n == 1 else NE) == 0: a.set_ylabel("PSD (fW/Hz)")
fig.tight_layout(); fig.savefig(os.path.join(HERE, "bd_fits%s.png" % SUF), dpi=130); plt.close(fig)
out = {}
for lab, o in O.items():
    rr = o["rows"]
    out[lab] = dict(T=TT[lab], n=len(rr), n_ok=o["n_ok"], f0=o["hd"]["f0"], Gamma=o["hd"]["Gamma"], Area_th=o["hd"]["Area_th"], dw=o["dw"],
                    db=o["db"], db_lo=o["db_lo"], db_hi=o["db_hi"], chi_dof=o["chi_dof"], chi_main=o["chi_main"], dt=o["dt"], chi_tone=o["chi_tone"], spread=o["spread"],
                    dref=o["dref"], dt_lo=o["dt_lo"], dt_hi=o["dt_hi"],
                    rows=[dict(V=x["V"], w=x["w"], G=x["G"], R=x["R"], sR=x["sR"], bound=bool(x["bound"]), c=x["c"], th=x["th"], P=x["P"],
                               tone=x["tone"], R_t=x["R_t"], thD=x["thD"], R_th=float(R_duff(x["w"], o["dw"])), R_b=float(R_duff(x["w"], o["db"])), dR=float(d_of(x["w"], x["R"])),
                               R_ref=x["R_ref"], R_lo=x["R_lo"], R_hi=x["R_hi"], Dv=x["Dv"], sD=x["sD"], tA=x["tA"])
                          for x in rr])
    print("%s: rows %d (ok %d) | dw_th %+.2f chi/dof %.1f | best dw %+.2f [%+.2f, %+.2f] chi/dof %.1f | dw_tone %+.2f chi/dof %.1f | spread ln(u/tone) main %.2f best %.2f tone %.2f" % (
        lab, len(rr), o["n_ok"], o["dw"], o["chi_main"], o["db"], o["db_lo"], o["db_hi"], o["chi_dof"], o["dt"], o["chi_tone"], *o["spread"].values()))
    print("   dref %+.2f (dw_tone 16-84 %%: %+.2f..%+.2f)" % (o["dref"], o["dt_lo"], o["dt_hi"]))
    for x in out[lab]["rows"]:
        print("   %7.2f mV w %6.2f G %5.2f R %6.2f+-%5.2f%s R_ref %6.2f [%6.2f,%6.2f] D %5.2f (%4.1f sig) th %5.2f thD %5.2f P %6.2f tone/Ath %5.2f dw_R %+7.2f" % (
            x["V"], x["w"], x["G"], x["R"], x["sR"], "*" if x["bound"] else " ", x["R_ref"], x["R_lo"], x["R_hi"], x["Dv"], abs(np.log(x["Dv"])) / x["sD"],
            x["th"], x["thD"], x["P"], x["tA"], x["dR"]))
json.dump(out, open(os.path.join(HERE, "bd_summary%s.json" % SUF), "w"), indent=1, default=float)
