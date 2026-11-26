"""Zhang et al., PRL 113, 255502 (2014), Eq. 6: separate the decay rate Gamma from the measured
spectral half-width Gamma_tilde using the driving-induced change in the power spectrum, with no
ringdown.  Applied to the low-drive rows of our ladders, below satellite onset.

    Phi(w) = Phi_0(w) + (pi/2) F^2 |chi|^2 delta(w-wF) + F^2 Phi_F(w)

so D(f) = driven - undriven contains a delta peak at fF (area S_d), a narrow peak at fF (S_nb) and a
broad peak with the same shape as Phi_0 (S_bb).  Then

    Gamma_tilde/Gamma = 1 + (S_bb/S_d) * (1 - S_nb/S_d),      valid for S_nb << S_d.
"""
import os, sys, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import kerr_fit as K


def analyse(lab, nrows=6, plot=True):
    d = [x for x in K.DATASETS if x[0].startswith(lab + " ")][0]
    _, db, bg, ids, th_id, grp, opts = d
    x, spec, drives, x_th, y_th, ts = K.cached(os.path.basename(db)[:-3], db, bg, list(ids), th_id)
    th = K.fit_thermal_kerr_cached(d[0], x_th, y_th)
    fF_MHz, gtone_kHz = K.find_tone(x, spec)
    f0_MHz, G_kHz = th["f0"] / 1e6, th["Gamma"] / 1e3
    df = (x - fF_MHz) * 1e3                      # kHz from the tone
    dbin = abs(df[1] - df[0])
    yth = (y_th[:len(x)] if len(y_th) >= len(x)
           else np.pad(y_th, (0, len(x) - len(y_th)), mode="edge")) * 1e15
    d0 = (x - f0_MHz) * 1e3                      # kHz from the mode
    print("\n=== %s ===  fF=%.6f MHz  f0=%.6f MHz  Gamma_th(HWHM)=%.3f kHz  gtone=%.4f kHz"
          % (d[0], fF_MHz, f0_MHz, G_kHz, gtone_kHz))
    print("%9s %11s %11s %11s %9s %9s %9s" %
          ("drive_uV", "S_delta", "S_nb", "S_bb", "Snb/Sd", "Sbb/Sd", "Gt/G"))

    # rows just below satellite onset: strongest drive that is still satellite-free
    hi = opts.get("drive_min_uV") or np.percentile(drives, 40)
    cand = np.where(drives < hi)[0]
    order = cand[np.argsort(drives[cand])][::-1]        # strongest first
    print("  using the %d strongest satellite-free rows (drive < %g uV)" % (nrows, hi))
    out = []
    for k in order[:nrows]:
        D = spec[k] * 1e15 - yth                 # driving-induced change, fW/Hz
        core = np.abs(df) <= max(3 * dbin, gtone_kHz)          # instrument-limited tone
        S_d = np.sum(D[core]) * dbin * 1e3
        if S_d <= 0:
            continue
        # fit the remainder as broad (shape of the undriven line) + narrow (Lorentzian at fF)
        m = (~core) & (np.abs(d0) < 25 * G_kHz)
        shape = yth / max(np.sum(yth) * dbin * 1e3, 1e-30)     # unit-area undriven shape

        def model(_, a, b, gnb):
            lor = (gnb / np.pi) / (df ** 2 + gnb ** 2)          # unit area, HWHM gnb
            return (a * shape + b * lor)[m]

        try:
            p, _ = curve_fit(model, np.zeros(m.sum()), D[m],
                             p0=[max(S_d * 0.3, 1e-6), max(S_d * 0.05, 1e-7), 0.3 * G_kHz],
                             bounds=([0, 0, 0.02 * G_kHz], [np.inf, np.inf, 3 * G_kHz]),
                             maxfev=20000)
        except Exception as e:
            print("%9d   fit failed %r" % (drives[k], e)); continue
        S_bb, S_nb, gnb = p[0], p[1], p[2]
        r_nb, r_bb = S_nb / S_d, S_bb / S_d
        ratio = 1 + r_bb * (1 - r_nb)
        print("%9d %11.4g %11.4g %11.4g %9.3f %9.3f %9.2f"
              % (drives[k], S_d, S_nb, S_bb, r_nb, r_bb, ratio))
        out.append(dict(drive=drives[k], S_d=S_d, S_nb=S_nb, S_bb=S_bb, gnb=gnb, ratio=ratio))

    if out:
        rr = np.array([o["ratio"] for o in out])
        med = float(np.median(rr))
        print("  median Gamma_tilde/Gamma = %.2f  ->  Gamma = %.3f kHz  (Gamma_th = %.3f kHz)"
              % (med, G_kHz / med, G_kHz))
    if plot and out:
        k = int(order[0])
        D = spec[k] * 1e15 - yth
        fig, ax = plt.subplots(1, 2, figsize=(11, 4))
        w = np.abs(d0) < 25 * G_kHz
        ax[0].plot(d0[w], yth[w], lw=0.8, label="undriven $\\Phi_0$")
        ax[0].plot(d0[w], (spec[k] * 1e15)[w], lw=0.8, label="driven, %d uV" % drives[k])
        ax[0].set_yscale("log"); ax[0].legend(fontsize=7)
        ax[0].set_xlabel("f - f0 (kHz)"); ax[0].set_ylabel("PSD (fW/Hz)")
        ax[1].plot(d0[w], D[w], lw=0.8, color="C3")
        ax[1].axhline(0, color="k", lw=0.5)
        ax[1].axvline((fF_MHz - f0_MHz) * 1e3, color="C0", ls=":", lw=1, label="$f_F$")
        ax[1].set_xlabel("f - f0 (kHz)"); ax[1].set_ylabel("driven - undriven (fW/Hz)")
        ax[1].legend(fontsize=7)
        ax[1].set_title("median |D| off-peak = %.3g, thermal peak = %.3g"
                        % (np.median(np.abs(D[np.abs(d0) > 10 * G_kHz])), yth.max()), fontsize=8)
        plt.tight_layout()
        p = os.path.join(K.FIGS, "zhang_%s.png" % d[0].replace(" ", "_"))
        plt.savefig(p, dpi=130); plt.close(fig)
        print("  wrote %s" % os.path.basename(p))
    return out, G_kHz


if __name__ == "__main__":
    for lab in (sys.argv[1:] or ["7", "1", "10"]):
        analyse(lab)
