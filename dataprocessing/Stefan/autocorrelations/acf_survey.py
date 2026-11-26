# -*- coding: utf-8 -*-
"""Survey a block of runs: does the quadrature ACF decay slowly enough to be a mechanical mode?

For each run: burst-averaged |C_z|, plain exponential fit over FIT_TMAX_MS, decay time tau and
Gamma = 1/(2 pi tau).  The comparison that matters is tau against the demod filter's own
correlation time (~1/(2 pi BW)): if tau is not much longer than that, the trace carries no mode.
Also reports the Gaussian-vs-exponential residuals, since a Gaussian ACF is not a damped mode.
"""
import sys, json, numpy as np
import acf_core as A
import acf_filter as F

DB = "CD12_B5_F4v7.db"
RUNS = list(range(45, 95))
FIT_TMAX_MS, NLAG = 12.0, 4000

out = {}
print("%-5s %-34s %8s %9s %10s %9s %8s %8s %9s"
      % ("run", "experiment", "dt(us)", "tau(ms)", "Gamma(Hz)", "BW(kHz)", "tau/tf", "rms_e",
         "rms_g"))
for run in RUNS:
    try:
        d = A.load(DB, run)
        s = F.demod_settings(A.DB_DIR, DB, run)
    except Exception as e:
        print("%-5d  skipped (%s)" % (run, type(e).__name__))
        continue
    z = d["x"] + 1j * d["y"]
    C = np.abs(A.acf_stack(z, d["bursts"], NLAG).mean(0))
    lag = np.arange(NLAG) * d["dt"]
    fe = A.fit_exp(lag, C, FIT_TMAX_MS * 1e-3)
    sh = A.fit_shape(lag, C)
    G = 1 / (2 * np.pi * fe["tau"])
    bw = F.bw_3db(s["tc"], s["order"])
    tf = 1 / (2 * np.pi * bw)
    print("%-5d %-34s %8.3f %9.4f %10.1f %9.1f %8.0f %8.4f %8.4f"
          % (run, d["name"][:34], d["dt"] * 1e6, fe["tau"] * 1e3, G, bw * 1e-3,
             fe["tau"] / tf, fe["rms"], sh["gauss"]["rms"]))
    out[str(run)] = dict(name=d["name"], T_mK=d["T_mK"], dt=d["dt"], tau_s=fe["tau"],
                         Gamma_HWHM_Hz=float(G), filter_BW_Hz=float(bw),
                         tau_over_filter=float(fe["tau"] / tf), rms_exp=fe["rms"],
                         rms_gauss=sh["gauss"]["rms"], nburst=len(d["bursts"]))
    sys.stdout.flush()
json.dump(out, open("acf_survey_v7.json", "w"), indent=1)
g = [v["Gamma_HWHM_Hz"] for v in out.values()]
print("\n%d runs: Gamma = %.1f to %.1f Hz, median %.1f Hz" % (len(g), min(g), max(g), np.median(g)))
print("tau/tf is the decay time in units of the demod filter's own correlation time.")
print("wrote acf_survey_v7.json")
