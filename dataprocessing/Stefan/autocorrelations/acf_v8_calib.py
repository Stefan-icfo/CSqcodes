# -*- coding: utf-8 -*-
"""Driven satellite-band quadrature variances in units of the undriven thermal mode variance (same traces,
same detector small-signal gain), v8 27kk runs 1858-1861.  Own-floor subtraction by flanking bands as in
acf_v8_ellipse2.py; Lorentzian fraction outside the band corrected (satellite HWHM 303 Hz, mode 418 Hz)."""
import json, numpy as np
import acf_core as A
from acf_v8_ellipse2 import segments, bandcov, DB, RUNS, WJ

HB, GAP, FW, HM, HBM = 1.2e3, 0.6e3, 2.4e3, 303.0, 2.0e3     # satellite band; mode band about 0 (+-HBM, HWHM 418 Hz)
frac = lambda hb, g: 2 / np.pi * np.arctan(hb / g)
Sd, Su = [], []
for run in RUNS:
    d = A.load_fast(DB, run, maxsamp=2000000)
    s = segments(d)
    for z in s["driven"]:
        Z, f = np.fft.fft((z - z.mean()) * np.exp(-1j * np.angle(z.mean()))), np.fft.fftfreq(len(z), d["dt"])
        af = np.abs(np.abs(f) - WJ)
        Cs, ns = bandcov(Z, f, af <= HB); Cf, nf = bandcov(Z, f, (af > HB + GAP) & (af <= HB + GAP + FW))
        Sd.append(Cs - Cf * ns / nf)
    for z in s["undriven"]:
        Z, f = np.fft.fft(z - z.mean()), np.fft.fftfreq(len(z), d["dt"])
        af = np.abs(f)
        Cs, ns = bandcov(Z, f, af <= HBM); Cf, nf = bandcov(Z, f, (af > HBM + GAP) & (af <= HBM + GAP + FW))
        Su.append(Cs - Cf * ns / nf)
    print("run", run, flush=True)
th = 0.5 * np.trace(np.mean(Su, 0)) / frac(HBM, 418.0)          # thermal mode variance per quadrature
D = np.mean(Sd, 0) / frac(HB, HM) / th
per = [x / frac(HB, HM) / th for x in Sd]
o = dict(v_par=float(D[0, 0]), v_perp=float(D[1, 1]), mean=float(np.trace(D) / 2), area=float(np.sqrt(np.linalg.det(D))),
         runs_par=[float(x[0, 0]) for x in per], runs_perp=[float(x[1, 1]) for x in per])
print(json.dumps(o, indent=1)); json.dump(o, open("acf_v8_calib.json", "w"), indent=1)
