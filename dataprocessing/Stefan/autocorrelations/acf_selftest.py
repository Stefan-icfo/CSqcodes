# -*- coding: utf-8 -*-
"""Validate the ACF estimators on a synthetic circular-Gaussian field with the measured filter
and burst structure.  Exact answers: CE0/Ez2 = 1, t_1e ratio = 1/sqrt(2), Siegert residual = 0."""
import numpy as np
import acf_core as A

DT, NB, NS, NLAG = 9.1017e-6, 8, 109864, 4000
SIG = 0.3660e-3                                  # measured |C_z| Gaussian width
rng = np.random.default_rng(0)
k = np.arange(-200, 201)
g = np.exp(-0.5 * (k * DT / (SIG / np.sqrt(2))) ** 2)
g /= np.sqrt((g ** 2).sum())

for label, extra in (("pure circular Gaussian", 0.0), ("+5% slow power drift", 0.05)):
    zs = []
    for _ in range(NB):
        w = rng.normal(size=NS + 400) + 1j * rng.normal(size=NS + 400)
        z = np.convolve(w, g, "same")[200:200 + NS]
        if extra:                                # multiplicative slow gain wander
            t = np.arange(NS) * DT
            z = z * (1 + extra * np.sin(2 * np.pi * 7.0 * t + rng.uniform(0, 6.3)))
        zs.append(z)
    bursts = [(i * NS, (i + 1) * NS) for i in range(NB)]
    z = np.concatenate(zs)
    E = np.abs(z) ** 2
    CE = A.acf_stack(E, bursts, NLAG).mean(0).real
    Cz = np.abs(A.acf_stack(z, bursts, NLAG).mean(0))
    lag = np.arange(NLAG) * DT
    fq, fe = A.fit_shape(lag, Cz), A.fit_shape(lag, CE)
    n = fe["npts"]
    print("%-24s CE0/Ez2=%.4f  sig_q=%.4f ms (%s)  t1e ratio=%.4f  Siegert=%.4f"
          % (label, CE[0] / Cz[0] ** 2, fq["gauss"]["scale"] * 1e3, fq["best"],
             A.t_1e(lag, CE) / A.t_1e(lag, Cz),
             np.max(np.abs(CE[1:n + 1] - Cz[1:n + 1] ** 2)) / Cz[0] ** 2))
