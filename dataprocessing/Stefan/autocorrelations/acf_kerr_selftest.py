# -*- coding: utf-8 -*-
"""Positive control for acf_kerr_direct: inject a known Kerr shift and check it is recovered.

Simulates dz = (-Gamma + i a |z|^2) z dt + noise, a complex Ornstein-Uhlenbeck process with an
amplitude-dependent frequency.  The injected shift per mean energy is beta = a<|z|^2>/(2 pi) Hz.
"""
import numpy as np

DT, N, NB = 9.1017e-6, 109864, 8
GAMMA = 2 * np.pi * 420.0          # rad/s, amplitude decay (420 Hz HWHM)
MLAG, NBINS = 4, 24
rng = np.random.default_rng(1)


def simulate(beta_hz):
    a = 2 * np.pi * beta_hz        # rad/s per unit <|z|^2>, with <|z|^2> normalised to 1
    D = np.sqrt(GAMMA * DT)        # keeps <|z|^2> = 1
    z = np.zeros(N, complex)
    zz = (rng.normal() + 1j * rng.normal()) / np.sqrt(2)
    for k in range(N):
        zz += (-GAMMA + 1j * a * abs(zz) ** 2) * zz * DT \
            + D * (rng.normal() + 1j * rng.normal()) / np.sqrt(2)
        z[k] = zz
    return z


def estimate(z, dt=DT, m=MLAG, emin=0.15):
    z = z - z.mean()
    w = np.angle(z[:-m].conj() * z[m:]) / (m * dt)
    E = 0.5 * (np.abs(z[:-m]) ** 2 + np.abs(z[m:]) ** 2)
    k = E > emin * E.mean()
    dE, dw = E[k] - E[k].mean(), w[k] - w[k].mean()
    return np.sum(dE * dw) / np.sum(dE * dE) / (2 * np.pi) * E.mean()


print("Gamma = 420 Hz (HWHM), %d bursts of %d samples at dt = %.4g s\n" % (NB, N, DT))
print("%12s %14s %10s" % ("injected beta", "recovered beta", "ratio"))
for beta in (0.0, 10.0, 50.0, 200.0, 400.0):
    r = [estimate(simulate(beta)) for _ in range(NB)]
    m, e = np.mean(r), np.std(r) / np.sqrt(len(r))
    print("%12.1f %8.2f +- %.2f %10s"
          % (beta, m, e, "-" if beta == 0 else "%.3f" % (m / beta)))
