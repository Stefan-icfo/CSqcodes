# -*- coding: utf-8 -*-
"""How much the FFT bin-averaging in the acquisition dilutes a COHERENT tone.

The stored spectra are  psd_k = Vbar_k^2 / (50*rbw)  with Vbar_k the mean of |FFT| over avg_num
adjacent raw bins of width rbw.  A broad (thermal) peak survives this untouched, but a coherent
drive tone lives in ~1 raw bin, so Vbar_k ~ A/avg_num and the integral sum(psd)*df underestimates
the tone power A^2/50 by exactly avg_num.  Since kerr_fit.py's Route B has n_d proportional to
P_tone, every K_driven there is too large by that same factor.

This prints avg_num = (compressed bin spacing)/(rbw in metadata) for each of the 9 memo datasets,
together with the width of the drive tone in compressed bins (1 bin => fully diluted).
"""
import os
import numpy as np
import qcodes as qc

from kerr_fit import DATASETS, load_psd


def tone_bins(x, y, frac=0.05):
    i = int(np.argmax(y))
    lo = hi = i
    while lo > 0 and y[lo - 1] > frac * y[i]:
        lo -= 1
    while hi < len(y) - 1 and y[hi + 1] > frac * y[i]:
        hi += 1
    return hi - lo + 1


def main():
    print("%-14s %6s %8s %8s %8s  %s" % ("dataset", "th", "bin(Hz)", "rbw(Hz)", "avg_num", "tone width (bins)"))
    for tag, db, bg, ids, th, grp in DATASETS:
        qc.config["core"]["db_location"] = db
        x, y, _ = load_psd(th)
        binw = float(np.median(np.diff(x))) * 1e6
        try:
            rbw = float(qc.load_by_id(th - 1).metadata.get("rbw", np.nan))
        except Exception:
            rbw = np.nan
        ids = list(ids)
        w = []
        for rid in ids[-3:]:
            try:
                xa, ya, _ = load_psd(rid)
                w.append(tone_bins(xa, ya))
            except Exception:
                pass
        print("%-14s %6d %8.3f %8.4f %8.2f  %s" % (tag, th, binw, rbw, binw / rbw, w))


if __name__ == "__main__":
    main()
