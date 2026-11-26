# -*- coding: utf-8 -*-
"""Where the integration time comes from, and what it is for each dataset used in foldover_fit.py.

T_burst is NOT stored directly.  What is stored, in each spectrum's 2-D partner run's metadata, is
rbw -- and in the acquisition (spectrum_*.py) rbw is defined as 1/BURST_DURATION, with the FFT taking
exactly N = 2**16 samples at the Zurich demodulator rate f_s:

    rbw = 1/T_burst = f_s/N,     f_s = 1.8 GHz / 2**k,     N = 65536.

So T_burst = 1/rbw, and the check is that 1/rbw reproduces one of the four allowed 2**16/f_s values.
This script prints, per dataset: the stored rbw, T_burst = 1/rbw, the f_s it implies, the nearest
allowed (f_s, T_burst) pair, the burst/repeat counts, the total integration time, and the consistency
test avg_num = (compressed bin spacing)/rbw, which must be an integer.
"""
import os
import numpy as np
import qcodes as qc

from kerr_fit import load_psd
from foldover_fit import DATASETS

CLOCK = 1.8e9
N = 65536
LADDER = [(CLOCK / 2 ** k, N / (CLOCK / 2 ** k)) for k in range(12, 18)]   # (f_s, T_burst)


def main():
    hdr = ("dataset", "th", "rbw(Hz)", "T_burst(s)", "f_s(Hz)", "nearest allowed", "bursts", "reps",
           "total(s)", "bin(Hz)", "avg_num")
    print("%-13s %5s %8s %11s %11s %-22s %6s %5s %9s %8s %8s" % hdr)
    for label, db, ids, th, bg, memo in DATASETS:
        qc.config["core"]["db_location"] = db
        x, _, _ = load_psd(th)
        binw = float(np.median(np.diff(x))) * 1e6
        md = qc.load_by_id(th - 1).metadata
        rbw = float(md.get("rbw", "nan"))
        tb = 1.0 / rbw
        fs = N / tb
        k = int(np.argmin([abs(np.log(fs / f)) for f, _ in LADDER]))
        nb, nr = md.get("nr_bursts"), md.get("nr_reps_nodrive")
        tot = tb * float(nb) * float(nr) if nb and nr else float("nan")
        print("%-13s %5d %8.4f %11.6f %11.1f %-22s %6s %5s %9.1f %8.3f %8.2f"
              % (label, th, rbw, tb, fs, "%.1f Hz / %.6f s" % LADDER[k], nb, nr, tot, binw, binw / rbw))


if __name__ == "__main__":
    main()
