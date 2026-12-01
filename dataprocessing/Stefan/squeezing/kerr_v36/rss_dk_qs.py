"""Fit quality of the thermal line shape, Dykman-Krivoglaz (v36, eta <= 40) against quasistatic (v34, eta <= 15): weighted
rss of the same spectrum, window and weights (kerr_fit.fit_thermal_kerr), from the cached fits with the final Gamma settings."""
import os, re, glob, pickle
C = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".cache")
for f in sorted(glob.glob(os.path.join(C, "th_*_dk_*eta_max=40.0_seeds*.pkl"))):
    q = re.sub(r"_eta_max=40\.0_seeds=\(.*\)", "", f.replace("_dk_", "_"))
    if not os.path.exists(q) or "areascale" in f:
        continue
    d, s = pickle.load(open(f, "rb")), pickle.load(open(q, "rb"))
    print("%-12s Gamma %.3f kHz%s   rss DK/QS %5.2f   f0 DK-QS %+6.2f kHz   eta QS %6.2f DK %6.2f" % (
        os.path.basename(f)[3:].split("_dk")[0], d["Gamma"] / 1e3, " fixed" if "G_fix" in f else " free ",
        d["rss"] / s["rss"], (d["f0"] - s["f0"]) / 1e3, s["eta"], d["eta"]))
