"""Peak positions in a fitted model spectrum (out_v1/fit_NAME.json): main (strong) and weak sideband and the line near 2 w_j, parabolic
interpolation; ratio u2/u1 as in harm_offsets.py. Start values w_j from stageA_1.json. usage: python fit_offsets.py NAME [NAME ...]"""
import os, sys, json, numpy as np, fe_data as FD
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "out_v1")
x = FD.data([], with_bursts=False)[0]; dx = x[1] - x[0]
W = {round(o["drive_mV"], 3): o["main"]["x0"] for o in json.load(open(os.path.join(OUT, "stageA_1.json")))["rows"] if o.get("main")}


def pk(S, lo, hi):
    m = np.where((x > lo) & (x < hi))[0]; i = m[np.argmax(S[m])]; a, b, c = S[i - 1:i + 2]
    return x[i] + (a - c) / (2 * (a - 2 * b + c)) * dx


for name in sys.argv[1:]:
    F = json.load(open(os.path.join(OUT, "fit_%s.json" % name))); res = []
    for r, m in zip(F["rows"], F["model"]):
        S = np.array(m["S"]); w = W[round(r["V"], 3)]; u1 = pk(S, 0.8 * w, 1.2 * w); u2 = pk(S, 1.7 * u1, 2.2 * u1)
        res.append(dict(label=m["label"], main=u1, weak=pk(S, -1.2 * w, -0.8 * w), second=u2, ratio=u2 / u1))
        print("%s %-9s main %.3f  weak %.3f  second %.3f  u2/u1 %.3f" % (name, m["label"], u1, res[-1]["weak"], u2, u2 / u1))
    json.dump(res, open(os.path.join(OUT, "fit_%s_offsets.json" % name), "w"), indent=1)
