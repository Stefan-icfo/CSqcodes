"""ppt-style table of the satellite K+- with the delta_omega error bars from sat_dw.py"""
import os, json, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "rowdata", "sat_dw.json")))
f = lambda v, lo, hi, d=0: "$%+.*f^{\\,+%.*f}_{\\,-%.*f}$" % (d, v, d, hi - v, d, v - lo)
cols = ["dataset", "$\\delta\\omega$\n(kHz)", "$\\sigma$ def.\n$f_0$ vs peak", "$\\sigma$ wander\nlow rows",
        "offset\nladder$-$thermal", "$\\sigma$ total\n(kHz)", "$K^+$ satellites\n(Hz)", "$K^-$ satellites\n(Hz)"]
rows = []
for lab, r in R.items():
    d = 1 if abs(r["Kp"]) < 30 else 0
    rows.append(["#" + lab, ("%+.2f" % r["dw"]).replace("-", "−"), "%.2f" % r["s_def"], "%.2f" % r["s_wander"],
                 ("%+.2f" % r["low_offset"]).replace("-", "−"), "%.2f" % r["s3"],
                 f(r["Kp"], r["Kp_3lo"], r["Kp_3hi"], d), f(r["Km"], r["Km_3lo"], r["Km_3hi"], d)])
fig, ax = plt.subplots(figsize=(17, 0.62 * len(rows) + 1.3)); ax.axis("off")
t = ax.table(cellText=rows, colLabels=cols, loc="center", cellLoc="center", colWidths=[.13, .09, .12, .12, .13, .09, .17, .17])
t.auto_set_font_size(False); t.set_fontsize(14); t.scale(1, 2.6)
for (i, j), c in t.get_celld().items():
    c.set_edgecolor("#aab0b8")
    if i == 0:
        c.set_facecolor("#2e5080"); c.get_text().set_color("w"); c.get_text().set_fontweight("bold"); c.set_height(c.get_height() * 1.35)
    else:
        c.set_facecolor("#f4f5f9" if i % 2 else "w")
fig.savefig(os.path.join(HERE, "figs", "table_sat_dw_ppt.png"), dpi=200, bbox_inches="tight", pad_inches=0.05)
