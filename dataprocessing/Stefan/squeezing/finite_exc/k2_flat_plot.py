"""K2 fit with the flat background (fit_TD2flat7.json): misfit per pair-bin of every search evaluation against k2, with the K2 = 0 fit
(fit_TDflat7.json, v5) for comparison. -> out_v1/k2_flat_history.png"""
import os, json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
FILT = os.environ.get("FE_FILTER", ""); HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, *(["out_filter", FILT, "v1"] if FILT else ["out_v1"]))   # as fe_data.OUT, without opening the database
F, G = [json.load(open(os.path.join(OUT, "fit_%s.json" % n))) for n in ("TD2flat7", "TDflat7")]; nb = sum(q["nbins"] for q in F["parts"])
h = F["history"]; k2 = np.array([e["k2"] for e in h]); L = np.array([e["L"] for e in h]) / nb
print("k2 searched %.4f to %.4f kHz; best search %.2f at k2 %.4f; final %.2f (K2 = 0 fit: %.2f)" % (k2.min(), k2.max(), L.min(), k2[np.argmin(L)], F["L"] / nb, G["L"] / nb))
fig, a = plt.subplots(figsize=(7, 4))
s = a.scatter(k2, L, c=np.arange(len(h)), s=12, cmap="viridis"); fig.colorbar(s, label="evaluation")
a.axhline(G["L"] / nb, color="C3", ls="--", label="K2 = 0 fit (v5), final evaluation: %.2f" % (G["L"] / nb))
a.axhline(F["L"] / nb, color="k", ls=":", label="K2 free, final evaluation: %.2f at k2 = %.4f kHz" % (F["L"] / nb, F["params"]["k2"]))
a.set(xlabel="k2 (kHz per n_T^2)", ylabel="misfit per pair of bins, with tone term", ylim=(L.min() - 0.5, min(L.max(), 20)),
      title="#1, fridge 34 mK%s: K2 search with the flat background (seven fitted slices)" % (", readout filter divided out" if FILT else "")); a.title.set_fontsize(10); a.legend(fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "k2_flat_history.png"), dpi=120)
