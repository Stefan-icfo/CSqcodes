import os, sys, json, numpy as np
FE = r"C:\Users\sforstner\csqcodes\dataprocessing\Stefan\squeezing\finite_exc"; sys.path.insert(0, FE); os.chdir(FE)
sys.argv = ["dfree_fit.py", "look", "tmpl"]
import dfree_fit as D
DF, T = D.DF, D.T
ctx = T.prepare(); x, bw, use, tw, R, IV = ctx; D.CTX = ctx; D.XT = D.tracked(R)
D.TPL.update({j: D.utempl(ctx, j) for j, r in enumerate(R) if r["drives"][0] <= 30}); D.TPL[None] = D.utempl(ctx)
TC = json.load(open(os.path.join(D.OUT, "thermal_shape", "template_low_all_clip.json")))
print("template peak %.3f area %.2f | thermal_shape clip: peak %.3f area %.2f | LOO rows %s" % (D.TPL[None][0], D.TPL[None][2], TC["x_peak"], TC["area_L"],
      sorted(R[j]["drives"][0] for j in D.TPL if j is not None)))
print("unit area check:", round(float(D.TPL[None][1].sum() * bw / 1e3), 4), " LOO peaks/areas:", [(round(v[0], 2), round(v[2], 1)) for k, v in D.TPL.items() if k is not None])
A = json.load(open(os.path.join(D.OUT, "all_TDflatd_step_a.json"))); sh = A["params"]; rows = A["rows"]
fit = [D.ALL.index(v) for v in D.FIT]; trk = sorted(D.XT); low = [j for j in range(len(R)) if j not in D.XT]
sims = [(np.array(o["S_core"]), o["coh"], o["n2"]) for o in rows]
sub = lambda js: ctx[:4] + ([R[j] for j in js], ctx[5])
mis = lambda t: t[2][0]["whittle"] / t[2][0]["nbins"]
D.TP = False; Ls = [D.qbest(sh, sub([j]), sims[j], D.Jof(j, sims[j])[0]) for j in range(len(R))]
print("step recomputed vs saved (max diff):", max(abs(mis(t) - o["misfit"]) for t, o in zip(Ls, rows)))
D.TP = True; Lt = [D.qbest(sh, sub([j]), sims[j], D.Jof(j, sims[j])[0]) for j in range(len(R))]
Ap, _, _ = D.sprofile(sh, sub(fit), [sims[j] for j in fit], [D.Jof(j, sims[j])[0] for j in fit]); sh2 = dict(sh, A_T=Ap)
Lt2 = [D.qbest(sh2, sub([j]), sims[j], D.Jof(j, sims[j])[0]) for j in range(len(R))]
g = lambda L, js: np.mean([mis(L[j]) for j in js])
print("A_T step %.2f -> template %.2f" % (sh["A_T"], Ap))
for nm, L in (("step (saved params)", Ls), ("template, step A_T", Lt), ("template, A_T reprofiled", Lt2)):
    print("%-26s fitted %.2f tracked %.2f low %.2f all %.2f | q fitted %s" % (nm, g(L, fit), g(L, trk), g(L, low), g(L, range(len(R))), " ".join("%.2f" % L[j][0] for j in fit)))
print("per slice (uV: step / template):", " ".join("%d:%.1f/%.1f" % (D.ALL[j], mis(Ls[j]), mis(Lt2[j])) for j in range(len(R))))
