# -*- coding: utf-8 -*-
"""Mode share of the true-sample variance, v3: on-mode runs 380-386 (demod at 138 MHz) vs off-mode 388-391 (130 MHz).
Per run: variance of z at the true samples (clock phase of max variance), their field correlation |rho_1|, and the demod
settings from the snapshot.  If the mode is a share beta of the true-sample variance, var_on/var_off = 1/(1-beta)."""
import json, sqlite3, numpy as np
import acf_core as A

DB, FK, NB = "CD12_B5_F4v3.db", 109863.28125 / 64, 64


def snap(r):
    c = sqlite3.connect("file:%s\\%s?mode=ro" % (A.DB_DIR, DB), uri=True)
    s = json.loads(c.execute("select snapshot from runs where run_id=?", (r,)).fetchone()[0]); c.close()
    o = {}
    def walk(x, p=""):
        if isinstance(x, dict):
            for k, v in x.items():
                if k == "value" and not isinstance(v, (dict, list)):
                    for key in ("demods4/parameters/timeconstant", "demods4/parameters/order", "demods4/parameters/freq",
                                "oscs1/parameters/freq", "oscs0/parameters/freq", "sigouts0/parameters/amplitudes/0", "sigouts0/parameters/amplitudes/1"):
                        if p.endswith(key):
                            o[key.split("/")[0] + "/" + key.split("/")[-1]] = v
                walk(v, p + "/" + k)
    walk(s); return o


print("run   var_true(V^2)   var_all   |rho1|   settings")
for r in [381, 388, 389, 390, 391]:
    d = A.load(DB, r, maxsamp=1200000)
    vk, va, r1 = [], [], []
    for i, j in d["bursts"]:
        z = d["x"][i:j] + 1j * d["y"][i:j]; z = z - z.mean()
        b = ((np.arange(j - i) * d["dt"] * FK) % 1 * NB).astype(int)
        p = np.bincount(b, np.abs(z) ** 2, NB) / np.bincount(b, None, NB)
        kn = np.round((np.arange(int((j - i) * d["dt"] * FK) - 1) + (np.argmax(p) + .5) / NB) / (FK * d["dt"])).astype(int)
        zk = z[kn[kn < j - i]]
        if len(zk) < 100:
            continue
        vk.append(np.mean(np.abs(zk) ** 2)); va.append(np.mean(np.abs(z) ** 2))
        r1.append(np.mean(np.conj(zk[:-1]) * zk[1:]) / vk[-1])
    print("%d  %.4g  %.4g  %.3f   %s" % (r, np.mean(vk), np.mean(va), abs(np.mean(r1)), snap(r)), flush=True)
