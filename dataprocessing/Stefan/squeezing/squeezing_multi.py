# -*- coding: utf-8 -*-
"""sqeezing.py processing, applied to every drive sweep in v2..v11. One figure per dataset."""
import os, re, json, sqlite3
import numpy as np
import matplotlib.pyplot as plt
import qcodes as qc

ROOT = r"D:\databases CD12_B5_F4"
HERE = os.path.dirname(os.path.abspath(__file__))
FIGS, CACHE = os.path.join(HERE, "figs"), os.path.join(HERE, ".cache")
CLIM = (0, 2e-6)
AUTOSCALE = False          # True -> per-figure 99.5th percentile instead of CLIM
# what sqeezing.py's find_psd_key actually resolves to; the other choice is avg_avg_psd_nodrive (W/Hz)
PARAM, PARAM_UNIT = "V_fft_avg_avg", "V"

_db = lambda n: os.path.join(ROOT, "CD12_B5_F4%s.db" % n)
V2, V4, V5, V6, V8, V9, V11 = map(_db, ("v2", "v4_compacted", "v5", "v6", "v8", "v9", "v11"))

# (db, background run, spectrum runs). Every sweep uses its own trailing background_1D;
# v4 152-224 reuses 119 (only background in that db) and v2 uses in-band backgrounds.
DATASETS = [
    (V2,  1187, range(951, 1026, 2)),
    (V2,  1474, range(1375, 1462, 2)),
    (V4,   119, range(29, 116, 2)),
    (V4,   119, range(152, 225, 2)),
    (V5,   156, range(4, 65, 2)),
    (V5,   156, range(66, 153, 2)),
    (V8,  1158, range(1074, 1155, 2)),
    (V8,  1465, range(1381, 1462, 2)),
    (V8,  1792, range(1708, 1789, 2)),
    (V11, 3032, range(2948, 3029, 2)),
]


def load_psd(run_id):
    ds = qc.load_by_id(run_id)
    p = ds.get_parameter_data()
    k = PARAM if PARAM in p else next(k for k, v in p.items() if "freq_param" in v)
    y = np.asarray(p[k][k]).ravel()
    x = np.asarray(p[k]["freq_param"]).ravel() / 1e6
    i = np.argsort(x)
    return x[i], y[i], ds


def extract_drive_amplitude(name):
    # 2nd pattern is what parses v5's "10uVsl_662u_1D..." as 662, not 10
    for pat in (r"[dD]rive\s*([0-9]+)\s*u[V]?", r"_(\d+)u_(?=1Dcs)", r"_(\d+)u(?:_|$)", r"\b(\d+)u\b"):
        m = re.search(pat, name)
        if m:
            return int(m.group(1))


def read_gates(db, run_id):
    """QDAC ch01..ch07 dc_constant_V, 3 s.f., from the 2D run paired with run_id."""
    con = sqlite3.connect("file:%s?mode=ro" % db.replace("\\", "/"), uri=True)
    try:
        for rid in (run_id - 1, run_id):
            r = con.execute("SELECT snapshot FROM runs WHERE run_id=?", (rid,)).fetchone()
            if not r or not r[0]:
                continue
            ins = json.loads(r[0])["station"]["instruments"]
            q = next((k for k in ins if "dac" in k.lower()), None)
            sm = ins[q].get("submodules", {}) if q else {}
            g = [sm.get("ch%02d" % i, {}).get("parameters", {}).get("dc_constant_V", {}).get("value")
                 for i in range(1, 8)]
            if any(v is not None for v in g):
                return [None if v is None else float("%.3g" % v) for v in g]
    finally:
        con.close()
    return [None] * 7


def process(db, bg_id, ids):
    qc.config["core"]["db_location"] = db
    _, y_bg, _ = load_psd(bg_id)
    xs, ys, drives = [], [], []
    for rid in ids:
        x, y, ds = load_psd(rid)
        d = extract_drive_amplitude(ds.exp_name)
        if d is None:
            print("   skipped %d: no drive in %r" % (rid, ds.exp_name))
            continue
        if len(y) == 0:                      # v4 224 / v5 64: run exists but holds no data
            print("   skipped %d: empty run" % rid)
            continue
        n = min(len(y), len(y_bg))
        xs.append(x[:n]); ys.append(y[:n] - y_bg[:n]); drives.append(d)
    if not ys:
        raise RuntimeError("no spectra loaded for %s %s" % (os.path.basename(db), ids[:1]))
    m = min(map(len, ys))
    spec, drives = np.array([s[:m] for s in ys]), np.array(drives)
    o = np.argsort(drives)
    return xs[0][:m], spec[o], drives[o]


def cached(db, bg_id, ids):
    f = os.path.join(CACHE, "%s_%d-%d_bg%d.npz" % (os.path.basename(db)[:-3], ids[0], ids[-1], bg_id))
    if os.path.exists(f):
        z = np.load(f)
        return z["x"], z["spec"], z["drives"]
    x, spec, drives = process(db, bg_id, ids)
    os.makedirs(CACHE, exist_ok=True)
    np.savez_compressed(f, x=x, spec=spec, drives=drives)
    return x, spec, drives


os.makedirs(FIGS, exist_ok=True)
for i, (db, bg, ids) in enumerate(DATASETS, 1):
    ids = list(ids)
    tag = re.search(r"F4(v\d+)", os.path.basename(db)).group(1)
    print("#%02d %s runs %d-%d, bg %d" % (i, tag, ids[0], ids[-1], bg))
    x, spec, drives = cached(db, bg, ids)
    gates = read_gates(db, ids[0])
    gtxt = ", ".join("-" if v is None else "%g" % v for v in gates)

    ctr = 0.5 * (x[0] + x[-1])
    fig, ax = plt.subplots(figsize=(8, 5))
    im = ax.imshow(spec, aspect="auto", origin="lower", cmap="plasma",
                   extent=[(x[0] - ctr) * 1e3, (x[-1] - ctr) * 1e3,
                           np.log10(drives[0]), np.log10(drives[-1])])
    im.set_clim(0, np.percentile(spec, 99.5)) if AUTOSCALE else im.set_clim(*CLIM)
    t = [d for d in (10, 30, 100, 300, 1000, 3000, 10000, 30000) if drives[0] <= d <= drives[-1]]
    ax.set_yticks(np.log10(t)); ax.set_yticklabels(t)
    ax.set_xlabel("Frequency - %.4f MHz (kHz)" % ctr)
    ax.set_ylabel(u"Drive amplitude (µV)")
    ax.set_title("%s  runs %d-%d  (bg %d)  %d spectra\ng1..g7 = %s" %
                 (tag, ids[0], ids[-1], bg, len(drives), gtxt), fontsize=9)
    fig.colorbar(im, ax=ax, label="%s (%s)" % (PARAM, PARAM_UNIT))
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, "squeezing_%02d_%s_%d.png" % (i, tag, ids[0])), dpi=150)
    print("    %d spectra, drives %d..%d, gates %s" % (len(drives), drives[0], drives[-1], gtxt))

plt.show()
