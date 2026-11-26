#181126: shared loading / despiking / fitting / plotting for plot_psd_traces_vs_ne_*.py
import os, datetime
import numpy as np, matplotlib.pyplot as plt, qcodes as qc
from scipy.optimize import curve_fit
from scipy.signal import medfilt
from matplotlib.ticker import MaxNLocator
from utils.CS_utils import lorentzian_fkt, gaussian_fkt, centered_moving_average, get_metadata

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, "figs"); os.makedirs(FIGS, exist_ok=True)
TEMP_LOG = os.path.join(HERE, "..", "..", "..", "minmaxtemp_triton2_CD12_B5_F4.txt")
DB = r"D:\databases CD12_B5_F4\CD12_B5_F4v{}.db"
Gamma_guess, SPAN, WIN = 2e3, 15e3, 5e3   # fit guess, plot half-span, area/residual half-window (Hz)

DATASETS = [("v19_150MHz", DB.format("19_211025"), [1171, 1188, 1205, 1221, 1238, 1255, 1271], [1, 2, 3, 4, 5, 6, 7]),
            ("v18_140MHz", DB.format("18_171025"), [553, 566, 579, 595, 609, 647, 661, 673, 682, 691, 700, 709, 721, 747, 756],
             [6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20])]
# tensioned 1-4 e: (db, run, centre of manual window in thermal_processing_141125_revisited1126)
TENS = [(DB.format("30_14_11_25"), 979, 142.830e6), (DB.format("28_10_11_25"), 201, 142.924e6),
        (DB.format("28_10_11_25"), 250, 142.618e6), (DB.format("28_10_11_25"), 697, 141.105e6)]
# manual tensioned values (voltage subtraction, sum over 8.38 Hz bins), as in plot_psd_vs_nv7_150526
MANUAL = {k: np.array(v) for k, v in dict(ne=[1, 2, 3, 4], area=[4.7e-16, 1.3e-15, 2.11e-15, 5.7e-15], df=[8.382] * 4,
                                         sens=[1.1e-11, 0.99e-11, 1.17e-11, 1.29e-11], err=[2*3.4e-16, 2*6.6e-16, 7.7e-16, 2*2.1e-17]).items()}


def temp_mK(ts):
    d = datetime.datetime.fromtimestamp(ts).strftime("%Y-%m-%d")
    for line in open(TEMP_LOG).readlines()[1:]:
        p = line.split()
        if p[0] == d:
            return 0.5 * (float(p[1]) + float(p[2])) * 1e3
    return float("nan")


def cf(fn, f, y, p0):
    try:
        return curve_fit(fn, f, y, p0=p0)[0]
    except Exception:
        return None


def fit(f, raw, fg=None):
    # narrow lines (|s - 15-bin median| > mode peak, e.g. background-trace lines in run 661) replaced by the median;
    # fit guess at the median-filtered maximum. fg (tensioned runs): crop to ±15 kHz, subtract quadratic floor
    # (filter curvature) fitted to the 5-15 kHz sidebands, guess within ±2 kHz of fg
    if fg is not None:
        m = np.abs(f - fg) <= 3 * WIN; f, raw = f[m], raw[m]
        b = np.abs(f - fg) > WIN
        raw = raw - np.polyval(np.polyfit(f[b] - fg, medfilt(raw, 15)[b], 2), f - fg)
    mf = medfilt(raw, 15)
    bad = np.convolve(np.abs(raw - mf) > mf.max(), np.ones(5), 'same') > 0
    s = np.where(bad, mf, raw); s_sm = centered_moving_average(s, n=5)
    i0 = np.argmax(mf if fg is None else np.where(np.abs(f - fg) <= 2e3, mf, -np.inf))
    p0 = [f[i0], Gamma_guess, mf[i0], 0]
    r = dict(f=f, df=np.median(np.diff(f)), raw=raw, s=s, s_sm=s_sm, nbad=int(bad.sum()), area_full=s.sum(),
             pl=cf(lorentzian_fkt, f, s_sm, p0), pg=cf(gaussian_fkt, f, s_sm, p0), gerr=np.nan, res=np.nan, area_win=np.nan)
    if r['pl'] is not None:
        pl = r['pl']; m3, m5 = np.abs(f - pl[0]) <= 3e3, np.abs(f - pl[0]) <= WIN
        r['res'] = np.sqrt(np.mean((s[m5] - lorentzian_fkt(f[m5], *pl)) ** 2)) / (pl[2] - pl[3])
        r['area_win'] = np.sum(s[m5] - np.median(s[np.abs(f - pl[0]) > 8e3]))
        if r['pg'] is not None:
            r['gerr'] = np.sum(np.abs(s[m3] - gaussian_fkt(f[m3], *r['pg'])))
    return r


def load(run_id, fg=None):
    ds = qc.load_by_id(run_id); md = get_metadata(run_id - 1, print_it=False, return_data=True)
    d = ds.get_parameter_data()
    f = np.ravel(d["avg_avg_psd_nodrive"]["freq_param"]); o = np.argsort(f)
    g = lambda k: np.ravel(d[k][k])[o]
    return dict(f0=md['center_freq'], sens=md.get('I_sens_sit'), area_meta=md.get('integral_over_substracted_psd'),
                T=temp_mK(ds.run_timestamp_raw), V=fit(f[o], g("avg_avg_psd_nodrive_substracted"), fg),
                P=fit(f[o], g("avg_avg_psd_nodrive") - g("avg_avg_psd_background"), fg))


def load_tens():
    out = []
    for db, rid, fg in TENS:
        qc.initialise_or_create_database_at(db); out.append(load(rid, fg))
    return [r for _, r, _ in TENS], list(MANUAL['ne']), out


def grid(name, runs, nes, traces, key, with_fit, desc, cmp=None):
    n = len(runs); nc = 4 if n >= 8 or n == 4 else 3; nr = -(-n // nc)
    fig, axs = plt.subplots(nr, nc, figsize=(4 * nc, 2.8 * nr), squeeze=False)
    for ax, rid, ne, d in zip(axs.flat, runs, nes, traces):
        r = d[key]; p = r['pl']; fc = p[0] if p is not None else d['f0']
        m = np.abs(r['f'] - fc) <= SPAN; x = (r['f'][m] - fc) / 1e3
        ax.plot(x, r['raw'][m], color='0.6', lw=0.7); ax.plot(x, r['s_sm'][m], 'k', lw=1)
        t = f"N_e={ne}  run {rid}  {d['T']:.0f} mK" + (f"  [{r['nbad']} spike bins removed]" if r['nbad'] else "")
        if with_fit and p is not None:
            ax.plot(x, lorentzian_fkt(r['f'][m], *p), 'r', lw=1.2)
            c = d[cmp] if cmp else None
            t += f"\nFWHM={2*abs(p[1]):.0f} Hz" + (f" ({cmp}-sub {2*abs(c['pl'][1]):.0f})" if c else "") + \
                 f"  res={r['res']:.3f}" + (f" ({cmp}-sub {c['res']:.3f})" if c else "")
        lo, hi = r['s_sm'][m].min(), r['s_sm'][m].max(); ax.set_ylim(lo - 0.15 * (hi - lo), hi + 0.25 * (hi - lo))
        ax.set_title(t, fontsize=8)
        ax.set_xlabel(f"f - {fc/1e6:.4f} MHz (kHz)", fontsize=8); ax.set_ylabel("PSD (W/Hz)", fontsize=8)
        ax.tick_params(labelsize=7)
    for ax in axs.flat[n:]:
        ax.axis('off')
    fig.suptitle(f"{name}: {desc}, grey raw, black despiked 5-pt avg" + (f", red Lorentzian; res = rms resid(±{WIN/1e3:.0f} kHz)/peak" if with_fit else ""))
    fig.tight_layout()
    out = os.path.join(FIGS, f"psd_traces_{name}_{key}sub_{'fit' if with_fit else 'raw'}.png"); fig.savefig(out, dpi=150); print("saved", out)
    plt.show()


def plot5(nes, traces, key, area_key, tens, desc, tag="", extra=None):
    # areas as integrals sum(PSD)*df: stored bins are means over avg_num native 1.676 Hz bins (21 untensioned, 5 tensioned)
    # extra: (nes, traces) of another untensioned set (150 MHz v19), plotted only, not in the regression
    ai = lambda tr: (np.array([d[key][area_key] * d[key]['df'] for d in tr]), np.array([d[key]['gerr'] * d[key]['df'] for d in tr]))
    A, E = ai(traces); S = np.array([d['sens'] for d in traces]); ne = np.array(nes)
    At, Et = (MANUAL['area'] * MANUAL['df'], MANUAL['err'] * MANUAL['df']) if tens is None else ai(tens)
    nt, St = MANUAL['ne'], MANUAL['sens']
    y, e = np.sqrt(A) / S, E / (2 * np.sqrt(A) * S)
    yt, et = np.sqrt(At) / St, Et / (2 * np.sqrt(At) * St)
    xr, yr = np.r_[nt, ne[ne <= 17]], np.r_[yt, y[ne <= 17]]
    k = np.sum(xr * yr) / np.sum(xr ** 2)
    fig, ax1 = plt.subplots()
    ax1.errorbar(ne, y / 1e3, e / 1e3, fmt='g*', capsize=5, label='untensioned 140 MHz (v18)')
    ax1.errorbar(nt, yt / 1e3, et / 1e3, fmt='r*', capsize=5, label='tensioned 142 MHz (v28/v30)' + (' manual' if tens is None else ''))
    if extra is not None:
        ne3, tr3 = np.array(extra[0]), extra[1]; A3, E3 = ai(tr3); S3 = np.array([d['sens'] for d in tr3])
        ax1.errorbar(ne3, np.sqrt(A3) / S3 / 1e3, E3 / (2 * np.sqrt(A3) * S3) / 1e3, fmt='m*', capsize=5, label='untensioned 150 MHz (v19)')
        for n_, a, s in zip(ne3, A3, S3):
            print(f"  plot5 {key}-sub 150 MHz N_e={n_}: area·df {a:.3e} W  y {np.sqrt(a)/s/1e3:.2f}")
    ax1.plot([0, xr.max()], [0, k * xr.max() / 1e3], 'g-', lw=2)
    ax1.legend(loc='upper left', fontsize=8)
    ax1.set_xlabel("nr electrons"); ax1.set_ylabel("sqrt(∫S_vv df) / I_sens (10³ √W/A)", color='g')
    ax1.tick_params(axis='y', labelcolor='g'); ax1.set_xlim(left=0); ax1.set_ylim(bottom=0)
    ax1.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax2 = ax1.twinx(); ax2.plot(ne, [abs(d[key]['pl'][1]) for d in traces], 'b^')
    if tens is not None:
        ax2.plot(nt, [abs(d[key]['pl'][1]) for d in tens], 'b^', mfc='none')
    if extra is not None:
        ax2.plot(extra[0], [abs(d[key]['pl'][1]) for d in extra[1]], 'bv', mfc='none')
    ax2.set_ylabel("Lorentzian HWHM (Hz)", color='b'); ax2.tick_params(axis='y', labelcolor='b'); ax2.set_ylim(0, 2000)
    plt.title(f"plot5 ({key}-sub): scaled sqrt areas, gaussian error\n{desc}", fontsize=10)
    plt.tight_layout()
    out = os.path.join(FIGS, f"plot5_{key}sub{tag}.png"); plt.savefig(out, dpi=150); print("saved", out)
    plt.show()
    for n_, a, yy in zip(np.r_[nt, ne], np.r_[At, A], np.r_[yt, y]):
        print(f"  plot5 {key}-sub N_e={n_}: area·df {a:.3e} W  y {yy/1e3:.2f}")
    print(f"  slope {k/1e3:.3f} per electron")
