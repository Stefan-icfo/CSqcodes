#181126: every PSD trace of plot_psd_vs_nv7_150526 (stored voltage-subtracted PSD (V-V_bg)^2/(50 RBW)), labelled with
# electron nr; plain and with Lorentzian fit; plot5 re-made with 12 e (run 661) refitted on the mode instead of the spike
import importlib, psd_ne_common; importlib.reload(psd_ne_common)   # pick up edits in a running console
from psd_ne_common import *
from qcodes.dataset import initialise_or_create_database_at

for name, db, runs, nes in DATASETS:
    initialise_or_create_database_at(db)
    traces = [load(r) for r in runs]
    for wf in (False, True):
        grid(name, runs, nes, traces, "V", wf, "PSD (V-V_bg)^2/(50 RBW)")
    plt.figure(figsize=(7, 5))
    for c, ne, d in zip(plt.cm.viridis(np.linspace(0, 1, len(runs))), nes, traces):
        plt.plot((d['V']['f'] - d['V']['pl'][0]) / 1e3, d['V']['s_sm'], color=c, lw=1, label=f"{ne} e ({d['T']:.0f} mK)")
    plt.xlim(-SPAN / 1e3, SPAN / 1e3); plt.xlabel("f - f0_fit (kHz)"); plt.ylabel("PSD (W/Hz)")
    plt.title(f"{name}: all traces (despiked, 5-pt avg)"); plt.legend(fontsize=7, ncol=2); plt.tight_layout()
    out = os.path.join(FIGS, f"psd_traces_{name}_Vsub_overlay.png"); plt.savefig(out, dpi=150); print("saved", out)
    plt.show()
    for rid, ne, d in zip(runs, nes, traces):
        print(f"{name} run {rid} N_e={ne}: area meta {d['area_meta']:.3e} despiked {d['V']['area_full']:.3e}  "
              f"HWHM {abs(d['V']['pl'][1]):.0f} Hz  df {d['V']['df']:.2f} Hz")
    if name.startswith("v18"):
        plot5(nes, traces, "V", "area_full", None,
              "1-4 e tensioned (manual values), 6-20 e 140 MHz; fit through 0 on 1-17 e")
