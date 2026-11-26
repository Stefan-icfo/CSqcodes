#181126: as plot_psd_traces_vs_ne_181126 but background removed as P - P_bg (avg_avg_psd_nodrive - avg_avg_psd_background)
# instead of the stored (V - V_bg)^2/(50 RBW); Lorentzian fits of both compared; plot5 with P-sub areas
import importlib, psd_ne_common; importlib.reload(psd_ne_common)   # pick up edits in a running console
from psd_ne_common import *
from qcodes.dataset import initialise_or_create_database_at

fig_c, (axw, axq) = plt.subplots(2, 1, sharex=True, figsize=(7, 6))
for (name, db, runs, nes), c in zip(DATASETS, ('b', 'g')):
    initialise_or_create_database_at(db)
    traces = [load(r) for r in runs]
    grid(name, runs, nes, traces, "P", True, "P - P_bg (PSD subtraction)", cmp="V")
    for k, mk in (("V", 'o'), ("P", '*')):
        axw.plot(nes, [2 * abs(d[k]['pl'][1]) for d in traces], c + mk, mfc='none' if k == "V" else c, label=f"{name}, {k}-sub")
        axq.plot(nes, [d[k]['res'] for d in traces], c + mk, mfc='none' if k == "V" else c)
    for rid, ne, d in zip(runs, nes, traces):
        print(f"{name} run {rid} N_e={ne}: FWHM V-sub {2*abs(d['V']['pl'][1]):.0f} Hz res {d['V']['res']:.4f} | "
              f"P-sub {2*abs(d['P']['pl'][1]):.0f} Hz res {d['P']['res']:.4f} area(±{WIN/1e3:.0f} kHz) {d['P']['area_win']:.3e}")
    if name.startswith("v18"):
        truns, tnes, tens = load_tens()
        grid("tensioned_v28v30", truns, tnes, tens, "P", True, "P - P_bg - quadratic floor", cmp="V")
        for rid, ne, d, am in zip(truns, tnes, tens, MANUAL['area']):
            print(f"tensioned run {rid} N_e={ne}: FWHM P-sub {2*abs(d['P']['pl'][1]):.0f} Hz  area(±{WIN/1e3:.0f} kHz) {d['P']['area_win']:.3e}"
                  f"  (manual V-sub {am:.3e})  T {d['T']:.0f} mK")
        plot5(nes, traces, "P", "area_win", tens,
              f"P-sub, ∫(P-P_bg-floor) ±{WIN/1e3:.0f} kHz; fit through 0 on tensioned 1-4 e + 140 MHz 6-17 e", extra=v19)
        plot5(nes, traces, "P", "area_win", None,
              f"tensioned 1-4 e manual (V-sub), rest P-sub; fit 1-17 e", tag="_manual", extra=v19)
    else:
        v19 = (nes, traces)
axw.set_ylabel("Lorentzian FWHM (Hz)"); axw.set_ylim(0, 2500); axw.legend(fontsize=8)
axq.set_ylabel(f"rms resid / peak (±{WIN/1e3:.0f} kHz)"); axq.set_xlabel("nr electrons"); axq.set_ylim(bottom=0)
fig_c.suptitle("Lorentzian fits: voltage (open) vs PSD (filled) background subtraction, 165-171 mK")
fig_c.tight_layout()
out = os.path.join(FIGS, "psd_traces_Vsub_vs_Psub_compare.png"); fig_c.savefig(out, dpi=150); print("saved", out)
plt.show()
