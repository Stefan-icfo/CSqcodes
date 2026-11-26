#191126: voltage-subtracted PSD (V-V_bg)^2/(50 RBW) with Lorentzian fits for selected N_e
# 1, 2, 4 e tensioned (v30/v28, quadratic floor removed as in plot5), 6-20 e untensioned 140 MHz (v18)
import importlib, psd_ne_common; importlib.reload(psd_ne_common)
from psd_ne_common import *
from qcodes.dataset import initialise_or_create_database_at

_, db18, runs18, nes18 = DATASETS[1]
SEL = [(1, *TENS[0]), (2, *TENS[1]), (4, *TENS[3])] + \
      [(ne, db18, r, None) for ne, r in zip(nes18, runs18) if ne in (6, 10, 14, 18, 20)]
traces = []
for ne, db, rid, fg in SEL:
    initialise_or_create_database_at(db); traces.append(load(rid, fg))
grid("selected_Ne", [s[2] for s in SEL], [s[0] for s in SEL], traces, "V", True,
     "V-sub; 1,2,4 e tensioned (floor removed), 6-20 e 140 MHz")
for (ne, _, rid, _), d in zip(SEL, traces):
    print(f"N_e={ne} run {rid}: FWHM {2*abs(d['V']['pl'][1]):.0f} Hz  res {d['V']['res']:.3f}  T {d['T']:.0f} mK")
