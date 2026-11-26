import json
import numpy as np
from inspect_runs import OUT
r=json.loads((OUT/'equipartition'/'thermal_area_results.json').read_text())
for s in r:
    print(s['spectrum_number'],'age_h',round(s['cb_age_hours'],2),'physical slopes',np.round(s['voltage_slopes_physical_V_per_V'],2),'bg_params',np.round(np.array(s.get('all8_background_params',[0,0,0]))/[1e-15,1,1e-15],2))
print('TEMP SUMMARY: T, N, raw constant mean pW, shaped mean pW, shaped median pW, R/T median 1e-10')
for t in [30,50,100,200,400,700]:
    g=[s for s in r if s['nominal_mK']==t and s['status']=='analysed']
    print(t,len(g),round(np.mean([s['old_area_W'] for s in g])/1e-12,2),round(np.mean([s['area_W'] for s in g])/1e-12,2),round(np.median([s['area_W'] for s in g])/1e-12,2),round(np.median([s['proxy_over_T_V2_per_K'] for s in g])/1e-10,2))
print('REFIT DIFFERENCES')
old={s['spectrum_run']:s for s in json.loads((OUT/'aligned_spectra'/'aligned_report.json').read_text())}
for s in r:
    for f in s['slice_background_fits']:
        prior=old[s['spectrum_run']]['slice_fits'][f['time_index']]
        if abs(f['relative_area_change'])>.6 or abs(f['centre_Hz']-prior['centre_Hz'])>100:
            print(s['spectrum_number'],f['time_index']+1,round(f['relative_area_change'],2),'centrechange',round(f['centre_Hz']-prior['centre_Hz']))
