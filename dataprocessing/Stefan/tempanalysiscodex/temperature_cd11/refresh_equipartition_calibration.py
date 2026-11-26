import json,csv
import numpy as np
from analyze_equipartition import RESULTS, estimate_slope
from inspect_runs import OUT

rows=json.loads((RESULTS/'thermal_area_results.json').read_text())
with np.load(OUT/'conductance_calibration_cache.npz') as cb:
    for r in rows:
        sg,physical=estimate_slope(cb,r)
        old=r['slope_V_per_V'];new=physical[1]
        r['magnitude_voltage_slope_V_per_V']=old
        r['voltage_slopes_SG_V_per_V']=sg
        r['voltage_slopes_physical_V_per_V']=physical
        r['slope_V_per_V']=new
        r['sensitivity_method']='magnitude of complex CB-voltage derivative; cubic +/-100 uV'
        for field in ['equivalent_gate_variance_V2','stiffness_corrected_proxy_V2','proxy_over_T_V2_per_K']:
            if field in r:r[field]*=(old/new)**2
        print(r['spectrum_number'],round(old,3),'->',round(new,3),'power correction',round((old/new)**2,3))
(RESULTS/'thermal_area_results.json').write_text(json.dumps(rows,indent=2))
fields=list(dict.fromkeys(k for r in rows for k,v in r.items() if not isinstance(v,(list,dict))))
with (RESULTS/'thermal_area_summary.csv').open('w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(rows)
