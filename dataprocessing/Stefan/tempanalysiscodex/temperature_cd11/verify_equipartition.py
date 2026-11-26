import csv,json
import numpy as np
from inspect_runs import OUT
from analyze_equipartition import RESULTS,background

rows=json.loads((RESULTS/'thermal_area_results.json').read_text())
prior={r['spectrum_run']:r for r in json.loads((OUT/'aligned_spectra'/'aligned_report.json').read_text())}
assert len(rows)==26 and [r['spectrum_number'] for r in rows]==list(range(1,27))
assert sum(r['accepted_time_slices'] for r in rows)==170
max_frequency_correction=0
for r in rows:
    with np.load(OUT/'maps_cache'/f"raw_map_{r['raw_run']}.npz") as raw:
        f=raw['freq'];p=raw['voltage']**2/(50*.209584)
        assert p.shape[0]==8 and np.isfinite(p).all()
    fits=r['slice_background_fits']
    if not fits:
        assert 'area_W' not in r
        continue
    indices=[s['time_index'] for s in fits]
    assert indices==[s['time_index'] for s in prior[r['spectrum_run']]['slice_fits'] if s['accepted']]
    area=np.mean([np.pi*s['amplitude_W_Hz']*s['gamma_HWHM_Hz'] for s in fits])
    assert np.isclose(area,r['area_W'],rtol=1e-12,atol=0)
    factor=(r['absolute_frequency_Hz']/121.894e6)**2
    max_frequency_correction=max(max_frequency_correction,abs(factor-1))
    proxy=50*area/r['slope_V_per_V']**2*factor
    assert np.isclose(proxy,r['stiffness_corrected_proxy_V2'],rtol=1e-12,atol=0)
    assert np.isclose(proxy/(r['T_spectrum_mK']/1000),r['proxy_over_T_V2_per_K'],rtol=1e-12,atol=0)
    with np.load(RESULTS/f"background_subtracted_{r['spectrum_run']}.npz") as aligned:
        x=aligned['relative_freq_Hz'];spectra=[]
        assert np.allclose(np.diff(x),.4190191351053727,rtol=1e-8)
        for s in fits:
            shifted=x+s['centre_Hz']
            assert shifted.min()>=f.min() and shifted.max()<=f.max()
            spectra.append(np.interp(shifted,f,p[s['time_index']]-background(f,s['background_params'])))
        assert np.allclose(np.mean(spectra,0),aligned['measured_mean_psd_W_Hz'],rtol=1e-12,atol=0)
    # Independent finite-window integration: all eight slices, signed residuals,
    # DC core interpolated; no Lorentzian tail correction or amplitude fit.
    mean=p.mean(0);keep=np.abs(f)>=10
    clean=np.interp(f,f[keep],mean[keep])
    centre=np.mean([s['centre_Hz'] for s in prior[r['spectrum_run']]['slice_fits'] if s['accepted']])
    residual=clean-background(f,r['all8_background_params'])
    for width in [1500,2500]:
        sel=np.abs(f-centre)<=width
        r[f'direct_measured_all8_{width}_W']=float(np.trapz(residual[sel],f[sel]))
    print('DIRECT',r['spectrum_number'],'fit_pW',round(area/1e-12,2),'measured_2500_pW',round(r['direct_measured_all8_2500_W']/1e-12,2))
assert max_frequency_correction<.001
(RESULTS/'thermal_area_results.json').write_text(json.dumps(rows,indent=2))
fields=list(dict.fromkeys(k for r in rows for k,v in r.items() if not isinstance(v,(list,dict))))
with (RESULTS/'thermal_area_summary.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
print('VERIFIED: 26 thermal records, 208 stored slices, 170 included; native-grid shifted measured means, area units, complex-slope correction, no extrapolation.')
print('Maximum frequency-squared correction:',max_frequency_correction)
