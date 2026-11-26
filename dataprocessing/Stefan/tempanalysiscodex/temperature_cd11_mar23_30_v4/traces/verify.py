"""Independent tests of correlation orientation, normalization and rate units."""
import json
from pathlib import Path
import numpy as np
from scipy.signal import lfilter
from analyse import correlation, statistics, fit_decay


def run():
    rng=np.random.default_rng(78120)
    a=rng.normal(size=47)+1j*rng.normal(size=47)
    b=rng.normal(size=47)+1j*rng.normal(size=47)
    direct=np.array([np.mean(np.conj(a[:len(a)-i])*b[i:]) for i in range(12)])
    error=float(np.max(abs(correlation(a,11,b)-direct)))
    fs=27470.;gamma=100.;carrier=570.
    rho=np.exp((-2*np.pi*gamma+2j*np.pi*carrier)/fs)
    segments=[]
    for i in range(40):
        noise=(rng.normal(size=36000)+1j*rng.normal(size=36000))*np.sqrt((1-abs(rho)**2)/2)
        z=lfilter([1.],[1.,-rho],noise)[4000:]
        segments.append(z)
    s=statistics(segments,fs)
    field=fit_decay(s['tau_s'],abs(s['field_acf']),2*np.pi,.00015,.012)
    energy=fit_decay(s['tau_s'],s['energy_raw_normalized']-s['energy_baseline_from_burst_means'],
                     4*np.pi,.00015,.012)
    exact_zero=float(np.mean([np.mean(abs(z)**4) for z in segments])/np.mean([np.mean(abs(z)**2) for z in segments])**2)
    changed=statistics([z+(1.2+.7j) for z in segments],fs)
    result=dict(status='passed' if error<1e-12 and abs(s['energy_zero_ratio']-exact_zero)<1e-12
                and abs(field['gamma_equivalent_Hz']/gamma-1)<.12 and abs(energy['gamma_equivalent_Hz']/gamma-1)<.18
                else 'failed',
                FFT_complex_cross_correlation_max_absolute_error=error,
                raw_energy_zero_ratio=s['energy_zero_ratio'],independent_raw_energy_zero_ratio=exact_zero,
                synthetic_gamma_HWHM_Hz=gamma,field_fit_gamma_Hz=field['gamma_equivalent_Hz'],
                energy_fit_gamma_Hz=energy['gamma_equivalent_Hz'],
                raw_energy_Isserlis_RMS_error=float(np.sqrt(np.mean((s['energy_raw_normalized']-s['energy_Isserlis_reference'])**2))),
                displaced_raw_energy_zero_ratio=changed['energy_zero_ratio'],
                displaced_Isserlis_RMS_error=float(np.sqrt(np.mean((changed['energy_raw_normalized']-changed['energy_Isserlis_reference'])**2))),
                note='Synthetic rate checks use true zero-mean complex OU motion, not empirical/asymmetric or filtered measurements.')
    Path(__file__).with_name('verification.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps(result,indent=2))
    assert result['status']=='passed'


if __name__=='__main__':run()
