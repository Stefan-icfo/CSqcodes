import json
import numpy as np
from scipy.optimize import least_squares
from ringupdown_analysis import OUT, exp_fit, acf


def main():
    rows=json.loads((OUT/'results.json').read_text());groups=json.loads((OUT/'summary.json').read_text())
    audit=[]
    for r in rows:
        if r['filtered'] or r['PSD']['flags']:continue
        a=dict(np.load(OUT/f"processed_{r['run']}.npz"))
        t=a['lag']*1000;y=abs(a['g1']);keep=(t>=.3)&(t<=12)
        def model(q):return q[0]*np.exp(-.5*(t[keep]/q[1])**2)+q[2]
        fit=least_squares(lambda q:model(q)-y[keep],[.2,1,.01],bounds=([0,.03,-.1],[2,20,.5]))
        q=fit.x;rss=sum(fit.fun**2)
        ep=r['field'];er=ep['amplitude']*np.exp(-t[keep]/ep['tau_ms'])+ep['offset']-y[keep]
        r['field_gaussian']=dict(amplitude=float(q[0]),tau_ms=float(q[1]),offset=float(q[2]),
           equivalent_PSD_HWHM_Hz=float(np.sqrt(2*np.log(2))*1000/(2*np.pi*q[1])),
           Gaussian_over_exponential_RSS=float(rss/sum(er**2)))
        print('FIELD_SHAPE',r['run'],r['field_gaussian'])
        with np.load(OUT/f"raw_{r['run']}.npz") as raw:
            i,j=json.loads((OUT/'inventory.json').read_text())[next(k for k,rr in enumerate(rows) if rr['run']==r['run'])]['blocks'][1]
            z=raw['x'][i:j]+1j*raw['y'][i:j];z=z[int(.05*r['sampling_Hz']):int(.95*r['sampling_Hz'])]
        c=acf(z-z.mean(),20)
        direct=np.array([np.mean((z-z.mean())[:len(z)-k].conj()*(z-z.mean())[k:]) for k in range(20)])
        assert np.max(abs(c-direct))<1e-12*np.mean(abs(z-z.mean())**2)
        e=abs(z)**2;ee=acf(e,20).real
        assert np.isclose(ee[0],np.mean(e**2),rtol=1e-12)
        assert abs(np.trapz(a['PSD'],a['f'])/np.var(z)-1)<.15
        audit.append(dict(run=r['run'],FFT_ACF_matches_direct=True,raw_E_zero_lag_verified=True,
                          PSD_integral_over_variance=float(np.trapz(a['PSD'],a['f'])/np.var(z))))
    (OUT/'results.json').write_text(json.dumps(rows,indent=2))
    for g in groups:
        if not g['resolved']:continue
        a=dict(np.load(OUT/f"group_{g['runs'][0]}.npz"));g['energy_window_check']={}
        for sigma in [600,1800]:
            start=3/(2*np.pi*sigma)
            g['energy_window_check'][str(sigma)]=[exp_fit(a['lag'],a['energy_'+str(sigma)],start=start,end=end,energy=True)
                                                 for end in [.008,.012,.020]]
        print('WINDOWS',g['label'],{k:[round(f['gamma_Hz'],1) for f in fs] for k,fs in g['energy_window_check'].items()})
    (OUT/'summary.json').write_text(json.dumps(groups,indent=2))
    (OUT/'numerical_checks.json').write_text(json.dumps(audit,indent=2))


if __name__=='__main__':main()
