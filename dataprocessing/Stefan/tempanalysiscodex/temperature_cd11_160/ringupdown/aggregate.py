import json
from pathlib import Path
import numpy as np
from analyse import psd_fit, exp_fit, gaussian_field_fit

HERE=Path(__file__).resolve().parent
RUNS=list(range(1978,1984))


def main():
    files=[np.load(HERE/f'processed_{rid}.npz') for rid in RUNS]
    lag=files[0]['lag']
    f=files[0]['f']
    arrays={}
    for key in ('PSD','g1','EE','gaussian','EXX','EYY','connected_energy',
                'EE_600','gaussian_600','connected_energy_600','g1_600',
                'EE_1800','gaussian_1800','connected_energy_1800','g1_1800'):
        stacked=np.array([a[key] for a in files])
        arrays[key]=stacked.mean(axis=0)
        arrays[key+'_SD']=stacked.std(axis=0,ddof=1)
    pooled={}
    pooled['PSD']=psd_fit(f,arrays['PSD'])
    pooled['field']=exp_fit(lag,abs(arrays['g1']),start=.0003)
    pooled['field_gaussian_shape']=gaussian_field_fit(lag,arrays['g1'])
    pooled['energy']={}
    for sigma in (None,600,1800):
        name='broadband' if sigma is None else str(sigma)
        key='EE' if sigma is None else f'EE_{sigma}'
        start=.0003 if sigma is None else max(.0003,3/(2*np.pi*sigma))
        fit=exp_fit(lag,arrays[key],start=start,energy=True)
        windows=[exp_fit(lag,arrays[key],start=start,end=end,energy=True) for end in (.008,.020)]
        leave_one=[]
        for i in range(len(files)):
            average=np.mean([a[key] for k,a in enumerate(files) if k!=i],axis=0)
            leave_one.append(exp_fit(lag,average,start=start,energy=True)['gamma_Hz'])
        pooled['energy'][name]=dict(primary=fit,window_checks=windows,
            leave_one_out_gamma_range_Hz=[float(min(leave_one)),float(max(leave_one))],
            leave_one_out_gamma_Hz=leave_one)
    arrays.update(lag=lag,f=f)
    np.savez_compressed(HERE/'pooled_curves.npz',**arrays)
    (HERE/'pooled_results.json').write_text(json.dumps(pooled,indent=2))
    print(json.dumps(pooled,indent=2))


if __name__=='__main__':main()
