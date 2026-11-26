import csv
import json
import numpy as np
from ringupdown_analysis import OUT, exp_fit


def summarize():
    rows=json.loads((OUT/'results.json').read_text())
    groups=[]
    for label,ids in [('50 mK filtered',range(2785,2791)),('50 mK',range(2791,2793)),
                      ('100 mK',range(2826,2830)),('400 mK',range(2872,2877)),
                      ('700 mK first',range(2902,2905)),('700 mK repeat',range(2918,2921))]:
        rr=[r for r in rows if r['run'] in ids];r0=rr[0]
        arrays=[dict(np.load(OUT/f"processed_{r['run']}.npz")) for r in rr]
        lag=arrays[0]['lag']
        d=dict(label=label,runs=[r['run'] for r in rr],N=len(rr),T_mK=float(np.mean([r['T_mK'] for r in rr])),
               gate_V=r0['gate_V'],resolved=not r0['filtered'] and not r0['PSD']['flags'])
        for name in ['PSD','field','energy','ringdown']:
            vv=np.array([r[name]['gamma_Hz'] for r in rr])
            d[name]=dict(gamma_Hz=float(vv.mean()),SD_Hz=float(vv.std(ddof=1)),SEM_Hz=float(vv.std(ddof=1)/np.sqrt(len(vv))),
                         individual=vv.tolist(),all_flagged=all(r[name]['flags'] for r in rr),
                         any_flagged=any(r[name]['flags'] for r in rr))
            d[name]['Q']=121895000/(2*float(vv.mean()))
        d['refs']=r0['ref_spectra']
        v=np.array([v['gamma_Hz'] for v in d['refs']]);d['spectrum_gamma_Hz']=float(v.mean())
        pooled={'lag':lag,'g1':np.mean([a['g1'] for a in arrays],axis=0),
                'g1_abs':np.mean([abs(a['g1']) for a in arrays],axis=0)}
        for name in ['EE','EXX','EYY','gaussian']:
            pooled[name]=np.mean([a[name] for a in arrays],axis=0)
            pooled[name+'_SEM']=np.std([a[name] for a in arrays],axis=0,ddof=1)/np.sqrt(len(rr))
        d['pooled_field']=exp_fit(lag,pooled['g1_abs'])
        d['pooled_energy']=exp_fit(lag,pooled['EE'],energy=True)
        if d['resolved']:
            for sigma in [600,1800]:
                key='energy_'+str(sigma);gg='gaussian_'+str(sigma)
                pooled[key]=np.mean([a[key] for a in arrays],axis=0)
                pooled[key+'_SEM']=np.std([a[key] for a in arrays],axis=0,ddof=1)/np.sqrt(len(rr))
                pooled[gg]=np.mean([a[gg] for a in arrays],axis=0)
                fit=exp_fit(lag,pooled[key],start=3/(2*np.pi*sigma),energy=True)
                v=np.array([r['band_energy'][str(sigma)]['raw_fit']['gamma_Hz'] for r in rr])
                d['band_'+str(sigma)]=dict(pooled_fit=fit,gamma_Hz=float(v.mean()),SD_Hz=float(v.std(ddof=1)),
                    SEM_Hz=float(v.std(ddof=1)/np.sqrt(len(v))),Q=121895000/(2*float(v.mean())),individual=v.tolist(),
                    any_flagged=any(r['band_energy'][str(sigma)]['raw_fit']['flags'] for r in rr))
        np.savez_compressed(OUT/('group_'+str(rr[0]['run'])+'.npz'),**pooled)
        groups.append(d)
        print(label,'PSD',d['PSD'],'FIELD',d['field'],'ENERGY',d.get('band_600'),d.get('band_1800'),
              'RING',d['ringdown'],'pooled_energy',d['pooled_energy'],flush=True)
    (OUT/'summary.json').write_text(json.dumps(groups,indent=2))
    records=[]
    for r in rows:
        row={k:r[k] for k in ['run','T_mK','gate_V','sampling_Hz','filtered','off_samples','energy_zero_lag']}
        row['reference_spectrum_numbers']=';'.join(str(s['number']) for s in r['ref_spectra'])
        for name in ['PSD','field','energy','ringdown']:
            fit=r[name];row[name+'_gamma_Hz']=fit['gamma_Hz'];row[name+'_Q']=121895000/(2*fit['gamma_Hz'])
            row[name+'_tau_ms']=fit.get('tau_ms');row[name+'_flags']=';'.join(fit['flags'])
        for sigma in ['600','1800']:
            fit=r.get('band_energy',{}).get(sigma,{}).get('raw_fit',{})
            row['energy_sigma'+sigma+'_gamma_Hz']=fit.get('gamma_Hz');row['energy_sigma'+sigma+'_flags']=';'.join(fit.get('flags',[]))
        for j,fit in enumerate(r['ringup']):
            row[f'ringup_{j+1}_tau_ms']=fit['tau_ms'];row[f'ringup_{j+1}_gamma_Hz']=fit['gamma_Hz']
            row[f'ringup_{j+1}_flags']=';'.join(fit['flags'])
        records.append(row)
    with (OUT/'decay_rates.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
    return groups


if __name__=='__main__':summarize()
