"""Use square-root subtraction for both thermal and resolved driven-line areas."""
from pathlib import Path
import csv
import json

import numpy as np
from scipy.optimize import least_squares
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

from revise_square_root import BASE,OUT,read,dump,background,corrected,integration_weights,heading,finish

VREF=1.1444091796875e-6
GREF=100.


def lor(f,H,c,g):return H/(1+((np.asarray(f)-c)/g)**2)


def refit_broad(f,p,b,initial,fd):
    Q=corrected(p,b);centre=initial['centre_Hz'];gamma=initial['gamma_HWHM_Hz']
    use=(abs(f-centre)<max(1500.,5*gamma))&(abs(f-fd)>30.)
    x=f[use];y=Q[use]
    assert len(x)>20
    # Bin only the smooth broad-response fit, after excluding the narrow tone.
    stride=max(1,int(np.ceil(len(x)/400)));count=len(x)//stride*stride
    x=x[:count].reshape(-1,stride).mean(axis=1);y=y[:count].reshape(-1,stride).mean(axis=1)
    scale=max(float(y.max()),1e-30);width=max(gamma,20.)
    def residual(q):return lor(x,q[0],centre+q[1]*width,q[2]*width)-y/scale
    fit=least_squares(residual,[1.,0.,1.],bounds=([0.,-5.,5/width],[100.,5.,5000/width]),max_nfev=400)
    H=fit.x[0]*scale;c=centre+fit.x[1]*width;g=fit.x[2]*width
    return {'amplitude_W_Hz':float(H),'centre_Hz':float(c),'gamma_HWHM_Hz':float(g),
            'success':bool(fit.success),'fit_uses_square_root_subtracted_density':True,
            'new_raw_continuum':'(sqrt(B)+sqrt(L_broad))^2'}


def ruler(f,p,b,initial,fd,amplitude,halfwidth):
    fitted=refit_broad(f,p,b,initial,fd)
    L=lor(f,fitted['amplitude_W_Hz'],fitted['centre_Hz'],fitted['gamma_HWHM_Hz'])
    raw_continuum=(np.sqrt(b)+np.sqrt(L))**2
    tone=corrected(p,raw_continuum)
    mask=abs(f-fd)<=halfwidth
    assert mask.sum()>2
    D=float(integration_weights(f[mask])@tone[mask])
    detuning=fd-fitted['centre_Hz']
    U=D*(detuning**2+fitted['gamma_HWHM_Hz']**2)/(GREF**2*(amplitude/VREF)**2)
    assert np.isfinite(U) and U>0
    return {'tone_area_W':D,'ruler_W':float(U),'detuning_Hz':float(detuning),
            'integration_halfwidth_Hz':halfwidth,'broad_fit':fitted}


def october():
    root=BASE/'temperature_cd11';dest=OUT/'oct120'
    old_drive=read(root/'equipartition/drive_peak_calibration/driven_results.json')
    transfer=read(root/'equipartition/drive_peak_calibration/thermal_transferred_results.json')
    aligned={r['spectrum_run']:r for r in read(root/'aligned_spectra/aligned_report.json')}
    thermal={r['run_id']:r for r in read(dest/'results.json')['runs']}
    revised=[]
    for old in old_drive:
        eligible=[s for s in old.get('slices',[]) if s.get('eligible')]
        if old['status']!='calibration available' or not eligible:continue
        q=np.load(root/f"maps_cache/raw_map_{old['raw_run']}.npz");f=q['freq']
        p=q['voltage']**2/(50*aligned[old['spectrum_run']]['rbw_Hz'])
        width=20 if old['spectrum_number']==27 else 10
        blocks=[]
        for s in eligible:
            b=background(f,s)
            value=ruler(f,p[s['time_index']],b,s,s['tone_Hz'],old['drive_instr_V'],width)
            value['time_index']=s['time_index'];blocks.append(value)
        U=np.array([b['ruler_W'] for b in blocks])
        revised.append({'drive_number':old['spectrum_number'],'drive_run_id':old['spectrum_run'],
            'ruler_W':float(U.mean()),'ruler_SEM_W':float(U.std(ddof=1)/np.sqrt(len(U))) if len(U)>1 else None,
            'halfwidth_Hz':width,'blocks':blocks,'CB_factor_used':False})
    drive_by_number={r['drive_number']:r for r in revised};rows=[]
    for old in transfer:
        row={'run_id':old['spectrum_run'],'spectrum_number':old['spectrum_number'],
             'T_mK':old['T_spectrum_mK'],'ratio':None,'status':'No matched driven calibration',
             'review':old.get('review',False),'nominal_mK':old['nominal_mK']}
        if old['status']=='calibrated' and old['drive_number'] in drive_by_number:
            t=thermal[old['spectrum_run']];d=drive_by_number[old['drive_number']];A=t['area_W'];U=d['ruler_W']
            R=A/U;se=R*np.hypot((t['area_block_jackknife_SEM_W'] or 0)/A,(d['ruler_SEM_W'] or 0)/U)
            row.update(status='Square-root numerator and driven ruler',drive_number=d['drive_number'],
                area_W=A,ruler_W=U,ratio=R,ratio_SEM=float(se),integration_halfwidth_Hz=d['halfwidth_Hz'])
        rows.append(row)
    assert all(r['halfwidth_Hz']==(20 if r['drive_number']==27 else 10) for r in revised)
    result={'series':'oct120','thermal_runs':rows,'driven_rulers':revised,
            'both_numerator_and_denominator_use_square_root_subtraction':True,
            'CB_correction_used':False,'drive27_only_doubled_window_verified':True,
            'background_and_broad_response_are_added_in_amplitude_before_tone_subtraction':True}
    dump(dest/'drive_results.json',result);plot_drive('oct120','120 MHz: revised driven-peak calibration',rows)
    print('October driven rulers',len(revised),'thermal ratios',sum(r['ratio'] is not None for r in rows),flush=True)


def january():
    root=BASE/'temperature_cd11_160';dest=OUT/'jan160'
    thermal={r['run_id']:r for r in read(dest/'results.json')['runs']}
    native=read(root/'drive_audit/native_temperature_rulers.json')['runs']
    native=list(native.values()) if isinstance(native,dict) else native
    drive_audit={r['run_id']:r for r in read(root/'drive_audit/results.json')['results']}
    old_analysis={r['run_id']:r for r in read(root/'spectra/analysis_summary.json')}
    revised=[];rows=[]
    for old in native:
        rid=old['run_id'];record=old_analysis[rid];path=root/f'spectra/{rid}'
        q=np.load(path/'means.npz');f=q['f']*.5
        raw=np.load(path/'psd_saved.npy',mmap_mode='r')[record['undriven_frames']:]
        original=drive_audit[rid]['broad_fit'];b=background(f,original)
        fd=old['expected_drive_physical_Hz'];amp=old['nominal_drive_instrument_V']
        length=old['acquisition_frames_per_repetition'];blocks=[]
        for start in range(0,len(raw),length):
            p=np.asarray(raw[start:start+length],float).mean(axis=0)
            blocks.append(ruler(f,p,b,original,fd,amp,2.))
        U=np.array([b['ruler_W'] for b in blocks]);u=float(U.mean());usem=float(U.std(ddof=1)/np.sqrt(len(U))) if len(U)>1 else 0.
        t=thermal[rid];A=t['area_W'];R=A/u
        rows.append({'run_id':rid,'spectrum_number':record['spectrum_number'],'T_mK':record['T_mean_mK'],
            'ratio':R,'ratio_SEM':float(R*np.hypot((t['area_block_jackknife_SEM_W'] or 0)/A,usem/u)),
            'area_W':A,'ruler_W':u,'status':'Resolved native line, square-root numerator and ruler',
            'review':rid==2081,'drive_amplitude_V':amp,'nominal_mK':round(record['T_mean_mK']/10)*10})
        revised.append({'run_id':rid,'ruler_W':u,'ruler_SEM_W':usem,'blocks':blocks,
                        'native_frequency_bins':len(f),'native_tone_halfwidth_physical_Hz':2.})
    available={r['run_id'] for r in rows}
    for rid,t in thermal.items():
        if rid in available:continue
        r=old_analysis[rid]
        rows.append({'run_id':rid,'spectrum_number':r['spectrum_number'],'T_mK':r['T_mean_mK'],
                     'ratio':None,'ratio_SEM':None,'review':False,
                     'status':'No resolved native drive line: old scalar-only ratio superseded; exact square-root ruler unavailable'})
    result={'series':'jan160','thermal_runs':rows,'driven_rulers':revised,
            'both_numerator_and_denominator_use_square_root_subtraction':True,'CB_correction_used':False,
            'legacy_scalar_ratios_are_not_reused':True,
            'legacy_reason':'A saved power-difference maximum is not a resolved tone and continuum amplitude pair; exact square-root subtraction cannot be reconstructed from it.'}
    dump(dest/'drive_results.json',result);plot_drive('jan160','160 MHz: revised native driven-peak calibration',rows)
    print('January native driven rulers',len(revised),'legacy ratios explicitly superseded',len(rows)-len(revised),flush=True)


def plot_drive(spec,title,rows):
    destination=OUT/spec/f'CD11_D7_C1_{spec}_square_root_drive_calibration.pdf'
    with PdfPages(destination) as pdf:
        fig=heading(title,'Square-root subtraction in the thermal numerator and resolved narrow-drive denominator | no CB factor')
        axes=fig.subplots(1,2);fig.subplots_adjust(left=.10,right=.96,bottom=.25,top=.80,wspace=.30)
        valid=[r for r in rows if r['ratio'] is not None]
        if spec=='oct120':valid=[r for r in valid if r.get('nominal_mK')!=700]
        else:valid=[r for r in valid if r['run_id'] not in {1969,1984,1986,2081}]
        if spec=='jan160':
            for r in valid:
                axes[0].errorbar(r['T_mK'],r['ratio'],yerr=r['ratio_SEM'],fmt='o',capsize=3,label=f"#{r['spectrum_number']} / run {r['run_id']}")
            axes[0].set_yscale('log')
        else:
            for r in valid:
                axes[0].errorbar(r['T_mK'],r['ratio'],yerr=r['ratio_SEM'],fmt='o',capsize=2,color='.65' if r['review'] else '#24658b',ms=4)
        axes[0].set(xlim=(0,None),xlabel='MC plate temperature (mK)',ylabel='Thermal area / driven ruler',title='All available recalculated ratios')
        axes[0].grid(alpha=.18)
        if spec=='jan160':axes[0].legend(fontsize=6.5)
        else:axes[0].set_ylim(bottom=0)
        rel=np.linspace(-1000,1000,1201)
        for r in valid:
            if spec=='oct120' and (r['review'] or r.get('nominal_mK')==700):continue
            q=np.load(OUT/spec/f"run_{r['run_id']}.npz")
            x=q['frequency_relative_Hz'];y=q['square_root_subtracted']/r['ruler_W']
            y=np.interp(rel,x,y,left=np.nan,right=np.nan)
            axes[1].plot(rel,y,lw=.8,alpha=.7,label=f"{r['T_mK']:.0f} mK / {r['run_id']}")
        axes[1].set(xlabel='Frequency relative to cached mechanical peak (Hz)',ylabel='Subtracted PSD / driven ruler (1/Hz)',
                    ylim=(0,None),title='Revised measured spectra in ruler units')
        axes[1].grid(alpha=.18);axes[1].legend(fontsize=5.7,ncol=2)
        fig.text(.065,.17,r'$U=\langle D_i[(f_d-f_{0,i})^2+\gamma_i^2]\rangle/[\gamma_{ref}^2(V_d/V_{ref})^2],\qquad R=A_{\sqrt{\ }}/U$',fontsize=13)
        fig.text(.065,.12,'The broad response is refitted after square-root background subtraction; each repetition receives its own detuning/width correction.',fontsize=8.8)
        fig.text(.065,.087,'October: the wider +/-20 Hz window applies only to drive #27; every other drive retains +/-10 Hz. Previously flagged thermal records remain flagged.' if spec=='oct120' else 'January: only four resolved native lines permit exact recalculation. Scalar-only legacy ratios are not carried forward as corrected calibrations.',fontsize=8.6)
        fig.text(.065,.054,'Relative ruler units retain gamma_ref=100 Hz and V_ref=1.144409 uV. Neither the drive force nor absolute mode temperature is independently calibrated.',fontsize=8.5)
        finish(pdf,fig,spec,3)
    fields=sorted(set().union(*(set(r) for r in rows)))
    with (OUT/spec/'drive_areas.csv').open('w',newline='',encoding='utf-8') as file:
        writer=csv.DictWriter(file,fieldnames=fields);writer.writeheader();writer.writerows(rows)


if __name__=='__main__':
    october();january()
