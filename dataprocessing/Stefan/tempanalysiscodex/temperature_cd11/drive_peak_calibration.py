"""Driven-tone amplitude ruler for CD11_D7_C1; uses cached native spectra.

Primary thermal powers/background convention are left as previously analysed.
Drive line is integrated in native bins, with broad Lorentzian + noise removed.
Constant-force ruler includes detuning and damping, without any CB-slope factor.
"""
import csv
import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_dilation, median_filter
from scipy.optimize import least_squares
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

import plot_temperature_scaled_areas as v
from analyze_equipartition import background, bg_fit, bins
from align_spectra import lorentzian

HERE=Path(__file__).resolve().parent
DEST=HERE/'equipartition'/'drive_peak_calibration'
PLOTS=v.OUT/'drive_peak_calibration'
PDF=v.PDF.parent/'temp analysis 120M'/'CD11_D7_C1_driven_peak_calibration_with_thermal_fits.pdf'
DETAILS={r['run_id']:r for r in json.loads((HERE/'run_details.json').read_text())}
ALIGNED=json.loads((HERE/'aligned_spectra'/'aligned_report.json').read_text())
AUDIT=json.loads((HERE/'readout_snapshot_audit.json').read_text())
VREF=1.144409225162235e-6
GAMMA_REF=100.  # raw-axis Hz; sets only the arbitrary units of the ruler
REVIEW={17,18,19,20}
PRIMARY_DRIVE_HALFWIDTHS={27:20}  # saved-axis Hz; 10 Hz for all other drives
OMITTED_PRESENTATION_TEMPERATURES={700}


def presentation_records(rows):
    return [r for r in rows if r['nominal_mK'] not in OMITTED_PRESENTATION_TEMPERATURES]


def drive_halfwidth(number):
    return PRIMARY_DRIVE_HALFWIDTHS.get(number,10)


def adopt_drive27_window():
    """Promote the verified window test, preserving the previous source files."""
    trial=DEST/'window_test_27'
    archive=DEST/'before_drive27_window20'
    verified=json.loads((trial/'verification.json').read_text())
    driven=json.loads((trial/'driven_results.json').read_text())
    thermal=json.loads((trial/'thermal_transferred_results.json').read_text())
    assert verified['native_integrals_reproduce_cached_5_10_20_Hz_windows']
    assert verified['only_drive27_modified']
    archive.mkdir(exist_ok=True)
    for name in ['driven_results.json','thermal_transferred_results.json']:
        original=DEST/name
        archived=archive/name
        if not archived.exists():
            checksum=hashlib.sha256(original.read_bytes()).hexdigest()
            assert checksum==verified['baseline_source_sha256'][str(original)]
            shutil.copy2(original,archived)
    previous_driven=json.loads((archive/'driven_results.json').read_text())
    previous_thermal=json.loads((archive/'thermal_transferred_results.json').read_text())
    assert all(a==b for a,b in zip(previous_driven,driven) if a['spectrum_number']!=27)
    assert all(a==b for a,b in zip(previous_thermal,thermal) if a['spectrum_number'] not in range(1,7))
    for name in ['temperature_summary.json','thermal_drive_calibrated_areas.csv']:
        if (DEST/name).exists() and not (archive/name).exists():
            shutil.copy2(DEST/name,archive/name)
    old_pdf=PDF.parent/'old'/PDF.with_name(PDF.stem+'_before_drive27_window20.pdf').name
    if PDF.exists() and not old_pdf.exists():
        old_pdf.parent.mkdir(exist_ok=True)
        shutil.copy2(PDF,old_pdf)
    for name,data in [('driven_results.json',driven),('thermal_transferred_results.json',thermal)]:
        (DEST/name).write_text(json.dumps(data,indent=2))
    fields=['spectrum_number','T_spectrum_mK','status','review','drive_number','gap_minutes',
            'delta_gate_uV','ratio','detuning_only_ratio','cb_scaled_pW','number_matching_drives']
    with (DEST/'thermal_drive_calibrated_areas.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore')
        writer.writeheader();writer.writerows(thermal)
    (DEST/'drive27_window_adoption.json').write_text(json.dumps(dict(
        adopted_halfwidth_saved_Hz=20,spectrum_number=27,run_id=2770,
        thermal_spectra_updated=list(range(1,7)),previous_results=str(archive),
        previous_pdf=str(old_pdf),test_summary=json.loads((trial/'summary.json').read_text())),indent=2))
    print('Adopted verified +/-20 Hz drive window for #27; previous full memo:',old_pdf,flush=True)
    return driven,thermal


def refit_broad(f,p,old,tau,fd):
    a0,c0,g0=(old[k] for k in ['amplitude_W_Hz','centre_Hz','gamma_HWHM_Hz'])
    line=lambda xx:lorentzian(xx,a0,c0,g0,0)
    bp,_,x,y=bg_fit(f,p,[c0],g0,line,tau)
    mask=(np.abs(x-c0)<max(1200,4*g0))&(np.abs(x)>25)&(np.abs(x-fd)>30)
    local=median_filter(y,11)
    mask &= ~binary_dilation((y>5*local)&(y>5*np.median(y)),iterations=1)
    assert mask.sum()>20
    scale=max(a0,1e-17)
    bg=background(x,bp)
    weights=np.maximum((line(x[mask])+bg[mask])/scale,.2)
    def residual(q):
        return (lorentzian(x[mask],q[0],q[1],q[2],0)-(y[mask]-bg[mask])/scale)/weights
    fit=least_squares(residual,[a0/scale,c0,g0],bounds=([0,c0-400,10],[100,c0+400,1500]),
                      x_scale=[1,100,200],max_nfev=800)
    a,c,g=fit.x;a*=scale
    bp,_,x,y=bg_fit(f,p,[c],g,lambda xx:lorentzian(xx,a,c,g,0),tau)
    bg=background(x,bp)
    weights=np.maximum((lorentzian(x[mask],a,c,g,0)+bg[mask])/scale,.2)
    fit=least_squares(residual,[a/scale,c,g],bounds=([0,c0-400,10],[100,c0+400,1500]),
                      x_scale=[1,100,200],max_nfev=800)
    a,c,g=fit.x;a*=scale
    flags=[]
    if not fit.success:flags.append('solver not converged')
    if g<10.2 or g>1498:flags.append('linewidth boundary')
    if abs(c-c0)>398:flags.append('centre boundary')
    return dict(time_index=old['time_index'],amplitude_W_Hz=float(a),centre_Hz=float(c),
                gamma_HWHM_Hz=float(g),area_W=float(np.pi*a*g),background_params=bp,flags=flags)


def analyse():
    DEST.mkdir(exist_ok=True);PLOTS.mkdir(parents=True,exist_ok=True)
    rows=[]
    for r in ALIGNED:
        if r['kind']!='Driven':continue
        md=DETAILS[r['spectrum_run']]['metadata']
        experiment=DETAILS[r['spectrum_run']]['experiment']
        attenuation=20. if '20db_att' in experiment.lower() else 0.
        amp=md['gateampatinstr']*10**(-attenuation/20)
        # Observed tone offsets in #41/42/49 demonstrate the saved-axis factor 2.
        expected=2*(md['center_freq']-md['probe_freq']-md['rlc_freq'])
        primary=np.isclose(amp,VREF,rtol=1e-5) and attenuation==0
        base={k:r[k] for k in ['spectrum_number','spectrum_run','raw_run','kind','T_spectrum_mK',
              'snapshot_ch06_V','accepted_time_slices','conductance_run']}
        base.update(start_utc_s=md['run_timestamp'],experiment=experiment,drive_instr_V=md['gateampatinstr'],
                    attenuation_from_name_dB=attenuation,drive_relative_to_reference=float(amp/VREF),
                    equal_drive_primary=bool(primary),expected_tone_raw_Hz=float(expected),
                    nominal_mK=min(v.COLORS,key=lambda t:abs(t-r['T_spectrum_mK'])),
                    integration_halfwidth_saved_Hz=drive_halfwidth(r['spectrum_number']),slices=[])
        good=[s for s in r['slice_fits'] if s['accepted']]
        if not good:
            base['status']='no resolved broad mechanical response';rows.append(base);continue
        settings=AUDIT[str(r['spectrum_run'])]
        tau=next(val for key,val in settings.items() if 'demods3' in key and key.endswith('/timeconstant'))
        with np.load(HERE/'maps_cache'/f"raw_map_{r['raw_run']}.npz") as z:
            f=z['freq'];p=z['voltage']**2/(50*r['rbw_Hz'])
        assert p.shape==(8,32767)
        df=float(np.median(np.diff(f)))
        peak_search=np.abs(f-expected)<4
        assert peak_search.any()
        for old in good:
            pp=p[old['time_index']]
            fd=float(f[np.flatnonzero(peak_search)[np.argmax(pp[peak_search])]])
            fit=refit_broad(f,pp,old,tau,expected)
            baseline=background(f,fit['background_params'])+lorentzian(f,fit['amplitude_W_Hz'],fit['centre_Hz'],fit['gamma_HWHM_Hz'],0)
            tone_areas={str(w):float(np.sum((pp-baseline)[np.abs(f-fd)<=w])*df) for w in [5,10,20]}
            ix=int(np.argmin(abs(f-fd)));contrast=float(pp[ix]/baseline[ix])
            delta=fd-fit['centre_Hz'];gamma=fit['gamma_HWHM_Hz']
            detuning_factor=1+(delta/gamma)**2
            D=tone_areas[str(drive_halfwidth(r['spectrum_number']))]
            ruler=D*(delta**2+gamma**2)/GAMMA_REF**2/(amp/VREF)**2
            detonly=D*detuning_factor/(amp/VREF)**2
            reasons=list(fit['flags'])
            if D<=0:reasons.append('nonpositive integrated drive excess')
            if contrast<5:reasons.append('drive peak not resolved at expected frequency')
            fit.update(tone_Hz=fd,tone_area_W=D,tone_area_windows_W=tone_areas,
                       integration_halfwidth_saved_Hz=drive_halfwidth(r['spectrum_number']),
                       tone_peak_over_baseline=contrast,detuning_Hz=float(delta),
                       detuning_in_HWHM=float(delta/gamma),detuning_factor=float(detuning_factor),
                       constant_force_ruler_W=float(ruler),detuning_only_ruler_W=float(detonly),
                       eligible=not reasons,reason='; '.join(reasons) or 'resolved drive and broad response')
            if ruler>0:
                fit['same_spectrum_ratio']=float(fit['area_W']/ruler)
                fit['same_spectrum_detuning_only_ratio']=float(fit['area_W']/detonly)
            base['slices'].append(fit)
        selected=[s for s in base['slices'] if s['eligible']]
        base['calibration_slices']=len(selected)
        base['status']='calibration available' if selected else 'no usable calibration slices'
        if selected:
            ruler=np.array([s['constant_force_ruler_W'] for s in selected])
            ratios=np.array([s['same_spectrum_ratio'] for s in selected])
            base.update(ruler_W=float(ruler.mean()),ruler_SD_W=float(ruler.std(ddof=1)) if len(ruler)>1 else 0.,
                        ruler_detuning_only_W=float(np.mean([s['detuning_only_ruler_W'] for s in selected])),
                        same_spectrum_ratio=float(ratios.mean()),same_spectrum_ratio_SD=float(ratios.std(ddof=1)) if len(ratios)>1 else 0.,
                        broad_area_W=float(np.mean([s['area_W'] for s in selected])),
                        mean_detuning_factor=float(np.mean([s['detuning_factor'] for s in selected])),
                        mean_gamma_Hz=float(np.mean([s['gamma_HWHM_Hz'] for s in selected])),
                        mean_tone_area_W=float(np.mean([s['tone_area_W'] for s in selected])),
                        max_abs_detuning_HWHM=float(max(abs(s['detuning_in_HWHM']) for s in selected)))
        rows.append(base)
        print('DRIVE',r['spectrum_number'],round(r['T_spectrum_mK'],2),'amp/ref',round(amp/VREF,3),
              'slices',len(selected),'of',len(good),'ruler pW',round(base.get('ruler_W',0)/1e-12,3),
              'A/ruler',round(base.get('same_spectrum_ratio',0),3),flush=True)
    (DEST/'driven_results.json').write_text(json.dumps(rows,indent=2))
    # Transfer only within the same temperature step and gate setting.
    candidates=[r for r in rows if r['equal_drive_primary'] and r['status']=='calibration available']
    thermal=[]
    for r in v.rows:
        out={k:r[k] for k in ['spectrum_number','spectrum_run','T_spectrum_mK','nominal_mK',
              'snapshot_ch06_V','status']}
        out['review']=r['spectrum_number'] in REVIEW
        if r['status']!='analysed':thermal.append(out);continue
        md=DETAILS[r['spectrum_run']]['metadata'];time=md['run_timestamp']
        match=[c for c in candidates if abs(c['snapshot_ch06_V']-r['snapshot_ch06_V'])<=5e-6
               and abs(c['T_spectrum_mK']-r['T_spectrum_mK'])<=max(1,.01*r['T_spectrum_mK'])
               and abs(c['start_utc_s']-time)<3600]
        if not match:
            out['status']='no same-gate same-temperature drive ruler';thermal.append(out);continue
        closest=min(match,key=lambda c:abs(c['start_utc_s']-time))
        D=closest['ruler_W'];ratio=r['area_W']/D
        rr=np.array([s['constant_force_ruler_W'] for s in closest['slices'] if s['eligible']])
        window_ratios=[]
        for w in ['5','20']:
            dw=np.mean([s['tone_area_windows_W'][w]*(s['detuning_Hz']**2+s['gamma_HWHM_Hz']**2)/GAMMA_REF**2
                        for s in closest['slices'] if s['eligible']])
            if dw>0:window_ratios.append(float(r['area_W']/dw))
        out.update(status='calibrated',drive_number=closest['spectrum_number'],drive_run=closest['spectrum_run'],
                   integration_halfwidth_saved_Hz=drive_halfwidth(closest['spectrum_number']),
                   gap_minutes=float((closest['start_utc_s']-time)/60),
                   delta_gate_uV=float((closest['snapshot_ch06_V']-r['snapshot_ch06_V'])*1e6),
                   delta_T_mK=float(closest['T_spectrum_mK']-r['T_spectrum_mK']),area_W=r['area_W'],
                   ruler_W=D,ratio=float(ratio),detuning_only_ratio=float(r['area_W']/closest['ruler_detuning_only_W']),
                   thermal_slice_SD_ratio=float(r['area_slice_SD_W']/D),
                   ruler_slice_SD_ratio=float(ratio*closest['ruler_SD_W']/D),
                   alternate_drive_ratio_range=[float(r['area_W']/max(c['ruler_W'] for c in match)),
                                                float(r['area_W']/min(c['ruler_W'] for c in match))],
                   integration_window_ratio_range=window_ratios,cb_scaled_pW=r['scaled_pW'],
                   number_matching_drives=len(match))
        thermal.append(out)
        print('THERMAL',r['spectrum_number'],'->',closest['spectrum_number'],
              'gap min',round(out['gap_minutes'],2),'ratio',round(ratio,3),'matches',len(match),flush=True)
    (DEST/'thermal_transferred_results.json').write_text(json.dumps(thermal,indent=2))
    fields=['spectrum_number','T_spectrum_mK','status','review','drive_number','gap_minutes',
            'delta_gate_uV','ratio','detuning_only_ratio','cb_scaled_pW','number_matching_drives']
    with (DEST/'thermal_drive_calibrated_areas.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(thermal)
    return rows,thermal


def page_footer(fig,page,lines):
    for i,line in enumerate(lines):fig.text(.075,.135-.027*i,line,fontsize=8.5)
    fig.text(.075,.023,'CD11_D7_C1 | 16-17 October 2024 | driven-peak calibration | separate exploratory memo',fontsize=8,color='0.4')
    fig.text(.96,.023,str(page),ha='right',fontsize=8,color='0.4')


def reference(thermal,key):
    return float(np.mean([r[key]/r['T_spectrum_mK'] for r in thermal
                          if r['status']=='calibrated' and r['spectrum_number'] in [9,10,11]]))


def temperature_page(driven,thermal):
    good=[r for r in thermal if r['status']=='calibrated']
    anchor=reference(thermal,'ratio')
    fig,ax=plt.subplots(figsize=(13.5,8.5))
    fig.subplots_adjust(left=.095,right=.96,top=.81,bottom=.235)
    v.header(fig,'Using the narrow driven peak as the amplitude ruler',
             'Drive window: +/-20 saved-axis Hz for #27, +/-10 Hz otherwise; same-temperature, same-gate calibration; no CB-slope division.')
    for r in good:
        t=r['T_spectrum_mK'];y=r['ratio'];color=v.COLORS[r['nominal_mK']]
        sigma=np.hypot(r['thermal_slice_SD_ratio'],r['ruler_slice_SD_ratio'])
        ax.errorbar(t,y,yerr=sigma,fmt='D' if r['review'] else 'o',
                    color=color,mfc='none' if r['review'] else color,ms=6,lw=.8,capsize=2)
    tt=np.linspace(0,450,250);ax.plot(tt,anchor*tt,'--',color='0.4',lw=1.3)
    ax.set_xlim(0,450);ax.set_ylim(bottom=0);ax.grid(alpha=.18)
    ax.set_xlabel('Measured MC plate temperature (mK)')
    ax.set_ylabel('Drive-calibrated mechanical area R (relative units)')
    for nums,offset in [([12,13],(8,8)),([14],(8,8)),([15,16],(8,8))]:
        group=[r for r in good if r['spectrum_number'] in nums]
        label='#'+str(nums[0])+('-'+str(nums[-1]) if len(nums)>1 else '')
        ax.annotate(label,(np.mean([r['T_spectrum_mK'] for r in group]),
                          np.mean([r['ratio'] for r in group])),xytext=offset,
                    textcoords='offset points',fontsize=9,
                    arrowprops=dict(arrowstyle='-',lw=.5,color='0.5'))
    inset=ax.inset_axes([.60,.55,.36,.40])
    for r in good:
        if r['T_spectrum_mK']>130:continue
        inset.plot(r['T_spectrum_mK'],r['ratio'],'o',color=v.COLORS[r['nominal_mK']],ms=4)
    tt=np.linspace(0,125,100);inset.plot(tt,anchor*tt,'--',color='0.4',lw=1)
    inset.set_xlim(0,125);inset.set_ylim(bottom=0);inset.grid(alpha=.15)
    inset.set_title('Low-temperature detail',fontsize=10);inset.tick_params(labelsize=8)
    for nums,offset in [([1,2],(7,-12)),([3,4,5,6],(7,5)),([7],(7,-8)),
                        ([8],(-22,8)),([9,10,11],(-47,-16)),([25,26],(-48,10))]:
        group=[r for r in good if r['spectrum_number'] in nums]
        label='#'+str(nums[0])+('-'+str(nums[-1]) if len(nums)>1 else '')
        inset.annotate(label,(np.mean([r['T_spectrum_mK'] for r in group]),
                             np.mean([r['ratio'] for r in group])),xytext=offset,
                       textcoords='offset points',fontsize=8)
    page_footer(fig,1,[
        r'$R=A_{\rm thermal}/D_{\rm ruler}$; $D_{\rm ruler}=\langle D_i(\Delta_i^2+\gamma_i^2)/(100\,\mathrm{Hz})^2\rangle$. '
        'Both detuning and linewidth are included.',
        'Dashed: R proportional to T, anchored at #9-11; guide, not a fit. Thin bars: combined slice scatter, not confidence intervals.',
        'Wider #27 window lowers #1-6 by 18.6%. The pale calibration ranges are omitted; 700 mK records are retained in the saved analysis.'
    ])
    fig.savefig(PLOTS/'drive_calibrated_area_temperature.png',dpi=180)
    return fig


def comparison_page(driven,thermal):
    good=[r for r in thermal if r['status']=='calibrated']
    fig,axes=plt.subplots(1,3,figsize=(13.5,8.5))
    fig.subplots_adjust(left=.075,right=.97,top=.80,bottom=.24,wspace=.27)
    v.header(fig,'Which corrections change the temperature trend?',
             'The same thermal spectra in all panels; each area/T is normalized separately to the mean of #9-11 at 100 mK.')
    keys=['cb_scaled_pW','detuning_only_ratio','ratio']
    titles=['CB slope calibration','Driven ruler: detuning only','Driven ruler: detuning + linewidth']
    for ax,key,title in zip(axes,keys,titles):
        anchor=reference(thermal,key)
        for r in good:
            val=r[key]/r['T_spectrum_mK']/anchor
            color=v.COLORS[r['nominal_mK']]
            ax.plot(r['T_spectrum_mK'],val,'D' if r['review'] else 'o',color=color,
                    mfc='none' if r['review'] else color,ms=5)
        ax.axhline(1,color='0.4',ls='--',lw=1.2)
        ax.set_title(title,fontsize=10);ax.set_xlabel('MC temperature (mK)')
        ax.set_xlim(0,450);ax.set_ylim(0,6);ax.grid(alpha=.18)
        for nums,offset in [([12,13],(5,8)),([14],(5,-16)),([15,16],(-25,12))]:
            group=[r for r in good if r['spectrum_number'] in nums]
            val=np.mean([r[key]/r['T_spectrum_mK']/anchor for r in group])
            ax.annotate('#'+str(nums[0])+('-'+str(nums[-1]) if len(nums)>1 else ''),
                        (np.mean([r['T_spectrum_mK'] for r in group]),val),
                        xytext=offset,textcoords='offset points',fontsize=8)
    axes[0].set_ylabel('Calibrated area / T (relative to #9-11)')
    page_footer(fig,2,[
        'A constant force does not produce a constant resonant displacement: that displacement also varies inversely with damping.',
        'Detuning-only correction removes 1/[1+(Delta/gamma)^2]; the full ruler additionally removes the 1/gamma^2 resonant enhancement.',
        'Full-ruler result: #14 (200 mK) and #15-16 (400 mK) align with #9-11; the whole dataset still does not give one common trend.'
    ])
    fig.savefig(PLOTS/'calibration_methods_area_over_temperature.png',dpi=180)
    return fig


def findings_page(driven,thermal):
    fig=plt.figure(figsize=(13.5,8.5))
    v.header(fig,'What this calibration changes',
             'The displayed temperature series covers 30-400 mK; all original measurements remain in the saved analysis.')
    anchor=reference(thermal,'ratio');data=[];summary=[]
    for nums in [[1,2],[3,4,5,6],[9,10,11],[12,13],[14],[15,16],[25,26]]:
        group=[r for r in thermal if r['status']=='calibrated' and r['spectrum_number'] in nums]
        t=float(np.mean([r['T_spectrum_mK'] for r in group]));ratio=float(np.mean([r['ratio'] for r in group]))
        norm=float(np.mean([r['ratio']/r['T_spectrum_mK'] for r in group])/anchor)
        label='#'+str(nums[0])+('-'+str(nums[-1]) if len(nums)>1 else '')
        rulers=','.join('#'+str(n) for n in sorted(set(r['drive_number'] for r in group)))
        data.append([label,f'{t:.2f}',rulers,f'{ratio:.4f}',f'{norm:.3f}'])
        summary.append(dict(numbers=nums,T_mK=t,ratio=ratio,relative_ratio_over_T=norm))
    ax=fig.add_axes([.075,.43,.885,.37]);ax.axis('off')
    table=ax.table(cellText=data,colLabels=['Thermal spectra','MC temperature (mK)','Drive rulers','Mean R','R/T relative to #9-11'],
                   cellLoc='center',bbox=[0,0,1,1]);table.auto_set_font_size(False);table.set_fontsize(10)
    for (row,col),cell in table.get_celld().items():
        cell.set_edgecolor('0.85')
        if row==0:cell.set_facecolor('#17344d');cell.set_text_props(color='white',weight='bold')
        elif row%2==0:cell.set_facecolor('#f1f5f8')
    norms={tuple(r['numbers']):r['relative_ratio_over_T'] for r in summary}
    notes=[
        f"#9-11, #14 and #15-16 yield relative R/T of 1.00, {norms[(14,)]:.2f} and {norms[(15,16)]:.2f} at 100, 200 and 400 mK.",
        f"#12-13 at 200 mK remain high ({norms[(12,13)]:.2f}); #3-6 at 46 mK give {norms[(3,4,5,6)]:.2f} after widening #27's drive window.",
        f"Adopted #27 wings raise its ruler 22.8% and lower #1-6 areas 18.6%; #1-2 now give relative R/T = {norms[(1,2)]:.2f}.",
        f"At 30 mK #25-26 give {norms[(25,26)]:.2f}; ruler #48 is far detuned. #49-50 offer a stronger near-resonance alternative.",
        'These are relative mechanical area proxies. Constant effective force, linear response and transfer stability are assumptions.',
    ]
    for i,line in enumerate(notes):fig.text(.075,.375-.034*i,line,fontsize=10)
    page_footer(fig,3,['The temperature ratios above are descriptive, not regression results or absolute mode temperatures.',
                       'The original background ambiguity remains; this memo changes the amplitude ruler only.'])
    (DEST/'temperature_summary_no700mK.json').write_text(json.dumps(summary,indent=2))
    return fig


def formulas_page(driven,thermal):
    fig=plt.figure(figsize=(13.5,8.5))
    v.header(fig,'How the amplitude ruler is constructed',
             'Measured tone power is converted to a reference response before dividing the thermal area.')
    blocks=[
        ('Measure the drive line and its assigned wings',r'$D_i=\int_{f_{d,i}-w}^{f_{d,i}+w}[P_i(f)-B_i(f)-L_i(f)]\,df$',
         'w = 20 saved-axis Hz for #27 (run_id=2770); 10 Hz otherwise. Native-bin sums exclude broad response and background.'),
        ('Correct detuning only',r'$\Delta_i=f_{d,i}-f_{0,i};\quad\gamma_i=\mathrm{FWHM}_i/2;\quad D_{\rm res,i}=D_i[1+(\Delta_i/\gamma_i)^2]$',
         'This estimates the on-resonance driven power at that linewidth; it is not yet a temperature-independent amplitude ruler.'),
        ('Include the linewidth for a fixed-force drive',r'$|\chi(\omega_d)|^2=[m^2((\omega_0^2-\omega_d^2)^2+\Gamma^2\omega_d^2)]^{-1}$',
         'Near resonance, driven displacement variance scales as 1/[omega_0^2 (Delta^2+gamma^2)].'),
        ('Use the full ruler',r'$D_{\rm ruler,i}=D_i(\Delta_i^2+\gamma_i^2)/\gamma_{\rm ref}^2;\quad R=A_{\rm thermal}/\langle D_{\rm ruler,i}\rangle$',
         'gamma_ref = 100 Hz on the saved axis fixes arbitrary units. For fixed force and mass, R is proportional to temperature.'),
    ]
    for i,(title,formula,note) in enumerate(blocks):
        yy=.80-.144*i
        fig.text(.075,yy,title,fontsize=12,weight='bold',color='#17344d')
        fig.text(.075,yy-.041,formula,fontsize=13)
        fig.text(.075,yy-.080,note,fontsize=10)
    fig.text(.075,.198,'Drive offsets empirically equal 2 x (center_freq - probe_freq - rlc_freq); Delta and gamma use that same saved axis.',fontsize=9)
    fig.text(.075,.168,'The #27 window +/-20 saved-axis Hz is +/-10 physical Hz. A common frequency-axis factor changes the relative ruler units only.',fontsize=9)
    fig.text(.075,.135,'The mean thermal area and mean drive ruler are averaged separately. A same-spectrum ratio is shown as an additional diagnostic.',fontsize=9)
    fig.text(.075,.096,'Constant-force transfer-function calibration: Fu et al., Eqs. 1 and 5 (2021), arxiv.org/abs/2109.02437.',fontsize=9)
    page_footer(fig,4,[])
    return fig


def ruler_page(driven,thermal):
    primary=[r for r in driven if r['equal_drive_primary'] and r['status']=='calibration available']
    fig,axes=plt.subplots(2,2,figsize=(13.5,9))
    fig.subplots_adjust(left=.075,right=.96,top=.81,bottom=.23,wspace=.25,hspace=.38)
    v.header(fig,'Measured drive line, detuning and ruler stability',
             'Equal nominal drive series only: 1.1444 microvolt at the instrument, no added attenuation according to the run names.')
    for r in primary:
        n=r['spectrum_number'];color=v.COLORS[r['nominal_mK']]
        axes[0,0].plot(n,r['mean_tone_area_W']/1e-12,'o',color=color,ms=5)
        axes[0,1].plot(n,r['mean_detuning_factor'],'o',color=color,ms=5)
        axes[1,0].errorbar(n,r['ruler_W']/1e-12,yerr=r['ruler_SD_W']/1e-12,fmt='o',color=color,ms=5,lw=.8)
        axes[1,1].plot(n,r['mean_gamma_Hz'],'o',color=color,ms=5)
    labels=[('Integrated narrow-line power (pW)','Before correction'),
            ('Mean detuning correction\n1 + (Delta/gamma)^2','How far the drive is off resonance'),
            ('Constant-force ruler power (pW)','After detuning and linewidth correction'),
            ('Broad-response HWHM (saved-axis Hz)','Linewidth used in the correction')]
    for ax,(ylabel,title) in zip(axes.flat,labels):
        ax.set_title(title,fontsize=11);ax.set_ylabel(ylabel,fontsize=9);ax.set_xlabel('Driven spectrum number')
        ax.grid(alpha=.17)
    axes[0,0].set_yscale('log');axes[0,1].set_yscale('log');axes[1,0].set_ylim(bottom=0);axes[1,1].set_ylim(bottom=0)
    page_footer(fig,5,[
        '#27 includes its +/-20 Hz drive wings; other records use +/-10 Hz. The full correction reduces variation caused by detuning.',
        'Eligible drive alternatives remain in the saved calibration sensitivity ranges; pale ranges are omitted from the temperature figure.',
        'Full ruler uses individual-slice D_i (Delta_i^2 + gamma_i^2), then averages; multiplying separately averaged quantities would be biased.'
    ])
    return fig


def match_page(driven,thermal):
    good=[r for r in thermal if r['status']=='calibrated']
    fig=plt.figure(figsize=(13.5,9))
    v.header(fig,'Which driven spectrum calibrates each thermal spectrum?',
             'Nearest in time among eligible same-temperature, same-gate, equal-amplitude, no-added-attenuation drive records.')
    data=[[f"#{r['spectrum_number']}",f"{r['T_spectrum_mK']:.2f}",f"#{r['drive_number']}",
           f"{r['gap_minutes']:+.2f}",f"{r['delta_gate_uV']:+.2f}",
           f"{r['delta_T_mK']:+.2f}",str(r['number_matching_drives']),f"{r['ratio']:.4f}"] for r in good]
    ax=fig.add_axes([.075,.255,.885,.55]);ax.axis('off')
    tab=ax.table(cellText=data,colLabels=['Thermal','MC T (mK)','Drive','Drive - thermal\n(minutes)',
        'Gate difference\n(microvolt)','T difference\n(mK)','Alternative\nrulers','R'],cellLoc='center',bbox=[0,0,1,1])
    tab.auto_set_font_size(False);tab.set_fontsize(8.5)
    for (row,col),cell in tab.get_celld().items():
        cell.set_edgecolor('0.85')
        if row==0:
            cell.set_facecolor('#17344d');cell.set_text_props(color='white',weight='bold')
            cell.set_height(cell.get_height()*1.9)
        elif row%2==0:cell.set_facecolor('#f1f5f8')
    page_footer(fig,6,[
        'Eligibility: gate difference <=5 microvolt; temperature difference <=max(1 mK, 1%); time separation <1 hour.',
        '#23-24 have no resolved thermal response. The matching table covers the displayed 30-400 mK series.',
        'All 700 mK measurements are omitted from this presentation and retained in the saved analysis; the matching rules are unchanged.'
    ])
    return fig


def measured_pages(chunk,page):
    fig,axes=plt.subplots(2,3,figsize=(13.5,9))
    fig.subplots_adjust(left=.075,right=.97,top=.82,bottom=.23,wspace=.29,hspace=.48)
    v.header(fig,'The narrow drive line and broad mechanical response',
             'Mean native PSD; fitted broad response plus background; green shading marks the narrow-line integration window.')
    for ax,r in zip(axes.flat,chunk):
        ss=[s for s in r['slices'] if s['eligible']]
        raw=next(q for q in ALIGNED if q['spectrum_run']==r['spectrum_run'])
        with np.load(HERE/'maps_cache'/f"raw_map_{r['raw_run']}.npz") as z:
            f=z['freq'];p=z['voltage']**2/(50*raw['rbw_Hz'])
        ids=[s['time_index'] for s in ss];mean=p[ids].mean(0)
        base=np.mean([background(f,s['background_params'])+lorentzian(f,s['amplitude_W_Hz'],s['centre_Hz'],s['gamma_HWHM_Hz'],0) for s in ss],axis=0)
        fd=float(np.mean([s['tone_Hz'] for s in ss]));fc=float(np.mean([s['centre_Hz'] for s in ss]));g=r['mean_gamma_Hz']
        width=drive_halfwidth(r['spectrum_number']);view_width=2*width
        lo=max(f[0],min(fd,fc)-max(600,2*g));hi=min(f[-1],max(fd,fc)+max(600,2*g))
        ax.plot(f/1000,mean/1e-15,color='0.5',lw=.45,rasterized=True)
        ax.plot(f/1000,base/1e-15,color=v.COLORS[r['nominal_mK']],lw=1.5)
        ax.axvspan((fd-width)/1000,(fd+width)/1000,color='#339561',alpha=.3)
        ax.set_xlim(lo/1000,hi/1000);ax.set_yscale('log');ax.grid(alpha=.15)
        ax.set_title(f"Drive #{r['spectrum_number']} | run_id={r['spectrum_run']} | {r['T_spectrum_mK']:.2f} mK\n"
                     f"D={r['mean_tone_area_W']/1e-12:.3f} pW; ruler={r['ruler_W']/1e-12:.2f} pW | {len(ss)}/8 slices",fontsize=9)
        ax.set_xlabel('Saved frequency offset (kHz)',fontsize=9);ax.set_ylabel('PSD (fW/Hz)',fontsize=9);ax.tick_params(labelsize=8)
        ins=ax.inset_axes([.66,.60,.31,.28])
        ins.plot(f-fd,mean/1e-15,color='0.45',lw=.8)
        ins.plot(f-fd,base/1e-15,color=v.COLORS[r['nominal_mK']],lw=1)
        ins.axvspan(-width,width,color='#339561',alpha=.20);ins.set_xlim(-view_width,view_width);ins.set_yscale('log')
        visible=np.abs(f-fd)<=view_width
        ins.set_ylim(max(float(np.min(base[visible])/1e-15)*.7,.001),max(float(np.max(mean[visible])/1e-15)*1.2,.01))
        ins.set_title(f'Integral +/-{width} Hz',fontsize=7);ins.tick_params(labelsize=6)
    for ax in axes.flat[len(chunk):]:ax.set_visible(False)
    page_footer(fig,page,[
        'Green: integration +/-20 saved Hz for #27; +/-10 Hz for all others. Broad response and background are excluded before alignment.',
        'Insets retain the native frequency bins; the broad-response fit excludes +/-30 Hz around the metadata-predicted drive tone.',
        'Narrow line at the correct frequency is required: peak/background >=5 and positive integrated excess. Boundary fits are flagged and excluded.'
    ])
    return fig


def caveats_page(driven,thermal,page,evidence_start=16):
    primary=[r for r in driven if r['equal_drive_primary'] and r['status']=='calibration available']
    ns=sum(r['calibration_slices'] for r in primary)
    fig=plt.figure(figsize=(13.5,8.5))
    v.header(fig,'Checks, assumptions and records kept separate',
             'This memo replaces the amplitude calibration; it does not resolve the earlier power-versus-voltage background question.')
    notes=[
        f'Displayed primary calibration: {len(primary)} equal-drive records and {ns} eligible slices; raw maps have eight time slices and 32,767 frequency bins.',
        'The drive position is verified against metadata, including shifted tones at -400, +1000 and -3200 Hz on the saved axis.',
        'Thermal areas use the original power-background-subtracted fits; narrow-line power subtracts that slice\'s fitted broad response and background.',
        'Adopted window: +/-20 saved-axis Hz for #27 only; +/-10 Hz for every other drive. The added #27 wings count as drive power.',
        f'#27 power rises 25.7%, its full ruler rises 22.8%, and thermal #1-6 areas fall 18.6%; native-bin evidence is on pages {evidence_start}-{evidence_start+1}.',
        '#38 retains +/-10 Hz; its wings remain part of the recorded window sensitivity. The origin of the assigned #27 wings is a hypothesis.',
        'Several drive records are far detuned. Their correction is large and particularly sensitive to resonance tracking, linewidth and feedthrough.',
        'The constant-force result assumes the broad-noise linewidth represents the linear driven susceptibility; dephasing can invalidate that assumption.',
        'A constant source voltage is treated as a constant effective force for this test. Unknown actuation coupling and mass prevent an absolute calibration.',
        'A direct electrical tone can interfere with mechanical drive response. Magnitude-only spectra do not separate those coherent contributions.',
        'Transfer to a nearby thermal record assumes readout gain and mechanical coupling stay stable at the same gate and temperature.',
        '#35-37 have about 1 mV nominal drive and no resolved broad mode in the displayed band; they do not provide the weak-drive mechanical ruler.',
        'Later #52-57 use added 20 dB attenuation and an amplitude sweep according to their names; they are shown separately, not pooled into the primary ruler.',
        '#52 has the same nominal effective drive after 20 dB correction, yet a ruler about 18 times lower than #49-50: the setup change is not validated.',
        'The PDF displays 18 calibrated thermal records at 30-400 mK; #23-24 are unresolved. All six 700 mK thermal records stay in the saved analysis.',
    ]
    for i,line in enumerate(notes):fig.text(.075,.80-.040*i,line,fontsize=10)
    page_footer(fig,page,['Calibration is relative and conditional. The full dataset still contains distinct populations at the same measured temperature.',
                          'Source: Fu et al. (2021), constant-force transfer-function calibration, https://arxiv.org/abs/2109.02437.'])
    return fig


def self_check_page(driven,thermal,page):
    primary=[r for r in driven if r['equal_drive_primary'] and r['status']=='calibration available']
    secondary=[r for r in driven if r['attenuation_from_name_dB']>0 and r['status']=='calibration available']
    fig,axes=plt.subplots(1,2,figsize=(13.5,8.5))
    fig.subplots_adjust(left=.075,right=.96,top=.80,bottom=.235,wspace=.25)
    v.header(fig,'Additional checks using the driven records themselves',
             'Broad noise and narrow line from the same spectrum remove the transfer-in-time step; this is a diagnostic of the driven state.')
    for r in primary:
        color=v.COLORS[r['nominal_mK']]
        axes[0].errorbar(r['T_spectrum_mK'],r['same_spectrum_ratio'],yerr=r['same_spectrum_ratio_SD'],
                         fmt='o',color=color,ms=5,lw=.8,capsize=2)
        if r['spectrum_number'] in [27,30,38,43,46,49]:
            axes[0].annotate('#'+str(r['spectrum_number']),
                             (r['T_spectrum_mK'],r['same_spectrum_ratio']),xytext=(6,6),textcoords='offset points',fontsize=8)
    ref=np.mean([r['same_spectrum_ratio']/r['T_spectrum_mK'] for r in primary if r['spectrum_number'] in [31,32,33,34]])
    tt=np.linspace(0,450,100);axes[0].plot(tt,ref*tt,'--',color='0.4')
    axes[0].set_xlim(0,450);axes[0].set_ylim(bottom=0);axes[0].set_xlabel('MC temperature (mK)')
    axes[0].set_ylabel('Broad area / full drive ruler (relative units)');axes[0].set_title('Same-spectrum ratio in the equal-drive series')
    for r in secondary:
        axes[1].errorbar(r['drive_relative_to_reference'],r['ruler_W']/1e-12,yerr=r['ruler_SD_W']/1e-12,
                         fmt='o',color='#2478b4',ms=5,lw=.8,capsize=2)
        axes[1].annotate('#'+str(r['spectrum_number']),(r['drive_relative_to_reference'],r['ruler_W']/1e-12),
                         xytext=(5,5),textcoords='offset points',fontsize=8)
    axes[1].axhline(np.mean([r['ruler_W']/1e-12 for r in primary if r['spectrum_number'] in [49,50]]),
                    color='#8d5743',ls='--',label='Mean #49-50, no added attenuation')
    axes[1].set_xscale('log');axes[1].set_yscale('log')
    axes[1].set_xlabel('Nominal effective drive / reference drive')
    axes[1].set_ylabel('Drive-amplitude-normalized ruler (pW)');axes[1].set_title('Later 30 mK attenuation/amplitude sweep')
    axes[1].legend(fontsize=8,frameon=False)
    for ax in axes:ax.grid(alpha=.18)
    page_footer(fig,page,[
        'Left uses the wider +/-20 Hz #27 ruler; guide anchored in driven 100 mK records. Broad areas can contain drive-related noise.',
        'Right: ruler additionally divided by nominal drive amplitude squared, using 20 dB attenuation recorded in run names.',
        'The later sweep does not produce a constant normalized ruler. Effective drive, feedthrough, weak-line extraction or setup changes require review.'
    ])
    return fig


def thermal_curves(thermal):
    """Read the exact accepted-slice fits used by the temperature figure."""
    retained=[r for r in thermal if r['status']=='calibrated' and not r['review']]
    curves={}
    for r in retained:
        original=v.lookup[r['spectrum_number']]
        with np.load(v.RESULTS/f"background_subtracted_{r['spectrum_run']}.npz") as z:
            x=z['relative_freq_Hz'].copy()
            measured=z['measured_mean_psd_W_Hz'].copy()
            cached=z['mean_mechanical_model_W_Hz'].copy()
            indices=z['accepted_slice_indices'].copy()
        fits=original['slice_background_fits']
        models=np.array([lorentzian(x,s['amplitude_W_Hz'],0,s['gamma_HWHM_Hz'],0) for s in fits])
        mean=models.mean(axis=0)
        full_area=float(np.mean([np.pi*s['amplitude_W_Hz']*s['gamma_HWHM_Hz'] for s in fits]))
        assert np.array_equal(indices,np.array(original['slice_numbers'])-1)
        assert np.allclose(mean,cached,rtol=1e-12,atol=0)
        assert np.isclose(full_area/r['ruler_W'],r['ratio'],rtol=1e-12)
        assert np.isfinite(measured).all()
        curves[r['spectrum_number']]=dict(x=x,measured=measured,mean=mean,slices=models)
    return retained,curves


def thermal_comparison_page(retained,curves,page):
    fig,axes=plt.subplots(1,2,figsize=(13.5,8.5))
    fig.subplots_adjust(left=.075,right=.96,top=.80,bottom=.30,wspace=.25)
    v.header(fig,'The thermal Lorentzians behind the temperature plot',
             'The original slice fits, with frequency centres aligned; measured PSD units on the left and driven-ruler calibration on the right.')
    groups=[[1,2],[3,4,5,6],[7],[8],[9,10,11],[12,13],[14],[15,16],[25,26]]
    run_labels=[]
    for nums in groups:
        group=[r for r in retained if r['spectrum_number'] in nums]
        if not group:continue
        color=v.COLORS[group[0]['nominal_mK']]
        label=f"{np.mean([r['T_spectrum_mK'] for r in group]):.1f} mK | #"+str(nums[0])+('-'+str(nums[-1]) if len(nums)>1 else '')
        number_label='#'+str(nums[0])+('-'+str(nums[-1]) if len(nums)>1 else '')
        run_labels.append(number_label+'='+','.join(str(r['spectrum_run']) for r in group))
        style='--' if nums[0] in [3,7,14] else '-'
        for ax,calibrated in zip(axes,[False,True]):
            models=[]
            for r in group:
                d=curves[r['spectrum_number']]
                xx=d['x']/1000
                model=d['mean']/r['ruler_W']/1e-3 if calibrated else d['mean']/1e-15
                models.append(model)
                ax.plot(xx,model,color=color,lw=.6,alpha=.20)
            ax.plot(xx,np.mean(models,axis=0),color=color,ls=style,lw=1.6,label=label)
    for ax in axes:
        ax.set_xlim(-2,2);ax.set_ylim(bottom=0);ax.grid(alpha=.18)
        ax.set_xlabel('Frequency relative to fitted centre (kHz)')
        ax.legend(fontsize=8,frameon=False,loc='upper right')
    axes[0].set_title('Broad mechanical models before amplitude calibration')
    axes[0].set_ylabel('Background-excluded PSD (fW/Hz)')
    axes[1].set_title('The same models divided by their driven rulers')
    axes[1].set_ylabel(r'Drive-calibrated PSD ($10^{-3}$ Hz$^{-1}$)')
    for i in range(2):
        fig.text(.075,.205-.030*i,'Thermal run_id: '+'; '.join(run_labels[i*5:(i+1)*5]),fontsize=8.5)
    page_footer(fig,page,[
        'Thick lines: spectrum means within each labeled population. Faint lines: individual spectrum means. No peak-height normalization.',
        'Each slice contributes H / [1 + (delta-f/gamma)^2]. Full calibrated area R = mean(pi H gamma) / its matched drive ruler.',
        'The overlay covers 30-400 mK. The 700 mK measurements remain in the saved analysis and are omitted from this PDF.'
    ])
    fig.savefig(PLOTS/'thermal_lorentzian_models_drive_calibrated.png',dpi=180)
    return fig


def thermal_fit_page(chunk,curves,page):
    fig,axes=plt.subplots(2,3,figsize=(13.5,9))
    fig.subplots_adjust(left=.075,right=.97,top=.82,bottom=.25,wspace=.30,hspace=.50)
    v.header(fig,'Measured thermal spectra and their Lorentzian fits',
             'Original accepted-slice averages; background subtracted before alignment; calibrated with the same drive rulers as the temperature plot.')
    for ax,r in zip(axes.flat,chunk):
        d=curves[r['spectrum_number']];xx=d['x']/1000
        scale=r['ruler_W']*1e-3
        color=v.COLORS[r['nominal_mK']]
        measured=d['measured']/scale
        ax.plot(xx,measured,color='0.55',lw=.4,alpha=.65,rasterized=True)
        for model in d['slices']:
            ax.plot(xx,model/scale,color=color,lw=.5,alpha=.20)
        ax.plot(xx,d['mean']/scale,color=color,lw=1.8)
        ax.axhline(0,color='0.35',lw=.5)
        visible=np.abs(xx)<=2
        peak=float(np.max(d['mean'][visible])/scale)
        upper=max(peak*1.30,float(np.quantile(measured[visible],.99))*1.08)
        lower=min(-peak*.06,float(np.quantile(measured[visible],.005))*1.15)
        ax.set_xlim(-2,2);ax.set_ylim(lower,upper);ax.grid(alpha=.16)
        ax.tick_params(labelsize=8)
        ax.set_title(f"Thermal #{r['spectrum_number']} | run_id={r['spectrum_run']} | {r['T_spectrum_mK']:.2f} mK\n"
                     f"R = {r['ratio']:.4f}; drive ruler #{r['drive_number']} | {len(d['slices'])}/8 slices",fontsize=9)
        ax.set_xlabel('Relative frequency (kHz)',fontsize=9)
        ax.set_ylabel(r'Calibrated PSD ($10^{-3}$ Hz$^{-1}$)',fontsize=9)
    for ax in axes.flat[len(chunk):]:ax.set_visible(False)
    handles=[Line2D([],[],color='0.55',lw=.7,label='Measured aligned mean minus background'),
             Line2D([],[],color='#339561',lw=.6,alpha=.3,label='Individual slice Lorentzians'),
             Line2D([],[],color='#339561',lw=1.8,label='Mean fitted Lorentzians')]
    fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.075,.166),ncol=3,fontsize=8.5,frameon=False)
    page_footer(fig,page,[
        'Measured traces retain native 0.419 Hz spacing, signed residuals and spurs; vertical limits show the broad resonance region.',
        'R includes Lorentzian tails outside +/-2 kHz. The full calibrated model integral equals the area of its point in the temperature plot.',
        '#1-6 use the revised +/-20 Hz #27 ruler; all other drives retain +/-10 Hz. The PDF covers 30-400 mK; #23-24 remain unresolved.'
    ])
    return fig


def drive27_evidence_pages(driven,start_page=16):
    """Native-bin mean and all accepted slices underlying the adopted exception."""
    from drive_window_test import spectrum_page,slice_page
    after=next(r for r in driven if r['spectrum_number']==27)
    before=next(r for r in json.loads((DEST/'before_drive27_window20'/'driven_results.json').read_text())
                if r['spectrum_number']==27)
    raw=next(r for r in ALIGNED if r['spectrum_number']==27)
    with np.load(HERE/'maps_cache'/f"raw_map_{after['raw_run']}.npz") as z:
        f=z['freq'].copy();time=z['time'].copy();power=z['voltage']**2/(50*raw['rbw_Hz'])
    baselines={s['time_index']:background(f,s['background_params'])+
               lorentzian(f,s['amplitude_W_Hz'],s['centre_Hz'],s['gamma_HWHM_Hz'],0)
               for s in after['slices']}
    for s in after['slices']:
        for w in [10,20]:
            actual=float(np.sum((power[s['time_index']]-baselines[s['time_index']])[
                np.abs(f-s['tone_Hz'])<=w])*np.median(np.diff(f)))
            assert np.isclose(actual,s['tone_area_windows_W'][str(w)],rtol=1e-12)
    fig=spectrum_page(before,after,f,power,baselines)
    for txt in list(fig.texts):
        if txt.get_position()[1]<=.15:txt.remove()
    page_footer(fig,start_page,[
        'Adopted #27 drive power: 2.6228 -> 3.2960 pW. The +/-20 saved Hz window includes the additional 10-20 Hz wings.',
        'The original broad/background fits exclude +/-30 saved Hz around the tone, covering the entire revised integration window.',
        'Signed native-bin excess is integrated before alignment. #27 full ruler: 24.8869 -> 30.5632 pW; thermal #1-6 decrease 18.6%.'
    ])
    yield fig
    fig=slice_page(after,f,time,power,baselines)
    for txt in list(fig.texts):
        if txt.get_position()[1]<=.15:txt.remove()
    page_footer(fig,start_page+1,[
        'Orange: previous +/-10 saved Hz window. Green: additional 10-20 Hz wings counted as drive power in the adopted calibration.',
        'All seven originally accepted calibration slices are retained. Saved slice 6 did not pass the original mechanical-response selection.',
        'Saved offsets are twice physical detuning: +/-20 saved-axis Hz corresponds to +/-10 physical Hz. The wing origin remains a hypothesis.'
    ])
    yield fig


def report(driven,thermal):
    # Numeric checks of every fitted full area, slice index and stored transfer.
    for r in driven:
        for s in r['slices']:
            assert np.isclose(s['area_W'],np.pi*s['amplitude_W_Hz']*s['gamma_HWHM_Hz'],rtol=1e-12)
            assert np.isclose(s['tone_area_W'],s['tone_area_windows_W'][str(drive_halfwidth(r['spectrum_number']))],rtol=1e-12)
            if s['eligible']:
                expected=s['tone_area_W']*(s['detuning_Hz']**2+s['gamma_HWHM_Hz']**2)/GAMMA_REF**2/r['drive_relative_to_reference']**2
                assert np.isclose(expected,s['constant_force_ruler_W'],rtol=1e-12)
        assert len(r['slices'])==r['accepted_time_slices']
    assert len(thermal)==26
    assert sum(r['status']=='calibrated' for r in thermal)==22
    # The omission affects the PDF only; all cached fits and calibration records
    # above are still verified, including the omitted temperature step.
    driven=presentation_records(driven)
    thermal=presentation_records(thermal)
    assert len(thermal)==20
    assert all(r['nominal_mK']!=700 for r in driven+thermal)
    thermal_retained,curves=thermal_curves(thermal)
    assert len(thermal_retained)==18
    ns=sum(len(curves[r['spectrum_number']]['slices']) for r in thermal_retained)
    assert ns==137
    evidence_start=13+(len(thermal_retained)+5)//6
    # Representative near-resonant and far-detuned calibrators from every step.
    chosen=[27,29,31,33,38,40,41,42,43,44,48,49,50,51]
    selected=[next(r for r in driven if r['spectrum_number']==n) for n in chosen]
    metadata={'Title':'CD11_D7_C1 driven narrow-peak calibration memo',
              'Subject':'30-400 mK thermal areas; wider window for #27 only; calibration bands and 700 mK omitted from presentation'}
    output_pdf=PDF.with_name(PDF.stem+'_drive27_window20_no700mK.pdf')
    try:
        document=PdfPages(output_pdf,metadata=metadata)
    except PermissionError:
        output_pdf=output_pdf.with_name(output_pdf.stem+'_updated.pdf')
        document=PdfPages(output_pdf,metadata=metadata)
        print('Existing PDF is locked; writing full updated memo to:',output_pdf,flush=True)
    with document as pdf:
        builders=[lambda:temperature_page(driven,thermal),lambda:comparison_page(driven,thermal),
                  lambda:findings_page(driven,thermal),lambda:formulas_page(driven,thermal),
                  lambda:ruler_page(driven,thermal),lambda:match_page(driven,thermal)]
        for builder in builders:
            fig=builder();pdf.savefig(fig);plt.close(fig)
        for i in range(0,len(selected),6):
            fig=measured_pages(selected[i:i+6],7+i//6);pdf.savefig(fig);plt.close(fig)
        fig=self_check_page(driven,thermal,10);pdf.savefig(fig);plt.close(fig)
        fig=caveats_page(driven,thermal,11,evidence_start);pdf.savefig(fig);plt.close(fig)
        fig=thermal_comparison_page(thermal_retained,curves,12);pdf.savefig(fig);plt.close(fig)
        for i in range(0,len(thermal_retained),6):
            fig=thermal_fit_page(thermal_retained[i:i+6],curves,13+i//6)
            pdf.savefig(fig);plt.close(fig)
        for page,fig in enumerate(drive27_evidence_pages(driven,evidence_start),evidence_start):
            fig.savefig(PLOTS/f'drive27_wings_page_{page}.png',dpi=180)
            pdf.savefig(fig);plt.close(fig)
        print('PDF:',output_pdf,'pages:',pdf.get_pagecount(),flush=True)
    print('Verified full Lorentzian areas and susceptibility corrections for all driven fits; 22 calibrated thermal records.',flush=True)
    print(f'Displayed {len(thermal_retained)} thermal spectrum means and {ns} slice Lorentzians at 30-400 mK; cached 700 mK results preserved.',flush=True)


if __name__=='__main__':
    if '--adopt-drive27-window' in sys.argv:
        driven,thermal=adopt_drive27_window()
    elif '--report-only' in sys.argv:
        driven=json.loads((DEST/'driven_results.json').read_text())
        thermal=json.loads((DEST/'thermal_transferred_results.json').read_text())
    else:driven,thermal=analyse()
    report(driven,thermal)
