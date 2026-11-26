"""Conditional finite-band drive ruler from cached March v3 quadrature traces.

No database access, Lorentzian area, detuning correction, or absolute force claim.
"""
import json
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent.parent/'temperature_cd11_march_tools'))
from integrals import make_estimator,measure

PRIMARY_WINDOW=(-5000.,3500.)
SIDEBANDS=((-14000.,-9000.),(6500.,14000.))
WINDOW_OPTIONS=[((-4000.,2500.),0),((-6500.,4500.),0),(PRIMARY_WINDOW,1),(PRIMARY_WINDOW,2)]


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def dump(path,value):
    path.write_text(json.dumps(value,indent=2,allow_nan=False),encoding='utf-8')


def coherent_mean(z,u,offset,interval):
    use=(u>=interval[0])&(u<=interval[1])
    rotated=z[use]*np.exp(-2j*np.pi*offset*u[use])
    block=np.floor((u[use]-interval[0])/.05).astype(int)
    means=np.array([rotated[block==i].mean() for i in np.unique(block) if np.sum(block==i)>1000])
    se=float(np.std(means,ddof=1)/np.sqrt(len(means))) if len(means)>1 else None
    mean=complex(rotated.mean())
    return {'complex_mean':[float(mean.real),float(mean.imag)],'amplitude_V':float(abs(mean)),
            'block_mean_SE_V':se,'blocks_50ms':len(means),'interval_s':list(interval)},mean


def stats(values):
    a=np.array(values,dtype=float)
    return {'n':len(a),'mean':float(a.mean()),'SD_between_runs':float(a.std(ddof=1)) if len(a)>1 else None,
            'median':float(np.median(a)),'min':float(a.min()),'max':float(a.max())} if len(a) else None


def analyze(row):
    rid=row['run_id'];data=np.load(OUT/f'processed_{rid}.npz');f=data['PSD_frequency_Hz'];psd=data['PSD_V2_Hz']
    est=make_estimator(f,PRIMARY_WINDOW,SIDEBANDS,degree=0)
    power,arrays=measure(est,psd)
    alternatives=[]
    for window,degree in WINDOW_OPTIONS:
        measured,unused=measure(make_estimator(f,window,SIDEBANDS,degree=degree),psd)
        alternatives.append({'signal_interval_Hz':list(window),'background_degree':degree,
                             'signed_area_V2':measured['mean_area']})
    raw=np.load(OUT/f'raw_{rid}.npz');t=raw['t'];z=raw['x']+1j*raw['y'];blocks=row['bursts'];offset=row['expected_drive_physical_demod_offset_Hz']
    offblock=blocks[1];a,b=offblock['start_index'],offblock['stop_index'];u=t[a:b]-t[a]
    off,offmean=coherent_mean(z[a:b],u,offset,(.05,.95))
    ons=[]
    for burst_index in (0,2):
        block=blocks[burst_index];a,b=block['start_index'],block['stop_index'];u=t[a:b]-t[a]
        on,onmean=coherent_mean(z[a:b],u,offset,(.1,.95))
        difference=onmean-offmean;denominator=float(abs(difference)**2)
        excess=float(abs(onmean)**2-abs(offmean)**2)
        joint_SE=float(np.hypot(on['block_mean_SE_V'],off['block_mean_SE_V']))
        resolved=bool(abs(difference)>5*joint_SE and on['amplitude_V']>3*off['amplitude_V'])
        values=[power['mean_area']]+[r['signed_area_V2'] for r in alternatives]
        ruler=power['mean_area']/denominator if resolved and denominator>0 else None
        ons.append({'burst_index':burst_index,'nominal_state':'first ON' if burst_index==0 else 'third ON',
                    'coherent_statistics':on,'ON_minus_OFF_voltage_power_V2':denominator,
                    'ON_coherent_power_minus_OFF_coherent_power_V2':excess,'joint_coherent_mean_SE_V':joint_SE,
                    'coherent_difference_over_block_SE':float(abs(difference)/joint_SE),
                    'denominator_resolved':resolved,'finite_band_drive_ruler':ruler,
                    'background_window_model_range':[min(values)/denominator,max(values)/denominator] if ruler is not None else None,
                    'coherent_power_excess_ruler':power['mean_area']/excess if resolved and excess>0 else None,
                    'flags':[] if resolved else ['Coherent ON-minus-OFF denominator unresolved; retain record without a finite ruler.']})
    result={'run_id':rid,'experiment':row['experiment'],'start_local':row['start_local'],
            'temperature_mK_snapshot':row['temperature_mK_snapshot'],'recorded_drive_label':'10 mV name' if '_10mV_' in row['experiment'] else '75 mV name',
            'sampling_Hz':row['sampling_Hz'],'expected_drive_physical_offset_Hz':offset,
            'signed_off_area_V2':power['mean_area'],'off_background_Welch_V2_per_Hz':float(arrays['background_psd'].mean()),
            'off_signal_interval_Hz':list(PRIMARY_WINDOW),'off_sidebands_Hz':[list(b) for b in SIDEBANDS],
            'off_integral_saved_bin_count':int(np.sum(arrays['signal_mask'])),'off_integral_bin_width_Hz':power['frequency_bin_audit']['bin_width_Hz'],
            'off_window_background_alternatives':alternatives,'off_coherent_statistics':off,'on_measurements':ons,
            'stored_gate_amp_at_instr_V':row['stored_gate_amplitude_instrument_V'],
            'sign_preserved':True,'uncertainty_note':'Window/background ranges are model sensitivity, not confidence intervals. Coherent mean SE uses 50 ms blocks and is conditional on stationarity.'}
    return result,arrays


def plot(summary,arrays):
    fig,axes=plt.subplots(2,2,figsize=(12.5,8))
    for ax,label in zip(axes[0],('10 mV name','75 mV name')):
        rows=[r for r in summary['records'] if r['recorded_drive_label']==label]
        for burst_index,color,marker,name in ((0,'#294f68','o','First ON'),(2,'#b07239','s','Third ON')):
            labelled=False
            for row in rows:
                on=next(q for q in row['on_measurements'] if q['burst_index']==burst_index)
                if on['finite_band_drive_ruler'] is None:
                    ax.plot(row['run_id'],.045,'x',transform=ax.get_xaxis_transform(),color='0.5',ms=6)
                    ax.text(row['run_id'],.065,'unresolved',transform=ax.get_xaxis_transform(),ha='left' if row==rows[0] else 'right',va='bottom',fontsize=7,color='0.4')
                    continue
                value=on['finite_band_drive_ruler'];low,high=on['background_window_model_range']
                ax.vlines(row['run_id'],low,high,color=color,alpha=.25,lw=4)
                ax.scatter(row['run_id'],value,color=color,marker=marker,s=20,label=name if not labelled else None)
                labelled=True
        ax.set(xlabel='run_id',ylabel=r'$R=A_{\mathrm{off}}/|\bar z_{\mathrm{ON}}-\bar z_{\mathrm{OFF}}|^2$',
               title=f'{label}: runs {rows[0]["run_id"]}-{rows[-1]["run_id"]} | MC=35.6766 mK')
        ax.axhline(0,lw=.6,color='0.5');ax.grid(alpha=.15);ax.legend(fontsize=8)
        ax.set_xticks([r['run_id'] for r in rows[::2]])
    for ax,rid in zip(axes[1],(1268,1286)):
        data=np.load(OUT/f'processed_{rid}.npz');f=data['PSD_frequency_Hz'];p=data['PSD_V2_Hz'];a=arrays[rid]
        ax.plot(f,p/1e-13,lw=.8,color='#294f68',label='Cached undriven Welch PSD')
        ax.plot(f,a['background_psd']/1e-13,ls='--',color='#b07239',label='Constant sideband background')
        ax.axvspan(*PRIMARY_WINDOW,color='#294f68',alpha=.08,label='Signed signal integral')
        for lo,hi in SIDEBANDS:ax.axvspan(lo,hi,color='#b07239',alpha=.12)
        ax.set(xlim=(-15000,15000),xlabel='Physical demod offset (Hz)',ylabel=r'PSD ($10^{-13}$ V$^2$/Hz)',
               title=f'run_id={rid} | MC=35.6766 mK')
        ax.grid(alpha=.15);ax.legend(fontsize=7)
    fig.suptitle('Conditional drive ruler from raw quadratures | March v3',fontsize=13)
    fig.text(.07,.032,'Pale bars: background/window model range, not confidence. Grey crosses mark unresolved denominators with no assigned ratio.\n'
             'No Lorentzian/detuning correction; force settings are inconsistent and coherent feedthrough may enter the denominator. One recorded temperature only.',fontsize=8)
    fig.subplots_adjust(left=.075,right=.98,bottom=.13,top=.90,hspace=.36,wspace=.25)
    fig.savefig(OUT/'direct_drive_ruler.png',dpi=160);fig.savefig(OUT/'direct_drive_ruler.pdf');plt.close(fig)


def main():
    rows=read(OUT/'results.json');summary_traces=read(OUT/'summary.json');records=[];arrays={}
    for row in rows:
        result,a=analyze(row);records.append(result)
        if row['run_id'] in (1268,1286):arrays[row['run_id']]=a
    groups=[]
    for label in ('10 mV name','75 mV name'):
        rr=[r for r in records if r['recorded_drive_label']==label]
        groups.append({'drive_label':label,'run_count':len(rr),'run_ids':[r['run_id'] for r in rr],
                       'signed_off_area_V2':stats([r['signed_off_area_V2'] for r in rr]),
                       'first_ON_ruler':stats([r['on_measurements'][0]['finite_band_drive_ruler'] for r in rr if r['on_measurements'][0]['finite_band_drive_ruler'] is not None]),
                       'third_ON_ruler':stats([r['on_measurements'][1]['finite_band_drive_ruler'] for r in rr if r['on_measurements'][1]['finite_band_drive_ruler'] is not None])})
    summary={'database_scope':'Cached March v3 trace arrays only; no database access.','run_count':len(records),
             'temperature_mK_snapshot':35.6766,'records':records,'groups':groups,
             'primary_formula':'R=A_OFF/abs(mean(z_ON exp(-i2pi f_drive u))-mean(z_OFF exp(-i2pi f_drive u)))^2',
             'area_formula':'A_OFF=sum_k [S_OFF(f_k)-B_sideband(f_k)] * delta_f over fixed [-5000,+3500] physical Hz',
             'units':'Dimensionless finite-band noise-to-coherent-response power ratio; no calibrated displacement or temperature.',
             'sensitivity_formula':'Also retain A_OFF/(abs(mean_ON)^2-abs(mean_OFF)^2), when a positive resolved excess exists.',
             'frequency_note':'Raw trace PSD uses physical frequency from measured dt, not the uncertain saved-spectrum frequency factor.',
             'coherent_phase_note':'Means rotate each separate burst using its own local time. Cross-burst absolute phase is not independently recorded; OFF coherent tone is tiny for resolved ON bursts, and the power-excess alternative records sensitivity to this convention.',
             'force_setting_limit':'Names distinguish 10 mV and 75 mV, gate_amp_at_instr is zero, and snapshots show 75 mV for both. The executed physical drive force is not established and these groups are not pooled as equal-force acquisitions.',
             'mechanical_response_limit':'Coherent ON voltage includes any direct electrical feedthrough as well as motion. No single-Lorentzian off-resonance correction is applied to an asymmetric response.',
             'temperature_scaling_established':False,'absolute_mode_temperature_established':False,
             'unresolved_denominator_records':[{'run_id':r['run_id'],'burst_index':q['burst_index']} for r in records for q in r['on_measurements'] if not q['denominator_resolved']],
             'recorded_configuration_groups':[{k:v for k,v in g.items() if k in ('group','configuration','gate_drive_snapshot_states')} for g in summary_traces['groups']],
             'figure_png':str(OUT/'direct_drive_ruler.png'),'figure_pdf':str(OUT/'direct_drive_ruler.pdf'),
             'checks':{'all_28_records_accounted':len(records)==28,'signed_OFF_integrals':True,'no_Lorentzian_area_or_detuning_correction':True,
                       'fixed_window_all_records':True,'no_temperature_series':True}}
    dump(OUT/'direct_drive_ruler_summary.json',summary);plot(summary,arrays)
    print(json.dumps({'groups':groups,'unresolved':summary['unresolved_denominator_records']},indent=2))


if __name__=='__main__':main()
