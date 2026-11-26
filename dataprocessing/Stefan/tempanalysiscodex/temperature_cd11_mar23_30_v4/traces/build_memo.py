"""Vector evidence pages for every March-v4 trace population (no DB reads)."""
import argparse
import json
from pathlib import Path
import sys
import textwrap

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from scipy.ndimage import gaussian_filter1d, median_filter

OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT))
sys.path.insert(0,str(OUT.parent.parent/'temperature_cd11_march_tools'))
from asymmetric_model import field_acf, spectrum

COLORS={'ring validated OFF':'#137c74','ring source-assumed OFF':'#939393',
        'stationary low coherent mean; intended undriven':'#27679d',
        'stationary weak displacement; drive not verified':'#96752c',
        'stationary strongly coherent/displaced; possible drive':'#b14941'}


def read_records():
    # Local reader avoids generic module-name collisions when v3 and v4 figure
    # factories are imported together by the parent document builder.
    return sorted((json.loads(p.read_text()) for p in (OUT/'records').glob('*.json')),
                  key=lambda r:r['run_id'])


def page(title,subtitle=''):
    fig=plt.figure(figsize=(11.7,8.3),facecolor='white')
    size=17 if len(title)>60 else 19
    fig.text(.065,.955,title,fontsize=size,fontweight='bold',color='#14364d',va='top',ha='left')
    if subtitle:fig.text(.065,.913,subtitle,fontsize=9.5,va='top',ha='left')
    return fig


def foot(fig,lines):
    if isinstance(lines,str):lines=[lines]
    for i,line in enumerate(lines):fig.text(.065,.102-.019*i,line,fontsize=8.5,va='top')


def axes_style(ax):
    ax.grid(alpha=.17);ax.spines[['top','right']].set_visible(False)
    ax.tick_params(labelsize=8)


def run_label(r):
    T=r.get('T_for_plot_mK',r.get('temperature_snapshot_mK'))
    temp='MC unavailable' if T is None else f'recorded MC {T:.2f} mK'
    return f"run_id {r['run_id']} | {temp}"


def method_page(summary):
    counts=summary['counts'];fig=page('March-v4 mechanical traces',
             'Read-only analysis of CD11_D7_C1_part4.db | ring switching, field/energy correlations and conditional drive ratios')
    status=counts['statuses'];families=counts['families']
    lines=[f"Index: {counts['expected']} candidate records; {counts['expected_populated']} contain data.",
           f"{families.get('ringupdown',0)} ring records and {families.get('quadrature_trace',0)} stationary/quadrature records.",
           f"Analysis status: {summary['status']} | {status}",
           'Mechanical x/y are read separately and require identical saved time grids. DAQ resets split bursts.',
           'Standard rings: central OFF burst after 50 ms settling; coherent ON/OFF contrast checked.',
           'Proxy records 218/219: source-declared mechanical demod4, proxy demod5 used only as state evidence.',
           'Other records use mechanical demod3. Sampling/rate disagreement and stale carrier settings remain flagged.',
           'Stationary labels do not prove drive OFF. Observed coherent displacement is classified and kept visible.',
           'Field: per-burst mean-subtracted complex autocorrelation; phase/frequency noise contributes to its decay.',
           'Energy: raw E=x²+y²; raw <E(t)E(t+τ)>/<E>² is retained before subtracting its baseline for rate fits.',
           'Snapshot RC/order-aware and flat-background trace integrals are compared. Signed residuals are never clipped.',
           'No fitted single-Lorentzian area and no empirical/asymmetric-model tail area enters the native drive ratio.']
    y=.86
    for line in lines:
        fig.text(.065,y,line,fontsize=10.2,va='top');y-=.041
    fig.text(.065,.33,r'$\Gamma_{field}=1/(2\pi\tau_{field}),\quad \Gamma_{energy}=1/(4\pi\tau_{energy}),\quad \Gamma_{direct}=1/(2\pi\tau_A)$',fontsize=15)
    fig.text(.065,.277,'These are descriptive or damping-equivalent HWHM values. None is automatically an intrinsic mechanical linewidth.',fontsize=10.2)
    fig.text(.065,.234,'Synthetic complex-OU check: input Γ=100 Hz gives field 99.64 Hz and energy 98.91 Hz.',fontsize=10.2)
    fig.text(.065,.193,'Complete record index and all quality flags: traces/summary.json; numerical curves: traces/curves/<run_id>.npz.',fontsize=10.2)
    foot(fig,['Temperature labels are recorded MC point readings. Exact minute logs remain unavailable for full acquisition histories.',
              'Correlated neighbouring runs and background/filter uncertainties prevent treating the population count as independent precision.'])
    return fig


def rates_page(rows):
    fig=page('Field and energy decay across the trace population',
             'Every analysed run remains indexed. Filled symbols: resolved diagnostic fit; open symbols: unresolved estimate.')
    gs=fig.add_gridspec(2,2,left=.08,right=.95,bottom=.24,top=.85,wspace=.26,hspace=.31)
    fields=[('field_exponential_fit','gamma_equivalent_Hz','Exponential field |g₁| HWHM'),
            ('field_asymmetric_fit','gamma_HWHM_Hz','Empirical asymmetric field component Γ')]
    for idx,(key,value,title) in enumerate(fields):
        ax=fig.add_subplot(gs[0,idx]);axes_style(ax)
        for state,color in COLORS.items():
            rs=[r for r in rows if r.get('state_class')==state and r.get('T_for_plot_mK') is not None]
            for resolved in [True,False]:
                q=[r for r in rs if r.get(key,{}).get('resolved')==resolved]
                if not q:continue
                ax.scatter([r['T_for_plot_mK'] for r in q],[r[key][value] for r in q],s=9,alpha=.45,
                           facecolors=color if resolved else 'none',edgecolors=color,linewidths=.5)
        ax.set_title(title,fontsize=11);ax.set_yscale('log');ax.set_ylim(1,6500)
        ax.set_xlim(left=0)
        ax.set_ylabel('Γ (Hz)');ax.set_xlabel('Recorded MC point (mK)')
    for idx,width in enumerate([600,1800]):
        ax=fig.add_subplot(gs[1,idx]);axes_style(ax)
        for state,color in COLORS.items():
            rs=[r for r in rows if r.get('state_class')==state and r.get('T_for_plot_mK') is not None]
            values=[]
            for r in rs:
                b=next((b for b in r.get('band_energy_diagnostics',[]) if b['gaussian_sigma_Hz']==width),None)
                if not b or b['median_gamma_Hz'] is None:continue
                values.append((r['T_for_plot_mK'],b['median_gamma_Hz'],b['window_stable']))
            for stable in [True,False]:
                subset=[v for v in values if v[2]==stable]
                if subset:ax.scatter([v[0] for v in subset],[v[1] for v in subset],s=9,alpha=.35,
                           facecolors=color if stable else 'none',edgecolors=color,linewidths=.5)
        ax.set_title(f'Energy after Gaussian band σ={width} Hz',fontsize=11)
        ax.set_yscale('log');ax.set_ylim(1,6500);ax.set_ylabel('Damping-equivalent Γ (Hz)')
        ax.set_xlim(left=0)
        ax.set_xlabel('Recorded MC point (mK)')
    handles=[plt.Line2D([],[],marker='o',linestyle='',color=c,markersize=4,label=s.replace('stationary ','').replace('ring ','ring ')) for s,c in COLORS.items()]
    fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.52,.131),ncol=3,fontsize=7.5,frameon=False)
    foot(fig,['Energy markers use median of the 8/12/20 ms window fits; filled only when all three resolve and rates agree within a factor1.5.',
              f"Run IDs {min(r['run_id'] for r in rows)}–{max(r['run_id'] for r in rows)}; individual IDs, MC points and flags are retained in the complete JSON/CSV index."])
    return fig


def native_ratio_page(rows):
    rings=[r for r in rows if r['family']=='ringupdown' and r.get('native_integral_diagnostic',{}).get('A_over_D_unadjusted') is not None]
    fig=page('Ring OFF area relative to the coherent drive',
             'Conditional gain-cancelling ratio | native quadratures, same run/gate/configuration, no CB slope or susceptibility fit')
    gs=fig.add_gridspec(2,2,left=.08,right=.95,bottom=.27,top=.84,wspace=.27,hspace=.38)
    for index in range(4):
        ax=fig.add_subplot(gs[index//2,index%2]);axes_style(ax)
        all_y=[]
        for validated in [True,False]:
            for dm in [3,4]:
                rs=[r for r in rings if r['drive_state_validated']==validated and r['T_for_plot_mK'] is not None and r['mechanical_demod_channel']==dm]
                if not rs:continue
                color='#137c74' if dm==3 else '#b67727';x=[];ys=[];bx=[];bl=[];bh=[]
                for r in rs:
                    d=r['native_integral_diagnostic'];T=r['T_for_plot_mK']
                    y=[d['A_over_D_unadjusted'],d['A_over_D_demod_background_alternative'],
                       d['signed_area_V2']*1e12,d['drive_denominator_V2']*1e9][index]
                    x.append(T);ys.append(y)
                    all_y.append(y)
                    if index==0 and d.get('A_over_D_complex_phase_bounds'):
                        lo,hi=d['A_over_D_complex_phase_bounds'];bx.append(T);bl.append(lo);bh.append(hi)
                ax.scatter(x,ys,s=10,facecolors=color if validated else 'none',edgecolors=color,alpha=.45,linewidths=.5)
                if bx:ax.vlines(bx,bl,bh,color=color,alpha=.14,lw=.8)
        title=['Flat sideband-mean signed A / D','Order-aware mean-background alternative A / D',
               'Signed OFF PSD integral (3000 Hz half-window)','Settled coherent drive denominator'][index]
        ylabel=['Dimensionless A / D','Dimensionless A / D','OFF signed variance (10⁻¹² V²)','D (10⁻⁹ V²)'][index]
        ax.set_title(title,fontsize=10.5);ax.set_ylabel(ylabel);ax.set_xlabel('Recorded MC point (mK)')
        ax.set_xlim(left=0)
        if index==3:ax.set_yscale('log')
        else:
            lo,hi=ax.get_ylim();minimum=min(all_y) if all_y else 0.;ax.set_ylim(min(0.,minimum*1.08),max(0.,hi))
        if index<2:
            detail=ax.inset_axes([.14,.27,.62,.40]);axes_style(detail)
            for dm,color in [(3,'#137c74'),(4,'#b67727')]:
                rs=[r for r in rings if r['mechanical_demod_channel']==dm and r['T_for_plot_mK'] is not None]
                key='A_over_D_unadjusted' if index==0 else 'A_over_D_demod_background_alternative'
                detail.scatter([r['T_for_plot_mK'] for r in rs],[r['native_integral_diagnostic'][key] for r in rs],s=7,alpha=.4,color=color)
            detail.set_xlim(0,80);detail.set_ylim(min(0.,min(all_y) if all_y else 0.),.09)
            detail.set_title('Expanded low-ratio detail; all points retained above',fontsize=6.5)
            detail.tick_params(labelsize=6)
    fig.text(.08,.158,r'$R_{native}=\frac{\int_{window}[S_{off}(f)-B(f)]\,df}{|\langle z\rangle_{ON}-\langle z\rangle_{OFF}|^2}$',fontsize=17)
    foot(fig,['Filled: coherent ON/OFF contrast verified; open: source-assumed state. Orange: distinct proxy-demod4 configuration.',
              'Bars bound missing OFF phase. Mean backgrounds avoid Welch-median bias; weak-drive gate block makes A/D ill conditioned.',
              'A/D is an unadjusted relative diagnostic, not an absolute temperature or an equipartition fit. No inverse asymmetric-PSD correction is applied.'])
    return fig


def representative_page(ids,records,summary_rows,title):
    fig=page(title,'Raw mechanical trace PSD, complex-field correlation and raw energy correlation; stated band filters are separate diagnostics')
    gs=fig.add_gridspec(len(ids),3,left=.07,right=.97,bottom=.16,top=.84,wspace=.32,hspace=.47)
    for row,rid in enumerate(ids):
        if rid not in records or not (OUT/'curves'/f'{rid}.npz').exists():continue
        r=records[rid];s=summary_rows[rid];a=np.load(OUT/'curves'/f'{rid}.npz')
        f=a['f_Hz'];p=a['PSD_V2_Hz'];t=a['tau_s']
        ax=fig.add_subplot(gs[row,0]);axes_style(ax)
        ax.plot(f,median_filter(p,5)*1e12,lw=.65,color='#27679d',label='Native field PSD')
        ax.plot(f,a['PSD_floor_V2_Hz']*1e12,color='grey',ls='--',lw=1,label='Flat floor')
        fit=r.get('asymmetric_PSD_fit',{})
        if fit.get('area') is not None:
            model=spectrum(f,fit['area'],fit['f0_Hz'],fit['beta_Hz'],fit['gamma_HWHM_Hz'])+a['PSD_floor_V2_Hz']
            ax.plot(f,model*1e12,color='#ad5a25',lw=1,label='Empirical shell shape')
        ax.set_xlim(-4000,4000);ax.set_ylim(bottom=0);ax.set_xlabel('Physical baseband offset (Hz)')
        ax.set_ylabel('PSD (10⁻¹² V²/Hz)');ax.set_title(run_label(s)+'\n'+s['state_class'],fontsize=8.5);ax.legend(fontsize=6.8,frameon=False)
        ax=fig.add_subplot(gs[row,1]);axes_style(ax)
        ax.plot(t*1e3,abs(a['field_acf']),lw=.9,label='|complex g₁|')
        fit=r['field_asymmetric_fit']
        model=fit['amplitude']*field_acf(t,fit['f0_Hz'],fit['beta_Hz'],fit['gamma_HWHM_Hz'])+fit['offset_real']+1j*fit['offset_imag']
        ax.plot(t*1e3,abs(model),lw=1,color='#ad5a25',label='Empirical field fit')
        e=r['field_exponential_fit'];ax.plot(t*1e3,e['amplitude']*np.exp(-2*np.pi*e['gamma_equivalent_Hz']*t)+e['offset'],ls='--',color='grey',lw=1,label='Exponential magnitude')
        ax.set_xlim(0,8);ax.set_ylim(0,max(.14,float(np.max(abs(a['field_acf'][t>.00015])))*1.2))
        ax.set_xlabel('Lag τ (ms)');ax.set_ylabel('Normalized field')
        shell_state='' if fit['resolved'] else ' unresolved'
        ax.set_title(f"Γexp {e['gamma_equivalent_Hz']:.0f} Hz | Γshell {fit['gamma_HWHM_Hz']:.0f} Hz{shell_state}",fontsize=9)
        ax.legend(fontsize=6.8,frameon=False)
        ax=fig.add_subplot(gs[row,2]);axes_style(ax)
        ax.plot(t*1e3,a['energy_raw_normalized'],lw=.8,color='#27679d',label='Raw E, unfiltered')
        ax.plot(t*1e3,a['energy_Isserlis_reference'],lw=.9,ls='--',color='black',label='Gaussian reference incl. mean')
        for width,color in [(600,'#137c74'),(1800,'#ad5a25')]:
            bt=a[f'band{width}_tau_s'];ax.plot(bt*1e3,a[f'band{width}_energy_raw_normalized'],lw=.65,color=color,label=f'Band σ{width} Hz')
        ax.set_xlim(0,12);ax.set_ylim(.965,max(1.18,min(2.12,float(a['energy_raw_normalized'][0])+.02)))
        ax.set_xlabel('Lag τ (ms)');ax.set_ylabel(r'$\langle E(t)E(t+\tau)\rangle/\langle E\rangle^2$')
        ax.set_title(f"Raw zero-lag {r['energy_raw_zero_ratio']:.3f}",fontsize=10);ax.legend(fontsize=6.5,frameon=False)
        detail=ax.inset_axes([.44,.25,.52,.37])
        detail.plot(t*1e3,a['energy_raw_normalized'],lw=.65,color='#27679d')
        detail.plot(t*1e3,a['energy_Isserlis_reference'],lw=.65,ls='--',color='black')
        for width,color in [(600,'#137c74'),(1800,'#ad5a25')]:
            detail.plot(a[f'band{width}_tau_s']*1e3,a[f'band{width}_energy_raw_normalized'],lw=.6,color=color)
            detail.plot(a[f'band{width}_tau_s']*1e3,a[f'band{width}_energy_Isserlis_reference'],lw=.6,ls=':',color=color)
        detail.set_xlim(.4,10);detail.set_ylim(.985,1.13);detail.tick_params(labelsize=5.7)
        detail.set_title('Long-lag detail',fontsize=6);detail.grid(alpha=.12)
    foot(fig,['Field PSD/ACF subtract the mean per burst; raw energy is squared before any mean/background subtraction.',
              'Shell/exponential Γ are descriptive. Insets add dotted Gaussian references recalculated after each stated band filter.',
              'Finite-band empirical shape fit is shown only to compare profiles; its extrapolated area is excluded from the temperature analysis.'])
    return fig


def direct_page(records,rows):
    fig=page('Ring transients: what is resolved and what is ambiguous',
             'Squared distance from the settled complex plateau; repeated fit windows, physical-proxy evidence where available')
    gs=fig.add_gridspec(2,2,left=.08,right=.96,bottom=.17,top=.84,wspace=.27,hspace=.38)
    proxy_file=OUT/'proxy_audit.json'
    proxy={} if not proxy_file.exists() else {r['run_id']:r for r in json.loads(proxy_file.read_text())['records']}
    for k,rid in enumerate([239,1509,218,219]):
        if rid not in records:continue
        r=records[rid];a=np.load(OUT/'curves'/f'{rid}.npz');ax=fig.add_subplot(gs[k//2,k%2]);axes_style(ax)
        for b in r.get('direct_envelope_fits',[]):
            i=b['burst_index'];t=a[f'direct_{i}_time_s'];v=a[f'direct_{i}_distance_power_V2'];noise=float(a[f'direct_{i}_noise_variance_V2'])
            color=['#ad5a25','#27679d','#137c74'][i%3]
            ax.plot(t*1e3,gaussian_filter1d(v,1.5)/noise,color=color,lw=.8,label=f"burst{i} {b.get('direction','?')} | {'fit' if b['resolved'] else 'unresolved'}")
            for fit in b.get('window_fits',[]):
                if not fit['resolved']:continue
                start=b['switch_candidate_s'];mask=(t>=start+fit['fit_window_s'][0])&(t<=start+fit['fit_window_s'][1])
                model=1+fit['initial_excess_over_noise']*np.exp(-2*(t[mask]-start)/fit['tau_amplitude_s'])
                ax.plot(t[mask]*1e3,model,color=color,lw=.7,ls='--',alpha=.8)
        ax.set_xlim(0,25);ax.set_yscale('log');ax.set_ylim(.3,500)
        ax.axhline(1,color='grey',ls=':',lw=.8);ax.set_title(run_label(rows[rid]),fontsize=10)
        if rid in proxy:
            for b in proxy[rid]['bursts']:
                if b['proxy_transition_saved_s'] is not None:
                    color=['#ad5a25','#27679d','#137c74'][b['burst_index']%3]
                    ax.axvline(b['proxy_transition_saved_s']*1e3,color=color,lw=.7,ls=':',alpha=.8)
        ax.set_xlabel('Saved time since burst start (ms)');ax.set_ylabel('Distance power / settled variance')
        ax.legend(fontsize=7,frameon=False)
    foot(fig,['Dashed curves retain every resolved window fit. Initial maxima are candidates; many apparent rates change with window or fail to resolve.',
              '218/219 use distinct demod4/proxy5 and interpolation; coloured vertical lines mark observed physical-proxy switch edges.',
              'Trigger latency, nonlinear chirp and detuning can alter distance envelopes; these curves are not a firm intrinsic damping/Q measurement.'])
    return fig


def frequency_page():
    path=OUT/'frequency_evidence.json'
    if not path.exists():return None
    result=json.loads(path.read_text());pairs=result['comparisons'];fig=page('Raw-trace check of the physical frequency axis',
             'Fixed recorded carrier coordinates | α=0.5 and α=1 alternatives | no fitted alignment of independent acquisitions')
    gs=fig.add_gridspec(2,2,left=.08,right=.96,bottom=.25,top=.84,wspace=.28,hspace=.38)
    preferred=[(284,282),(336,333),(336,335),(1,60)]
    for k,(sid,tid) in enumerate(preferred):
        q=next((q for q in pairs if q['map_run_id']==sid and q['trace_run_id']==tid),None)
        if q is None or not q.get('alternatives'):continue
        a=np.load(OUT/f'frequency_map{sid}_trace{tid}.npz');g=a['comparison_grid_offset_Hz']
        ax=fig.add_subplot(gs[k//2,k%2]);axes_style(ax)
        ax.plot(g,a['trace_normalized_shape'],color='black',lw=1.2,label=f"trace{tid}, MC {q['trace_T_snapshot_mK']:.2f} mK")
        for alpha,color in [(.5,'#b14941'),(1.,'#27679d')]:
            label=f"map{sid}, MC {q['map_T_snapshot_mK']:.2f} mK, α={alpha:g}"
            ax.plot(g,a[f'map_alpha{str(alpha).replace(".","p")}_normalized_shape'],color=color,lw=1,label=label)
        ax.set_xlabel('Offset from trace probe + selected oscillator (Hz)');ax.set_ylabel('Unit-integral shape diagnostic')
        ax.set_title(f"run_ids {sid}/{tid} | Δgate {q['gate_delta_uV']:.1f} µV | Δt {q['start_time_gap_s']:.0f} s",fontsize=10)
        ax.legend(fontsize=6.8,frameon=False)
    fig.text(.08,.157,r'$f_{physical}=f_{probe}+f_{selected\ demod\ oscillator}+\alpha(f_{saved}-f_{saved\ anchor})$',fontsize=13)
    foot(fig,['655-bin run336 favours α=1 against333/335, but gate changed252.5 µV. Closest same-gate284/282 includes a displaced/driven stationary trace.',
              'Positive residuals are used only for shape comparison here. Primary signed areas, maps and companion spectra are unchanged.',
              'Compression, carrier provenance, physical drift and gate changes prevent a universal α conclusion.'])
    return fig


def state_page(rows):
    fig=page('Coherent displacement in stationary traces',
             'Raw energy preserves the coherent mean; ON-like stationary traces remain separate from likely-undriven traces')
    gs=fig.add_gridspec(1,2,left=.09,right=.96,bottom=.24,top=.78,wspace=.30)
    for k in range(2):
        ax=fig.add_subplot(gs[0,k]);axes_style(ax)
        for state,color in COLORS.items():
            rs=[r for r in rows if r['state_class']==state]
            x=[r['run_id'] if k==0 else r['settled_coherent_to_fluctuation_power_ratio'] for r in rs]
            y=[r['settled_coherent_to_fluctuation_power_ratio'] if k==0 else r['energy_raw_zero_ratio'] for r in rs]
            ax.scatter(x,y,s=11,alpha=.40,color=color,label=state)
        if k==0:
            ax.set_xlabel('run_id');ax.set_ylabel('Settled coherent mean-square / fluctuation variance');ax.set_yscale('log')
        else:
            ax.set_xlabel('Coherent mean-square / fluctuation variance');ax.set_xscale('log')
            ax.set_ylabel('Raw energy zero ratio <E²>/<E>²');ax.axhline(2,color='grey',ls=':',lw=1)
    offsets={280:(-40,-45),282:(40,-14),333:(-5,18),335:(10,-20),1510:(-12,18)}
    for rid in [280,282,333,335,1510]:
        r=next((r for r in rows if r['run_id']==rid),None)
        if r is None:continue
        ax=fig.axes[0];ax.annotate(f"{rid} ({r['T_for_plot_mK']:.1f} mK)",
             (rid,r['settled_coherent_to_fluctuation_power_ratio']),fontsize=7,xytext=offsets[rid],textcoords='offset points',
             ha='right' if rid==1510 else 'left',arrowprops={'arrowstyle':'-','lw':.45,'color':'grey'},clip_on=True)
    handles,labels=fig.axes[1].get_legend_handles_labels()
    fig.legend(handles,labels,fontsize=7,loc='lower center',bbox_to_anchor=(.52,.81),ncol=2,frameon=False)
    fig.text(.08,.162,'Example: stationary282 has coherent means125.3–125.8 µV, matching ring281 ON≈125.4 µV; ring281 OFF≈0.5 µV.',fontsize=10)
    fig.text(.08,.12,'The ratio1.139 in282 contrasts with2.047 in the adjacent OFF ring. Removing a field mean does not make a driven state thermal.',fontsize=10)
    foot(fig,['All plotted points retain recorded MC labels in the complete index; representative IDs and point readings are annotated above.',
              'A coherent offset can also contain electrical feedthrough. The classification is observed displacement evidence, not a reconstructed hardware log.'])
    return fig


def make_figures(excluded_run_ids=None):
    excluded=set() if excluded_run_ids is None else set(excluded_run_ids)
    summary=json.loads((OUT/'summary.json').read_text());rows=[r for r in summary['records'] if r['status']=='analysed' and r['run_id'] not in excluded]
    records={r['run_id']:r for r in read_records() if r['run_id'] not in excluded};byid={r['run_id']:r for r in rows}
    plt.rcParams.update({'font.family':'DejaVu Sans','axes.labelsize':9,'axes.titlesize':10})
    yield method_page(summary)
    if not rows:return
    yield rates_page(rows)
    yield native_ratio_page(rows)
    ids=[i for i in [239,333] if i in byid]
    if ids:yield representative_page(ids,records,byid,'OFF ring and stationary quadrature trace')
    ids=[i for i in [280,335] if i in byid]
    if ids:yield representative_page(ids,records,byid,'Driven and low-displacement stationary traces')
    if all(i in records for i in [239,1509,218,219]):yield direct_page(records,byid)
    yield state_page(rows)
    f=frequency_page()
    if f is not None:yield f


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--pdf',action='store_true');parser.add_argument('--preview',action='store_true')
    args=parser.parse_args()
    if args.preview:(OUT/'preview').mkdir(exist_ok=True)
    pdf=PdfPages(OUT/'CD11_D7_C1_March_v4_trace_analysis.pdf') if args.pdf else None
    try:
        for i,fig in enumerate(make_figures(),1):
            if args.preview:fig.savefig(OUT/'preview'/f'page_{i:02d}.png',dpi=120)
            if pdf:pdf.savefig(fig)
            plt.close(fig)
            print('page',i,flush=True)
    finally:
        if pdf:pdf.close()


if __name__=='__main__':main()
