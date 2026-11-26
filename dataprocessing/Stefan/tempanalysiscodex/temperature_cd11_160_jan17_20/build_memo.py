"""Separate PDF for the second160MHz temperature series,17-20January2025."""
from datetime import datetime
import json
import re
from pathlib import Path
import shutil
import textwrap
import csv

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.text import Text
from local_fits import model,background,lorentzian

ROOT=Path(__file__).resolve().parent
WORKSPACE=ROOT.parents[2]
OUT=WORKSPACE/'output/pdf/temp analysis 160M 17-20 Jan2025'
FIGURES=ROOT/'figures'
SAVE_PREVIEWS=True
TEMPERATURE_LIMIT=None
plt.rcParams.update({'font.size':9,'axes.titlesize':10,'axes.labelsize':9,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'figure.facecolor':'white','savefig.facecolor':'white','pdf.fonttype':42})


def read(path):return json.loads(Path(path).read_text(encoding='utf-8'))


def page(title,subtitle=None):
    fig=plt.figure(figsize=(11.69,8.27))
    fig.text(.06,.956,title,fontsize=18,weight='bold',color='#173c55',va='top')
    if subtitle:fig.text(.06,.915,subtitle,fontsize=9.5,va='top')
    return fig


def prose(fig,y,text,size=10,width=136):
    lines=[]
    for p in text.split('\n'):lines+=textwrap.wrap(p,width=width) or ['']
    fig.text(.06,y,'\n'.join(lines),fontsize=size,va='top',linespacing=1.4)
    return y-len(lines)*.022


def finish(pdf,fig,name):
    scope=f' | steps <= {TEMPERATURE_LIMIT:g} mK' if TEMPERATURE_LIMIT is not None else ''
    fig.text(.06,.027,'CD11_D7_C1 part2 | second series |17-20January2025'+scope+' | read-only database analysis',fontsize=7.5,color='#666666')
    fig.text(.945,.027,str(pdf.get_pagecount()+1),fontsize=8,ha='right')
    fig.canvas.draw()
    for artist in fig.findobj(match=Text):
        text=artist.get_text()
        text=re.sub(r'\b(The|All|all|of|and|with|at|in|only|by|times|over|from|to|for|near|within|between|contain|span|spans|error|range|about|Runs|runs|run_id|CB|frame|number|numbers|Seven|named|retain|recorded|saved|checked|match|matched|cropped|degree|scale|factor)(?=\d)',r'\1 ',text)
        text=re.sub(r'(?<=\d)(?![eE][+-]?\d)(?=[A-Za-z])',' ',text)
        text=re.sub(r'\b([123]) D\b',r'\1D',text)
        text=text.replace('andHWHM','and HWHM')
        text=text.replace('January2025','January 2025').replace('saved-axisHz','saved-axis Hz').replace('savedHz','saved Hz').replace('freshCB','fresh CB').replace('spectralQ','spectral Q').replace('ringdownQ','ringdown Q')
        text=text.replace('PSD(','PSD (').replace('G(uS)','G (uS)').replace('ch06(','ch06 (')
        text=re.sub(r'\b(uses|across|exponent|interval|conditional|stable|max)(?=\d)',r'\1 ',text)
        text=re.sub(r'(?<=;)(?=\d)',' ',text)
        text=re.sub(r'(?<!\d):(?=\d)',': ',text)
        artist.set_text(text)
    renderer=fig.canvas.get_renderer()
    for artist in fig.texts:
        if artist.get_position()[1]>.94:
            bbox=artist.get_window_extent(renderer)
            if bbox.x1>.955*fig.bbox.width:
                artist.set_fontsize(artist.get_fontsize()*(.895*fig.bbox.width/bbox.width))
    pdf.savefig(fig)
    if SAVE_PREVIEWS:fig.savefig(FIGURES/(name+'.png'),dpi=125)
    plt.close(fig)
    if pdf.get_pagecount()%10==0:print('PDF pages',pdf.get_pagecount(),flush=True)


def date(r):return datetime.fromisoformat(r['start_local'])


def colour(r):
    if r.get('T_mean_mK') is not None:
        return plt.cm.viridis(np.clip((r['T_mean_mK']-60.)/140.,0,1))
    return plt.cm.viridis(np.clip((date(r).timestamp()-datetime.fromisoformat('2025-01-17T00:00:00+01:00').timestamp())/(4*86400),0,1))


def time_axis(ax):
    ax.xaxis.set_major_locator(mdates.AutoDateLocator(minticks=4,maxticks=7))
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%d Jan\n%H:%M',tz=date({'start_local':'2025-01-17T00:00:00+01:00'}).tzinfo))
    ax.grid(alpha=.18)


def plot_scaling(ax,rows,xkind='time',legend=True,audit=None):
    reviews={r['run_id'] for r in audit['review_records']} if audit else set()
    for r in rows:
        x=date(r) if xkind=='time' else r['T_mean_mK']
        if x is None or r['CB_scaled_area_W_V2_S2'] is None:continue
        c=colour(r);a=r['CB_scaled_area_W_V2_S2']*1e9
        lo,hi=np.array(r['CB_slope_model_range'])*1e9
        ax.vlines(x,lo,hi,color=c,alpha=.20,lw=7)
        b0,b1=np.array(r['CB_background_model_range'])*1e9
        ax.vlines(x,b0,b1,color='#4d4d4d',alpha=.6,lw=2)
        marker='D' if r['source_amplitude_ambiguity'] else ('x' if r['run_id'] in reviews else 'o')
        terr=None if xkind=='time' else np.array([[x-r['T_min_mK']],[r['T_max_mK']-x]])
        ax.errorbar(x,a,yerr=r['CB_scaled_SEM_W_V2_S2']*1e9,xerr=terr,color=c,marker=marker,
                    mfc='white' if r['source_amplitude_ambiguity'] else c,ms=4,capsize=2,lw=.6)
    ax.set_ylabel(r'$C_G=A_{th}/|dG/dV_g|^2$ (nW$\cdot$Vg$^2$/S$^2$)')
    if xkind=='time':time_axis(ax);ax.set_xlabel('Acquisition start, Europe/Paris')
    else:ax.set_xlabel('Measured MC plate temperature (mK)');ax.grid(alpha=.18)
    if legend:
        from matplotlib.lines import Line2D
        handles=[Line2D([],[],marker='o',color='#267080',ls='',label='Measured area / measured CB slope squared'),
                 Line2D([],[],marker='D',mfc='white',color='#267080',ls='',label='Source-amplitude review:2737/2740')]
        ax.legend(handles=handles,fontsize=8,loc='upper left')


def temperature_pages(pdf,rows,cal,audit):
    gg=audit['primary_groups'];fits=audit['primary_fits'];power=fits['power_law']['parameters']
    reviews={r['run_id']:r for r in audit['review_records']}
    long=audit['sensitivity_scenarios'][-1]
    T=np.array([g['T_mean_mK'] for g in gg]);C=np.array([g['C_mean_nW_V2_S2'] for g in gg]);se=np.array([g['C_group_SEM'] for g in gg])
    count=len(rows);primary_count=len(audit['primary_records']);long_count=long['n_spectra']
    maximum_step=max(g['temperature_group_mK'] for g in gg)
    xmaximum=maximum_step+15
    tx=np.linspace(0,xmaximum,500);positive=tx>0
    ylabel=r'$C_G=A_{th}/|dG/dV_g|^2$ (nW$\cdot$Vg$^2$/S$^2$)'

    fig=page('Temperature steps and the measurement sequence',
             'Exact MC plate sample times | spectra and their immediately preceding CB scans')
    axes=fig.subplots(2,1);fig.subplots_adjust(left=.1,right=.95,bottom=.30,top=.82,hspace=.4)
    q=np.load(ROOT/'temperature/samples.npz');ts=q['times_utc_s']
    tz=date(rows[0]).tzinfo
    dates=[datetime.fromtimestamp(v,tz) for v in ts]
    logged=q['temperature_mK'].copy()
    if TEMPERATURE_LIMIT is not None:
        # Leave gaps where omitted high-temperature acquisitions occurred.
        logged[logged>TEMPERATURE_LIMIT+max(3.,.05*TEMPERATURE_LIMIT)]=np.nan
    axes[0].plot(dates,logged,lw=.9,color='#465c6a',label='MC plate log'+(' within selected range' if TEMPERATURE_LIMIT is not None else ''))
    tm={r['run_id']:r for r in read(ROOT/'temperature/per_run_temperatures.json')}
    for r in rows:
        c=cal[str(r['run_id'])];x=date(r);y=r['T_mean_mK'];stats=tm[r['run_id']]['acquisition_stats']
        if stats['valid_completion_timestamp']:
            axes[0].plot([x,datetime.fromisoformat(stats['end_local'])],[y,y],color=colour(r),lw=2.5,alpha=.8)
        axes[0].plot(x,y,marker='x' if r['run_id'] in reviews else ('s' if r['undriven_frames']==800 else 'o'),ms=4,color=colour(r))
        tc=tm[c['conductance_run_id']]
        axes[0].plot(datetime.fromisoformat(tc['start_local']),tc['T_start_mK'],'+',color='#6c2628',ms=4,alpha=.65)
    axes[0].set_ylabel('MC plate temperature (mK)');axes[0].legend(fontsize=8)
    plot_scaling(axes[1],rows,legend=False,audit=audit)
    for ax in axes:time_axis(ax)
    axes[0].set_xlim(datetime.fromisoformat('2025-01-17T13:00:00+01:00'),datetime.fromisoformat('2025-01-20T05:00:00+01:00'))
    axes[1].set_xlim(axes[0].get_xlim())
    sequence='Only acquisitions at steps up to 140 mK are displayed; the omitted 160 and 200 mK intervals leave gaps in the temperature trace.' if TEMPERATURE_LIMIT is not None else 'The plate is stepped upward through 100, 120, 140, 160 and 200 mK, then cooled through 80 mK to about 61-66 mK.'
    prose(fig,.20,f'Top: bars span the recorded acquisition intervals; squares mark 800-frame maps, crosses mark review records, and small plus signs mark preceding CB scans. {sequence} All {count} retained CB scans match the spectrum start temperature.',size=9)
    prose(fig,.105,'CSV audit: 5,759 valid samples; actual gaps 59-61 s, no timezone discrepancies or gaps above 90 s. One blank grid row does not create a sample gap. Run 2773 has no valid completion timestamp and is shown at its start temperature only.',size=8.5)
    finish(pdf,fig,'temperature_01_steps')

    fig=page('Actual corrected area versus measured temperature',
             f'All {count} retained spectra shown | primary group means use {primary_count} acquisitions passing acquisition/configuration checks')
    ax=fig.add_axes([.1,.29,.84,.54]);plot_scaling(ax,rows,xkind='temperature',legend=False,audit=audit)
    ax.errorbar(T,C,yerr=se,fmt='s',color='#202d3b',ms=6,capsize=4,label='Group means; run-scatter SEM')
    anchor=next(g for g in gg if g['temperature_group_mK']==100.)
    ax.plot(tx,tx*anchor['C_mean_nW_V2_S2']/anchor['T_mean_mK'],'--',color='#747474',label='Proportional-T guide, anchored at 100 mK')
    ax.plot(tx,power['amplitude_at_100mK']*(tx/100.)**power['exponent'],color='#b44338',lw=1.5,
            label=f"Group power fit: exponent {power['exponent']:.2f}")
    for r in audit['review_records']:
        offset={2676:(10,-23),2737:(8,-16),2740:(13,14),2743:(16,-18),2761:(8,-16),2773:(-12,-18)}[r['run_id']]
        ax.annotate(f"#{r['spectrum_number']}",(r['T_mean_mK'],r['C_nW_V2_S2']),xytext=offset,textcoords='offset points',fontsize=7,
                    arrowprops={'arrowstyle':'-','lw':.4,'color':'#555555'})
    for r in rows:
        if r['undriven_frames']==800 and r['run_id'] not in reviews:
            offset={2658:(-28,24),2758:(-28,18),2796:(12,4)}.get(r['run_id'],(8,8))
            ax.annotate(f"#{r['spectrum_number']}",(r['T_mean_mK'],r['CB_scaled_area_W_V2_S2']*1e9),xytext=offset,textcoords='offset points',fontsize=7,
                        arrowprops={'arrowstyle':'-','lw':.4,'color':'#555555'})
    ax.set(xlim=(0,xmaximum),ylim=(0,5.1));ax.legend(fontsize=8,loc='upper left')
    prose(fig,.215,'Coloured circles: eligible acquisitions. Crosses and open diamonds: review records retained in the plot and atlas. Thin vertical bars: within-run block SEM. Horizontal bars: plate range during acquisition. Pale vertical ranges: CB derivative models; dark ranges: quadratic-background windows. These model ranges are not confidence intervals.',size=8.5)
    prose(fig,.115,'Black squares average independent acquisitions equally at each observed step, using actual mean temperatures. Their SEM includes repeat-to-repeat scatter. The lowest group is the measured 61-66 mK cooling tail. Neither 800 frames nor small within-run bars make one CB calibration equivalent to five independent calibrations.',size=8.5)
    finish(pdf,fig,'temperature_02_area')

    fig=page('Equipartition comparison: group means and longer spectra',
             'For fixed transduction and a thermalized harmonic mode, integrated motion power is proportional to T')
    axes=fig.subplots(1,2);fig.subplots_adjust(left=.1,right=.95,bottom=.29,top=.82,wspace=.32)
    axes[0].errorbar(T,C/T,yerr=se/T,fmt='o-',color='#224f70',capsize=3,label=f'{primary_count} eligible acquisitions')
    lt=np.array([g['T_mean_mK'] for g in long['groups']]);lc=np.array([g['C_mean_nW_V2_S2'] for g in long['groups']])
    axes[0].plot(lt,lc/lt,'s--',color='#b78b27',label=f'{long_count} stable 800-frame maps')
    axes[0].axhline(anchor['C_over_T'],color='grey',ls=':',label='Constant C/T guide (100 mK anchor)')
    axes[0].set(xlabel='Measured MC temperature (mK)',ylabel='C / T (nW Vg^2 / S^2 / mK)',xlim=(50,xmaximum));axes[0].legend(fontsize=7.4);axes[0].grid(alpha=.18)
    axes[1].errorbar(T,C,yerr=se,fmt='o',color='#224f70',capsize=3,label='All eligible group means')
    for g in long['groups']:
        axes[1].errorbar(g['T_mean_mK'],g['C_mean_nW_V2_S2'],yerr=g['C_group_SEM'],fmt='s',mfc='white',color='#b78b27',capsize=2)
        axes[1].annotate('#'+str(g['spectrum_numbers'][0]),(g['T_mean_mK'],g['C_mean_nW_V2_S2']),xytext=(4,4),textcoords='offset points',fontsize=7)
    axes[1].plot(tx,tx*fits['proportional_T']['parameters']['slope_per_mK'],'--',color='#224f70',label='Proportional-T fit to all groups')
    axes[1].plot(tx,tx*long['fits']['proportional_T']['parameters']['slope_per_mK'],'--',color='#b78b27',label='Proportional-T fit to long maps')
    axes[1].set(xlabel='Measured MC temperature (mK)',ylabel=ylabel,xlim=(0,xmaximum),ylim=(0,3.6 if TEMPERATURE_LIMIT is None else 2.7));axes[1].legend(fontsize=7.4);axes[1].grid(alpha=.18)
    lp=long['fits']['power_law']['parameters'];ci=power['exponent_conditional95_interval'];lci=lp['exponent_conditional95_interval']
    long_consistency='compatible with 1' if lci[0]<=1<=lci[1] else 'not including 1'
    prose(fig,.215,f"All eligible groups give C proportional to T^{power['exponent']:.2f}, with conditional 95% interval {ci[0]:.2f}-{ci[1]:.2f}. C/T at {maximum_step:g} mK is {audit['C_over_T_high_to_low_ratio']:.2f} times its lowest-group value. The {long_count} stable long maps alone give exponent {lp['exponent']:.2f} ({lci[0]:.2f}-{lci[1]:.2f}), {long_consistency} under this conditional fit.",size=9)
    long_note='The long-map comparison is a pre-existing acquisition-count subset, not the primary estimate. It has one run per temperature; run 2676 (#15) is omitted from this fit by the existing plate-step criterion and remains in the atlas. These within-run bars omit shared CB/gain systematics, so the long-only trend does not establish a mode thermometer.' if TEMPERATURE_LIMIT is not None else 'The long-map comparison is a pre-existing acquisition-count subset, not the primary estimate. It has one run per temperature and depends strongly on run 2733 (#34): its corrected area is about 50% higher than the other 200 mK repeats. These within-run bars omit shared CB/gain systematics, so the long-only trend does not establish a mode thermometer.'
    prose(fig,.12,long_note,size=8.8)
    finish(pdf,fig,'temperature_03_equipartition')

    fig=page('Scaling models and calibration sensitivity',
             f"{len(gg)} temperature-group means; conditional intervals do not include common detection-gain uncertainty")
    ax=fig.add_axes([.38,.30,.55,.52]);scenarios=[{'label':'Primary: cubic +/-100 uV','fits':fits}]+audit['sensitivity_scenarios']
    for i,s in enumerate(scenarios):
        p=s['fits']['power_law']['parameters'];lo,hi=p['exponent_conditional95_interval'];col='#2d6588' if i<7 else '#b38435'
        ax.errorbar(p['exponent'],i,xerr=np.array([[p['exponent']-lo],[hi-p['exponent']]]),fmt='o',color=col,ms=4,capsize=2)
    ax.set_yticks(range(len(scenarios)));ax.set_yticklabels([s['label'].replace('CB ','').replace('background','BG') for s in scenarios],fontsize=8)
    ax.invert_yaxis();ax.axvline(1,color='grey',ls='--');ax.set_xlabel('Power-law exponent p in C proportional to T^p');ax.grid(axis='x',alpha=.18)
    affine=fits['affine_T']['parameters'];pp=fits['proportional_T']['parameters']
    prose(fig,.23,f"Primary equal-group fits: proportional C={pp['slope_per_mK']:.4f} T, RMSE {fits['proportional_T']['RMSE']:.3f}; affine C={affine['intercept']:.3f}+{affine['slope_per_mK']:.4f} T, RMSE {fits['affine_T']['RMSE']:.3f}; power law p={power['exponent']:.3f}, RMSE {fits['power_law']['RMSE']:.3f}. Units: C in nW Vg^2/S^2 and T in mK. An affine offset is descriptive; it is not an identified background or mode-temperature offset.",size=8.8)
    slope_p=[s['fits']['power_law']['parameters']['exponent'] for s in audit['sensitivity_scenarios'][:6]]
    weighted=audit['group_SEM_weighted_fits']['power_law']['parameters']['exponent']
    background_p=[s['fits']['power_law']['parameters']['exponent'] for s in audit['sensitivity_scenarios'][6:8]]
    prose(fig,.115,f"CB derivative choices give point-estimate exponents {min(slope_p):.2f}-{max(slope_p):.2f}; quadratic background windows give {min(background_p):.2f}-{max(background_p):.2f}. Weighting groups by repeat-scatter SEM gives p={weighted:.2f}. The wider uncertainty from CB models is distinct from the plotted conditional fit intervals. A common frequency-axis multiplier changes amplitudes, not p.",size=8.6)
    finish(pdf,fig,'temperature_04_sensitivity')

    fig=page('Records flagged for the temperature fit',
             f"All {len(reviews)} remain in the spectrum atlas and in the retained-data temperature plot")
    cells=[]
    for r in audit['review_records']:
        brief={'Plate range exceeds max(3 mK, 5% mean) during acquisition':'Plate changes during acquisition',
               'Plate step in preceding 20 minutes':'Recent plate-temperature step',
               '10 mV name disagrees with 20 mV saved source':'10/20 mV source ambiguity',
               'Missing/invalid completion timestamp: only start temperature is known':'Missing completion; start temperature only'}
        cells.append([str(r['spectrum_number']),str(r['run_id']),f"{r['T_mean_mK']:.2f}",
                      f"{r['T_min_mK']:.2f}-{r['T_max_mK']:.2f}",
                      '\n'.join(brief.get(reason,reason) for reason in r['review_reasons'])])
    ax=fig.add_axes([.06,.43,.89,.4]);ax.axis('off')
    table=ax.table(cellText=cells,colLabels=['#','run_id','Mean/start T (mK)','Plate range (mK)','Reason'],cellLoc='left',loc='center',colWidths=[.05,.1,.16,.18,.51])
    table.auto_set_font_size(False);table.set_fontsize(9);table.scale(1,3.3)
    for (i,j),cell in table.get_celld().items():
        cell.set_edgecolor('#d7dee4')
        if i==0:cell.set_facecolor('#173c55');cell.get_text().set_color('white')
        elif i%2==0:cell.set_facecolor('#f1f5f7')
    prose(fig,.35,'Primary eligibility requires valid acquisition endpoints, full plate-log coverage, fresh same-temperature CB calibration, unambiguous recorded source amplitude, and plate range no greater than max(3 mK, 5% mean) both during acquisition and in the preceding 20 minutes. These are plate-log/configuration criteria; no fitted amplitude, SNR or agreement with a desired scaling is used.',size=9)
    prose(fig,.20,f'Removing the lookback rule adds the recent-step records with otherwise valid acquisitions. A tighter max(1 mK, 2%) stability rule and an all-{count}-record fit are shown in the sensitivity plot. The 61-66 mK group still contains gradual cooling; a stable plate log alone does not demonstrate mode equilibration.',size=9)
    prose(fig,.115,'The CB/spectrum check compares starting plate temperatures because the CB scan precedes acquisition. It cannot calibrate a change in transduction during a long record that crosses a temperature step. No guessed factor-of-four correction is applied to the two source-name conflicts.',size=9)
    finish(pdf,fig,'temperature_05_review')

    fig=page('Unscaled area, transduction and spectral width',
             'How the measured CB correction contributes to the temperature trend')
    axes=fig.subplots(1,3);fig.subplots_adjust(left=.09,right=.95,bottom=.29,top=.82,wspace=.37)
    for r in rows:
        x=r['T_mean_mK'];col=colour(r);c=cal[str(r['run_id'])];marker='x' if r['run_id'] in reviews else 'o'
        axes[0].errorbar(x,r['primary_area_W_savedaxis']*1e12,yerr=r['area_block_SEM_W_savedaxis']*1e12,fmt=marker,color=col,ms=3,capsize=1)
        axes[1].plot(x,abs(c['local_slope']['slope_S_per_V']),marker,color=col,ms=3)
        axes[2].plot(x,r['pooled_fit']['gamma_HWHM_Hz'],marker,color=col,ms=3)
    axes[0].set_ylabel('Unscaled thermal area (pW)');axes[1].set_ylabel('|dG/dVg| (S/V)');axes[2].set_ylabel('Lorentzian HWHM (saved Hz)')
    for ax in axes:ax.set_xlabel('Measured MC temperature (mK)');ax.grid(alpha=.18)
    prose(fig,.215,'The unscaled thermal area rises to about 120 mK, then decreases. The measured CB derivative also falls, so its inverse-square correction changes the comparison substantially. Each derivative is measured at the actual gate immediately before the spectrum; it does not fix the unknown RF voltage transfer during mechanical readout.',size=9)
    widths=[r['pooled_fit']['gamma_HWHM_Hz'] for r in rows];qs=[r['Q_spectral_if_frequency_factor1']/1e6 for r in rows]
    prose(fig,.115,f'The fitted spectral halfwidth generally increases with temperature. It includes damping, frequency fluctuations and drift. Without complex ring traces in this date window, it is not an independent intrinsic decay-rate measurement. For offset factor 1, the observed {min(widths):.0f}-{max(widths):.0f} Hz widths correspond to spectral Q about {min(qs):.2f}-{max(qs):.2f} million; factor 0.5 doubles these Q values.',size=8.8)
    finish(pdf,fig,'temperature_06_components')


def main(save_previews=True,output_name=None,max_temperature_step=None):
    global SAVE_PREVIEWS,TEMPERATURE_LIMIT,FIGURES
    SAVE_PREVIEWS=save_previews
    TEMPERATURE_LIMIT=max_temperature_step
    if max_temperature_step is not None:FIGURES=ROOT/f'figures_up_to_{max_temperature_step:g}mK'
    OUT.mkdir(parents=True,exist_ok=True);FIGURES.mkdir(exist_ok=True)
    records=read(ROOT/'spectra/analysis_summary.json')
    if max_temperature_step is not None:
        from temperature_scaling import STEPS
        records=[r for r in records if r.get('T_mean_mK') is not None and
                 STEPS[np.argmin(abs(STEPS-r['T_mean_mK']))]<=max_temperature_step]
    rows=[r for r in records if r['present']]
    overview=read(ROOT/'analysis_overview.json');validation=read(ROOT/'validation.json')
    inv=read(ROOT/'inventory/inventory_summary.json');index={r['run_id']:r for r in inv['spectra']}
    cal=read(ROOT/'conductance/calibrations.json')['calibrations'];temp=read(ROOT/'temperature/status.json')
    available=temp['temperature_available']
    scaling_dir=ROOT/'temperature/scaling' if max_temperature_step is None else ROOT/f'temperature/scaling_up_to_{max_temperature_step:g}mK'
    audit=read(scaling_dir/'scaling_audit.json') if available else None
    if max_temperature_step is not None:
        assert available and audit['user_requested_max_temperature_step_mK']==max_temperature_step
        assert {r['run_id'] for r in rows}=={r['run_id'] for r in audit['all_records']}
    count=len(rows);candidates=len(records);empty=candidates-count;frames=sum(r['undriven_frames'] for r in rows)
    long_count=sum(r['undriven_frames']==800 for r in rows)
    full_intervals=sum(r.get('valid_temperature_acquisition_endpoint',False) for r in rows)
    overview=dict(overview)
    overview['HWHM_range_saved_Hz']=[min(r['pooled_fit']['gamma_HWHM_Hz'] for r in rows),max(r['pooled_fit']['gamma_HWHM_Hz'] for r in rows)]
    overview['area_range_pW_savedaxis']=[min(r['primary_area_W_savedaxis'] for r in rows)*1e12,max(r['primary_area_W_savedaxis'] for r in rows)*1e12]
    overview['CB_scaled_range_nW_V2_S2']=[min(r['CB_scaled_area_W_V2_S2'] for r in rows)*1e9,max(r['CB_scaled_area_W_V2_S2'] for r in rows)*1e9]
    selected_ids={r['run_id'] for r in rows}
    checked=[r for r in validation['runs'] if r['run_id'] in selected_ids]
    checked_rows=sum(r['saved_rows_verified'] for r in checked)
    partner_error=max(r['partner_relative_error'] for r in checked)
    default_name=(f'CD11_D7_C1_160MHz_second_temperature_series_up_to_{max_temperature_step:g}mK.pdf' if max_temperature_step is not None else
                  ('CD11_D7_C1_160MHz_second_temperature_series_2025-01-17_to_20_with_temperature_log.pdf' if available
                   else 'CD11_D7_C1_160MHz_second_temperature_series_2025-01-17_to_20.pdf'))
    pdfpath=OUT/(output_name or default_name)
    scope=f' | steps up to {max_temperature_step:g} mK' if max_temperature_step is not None else ''
    if audit:
        primary_count=len(audit['primary_records']);group_count=len(audit['primary_groups']);review_count=len(audit['review_records'])
        stable_long=audit['sensitivity_scenarios'][-1];long_power=stable_long['fits']['power_law']['parameters']
    with PdfPages(pdfpath) as pdf:
        fig=page('160MHz mode: second temperature series',
                 'CD11_D7_C1_part2.db |17-20January2025 | mechanical mode near164.049MHz'+scope)
        y=.85
        y=prose(fig,y,f'A separate analysis of {candidates} candidate spectrum maps: {count} contain saved data and {empty} are empty. All {frames:,} undriven frames and all 1,310 saved frequency bins per retained frame are used. Every undriven slice is fitted; no thermal-SNR cut selects these records.')-.02
        if max_temperature_step is not None:
            y=prose(fig,y,f'User-requested version restricted to temperature steps through {max_temperature_step:g} mK. Spectra #23-34 (160 and 200 mK) are omitted from plots, fits and atlas. All measurements within the retained 140 mK step, including its small fluctuations about 140 mK, are kept. Original spectrum numbers and run_ids are preserved.',size=9.5)-.02
        y=prose(fig,y,f"The narrow mechanical peak has fitted halfwidths of{overview['HWHM_range_saved_Hz'][0]:.1f}-{overview['HWHM_range_saved_Hz'][1]:.1f} saved-axisHz. Background-subtracted areas span{overview['area_range_pW_savedaxis'][0]:.3f}-{overview['area_range_pW_savedaxis'][1]:.3f}pW on that axis. The measured CB-slope-corrected area spans{overview['CB_scaled_range_nW_V2_S2'][0]:.3f}-{overview['CB_scaled_range_nW_V2_S2'][1]:.3f}nW Vg^2/S^2. These are relative motion proxies, not an absolute thermometer.")-.02
        y=prose(fig,y,'Every populated spectrum has an immediately preceding measured CB scan. The database field called area_under_lorentzian_scaled_by_slope equals A/s, not A/s^2. This memo recomputes A/|dG/dVg|^2 from the local measured derivative. The broad, curved noise floor is fitted separately from the narrow mechanical response.')-.02
        if available:
            p=audit['primary_fits']['power_law']['parameters'];ci=p['exponent_conditional95_interval']
            high=max(g['temperature_group_mK'] for g in audit['primary_groups'])
            y=prose(fig,y,f"The supplied MC log covers all {count} retained populated spectra: {full_intervals} full acquisition intervals and {count-full_intervals} start-only record. Actual plate temperatures span about 61-{high:g} mK. All {count} preceding CB scans match starting plate temperatures. The primary scaling fit uses {primary_count} acquisitions across {group_count} groups; {review_count} settling/source/endpoint review records remain visible.")-.02
            y=prose(fig,y,f"The corrected area rises with temperature. Eligible group means give a power-law exponent {p['exponent']:.2f} (conditional 95% interval {ci[0]:.2f}-{ci[1]:.2f}). The {stable_long['n_spectra']} stable 800-frame maps alone give exponent {long_power['exponent']:.2f}. CB derivative and repeat-to-repeat differences remain material; neither comparison establishes absolute mode temperature.")-.02
        else:
            y=prose(fig,y,'Temperature linkage is pending the MC plate log for17-20January2025. The earlier CSV covers only1-5January. Target experiment names contain no plate-temperature labels, and the saved temperature channels refer to Zurich electronics, not the refrigerator. Areas are therefore plotted versus acquisition time; no temperature exponent or mode temperature is inferred.')-.02
        y=prose(fig,y,f'The {candidates} retained target acquisitions are undriven and the mechanical output is recorded disabled. There is no same-run driven ruler in this set. No ringup/down or quadrature-time-trace records occur in the requested dates. Consequently there is no independent ringdown/field-ACF decay estimate for this series.')-.02
        prose(fig,y,'Runs2737 and2740 are named10mV-source spectra but retain20mV recorded source settings; both are marked for review. Saved frequency coordinates are absolute and differ from the first January series. Physical frequency conversion is kept explicit rather than inheriting its earlier factor1/2.',size=9.5)
        finish(pdf,fig,'01_overview')

        fig=page('Thermal area, background and CB correction',
                 'All frames enter the estimate; background subtraction is in saved PSD power')
        prose(fig,.86,'Primary fit: a narrow Lorentzian plus a positive quadratic smooth background within+/-1,500 savedHz of the resonance. Fitting the full27kHz span with one Lorentzian absorbs the broad noise floor; the mechanical linewidth is therefore determined locally. Background-window sensitivity and full-band maps remain available for inspection.')
        fig.text(.09,.72,r'$P(f)=B_{quad}(f)+H/[1+((f-f_0)/\gamma)^2],\qquad A_{th}=\pi H\gamma$',fontsize=17)
        prose(fig,.65,'A positive Bernstein polynomial supplies the pooled background. For each40-frame block, the centre and linewidth are learned from the opposite parity of frames. Signed linear Lorentzian amplitudes and background coefficients are then fitted to the held-out frames. Their mean is the primary area, with SEM from40-frame block means.')
        fig.text(.09,.50,r'$C_G=\frac{\langle A_{th}\rangle}{s_G^2},\qquad s_G=|dG/dV_g|_{V_g=\mathrm{ch06}}$',fontsize=20)
        prose(fig,.43,'The local cubic derivative uses+/-100uV of the actual post-tuning gate in the preceding measured CB scan. Linear/cubic50/100/200uV fits show derivative-model dependence. Frequency-dependent RF gain, source voltage, gate-to-displacement coupling and effective mass remain uncalibrated; C_G is a relative conductance proxy.')
        prose(fig,.285,'All individual slices also receive free Lorentzian centre/width fits as diagnostics. The frequency-adjusted time average shifts each slice by the centre learned from independent frames, then averages in power. A freely fitted positive area is not used to select good slices or replace the signed mean.')
        prose(fig,.16,'Background alternatives: quadratic fits over+/-1,000 and+/-2,000 savedHz; linear and constant backgrounds are additional stress checks. Thin point bars show block SEM. Pale bands show local derivative choices, and dark bands show quadratic fit-window choices; neither model range is a confidence interval.',size=9)
        finish(pdf,fig,'02_method')

        fig=page('Acquisition sequence and calibration position',
                 'Acquisition count, gate position and independently measured CB derivative')
        axes=fig.subplots(3,1);fig.subplots_adjust(left=.1,right=.95,bottom=.15,top=.83,hspace=.45)
        for r in rows:
            c=cal[str(r['run_id'])];x=date(r)
            axes[0].plot(x,r['undriven_frames'],'o',color=colour(r),ms=4)
            axes[1].plot(x,c['gate_V_used'],'o',color=colour(r),ms=4)
            axes[2].plot(x,abs(c['local_slope']['slope_S_per_V']),'o',color=colour(r),ms=4)
        axes[0].set_ylabel('Saved undriven frames');axes[1].set_ylabel('Gate ch06 (V)');axes[1].ticklabel_format(axis='y',style='plain',useOffset=False)
        axes[2].set_ylabel('|CB slope| (S/V)')
        for ax in axes:time_axis(ax)
        long_count=sum(r['undriven_frames']==800 for r in rows)
        prose(fig,.10,f'Most acquisitions contain160 frames; {long_count} long acquisitions contain800. These are20 or100 repetitions with8 bursts each. {empty} empty maps stay in the numbered index. The saved38.176s time increment is an eightfold bookkeeping factor, not a physical sample interval.',size=9)
        finish(pdf,fig,'03_sequence')

        fig=page('CB-slope-corrected thermal areas',
                 'Actual area on a linear y-axis | no temperature labels inferred from acquisition order')
        ax=fig.add_axes([.1,.22,.84,.61]);plot_scaling(ax,rows)
        for r in rows:
            if r['undriven_frames']==800 or r['source_amplitude_ambiguity']:
                ax.annotate(f"#{r['spectrum_number']} ({r['run_id']})",(date(r),r['CB_scaled_area_W_V2_S2']*1e9),
                            xytext=(5,5),textcoords='offset points',fontsize=7)
        prose(fig,.15,'Pale bands: derivative-model range. Dark bands: quadratic-background window range. Thin bars:40-frame block SEM. Source-review records2737/2740 remain visible as open diamonds. A source-amplitude correction based solely on their names is not silently imposed.',size=9)
        prose(fig,.085,'Colours identify measured plate temperature. The next pages use the supplied log to compare corrected areas at the observed temperature steps; chronological drift and temperature dependence can be distinguished only within the available repeats.' if available else 'Temperature scaling cannot be tested from this time-axis plot. It will require the plate log covering these dates; an apparent chronological trend is not evidence for equipartition.',size=9)
        finish(pdf,fig,'04_cb_area')

        if available:
            temperature_pages(pdf,rows,cal,audit)

        fig=page('How the slope correction changes the comparison',
                 'Stored database scaling isA/s; the motion-power correction isA/s^2')
        axes=fig.subplots(2,2);fig.subplots_adjust(left=.1,right=.95,bottom=.16,top=.82,hspace=.48,wspace=.28)
        for r in rows:
            x=date(r);c=colour(r);s=abs(cal[str(r['run_id'])]['local_slope']['slope_S_per_V']);A=r['primary_area_W_savedaxis']
            axes[0,0].errorbar(x,A*1e12,yerr=r['area_block_SEM_W_savedaxis']*1e12,fmt='o',color=c,ms=3)
            axes[0,1].plot(x,A/s*1e12,'o',color=c,ms=3)
            axes[1,0].plot(x,A/s**2*1e9,'o',color=c,ms=3)
            stored=r['stored_area_under_lorentzian_scaled_by_slope'];raw=r['stored_area_under_lorentzian'];ss=r['stored_slope']
            axes[1,1].plot(x,stored/(raw/ss),'o',color=c,ms=3)
        axes[0,0].set_ylabel('Unscaled thermal area (pW)');axes[0,1].set_ylabel('A / slope (pW Vg/S)')
        axes[1,0].set_ylabel('A / slope^2 (nW Vg^2/S^2)');axes[1,1].set_ylabel('Stored scaled / (storedA/storeds)')
        axes[1,1].axhline(1,color='grey',ls='--')
        for ax in axes.flat:time_axis(ax)
        prose(fig,.095,'This numerical check uses the exact stored metadata values. The mislabeled stored field is not used for the primary correction. A/s and A/s^2 describe different observables; only the latter cancels a voltage transduction proportional to CB slope.',size=9)
        finish(pdf,fig,'05_slope_power')

        fig=page('Linewidth, centre drift and area estimators',
                 'Widths are in saved offset-frequency units; spectralQ remains conditional on frequency calibration')
        axes=fig.subplots(2,2);fig.subplots_adjust(left=.1,right=.95,bottom=.16,top=.82,hspace=.48,wspace=.28)
        for r in rows:
            x=date(r);c=colour(r);p=r['pooled_fit'];A=r['primary_area_W_savedaxis']
            axes[0,0].plot(x,p['gamma_HWHM_Hz'],'o',color=c,ms=3)
            axes[0,1].plot(x,p['centre_Hz'],'o',color=c,ms=3)
            axes[1,0].plot(x,p['area_W']/A,'o',color=c,ms=3)
            axes[1,1].plot(x,r['free_slice_mean_area_W_savedaxis']/A,'o',color=c,ms=3)
        axes[0,0].set_ylabel('Mechanical HWHM (saved Hz)');axes[0,1].set_ylabel('Centre offset from RF+mixdown (saved Hz)')
        axes[1,0].set_ylabel('Unshifted pooled / signed mean area');axes[1,1].set_ylabel('Free slice mean / signed mean area')
        axes[1,0].axhline(1,color='grey',ls='--');axes[1,1].axhline(1,color='grey',ls='--')
        for ax in axes.flat:time_axis(ax)
        prose(fig,.095,'The local pooled fit, signed held-out estimate and free-slice fit are compared without selecting only visible responses. Frequency noise and drift can broaden a noise spectrum; spectralQ need not equal intrinsic dampingQ.',size=9)
        finish(pdf,fig,'06_linewidth')

        fig=page('Background subtraction and fit-window checks',
                 'Power subtraction; negative residual bins and signed slice areas are retained')
        axes=fig.subplots(1,2);fig.subplots_adjust(left=.1,right=.95,bottom=.2,top=.82,wspace=.3)
        for r in rows:
            x=date(r);A=r['primary_area_W_savedaxis'];p=r['pooled_fit']
            for alternative in r['background_alternatives']:
                label=alternative['method'];col={0:'#999999',1:'#bb8736',2:'#3b7c98'}[alternative['background_degree']]
                axes[0].plot(x,alternative['area_W']/A,'o',color=col,ms=3,alpha=.55)
            axes[1].plot(x,p['relative_residual_RMS'],'o',color=colour(r),ms=3)
        axes[0].axhline(1,color='grey',ls='--');axes[0].set_ylabel('Alternative / primary area')
        axes[1].set_ylabel('Pooled local-fit relative residual RMS')
        for ax in axes:time_axis(ax)
        prose(fig,.135,'Blue: quadratic-background window alternatives+/-1,000 and+/-2,000savedHz. Brown: linear+/-1,500. Gray: constant+/-1,000, a stress check for ignoring curvature. Only the quadratic window range enters the dark model bands on the primary area plot. These are model checks, not statistical confidence intervals.',size=9)
        finish(pdf,fig,'07_background')

        fig=page('Actual mechanical spectra and calibrated Lorentzians',
                 f'{long_count} retained 800-frame acquisitions | raw thermal PSD and inverse-square CB-slope calibration')
        axes=fig.subplots(1,2);fig.subplots_adjust(left=.095,right=.95,bottom=.22,top=.82,wspace=.3)
        for r in rows:
            if r['undriven_frames']!=800:continue
            p=r['pooled_fit'];q=np.load(ROOT/'spectra'/str(r['run_id'])/'thermal_fits.npz')
            f=q['f_saved_offset_Hz'];use=abs(f-p['centre_Hz'])<=700;c=colour(r)
            axes[0].plot(f[use]-p['centre_Hz'],(q['mean_W_Hz'][use]-background(f[use],p))*1e15,
                         lw=.65,alpha=.5,color=c)
            x=np.linspace(-700,700,800);fitted=lorentzian(x+p['centre_Hz'],p)*(r['primary_area_W_savedaxis']/p['area_W'])
            label=f"#{r['spectrum_number']} run_id{r['run_id']} | {r['T_mean_mK']:.2f} mK" if available else f"#{r['spectrum_number']} run_id{r['run_id']} ({r['start_local'][5:16].replace('T',' ')})"
            if available and not next(x for x in audit['all_records'] if x['run_id']==r['run_id'])['eligible_for_primary_fit']:label+=' (review)'
            axes[0].plot(x,fitted*1e15,color=c,lw=1.5,label=label)
            invs=cal[str(r['run_id'])]['local_slope']['inverse_slope_squared_primary_V2_per_S2']
            axes[1].plot(x,fitted*invs*1e12,color=c,lw=1.5)
        axes[0].set_ylabel('Background-subtracted PSD(fW/Hz)')
        axes[1].set_ylabel('CB-scaled PSD(pW Vg^2 / S^2 / Hz)')
        for ax in axes:ax.set_xlabel('Frequency relative to resonance (saved Hz)');ax.set_xlim(-700,700);ax.grid(alpha=.18)
        axes[0].legend(fontsize=6.5,loc='upper right')
        prose(fig,.15,'Thin curves: measured undriven time means after power-background subtraction. Solid curves: fitted Lorentzian shapes scaled to the signed all-frame mean area. The right panel divides each spectrum by its own preceding measured CB derivative squared. Neither peak height nor linewidth is normalized away.',size=9)
        prose(fig,.085,f'All {long_count} retained long acquisitions are displayed, including run2676 (#15), which crosses a plate step and is marked for review. The {stable_long["n_spectra"]} stable long records enter the long-only scaling comparison. All {count} retained populated acquisitions are shown individually in the atlas.' if available else f'The {long_count} long acquisitions are displayed by their recorded800-frame count. All {count} populated acquisitions enter the numerical analysis and are shown individually in the following atlas. Temperatures await the dated MC plate log.',size=9)
        finish(pdf,fig,'08_lorentzian_overlay')

        fig=page('Frequency convention and acquisition limitations',
                 'The second series is audited independently of the first January measurements')
        y=.85
        y=prose(fig,y,'Saved frequency coordinates are absolute, near164.049MHz, with spacing20.9581Hz. The old January series stored a different offset grid. Fitting frequency/2 without first subtracting the RF+mixdown reference would incorrectly move the mode to82MHz; bin count alone also cannot identify a raw FFT spectrum.')-.025
        y=prose(fig,y,'This memo reports the narrow peak width and area on the saved offset axis. Physical frequency factor1 is a working convention, not an independently calibrated result. If the physical offset is0.5 times the saved offset, all narrow-line widths and integrated areas halve and spectralQ doubles. Relative trends within this uniform series survive a common multiplicative conversion.')-.025
        fig.text(.09,y,r'$f_{offset}=f_{saved}-[f_{RF}+f_{mix}],\quad \gamma_{physical}=\alpha\gamma_{saved},\quad A_{physical}=\alpha A_{saved}$',fontsize=15)
        y-=.08
        y=prose(fig,y,'The snapshot and probe_freq metadata retain the1.25MHz CB configuration. The later freq_rf_ field records162.7985/162.7989MHz during mechanical readout. These metadata fields describe different acquisition stages; low snapshotRF alone is not grounds for discarding this entire series.')-.025
        y=prose(fig,y,'The stored maps are squares of acquisition-averaged FFT voltage magnitude divided by50ohm andRBW. This differs from averaging native PSD power. Their uncompressed complex quadratures, FFT peak locations and phase are not saved. No coherent-voltage cross-term subtraction or native driven calibration can be reconstructed uniquely.')-.025
        prose(fig,y,'Representative16January drive/off spectra were checked as context. Their drive branch changes the RF reference and places its line nearzero offset, so they do not independently fix a nonzero frequency-axis scale for the target undriven series. They are not transferred as temperature calibrators.',size=9.5)
        finish(pdf,fig,'08_frequency')

        fig=page('Drive calibration and ringdown availability',
                 'An independent ruler or decay estimate requires the corresponding recorded data')
        y=.85
        y=prose(fig,y,f'All {candidates} retained target map metadata records show mechanical output disabled; the {count} populated maps have only an undriven branch. Their {candidates} companion1D datasets register only avg_avg_psd_nodrive. There is no saved coherent driven excess and no same-run drive power denominator. A nonzero recorded amplitude setting does not mean the output was enabled.')-.025
        y=prose(fig,y,'The17-20January inventory contains no ringup/down runs and no saved x/y quadrature-time-trace schema. The FFT maps preserve scalar spectra, not time-domain field phase. Their4.772s averaged frames cannot resolve a mechanical amplitude-decay time ofmilliseconds, and an inverse FFT of a fitted Lorentzian would repeat the spectral assumption rather than provide an independent field autocorrelation.')-.025
        y=prose(fig,y,'The earlier cold ringup/down measurements from2January remain a separate dataset. They are not relabeled as ring measurements for these new temperature steps. Likewise the16January drive context is not borrowed as a ruler without matched plate temperature, gate position and actual-force validation.')-.025
        prose(fig,y,'Available quantities here are the narrow thermal Lorentzian area and spectral width, the independent-slice frequency-adjusted mean, measured preceding CB derivatives and matched plate temperatures. Absolute mode temperature still needs motion/force and detection-gain calibration.' if available else 'Available quantities here are the narrow thermal Lorentzian area and spectral width, the independent-slice frequency-adjusted mean, and measured preceding CB derivatives. Establishing absolute mode temperature still needs the plate log plus motion/force and detection-gain calibration.',size=10)
        finish(pdf,fig,'09_availability')

        for start in range(0,len(records),18):
            numbered=records[start:start+18]
            fig=page('Numbered spectrum index',f"Retained entries {start+1}-{min(start+18,len(records))}; original numbers #{numbered[0]['spectrum_number']}-#{numbered[-1]['spectrum_number']}; empty records included")
            cells=[]
            for r in records[start:start+18]:
                s=index[r['run_id']];c=cal[str(r['run_id'])]
                if r['present']:
                    slope=c['local_slope']['slope_S_per_V']
                    status='fit review' if available and any(x['run_id']==r['run_id'] for x in audit['review_records']) else ('source review' if r['source_amplitude_ambiguity'] else 'undriven, fresh CB')
                    vals=[f"{r['primary_area_W_savedaxis']*1e12:.3f}",f"{r['CB_scaled_area_W_V2_S2']*1e9:.3f}",f"{r['pooled_fit']['gamma_HWHM_Hz']:.1f}",str(r['undriven_frames']),f'{slope:.4f}']
                else:status='empty';vals=['-','-','-','0','-']
                cells.append([str(r['spectrum_number']),str(r['run_id']),s['start_local'][5:16].replace('T',' '),
                              str(s['next_1d_run_id']),str(c['conductance_run_id']),
                              f"{r['T_mean_mK']:.2f}" if r.get('T_mean_mK') is not None else 'unknown',*vals,status])
            ax=fig.add_axes([.045,.16,.92,.66]);ax.axis('off')
            table=ax.table(cellText=cells,colLabels=['#','run_id','Date/time','1D','CB','T(mK)','A(pW)','C(nW*)','HWHM(Hz)','Frames','s(S/V)','Status'],
                           cellLoc='center',loc='center',colWidths=[.03,.06,.12,.065,.06,.08,.075,.075,.085,.055,.085,.12])
            table.auto_set_font_size(False);table.set_fontsize(8);table.scale(1,1.75)
            for (i,j),cell in table.get_celld().items():
                cell.set_edgecolor('#d7dee4')
                if i==0:cell.set_facecolor('#173c55');cell.get_text().set_color('white')
                elif i%2==0:cell.set_facecolor('#f1f5f7')
            prose(fig,.12,'A andHWHM use the saved offset-frequency axis. C=A/|dG/dVg|^2; *C units are nW Vg^2/S^2. Unknown temperatures are explicit; source-amplitude review points are retained. Cropped1D partner spectra match the recomputed time means numerically.',size=9)
            finish(pdf,fig,f'index_{start//18+1:02d}')

        for r in rows:
            rid=r['run_id'];folder=ROOT/'spectra'/str(rid);fit=r['pooled_fit'];tfit=np.load(folder/'thermal_fits.npz')
            f=tfit['f_saved_offset_Hz'];y=np.load(folder/'psd_saved.npy',mmap_mode='r');c=cal[str(rid)]
            temperature=f"T_MC={r['T_mean_mK']:.2f}mK" if r['T_mean_mK'] is not None else 'T_MC awaiting plate log'
            if available and r['run_id']==2773:temperature+=' (start only)'
            fig=page(f"Spectrum #{r['spectrum_number']} | run_id{rid} | {temperature}",
                     f"{r['start_local'][:16].replace('T',' ')} |{len(y)} undriven frames |1,310 saved bins |CB run_id{c['conductance_run_id']}")
            gs=fig.add_gridspec(2,2,left=.075,right=.94,bottom=.17,top=.83,hspace=.45,wspace=.31)
            lo=float(np.percentile(y,1));hi=float(np.percentile(y,99.5));values=np.asarray(y)*1e15
            ax=fig.add_subplot(gs[0,0]);im=ax.imshow(values,origin='lower',aspect='auto',interpolation='none',
                  extent=[f[0]/1e3,f[-1]/1e3,0,len(y)],vmin=lo*1e15,vmax=hi*1e15,cmap='magma')
            fig.colorbar(im,ax=ax,pad=.02,fraction=.047,label='PSD(fW/Hz)')
            ax.set(xlabel='Saved offset from RF+mixdown (kHz)',ylabel='Saved frame index',title='Full saved frequency map')
            ax=fig.add_subplot(gs[0,1]);use=abs(f-fit['centre_Hz'])<=1200
            im=ax.imshow(values[:,use],origin='lower',aspect='auto',interpolation='none',
                 extent=[f[use][0]-fit['centre_Hz'],f[use][-1]-fit['centre_Hz'],0,len(y)],vmin=lo*1e15,vmax=hi*1e15,cmap='magma')
            fig.colorbar(im,ax=ax,pad=.02,fraction=.047,label='PSD(fW/Hz)')
            ax.set(xlabel='Frequency relative to resonance (saved Hz)',ylabel='Saved frame index',title='Mechanical peak: raw bins, no averaging')
            ax=fig.add_subplot(gs[1,0]);use=(f>=fit['fit_window_Hz'][0])&(f<=fit['fit_window_Hz'][1]);dense=np.linspace(*fit['fit_window_Hz'],900)
            ax.plot(f[use],tfit['mean_W_Hz'][use]*1e15,'o-',lw=.8,ms=2,label='Undriven time mean')
            ax.plot(dense,model(dense,fit)*1e15,lw=1.5,label='Lorentzian + curved background')
            ax.plot(dense,background(dense,fit)*1e15,'--',lw=1,label='Subtracted background')
            ax.plot(f[use],tfit['shifted_mean_W_Hz'][use]*1e15,lw=.8,alpha=.6,label='Independent-shift mean')
            ax.set(xlabel='Saved offset from RF+mixdown (Hz)',ylabel='PSD(fW/Hz)',
                   title=f"HWHM={fit['gamma_HWHM_Hz']:.1f}Hz | A={r['primary_area_W_savedaxis']*1e12:.3f}pW")
            ax.legend(fontsize=6.5);ax.grid(alpha=.18)
            ax=fig.add_subplot(gs[1,1]);cb=np.load(ROOT/'conductance'/f"cb_{c['conductance_run_id']}.npz")
            ax.plot(cb['gate'],cb['G']*1e6,lw=1);gate=c['gate_V_used'];ax.axvline(gate,color='#b52b28',ls='--',label=f'ch06={gate:.7f}V')
            if c['snapshot_ch06_V'] is not None and abs(c['snapshot_ch06_V']-gate)>1e-6:ax.axvline(c['snapshot_ch06_V'],color='purple',ls=':',label='Snapshot gate')
            ax.set(xlim=(gate-.0007,gate+.0007),xlabel='Gate ch06(V)',ylabel='G(uS)',
                   title=f"CB{c['conductance_run_id']} | s={c['local_slope']['slope_S_per_V']:.4f}S/V")
            ax.ticklabel_format(axis='x',style='plain',useOffset=False);ax.tick_params(axis='x',labelsize=7);ax.grid(alpha=.18);ax.legend(fontsize=7)
            prose(fig,.115,'Every saved frame and all saved frequency bins are retained. The right heatmap is a frequency crop with original bins, not a rebinned map. Colour saturates at99.5%. Fits and background subtraction use saved PSD power; frequency conversion is conditional.',size=8.2,width=159)
            if r['source_amplitude_ambiguity']:fig.text(.06,.062,'Source review: experiment name says10mV, stored source says20mV. No amplitude rescaling is inferred from the name.',fontsize=8,color='#a05a22')
            elif available and any(x['run_id']==rid for x in audit['review_records']):
                fig.text(.06,.062,'Temperature-fit review: '+('; '.join(next(x for x in audit['review_records'] if x['run_id']==rid)['review_reasons'])),fontsize=7.3,color='#a05a22')
            finish(pdf,fig,f"atlas_{r['spectrum_number']:02d}_{rid}")

        for start in range(0,len(rows),4):
            fig=page('Individual time slices and their Lorentzian fits',
                     'Three representative slices per run; every saved slice is fitted and retained in the numerical files')
            axes=fig.subplots(2,2);fig.subplots_adjust(left=.09,right=.95,bottom=.14,top=.82,hspace=.45,wspace=.3)
            for ax,r in zip(axes.flat,rows[start:start+4]):
                folder=ROOT/'spectra'/str(r['run_id']);tfit=np.load(folder/'thermal_fits.npz');f=tfit['f_saved_offset_Hz'];y=np.load(folder/'psd_saved.npy',mmap_mode='r');fits=read(folder/'slice_fits.json')
                for i,col in zip(np.linspace(0,len(y)-1,3).astype(int),['#296c9c','#d6952b','#469465']):
                    p=fits[i];use=(f>=p['fit_window_Hz'][0])&(f<=p['fit_window_Hz'][1]);d=np.linspace(*p['fit_window_Hz'],700)
                    ax.plot(f[use]-p['centre_Hz'],(y[i,use]-background(f[use],p))*1e15,lw=.7,alpha=.5,color=col)
                    ax.plot(d-p['centre_Hz'],lorentzian(d,p)*1e15,lw=1,color=col,label=f'frame{i+1}:HWHM{p["gamma_HWHM_Hz"]:.0f}Hz')
                ax.set(xlim=(-700,700),xlabel='Frequency relative to each slice centre (saved Hz)',ylabel='Background-subtracted PSD(fW/Hz)',
                       title=f"#{r['spectrum_number']} | run_id{r['run_id']}")
                ax.legend(fontsize=6.5);ax.grid(alpha=.18)
            for ax in axes.flat[len(rows[start:start+4]):]:ax.axis('off')
            finish(pdf,fig,f'slices_{start//4+1:02d}')

        fig=page('Validation and what is still needed',
                 'All populated acquisitions remain available for review')
        y=.85
        y=prose(fig,y,f"The streaming extraction checked {checked_rows:,} saved PSD rows in the {count} retained maps. All {frames:,} retained frames match20/100 repetitions times8 bursts. Each frame's first/last saved frequency and time coordinate were checked. The {count} cropped1D partner means match the corresponding saved-map time means to maximum relative error {partner_error:.2g}.")-.025
        y=prose(fig,y,'A planted Lorentzian on a curved background was recovered by the fitting code, including an independent held-out area estimate. The pooled-fit area, signed mean, direct residual integral, shifted mean and free-slice diagnostics are preserved. No unknown temperature or negative slice is converted into an invented positive measurement.')-.025
        y=prose(fig,y,f'The supplied MC log has been audited and matched in UTC using actual sample times. All {count} retained CB scans match starting plate temperatures. Primary scaling uses {primary_count} stable acquisitions in {group_count} actual-temperature groups; {review_count} review records stay in the retained-data atlas. Frame counts never replace independent temperature/CB repeats.' if available else 'For a temperature claim, the missing measurement-specific input is the MC plate log for17-20January2025. A time-axis trend cannot substitute for the temperature axis. The CB scans are fresh by acquisition order and gate configuration, but same-temperature matching also awaits that log.')-.025
        y=prose(fig,y,'For independent drive calibration or decay rates, this set has no driven branch and no complex time traces. No fixed-force ruler, ringdownQ or field-ACF rate is reported. A reference borrowed from the earlier experiment would add unvalidated gain/force-transfer assumptions.')-.025
        prose(fig,y,f'The saved-frequency conversion, RF source ambiguity in2737/2740, magnitude compression and frequency-dependent detection gain remain common or run-specific calibration limits. They are distinct from statistical SEM. The original analysis remains in the separate analysis folder; this version contains the {candidates} candidates in the selected temperature range.',size=10)
        finish(pdf,fig,'99_validation')
    csv_suffix=f'_up_to_{max_temperature_step:g}mK' if max_temperature_step is not None else ''
    csv_source=ROOT/'thermal_area_summary.csv' if max_temperature_step is None else scaling_dir/'thermal_area_summary.csv'
    shutil.copy2(csv_source,OUT/f'CD11_D7_C1_160MHz_second_temperature_series_run_summary{csv_suffix}.csv')
    if available:
        shutil.copy2(scaling_dir/'temperature_groups.csv',OUT/f'CD11_D7_C1_160MHz_second_temperature_series_temperature_groups{csv_suffix}.csv')
    print(pdfpath,flush=True)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pdf-only',action='store_true',help='Skip duplicate PNG previews; final PDF rendering remains the visual check.')
    parser.add_argument('--output-name',help='PDF filename inside the separate output folder.')
    parser.add_argument('--max-temperature-step-mK',type=float,help='Keep whole temperature steps through this value and use the separately recomputed scaling audit.')
    args=parser.parse_args()
    main(save_previews=not args.pdf_only,output_name=args.output_name,max_temperature_step=args.max_temperature_step_mK)
