"""Thermal area divided by the narrow-drive ruler, without CB normalization."""
from pathlib import Path
import json
import csv
import textwrap
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from fit_models import background, lorentzian, fit_pooled_spectrum

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'drive_temperature'
VREF=1.1444091796875e-6
GREF=100.  # Physical Hz, arbitrary reference linewidth; fixes ratio units only.
MAGNITUDE_FACTOR=np.pi/4+(1-np.pi/4)/100


def read(path):return json.loads(path.read_text())


def save(path,data):path.write_text(json.dumps(data,indent=2,allow_nan=False),encoding='utf-8')


def calculate():
    OUT.mkdir(exist_ok=True)
    analysis=read(ROOT/'spectra/analysis_summary.json')
    native_rulers=read(ROOT/'drive_audit/native_temperature_rulers.json')
    native=native_rulers['runs']
    if isinstance(native,list):native={str(r['run_id']):r for r in native}
    audit={str(r['run_id']):r for r in read(ROOT/'drive_audit/results.json')['results']}
    rows=[]
    for r in analysis:
        out=dict(spectrum_number=r['spectrum_number'],run_id=r['run_id'],status='unavailable',
                 method=None,T_mK=r.get('T_mean_mK'),native_data=False,
                 matched_drive_run_id=None,ratio_R=None,ratio_SEM=None,flags=list(r.get('quality_flags',[])))
        if not r.get('usable_mode'):
            out['status']='Empty map or configuration anomaly';rows.append(out);continue
        ex=read(ROOT/'spectra'/str(r['run_id'])/'extraction.json');m=ex['metadata']
        amp=ex['gateamp_instrument_V']
        out.update(drive_amplitude_V=amp,undriven_frames=r['undriven_frames'],driven_frames=r['driven_frames'])
        if not amp or not r['driven_frames']:
            out['status']='Zero drive or missing driven branch';rows.append(out);continue
        rid=str(r['run_id'])
        if rid in native:
            ruler=native[rid]
            a=r['native_pooled_fit']['area_W'];aerr=max(r['area_block_SEM_W']/r['primary_area_W']*a,
                                                     r['native_pooled_fit']['area_error_W'])
            u=ruler['primary_drive_ruler']['mean_W'];usem=ruler['primary_drive_ruler']['block_SEM_W']
            alt=[ruler['exclusion50_drive_ruler']['mean_W'],ruler['pooled_shape_approximation']['mean_W']]
            d=audit[rid];fd=d['expected_tone_physical_Hz']
            undriven=r['native_pooled_fit'];du=d['known_frequency_narrow_template_fit']['mean_area_W']
            u_undrive=du*((fd-undriven['centre_Hz'])**2+undriven['gamma_HWHM_Hz']**2)/GREF**2/(amp/VREF)**2
            alt.append(u_undrive)
            out.update(method='native integrated tone; per-repetition susceptibility',native_data=True,
                       matched_drive_run_id=r['run_id'],thermal_area_W=a,thermal_area_SEM_W=aerr,
                       mean_ruler_W=u,ruler_SEM_W=usem,drive_tone_area_W=du,
                       mean_drive_gamma_Hz=float(np.mean([b['tone_exclusion_fits']['30']['gamma_HWHM_Hz'] for b in ruler['blocks']])),
                       mean_drive_detuning_Hz=float(np.mean([b['tone_exclusion_fits']['30']['detuning_Hz'] for b in ruler['blocks']])),
                       ratio_R=a/u if u>0 else None,
                       ratio_SEM=(a/u)*np.hypot(aerr/a,usem/u) if u>0 else None,
                       ratio_susceptibility_alternatives=[a/v for v in alt if v>0],
                       ratio_undriven_susceptibility=a/u_undrive if u_undrive>0 else None,
                       status='calculated; nominal-force transfer unvalidated',
                       flags=out['flags']+ruler['flags'])
            if r['run_id']==2081:out['flags'].append('Drive frequency inferred from undriven maximum; conditional')
        else:
            # Exact reproduction of the legacy scalar estimate, explicitly
            # separate from an independently extracted integrated drive line.
            scalar=m.get('drive_difference_narrowband')
            if scalar is None or scalar<=0:
                out['status']='Legacy excess missing or nonpositive; no calibrated ratio'
                rows.append(out);continue
            fd=m.get('freq_mech_corrected')
            if fd is None:
                out['status']='No recorded corrected drive frequency';rows.append(out);continue
            fd-=m['probe_freq']+m['rlc_freq']
            folder=ROOT/'spectra'/rid
            means=np.load(folder/'means.npz');f=means['f']*.5
            p=fit_pooled_spectrum(f,means['drive'],centre_hint_Hz=r['pooled_fit']['centre_Hz'],
                                  centre_search_Hz=(r['pooled_fit']['centre_Hz']-600,r['pooled_fit']['centre_Hz']+600),
                                  width_hint_Hz=r['pooled_fit']['gamma_HWHM_Hz'],tau_s=8.115398486552294e-6,order=3)
            delta=fd-p['centre_Hz'];gamma=p['gamma_HWHM_Hz']
            D=scalar*m['rbw'];u=D*(delta*delta+gamma*gamma)/GREF**2/(amp/VREF)**2
            a=r['primary_area_W']/MAGNITUDE_FACTOR
            # No invented error bar for an unknown-frequency maximum scalar.
            out.update(method='legacy maximum scalar, conditional',matched_drive_run_id=r['run_id'],
                       thermal_area_W=a,thermal_compression_correction=1/MAGNITUDE_FACTOR,
                       drive_tone_area_W=D,mean_ruler_W=u,mean_drive_gamma_Hz=gamma,
                       mean_drive_detuning_Hz=delta,drive_broad_fit=p,
                       ratio_R=a/u,ratio_SEM=None,status='conditional legacy estimate',
                       flags=out['flags']+['Native peak location not saved; scalar maximum has unknown selection bias',
                                          'Legacy subtraction mixes compressed and native observables',
                                          'Thermal Rayleigh compression correction is conditional',
                                          'Unknown drive-scalar uncertainty; no formal error bar'])
        rows.append(out)
    by_id={r['run_id']:r for r in rows}
    a2071=by_id[2071]['ratio_R'];a2075=by_id[2075]['ratio_R']
    summary=dict(reference_drive_V=VREF,reference_gamma_physical_Hz=GREF,
                 thermal_magnitude_compression_factor=float(MAGNITUDE_FACTOR),
                 formula='D_ruler=mean[D_i*(delta_i^2+gamma_i^2)]/gamma_ref^2/(Vd/Vref)^2; R=mean(A_thermal)/D_ruler',
                 CB_slope_used=False,rows=rows,
                 native_same_temperature_ratio_R2075_over_R2071=a2075/a2071,
                 notes=['Native thermal numerator uses full-resolution integrated PSD fit, not voltage-compressed proxy.',
                        'Native drive correction multiplies D_i and susceptibility before averaging.',
                        'Gamma is the driven spectral linewidth; intrinsic damping is not independently established.',
                        'Conditional legacy curve retains all available positive scalars; no SNR selection.',
                        'The curves do not establish absolute temperature or constant effective force.'])
    save(OUT/'results.json',summary)
    fields=['spectrum_number','run_id','T_mK','method','status','matched_drive_run_id','drive_amplitude_V',
            'thermal_area_W','drive_tone_area_W','mean_drive_gamma_Hz','mean_drive_detuning_Hz',
            'mean_ruler_W','ratio_R','ratio_SEM']
    with (OUT/'thermal_drive_normalized_areas.csv').open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(rows)
    print('Native R2075/R2071',summary['native_same_temperature_ratio_R2075_over_R2071'],flush=True)
    return summary


def header(fig,title,subtitle):
    fig.text(.065,.952,title,fontsize=18,weight='bold',color='#173c55',va='top')
    fig.text(.065,.901,subtitle,fontsize=10,va='top')


def paragraph(fig,y,text,size=9,width=145):
    fig.text(.065,y,'\n'.join(textwrap.wrap(text,width)),fontsize=size,va='top',linespacing=1.35)


def make_figures(excluded_run_ids=None):
    excluded=set(excluded_run_ids or ())
    result=read(OUT/'results.json');rows=[r for r in result['rows']
        if r['ratio_R'] is not None and r['run_id'] not in excluded]
    native=[r for r in rows if r['native_data']];legacy=[r for r in rows if not r['native_data']]
    colours={2071:'#c27732',2075:'#97599b',2078:'#3477a6',2081:'#3a956b'}
    fig=plt.figure(figsize=(12.6,8.6));header(fig,'Thermal area normalized by the driven peak',
        'Actual area ratio versus temperature, as for the120 MHz mode | no CB-slope factor')
    axes=[fig.add_axes([.095,.29,.4,.53]),fig.add_axes([.58,.29,.36,.53])]
    for r in legacy:
        axes[0].plot(r['T_mK'],r['ratio_R'],'o',mfc='white',mec='#657a85',ms=5)
    for r in native:
        c=colours[r['run_id']];marker='o' if r['run_id']!=2081 else 's'
        axes[0].errorbar(r['T_mK'],r['ratio_R'],yerr=r['ratio_SEM'],marker=marker,color=c,ms=6,
                         mfc='white' if r['run_id']==2081 else c,capsize=3)
        lo,hi=np.min([r['ratio_R']]+r['ratio_susceptibility_alternatives']),np.max([r['ratio_R']]+r['ratio_susceptibility_alternatives'])
        axes[0].vlines(r['T_mK'],lo,hi,color=c,alpha=.2,lw=8)
        offset={2071:(-85,-17),2075:(-85,7),2078:(-60,-20),2081:(-55,10)}[r['run_id']]
        axes[0].annotate(f"#{r['spectrum_number']} ({r['run_id']})",(r['T_mK'],r['ratio_R']),xytext=offset,textcoords='offset points',fontsize=8)
    axes[0].set(yscale='log',xlabel='MC temperature (mK)',ylabel=r'$R=A_{th}/D_{ruler}$ (dimensionless)',xlim=(40,190));axes[0].grid(alpha=.2)
    axes[0].set_title('All available ratios; full native and conditional legacy')
    low=[r for r in rows if abs(r['drive_amplitude_V']/VREF-1)<.01]
    anchors=[r for r in low if 77<r['T_mK']<83 and r['run_id']!=2015]
    k=np.mean([r['ratio_R']/r['T_mK'] for r in anchors]);x=np.linspace(0,190,300)
    axes[1].plot(x,k*x,'--',color='grey',label='Proportional-T guide, conditional80mK anchor')
    for r in low:
        c=colours.get(r['run_id'],'#657a85')
        if r['ratio_R']>2500:
            axes[1].annotate(f"run{r['run_id']}: R={r['ratio_R']:.0f}\n(above range)",(r['T_mK'],2020),xytext=(85,1700),arrowprops={'arrowstyle':'->'},fontsize=8)
            continue
        axes[1].errorbar(r['T_mK'],r['ratio_R'],yerr=r['ratio_SEM'],fmt='o',mfc=c if r['native_data'] and r['run_id']!=2081 else 'white',mec=c,color=c,capsize=3,ms=5)
    axes[1].set(xlim=(40,190),ylim=(0,2200),xlabel='MC temperature (mK)',ylabel='R at1.144µV nominal drive');axes[1].grid(alpha=.2);axes[1].legend(fontsize=7,loc='upper left')
    inferred_frequency_note=' Open square2081 uses an inferred drive frequency.' if any(r['run_id']==2081 for r in native) else ''
    paragraph(fig,.215,'Filled native points use integrated narrow-line power and the mean of per-repetition detuning/linewidth corrections. Open gray points use the legacy maximum scalar and a conditional thermal magnitude-compression correction.'+inferred_frequency_note+' No CB slope is used.')
    paragraph(fig,.14,'Thin bars: thermal/block SEM. Pale bars: susceptibility alternatives, not confidence intervals. Legacy peak×RBW is not native integrated power (the strong native tone differs by1.78×); no common FFT correction is assumed. The weak-drive panel does not validate the scalar powers or absolute temperature.')
    paragraph(fig,.085,f"Runs2071 and2075 have the same140mK plateau and100.7µV nominal drive but R differs by{result['native_same_temperature_ratio_R2075_over_R2071']:.1f}×. Both remain visible. The dashed guide is not a fit or an absolute calibration.")
    figures=[fig]

    fig=plt.figure(figsize=(12.6,8.6));header(fig,'Drive-normalized areas: formula and numerical results',
        'Thermal and driven branches are paired within each run; calibration is independent of the CB derivative')
    fig.text(.085,.815,r'$D_{{\rm ruler},i}=D_i\,\frac{\Delta_i^2+\gamma_i^2}{\gamma_{ref}^2}\left(\frac{V_{ref}}{V_d}\right)^2,\qquad R=\frac{\langle A_{th}\rangle}{\langle D_{{\rm ruler},i}\rangle}$',fontsize=18)
    paragraph(fig,.747,'Δ_i=fd−f0,i and γ_i are measured from the driven broad response, excluding the narrow tone. γref=100 physicalHz and Vref=1.144409µV set arbitrary reference units; neither is an absolute force calibration. Products D_i(Δ_i²+γ_i²) are averaged before division into the thermal area.')
    table_rows=[]
    for r in rows:
        table_rows.append([str(r['spectrum_number']),str(r['run_id']),f"{r['T_mK']:.2f}",
                           'native' if r['native_data'] else 'legacy',f"{r['drive_amplitude_V']*1e6:.3f}",
                           f"{r['thermal_area_W']*1e12:.3f}",f"{r['mean_ruler_W']*1e15:.4g}",f"{r['ratio_R']:.4g}",
                           f"{r['ratio_SEM']:.2g}" if r['ratio_SEM'] is not None else 'unknown'])
    ax=fig.add_axes([.06,.19,.89,.48]);ax.axis('off')
    table=ax.table(cellText=table_rows,colLabels=['#','run_id','T(mK)','data','Drive(µV)','A(pW)','ruler(fW)','R','SEM'],cellLoc='center',loc='center')
    table.auto_set_font_size(False);table.set_fontsize(8);table.scale(1,1.4)
    for (i,j),cell in table.get_celld().items():
        cell.set_edgecolor('#d5dce2')
        if i==0:cell.set_facecolor('#173c55');cell.get_text().set_color('white')
        elif i%2==0:cell.set_facecolor('#f0f4f6')
    paragraph(fig,.126,'Legacy D=(stored narrowband maximum−stored compressed undriven maximum)×RBW. Its native peak position and uncertainty are not saved. The zero-drive control has a positive legacy excess, so this column is a sensitivity calculation rather than a validated coherent-line calibration.',size=8.5)
    paragraph(fig,.078,'For legacy thermal areas, A≈Acompressed/[π/4+(1−π/4)/100] assumes Gaussian incoherent noise; native records use their full-resolution power fits directly. Empty/zero-drive/missing-branch/nonpositive-denominator records remain in the CSV audit with no invented ratio.',size=8.5)
    figures.append(fig)

    fig,axes=plt.subplots(2,2,figsize=(12.6,8.6));fig.subplots_adjust(left=.09,right=.95,bottom=.18,top=.82,hspace=.47,wspace=.3)
    header(fig,'Actual thermal spectra divided by their driven rulers',
           'Full-resolution undriven means, background-subtracted in power; the fitted Lorentzian area equalsR')
    analyses={r['run_id']:r for r in read(ROOT/'spectra/analysis_summary.json')}
    for ax,r in zip(axes.flat,native):
        a=analyses[r['run_id']];p=a['native_pooled_fit'];means=np.load(ROOT/'spectra'/str(r['run_id'])/'means.npz')
        f=means['f']*.5;residual=means['no']-background(f,p['background_params']);n=(len(f)//10)*10
        ax.plot(f[:n].reshape(-1,10).mean(axis=1)-p['centre_Hz'],residual[:n].reshape(-1,10).mean(axis=1)/r['mean_ruler_W'],lw=.7,alpha=.6,label='Measured PSD (10 bins for display)')
        x=np.linspace(-900,900,1400)
        ax.plot(x,lorentzian(x,p['amplitude_W_Hz'],0,p['gamma_HWHM_Hz'])/r['mean_ruler_W'],lw=1.8,label='Fitted mechanical Lorentzian')
        ax.set(xlim=(-750,750),xlabel='Frequency relative to fitted resonance (Hz)',ylabel='PSD / drive ruler (Hz⁻¹)',
               title=f"#{r['spectrum_number']} | run_id{r['run_id']} | T={r['T_mK']:.2f}mK\nR={r['ratio_R']:.3g}, ruler={r['mean_ruler_W']*1e15:.3g}fW")
        ax.grid(alpha=.2);ax.legend(fontsize=7)
    for ax in axes.flat[len(native):]:
        ax.set_visible(False)
    paragraph(fig,.095,'Each panel uses its own y-axis because the100.7µV same-temperature pair fails the force-transfer check. The full native frequency grid enters the fits;10-bin mean-power compression is used only for plotting. Shared calibration uncertainties are not converted into per-frequency error bars.',size=9)
    figures.append(fig)
    return figures


def main():
    calculate()
    with PdfPages(OUT/'CD11_D7_C1_160MHz_drive_normalized_temperature.pdf') as pdf:
        for i,fig in enumerate(make_figures(),1):
            fig.text(.065,.018,'CD11_D7_C1 part2 | drive-normalized thermal temperature comparison',fontsize=8,color='grey')
            fig.text(.96,.018,str(i),fontsize=8)
            pdf.savefig(fig);fig.savefig(OUT/f'page_{i:02d}.png',dpi=150);plt.close(fig)
    print(OUT/'CD11_D7_C1_160MHz_drive_normalized_temperature.pdf',flush=True)


if __name__=='__main__':main()
