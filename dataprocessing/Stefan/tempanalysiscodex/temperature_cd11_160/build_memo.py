"""January 164 MHz working memo, original-resolution maps and fit audit."""
from pathlib import Path
import json
import textwrap
import csv
import importlib.util
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LogNorm
from fit_models import model_psd, background, lorentzian

ROOT=Path(__file__).resolve().parent
WORKSPACE=ROOT.parents[2]
OUT=WORKSPACE/'output/pdf/temp analysis 160M'
FIGURES=ROOT/'figures'
EXCLUDED_RUN_IDS=set()
EXCLUSION_LABEL=''
plt.rcParams.update({'font.size':10,'axes.titlesize':11,'axes.labelsize':10,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'figure.facecolor':'white','savefig.facecolor':'white',
                     'pdf.fonttype':42})


def read(path):return json.loads(path.read_text(encoding='utf-8'))


def page(title,subtitle=None):
    fig=plt.figure(figsize=(11.69,8.27))
    fig.text(.06,.956,title,fontsize=19,weight='bold',color='#173c55',va='top')
    if subtitle:fig.text(.06,.916,subtitle,fontsize=10,va='top')
    return fig


def prose(fig,y,text,size=10.5,width=135):
    lines=[]
    for paragraph in text.split('\n'):
        lines+=textwrap.wrap(paragraph,width=width) or ['']
    fig.text(.06,y,'\n'.join(lines),fontsize=size,va='top',linespacing=1.48)
    return y-len(lines)*.021


def finish(pdf,fig,name):
    fig.text(.06,.027,'CD11_D7_C1 part2 | 2–4 January 2025 | reproducible read-only analysis',fontsize=8,color='#666666')
    fig.text(.945,.027,str(pdf.get_pagecount()+1),fontsize=8,ha='right')
    if EXCLUDED_RUN_IDS:
        fig.text(.64,.027,EXCLUSION_LABEL,fontsize=7,color='#80512a')
    pdf.savefig(fig)
    fig.savefig(FIGURES/(name+'.png'),dpi=135)
    plt.close(fig)


def image_page(pdf,path,title,name,caption=None):
    fig=page(title)
    ax=fig.add_axes([.035,.1,.93,.79]);ax.imshow(plt.imread(path));ax.axis('off')
    if caption:fig.text(.06,.072,caption,fontsize=9)
    finish(pdf,fig,name)


def colour(T):return plt.cm.viridis(np.clip((T-50)/140,0,1))


def main(output_filename='CD11_D7_C1_160MHz_temperature_CB_drive_ringdown.pdf', excluded_run_ids=(), scaling_directory=None):
    global FIGURES, EXCLUDED_RUN_IDS, EXCLUSION_LABEL
    EXCLUDED_RUN_IDS=set(excluded_run_ids)
    FIGURES=ROOT/'figures'/Path(output_filename).stem if EXCLUDED_RUN_IDS else ROOT/'figures'
    OUT.mkdir(parents=True,exist_ok=True);FIGURES.mkdir(parents=True,exist_ok=True)
    records=read(ROOT/'spectra/analysis_summary.json')
    requested=[r for r in records if r['run_id'] in EXCLUDED_RUN_IDS]
    temperature_steps=np.array([53.5,60,70,80,90,100,120,140,160,180.])
    omitted_steps=sorted({float(temperature_steps[np.argmin(abs(temperature_steps-r['T_mean_mK']))]) for r in requested})
    EXCLUSION_LABEL='Thermal comparison: '+', '.join(f'{t:g}' for t in omitted_steps)+' mK omitted' if omitted_steps else ''
    inv=read(ROOT/'inventory/inventory_summary.json')
    index={r['run_id']:r for r in inv['spectra']}
    cal=read(ROOT/'conductance/calibrations.json')['calibrations']
    temps={r['run_id']:r for r in read(ROOT/'temperature/per_run_temperatures.json')}
    usable=[r for r in records if r.get('usable_mode') and r['run_id'] not in EXCLUDED_RUN_IDS]
    full=[r for r in usable if not r['partial']]
    exact=[r for r in full if r['CB_match_eligible']]
    drive_path=ROOT/'drive_audit/drive_calibration.json'
    scale_path=ROOT/'scaling_audit/scaling_summary.json'
    ring_path=ROOT/'ringupdown/summary.json'
    scaling_dir=Path(scaling_directory) if scaling_directory is not None else ROOT/'scaling_audit'/('without_180mK' if EXCLUDED_RUN_IDS else '')
    scaling=read(scaling_dir/'scaling_audit.json')
    if set(scaling.get('user_requested_excluded_run_ids',()))!=EXCLUDED_RUN_IDS:
        raise ValueError('The scaling audit must use exactly the requested run exclusions.')
    n_primary=scaling['checks']['primary_spectra']
    n_steps=scaling['checks']['primary_temperature_groups']
    pdfpath=OUT/output_filename
    with PdfPages(pdfpath) as pdf:
        fig=page('164 MHz mode: temperature, drive and decay',
                 'Scientific working memo | data from CD11_D7_C1_part2.db | 2–4 January 2025')
        y=.855
        if EXCLUDED_RUN_IDS:
            exclusion_ids=', '.join(map(str,sorted(EXCLUDED_RUN_IDS)))
            fig.text(.06,.885,f'Requested exclusions from thermal-temperature comparisons and spectrum panels: runs {exclusion_ids}.',fontsize=9,color='#80512a')
        y=prose(fig,y,f'{len(records)} candidate spectra were inventoried; 24 have saved maps. Two populated maps have incorrect RF/drive configurations, and one contains a single frame. {len(full)} complete or undriven-only mode records enter this temperature comparison. Each retained acquisition contributes all its undriven frames; no visible-peak selection is used.')-.025
        y=prose(fig,y,'The CB-slope-normalized thermal area is generally larger at warmer plateaus, while remaining nonmonotonic. Independently matched conductance curves and the provisional old cold calibration are shown separately. The result does not firmly establish an absolute mode temperature or independently calibrate the 120 MHz mode.')-.025
        y=prose(fig,y,'Drive calibration is evaluated separately. Runs 2071 and2075, both near140mK, record the same100.7µV drive but their line powers differ by341×. Per-repetition susceptibility correction gives drive rulers differing by465× and thermal-to-drive area ratios by468×. Recorded settings do not explain this. The actual drive-normalized temperature plot and calibrated Lorentzians are included; common effective force remains unvalidated.')-.025
        y=prose(fig,y,'Six nonempty ringup/down traces at approximately 53.5 mK provide undriven PSD, field-autocorrelation and energy-autocorrelation checks. Direct coherent ringdown and energy-ACF estimates are reported with their fit-window and background limitations. Seven additional ring records are empty.')-.025
        y=prose(fig,y,'The full-resolution maps and early compressed spectra measure different observables. For the main temperature comparison, later maps are also compressed in voltage magnitude to reproduce the earlier acquisition. Original maps remain unchanged and are shown at their complete saved resolution. The factor 1/2 in the frequency axis is validated by the strong native drive; its use on compressed records remains conditional.')
        fig.text(.06,.17,'Contents: methods → temperature and CB scaling → linewidths → drive → inventory → all maps/fits → ring analysis',fontsize=10,color='#173c55')
        finish(pdf,fig,'01_overview')

        fig=page('How the thermal area and CB slope enter','Background subtraction in power; all acquisition-valid undriven slices contribute')
        y=.86
        y=prose(fig,y,'Each spectrum is fitted with a Lorentzian plus a white and, where identifiable, demodulator-filter-shaped background. The fitted Lorentzian area excludes this background. Signed integrals and signed fixed-shape fits provide checks without clipping negative residuals.')
        fig.text(.085,.735,r'$P(f)=B(f)+H/[1+((f-f_0)/\gamma)^2],\qquad A_{\rm th}=\pi H\gamma$',fontsize=17)
        fig.text(.085,.665,r'$B(f)=c+b[1+(2\pi f\tau)^2]^{-3},\qquad \tau=8.1154\ \mu{\rm s}$',fontsize=16)
        y=prose(fig,.595,'Primary area: average signed Lorentzian amplitudes with the centre/width fitted on the opposite parity of each 40-frame block. All-frame pooled fits, freely fitted individual slices, window integrals and shifted means are retained as diagnostic comparisons. Frequency shifts are learned from independent slices; no weak slice is discarded.')
        fig.text(.085,.47,r'$s_G=|dG/dV_g|_{V_g={\rm ch06}},\qquad C_G=A_{\rm th}/s_G^2$',fontsize=19)
        y=prose(fig,.405,'The conductance derivative is measured locally from the nearest preceding CB scan, using a cubic fit within ±100 µV of the post-tuning gate. Cubic/linear fits within ±50/100/200 µV give a model range. Metadata and snapshot gates are both preserved; run 1969 differs by 63.3 µV.')
        fig.text(.085,.295,r'$\langle V_{g,eq}^2\rangle=50 A_{\rm th}/(|K_{RF}|^2 V_{sd,rms}^2 s_G^2)$',fontsize=16)
        prose(fig,.235,'C_G has units W·Vg²/S² and is a relative conductance-based motion proxy. RF transfer gain K_RF, gate-to-displacement coupling and effective mass are not independently calibrated. Equipartition predicts displacement variance ∝ T/fm²; the small frequency drift here is negligible in fm². Unknown common gain prevents absolute temperature extraction.',width=135)
        finish(pdf,fig,'02_methods')

        image_page(pdf,ROOT/'temperature/temperature_timeline.png','Measured plate-temperature steps','03_temperature',
                   'Names such as “48 mK” are not used as temperatures. DB completion timestamps are checked; implausible endpoints are rejected.')

        fig=page('Thermal area relative to the CB slope','Linear temperature and area axes | matched and provisional calibrations remain visible')
        ax=fig.add_axes([.095,.19,.84,.66]);
        anchor_records=[r for r in exact if 77<r['T_mean_mK']<83]
        k=np.median([r['CB_scaled_area_W_V2_S2']/r['T_mean_mK'] for r in anchor_records])
        tx=np.linspace(0,190,300);ax.plot(tx,tx*k*1e9,'--',color='#737373',label='Proportional-T reference, anchored near80mK')
        for r in usable:
            t=r['T_mean_mK'];a=r['CB_scaled_area_W_V2_S2']*1e9;c=colour(t)
            lo=r['CB_model_scaled_min_W_V2_S2']*1e9;hi=r['CB_model_scaled_max_W_V2_S2']*1e9
            ax.vlines(t,lo,hi,color=c,alpha=.20,linewidth=7)
            marker='x' if r['partial'] else ('s' if r['driven_frames']==0 else 'o')
            ax.errorbar(t,a,yerr=r['CB_scaled_SEM_W_V2_S2']*1e9,color=c,marker=marker,
                        mfc=c if r['CB_match_eligible'] else 'white',ms=6,capsize=2)
            if r['native_bins']>1000 or r['run_id'] in (1988,1990,2015,2045):
                offset={2071:(-65,-18),2075:(8,9),2078:(-65,8),2081:(-75,6)}.get(r['run_id'],(5,5))
                ax.annotate(f"#{r['spectrum_number']} ({r['run_id']})",(t,a),xytext=offset,textcoords='offset points',fontsize=8)
        ax.set(xlim=(0,190),ylim=(0,None),xlabel='Measured MC plate temperature (mK)',ylabel=r'$C_G=A_{th}/s_G^2$ (nW·Vg²/S²)')
        ax.grid(alpha=.2);ax.legend(fontsize=9,loc='upper left')
        prose(fig,.12,f'Solid points: fresh CB. Open points: provisional CB. Squares: undriven-only saved acquisition; cross: one-frame partial. Thin bars: 40-frame block SEM. Pale bars: slope-model range, not confidence intervals. Subsequent model comparisons use {n_primary} matched complete off/on acquisitions at {n_steps} temperatures.',size=9,width=148)
        finish(pdf,fig,'04_cb_scaling')
        for suffix in ['temperature_scaling.png','sensitivity_models.png']:
            p=scaling_dir/suffix
            if p.exists():image_page(pdf,p,'Independent temperature-scaling checks','scaling_'+p.stem)

        fig=page('Spectral linewidth and estimator checks','Frequency is expressed in physical Hz using saved-axis factor1/2')
        axes=fig.subplots(2,2);fig.subplots_adjust(left=.085,right=.96,bottom=.15,top=.83,hspace=.45,wspace=.3)
        for r in full:
            t=r['T_mean_mK'];c=colour(t);p=r['pooled_fit']
            axes[0,0].plot(t,p['gamma_HWHM_Hz'],'o',color=c)
            axes[0,1].plot(t,r['Q_spectral']/1e6,'o',color=c)
            axes[1,0].plot(t,r['pooled_area_W']/r['primary_area_W'],'o',color=c)
            axes[1,1].plot(t,r['free_slice_mean_area_W']/r['primary_area_W'],'o',color=c)
        axes[0,0].set(ylabel='Lorentzian HWHM γ (Hz)');axes[0,1].set(ylabel=r'$Q_{spectral}$ (million)')
        axes[1,0].set(ylabel='Unshifted pooled / primary area');axes[1,1].set(ylabel='Free slice-mean / primary area')
        for ax in axes.flat:ax.set_xlabel('MC temperature (mK)');ax.grid(alpha=.2)
        axes[1,0].axhline(1,color='grey',ls='--');axes[1,1].axhline(1,color='grey',ls='--')
        prose(fig,.095,'Spectral Q=fm/(2γ) includes frequency broadening. It need not equal damping Q when frequency noise/dephasing contributes. Area comparisons use all slices, including weak ones; the independent block estimator is the primary value.',size=9,width=148)
        finish(pdf,fig,'05_linewidth')

        fig=page('Drive as an amplitude ruler','A susceptibility correction is necessary, but stable applied force must also be established')
        prose(fig,.86,'For a fixed force proportional to instrument drive amplitude Vd, the measured coherent-tone power D contains the same detection gain as the thermal spectrum. Correct detuning and damping before taking a ratio. Use the mechanical amplitude-damping halfwidth γA; a broadened noise linewidth is only an approximation.')
        fig.text(.1,.72,r'$R=\dfrac{A_{th}\,\gamma_{ref}^2}{D(\Delta f^2+\gamma_A^2)}\left(\dfrac{V_d}{V_{ref}}\right)^2\ \propto\ T$',fontsize=20)
        prose(fig,.60,'For native spectra D is obtained from a signed power integral after fitting the driven broad response outside the narrow drive window. Window-size dependence and block scatter are retained. Broader mechanical response is excluded from the tone calibration, and unrelated backgrounds are not clipped into positive signal.')
        prose(fig,.48,'Early 327-bin spectra average voltage magnitude over100 bins before squaring. Their stored narrowband scalar is the maximum over the raw frequency grid, with no saved raw peak location. Even the zero-drive control has a positive “drive difference”. These scalars can reproduce a legacy estimate, but they are not independently validated line powers.')
        prose(fig,.33,'Full native maps preserve a strong tone in2071. The same recorded100.7µV drive in2075 gives a much smaller tone, with unchanged recorded drive ranges, source amplitudes and relevant Zurich configuration. Detuning correction is tested explicitly. This discrepancy needs the experimental notes or actual post-snapshot output state; fitting the ratio alone cannot solve it.')
        prose(fig,.18,'Absolute temperature additionally requires force calibration and effective mass. A relative result anchored to a presumed equilibrated point is conditional, rather than an independent thermometer.',size=10)
        finish(pdf,fig,'06_drive_method')
        drive_builder=ROOT/'drive_audit/audit_drives.py'
        if drive_builder.exists():
            spec=importlib.util.spec_from_file_location('january_drive_memo',drive_builder)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for i,drive_fig in enumerate(module.make_figures(excluded_run_ids=EXCLUDED_RUN_IDS)):
                for artist in list(drive_fig.texts):
                    if artist.get_position()[1]<.04:
                        artist.remove()
                finish(pdf,drive_fig,f'drive_page_{i+1:02d}')

        temperature_builder=ROOT/'drive_temperature.py'
        if (ROOT/'drive_temperature/results.json').exists():
            spec=importlib.util.spec_from_file_location('january_drive_temperature',temperature_builder)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for i,drive_temperature_fig in enumerate(module.make_figures(excluded_run_ids=EXCLUDED_RUN_IDS)):
                finish(pdf,drive_temperature_fig,f'drive_temperature_{i+1:02d}')

        fig=page('What changed between compressed and native spectra','Original saved maps are preserved; comparable thermal arrays reproduce the early magnitude compression')
        ax=fig.add_axes([.1,.27,.83,.57])
        for r in usable:
            if r['native_bins']<1000:continue
            n=np.load(ROOT/'spectra'/str(r['run_id'])/'means.npz');p=r['native_pooled_fit'];q=r['pooled_fit']
            ax.plot(n['f']*.5-p['centre_Hz'],(n['no']-background(n['f']*.5,p['background_params']))*1e15,color=colour(r['T_mean_mK']),alpha=.35,lw=.6)
            ax.plot(n['cf']*.5-q['centre_Hz'],(n['comparable_no']-background(n['cf']*.5,q['background_params']))*1e15,color=colour(r['T_mean_mK']),lw=1.5,
                    label=f"#{r['spectrum_number']} run{r['run_id']}: native/compressed area={r['native_to_comparable_area_ratio']:.3f}")
        ax.set(xlim=(-800,800),xlabel='Frequency relative to resonance (Hz)',ylabel='Background-subtracted PSD (fW/Hz)');ax.grid(alpha=.2);ax.legend(fontsize=9)
        prose(fig,.19,'Thin curves: native mean PSD. Thick curves: square of100-bin mean voltage magnitude, averaged over time. For Gaussian noise the flat-spectrum compression factor tends to π/4, but a sharp coherent tone does not obey that factor. A single universal thermal/tone correction would therefore be inappropriate.',size=10,width=137)
        finish(pdf,fig,'07_compression')

        # Every candidate remains in the index, including empty and failed runs.
        for chunk in range(0,len(records),19):
            fig=page('Spectrum index and quantitative results',f'Candidate numbers {chunk+1}–{min(chunk+19,len(records))}; numbering follows acquisition order and includes empty records')
            rows=[]
            for r in records[chunk:chunk+19]:
                rid=r['run_id'];c=cal[str(rid)];i=index[rid]
                if not r['present']:status='empty'
                elif not r.get('usable_mode'):status='RF configuration'
                elif r['partial']:status='one-frame partial'
                elif not r['CB_match_eligible']:status='provisional CB'
                else:status='matched CB'
                if r.get('usable_mode') and not r['partial'] and r['driven_frames']==0:
                    status='off only; '+('matched CB' if r['CB_match_eligible'] else 'provisional')
                if rid in EXCLUDED_RUN_IDS:
                    step=temperature_steps[np.argmin(abs(temperature_steps-r['T_mean_mK']))]
                    status=f'excluded: {step:g} mK'
                rows.append([str(r['spectrum_number']),str(rid),str(i.get('next_1d_run_id') or '—'),
                             f"{r.get('T_mean_mK',temps[rid]['T_start_mK']):.2f}",str(c['conductance_run_id']),
                             f"{c['local_slope'].get('slope_S_per_V',0):.4f}",
                             f"{r['primary_area_W']*1e12:.3f}" if r.get('usable_mode') else '—',
                             f"{r['pooled_fit']['gamma_HWHM_Hz']:.1f}" if r.get('usable_mode') else '—',
                             f"{r['undriven_frames']}/{r['driven_frames']}" if r['present'] else '0/0',status])
            ax=fig.add_axes([.05,.14,.91,.72]);ax.axis('off')
            table=ax.table(cellText=rows,colLabels=['#','run_id','1D ID','T(mK)','CB ID','sG(S/V)','A(pW)','γ(Hz)','off/on','status'],loc='center',cellLoc='center',colWidths=[.035,.065,.065,.07,.065,.09,.07,.07,.07,.21])
            table.auto_set_font_size(False);table.set_fontsize(9);table.scale(1,1.7)
            for (row,col),cell in table.get_celld().items():
                cell.set_edgecolor('#d7dee4')
                if row==0:cell.set_facecolor('#173c55');cell.get_text().set_color('white')
                elif row%2==0:cell.set_facecolor('#f1f5f7')
            prose(fig,.1,'A is the comparable, background-subtracted all-slice area. Native-map drive powers are handled separately. Missing/failed records are retained for traceability; they never acquire invented fits.',size=9,width=149)
            finish(pdf,fig,f'08_index_{chunk//19+1}')

        for r in records:
            if not r['present'] or r['run_id'] in EXCLUDED_RUN_IDS:continue
            rid=r['run_id'];folder=ROOT/'spectra'/str(rid);e=read(folder/'extraction.json');c=cal[str(rid)]
            temperature=r['T_mean_mK'];no=e['undriven_frames'];on=e['driven_frames']
            f=np.load(folder/'frequency_saved_Hz.npy')*.5;y=np.load(folder/'psd_saved.npy',mmap_mode='r')
            fig=page(f"Spectrum #{r['spectrum_number']} | run_id {rid} | T={temperature:.2f} mK",
                     f"{e['start_local'][:16].replace('T',' ')} | {no} undriven + {on} driven saved frames | {len(f):,} saved frequency bins")
            gs=fig.add_gridspec(2,2,left=.07,right=.94,bottom=.17,top=.83,hspace=.43,wspace=.3,height_ratios=[1.04,1])
            for k,(a,b,title) in enumerate([(0,no,'Undriven map'),(no,no+on,'Driven map')]):
                ax=fig.add_subplot(gs[0,k])
                if b>a:
                    vals=np.asarray(y[a:b])*1e15
                    norm=LogNorm(max(.1,float(np.percentile(vals,1))),float(np.max(vals))) if k else None
                    im=ax.imshow(vals,origin='lower',aspect='auto',interpolation='none',extent=[f[0]/1e3,f[-1]/1e3,0,b-a],cmap='magma',norm=norm,
                                 vmin=None if norm else float(np.percentile(vals,1)),vmax=None if norm else float(np.percentile(vals,99.7)))
                    fig.colorbar(im,ax=ax,pad=.02,label='fW/Hz',fraction=.045)
                else:ax.text(.5,.5,'No driven frames saved',ha='center',transform=ax.transAxes)
                ax.set(xlabel='Baseband frequency offset (kHz)',ylabel='Saved frame index',title=title)
            ax=fig.add_subplot(gs[1,0]);means=np.load(folder/'means.npz')
            if r.get('usable_mode'):
                p=r['pooled_fit'];tf=np.load(folder/'thermal_fits.npz');x=tf['f_Hz']
                ax.plot(x,tf['mean_W_Hz']*1e15,lw=1,label='Undriven time mean')
                ax.plot(x,model_psd(x,p)*1e15,lw=1.5,label='Lorentzian + background')
                ax.plot(x,background(x,p['background_params'])*1e15,'--',label='Subtracted background')
                ax.plot(x,tf['shifted_mean_W_Hz']*1e15,lw=.8,alpha=.65,label='Cross-shifted mean')
                ax.set_xlim(p['centre_Hz']-1000,p['centre_Hz']+1000)
                ax.set_title(f"γ={p['gamma_HWHM_Hz']:.1f}Hz | A={r['primary_area_W']*1e12:.3f}pW")
            else:
                ax.semilogy(means['f']*.5,means['no']*1e15);ax.set_title('Configuration anomaly; no thermal fit')
            ax.set(xlabel='Baseband offset (Hz)',ylabel='PSD (fW/Hz)');ax.legend(fontsize=7);ax.grid(alpha=.2)
            ax=fig.add_subplot(gs[1,1]);cb=np.load(ROOT/'conductance'/f"cb_{c['conductance_run_id']}.npz")
            # Conductance cache keys are kept independent of the PDF implementation.
            gate=cb['gate'];g=cb['G'];ax.plot(gate,g*1e6,lw=1)
            gv=c['gate_V_used'];ax.axvline(gv,color='#c22',ls='--',label=f'ch06={gv:.7f}V')
            if abs(c['snapshot_ch06_V']-gv)>1e-6:ax.axvline(c['snapshot_ch06_V'],color='purple',ls=':',label='Snapshot gate')
            ax.set(xlabel='Gate ch06 (V)',ylabel='G (µS)',title=f"CB run_id{c['conductance_run_id']} | sG={c['local_slope']['slope_S_per_V']:.4f}S/V")
            ax.set_xlim(gv-.0008,gv+.0008);ax.ticklabel_format(axis='x',style='plain',useOffset=False);ax.tick_params(axis='x',labelsize=8);ax.legend(fontsize=7);ax.grid(alpha=.2)
            flags='; '.join(r.get('quality_flags',[])[:2])
            prose(fig,.12,'Every saved frame/frequency bin is plotted without analysis binning. The frame index avoids the eightfold saved-time bug. Undriven colours saturate at99.7%; driven colours are logarithmic. Fits use comparable voltage-compressed thermal data.',size=8.5,width=165)
            fig.text(.06,.065,textwrap.shorten(flags,width=175,placeholder='…'),fontsize=8.5,color='#80512a')
            finish(pdf,fig,f"atlas_{r['spectrum_number']:02d}_{rid}")

        # Actual fitted slice spectra, in addition to every run's averaged fit.
        for chunk in range(0,len(full),4):
            fig=page('Individual undriven slices and fitted Lorentzians','Representative time slices; all saved undriven slices are fitted and retained in the analysis tables')
            axes=fig.subplots(2,2);fig.subplots_adjust(left=.08,right=.95,bottom=.13,top=.83,hspace=.45,wspace=.28)
            for ax,r in zip(axes.flat,full[chunk:chunk+4]):
                folder=ROOT/'spectra'/str(r['run_id']);f=np.load(folder/'frequency_comparable_saved_Hz.npy')*.5
                y=np.load(folder/'psd_comparable_saved.npy');fits=read(folder/'slice_fits.json');p=r['pooled_fit']
                for i,col in zip(np.linspace(0,r['undriven_frames']-1,3).astype(int),['#296c9c','#de9b32','#509b72']):
                    ax.plot(f,(y[i]-background(f,fits[i]['background_params']))*1e15,lw=.7,alpha=.55,color=col)
                    ax.plot(f,lorentzian(f,fits[i]['amplitude_W_Hz'],fits[i]['centre_Hz'],fits[i]['gamma_HWHM_Hz'])*1e15,color=col,label=f'frame{i+1}:γ{fits[i]["gamma_HWHM_Hz"]:.0f}Hz')
                ax.set(xlim=(p['centre_Hz']-650,p['centre_Hz']+650),xlabel='Baseband frequency (Hz)',ylabel='Residual PSD (fW/Hz)',title=f"#{r['spectrum_number']} | run_id{r['run_id']} | {r['T_mean_mK']:.1f}mK")
                ax.legend(fontsize=7);ax.grid(alpha=.2)
            for ax in axes.flat[len(full[chunk:chunk+4]):]:ax.axis('off')
            finish(pdf,fig,f'slice_fits_{chunk//4+1}')
        ring_builder=ROOT/'ringupdown/build_memo.py'
        if ring_builder.exists():
            spec=importlib.util.spec_from_file_location('january_ring_memo',ring_builder)
            module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
            for i,ring_fig in enumerate(module.make_figures()):
                finish(pdf,ring_fig,f'rings_page_{i+1:02d}')
        fig=page('Limits on the temperature claim','The analysis is reproducible; a few acquisition details remain experimentally identifiable')
        if 53.5 in omitted_steps:
            cold_limit='1. CB normalization cancels the measured gate-position dependence, assuming the RF transfer function and gate-to-motion coupling stay constant. The lowest retained thermal points, near60 and70mK, use an older CB scan at~55.9mK. Their normalization remains provisional. The53.5mK thermal points are excluded; independent cold ringup/down traces remain as decay-rate checks.'
        else:
            cold_limit='1. CB normalization cancels the measured gate-position dependence, assuming the RF transfer function and gate-to-motion coupling stay constant. Early cold points use a CB recorded12–16hours earlier at~55.9mK. Their normalization is provisional; the53.5mK mode temperature cannot be independently fixed by that old scan.'
        prose(fig,.86,cold_limit)
        power=scaling['primary_fits']['power_law']
        exponent=power['parameters']['exponent']
        interval=power['parameters']['exponent_conditional95_interval']
        slope_ps=[s['fits']['power_law']['parameters']['exponent'] for s in scaling['slope_model_sensitivity']]
        native_note='The native-only check now covers just140 and160mK.' if EXCLUDED_RUN_IDS else 'Native140–180mK results remain nonmonotonic.'
        model_note='The proportional-T model has the lowest AICc for this subset; affine and power-law alternatives remain plausible.' if EXCLUDED_RUN_IDS else 'Proportional, affine and power-law models are not decisively distinguished.'
        prose(fig,.70,f'2. {n_primary} matched complete runs at {n_steps} temperatures give C_G ∝ T^p with p≈{exponent:.2f} (conditional95% interval{interval[0]:.2f}–{interval[1]:.2f}). CB derivative choices give p≈{min(slope_ps):.2f}–{max(slope_ps):.2f}. {model_note} {native_note} These are scaling tests; mass, displacement coupling and electronics gain remain uncalibrated.')
        prose(fig,.54,'3. A strong tone confirms saved frequencies are twice physical frequency for native2071. The same factor is used conditionally for compressed spectra and agrees with the cold ring PSD linewidth. Alternative acquisition targeting conventions and uncertain FFT window normalization remain systematic limits.')
        prose(fig,.39,'4. The drive ruler is conditional on constant applied force. Stored maximum-FFT scalars cannot fully reconstruct early coherent line powers. The same-amplitude2071/2075 discrepancy must be checked in the notes or output-state history before inferring a mode temperature from the drive ratio.')
        prose(fig,.23,'5. Field coherence and spectral linewidth can include dephasing. Energy decay is the relevant damping test, but a low-SNR/non-exponential energy ACF is not a precise decay-rate measurement. Rings occur only at the cold plateau; they do not establish a temperature-dependent damping law.')
        fig.text(.06,.10,'FFT conventions: https://docs.zhinst.com/uhf_user_manual/functional_description/sw_trigger.html',fontsize=8)
        finish(pdf,fig,'99_limits')
    print(pdfpath,flush=True)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output_filename',nargs='?',default='CD11_D7_C1_160MHz_temperature_CB_drive_ringdown.pdf')
    parser.add_argument('--without-180mK',action='store_true',dest='without_180mK')
    parser.add_argument('--exclude-run-id',type=int,action='append',default=[])
    parser.add_argument('--scaling-dir',type=Path,help='Cached scaling audit computed with exactly the requested exclusions.')
    args=parser.parse_args()
    exclusions=set(args.exclude_run_id)
    if args.without_180mK:exclusions.add(2081)
    main(args.output_filename,excluded_run_ids=exclusions,scaling_directory=args.scaling_dir)
