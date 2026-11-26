"""Plots, rates and Q comparison for the read-only ring-up/down analysis."""
import json
import textwrap
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from ringupdown_analysis import HERE, OUT, lor

ROOT=HERE.parents[2]
PDF=ROOT/'output'/'pdf'/'CD11_D7_C1_ringupdown_quality_factors.pdf'
PLOTS=ROOT/'output'/'plots'/'cd11_ringupdown'
ROWS=json.loads((OUT/'results.json').read_text())
INV={r['run_id']:r for r in json.loads((OUT/'inventory.json').read_text())}
GROUPS=json.loads((OUT/'summary.json').read_text())
CLEAR=[g for g in GROUPS if g['resolved']]
COLORS={'PSD':'#286491','field':'#d27b20','energy':'#2d8b5c','ring':'#8a5c9d'}
plt.rcParams.update({'font.size':10,'axes.titlesize':11,'axes.labelsize':10,'legend.fontsize':8,
                     'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':160})


def head(fig,title,sub=''):
    fig.suptitle(title,x=.055,y=.974,ha='left',fontsize=19,color='#153d5a',weight='bold')
    if sub:fig.text(.055,.925,sub,fontsize=10,color='#34495e',va='top')


def foot(fig,text):
    fig.text(.055,.035,text,ha='left',va='bottom',fontsize=8,color='#34495e',wrap=True)


def panel(ax,title,xlabel,ylabel):
    ax.set(title=title,xlabel=xlabel,ylabel=ylabel);ax.grid(alpha=.17)


def pairs(g):
    return [r for r in ROWS if r['run'] in g['runs']]


def mean_sd(d):return f"{d['gamma_Hz']:.0f} ± {d['SD_Hz']:.0f}"


def model_exp(t,fit):return fit['amplitude']*np.exp(-t/fit['tau_ms'])+fit['offset']


def summary():
    fig=plt.figure(figsize=(11.7,8.3));head(fig,'Ring-up/down and thermal linewidths',
        'CD11_D7_C1 | 16-17 October 2024 | temperatures from the minute-resolution MC plate log')
    paragraphs=[
       '23 records contain 69 saved one-second bursts: 46 driven and 23 undriven. Each undriven correlation uses '
       '0.05-0.95 s of its own burst. Six early 45.89 mK records strongly suppress the mechanical band; '
       'the first 700 mK group has a weak undriven line. Their mechanical decay rates remain unresolved.',
       'The undriven PSD linewidths agree reasonably with the earlier spectra. Field correlations decay faster '
       'than a single Lorentzian predicts; the fitted exponential is an effective rate. Energy correlations '
       'decay more slowly and survive two filter widths at 100, 400 and the later 700 mK step. Direct transients '
       'are noisier, and ring-up does not give a consistent independent Q.',
       'A slower energy decay could reflect frequency noise or changes in transduction. These records do not '
       'establish which mechanism dominates, so the energy-based Q values are tentative.'
    ]
    y=.865
    for p in paragraphs:
        lines=textwrap.wrap(p,143);fig.text(.055,y,'\n'.join(lines),fontsize=10,va='top',linespacing=1.5)
        y-=.041*len(lines)+.012
    fig.text(.055,.49,r'$\Gamma_A=1/(2\pi\tau_A),\quad\Gamma_E=1/(4\pi\tau_E),\quad'
             r'Q=f_m/(2\Gamma),\quad\kappa_E=4\pi\Gamma$',fontsize=14)
    fig.text(.055,.448,r'$|g_1|\sim e^{-\tau/\tau_A};\quad'
             r'\langle E(t)E(t+\tau)\rangle/\langle E\rangle^2=1+B e^{-\tau/\tau_E},\quad E=x^2+y^2$',fontsize=13)
    cells=[]
    for g in CLEAR:
        energy='unresolved' if '50 mK'==g['label'] else mean_sd(g['band_1800'])
        erate=None if energy=='unresolved' else g['band_1800']['gamma_Hz']
        cells.append([f"{g['T_mK']:.2f}",str(g['N']),f"{g['spectrum_gamma_Hz']:.0f}",mean_sd(g['PSD']),mean_sd(g['field']),
                      energy,f"{g['PSD']['Q']/1e5:.2f}",'-' if erate is None else f"{121895000/(2*erate)/1e5:.2f}"])
    ax=fig.add_axes([.055,.14,.90,.245]);ax.axis('off')
    tab=ax.table(cellText=cells,colLabels=['T (mK)','N','Prior Γ','Off PSD Γ','Field Γ','Energy Γ\nσ=1800 Hz',
                          'Q PSD\n×10⁵','Q energy\n×10⁵'],loc='center',cellLoc='center',colWidths=[.105,.055,.1,.16,.14,.18,.12,.12])
    tab.auto_set_font_size(False);tab.set_fontsize(10);tab.scale(1,2.05)
    for (i,j),cell in tab.get_celld().items():
        cell.set_edgecolor('#d8e2e8')
        if i==0:cell.set_facecolor('#eaf1f6');cell.set_text_props(weight='bold',color='#153d5a')
    foot(fig,'All Γ values are physical HWHM-equivalent Hz; ± is run-to-run SD, not SEM. Q uses fₘ ≈ 121.895 MHz.\n'
             'The saved spectrum offset axis is twice physical Hz (verified with detuned drive tones): Γprior = Γsaved / 2.\n'
             'Energy is raw x²+y²: no mean or voltage background is subtracted before squaring. The fit has a free constant baseline.\n'
             'Physical distinction between ringdown and spectral Q: Schneider et al., Nature Communications 5, 5819 (2014), doi:10.1038/ncomms6819.')
    return fig


def comparison():
    fig,axes=plt.subplots(1,3,figsize=(14,8));fig.subplots_adjust(left=.065,right=.97,top=.82,bottom=.19,wspace=.34)
    head(fig,'Rates and quality factors versus temperature','Clear records | T = 45.89, 100.00, 398.90 and 699.62 mK')
    temp=np.array([g['T_mK'] for g in CLEAR])
    for name,label,color in [('PSD','Undriven PSD',COLORS['PSD']),('field','Field ACF',COLORS['field'])]:
        val=np.array([g[name]['gamma_Hz'] for g in CLEAR]);sd=np.array([g[name]['SD_Hz'] for g in CLEAR])
        axes[0].errorbar(temp,val,yerr=sd,marker='o',capsize=3,color=color,label=label)
        axes[1].errorbar(temp,121895000/(2*val)/1e5,yerr=121895000/(2*val)/1e5*sd/val,
                        marker='o',capsize=3,color=color,label=label)
    prior=[g['spectrum_gamma_Hz'] for g in CLEAR]
    axes[0].plot(temp,prior,'k--s',ms=5,label='Previous thermal spectra')
    axes[1].plot(temp,121895000/(2*np.array(prior))/1e5,'k--s',ms=5,label='Previous thermal spectra')
    valid=CLEAR[1:];tv=[g['T_mK'] for g in valid];ev=np.array([g['band_1800']['gamma_Hz'] for g in valid]);sd=np.array([g['band_1800']['SD_Hz'] for g in valid])
    axes[0].errorbar(tv,ev,yerr=sd,marker='D',capsize=3,color=COLORS['energy'],label='Energy ACF, tentative')
    axes[1].errorbar(tv,121895000/(2*ev)/1e5,yerr=121895000/(2*ev)/1e5*sd/ev,
                    marker='D',capsize=3,color=COLORS['energy'],label='Energy ACF, tentative')
    panel(axes[0],'Physical decay-rate equivalents','MC plate temperature (mK)','Γ (Hz)')
    panel(axes[1],'Spectral Q and tentative energy Q','MC plate temperature (mK)','Q (×10⁵)')
    for ax in axes[:2]:ax.set_xlim(0,740);ax.legend(loc='upper left')
    for g in CLEAR:
        rr=pairs(g);axes[2].scatter([r['PSD']['gamma_Hz'] for r in rr],[r['field']['gamma_Hz'] for r in rr],s=35,
                                  label=f"{g['T_mK']:.1f} mK")
    axes[2].plot([0,380],[0,380],'k--',label='Equal rates');axes[2].set(xlim=(0,380),ylim=(0,400))
    panel(axes[2],'Same undriven samples','Lorentzian PSD Γ (Hz)','Exponential field ACF Γ (Hz)');axes[2].legend()
    foot(fig,'Error bars: run-to-run SD. The field ACF gives systematically higher rates than the Lorentzian PSD, so the exponential\n'
             'and Lorentzian are approximations to the observed line shape. Energy Q is not a confirmed intrinsic dissipation Q.')
    return fig


def spectra():
    fig,axes=plt.subplots(2,3,figsize=(14,9));fig.subplots_adjust(left=.065,right=.98,top=.84,bottom=.12,hspace=.45,wspace=.32)
    head(fig,'Undriven spectra and Lorentzian fits','Each PSD uses only its stationary, undriven burst | native Welch spacing = 3.35 physical Hz')
    for g,ax in zip(GROUPS,axes.flat):
        rr=pairs(g)
        ymax=0
        for r in rr:
            a=dict(np.load(OUT/f"processed_{r['run']}.npz"));f=a['f'];p=a['PSD']
            if g['resolved']:
                fit=r['PSD'];scale=fit['floor_V2_Hz'];ax.plot(f,p/scale,lw=.55,alpha=.32,label=str(r['run']))
                ax.plot(f,lor(f,fit['height_V2_Hz'],fit['center_Hz'],fit['gamma_Hz'],fit['floor_V2_Hz'])/scale,lw=1)
                ymax=max(ymax,float(np.percentile(p[abs(f)<800]/scale,99.5)))
            elif r['filtered']:
                ax.semilogy(f,p/np.max(p),lw=.8,label=str(r['run']))
            else:ax.plot(f,p/np.median(p[(abs(f)>1500)&(abs(f)<3000)]),lw=.6,alpha=.5,label=str(r['run']))
        title=f"{g['T_mK']:.2f} mK | runs {g['runs'][0]}-{g['runs'][-1]}"
        if g['resolved']:
            title+=f"\nΓoff = {mean_sd(g['PSD'])} Hz; Γprior = {g['spectrum_gamma_Hz']:.0f} Hz"
            ax.set(xlim=(-800,800),ylim=(0,ymax*1.12))
        elif g['label']=='50 mK filtered':
            title+='\nStrong low-pass suppression: no mechanical Γ';ax.set(xlim=(-800,800),ylim=(1e-15,2))
        else:title+='\nWeak line: Γ not retained';ax.set(xlim=(-800,800),ylim=(0,5))
        panel(ax,title,'Physical frequency from demod carrier (Hz)','PSD / off-resonance floor' if not rr[0]['filtered'] else 'PSD / maximum')
    foot(fig,'Solid smooth curves are the separate Lorentzian + constant-floor fits; fluctuations are shown at their saved resolution.\n'
             'The two 700 mK groups use different gate positions and acquisition dates. The first remains visible for later review.')
    return fig


def field():
    fig,axes=plt.subplots(2,2,figsize=(13,9));fig.subplots_adjust(left=.07,right=.97,top=.84,bottom=.12,hspace=.38,wspace=.28)
    head(fig,'Undriven field autocorrelations','Burst mean removed only for g₁ | fit starts at 0.30 ms, ends at 12 ms | lag zero is excluded')
    for g,ax in zip(CLEAR,axes.flat):
        a=dict(np.load(OUT/f"group_{g['runs'][0]}.npz"));t=a['lag']*1000
        for r in pairs(g):
            rr=dict(np.load(OUT/f"processed_{r['run']}.npz"));ax.plot(t,abs(rr['g1']),color='.75',lw=.6)
        ax.plot(t,a['g1_abs'],color=COLORS['PSD'],lw=1.6,label='Mean |g₁|')
        fit=g['pooled_field'];keep=(t>=fit['start_ms'])&(t<=12)
        ax.plot(t[keep],model_exp(t[keep],fit),color=COLORS['field'],lw=1.8,
                label=f"Exponential fit: Γ={fit['gamma_Hz']:.0f} Hz")
        start=.3;j=np.argmin(abs(t-start));gamma=g['PSD']['gamma_Hz']
        pred=(a['g1_abs'][j]-fit['offset'])*np.exp(-2*np.pi*gamma*(t-start)/1000)+fit['offset']
        ax.plot(t[keep],pred[keep],'k--',lw=1.2,label=f"Same-data PSD prediction: Γ={gamma:.0f} Hz")
        gf=[]
        for r in pairs(g):
            q=r['field_gaussian'];gf.append(q['amplitude']*np.exp(-.5*(t/q['tau_ms'])**2)+q['offset'])
        ax.plot(t,np.mean(gf,axis=0),color=COLORS['energy'],lw=1,ls=':',label='Gaussian shape check')
        ymax=max(.05,float(a['g1_abs'][j])*1.45)
        ax.set(xlim=(0,12),ylim=(0,ymax));ax.legend(loc='upper right')
        panel(ax,f"T = {g['T_mK']:.2f} mK | N = {g['N']} | Γrun = {mean_sd(g['field'])} Hz",'Lag (ms)',r'$|C_z(\tau)|/C_z(0)$')
        ax.text(.03,.93,'Lag-zero white-noise spike = 1\n(outside the zoom)',transform=ax.transAxes,fontsize=8,va='top')
    foot(fig,'Gray: separate runs. Blue: mean of run magnitudes. The magnitude has a positive finite-record floor, fitted as a free constant.\n'
             'The early curvature and departures from the PSD prediction limit a single exponential interpretation.')
    return fig


def energy_page(g):
    a=dict(np.load(OUT/f"group_{g['runs'][0]}.npz"));t=a['lag']*1000
    fig,axes=plt.subplots(2,2,figsize=(13,9));fig.subplots_adjust(left=.07,right=.97,top=.84,bottom=.12,hspace=.43,wspace=.28)
    head(fig,f"Raw energy correlation | T = {g['T_mK']:.2f} mK",f"Runs {g['runs'][0]}-{g['runs'][-1]} | E = x²+y² as measured; no mean subtraction before squaring")
    ax=axes[0,0];ax.plot(t,a['EE'],color=COLORS['PSD'],label='Raw ⟨EE⟩ / ⟨E⟩²')
    ax.fill_between(t,a['EE']-a['EE_SEM'],a['EE']+a['EE_SEM'],color=COLORS['PSD'],alpha=.18)
    ax.plot(t,a['gaussian'],'k--',label='Gaussian reference from field')
    pf=g['pooled_energy'];keep=(t>=pf['start_ms'])&(t<=12);ax.plot(t[keep],model_exp(t[keep],pf),color=COLORS['field'],label='Exponential + constant')
    ax.set(ylim=(.96,1+max(.12,float(a['EE'][np.argmin(abs(t-.3))]-1)*1.35)))
    panel(ax,f"Broadband | raw g₂(0) = {a['EE'][0]:.2f}",'Lag (ms)','Raw energy correlation')
    ax=axes[0,1];ax.plot(t,a['EXX'],label='Raw x² correlation');ax.plot(t,a['EYY'],label='Raw y² correlation')
    ax.set(ylim=(.90,1+max(.25,float(max(a['EXX'][4],a['EYY'][4])-1)*1.4)))
    panel(ax,'Quadrature energies | measured offsets retained','Lag (ms)','⟨X(t)X(t+τ)⟩ / ⟨X⟩²')
    for sigma,ax in zip([600,1800],axes[1]):
        key='energy_'+str(sigma);fit=g['band_'+str(sigma)]['pooled_fit']
        ax.plot(t,a[key],color=COLORS['PSD'],label='Raw band-limited g₂')
        ax.fill_between(t,a[key]-a[key+'_SEM'],a[key]+a[key+'_SEM'],color=COLORS['PSD'],alpha=.18)
        ax.plot(t,a['gaussian_'+str(sigma)],'k--',label='Gaussian reference')
        keep=(t>=fit['start_ms'])&(t<=12);ax.plot(t[keep],model_exp(t[keep],fit),color=COLORS['field'],lw=1.8,
            label=f"Pooled fit: τE={fit['tau_ms']:.2f} ms; ΓE={fit['gamma_Hz']:.0f} Hz")
        ax.axvspan(0,fit['start_ms'],color='.8',alpha=.2)
        ymax=1+max(.25,float(a[key][np.argmin(abs(t-fit['start_ms']))]-1)*1.4)
        ax.set(ylim=(.93,ymax))
        panel(ax,f"Gaussian frequency filter σ = {sigma} Hz\nMean run ΓE = {mean_sd(g['band_'+str(sigma)])} Hz",'Lag (ms)','Raw energy correlation')
    for ax in axes.flat:
        ax.axhline(1,color='.4',lw=.9,ls=':');ax.set_xlim(0,20);ax.legend(fontsize=8,loc='upper right')
    note='50 mK energy rate is unresolved: fit window and filter width change the result strongly.' if g['label']=='50 mK' else \
         'The slower energy correlation survives both widths; its attribution to intrinsic mechanical damping remains tentative.'
    foot(fig,note+'\nShading: run-to-run SEM. The level 1 is ⟨E⟩². Gray excluded lags span three filter times 1/(2πσ); fits end at 12 ms.\n'
             'Gaussian reference retains the measured complex mean and anomalous quadrature covariance; it is not subtracted from raw E.')
    return fig


def rings(g):
    rr=pairs(g);fig,axes=plt.subplots(len(rr),3,figsize=(14, max(8,len(rr)*2.35)),squeeze=False)
    fig.subplots_adjust(left=.06,right=.98,top=.85,bottom=.18,hspace=.75,wspace=.32)
    head(fig,f"Direct transients | T = {g['T_mK']:.2f} mK",'Individual saved samples | switch edges detected in x/y; wall-clock metadata delays are not used as exact alignment')
    for r,axs in zip(rr,axes):
        with np.load(OUT/f"raw_{r['run']}.npz") as a:t=a['t'];z=a['x']+1j*a['y']
        mu=r['off_mean_real']+1j*r['off_mean_imag'];i,j=INV[r['run']]['blocks'][1];u=t[i:j]-t[i]
        fit=r['ringdown'];axs[0].plot(u*1000,abs(z[i:j]-mu)*1e6,color='.6',lw=.6)
        use=(u>=fit['t0_s']+fit['start_ms']/1000)&(u<=fit['t0_s']+fit['end_ms']/1000)
        pred=np.sqrt(fit['amplitude2_V2']*np.exp(-2*(u[use]-fit['t0_s'])/(fit['tau_ms']/1000))+fit['floor_V2'])
        axs[0].plot(u[use]*1000,pred*1e6,color=COLORS['field'],lw=1.8,ls='--' if fit['flags'] else '-')
        axs[0].axvline(fit['t0_s']*1000,color='.3',ls=':',lw=.8)
        mark=' *' if fit['flags'] else ''
        panel(axs[0],f"Run {r['run']} | down τA={fit['tau_ms']:.2f} ms{mark}",'Time from burst start (ms)','Amplitude (µV)')
        for fit,label,color in zip(r['ringup'],['first','last'],[COLORS['PSD'],COLORS['energy']]):
            i,j=INV[r['run']]['blocks'][fit['block']];u=t[i:j]-t[i];zz=z[i:j];steady=zz[(u>.1)&(u<.95)]
            axs[1].plot(u*1000,abs(zz-mu)*1e6,color=color,lw=.55,alpha=.8,label=label+' burst')
            axs[2].plot(u*1000,abs(zz-steady.mean())*1e6,color=color,lw=.4,alpha=.28)
            use=(u>=fit['t0_s']+fit['start_ms']/1000)&(u<=fit['t0_s']+fit['end_ms']/1000)
            pred=np.sqrt(fit['amplitude2_V2']*np.exp(-2*(u[use]-fit['t0_s'])/(fit['tau_ms']/1000))+fit['floor_V2'])
            mark=' *' if fit['flags'] else ''
            axs[2].plot(u[use]*1000,pred*1e6,color=color,lw=1.8,ls='--' if fit['flags'] else '-',
                        label=f"{label} τA={fit['tau_ms']:.2f} ms{mark}")
        panel(axs[1],f"Run {r['run']} | both turn-on bursts",'Time from burst start (ms)','Amplitude (µV)')
        panel(axs[2],'Turn-on: distance to steady state','Time from burst start (ms)','Transient (µV)')
        axs[1].legend(fontsize=7,loc='upper right');axs[2].legend(fontsize=7,loc='upper right')
        for ax in axs:ax.set_xlim(0,25)
    foot(fig,'Amplitude = |z - undriven complex mean|; turn-on transient = |z - driven steady complex mean|. Both turn-on bursts are shown.\n'
             'The envelope model is √[A² exp(-2t/τA) + σnoise²], fitted to squared magnitude with the stationary noise level fixed.\n'
             '* / dashed: weak transient, boundary or strong fit-window sensitivity; these Q values are not retained as reliable damping estimates.\n'
             'Turn-on fits use distance to the final complex steady state; they test a linear step response and fail for several records.')
    return fig


def unresolved():
    fig,axes=plt.subplots(2,2,figsize=(13,9));fig.subplots_adjust(left=.07,right=.97,top=.84,bottom=.14,hspace=.46,wspace=.27)
    head(fig,'Records retained as unresolved','45.89 mK: runs 2785-2790 | 700.15 mK first group: runs 2902-2904')
    for rid,ax in [(2786,axes[0,0]),(2902,axes[1,0])]:
        with np.load(OUT/f'raw_{rid}.npz') as a:t=a['t'];z=a['x']+1j*a['y']
        step=max(1,len(t)//20000);ax.plot(t[::step],abs(z[::step])*1e6,lw=.5)
        panel(ax,f"Run {rid} | T={next(r['T_mK'] for r in ROWS if r['run']==rid):.2f} mK",'Saved time (s)','|z| (µV)')
    for g,ax in [(GROUPS[0],axes[0,1]),(GROUPS[4],axes[1,1])]:
        for r in pairs(g):
            a=dict(np.load(OUT/f"processed_{r['run']}.npz"));ax.plot(a['lag']*1000,abs(a['g1']),lw=.8,label=str(r['run']))
        ax.set(xlim=(0,50 if g==GROUPS[0] else 12),ylim=(0,1.05 if g==GROUPS[0] else .08))
        panel(ax,f"T={g['T_mK']:.2f} mK | {'slow filtered response' if g==GROUPS[0] else 'weak mechanical correlation'}",'Lag (ms)','|g₁|');ax.legend()
    foot(fig,'All 23 records remain in the inventory and CSV. Six early cold traces have extreme suppression above the low-frequency band,\n'
             'despite snapshot demod-3 τfilter=8.12 µs: the observed filtering disagrees with that snapshot setting. No mechanical Q is assigned.\n'
             'The first 700 mK ring group matches spectra #19-20, already marked for notebook review; its missing strong line does not prove the reason.\n'
             'Saved sampling grid = 13.730 kSa/s, about half the snapshot demod-3 rate 27.466 kSa/s. Correlations never cross burst boundaries.')
    return fig


def table_page(selected,title):
    fig=plt.figure(figsize=(14,8.3));head(fig,title,'All Γ in physical Hz; τ in ms | starred values are exploratory or unresolved')
    ax=fig.add_axes([.035,.17,.93,.63]);ax.axis('off');cells=[]
    for r in selected:
        unresolved=r['filtered'] or bool(r['PSD']['flags'])
        f=lambda key:'-' if unresolved else f"{r[key]['gamma_Hz']:.0f}"+('*' if r[key]['flags'] else '')
        energy=[]
        for sigma in ['600','1800']:
            fit=r.get('band_energy',{}).get(sigma,{}).get('raw_fit')
            energy.append('-' if fit is None else f"{fit['gamma_Hz']:.0f}"+('*' if fit['flags'] or r['T_mK']<60 else ''))
        ups=['-' if v['tau_ms']<.1 or unresolved else f"{v['tau_ms']:.2f}"+('*' if v['flags'] else '') for v in r['ringup']]
        status='filtered' if r['filtered'] else ('weak line' if r['PSD']['flags'] else 'line resolved')
        cells.append([str(r['run']),f"{r['T_mK']:.2f}",f('PSD'),f('field'),*energy,
                      '-' if unresolved else f"{r['ringdown']['tau_ms']:.2f}"+('*' if r['ringdown']['flags'] else ''),
                      '/'.join(ups),','.join(str(v['number']) for v in r['ref_spectra']),status])
    labels=['Run','T (mK)','PSD Γ','Field Γ','E Γ\nσ600','E Γ\nσ1800','Down τA','Up τA\nfirst/last','Thermal\nspectrum #','Status']
    tab=ax.table(cellText=cells,colLabels=labels,loc='center',cellLoc='center',colWidths=[.06,.07,.08,.08,.07,.08,.08,.15,.13,.12])
    tab.auto_set_font_size(False);tab.set_fontsize(9);tab.scale(1,2.35)
    for (i,j),c in tab.get_celld().items():
        c.set_edgecolor('#d8e2e8')
        if i==0:c.set_facecolor('#eaf1f6');c.set_text_props(weight='bold',color='#153d5a')
        elif i%2==0:c.set_facecolor('#f8fafb')
    foot(fig,'Every exponential decay is converted with its appropriate factor: field/amplitude Γ=1/(2πτA); energy Γ=1/(4πτE).\n'
             'CSV contains per-run Q, flags, fit parameters and reference spectrum numbers; JSON includes all tested fit windows.\n'
             'The earlier 700 mK spectra #17-18 have no same-gate ring-up/down partner here. No ring records were found at 200 or 30 mK on these dates.')
    return fig


def main():
    PDF.parent.mkdir(parents=True,exist_ok=True);PLOTS.mkdir(parents=True,exist_ok=True)
    figs=[summary(),comparison(),spectra(),field()]
    figs += [energy_page(g) for g in CLEAR]
    figs += [rings(g) for g in CLEAR]
    figs += [unresolved(),table_page(ROWS[:12],'Fitted values | 45.89 and 100 mK'),table_page(ROWS[12:],'Fitted values | 398.90 and 700 mK')]
    with PdfPages(PDF) as pdf:
        pdf.infodict().update(Title='CD11_D7_C1 ring-up/down quality-factor comparison',Author='CD11 analysis',Subject='Ring transients, field and raw energy correlations versus Lorentzian linewidth')
        for i,fig in enumerate(figs,1):
            fig.text(.97,.018,f'{i}/{len(figs)}',ha='right',fontsize=8,color='.4')
            pdf.savefig(fig);fig.savefig(PLOTS/f'page_{i:02}.png');fig.savefig(PLOTS/f'page_{i:02}.pdf');plt.close(fig)
    memos=OUT/'memos';memos.mkdir(exist_ok=True)
    source='\\documentclass{article}\n\\usepackage{graphicx}\n\\usepackage[paperwidth=14in,paperheight=10in,margin=0in]{geometry}\n\\pagestyle{empty}\n\\begin{document}\n'
    source+='\n'.join('\\noindent\\includegraphics[width=\\paperwidth,height=\\paperheight,keepaspectratio]{../../../../../output/plots/cd11_ringupdown/page_%02d.pdf}\\newpage'%i for i in range(1,len(figs)+1))
    source+='\n\\end{document}\n';(memos/'ringupdown_memo.tex').write_text(source)
    print('PDF',PDF,'pages',len(figs),flush=True)


if __name__=='__main__':main()
