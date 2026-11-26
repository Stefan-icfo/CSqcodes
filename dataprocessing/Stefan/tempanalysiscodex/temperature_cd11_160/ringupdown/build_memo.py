"""Compact plotting memo for the six saved 160 MHz ring records."""
import json
import textwrap
from pathlib import Path
import numpy as np
from scipy.ndimage import uniform_filter1d
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

HERE=Path(__file__).resolve().parent
ROWS=json.loads((HERE/'results.json').read_text())
INV={r['run_id']:r for r in json.loads((HERE/'inventory.json').read_text())}
SUM=json.loads((HERE/'summary.json').read_text())
POOL=json.loads((HERE/'pooled_results.json').read_text())
CURVES=np.load(HERE/'pooled_curves.npz')
PDF=HERE/'CD11_D7_C1_160MHz_ringupdown_check.pdf'
PLOTS=HERE/'plots'
PLOTS.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'legend.fontsize':8,'axes.titlesize':11})
BLUE='#286491';ORANGE='#d47b22';GREEN='#24816a';PURPLE='#8559a0'


def head(fig,title,subtitle):
    fig.suptitle(title,x=.06,y=.974,ha='left',fontsize=19,weight='bold',color='#153d5a')
    fig.text(.06,.919,subtitle,fontsize=10,color='#34495e',va='top')


def foot(fig,txt):
    fig.text(.06,.047,txt,fontsize=8.5,color='#34495e',va='bottom',linespacing=1.45)


def axes6(title,subtitle):
    fig,axes=plt.subplots(2,3,figsize=(13.5,8.4))
    fig.subplots_adjust(left=.075,right=.975,top=.83,bottom=.16,hspace=.37,wspace=.30)
    head(fig,title,subtitle)
    return fig,axes.ravel()


def lor(f,fit):
    return fit['floor_V2_Hz']+fit['height_V2_Hz']/(1+((f-fit['center_Hz'])/fit['gamma_HWHM_Hz'])**2)


def exp(t,fit):
    return fit['amplitude']*np.exp(-t/fit['tau_ms'])+fit['offset']


def title(ax,row,extra=''):
    ax.set_title(f"run_id={row['run_id']} | T={row['T_mK']:.3f} mK"+('\n'+extra if extra else ''),fontsize=10)
    ax.grid(alpha=.17)


def overview():
    fig=plt.figure(figsize=(13.5,8.4))
    head(fig,'160 MHz mode: ringup/down cross-check',
         'CD11_D7_C1_part2.db | 2 January 2025 | run_id=1978-1983 | exact MC plate log')
    paragraphs=[
        'Six records contain 18 separate one-second bursts: 12 driven and 6 undriven. Each undriven estimate uses its own 0.05-0.95 s interval; burst boundaries are never correlated across. The plate is 53.46-53.49 mK. Runs 1971-1977 are empty.',
        'The undriven PSD resolves a modest mechanical line: HWHM 109 ±18 Hz across records (pooled fit 119 Hz). Field exponential fits give 150 ±26 Hz (pooled 139 Hz). These effective rates are sensitive to the correlation model.',
        'Band-limited raw energy decays more slowly. Pooled rates are 54 Hz for 600 Hz filtering and 32 Hz for 1800 Hz filtering; individual-record scatter is large and the filter-width dependence is material. These are provisional effective correlation rates. They do not establish an intrinsic energy-relaxation Q or an absolute mode temperature.',
        'A coherent drive tone is present at +1.67 Hz relative to demodulation. After correcting its phase rotation, direct transient fits remain strongly dependent on the chosen window and initial signal. No stable direct ringdown/ringup decay rate is retained.'
    ]
    y=.87
    for p in paragraphs:
        wrapped=textwrap.wrap(p,170)
        fig.text(.06,y,'\n'.join(wrapped),fontsize=10,va='top',linespacing=1.4)
        y-=.029*len(wrapped)+.015
    fig.text(.06,.52,r'$\Gamma_A=1/(2\pi\tau_A),\quad\Gamma_E=1/(4\pi\tau_E),\quad Q=f_m/(2\Gamma),\quad f_m\simeq164.048\ {\rm MHz}$',fontsize=13)
    ax=fig.add_axes([.06,.18,.40,.28]);ax.axis('off')
    cells=[['Off PSD','109 ±18','119','Resolved'],['Field ACF','150 ±26','139','Effective exponential'],
           ['Energy,600Hz','54 ±32','54','Filter sensitive'],['Energy,1800Hz','36 ±22','32','Provisional'],
           ['Direct transient','-','-','Unresolved']]
    table=ax.table(cellText=cells,colLabels=['Method','Mean ±SD','Pooled','Assessment'],cellLoc='center',loc='center',colWidths=[.25,.2,.13,.42])
    table.auto_set_font_size(False);table.set_fontsize(9);table.scale(1,1.8)
    for (i,j),cell in table.get_celld().items():
        cell.set_edgecolor('#d8e2e8')
        if i==0:cell.set_facecolor('#eaf1f6');cell.set_text_props(weight='bold')
    ax=fig.add_axes([.535,.21,.415,.24])
    f=CURVES['f'];p=CURVES['PSD']
    ax.plot(f,p/1e-13,color=BLUE,lw=1,label='Six undriven bursts, mean PSD')
    ax.plot(f,lor(f,POOL['PSD'])/1e-13,color=ORANGE,lw=2,label='Pooled Lorentzian + floor')
    ax.set(xlim=(-700,700),ylim=(0,4),xlabel='Physical demod frequency (Hz)',ylabel='PSD (10⁻¹³ V²/Hz)',title='run_id=1978-1983 | T=53.47mK')
    ax.grid(alpha=.17);ax.legend(fontsize=8)
    foot(fig,'Cold thermal spectra run_id=1969,1984,1986 give HWHM 113.2,106.2,108.4 Hz: consistent with the independent ring-record PSD widths.\n'
         'Rates are physical HWHM-equivalent Hz; ± is SD across 6 independent undriven bursts, not SEM or fit confidence.\n'
         'Saved rate 13730.082 Sa/s; snapshot 13732.910 Sa/s. Demod 3: order 3, tc 8.115 µs, ~10 kHz 3dB bandwidth.\n'
         'Raw energy is E=x²+y²; nothing is subtracted before squaring. Band filtering precedes squaring and is reported separately.')
    return fig


def psd_pages():
    fig,axes=axes6('Undriven spectra and Lorentzian fits',
        'Physical frequency from saved time intervals | 0.05-0.95 s of each separate undriven burst')
    for ax,row in zip(axes,ROWS):
        a=np.load(HERE/f"processed_{row['run_id']}.npz");f=a['f'];p=a['PSD'];fit=row['PSD']
        ax.plot(f,p/1e-13,color=BLUE,lw=.7,label='Undriven Welch PSD')
        ax.plot(f,lor(f,fit)/1e-13,color=ORANGE,lw=1.8,label='Lorentzian + floor')
        ax.axhline(fit['floor_V2_Hz']/1e-13,color='0.45',ls=':',lw=1)
        ax.set(xlim=(-900,900),ylim=(0,6),xlabel='Physical frequency (Hz)',ylabel='PSD (10⁻¹³ V²/Hz)')
        title(ax,row,f"HWHM={fit['gamma_HWHM_Hz']:.0f}Hz | peak/floor={fit['height_over_floor']:.2f}")
        ax.legend(fontsize=7.5)
    foot(fig,'Fits use ±1500 Hz and exclude ±8 Hz at DC; Welch 4096 samples, 50% overlap, 3.352 Hz frequency bins.\n'
         'These six fits give 109 ±18 Hz. Frequency units are derived from the raw trace dt, independently of the saved spectrum convention.')
    return fig


def field_page():
    fig,axes=axes6('Field autocorrelation and effective exponential fits',
        'Complex field z=x+iy; demean within each undriven burst, then form C_z. Fit |g₁| at 0.3-12 ms.')
    for ax,row in zip(axes,ROWS):
        a=np.load(HERE/f"processed_{row['run_id']}.npz");t=a['lag']*1000
        ax.plot(t,abs(a['g1']),color=BLUE,lw=.9,label='Measured |g₁|')
        fit=row['field'];model=exp(t,fit)
        ax.plot(t[(t>=.3)&(t<=12)],model[(t>=.3)&(t<=12)],color=ORANGE,lw=1.8,label='Exponential + offset')
        begin=np.interp(.3,t,abs(a['g1']))-fit['offset']
        ref=fit['offset']+begin*np.exp(-2*np.pi*row['PSD']['gamma_HWHM_Hz']*(t-.3)/1000)
        ax.plot(t[t>=.3],ref[t>=.3],color='0.5',ls='--',lw=1.1,label='Same-burst PSD rate guide')
        ax.set(xlim=(.25,12),ylim=(0,.10),xlabel='Lag (ms)',ylabel='Normalized field |g₁|')
        title(ax,row,f"effective Γ={fit['gamma_Hz']:.0f}Hz; PSD Γ={row['PSD']['gamma_HWHM_Hz']:.0f}Hz")
        ax.legend(fontsize=7)
    foot(fig,'The 0-lag broadband peak is outside this zoom; the mechanical long-lag field fraction is only a few percent.\n'
         'The PSD reference uses the same burst and is anchored at 0.3 ms. Small residual differences need a model check before a damping claim.')
    return fig


def energy_individual():
    fig,axes=axes6('Band-limited raw energy and Gaussian reference',
        'Filter the complex field around each PSD center; square afterward. Every correlation retains the measured energy mean.')
    for ax,row in zip(axes,ROWS):
        a=np.load(HERE/f"processed_{row['run_id']}.npz");t=a['lag']*1000
        ax.plot(t,a['EE_600'],color=PURPLE,lw=.8,alpha=.65,label='Raw energy,σ=600Hz')
        ax.plot(t,a['EE_1800'],color=BLUE,lw=.9,label='Raw energy,σ=1800Hz')
        ax.plot(t,a['gaussian_1800'],color=GREEN,ls='--',lw=1.2,label='Isserlis reference,1800Hz')
        fit=row['band_energy']['1800']['primary'];mask=(t>=fit['start_ms'])&(t<=12)
        ax.plot(t[mask],exp(t[mask],fit),color=ORANGE,lw=1.7,label='1800Hz effective fit')
        ax.axhline(1,color='0.45',ls=':',lw=1)
        ax.set(xlim=(.3,12),ylim=(.8,1.7),xlabel='Lag (ms)',ylabel='Raw ⟨EE⟩ / ⟨E⟩²')
        title(ax,row,f"Γ_E:600Hz={row['band_energy']['600']['primary']['gamma_Hz']:.0f};1800Hz={fit['gamma_Hz']:.0f}Hz")
        ax.legend(fontsize=6.8)
    foot(fig,'Raw E=x²+y². The expected long-lag baseline 1 is marked; no mean is removed before squaring. Short filter peaks are outside the zoom.\n'
         'Both Gaussian widths use 25 ms edge trimming. Energy fits start after 3/(2πσ) and at least 4 raw lags; 6-record scatter remains large.')
    return fig


def energy_averages():
    fig,axes=plt.subplots(2,2,figsize=(13.5,8.4))
    fig.subplots_adjust(left=.075,right=.97,top=.82,bottom=.16,hspace=.33,wspace=.25)
    head(fig,'Averaged raw energy: baseline, filter and Isserlis checks',
        'run_id=1978-1983 | T=53.47mK | every curve is an average of correlations from separate undriven bursts')
    t=CURVES['lag']*1000
    for ax,name,key,gg,color in (
        (axes[0,0],'Broadband raw energy','EE','gaussian',BLUE),
        (axes[0,1],'Gaussian filterσ=600Hz','EE_600','gaussian_600',PURPLE),
        (axes[1,0],'Gaussian filterσ=1800Hz','EE_1800','gaussian_1800',BLUE)):
        ax.plot(t,CURVES[key],color=color,lw=1.2,label='Measured raw ⟨EE⟩ / ⟨E⟩²')
        ax.plot(t,CURVES[gg],color=GREEN,lw=1.5,ls='--',label='Measured-field Isserlis reference')
        fit=POOL['energy']['broadband' if key=='EE' else key.split('_')[1]]['primary']
        mask=(t>=fit['start_ms'])&(t<=12)
        ax.plot(t[mask],exp(t[mask],fit),color=ORANGE,lw=1.5,label='Effective exponential + offset')
        ax.axhline(1,color='0.4',ls=':',lw=1)
        ax.set(title=f'{name} | run_id=1978-1983 |53.47mK',xlabel='Lag (ms)',ylabel='Raw ⟨EE⟩ / ⟨E⟩²',xlim=(.3,20),ylim=(.97,1.07) if key=='EE' else (.97,1.35))
        ax.grid(alpha=.17);ax.legend(fontsize=7.5)
    ax=axes[1,1]
    ax.plot(t,CURVES['EXX'],color=BLUE,lw=1,label='Raw x² correlation')
    ax.plot(t,CURVES['EYY'],color=PURPLE,lw=1,label='Raw y² correlation')
    ax.plot(t,CURVES['EE'],color=ORANGE,lw=1.2,label='Raw x²+y² energy correlation')
    ax.axhline(1,color='0.4',ls=':',lw=1)
    ax.set(title='Quadrature power check | run_id=1978-1983 |53.47mK',xlabel='Lag (ms)',ylabel='Normalized raw power correlation',xlim=(.3,20),ylim=(.97,1.08))
    ax.grid(alpha=.17);ax.legend(fontsize=7.5)
    foot(fig,'Isserlis reference includes both ordinary and anomalous field correlations and the measured complex mean; excess need not be mechanical.\n'
         'Pooled energy Γ: 600 Hz filter: 54 Hz (8-20 ms window checks 52-66 Hz); 1800 Hz filter: 32 Hz (checks 34-36 Hz).\n'
         'Leaving one record out changes pooled Γ to 44-61 Hz (600 Hz) and 26-39 Hz (1800 Hz). Broadband energy decay is not stably resolved.')
    return fig


def direct_page():
    fig,axes=axes6('Direct transient check: no stable decay rate retained',
        'run_id=1978-1983 | 53.46-53.49 mK | 1 ms smoothed power shown only for visibility; fits use raw samples')
    for ax,row in zip(axes,ROWS):
        a=np.load(HERE/f"raw_{row['run_id']}.npz");z=a['x']+1j*a['y'];r=INV[row['run_id']]
        for block,color,label in ((0,PURPLE,'First driven'),(1,BLUE,'Undriven'),(2,ORANGE,'Second driven')):
            i,j=r['burst_blocks'][block];u=a['t'][i:j]-a['t'][i]
            power=z[i:j].real**2+z[i:j].imag**2
            ax.plot(u*1000,uniform_filter1d(power,size=max(1,int(.001/r['dt_s'])))*1e12,color=color,lw=.8,label=label)
        ax.axhline(row['steady_undriven_power_V2']*1e12,color=BLUE,ls='--',alpha=.6,lw=1)
        ax.axhline(np.mean(row['steady_driven_power_V2'])*1e12,color=ORANGE,ls='--',alpha=.6,lw=1)
        ax.set(xlim=(0,25),ylim=(0,4000),xlabel='Time from own burst start (ms)',ylabel='Smoothed raw power (µV²)')
        title(ax,row,'Direct ringup/down: unresolved')
        ax.legend(fontsize=7)
    foot(fig,'Dashed levels are steady undriven and driven powers. The tone is present on both driven branches, despite its small long-window complex mean.\n'
         'Fits rotate z by the observed +1.67 Hz coherent drive offset before testing the amplitude envelope. Windows 0.5-15,1.5-12 and 2.5-18 ms disagree.\n'
         'Saved burst offsets do not provide precise software switch timing: the acquisition code reads completed DAQ data before issuing the next trigger.')
    return fig


def make_figures():
    """Return vector figures for insertion into the parent temperature memo."""
    return [overview(),psd_pages(),field_page(),energy_individual(),energy_averages(),direct_page()]


def main():
    pages=make_figures()
    with PdfPages(PDF) as pdf:
        for i,fig in enumerate(pages,1):
            fig.text(.965,.025,str(i),fontsize=9,ha='right',color='#34495e')
            pdf.savefig(fig)
            fig.savefig(PLOTS/f'page_{i:02d}.png',dpi=160)
            fig.savefig(PLOTS/f'page_{i:02d}.pdf')
            plt.close(fig)
    print('PDF',PDF,'pages',len(pages))


if __name__=='__main__':main()
