"""Plot existing thermal fits and CB-slope corrections; do not refit or read DBs."""
import csv
import json
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import matplotlib
matplotlib.use('Agg')
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RESULTS = HERE / 'equipartition'
OUT = ROOT / 'output' / 'plots' / 'cd11_temperature_scaled_areas'
PDF = ROOT / 'output' / 'pdf' / 'CD11_D7_C1_temperature_steps_scaled_areas.pdf'
TZ = ZoneInfo('Europe/Paris')
COLORS = {30:'#2478b4', 50:'#dc880c', 100:'#339561', 200:'#ca3b50',
          400:'#8652b5', 700:'#8d5743'}
STEPS = [list(range(1,7)), list(range(7,12)), [12,13,14], [15,16],
         [17,18,19,20], [21,22], [23,24,25,26]]
plt.rcParams.update({'font.size':10, 'axes.titlesize':11, 'axes.labelsize':10,
                     'pdf.fonttype':42, 'axes.spines.top':False,
                     'axes.spines.right':False})

rows = json.loads((RESULTS/'thermal_area_results.json').read_text())
checks = json.loads((HERE/'temperature_check.json').read_text())
times = {r['run_id']:r for r in checks['runs']}
lookup = {r['spectrum_number']:r for r in rows}
valid = [r for r in rows if r['status']=='analysed']
for r in rows:
    t = times[r['spectrum_run']]
    r['start'] = datetime.fromtimestamp(t['run_start_utc_s'], TZ)
    if r['status']=='analysed':
        slope = r['slope_V_per_V']
        r['scaled_pW'] = r['area_W']/slope**2/1e-12
        r['scaled_sd_pW'] = r['area_slice_SD_W']/slope**2/1e-12
        slopes = np.array(r['voltage_slopes_physical_V_per_V']+
                          r['voltage_slopes_SG_V_per_V'])
        r['slope_range_pW'] = r['scaled_pW']*(slope/slopes)**2
        assert np.isclose(50*r['scaled_pW']*1e-12,
                          r['equivalent_gate_variance_V2'], rtol=1e-10)
anchor = float(np.mean([lookup[n]['scaled_pW']/(lookup[n]['T_spectrum_mK']/1000)
                       for n in [9,10,11]]))
with Path(checks['source_temperature_csv']).open(newline='',encoding='utf-8-sig') as f:
    samples = [(datetime.fromisoformat(r['sample_timestamp_utc']).astimezone(TZ),
                float(r['mc_plate_T_K'])*1000)
               for r in csv.DictReader(f) if r['status']=='ok']
samples.sort(key=lambda r:r[0])


def header(fig,title,subtitle):
    fig.suptitle(title,x=.075,y=.975,ha='left',fontsize=20,
                 weight='bold',color='#17344d')
    fig.text(.075,.920,subtitle,fontsize=10,color='#344b5e')


def footer(fig,page,extra=''):
    fig.text(.075,.074,r'$C=A_{\rm bg-sub}/s^2$, with $s=|dV_{\rm CB}/dV_g|$ at snapshot ch06. '
             'Relative motion proxy; unknown RF gain and coupling remain.',fontsize=9)
    if extra:
        fig.text(.075,.043,extra,fontsize=8.5,color='#70483a')
    fig.text(.075,.017,'CD11_D7_C1 | 16-17 October 2024 | thermal records only',
             fontsize=8,color='0.4')
    fig.text(.95,.017,str(page),ha='right',fontsize=8,color='0.4')


def log_series(date):
    x,y=[],[]
    last=None
    for dt,t in samples:
        if dt.date().isoformat()!=date:
            continue
        if last is not None and (dt-last).total_seconds()>90:
            x.append(last);y.append(np.nan)
        x.append(dt);y.append(t);last=dt
    return x,np.asarray(y)


def marker(r):
    return 's' if r['cb_age_hours']>6 else 'o'


def timeline():
    fig,axes=plt.subplots(2,2,figsize=(13.5,9),sharex='col')
    fig.subplots_adjust(left=.075,right=.96,bottom=.225,top=.85,hspace=.16,wspace=.22)
    header(fig,'Temperature steps and scaled areas over time',
           'Measured MC plate minute log; spectrum numbers refer to the existing numbered maps.')
    for col,date in enumerate(['2024-10-16','2024-10-17']):
        x,t=log_series(date)
        axes[0,col].plot(x,t,color='0.45',lw=1.2)
        axes[1,col].plot(x,anchor*t/1000,'--',color='0.6',lw=1.2)
        dayrows=[r for r in rows if r['start'].date().isoformat()==date]
        for r in dayrows:
            color=COLORS[r['nominal_mK']]
            axes[0,col].plot(r['start'],r['T_spectrum_mK'],marker(r),color=color,ms=5)
            if r['status']=='analysed':
                axes[1,col].errorbar(r['start'],r['scaled_pW'],
                                     yerr=r['scaled_sd_pW'],fmt=marker(r),
                                     color=color,ms=5,lw=.8,capsize=2)
        for nums in STEPS:
            g=[lookup[n] for n in nums]
            if g[0]['start'].date().isoformat()!=date:
                continue
            mid=datetime.fromtimestamp(np.mean([r['start'].timestamp() for r in g]),TZ)
            temp=np.mean([r['T_spectrum_mK'] for r in g])
            label=f'{temp:.1f} mK\n#{nums[0]}-{nums[-1]}'
            # Neighboring afternoon steps are spaced vertically for legibility.
            offset={1:(0,27),7:(-15,34),12:(-15,30),15:(5,28),
                    17:(15,20),21:(0,-44),23:(0,32)}[nums[0]]
            axes[0,col].annotate(label,(mid,temp),xytext=offset,
                textcoords='offset points',ha='center',fontsize=8.5,
                color=COLORS[g[0]['nominal_mK']],
                arrowprops={'arrowstyle':'-','lw':.5,'color':'0.55'})
            good=[r for r in g if r['status']=='analysed']
            y=float(np.exp(np.mean(np.log([r['scaled_pW'] for r in good]))))
            if good:
                labelnums = '#25-26' if nums[0]==23 else f'#{nums[0]}-{nums[-1]}'
                offset={1:(0,35),7:(-18,-38),12:(-35,35),15:(20,24),
                        17:(18,-30),21:(0,22),23:(0,20)}[nums[0]]
                axes[1,col].annotate(labelnums,(mid,y),xytext=offset,
                    textcoords='offset points',ha='center',fontsize=8.5,
                    color=COLORS[g[0]['nominal_mK']],
                    arrowprops={'arrowstyle':'-','lw':.5,'color':'0.55'})
        axes[0,col].set_title('16 October 2024' if col==0 else '17 October 2024')
        axes[0,col].set_ylim(-30,830)
        axes[1,col].set_yscale('log');axes[1,col].set_ylim(.025,55)
        axes[1,col].set_xlabel('Paris local time (UTC+2)')
        axes[1,col].xaxis.set_major_formatter(mdates.DateFormatter('%H:%M',tz=TZ))
        axes[1,col].xaxis.set_major_locator(mdates.HourLocator(interval=2,tz=TZ))
        axes[1,col].set_xlim(datetime.fromisoformat(date+'T09:00:00+02:00'),
                            datetime.fromisoformat(date+'T18:00:00+02:00'))
        for ax in axes[:,col]:ax.grid(alpha=.18)
    axes[0,0].set_ylabel('MC plate temperature (mK)')
    axes[1,0].set_ylabel('CB-slope-scaled area C (pW)')
    handles=[Line2D([],[],color='0.45',label='Measured temperature'),
             Line2D([],[],marker='o',ls='none',color='#2478b4',label='Thermal spectrum'),
             Line2D([],[],color='0.6',ls='--',label='Reference C proportional to T; anchored at #9-11'),
             Line2D([],[],marker='s',ls='none',color='#8d5743',label='CB calibration 17.5 h old')]
    fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.075,.108),ncol=2,
               fontsize=8.5,frameon=False)
    footer(fig,1,'Area error bars: variation among accepted slices (SD). #23-24 have no resolved peak; no zero area is assigned.')
    return fig


LABELS={1:('#1',(8,12)),2:('#2',(8,-9)),6:('#3-6',(8,12)),
        7:('#7',(8,-14)),8:('#8',(8,12)),11:('#9-11',(8,-12)),
        13:('#12-13',(8,12)),14:('#14',(8,-13)),16:('#15-16',(8,8)),
        20:('#17-20',(-56,9)),22:('#21-22',(-58,12)),26:('#25-26',(-19,-19))}


def comparisons():
    fig,axes=plt.subplots(1,2,figsize=(13.5,8))
    fig.subplots_adjust(left=.075,right=.955,bottom=.20,top=.82,wspace=.24)
    header(fig,'Scaled area versus measured temperature',
           'All 24 thermal records with a resolved mechanical response; each point is one spectrum.')
    xs=np.linspace(25,740,300)
    axes[0].plot(xs,anchor*xs/1000,'--',color='0.4',lw=1.2)
    axes[1].axhline(1,color='0.4',ls='--',lw=1.2)
    for r in valid:
        t=r['T_spectrum_mK'];c=COLORS[r['nominal_mK']]
        values=[r['scaled_pW'],r['scaled_pW']/(t/1000)/anchor]
        factor=[1,1/(t/1000)/anchor]
        for ax,y,fac in zip(axes,values,factor):
            lo,hi=min(r['slope_range_pW'])*fac,max(r['slope_range_pW'])*fac
            ax.vlines(t,lo,hi,color=c,lw=4,alpha=.17)
            ax.errorbar(t,y,yerr=r['scaled_sd_pW']*fac,fmt=marker(r),
                        color=c,ms=5,lw=.8,capsize=2)
            if r['spectrum_number'] in LABELS:
                label,offset=LABELS[r['spectrum_number']]
                if r['spectrum_number']==1:offset=(8,-14) if ax is axes[0] else (5,16)
                if r['spectrum_number']==2 and ax is axes[0]:offset=(8,5)
                if r['spectrum_number']==26:offset=(7,-18)
                ax.annotate(label,(t,y),xytext=offset,textcoords='offset points',fontsize=8.5)
    axes[0].set_title('Inverse-square CB-slope correction applied')
    axes[0].set_ylabel('CB-slope-scaled area C (pW)')
    axes[0].set_ylim(.025,60)
    axes[1].set_title('Equipartition with stable coupling would give a horizontal band')
    axes[1].set_ylabel('C / T, relative to mean of #9-11')
    axes[1].set_ylim(.12,12)
    for ax in axes:
        ax.set_yscale('log');ax.set_xlim(0,775)
        ax.set_xlabel('Measured MC plate temperature (mK)');ax.grid(alpha=.18)
    fig.text(.075,.132,'Dashed: reference proportional to T, anchored at #9-11. Thin bars: slice SD. Thick pale bars: slope-method range, not a confidence interval.',fontsize=9)
    footer(fig,2,'Squares #21-22: older CB calibration. #25-26 use the later CB measurement at 29.0 mK versus spectra at 30.3 mK.')
    return fig


def steps():
    fig,ax=plt.subplots(figsize=(13.5,8))
    fig.subplots_adjust(left=.075,right=.96,bottom=.235,top=.82)
    header(fig,'Scaled areas at each temperature step',
           'Chronological measurement steps; individual spectrum numbers are shown, including repeated measurements at 700 mK.')
    labels=[]
    for i,nums in enumerate(STEPS):
        g=[lookup[n] for n in nums];temp=float(np.mean([r['T_spectrum_mK'] for r in g]))
        color=COLORS[g[0]['nominal_mK']]
        good=[r for r in g if r['status']=='analysed']
        label=f'{temp:.1f} mK\n'+('16 Oct' if i<5 else '17 Oct')
        labels.append(label)
        ax.axvspan(i-.4,i+.4,color=color,alpha=.06,zorder=0)
        offsets=np.linspace(-.27,.27,len(g)) if len(g)>1 else [0]
        for r,offset in zip(g,offsets):
            if r['status']!='analysed':
                continue
            x=i+offset;y=r['scaled_pW']
            lo,hi=np.min(r['slope_range_pW']),np.max(r['slope_range_pW'])
            ax.vlines(x,lo,hi,color=color,lw=5,alpha=.20)
            ax.errorbar(x,y,yerr=r['scaled_sd_pW'],fmt=marker(r),color=color,
                        ms=6,lw=.8,capsize=2)
            label_offset=(0,9)
            if r['spectrum_number']==10:label_offset=(0,24)
            ax.annotate(f"#{r['spectrum_number']}",(x,y),xytext=label_offset,
                        textcoords='offset points',ha='center',fontsize=8.5)
        if len(good)<len(g):
            ax.text(i-.16,.036,'#23-24\nno resolved peak',fontsize=8,
                    ha='center',color='0.4')
        mean=float(np.mean([r['scaled_pW'] for r in good]))
        ax.plot([i-.35,i+.35],[mean,mean],color=color,lw=1.2,zorder=1)
        ax.plot(i,anchor*temp/1000,'D',mfc='white',mec='0.35',ms=6,zorder=3)
    ax.axvline(4.5,color='0.5',ls=':',lw=1)
    ax.set_yscale('log');ax.set_ylim(.025,65);ax.set_xlim(-.5,6.5)
    ax.set_xticks(np.arange(7));ax.set_xticklabels(labels)
    ax.set_xlabel('Temperature step in acquisition order',labelpad=9)
    ax.set_ylabel('CB-slope-scaled area C (pW)');ax.grid(axis='y',alpha=.18)
    handles=[Line2D([],[],marker='o',ls='none',color='#339561',label='Individual spectrum'),
             Line2D([],[],color='#339561',label='Arithmetic mean of resolved records in this step'),
             Line2D([],[],marker='D',ls='none',mfc='white',mec='0.35',label='Reference C proportional to T'),
             Line2D([],[],marker='s',ls='none',color='#8d5743',label='CB calibration 17.5 h old')]
    fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.075,.106),ncol=2,
               fontsize=8.5,frameon=False)
    footer(fig,3,'Thin bars: slice SD. Thick pale bars: slope-method range. Step means summarize scatter; records within a step can have different gate positions.')
    return fig


def linear_area_figure(review_numbers=()):
    """Linear axes, with a linear inset to resolve the low-temperature points."""
    fig,ax=plt.subplots(figsize=(10,7.6))
    fig.subplots_adjust(left=.11,right=.95,bottom=.23,top=.86)
    fig.suptitle('CB-slope-scaled area versus temperature',x=.11,y=.97,
                 ha='left',fontsize=17,weight='bold',color='#17344d')
    fig.text(.11,.92,'Linear temperature and area axes | background subtraction and inverse-square CB-slope correction',fontsize=9)
    xs=np.linspace(0,745,300)
    ax.plot(xs,anchor*xs/1000,'--',color='0.4',lw=1.2,
            label='Reference C proportional to T, anchored at #9-11')
    inset=ax.inset_axes([.10,.53,.43,.41])
    inset.plot(xs,anchor*xs/1000,'--',color='0.4',lw=1)
    for r in valid:
        t=r['T_spectrum_mK'];y=r['scaled_pW'];c=COLORS[r['nominal_mK']]
        for target in [ax]+([inset] if t<125 else []):
            target.vlines(t,min(r['slope_range_pW']),max(r['slope_range_pW']),
                          color=c,lw=4,alpha=.18)
            flagged=r['spectrum_number'] in review_numbers
            target.errorbar(t,y,yerr=r['scaled_sd_pW'],
                            fmt='D' if flagged else marker(r),
                            color=c,mfc='white' if flagged else c,mec=c,
                            ms=5,lw=.8,capsize=2)
        n=r['spectrum_number']
        if n in LABELS:
            label,offset=LABELS[n]
            if t<125:
                offset={1:(5,-10),2:(5,-8),6:(5,9),7:(5,-11),
                        8:(5,8),11:(5,-12),26:(5,-12)}[n]
                inset.annotate(label,(t,y),xytext=offset,
                               textcoords='offset points',fontsize=7.5)
            else:
                if n==20:offset=(-57,-19)
                if n==20 and n in review_numbers:
                    label='#17-20\ncheck notes';offset=(-77,-23)
                ax.annotate(label,(t,y),xytext=offset,
                            textcoords='offset points',fontsize=9)
    ax.set_xscale('linear');ax.set_yscale('linear')
    upper=max(max(r['slope_range_pW']) for r in valid)*1.10
    ax.set_xlim(0,775);ax.set_ylim(-.35,upper)
    ax.set_xlabel('Measured MC plate temperature (mK)')
    ax.set_ylabel('CB-slope-scaled area C (pW)');ax.grid(alpha=.18)
    inset.set_xscale('linear');inset.set_yscale('linear')
    inset.set_xlim(0,125);inset.set_ylim(0,1.2)
    inset.set_xticks([0,50,100]);inset.set_yticks([0,.4,.8,1.2])
    inset.set_title('Low-temperature detail (linear axes)',fontsize=9,pad=6)
    inset.tick_params(labelsize=8);inset.grid(alpha=.18)
    ax.legend(loc='upper right',fontsize=8,frameon=False)
    fig.text(.11,.156,'Equipartition reference: C proportional to T, anchored at #9-11; a reference guide, not a fitted regression.',fontsize=9)
    fig.text(.11,.124,'Thin bars: slice SD. Thick pale bars: slope-method range, not a confidence interval.',fontsize=9)
    fig.text(.11,.090,r'$C=\langle\pi H_i\gamma_i\rangle_i/s^2,\quad s=|d(V_{\rm CB}e^{i\phi})/dV_g|_{V_g={\rm ch06}}$. '
             'H: mechanical PSD height; gamma: HWHM.',fontsize=9)
    selection_note=('Hollow diamonds #17-20: check lab notes; omitted from Lorentzian plots. Squares #21-22: older CB calibration.'
                    if review_numbers else 'Squares #21-22 use the older CB calibration. Spectrum numbers and numerical results are unchanged.')
    fig.text(.11,.057,selection_note,fontsize=8.5,color='#70483a')
    fig.text(.11,.023,'CD11_D7_C1 | 16-17 October 2024 | thermal records only',fontsize=8,color='0.4')
    return fig


def save_linear_area():
    OUT.mkdir(parents=True,exist_ok=True)
    destination=PDF.with_name('CD11_D7_C1_scaled_area_linear_axes.pdf')
    fig=linear_area_figure()
    fig.savefig(destination)
    png=OUT/'scaled_area_linear_axes.png'
    fig.savefig(png,dpi=180)
    plt.close(fig)
    print('PDF:',destination,flush=True)
    print('PNG:',png,flush=True)


def sqrt_area_figure(exclude_numbers=(),review_numbers=()):
    """Square root of the mean CB-scaled area, with transformed interval endpoints."""
    shown=[r for r in valid if r['spectrum_number'] not in exclude_numbers]
    fig,ax=plt.subplots(figsize=(10,7.6))
    fig.subplots_adjust(left=.11,right=.95,bottom=.23,top=.85)
    fig.suptitle('Square root of CB-slope-scaled area',x=.11,y=.97,
                 ha='left',fontsize=17,weight='bold',color='#17344d')
    fig.text(.11,.92,'Linear temperature axis | square root of background-subtracted, CB-slope-corrected mean area',fontsize=9)
    xs=np.linspace(0,745,300)
    thermal=np.sqrt(anchor*xs/1000)
    straight=np.sqrt(anchor*.1)*xs/100
    ax.plot(xs,straight,'--',color='0.45',lw=1.2,
            label=r'Straight-line guide: $\sqrt{C}\propto T$ ($C\propto T^2$)')
    ax.plot(xs,thermal,':',color='#2c617c',lw=1.5,
            label=r'Equipartition reference: $\sqrt{C}\propto\sqrt{T}$ ($C\propto T$)')
    inset=ax.inset_axes([.12,.53,.41,.31])
    inset.plot(xs,straight,'--',color='0.45',lw=1)
    inset.plot(xs,thermal,':',color='#2c617c',lw=1)
    for r in shown:
        t=r['T_spectrum_mK'];power=r['scaled_pW'];sd=r['scaled_sd_pW']
        y=np.sqrt(power);c=COLORS[r['nominal_mK']]
        lower=np.sqrt(max(power-sd,0));upper=np.sqrt(power+sd)
        method=np.sqrt(r['slope_range_pW'])
        for target in [ax]+([inset] if t<125 else []):
            target.vlines(t,min(method),max(method),color=c,lw=4,alpha=.18)
            flagged=r['spectrum_number'] in review_numbers
            target.errorbar(t,y,yerr=[[y-lower],[upper-y]],
                            fmt='D' if flagged else marker(r),
                            color=c,mfc='white' if flagged else c,mec=c,
                            ms=5,lw=.8,capsize=2)
        n=r['spectrum_number']
        if n in LABELS:
            label,offset=LABELS[n]
            offset={1:(5,-8),2:(5,4),6:(5,12),7:(5,-11),8:(5,12),
                    11:(5,-12),13:(8,10),14:(8,-13),16:(8,8),
                    20:(-60,-18),22:(-61,11),26:(-9,-14)}[n]
            if n==20 and n in review_numbers:
                label='#17-20\ncheck notes';offset=(-77,-22)
            target=inset if t<125 else ax
            target.annotate(label,(t,y),xytext=offset,textcoords='offset points',
                            fontsize=7.5 if t<125 else 9)
        assert np.isclose(y*y,power,rtol=1e-12)
        assert np.isclose((y+(upper-y))**2,power+sd,rtol=1e-12)
    ax.set_xscale('linear');ax.set_yscale('linear')
    upper=max(straight.max(),max(np.sqrt(max(r['slope_range_pW'])) for r in shown))*1.12
    ax.set_xlim(0,775);ax.set_ylim(0,upper)
    ax.set_xlabel('Measured MC plate temperature (mK)')
    ax.set_ylabel(r'Square root of CB-scaled area $\sqrt{C}$ ($\sqrt{\mathrm{pW}}$)')
    ax.grid(alpha=.18)
    ax.legend(loc='upper left',fontsize=9,frameon=False)
    inset.set_xlim(0,125);inset.set_ylim(0,1.4)
    inset.set_xticks([0,50,100]);inset.set_yticks([0,.5,1.0])
    inset.set_title('Low-temperature detail',fontsize=9,pad=6)
    inset.tick_params(labelsize=8);inset.grid(alpha=.18)
    fig.text(.11,.155,'Both reference guides are anchored at spectra #9-11; they are not fits to the complete dataset.',fontsize=9)
    fig.text(.11,.121,'Thin bars: square-root-transformed C +/- slice SD. Thick pale bars: transformed slope-method range.',fontsize=9)
    fig.text(.11,.087,r'$C=A_{\rm bg-sub}/s^2$, with $s=|dV_{\rm CB}/dV_g|$ at snapshot ch06. Relative motion amplitude proxy.',fontsize=9)
    selection_note=(f'Squares #21-22: older CB calibration. {len(shown)} spectra shown; #17-20 excluded in favour of the later repeat (see page 2).'
                    if exclude_numbers else 'Squares #21-22 use the older CB calibration. All 24 resolved thermal records are included.')
    if review_numbers:
        selection_note='Hollow diamonds #17-20: check lab notes; omitted from Lorentzian plots. Squares #21-22: older CB calibration.'
    fig.text(.11,.054,selection_note,fontsize=8.5,color='#70483a')
    fig.text(.11,.022,'CD11_D7_C1 | 16-17 October 2024 | spectrum numbers and fitted areas retained',fontsize=8,color='0.4')
    return fig


def save_sqrt_area():
    OUT.mkdir(parents=True,exist_ok=True)
    destination=PDF.with_name('CD11_D7_C1_sqrt_scaled_area_vs_temperature.pdf')
    fig=sqrt_area_figure()
    fig.savefig(destination)
    png=OUT/'sqrt_scaled_area_temperature.png'
    fig.savefig(png,dpi=180)
    plt.close(fig)
    print('Verified square-root values and transformed intervals for',len(valid),'records.',flush=True)
    print('PDF:',destination,flush=True)
    print('PNG:',png,flush=True)


def main():
    OUT.mkdir(parents=True,exist_ok=True);PDF.parent.mkdir(parents=True,exist_ok=True)
    exports=[]
    with PdfPages(PDF) as pdf:
        for name,builder in [('temperature_steps_timeline',timeline),
                             ('scaled_areas_temperature',comparisons),
                             ('scaled_areas_each_step',steps)]:
            fig=builder();pdf.savefig(fig)
            png=OUT/(name+'.png');fig.savefig(png,dpi=180)
            exports.append(str(png));plt.close(fig)
    table=[{'spectrum_number':r['spectrum_number'],
            'start_Paris':r['start'].isoformat(),'T_mK':r['T_spectrum_mK'],
            'status':r['status'],'scaled_area_pW':r.get('scaled_pW'),
            'scaled_area_slice_SD_pW':r.get('scaled_sd_pW'),
            'CB_slope_V_per_V':r['slope_V_per_V'],
            'CB_age_hours':r['cb_age_hours']} for r in rows]
    (OUT/'plotted_values.json').write_text(json.dumps(table,indent=2))
    print('Verified existing correction for',len(valid),'resolved records; no refits.',flush=True)
    print('Reference C/T:',anchor,'pW/K',flush=True)
    print('PDF:',PDF,flush=True)
    for path in exports:print('PNG:',path,flush=True)


if __name__=='__main__':
    import sys
    if '--linear-area' in sys.argv:save_linear_area()
    elif '--sqrt-area' in sys.argv:save_sqrt_area()
    else:main()
