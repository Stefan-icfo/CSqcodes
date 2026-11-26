"""March temperature memos from cached scientific outputs; no database access."""
import argparse
from collections import Counter
from datetime import datetime
import importlib.util
import json
import re
from pathlib import Path
import textwrap
import time
from zoneinfo import ZoneInfo

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

from asymmetric_model import spectrum

HERE=Path(__file__).resolve().parent
WORKSPACE=next(p for p in HERE.parents if (p/'dataprocessing').is_dir() and (p/'output').is_dir())
TZ=ZoneInfo('Europe/Paris')
BLUE='#286491';ORANGE='#c87728';GREEN='#22856d';PURPLE='#805ca5';INK='#153d5a'
plt.rcParams.update({'font.size':10,'axes.titlesize':11,'axes.labelsize':10,
    'legend.fontsize':8,'axes.spines.top':False,'axes.spines.right':False,
    'savefig.dpi':150,'mathtext.fontset':'dejavusans'})


def read(path,default=None):
    return json.loads(Path(path).read_text(encoding='utf-8')) if Path(path).exists() else default


def finite(value):
    return isinstance(value,(int,float,np.number)) and np.isfinite(value)


def temperature_text(value):
    return f'{value:.2f} mK' if finite(value) else 'temperature unknown'


def compact(value,precision=3):
    return f'{value:.{precision}g}' if finite(value) else 'unavailable'


def snapshot(record,suffix):
    return next((v for k,v in record.get('snapshot_values',{}).items() if k.endswith(suffix)),None)


def heading(fig,title,subtitle):
    fig.suptitle(title,x=.057,y=.974,ha='left',fontsize=18,weight='bold',color=INK)
    fig.text(.057,.922,subtitle,fontsize=9.7,color='#34495e',va='top')


def footer(fig,text):
    fig.text(.057,.041,text,fontsize=8.3,color='#34495e',va='bottom',linespacing=1.4)


def paragraph(fig,text,x,y,width=132,fontsize=10):
    lines=textwrap.wrap(text,width)
    fig.text(x,y,'\n'.join(lines),fontsize=fontsize,va='top',linespacing=1.4)
    return y-(.027*len(lines)+.018)


class Memo:
    def __init__(self,folder):
        self.folder=Path(folder).resolve()
        self.inv=read(self.folder/'inventory/inventory_summary.json')
        detail=read(self.folder/'inventory/detailed_inventory.json')
        self.metadata={r['run_id']:r for r in detail['runs']}
        self.temps={r['run_id']:r for r in read(self.folder/'temperature/per_run_temperatures.json')}
        self.temp_status=read(self.folder/'temperature/status.json',{})
        self.cb=read(self.folder/'conductance/calibrations.json')['calibrations']
        self.summary=read(self.folder/'spectra/area_analysis_summary.json')
        if self.summary is None:
            self.summary=[]
            for item in self.inv['spectra']:
                rid=item['run_id']
                row=read(self.folder/'spectra'/str(rid)/'area_analysis.json',{})
                row={**item,**row}
                if item['present'] and 'primary_area_W_savedaxis' not in row:
                    continue
                t=self.temps.get(rid,{})
                row.setdefault('T_for_plot_mK',t.get('T_for_plot_mK'))
                row.setdefault('temperature_source',t.get('temperature_source'))
                c=self.cb.get(str(rid),{})
                s=(c.get('local_slope') or {}).get('inverse_slope_squared_primary_V2_per_S2')
                A=row.get('primary_area_W_savedaxis')
                row.setdefault('CB_scaled_area_W_V2_S2',A*s if finite(A) and finite(s) else None)
                row.setdefault('CB_scaled_SEM_W_V2_S2',row.get('area_block_SEM_W_savedaxis',0)*s if finite(s) else None)
                row.setdefault('conductance_run_id',c.get('conductance_run_id'))
                row.setdefault('primary_thermal_eligible',row.get('coherent_drive_enabled_recorded')!=1 and finite(row.get('CB_scaled_area_W_V2_S2')))
                self.summary.append(row)
        self.rows={r['run_id']:r for r in self.summary}
        self.populated=[r for r in self.summary if r.get('present') and 'primary_area_W_savedaxis' in r]
        self.scaling=read(self.folder/'temperature/scaling/scaling_audit.json',{})
        self.version='v3' if self.folder.name.endswith('_v3') else 'v4'
        self.dates='21-24 March 2025' if self.version=='v3' else '23-30 March 2025'
        self.output_dir=WORKSPACE/'output/pdf'/('temp analysis March21-24 v3' if self.version=='v3' else 'temp analysis March23-30 v4')
        self.cb_arrays={}

    def curve(self,cbid):
        if cbid is None:return None
        if cbid not in self.cb_arrays:
            path=self.folder/'conductance'/f'cb_{cbid}.npz'
            self.cb_arrays[cbid]=dict(np.load(path)) if path.exists() else None
        return self.cb_arrays[cbid]

    def area_label(self,row):
        A=row.get('primary_area_W_savedaxis')
        C=row.get('CB_scaled_area_W_V2_S2')
        return f"A_data={compact(A*1e12 if finite(A) else None)} pW; C_G={compact(C)} W Vg²/S²"

    def protocol(self,rid):
        r=self.metadata[rid]
        m=r.get('metadata',{})
        gates=[snapshot(r,f'.ch{ch:02d}.parameters.dc_constant_V') for ch in (1,2,3,4,5)]
        anchor=m.get('center_freq',m.get('freq_mech_corrected'))
        return tuple(round(v,5) if finite(v) else None for v in gates)+(round(anchor,0) if finite(anchor) else None,)

    def atlas_page(self,row):
        rid=row['run_id'];number=row['spectrum_number']
        path=self.folder/'spectra'/str(rid)
        data=np.load(path/'area_arrays.npz')
        e=read(path/'extraction.json')
        raw=np.load(path/'psd_saved.npy',mmap_mode='r')
        f=data['f_Hz'];x=f/1000
        mean=data['mean_psd'];background=data['background_psd']
        c=self.cb.get(str(rid),{})
        cbid=c.get('conductance_run_id')
        gate=c.get('gate_V_used')
        t=self.temps.get(rid,{})
        T=row.get('T_for_plot_mK',t.get('T_for_plot_mK'))
        fig=plt.figure(figsize=(13.5,9.1))
        heading(fig,f"#{number} | run_id={rid} | MC plate {temperature_text(T)}",
            f"{row['start_local'][:19].replace('T',' ')} local | {raw.shape[0]} saved frames × {raw.shape[1]} bins | {self.version} | saved frequency anchor ≈{row.get('recorded_mode_frequency_Hz',row.get('frequency_anchor_Hz',0))/1e6:.5f} MHz")
        axmap=fig.add_axes([.075,.535,.60,.30])
        axmean=fig.add_axes([.075,.175,.63,.275])
        axcb=fig.add_axes([.815,.555,.16,.28])
        axlocal=fig.add_axes([.815,.175,.16,.25])
        source=c.get('source_instrument_peak_V')
        mix=e['metadata'].get('rlc_freq')
        fig.text(.057,.883,f"Source at instrument={compact(source*1e3 if finite(source) else None)} mV; recorded mix={compact(mix/1e6 if finite(mix) else None,6)} MHz; ch06={compact(gate,8)} V; {c.get('status','CB status unavailable')}",fontsize=8.6,color='#34495e')
        df=float(np.median(np.diff(x)))
        p99=float(np.quantile(raw,.995))
        image=axmap.imshow(raw/1e-15,origin='lower',aspect='auto',interpolation='none',
            extent=(x[0]-df/2,x[-1]+df/2,-.5,len(raw)-.5),cmap='magma',vmin=0,vmax=p99/1e-15)
        cbax=fig.add_axes([.691,.535,.011,.30])
        bar=fig.colorbar(image,cax=cbax)
        bar.set_label('PSD (10⁻¹⁵ W/Hz)',fontsize=8)
        bar.ax.tick_params(labelsize=8)
        axmap.set(xlabel='Saved frequency offset (kHz)',ylabel='Saved frame index',
            title=f"Full stored map | run_id={rid} | {temperature_text(T)}")
        for cutoff in e.get('all_time_reset_frames',e.get('duplicate_time_switch_frame',[])):
            axmap.axhline(cutoff-.5,color='cyan',ls='--',lw=.8)
        interval=row['pooled_data_integral']['signal_interval_Hz']
        for edge in interval:
            axmap.axvline(edge/1000,color='white',ls=':',lw=.8,alpha=.7)
        axmean.plot(x,mean/1e-15,color=BLUE,lw=1.2,label='Measured mean PSD')
        axmean.plot(x,background/1e-15,color='0.45',ls='--',lw=1.2,label='Off-peak background')
        model=row.get('asymmetric_model')
        if model:
            model_curve=spectrum(f,area=model['area'],f0_Hz=model['f0_Hz'],
                beta_Hz=model['beta_Hz'],gamma_Hz=model['gamma_HWHM_Hz'])
            axmean.plot(x,(background+model_curve)/1e-15,color=ORANGE,lw=1.7,label='Asymmetric model + background')
        signal=data['signal_mask']
        positive=signal&(mean>=background);negative=signal&(mean<background)
        axmean.fill_between(x,background/1e-15,mean/1e-15,where=positive,color=GREEN,alpha=.23,step='mid',label='Signed integration window')
        axmean.fill_between(x,background/1e-15,mean/1e-15,where=negative,color=PURPLE,alpha=.23,step='mid')
        side=data['sideband_mask']
        axmean.scatter(x[side],mean[side]/1e-15,color='0.45',s=6,alpha=.7,label='Background bins')
        axmean.set(xlabel='Saved frequency offset (kHz)',ylabel='PSD (10⁻¹⁵ W/Hz)',
            title=f"Measured bins, direct area and asymmetric curve | run_id={rid} | {temperature_text(T)}")
        axmean.set_xlim(x[0]-df/2,x[-1]+df/2)
        axmean.set_ylim(bottom=min(0.,float(background.min()/1e-15)))
        axmean.grid(alpha=.15);axmean.legend(loc='upper right',fontsize=7.2)
        for crossfit,color,style in zip(row.get('crossfits',[]),(PURPLE,GREEN),('--','-.')):
            for edge in crossfit.get('signal_interval_Hz',[]):
                axmap.axvline(edge/1000,color=color,ls=style,lw=.9,alpha=.7)
                axmean.axvline(edge/1000,color=color,ls=style,lw=.9,alpha=.65)
        broad_top=float(np.quantile(mean,.985))
        if mean.max()>5*max(broad_top,1e-30):
            inset=axmean.inset_axes([.025,.43,.39,.48])
            inset.plot(x,mean/1e-15,color=BLUE,lw=.75)
            inset.plot(x,background/1e-15,color='0.45',ls='--',lw=.8)
            if model:inset.plot(x,(background+model_curve)/1e-15,color=ORANGE,lw=1)
            inset.set(xlim=(x[0],x[-1]),ylim=(0,broad_top/1e-15*1.2),title='Broad-response detail; full spike retained above')
            inset.tick_params(labelsize=6);inset.title.set_fontsize(6.5);inset.grid(alpha=.12)
        self.cb_panels(axcb,axlocal,c,gate,cbid)
        tag='RECORDED DRIVE ON: review' if row.get('coherent_drive_enabled_recorded')==1 else ('BAND EDGE: review' if row.get('band_edge_integral') else 'Nominal undriven acquisition')
        if finite(row.get('recorded_mode_frequency_Hz')) and abs(row['recorded_mode_frequency_Hz']-166.39e6)>1e6:
            tag+='; other recorded anchor / spur review'
        slope=c.get('local_slope') or {}
        fields=[self.area_label(row),
            f"{tag}; ch06 used={compact(gate,8)} V; CB run_id={cbid if cbid is not None else 'unavailable'}; local slope={compact(slope.get('slope_S_per_V'))} S/V ({slope.get('status','unavailable')})."]
        if model:
            fields.append(f"Optional full model area={model['area']*1e12:.3g} pW; β={model['beta_Hz']:.3g} saved Hz; γ_component={model['gamma_HWHM_Hz']:.3g} saved Hz. Primary area is the signed measured-bin integral.")
        else:
            fields.append('Asymmetric model unavailable; the measured-bin integral is retained.')
        fields.append('Every saved frame/bin remains in the map (no resampling). Color maximum: 99.5th percentile; saturated bins remain present. Time axis is frame index.')
        pooled=row['pooled_data_integral']['mean_area']
        primary=row['primary_area_W_savedaxis']
        sensitive=primary*pooled<0 or abs(primary-pooled)>.3*max(abs(primary),abs(pooled),1e-30)
        fields.append(f"Pooled diagnostic A={pooled*1e12:.3g} pW; shading is pooled. Primary independent ROI bounds: purple dashed=parity 0, green dash-dot=parity 1."
            +(' WINDOW-SENSITIVE: primary/pooled differ strongly or change sign.' if sensitive else ''))
        fields.append('Background/window and CB-model ranges are sensitivities, not confidence intervals. All signed estimates are retained.')
        footer(fig,'\n'.join(fields))
        return fig

    def cb_panels(self,ax,zoom,c,gate,cbid):
        curve=self.curve(cbid)
        temp=self.temps.get(cbid,{}).get('T_for_plot_mK')
        caption=f"CB run_id={cbid if cbid is not None else 'unavailable'}\n{temperature_text(temp)}"
        ax.set_title(caption,fontsize=9)
        zoom.set_title(f"Local G slope at ch06\n{temperature_text(temp)}",fontsize=9)
        if curve is None or not finite(gate):
            for panel in (ax,zoom):
                panel.text(.5,.5,'CB calibration unavailable',ha='center',va='center',transform=panel.transAxes,fontsize=9,wrap=True)
                panel.set_xticks([]);panel.set_yticks([])
            return
        vg=curve['gate'];G=curve['G']
        local=c.get('local_slope') or {}
        hw=local.get('primary_halfwidth_uV',800.)
        smooth=gaussian_filter1d(G,max(1.,100e-6/np.median(np.diff(vg))))
        peaks,_=find_peaks(smooth,prominence=max(np.ptp(smooth)*.025,1e-30))
        peak=vg[peaks[np.argmin(abs(vg[peaks]-gate))]] if len(peaks) else vg[np.argmax(smooth)]
        half=max(.006,abs(peak-gate)*1.35,5*hw*1e-6)
        surrounding=(vg>=min(gate,peak)-half)&(vg<=max(gate,peak)+half)
        ax.plot(vg[surrounding],G[surrounding]*1e6,color=BLUE,lw=1)
        ax.axvline(gate,color=ORANGE,ls='--',lw=1)
        if vg[0]<=gate<=vg[-1]:
            ax.scatter([gate],[np.interp(gate,vg,G)*1e6],s=30,color=ORANGE,zorder=3)
        ax.set(xlabel='ch06 gate (V)',ylabel='G (µS)')
        ax.ticklabel_format(useOffset=False,axis='x')
        ax.tick_params(axis='x',labelsize=7,rotation=0);ax.locator_params(axis='x',nbins=3);ax.grid(alpha=.16)
        keep=abs(vg-gate)<=1.6*hw*1e-6
        zoom.plot((vg[keep]-gate)*1e6,G[keep]*1e6,'o',ms=2.8,color=BLUE,label='Measured G')
        primary=next((m for m in local.get('models',[]) if m.get('model')==local.get('primary_model')),None)
        if primary and primary.get('valid'):
            xx=np.linspace(-hw,hw,180)
            coefficients=primary['coefficients_S_in_normalized_gate']
            model=np.polynomial.polynomial.polyval(xx/hw,coefficients)
            zoom.plot(xx,model*1e6,color=ORANGE,lw=1.4,label='Local cubic')
        zoom.axvline(0,color='0.45',ls=':',lw=1)
        zoom.set(xlabel='Gate offset from ch06 (µV)',ylabel='G (µS)')
        zoom.grid(alpha=.16);zoom.legend(fontsize=6.8)
        zoom.text(.03,.97,f"±{hw:.0f} µV",transform=zoom.transAxes,fontsize=7,va='top')

    def cover(self):
        fig=plt.figure(figsize=(13.5,9.1))
        heading(fig,f"166.39 MHz temperature analysis | {self.version}",
            f"CD11_D7_C1_part{3 if self.version=='v3' else 4}.db | {self.dates} | separate memo and original saved spectrum numbers")
        counts=len(self.inv['spectra']);pop=len(self.populated)
        y=.862
        text=f"{counts} candidate spectrum maps are indexed; {pop} populated maps enter the atlas. Every populated map is shown, including negative signed areas and records flagged for drive or calibration review. No signal-to-noise selection is applied."
        if self.version=='v4':
            text+=' Actual populated-map coverage is 24–30 March; the requested 23–30 March search found no 23 March records.'
        y=paragraph(fig,text,.057,y,150)
        text='The primary quantity is a direct signed integral of measured PSD bins after subtracting a background learned from off-peak bins. Independent frame parity selects the integration window; all frames contribute to the result. An asymmetric model describes the spectral shape and its possible tails.'
        y=paragraph(fig,text,.057,y,150)
        text='Recorded Triton.MC snapshot and saved metadata readings identify plate-temperature points. They do not establish a complete acquisition history. Sparse fresh CB coverage and unverified histories prevent one global mode thermometer; provisional trends are shown by protocol.'
        y=paragraph(fig,text,.057,y,150)
        fig.text(.057,.596,r'$A_{\rm data}=\left\langle\sum_{i\in W_{\rm independent}}\left[S_i-B_i\right]\Delta f_i\right\rangle_{\rm all\ frames},\qquad C_G=\frac{A_{\rm data}}{|dG/dV_g|^2}$',fontsize=15)
        ax=fig.add_axes([.075,.17,.42,.335])
        self.temperature_scatter(ax,scaled=False)
        ax=fig.add_axes([.57,.17,.395,.335])
        self.temperature_scatter(ax,scaled=True)
        footer(fig,'Both temperature/area axes include the origin; negative signed estimates remain visible. Thin bars: reported area SEM (40-frame blocks, or short-record frame-SEM fallback).\n'
            'C_G is a conductance-slope-scaled motion-power proxy in W Vg²/S². Color/marker flags identify calibration or recorded-drive review.\n'
            'Pale green bars: background/window alternatives; pale amber bars: local CB-model alternatives. These are sensitivity ranges, not confidence intervals.\n'
            'Saved frequency coordinates are audited independently of acquisition labels. A common frequency factor rescales areas; protocol-dependent factors affect comparisons.')
        return fig

    def temperature_scatter(self,ax,scaled=False):
        key='CB_scaled_area_W_V2_S2' if scaled else 'primary_area_W_savedaxis'
        error='CB_scaled_SEM_W_V2_S2' if scaled else 'area_block_SEM_W_savedaxis'
        scale=1 if scaled else 1e12
        all_xy=[]
        categories=[('Fresh CB + consistent recorded MC',BLUE,'o',lambda r:r.get('strict_fresh_CB_eligible')),
                    ('Provisional / other thermal records','0.5','o',lambda r:not r.get('strict_fresh_CB_eligible') and r.get('coherent_drive_enabled_recorded')!=1),
                    ('Recorded drive on: review',ORANGE,'D',lambda r:r.get('coherent_drive_enabled_recorded')==1)]
        for label,color,marker,test in categories:
            chosen=[r for r in self.populated if finite(r.get('T_for_plot_mK')) and finite(r.get(key)) and test(r)]
            if not chosen:continue
            x=np.array([r['T_for_plot_mK'] for r in chosen])
            y=np.array([r[key]*scale for r in chosen])
            err=np.array([(r.get(error) or 0)*scale for r in chosen])
            ax.errorbar(x,y,yerr=err,fmt=marker,color=color,mfc='none' if color=='0.5' or marker=='D' else color,ms=3.5,elinewidth=.6,capsize=0,alpha=.75,label=label)
            all_xy.extend(zip(x,y,err))
            if scaled:
                for r in chosen:
                    for field,color,width in (('CB_background_window_range',GREEN,3.5),('CB_slope_model_range',ORANGE,1.7)):
                        interval=r.get(field)
                        if interval and all(finite(z) for z in interval):
                            lo,hi=sorted(interval)
                            ax.plot([r['T_for_plot_mK']]*2,[lo,hi],color=color,lw=width,alpha=.12,zorder=0)
        if all_xy:
            arr=np.array(all_xy)
            bottom=min(0.,float(np.min(arr[:,1]-arr[:,2])))
            top=max(0.,float(np.max(arr[:,1]+arr[:,2])))
            ax.set_ylim(bottom-.04*(top-bottom or 1),top+.10*(top-bottom or 1))
            ax.set_xlim(0,max(1.,float(np.max(arr[:,0]))*1.06))
        else:
            ax.set_xlim(0,200);ax.set_ylim(0,1)
            ax.text(.5,.5,'No resolved CB-scaled areas',ha='center',va='center',transform=ax.transAxes)
        ax.axhline(0,color='0.5',lw=.7)
        ax.set(xlabel='Recorded MC plate temperature (mK)',
               ylabel=r'$C_G$ (W Vg²/S²)' if scaled else r'$A_{\rm data}$ (pW)',
               title='CB-slope-scaled data area' if scaled else 'Signed direct measured-bin area')
        ax.ticklabel_format(style='sci',axis='y',scilimits=(-2,2),useMathText=True)
        ax.grid(alpha=.16);ax.legend(fontsize=6.8,loc='upper left')

    def methods(self):
        fig=plt.figure(figsize=(13.5,9.1))
        heading(fig,'Measured area, asymmetric shape and CB calibration',
            f"{self.version} | {self.dates} | quantities are kept separate")
        y=.86
        paragraphs=[
            'Background subtraction acts on the saved PSD. The primary background is constant and is fitted only on measured sidebands. Signed residuals, including negative bins and negative complete-frame integrals, are retained. Missing saved frequency bins are not interpolated or bridged.',
            'A broad window is located using the other parity of frames. Left/right extents use fixed fractions of the saved span, clipped to leave background flanks. The atlas shading shows a pooled diagnostic window; the primary reported area uses the two independently located windows. The 40-frame block SEM is separate from sensitivity to the window and background model.',
            'Window factors 0.8 and 1.1, and linear/quadratic backgrounds, provide alternative results. CB cubic/linear fits over 4,8 and 12 measured gate steps provide slope sensitivity. These ranges are not confidence intervals. The primary local cubic halfwidth is max(100 µV,8 gate steps); no two-point derivative is used.',
            'The conductance correction uses ordinary G at the recorded ch06 position. An ordinary complex-voltage derivative is available as a secondary check. The separately injected-modulation response V_r_sens is never differentiated again as though it were the ordinary CB peak.',
        ]
        for p in paragraphs:y=paragraph(fig,p,.057,y,153)
        fig.text(.057,.40,r'$S_{\rm asym}(f)=A_{\rm model}\int_0^\infty\epsilon e^{-\epsilon}L_\gamma(f-f_0-\beta\epsilon)\,d\epsilon,\quad L_\gamma(u)=\frac{\gamma}{\pi(u^2+\gamma^2)}$',fontsize=14)
        fig.text(.057,.345,r'$\int_{-\infty}^{\infty}S_{\rm asym}(f)\,df=A_{\rm model};\quad A_{\rm data}\ \mathrm{is\ the\ measured\ finite-window\ integral.}$',fontsize=13)
        paragraph(fig,'Here ε=E/(kBT) is dimensionless oscillator energy and β is the frequency pull per unit ε. The optional asymmetric curve describes shape and possible tails. Its full area does not replace the measured integral; γ is a model component and is not converted into a spectral quality factor.',.057,.285,153)
        fig.text(.057,.15,r'$A_{\rm data}=\langle\sum_{i\in W_{\rm crossfit}}(S_i-B_i)\,\Delta f_i\rangle,\qquad C_G=\left.\frac{A_{\rm data}}{|dG/dV_g|^2}\right|_{V_g={\rm ch06}}$',fontsize=14)
        footer(fig,'Read-only database extraction and cached scientific outputs. All original populated maps appear in the atlas; numerical outputs include every candidate.\n'
            'The temperature/area relationship is evaluated by acquisition protocol and calibration status; a broad global temperature fit requires consistent transduction.')
        return fig

    def temperature_page(self):
        fig,axes=plt.subplots(2,1,figsize=(13.5,9.1))
        fig.subplots_adjust(left=.085,right=.97,top=.83,bottom=.16,hspace=.37)
        heading(fig,'Recorded temperature points and acquisition ordering',
            f"{self.version} | {self.dates} | Europe/Paris timezone, including the March30 clock change")
        rows=[r for r in self.populated if finite(r.get('T_for_plot_mK'))]
        ax=axes[0]
        starts=[datetime.fromisoformat(r['start_local']) for r in rows]
        values=[r['T_for_plot_mK'] for r in rows]
        ax.scatter(starts,values,s=14,c=BLUE,label='Preferred recorded MC point for each spectrum')
        for field,label,color,marker in (('T_snapshot_MC_mK','Snapshot MC point','0.6','x'),('T_saved_MC_mK','Saved metadata MC point',ORANGE,'+')):
            chosen=[r for r in rows if finite(self.temps[r['run_id']].get(field))]
            if chosen:
                ax.scatter([datetime.fromisoformat(r['start_local']) for r in chosen],
                    [self.temps[r['run_id']][field] for r in chosen],s=15,c=color,marker=marker,label=label)
        ax.set(ylabel='MC plate reading (mK)',title=f"MC point readings versus run start | {self.version}")
        ax.xaxis.set_major_formatter(mdates.DateFormatter('%d Mar\n%H:%M',tz=TZ))
        ax.grid(alpha=.16);ax.legend(fontsize=8)
        ax=axes[1]
        x=[r['spectrum_number'] for r in rows]
        ax.scatter(x,values,s=16,color=BLUE,label='Recorded MC point')
        named=[r for r in rows if finite(self.temps[r['run_id']].get('T_named_mK'))]
        ax.scatter([r['spectrum_number'] for r in named],[self.temps[r['run_id']]['T_named_mK'] for r in named],marker='x',color=ORANGE,s=20,label='Experiment-name temperature')
        ax.set(xlabel='Original spectrum number',ylabel='Temperature (mK)',title='Recorded points and labels; empty candidates remain in the index')
        ax.grid(alpha=.16);ax.legend(fontsize=8)
        footer(fig,'Points are associated with a run; metadata readings are displayed at run start only to identify that record, not to assign their exact acquisition time.\n'
            'A snapshot/start and saved/end reading do not supply a full minimum/maximum or a time-average history. Exact March minute log matching remains a separate check.')
        return fig

    def chronology_page(self):
        fig,axes=plt.subplots(3,1,figsize=(13.5,9.1),sharex=True)
        fig.subplots_adjust(left=.085,right=.97,top=.83,bottom=.18,hspace=.28)
        heading(fig,'Chronology: plate readings, measured area and gate position',
            f'{self.version} | every populated map | record order is retained, including drive/edge review')
        rows=self.populated
        dates=[datetime.fromisoformat(r['start_local']) for r in rows]
        axes[0].scatter(dates,[r['T_for_plot_mK'] for r in rows],s=14,color=BLUE)
        axes[0].set(ylabel='Recorded MC (mK)',ylim=(0,None))
        for on,color,marker in ((False,BLUE,'o'),(True,ORANGE,'D')):
            selected=[r for r in rows if (r.get('coherent_drive_enabled_recorded')==1)==on]
            axes[1].scatter([datetime.fromisoformat(r['start_local']) for r in selected],
                [r['primary_area_W_savedaxis']*1e12 for r in selected],s=14,color=color,
                marker=marker,label='Recorded drive on' if on else 'Other populated maps')
        axes[1].axhline(0,color='0.5',lw=.7)
        axes[1].set(ylabel=r'$A_{\rm data}$ (pW)')
        axes[1].legend(fontsize=7)
        areas=[r['primary_area_W_savedaxis']*1e12 for r in rows]
        limit=float(np.quantile(areas,.94))
        if max(areas)>4*max(limit,1e-12):
            inset=axes[1].inset_axes([.06,.4,.44,.5])
            inset.scatter(dates,areas,s=6,color=BLUE)
            inset.axhline(0,color='0.5',lw=.5)
            inset.set_ylim(min(0,min(areas))*1.1,limit*1.2)
            inset.set_title('Lower-area detail; full range retained',fontsize=7)
            inset.xaxis.set_major_formatter(mdates.DateFormatter('%d Mar',tz=TZ))
            inset.tick_params(labelsize=6);inset.grid(alpha=.13)
        positions=[(datetime.fromisoformat(r['start_local']),self.cb.get(str(r['run_id']),{}).get('gate_V_used'))
            for r in rows]
        positions=[p for p in positions if finite(p[1])]
        if positions:axes[2].scatter([p[0] for p in positions],[p[1] for p in positions],s=14,color=GREEN)
        axes[2].set(ylabel='ch06 gate (V)',xlabel='Local spectrum start, Europe/Paris')
        axes[2].ticklabel_format(useOffset=False,axis='y')
        axes[2].xaxis.set_major_formatter(mdates.DateFormatter('%d Mar\n%H:%M',tz=TZ))
        for ax in axes:ax.grid(alpha=.16)
        if self.version=='v3':
            note='During warming, raw A is about 17.4–21.5 pW at 50–150 mK, then about 2.15 pW at 175 mK and 0.344 pW at 200 mK; the gate also shifts.\nReturning to 34.47 mK gives about 22.65 pW with a broader shape. The recorded source/drive flags do not establish the reason for this nonrepeatability.'
        else:
            note='Long sequences at nearly constant plate reading mainly explore gate/readout conditions; they do not supply independent temperature leverage.\nChronological and protocol plots retain all records. A global exponent combining altered gates, readout settings and warming/cooling history is not a mode thermometer.'
        footer(fig,note+'\nRecorded MC values are point readings associated with each run, not full acquisition averages. The same plate reading need not imply repeated transduction.')
        return fig

    def drive_ruler_page(self):
        fig=plt.figure(figsize=(13.5,9.1))
        heading(fig,'Driven response as a conditional amplitude ruler',
            f'{self.version} | separate calibration route from the CB derivative | no inverse asymmetric-PSD detuning correction')
        y=.86
        paragraphs=[
            'A fixed coherent mechanical response can provide a motion ruler if the thermal and coherent signals share the same voltage transduction. This requires observed, settled ON/OFF behavior in the raw quadratures; a trace name or instrument-state label alone does not establish it.',
            'The trace analysis compares the signed OFF PSD area with |mean(z)_ON−mean(z)_OFF|², where z=x+iy. A displaced stationary field remains separate from a verified OFF state. In particular, autocorrelation_short can contain a persistent coherent mean and cannot automatically be counted as thermal-only.',
            'A ratio cancels a common detection gain but does not remove mechanical susceptibility or an unlogged change of force. At a fixed force, coherent motion power is proportional to |χ(f_drive)|²; detuning and damping may therefore change the ruler. The asymmetric noise PSD is not inverted to infer that susceptibility.',
        ]
        for text in paragraphs:y=paragraph(fig,text,.057,y,150)
        fig.text(.057,.48,r'$R_{\rm ruler}=\frac{A_{\rm OFF,\ signed}}{|\langle z\rangle_{\rm ON}-\langle z\rangle_{\rm OFF}|^2}\quad\longrightarrow\quad\frac{\langle x_{\rm thermal}^{2}\rangle}{x_{\rm driven,\ rms}^{2}}$',fontsize=17)
        y=.40
        if self.version=='v3':
            text='For v3, experiment labels mention 10/75 mV while saved source metadata does not reliably log a fixed applied force. ON/OFF response and window sensitivity can be compared, but this does not establish an absolute drive calibration or a temperature law.'
        else:
            text='For v4, the displayed formula is the ideal complex-difference denominator. Raw pilot traces use that exact vector difference; strong remaining rings use ON mean-square with bounds from the stored OFF magnitude. The appendix distinguishes this estimate and its phase bounds, validated states, settling and window sensitivity.'
        y=paragraph(fig,text,.057,y,150)
        if self.version=='v3' and (self.folder/'traces/direct_drive_ruler_summary.json').exists():
            y=paragraph(fig,'At the common recorded MC=35.6766 mK: the named 10 mV group gives R≈0.305 (first ON) and 0.299 (third ON); the named 75 mV group gives R≈0.0344 for both. Between-run SD is about 0.098–0.099 and 0.0041–0.0043, respectively. Unresolved third-ON denominators in runs 1285/1286 remain flagged.',.057,y,150)
            y=paragraph(fig,'For resolved ON states, OFF coherent amplitude is ≤1.99% of ON; vector versus power-excess ratios differ by ≤3.16%. Unverified force and possible electrical feedthrough remain larger calibration limitations.',.057,y,150,fontsize=9.3)
        paragraph(fig,'The CB-scaled and drive-ruler quantities remain separate relative checks. No mass-based absolute temperature follows from the ratio alone. A calibrated force, independent response/susceptibility and stable settings would be needed for that step.',.057,y,150)
        footer(fig,'The primary spectrum quantity remains the signed measured-bin area. Drive-on maps and coherent/displaced traces stay visible as review data.\nTrace evidence and numerical ruler results, when available, follow the complete spectrum atlas.')
        return fig

    def sensitivity_page(self):
        fig,axes=plt.subplots(2,2,figsize=(13.5,9.1))
        fig.subplots_adjust(left=.085,right=.97,top=.83,bottom=.19,hspace=.35,wspace=.28)
        temps=[r['T_for_plot_mK'] for r in self.populated if finite(r.get('T_for_plot_mK'))]
        heading(fig,'Signed-area and CB-calibration sensitivity',
            f"{self.version} | all populated run IDs {min(r['run_id'] for r in self.populated)}–{max(r['run_id'] for r in self.populated)} | recorded MC {min(temps):.2f}–{max(temps):.2f} mK")
        primary=np.array([r['primary_area_W_savedaxis']*1e12 for r in self.populated])
        pooled=np.array([r['pooled_data_integral']['mean_area']*1e12 for r in self.populated])
        ax=axes[0,0]
        ax.scatter(primary,pooled,s=16,facecolors='none',edgecolors=BLUE,alpha=.7)
        lo=min(0,float(primary.min()),float(pooled.min()));hi=max(0,float(primary.max()),float(pooled.max()))
        pad=.05*(hi-lo or 1)
        ax.plot([lo-pad,hi+pad],[lo-pad,hi+pad],ls='--',color='0.55',lw=1)
        ax.set(xlim=(lo-pad,hi+pad),ylim=(lo-pad,hi+pad),xlabel='Primary crossfit A (pW)',ylabel='Pooled diagnostic A (pW)',title='Independent-window result versus pooled shading')
        review=sorted(self.populated,key=lambda r:abs(r['primary_area_W_savedaxis']-r['pooled_data_integral']['mean_area'])/max(abs(r['primary_area_W_savedaxis']),abs(r['pooled_data_integral']['mean_area']),1e-30),reverse=True)
        for i,r in enumerate(review[:3]):
            ax.annotate(f"run {r['run_id']}",(r['primary_area_W_savedaxis']*1e12,r['pooled_data_integral']['mean_area']*1e12),xytext=(8,10+14*i),textcoords='offset points',fontsize=6.5,
                arrowprops={'arrowstyle':'-','color':BLUE,'lw':.5})
        ax=axes[0,1]
        configurations=[(.8,0,'Window ×0.8',GREEN,'o'),(1.1,0,'Window ×1.1',PURPLE,'s'),(1.,1,'Linear background',ORANGE,'^'),(1.,2,'Quadratic background','0.4','x')]
        all_values=list(primary)
        for factor,degree,label,color,marker in configurations:
            pairs=[]
            for r in self.populated:
                alt=next((a for a in r.get('background_and_window_alternatives',[]) if a['window_factor']==factor and a['background_degree']==degree),None)
                if alt and finite(alt.get('area_W_savedaxis')):pairs.append((r['primary_area_W_savedaxis']*1e12,alt['area_W_savedaxis']*1e12))
            if pairs:
                values=np.array(pairs);all_values.extend(values[:,1])
                ax.scatter(values[:,0],values[:,1],s=12,marker=marker,color=color,alpha=.45,label=label)
        low=min(0,min(all_values));high=max(0,max(all_values));margin=.05*(high-low or 1)
        ax.plot([low-margin,high+margin],[low-margin,high+margin],ls='--',color='0.6',lw=1)
        ax.set(xlim=(low-margin,high+margin),ylim=(low-margin,high+margin),xlabel='Primary crossfit A (pW)',ylabel='Alternative signed A (pW)',title='Fixed window/background alternatives')
        ax.legend(fontsize=6.7)
        for ax in axes[1]:
            self.temperature_scatter(ax,scaled=True)
        axes[1,0].set_title('C_G: SEM plus both sensitivity ranges')
        values=[r['CB_scaled_area_W_V2_S2'] for r in self.populated if finite(r.get('CB_scaled_area_W_V2_S2'))]
        if values:
            all_ranges=list(values)
            for r in self.populated:
                for field in ('CB_background_window_range','CB_slope_model_range'):
                    all_ranges.extend(v for v in (r.get(field) or []) if finite(v))
            whole_low=min(0,min(all_ranges));whole_high=max(1e-30,max(all_ranges))
            axes[1,0].set_ylim(whole_low-.04*(whole_high-whole_low),whole_high+.10*(whole_high-whole_low))
            low=min(0,min(values));high=max(1e-30,float(np.quantile(values,.90)))
            axes[1,1].set_ylim(low-.06*(high-low),high+.15*(high-low))
        axes[1,1].set_title('C_G lower-range detail; full range at left')
        for ax in axes.flat:
            ax.axhline(0,color='0.6',lw=.6);ax.axvline(0,color='0.6',lw=.6);ax.grid(alpha=.15)
            ax.ticklabel_format(style='sci',axis='y',scilimits=(-2,2),useMathText=True)
        footer(fig,'Every signed alternative is retained, including negative estimates. Diagonals mark equality, not fits. Pooled shading and primary independent-window estimates can differ.\n'
            'Thin bars: reported SEM. Pale green: background/window sensitivity; pale amber: local CB-model sensitivity, sorted for both positive and negative areas.\n'
            'These ranges are not confidence intervals. Lower-range detail changes display limits only; all records appear in the full-range plots and atlas.')
        return fig

    def scaling_pages(self):
        if not self.scaling:return []
        protocols=self.scaling.get('protocols',[])
        figures=[]
        fig,axes=plt.subplots(2,2,figsize=(13.5,9.1))
        fig.subplots_adjust(left=.075,right=.97,top=.83,bottom=.19,hspace=.36,wspace=.27)
        heading(fig,'Temperature scaling, calibration and retained review records',
            f"{self.version} | C_G is the actual area divided by squared local G slope | linear temperature axes")
        self.temperature_scatter(axes[0,0],scaled=False)
        values=[r['primary_area_W_savedaxis']*1e12 for r in self.populated if finite(r.get('primary_area_W_savedaxis'))]
        if values:
            low=min(0,min(values));high=max(1e-12,float(np.quantile(values,.94)))
            axes[0,0].set_ylim(low-.08*(high-low),high*1.15)
        axes[0,0].set_title('Lower-area detail; complete range appears in overview')
        candidates=[p for p in protocols if p.get('provisional_CB_groups')]
        chosen=max(candidates,key=lambda p:len(p['run_ids'])) if candidates else None
        reference=None
        if chosen:
            positive=[g for g in chosen['provisional_CB_groups'] if g['C_mean_nW_V2_S2']>0]
            if positive:
                nearest=min(positive,key=lambda g:abs(g['T_mean_mK']-100))
                reference=(nearest['T_mean_mK'],nearest['C_mean_nW_V2_S2'])
        working=[r for r in self.populated if finite(r.get('T_for_plot_mK')) and r['T_for_plot_mK']>=45 and finite(r.get('CB_scaled_area_W_V2_S2'))]
        for ax,ratio in ((axes[0,1],False),(axes[1,0],True)):
            gray_only_detail=self.version=='v4' and not ratio
            x=np.array([r['T_for_plot_mK'] for r in working])
            y=np.array([r['CB_scaled_area_W_V2_S2']*1e9/(r['T_for_plot_mK'] if ratio else 1) for r in working])
            for on,color,marker in ((False,'0.45','o'),(True,ORANGE,'D')):
                if gray_only_detail and on:continue
                keep=np.array([r.get('coherent_drive_enabled_recorded')==1 for r in working])==on
                if np.any(keep):ax.scatter(x[keep],y[keep],s=20,facecolors='none',edgecolors=color,marker=marker,label='Recorded drive on' if on else 'Provisional calibrated records')
            xmax=max(200.,float(x.max())*1.06 if len(x) else 200.)
            if reference:
                slope=reference[1]/reference[0]
                guide_x=np.linspace(0,xmax,200)
                ax.plot(guide_x,np.full_like(guide_x,slope) if ratio else slope*guide_x,color='0.5',ls='--',lw=1.3,label=r'Guide: $C_G\propto T$')
            if len(y):
                ymin=min(0.,float(y.min()));ymax=max(0.,float(y.max()))
                ax.set_ylim(ymin-.05*(ymax-ymin or 1),ymax+.15*(ymax-ymin or 1))
                if gray_only_detail:ax.set_ylim(top=2.5e4)
            ax.set(xlim=(0,xmax),xlabel='Recorded MC point (mK)',
                ylabel=r'$C_G/T$ (nW Vg²/S²/mK)' if ratio else r'$C_G$ (nW Vg²/S²)',
                title='Working-temperature detail: T ≥45 mK'+(' | divided by T' if ratio else ''))
            ax.grid(alpha=.16);ax.legend(fontsize=6.7);ax.ticklabel_format(style='sci',axis='y',scilimits=(-2,2),useMathText=True)
        ax=axes[1,1]
        for fresh,color,label in ((False,'0.55','Provisional CB'),(True,BLUE,'Fresh configuration')):
            points=[]
            for r in self.populated:
                c=self.cb.get(str(r['run_id']),{})
                if bool(c.get('calibration_match_eligible'))==fresh and finite(r.get('T_for_plot_mK')) and finite(c.get('CB_age_s')):
                    points.append((r['T_for_plot_mK'],c['CB_age_s']/3600))
            if points:
                a=np.array(points);ax.scatter(a[:,0],a[:,1],s=13,color=color,label=label)
        ax.axhline(1,color=ORANGE,ls=':',lw=1,label='One-hour age')
        ax.set(xlim=(0,210),ylim=(0,None),xlabel='Recorded MC point (mK)',ylabel='Preceding CB age (h)',title='Recorded calibration age; configuration also matters')
        ax.grid(alpha=.16);ax.legend(fontsize=6.7)
        reference_note=f"Guide anchored at protocol {chosen['protocol_number']}, recorded T={reference[0]:.2f} mK; it is not a fitted temperature law." if reference and chosen else 'No proportional guide is drawn because an eligible anchor is unavailable.'
        strict=self.scaling.get('primary_records',[])
        span=[min(r['T_for_plot_mK'] for r in strict),max(r['T_for_plot_mK'] for r in strict)] if strict else None
        footer(fig,reference_note+'\n'
            +f"Fresh configuration + consistent recorded MC: {len(strict)} records"+(f", point range {span[0]:.2f}-{span[1]:.2f} mK." if span else '.')+'\n'
            +'Recorded MC point disagreement may reflect a cached CB snapshot; it does not establish the actual CB temperature. Exact interval logs are needed.\n'
            +('C_G detail omits recorded drive-on points; upper limit is 2.5 x 10^4 nW Vg²/S². All records remain in the overview and atlas.' if self.version=='v4' else
              'The working-temperature detail is a display window, not a data-selection rule. All records, negative areas and review cases remain in the overview and atlas.'))
        figures.append(fig)
        selected=[p for p in protocols if len(p['run_ids'])>=3 and p['T_point_range_mK'][1]-p['T_point_range_mK'][0]>=5]
        for p in selected:
            fig,axes=plt.subplots(2,2,figsize=(13.5,9.1))
            fig.subplots_adjust(left=.08,right=.965,top=.82,bottom=.19,hspace=.34,wspace=.25)
            heading(fig,f"Recorded protocol {p['protocol_number']}: temperature comparison",
                f"{self.version} | {len(p['run_ids'])} maps | mode {p['mode_anchor_Hz']/1e6:.5f} MHz | mix {p['recorded_mix_Hz']/1e6:.5f} MHz | {p['saved_bins']} bins | RBW {p['recorded_RBW_Hz']:.6g} Hz")
            for ax,groups,title,ylabel in ((axes[0,0],p['raw_area_groups'],'Signed data area',r'$A_{\rm data}$ (pW)'),
                    (axes[0,1],p['provisional_CB_groups'],'Provisional CB-scaled area',r'$C_G$ (nW Vg²/S²)'),
                    (axes[1,0],p['fresh_configuration_CB_groups'],'Fresh CB configuration only',r'$C_G$ (nW Vg²/S²)')):
                xx=np.array([g['T_mean_mK'] for g in groups])
                yy=np.array([g['C_mean_nW_V2_S2'] for g in groups])
                ee=np.array([g.get('C_group_SEM') or 0 for g in groups])
                if len(xx):
                    ax.errorbar(xx,yy,yerr=ee,fmt='o',color=BLUE if ax is axes[1,0] else '0.45',ms=4,capsize=2,elinewidth=.7)
                    low=min(0.,float(np.min(yy-ee)));high=max(0.,float(np.max(yy+ee)))
                    ax.set_ylim(low-.06*(high-low or 1),high+.15*(high-low or 1))
                    for g in groups:ax.annotate(f"n={g['run_count']}",(g['T_mean_mK'],g['C_mean_nW_V2_S2']),xytext=(4,5),textcoords='offset points',fontsize=6.5)
                else:ax.text(.5,.5,'No records in this subset',transform=ax.transAxes,ha='center')
                if groups and ax is not axes[0,0]:
                    positives=[g for g in groups if g['C_mean_nW_V2_S2']>0]
                    if positives:
                        anchor=min(positives,key=lambda g:abs(g['T_mean_mK']-100))
                        gx=np.linspace(0,max(210.,p['T_point_range_mK'][1]*1.05),100)
                        ax.plot(gx,gx*anchor['C_mean_nW_V2_S2']/anchor['T_mean_mK'],ls='--',color='0.65',lw=1,label=r'Anchored $C_G\propto T$ guide')
                        ax.legend(fontsize=6.7)
                ax.axhline(0,color='0.45',lw=.6)
                ax.set(xlim=(0,max(210.,p['T_point_range_mK'][1]*1.05)),xlabel='Recorded MC point (mK)',ylabel=ylabel,title=title)
                ax.grid(alpha=.16);ax.ticklabel_format(style='sci',axis='y',scilimits=(-2,2),useMathText=True)
            ax=axes[1,1]
            rr=[self.rows[rid] for rid in p['run_ids'] if rid in self.rows]
            for row in rr:
                c=self.cb.get(str(row['run_id']),{})
                if finite(c.get('gate_V_used')):
                    ax.scatter([row['T_for_plot_mK']],[c['gate_V_used']],s=16,facecolors='none',edgecolors=BLUE if c.get('calibration_match_eligible') else '0.5')
            ax.set(xlim=(0,max(210.,p['T_point_range_mK'][1]*1.05)),xlabel='Recorded MC point (mK)',ylabel='Spectrum ch06 position (V)',title='Gate positions within the same recorded protocol')
            ax.ticklabel_format(useOffset=False,axis='y');ax.grid(alpha=.16)
            raw_p=p.get('raw_area_fits',{}).get('power_law',{}).get('parameters',{}).get('exponent')
            cb_p=p.get('provisional_CB_fits',{}).get('power_law',{}).get('parameters',{}).get('exponent')
            footer(fig,f"Source peak={p['recorded_source_peak_V']*1000:.3g} mV; filter={p['recorded_filter_bw_Hz']/1000:.3g} kHz; demod3 fs={compact(p.get('snapshot_demod3_rate_Hz'),6)} Hz, tc={compact(p.get('snapshot_demod3_timeconstant_s'))} s, order={p.get('snapshot_demod3_order')}; outer gates={p['outer_gate_signature_V']}.\n"
                +f"Root descriptive exponents: raw area {compact(raw_p)}, provisional C_G {compact(cb_p)}. These include unverified gain/history and are not mode-temperature calibrations.\n"
                +'Five-mK groups organize repeated measurements; error bars are group SEM. Guide lines are anchored references, not fits.\n'
                +'ch06 varies within the protocol. Matching grid, outer gates and source does not prove constant motion-to-voltage gain.')
            figures.append(fig)
        return figures

    def candidate_index_pages(self,atlas_numbers):
        items=self.inv['spectra']
        pages=[]
        for first in range(0,len(items),35):
            chunk=items[first:first+35]
            fig=plt.figure(figsize=(13.5,9.1))
            heading(fig,'Spectrum candidate index',
                f"{self.version} | original numbering includes empty datasets | candidates {first+1}-{first+len(chunk)}")
            ax=fig.add_axes([.057,.12,.913,.735]);ax.axis('off')
            cells=[]
            for item in chunk:
                rid=item['run_id'];r=self.rows.get(rid,{})
                c=self.cb.get(str(rid),{});temp=self.temps.get(rid,{})
                state='empty' if not item['present'] else 'drive-on review' if r.get('coherent_drive_enabled_recorded')==1 else 'strict fresh' if r.get('strict_fresh_CB_eligible') else 'thermal / provisional'
                if item['present'] and not finite(r.get('CB_scaled_area_W_V2_S2')):state+='; CB unresolved'
                cells.append([str(item['spectrum_number']),str(rid),item['start_local'][5:16].replace('T',' '),
                    compact(temp.get('T_for_plot_mK'),4),str(c.get('conductance_run_id') or '-'),state,str(atlas_numbers.get(rid,'-'))])
            table=ax.table(cellText=cells,colLabels=['#','run_id','Local start','MC (mK)','CB run_id','Status','Atlas page'],cellLoc='left',loc='upper left',
                colWidths=[.05,.085,.14,.095,.10,.34,.09])
            table.auto_set_font_size(False);table.set_fontsize(8.2);table.scale(1,1.12)
            for (i,j),cell in table.get_celld().items():
                cell.set_edgecolor('#e2e8ec')
                if i==0:cell.set_facecolor('#eaf1f6');cell.set_text_props(weight='bold',color=INK)
                elif i%2==0:cell.set_facecolor('#f7f9fb')
            footer(fig,'MC is the preferred recorded plate point, not an acquisition mean. All candidates and all numerical outputs are retained.\n'
                'Original run IDs refer to the stated database. A missing atlas page marks an empty dataset or an unfinished prototype.')
            pages.append(fig)
        return pages

    def provenance_page(self):
        fig=plt.figure(figsize=(13.5,9.1))
        heading(fig,'Source, frequency coordinates and analysis limits',
            f"{self.version} | {self.dates} | saved data and recorded instrument settings")
        actual_frames=sum(r.get('undriven_frames',0) for r in self.populated)
        y=.86
        paragraphs=[
            f"Database: {self.inv['database']}. The atlas contains {len(self.populated)} populated maps and {actual_frames} measured frames. Original spectrum numbers and run IDs are preserved; empty candidates remain in the index. Numerical areas, model parameters and alternatives remain in each spectra/<run_id> folder.",
            'The plots preserve the original saved matrix. Frequency bins may already be compressed by averaging FFT voltage magnitudes during acquisition and then squaring them into PSD. No second compression is applied here, and unsaved native FFT bins cannot be recovered from those compressed bins.',
            'Frequency offsets are relative to the saved metadata anchor. Acquisition labels, including divide_freq_by_half, are insufficient to determine physical frequency scaling. Map and partner-coordinate audits are retained. The independent raw-trace comparison is presented where available; a common scale α gives A_physical=α A_saved and rescales β and the model γ component.',
            'Map rows use saved frame index because the stored time coordinates are generated by the acquisition loop and are not established literal acquisition timestamps. Recorded MC snapshot and post-acquisition metadata values are plate-reading points. Cached snapshot values can cause apparent CB/spectrum temperature disagreement; an exact minute log is needed to validate full histories.',
            'The primary strict subset requires a usable measured CB slope, fresh recorded configuration, consistent recorded MC points, and no recorded drive or band-edge flag. It is sparse in verified temperature coverage. Protocol-specific trends remain descriptive: ch06, gain, source/readout coupling and calibration ageing can vary.',
            'Fresh CB status checks DC gates, instrument source amplitude and age, with recorded MC consistency assessed separately. CB source-oscillator snapshots are about 1.25 MHz versus spectrum probe settings about 165.143 MHz; executed high-frequency transfer is not independently matched. G-slope and ordinary complex-voltage-derivative corrections remain relative transduction proxies.',
        ]
        for text in paragraphs:y=paragraph(fig,text,.057,y,154)
        negative=[r for r in self.populated if r['primary_area_W_savedaxis']<0]
        if negative:
            text='Retained negative signed mean areas: '+', '.join(f"run_id={r['run_id']} ({r['primary_area_W_savedaxis']*1e12:.3g} pW; {temperature_text(r['T_for_plot_mK'])})" for r in negative)+'.'
            y=paragraph(fig,text,.057,y,154,fontsize=9)
        footer(fig,'No absolute mass/displacement thermometer is established by these relative proxies. The asymmetric model is a shape/tail comparison, not a replacement for measured area.\n'
            'No single-Lorentzian area or global mode-temperature exponent is reported. Spectral model-component widths are not converted to dissipative Q.')
        return fig

    def trace_figures(self):
        root=self.folder/'traces'
        if not (root/'summary.json').exists() and not (root/'results.json').exists():return []
        module=root/'build_memo.py'
        if module.exists():
            spec=importlib.util.spec_from_file_location('march_trace_factory_'+self.version,module)
            factory=importlib.util.module_from_spec(spec)
            spec.loader.exec_module(factory)
            if hasattr(factory,'make_figures'):return factory.make_figures()
        summary=read(root/'summary.json',{})
        suggested=summary.get('selected_overview_paths',[])
        selected=[Path(p) for p in suggested if Path(p).exists()]
        if not selected:
            paths=sorted(root.glob('overview_*.png'))
            selected=paths if len(paths)<=6 else [paths[i] for i in np.unique(np.linspace(0,len(paths)-1,6).astype(int))]
        selected += [Path(p) for p in summary.get('selected_direct_paths',[]) if Path(p).exists()]
        for name in ('frequency_axis_comparison.png','energy_tail_detail.png','direct_drive_ruler.png'):
            if (root/name).exists():selected.append(root/name)
        figures=[]
        for path in selected:
            fig=plt.figure(figsize=(13.5,9.1))
            heading(fig,'Recorded time-trace cross-check',f'{self.version} | original trace plot {path.name}')
            ax=fig.add_axes([.025,.09,.95,.78]);ax.axis('off')
            ax.imshow(plt.imread(path))
            footer(fig,'Representative trace pages are selected by chronological index; all trace records and numerical results remain in the traces folder.')
            figures.append(fig)
        return figures

    def trace_summary_page(self):
        if self.version=='v4' and (self.folder/'traces/build_memo.py').exists():
            return None
        rows=read(self.folder/'traces/results.json',[])
        if isinstance(rows,dict):rows=rows.get('records',rows.get('results',[]))
        if not rows:return None
        fig=plt.figure(figsize=(13.5,9.1))
        heading(fig,'Time-trace numerical cross-check',
            f"{self.version} | {len(rows)} analyzed records | rates are descriptive; no single-Lorentzian thermal area is used")
        ax=fig.add_axes([.057,.21,.91,.64]);ax.axis('off')
        cells=[]
        for r in rows[:30]:
            T=r.get('temperature_mK_snapshot',r.get('T_mK'))
            field=(r.get('field_exp') or {}).get('gamma_Hz')
            energy=(r.get('connected_energy_exp') or {}).get('gamma_Hz')
            model=r.get('asymmetric_field_acf') or {}
            cells.append([str(r['run_id']),compact(T,4),compact(r.get('sampling_Hz'),6),
                compact(field),compact(energy)+('*' if (r.get('connected_energy_exp') or {}).get('flags') else ''),compact(model.get('gamma_component_Hz')),compact(model.get('beta_Hz'))])
        table=ax.table(cellText=cells,colLabels=['run_id','Recorded MC (mK)','Saved fs (Hz)','Field exp Γ','Energy exp Γ','Asym γ component','Asym β'],cellLoc='center',loc='upper left')
        table.auto_set_font_size(False);table.set_fontsize(8);table.scale(1,1.30)
        for (i,j),cell in table.get_celld().items():
            cell.set_edgecolor('#e2e8ec')
            if i==0:cell.set_facecolor('#eaf1f6');cell.set_text_props(weight='bold')
        footer(fig,'Γ_A=1/(2π τ_A), Γ_E=1/(4π τ_E), in physical Hz from the saved trace time grid. Effective exponential rates depend on the fit window and shape. * denotes flagged energy fits.\n'
            'Raw E=x²+y² is formed without field demeaning; connected energy uses E−mean(E), normalized by zero-lag covariance. Raw normalized energy ACF is retained.\n'
            'The asymmetric field model component is conditional and is not the overall spectral linewidth or an independently established dissipative Q.\n'
            'Map run 1266 has bound-limited γ≈58.7 saved Hz (≈29.3 physical Hz if α=0.5); this does not independently validate intrinsic damping against the weak energy decay.\n'
            'All trace numerical records and per-run plots remain in the traces folder; the following evidence pages sample the chronological record list.')
        return fig


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--folder',type=Path,required=True)
    parser.add_argument('--output-name')
    parser.add_argument('--skip-traces',action='store_true')
    parser.add_argument('--prototype-runs',nargs='+',type=int)
    parser.add_argument('--save-page-pngs',action='store_true')
    args=parser.parse_args()
    memo=Memo(args.folder);memo.output_dir.mkdir(parents=True,exist_ok=True)
    filename=args.output_name or f'CD11_D7_C1_166MHz_temperature_analysis_{memo.version}.pdf'
    destination=memo.output_dir/filename
    figures_dir=memo.output_dir/'figures';figures_dir.mkdir(exist_ok=True)
    chosen=[memo.rows[rid] for rid in args.prototype_runs] if args.prototype_runs else memo.populated
    started=time.monotonic()
    with PdfPages(destination,metadata={'Title':f'CD11_D7_C1 166.39MHz temperature analysis {memo.version}','Author':'Measurement analysis','Subject':'Signed measured-bin areas, asymmetric spectra, recorded MC temperatures'}) as pdf:
        page=0
        def emit(fig,kind):
            nonlocal page
            page+=1
            fig.text(.057,.021,f'CD11_D7_C1 {memo.version} | {memo.dates} | {kind}',fontsize=7.5,color='0.35')
            fig.text(.973,.021,str(page),fontsize=8.5,ha='right',color='0.35')
            pdf.savefig(fig)
            if args.save_page_pngs or page<=3 or args.prototype_runs:
                fig.savefig(figures_dir/f'page_{page:03d}.png',dpi=150)
            plt.close(fig)
            if page%10==0:print('PDF_PAGES',page,'elapsed_s',round(time.monotonic()-started,1),flush=True)
        emit(memo.cover(),'data and CB-area overview')
        emit(memo.methods(),'method and calibration')
        emit(memo.provenance_page(),'source and interpretation limits')
        emit(memo.temperature_page(),'recorded temperature points')
        emit(memo.chronology_page(),'chronology and nonrepeatability')
        emit(memo.drive_ruler_page(),'conditional driven-response calibration')
        emit(memo.sensitivity_page(),'signed-area and CB sensitivities')
        for fig in memo.scaling_pages():emit(fig,'protocol and calibration scaling')
        index_count=(len(memo.inv['spectra'])+34)//35
        atlas_numbers={r['run_id']:page+1+index_count+i for i,r in enumerate(chosen)}
        for fig in memo.candidate_index_pages(atlas_numbers):emit(fig,'candidate index')
        for row in chosen:emit(memo.atlas_page(row),f"atlas #{row['spectrum_number']} run_id={row['run_id']}")
        if not args.skip_traces:
            trace_summary=memo.trace_summary_page()
            if trace_summary is not None:emit(trace_summary,'trace numerical summary')
            for fig in memo.trace_figures():emit(fig,'trace cross-check')
    manifest=dict(pdf=str(destination),pages=page,atlas_run_ids=[r['run_id'] for r in chosen],
        atlas_page_by_run_id=atlas_numbers,populated_maps=len(memo.populated),all_candidates=len(memo.inv['spectra']),
        traces_skipped=args.skip_traces,prototype=bool(args.prototype_runs),elapsed_seconds=round(time.monotonic()-started,1))
    expected=Counter((int(r['saved_frequency_bins']),int(r['undriven_frames'])) for r in chosen)
    embedded=Counter()
    for block in re.findall(rb'\d+ \d+ obj\s*<<(.{0,3000}?)>>',destination.read_bytes(),re.S):
        if b'/Subtype /Image' not in block:continue
        width=re.search(rb'/Width (\d+)',block);height=re.search(rb'/Height (\d+)',block)
        if width and height:
            shape=(int(width.group(1)),int(height.group(1)))
            if shape in expected:embedded[shape]+=1
    manifest['native_map_image_audit']={'passed':expected==embedded,
        'expected_bins_by_frames_counts':{f'{w}x{h}':n for (w,h),n in expected.items()},
        'embedded_bins_by_frames_counts':{f'{w}x{h}':n for (w,h),n in embedded.items()}}
    if expected!=embedded:raise RuntimeError('PDF native image dimensions do not match every saved map')
    (memo.output_dir/(Path(filename).stem+'_build_manifest.json')).write_text(json.dumps(manifest,indent=2))
    print('PDF',destination,'pages',page,'seconds',manifest['elapsed_seconds'],flush=True)


if __name__=='__main__':main()
