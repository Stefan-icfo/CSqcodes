import csv
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from analyze_equipartition import RESULTS, NOMINAL, COLORS, background, bins
from inspect_runs import OUT
from align_spectra import PDF_FOLDER, lorentzian
from build_atlas import style_table, footer

PDF=PDF_FOLDER/'CD11_D7_C1_temperature_equipartition_test.pdf'
SOURCE='https://doi.org/10.1021/acs.nanolett.8b02437'
plt.rcParams.update({'font.size':9,'axes.titlesize':10,'axes.labelsize':9,'pdf.fonttype':42})
rows=json.loads((RESULTS/'thermal_area_results.json').read_text())
valid=[r for r in rows if r['status']=='analysed']
lookup={r['spectrum_number']:r for r in rows}
summaries=[]
for t in NOMINAL:
    g=[r for r in valid if r['nominal_mK']==t]
    summaries.append({'nominal_mK':t,'T_mK':float(np.mean([r['T_spectrum_mK'] for r in g])),'n_runs':len(g),'used_slices':sum(r['accepted_time_slices'] for r in g),'numbers':[r['spectrum_number'] for r in g],'area_mean_pW':float(np.mean([r['area_W'] for r in g])/1e-12),'area_range_pW':[float(min(r['area_W'] for r in g)/1e-12),float(max(r['area_W'] for r in g)/1e-12)],'background_fW_Hz':float(np.mean([r['background_at_centre_W_Hz'] for r in g])/1e-15),'proxy_over_T_median':float(np.median([r['proxy_over_T_V2_per_K'] for r in g]))})
Ts=np.array([g['T_mK'] for g in summaries])/1000
Bs=np.array([g['background_fW_Hz'] for g in summaries])
bg_slope,bg_intercept=np.polyfit(Ts,Bs,1)
bg_r2=1-np.sum((Bs-bg_intercept-bg_slope*Ts)**2)/np.sum((Bs-Bs.mean())**2)
anchor=np.mean([lookup[n]['proxy_over_T_V2_per_K'] for n in [9,10,11]])
exploratory=[]
for nums in [[9,10,11],[14],[15,16]]:
    g=[lookup[n] for n in nums];t=np.mean([r['T_spectrum_mK'] for r in g]);a=np.mean([r['area_W'] for r in g])/1e-12
    exploratory.append({'numbers':nums,'T_mK':float(t),'area_pW':float(a),'area_pW_per_mK':float(a/t),'normalized_proxy_over_T':float(np.mean([r['proxy_over_T_V2_per_K'] for r in g])/anchor)})
stats={'temperature_groups':summaries,'background_linear_fit_fW_Hz':{'intercept':float(bg_intercept),'slope_per_K':float(bg_slope),'R2_descriptive':float(bg_r2)},'illustrative_subset':exploratory,'normalization_reference_numbers':[9,10,11],'proxy_over_T_reference':float(anchor),'used_thermal_slices':sum(r['accepted_time_slices'] for r in valid),'saved_thermal_slices':8*len(rows),'conclusion':'No single equipartition scaling of the mechanical area across all temperatures; a limited selected raw-area trend exists. Electrical noise floor is approximately linear in MC temperature.'}
(RESULTS/'temperature_scaling_summary.json').write_text(json.dumps(stats,indent=2))

def label(r):
    return f"#{r['spectrum_number']} | T_MC={r['T_spectrum_mK']:.2f} mK | {r['accepted_time_slices']}/8 slices"

def axes_style(ax):
    ax.grid(alpha=.17);ax.set_xlabel('Measured MC plate temperature (mK)')

def overview():
    fig,axes=plt.subplots(2,2,figsize=(11.69,8.27))
    fig.subplots_adjust(left=.08,right=.97,top=.86,bottom=.17,hspace=.48,wspace=.3)
    fig.suptitle('Temperature test: no common mechanical equipartition scaling',x=.08,ha='left',fontsize=17,weight='bold',color='#17344d')
    fig.text(.08,.91,'Thermal records only | measured MC temperature 30-700 mK | background-subtracted areas | spectrum numbers retained',fontsize=9)
    annotation_names={1:'1',2:'2',6:'3-6',7:'7',8:'8',11:'9-11',13:'12,13',14:'14',16:'15,16',20:'17-20',22:'21,22',26:'25,26'}
    for r in valid:
        t=r['T_spectrum_mK'];color=COLORS[r['nominal_mK']]
        axes[0,0].errorbar(t,r['area_W']/1e-12,yerr=r['area_slice_SD_W']/1e-12,fmt='o',ms=4,color=color,lw=.7,alpha=.8)
        axes[0,0].plot(t,r['old_area_W']/1e-12,'o',mfc='none',mec=color,ms=5)
        if r['spectrum_number'] in annotation_names:
            axes[0,0].annotate('#'+annotation_names[r['spectrum_number']],(t,r['area_W']/1e-12),xytext=(5,4),textcoords='offset points',fontsize=6.5)
        y=r['proxy_over_T_V2_per_K']/anchor
        slopes=np.array(r['voltage_slopes_physical_V_per_V']+r['voltage_slopes_SG_V_per_V'])
        interval=y*(r['slope_V_per_V']/slopes)**2
        oldy=y*r['old_area_W']/r['area_W']
        marker='s' if r['cb_age_hours']>6 else 'o'
        axes[0,1].errorbar(t,y,yerr=[[y-min(interval.min(),y)],[max(interval.max(),y)-y]],fmt=marker,ms=4,color=color,lw=.6)
        axes[0,1].plot(t,oldy,marker,mfc='none',mec=color,ms=5)
        if r['spectrum_number'] in annotation_names:
            axes[0,1].annotate('#'+annotation_names[r['spectrum_number']],(t,y),xytext=(5,3),textcoords='offset points',fontsize=6.5)
        axes[1,0].plot(t,r['background_at_centre_W_Hz']/1e-15,'o',ms=4,color=color)
        axes[1,1].plot(t,r['FWHM_Hz'],'o',ms=4,color=color)
    ax=axes[0,0];ax.set_yscale('log');ax.set_ylabel('Mechanical Lorentzian area (pW)');ax.set_title('Area changes at fixed temperature');ax.set_ylim(.7,250)
    x=np.linspace(25,720,100);ref_area=np.mean([lookup[n]['area_W'] for n in [9,10,11]])/1e-12
    ax.plot(x,ref_area*x/100,'k--',lw=.8,label='A proportional to T; anchored at #9-11');ax.legend(fontsize=7,loc='lower right')
    ax=axes[0,1];ax.set_yscale('log');ax.axhline(1,color='black',ls='--',lw=.8);ax.set_ylabel('Sensitivity-corrected area / T\n(relative to #9-11)');ax.set_title('Equipartition would give a horizontal band');ax.set_ylim(.12,20)
    ax=axes[1,0];ax.plot(x,bg_intercept+bg_slope*x/1000,'k--',lw=.8);ax.set_ylabel('Noise floor at mechanical centre (fW/Hz)');ax.set_title(f'Background approx. {bg_intercept:.2f} + {bg_slope:.2f} T[K] fW/Hz');ax.set_ylim(0,13)
    ax=axes[1,1];ax.set_ylabel('Mechanical FWHM after background subtraction (Hz)');ax.set_title('Broadening is not itself an equipartition test')
    for ax in axes.flat:axes_style(ax)
    fig.text(.08,.08,'Filled: sideband-background refit. Hollow: prior Lorentzian + local constant floor. Area bars: slice SD. Ratio bars: smoothing-method range.',fontsize=7.5)
    fig.text(.08,.056,'Squares at 700 mK use a CB peak measured 17.5 h earlier; those sensitivity corrections are tentative.',fontsize=7.5,color='#a22b31')
    footer(fig,1,'Thermal area and background')
    fig.savefig(RESULTS/'temperature_scaling_overview.png',dpi=180)
    return fig

def findings():
    fig=plt.figure(figsize=(11.69,8.27));fig.text(.07,.92,'What the temperature data support',fontsize=17,weight='bold',color='#17344d')
    lines=[
        'Equipartition predicts displacement variance k_B T / [m (2 pi f_m)^2]. The integrated mechanical PSD is the relevant quantity.',
        'For S(f)=B(f)+A/[1+((f-f0)/gamma)^2], the mechanical area is pi A gamma; the background is excluded.',
        'Peak height need not rise linearly: it also falls when the linewidth grows. Equal heights at 200 and 400 mK can be consistent with doubled area.',
        'Raw electrical area also contains the squared motion-to-voltage sensitivity. Gate position and CB slope vary between temperatures.',
        'The test proxy is 50 x area / |dV_CB/dVg|^2, with a negligible frequency-squared correction. Unknown geometry and mixing gain remain.',
        'The measured complex CB voltage, not the inconsistent stored conductance normalization, supplies the relative sensitivity.',
        'Both the probe amplitude (20 mV at the instrument) and gate-output-off state agree across the thermal records.',
    ]
    for i,line in enumerate(lines):fig.text(.07,.855-.035*i,line,fontsize=8.5)
    table_rows=[]
    for s in summaries:
        table_rows.append([f"{s['T_mK']:.2f}",str(s['n_runs']),f"{s['used_slices']}",f"{s['area_mean_pW']:.2f}",f"{s['area_range_pW'][0]:.2f}-{s['area_range_pW'][1]:.2f}",f"{s['background_fW_Hz']:.2f}",f"{s['proxy_over_T_median']/anchor:.2f}"])
    ax=fig.add_axes([.07,.39,.87,.20]);ax.axis('off')
    tab=ax.table(cellText=table_rows,colLabels=['T_MC (mK)','Runs','Slices','Mean A (pW)','Run range (pW)','Floor (fW/Hz)','Median proxy/T'],bbox=[0,0,1,1],cellLoc='left',colLoc='left');style_table(tab,8)
    notes=[
        'The 200 mK response is not one population: #12-13 have 121-130 pW; #14 has 36 pW, despite similar stored settings.',
        'A selected raw-area comparison (#9-11, #14, #15-16) gives about 18, 36 and 59 pW at 100, 200 and 400 mK.',
        'Its sensitivity-corrected area/T rises instead: about 1.0, 1.4 and 2.9 relative units. The raw trend does not establish equipartition.',
        'At 700 mK, #17-20 give about 8-11 pW; #21-22 give 39-41 pW at a different CB position and with an old CB calibration.',
        'The full dataset cannot determine an absolute mode temperature, effective mass, or a reliable low-temperature saturation temperature.',
        'Your old plot is plausible as a raw comparison of selected records. Its all-data panel and different linewidths require area and sensitivity checks.',
    ]
    for i,line in enumerate(notes):fig.text(.07,.345-.035*i,line,fontsize=8.5,color='0.2')
    fig.text(.07,.085,'Reference for thermal-area calibration and temperature-dependent RLC noise: de Bonis et al., Nano Letters 18, 5324 (2018).',fontsize=7.5)
    fig.text(.07,.065,SOURCE,fontsize=7.5,color='#246a98',url=SOURCE)
    footer(fig,2,'Interpretation | T_MC = 30-700 mK')
    return fig

def make_curves():
    df=.4190191351053727
    lo,hi=-3000.,3000.
    for r in valid:
        with np.load(OUT/'maps_cache'/f"raw_map_{r['raw_run']}.npz") as d:f=d['freq']
        for fit in r['slice_background_fits']:
            lo=max(lo,float(f.min()-fit['centre_Hz']));hi=min(hi,float(f.max()-fit['centre_Hz']))
    halfwidth=min(-lo,hi);assert halfwidth>500
    grid=np.arange(-np.floor(halfwidth/df),np.floor(halfwidth/df)+1)*df
    print('CURVE COMMON HALF-WIDTH',halfwidth,flush=True)
    curves={};models={}
    for r in valid:
        with np.load(OUT/'maps_cache'/f"raw_map_{r['raw_run']}.npz") as d:
            f=d['freq'];p=d['voltage']**2/(50*.209584)
        shifted=[];model=[]
        for fit in r['slice_background_fits']:
            xx=grid+fit['centre_Hz'];assert xx.min()>=f.min() and xx.max()<=f.max()
            shifted.append(np.interp(xx,f,p[fit['time_index']]-background(f,fit['background_params'])))
            model.append(lorentzian(grid,fit['amplitude_W_Hz'],0,fit['gamma_HWHM_Hz'],0))
        y=np.mean(shifted,0);m=np.mean(model,0)
        curves[r['spectrum_number']]=y;models[r['spectrum_number']]=m
        np.savez_compressed(RESULTS/f"background_subtracted_{r['spectrum_run']}.npz",relative_freq_Hz=grid,measured_mean_psd_W_Hz=y,mean_mechanical_model_W_Hz=m,accepted_slice_indices=np.array(r['slice_numbers'])-1)
    return grid,curves,models

def curves_page(grid,curves,models):
    fig,axes=plt.subplots(1,2,figsize=(11.69,8.27));fig.subplots_adjust(left=.07,right=.97,bottom=.24,top=.82,wspace=.22)
    fig.suptitle('Comparison with the old shifted-PSD plot | T_MC = 30-700 mK',x=.07,ha='left',fontsize=16,weight='bold',color='#17344d')
    for ax,selection,title in [(axes[0],[[3,4,5,6],[14],[15,16]],'Illustrative subset; selected records'),(axes[1],[[r['spectrum_number'] for r in valid if r['nominal_mK']==t] for t in NOMINAL],'All qualifying thermal records')]:
        for nums in selection:
            nominal=lookup[nums[0]]['nominal_mK'];color=COLORS[nominal]
            y=np.mean([curves[n] for n in nums],0);model=np.mean([models[n] for n in nums],0)
            x,yplot=bins(grid,y)
            temp=np.mean([lookup[n]['T_spectrum_mK'] for n in nums])
            ax.plot(x,yplot/1e-15,color=color,lw=.7,alpha=.7)
            ax.plot(grid,model/1e-15,color=color,lw=1.5,label=f'{temp:.1f} mK ({len(nums)} runs)')
        ax.axhline(0,color='0.4',lw=.6);ax.set_xlim(grid.min(),grid.max());ax.set_ylim(-3,185 if ax is axes[1] else 70)
        ax.set(title=title,xlabel='Frequency relative to fitted mechanical centre (Hz)',ylabel='Background-subtracted PSD (fW/Hz)');ax.legend(fontsize=8);ax.grid(alpha=.17)
    fig.text(.07,.18,'Thin lines: measured averages displayed in 13.4 Hz frequency bins. Thick lines: mean fitted mechanical Lorentzians.',fontsize=8.5)
    fig.text(.07,.145,'Every run has equal weight; each run averages its accepted time slices. No amplitude normalization or clipping of negative residuals.',fontsize=8.5)
    fig.text(.07,.11,'Subset spectra: 3-6 at 45.9 mK, 14 at 199.8 mK, and 15-16 at 399.2 mK. This illustrates selection effects; it is not a fit-selection rule.',fontsize=8.5)
    footer(fig,3,'Shifted spectra | measured T_MC in legend');return fig

def method_page():
    fig=plt.figure(figsize=(11.69,8.27));fig.text(.07,.92,'Background subtraction and calibration checks',fontsize=17,weight='bold',color='#17344d')
    lines=[
        f"Scope: {len(rows)} nominally thermal spectra, {stats['used_thermal_slices']}/{stats['saved_thermal_slices']} accepted slices. Driven and cross-cap records are not pooled into equipartition tests.",
        'All raw PSDs use the stored convention V_fft^2/(50 ohm x rbw), rbw=0.209584 Hz; original frequency spacing is 0.419 Hz.',
        'Primary comparison: previous slice Lorentzian + local constant floor. Sensitivity check: a separately estimated sideband background.',
        'Sideband model B(f)=C+B0/[1+(f/fc)^2]^3. Exclude mechanical regions beyond max(1200 Hz,3 gamma), and narrow spur/DC bins.',
        'Subtract current Lorentzian tails before fitting the sidebands; refit the mechanical line, update tails/background, then refit once.',
        'The minimum fc is constrained by the stored demodulator time constant, allowing a factor-two frequency-axis convention.',
        'This prevents an unconstrained hidden background bump from absorbing the mechanical peak. No independent off-device noise record is assumed.',
        'The early 45.9 mK records #1-2 have a different demodulator time constant/rate, so they are shown separately by spectrum number.',
        'Corrected per-slice centres align the measured background-subtracted spectra. Native-grid NPZ files retain the numerical averages.',
        'CB sensitivity: derivative of V_CB exp(i phase) at snapshot ch06; local cubic fits over +/-50, +/-100 and +/-200 uV.',
        'The +/-100 uV fit supplies the primary correction. Savitzky-Golay windows 7,11,21 and the other spans show smoothing sensitivity.',
        'Stored auxiliary G differs by roughly a factor ten from standalone G, whereas peak output voltage is comparable (~1.5-2.0 mV).',
        'Using measured complex-voltage derivatives avoids that normalization mismatch. Its phase correction is below 0.5% here.',
        'The relative proxy assumes stable mixing gain, RF attenuation, geometry, and coupling; it is not an absolute displacement calibration.',
        'All-eight direct integration checks +/-1500 and +/-2500 Hz windows with signed residuals; exports include areas with and without tail correction.',
        'Narrow spurs are interpolated only for that direct-integral check. Measured comparison curves retain spurs.',
        'The widest lines and rejected slices have greater background/selection uncertainty. Slice SD and smoothing envelopes are not confidence intervals.',
        'Power is formed before time averaging; background subtraction is performed in PSD units. Subtracting FFT magnitudes before squaring changes noise power.',
        'The absolute mechanical frequency changes too little to matter: its squared correction is below 0.1%. hf/k_B is about 5.85 mK.',
        'At the coldest ~30 mK point, quantum equipartition corrections are ~0.3%; they cannot explain the observed differences.',
    ]
    for i,line in enumerate(lines):fig.text(.07,.855-.035*i,line,fontsize=8.2)
    footer(fig,4,'Method | T_MC = 30-700 mK');return fig

def diagnostics(chunk,page):
    fig,axes=plt.subplots(2,2,figsize=(11.69,8.27));fig.subplots_adjust(left=.08,right=.97,top=.84,bottom=.14,hspace=.45,wspace=.23)
    fig.suptitle('Background diagnostics: all eight recorded slices averaged',x=.08,ha='left',fontsize=16,weight='bold',color='#17344d')
    for ax,r in zip(axes.flat,chunk):
        with np.load(OUT/'maps_cache'/f"raw_map_{r['raw_run']}.npz") as d:
            f=d['freq'];y=np.mean(d['voltage']**2/(50*.209584),axis=0)
        x,yp=bins(f,y)
        ax.plot(x,yp/1e-15,color='#247394',lw=.6,label='All-eight measured mean')
        b=background(x,r['all8_background_params']);ax.plot(x,b/1e-15,color='#d28b24',lw=1.5,label='Sideband background')
        m=np.mean([lorentzian(x,s['amplitude_W_Hz'],s['centre_Hz'],s['gamma_HWHM_Hz'],0) for s in r['slice_background_fits']],0)
        ax.plot(x,(b+m)/1e-15,color='#b83239',lw=1,label='Background + accepted mean model')
        ax.set(title=label(r),xlabel='Stored frequency offset (Hz)',ylabel='PSD (fW/Hz)',xlim=(-6000,6000));ax.set_yscale('log');ax.grid(alpha=.15);ax.legend(fontsize=6.5)
    for ax in axes.flat[len(chunk):]:ax.axis('off')
    fig.text(.08,.085,'Models use accepted slices; data show all eight. Differences can expose weak slices, extra responses, and selection effects.',fontsize=8)
    fig.text(.08,.06,'Displayed data use 13.4 Hz frequency bins. Original raw frequency grids and all prior alignment products are preserved.',fontsize=8)
    footer(fig,page,'Per-run background check');return fig

def table_page(page):
    fig=plt.figure(figsize=(11.69,8.27));fig.text(.07,.92,'Thermal spectrum index | measured T_MC = 30-700 mK',fontsize=16,weight='bold',color='#17344d')
    cells=[]
    for r in rows:
        good=r['status']=='analysed'
        cells.append([str(r['spectrum_number']),str(r['spectrum_run']),f"{r['T_spectrum_mK']:.2f}",f"{r['accepted_time_slices']}/8",f"{r['area_W']/1e-12:.2f}" if good else '-',f"{r['old_area_W']/1e-12:.2f}" if good else '-',f"{r['slope_V_per_V']:.2f}",f"{r['proxy_over_T_V2_per_K']/anchor:.2f}" if good else '-',f"{r['cb_age_hours']:.2f}"])
    ax=fig.add_axes([.07,.18,.87,.64]);ax.axis('off');tab=ax.table(cellText=cells,colLabels=['No.','Run','T (mK)','Used','Sideband A(pW)','Local-floor A','|dV/dVg|','Proxy/T','CB age(h)'],bbox=[0,0,1,1],cellLoc='left',colLoc='left');style_table(tab,7.5)
    fig.text(.07,.12,'Proxy/T is normalized to spectra #9-11. A dash marks absence of a resolved mechanical response; no zero area is assigned.',fontsize=8)
    fig.text(.07,.08,'The 17.5 h CB age for #21-22 limits quantitative comparison. CSV/JSON sidecars include all per-slice fits and direct-area checks.',fontsize=8)
    footer(fig,page,'Spectrum index');return fig

def main():
    grid,curves,models=make_curves()
    with PdfPages(PDF,metadata={'Title':'CD11_D7_C1 temperature test of equipartition','Subject':'Thermal mechanical area, sideband background, and measured CB-voltage sensitivity'}) as pdf:
        for fig in [overview(),findings(),curves_page(grid,curves,models),method_page()]:pdf.savefig(fig);plt.close(fig)
        page=5
        for i in range(0,len(valid),4):
            fig=diagnostics(valid[i:i+4],page);pdf.savefig(fig);plt.close(fig);page+=1
        fig=table_page(page);pdf.savefig(fig);plt.close(fig)
        print('PDF',PDF,'pages',pdf.get_pagecount())
    print('BACKGROUND LINE',bg_intercept,bg_slope,'R2',bg_r2)
    print('EXPLORATORY RAW',exploratory)
    print('GROUPS',summaries)

if __name__=='__main__':main()
