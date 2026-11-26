"""Reproduce Julie's March temperature integral and isolate method differences.

Read cached, previously verified 1D partner spectra and 2D means only. No database
or instrument access; no notebook execution; original analyses are unchanged.
"""
import ast
import csv
import json
from pathlib import Path
import textwrap

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

HERE=Path(__file__).resolve().parent
DATA=HERE.parent
WORKSPACE=next(p for p in HERE.parents if (p/'dataprocessing').is_dir() and (p/'output').is_dir())
OUT=WORKSPACE/'output/pdf/temp analysis March21-24 v3'
STEM='CD11_D7_C1_166MHz_v3_Julie_method_comparison'
BLUE='#24658b';ORANGE='#c47b25';GREEN='#2c896b';RED='#b94343';INK='#173c55'
plt.rcParams.update({'font.size':9,'axes.titlesize':11,'axes.labelsize':9,
                     'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})


def read(path):return json.loads(path.read_text(encoding='utf-8'))


def fit_summary(T,y):
    use=np.isfinite(y);T=np.asarray(T)[use];y=np.asarray(y)[use]
    k=float(np.dot(T,y)/np.dot(T,T))
    slope,intercept=np.polyfit(T,y,1)
    rss=float(np.sum((y-slope*T-intercept)**2))
    return {'through_origin_slope_per_mK':k,
            'through_origin_RMSE_over_mean':float(np.sqrt(np.mean((y-k*T)**2))/np.mean(y)),
            'affine_slope_per_mK':float(slope),'affine_intercept':float(intercept),
            'affine_R_squared':float(1-rss/np.sum((y-y.mean())**2))}


def page(title,subtitle):
    fig=plt.figure(figsize=(11.69,8.27))
    fig.text(.065,.95,title,fontsize=18,weight='bold',color=INK,va='top')
    fig.text(.065,.905,subtitle,fontsize=9,va='top')
    return fig


def prose(fig,y,text,width=135,size=9):
    lines=textwrap.wrap(text,width)
    fig.text(.065,y,'\n'.join(lines),fontsize=size,va='top',linespacing=1.4)
    return y-len(lines)*.022


def save(pdf,fig,number):
    fig.text(.065,.025,'CD11_D7_C1 part3 | cached-data audit | original memo and Julie files unchanged',fontsize=8,color='.4')
    fig.text(.955,.025,str(number),ha='right',fontsize=9)
    pdf.savefig(fig);fig.savefig(OUT/f'{STEM}_page_{number:02d}.png',dpi=160);plt.close(fig)


def group(rows,key):
    values=[]
    for T in sorted({r['Julie_T_mK'] for r in rows}):
        rr=[r for r in rows if r['Julie_T_mK']==T and r.get(key) is not None]
        y=np.array([r[key] for r in rr],float)
        values.append((T,float(y.mean()) if len(y) else np.nan,
                       float(y.std(ddof=0)) if len(y) else np.nan,len(y)))
    return np.array(values)


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    notebook=WORKSPACE/'dataprocessing/Julie/mech_motion_figures.ipynb'
    nb=read(notebook);assignments={}
    for node in ast.parse(''.join(nb['cells'][0]['source'])).body:
        if isinstance(node,ast.Assign) and isinstance(node.targets[0],ast.Name) and node.targets[0].id in ('run_ids','temperatures'):
            assignments[node.targets[0].id]=ast.literal_eval(node.value)
    assert len(assignments['run_ids'])==len(assignments['temperatures'])==22
    for idx in (0,1):
        (HERE/f'Julie_notebook_cell_{idx}_source.txt').write_text(''.join(nb['cells'][idx]['source']),encoding='utf-8')
    inv=read(DATA/'inventory/inventory_summary.json')
    by_partner={r.get('next_1d_run_id'):r for r in inv['spectra']}
    analysis={r['run_id']:r for r in read(DATA/'spectra/area_analysis_summary.json')}
    metadata={r['run_id']:r for r in read(DATA/'inventory/spectra_metadata.json')}
    calibrations=read(DATA/'conductance/calibrations.json')['calibrations']
    temperatures={r['run_id']:r for r in read(DATA/'temperature/per_run_temperatures.json')}
    rows=[];frequency=None;mean_error=0.;spectra={}
    for partner,T in zip(assignments['run_ids'],assignments['temperatures']):
        item=by_partner[partner];rid=item['run_id'];r=analysis[rid]
        q=np.load(DATA/f'spectra/{rid}/partner.npz');f=q['avg_avg_psd_nodrive_f'];p=q['avg_avg_psd_nodrive']
        main=np.load(DATA/f'spectra/{rid}/means.npz')
        indices=np.searchsorted(main['f'],f)
        np.testing.assert_array_equal(main['f'][indices],f)
        np.testing.assert_array_equal(main['no'][indices],p)
        if frequency is None:frequency=f.copy()
        np.testing.assert_array_equal(frequency,f)
        a=np.load(DATA/f'spectra/{rid}/area_arrays.npz')
        B=float(a['background_psd'].mean());minimum=float(p.min())
        amp=(np.sqrt(p)-np.sqrt(minimum))**2
        julie=float(np.trapz(amp,frequency))*1e12
        exact_expression=float(np.trapz(p+minimum-2*np.sqrt(p)*np.sqrt(minimum),frequency))*1e12
        np.testing.assert_allclose(julie,exact_expression,rtol=1e-11)
        c=calibrations[str(rid)];s=c['local_slope'];cbid=c['conductance_run_id']
        slope=s.get('slope_S_per_V')
        inverse=s.get('inverse_slope_squared_primary_V2_per_S2')
        row={'partner_run_id':partner,'map_run_id':rid,'spectrum_number':r['spectrum_number'],
             'Julie_T_mK':T,'recorded_T_mK':r['T_for_plot_mK'],
             'Julie_amplitude_min_area_pW':julie,
             'power_min_same_band_pW':float(np.trapz(p-minimum,f))*1e12,
             'power_sideband_same_band_pW':float(np.trapz(p-B,f))*1e12,
             'amplitude_sideband_same_band_pW':float(np.trapz((np.sqrt(p)-np.sqrt(B))**2,f))*1e12,
             'existing_direct_area_pW':r['primary_area_W_savedaxis']*1e12,
             'existing_CB_area_nW_V2_S2':r['CB_scaled_area_W_V2_S2']*1e9 if inverse else None,
             'Julie_area_CB_scaled_nW_V2_S2':julie*1e-3*inverse if inverse else None,
             'minimum_floor_fW_Hz':minimum*1e15,'sideband_floor_fW_Hz':B*1e15,
             'CB_run_id':cbid,'CB_gate_V':c['gate_V_used'],'CB_slope_S_per_V':slope,
             'CB_slope_status':s['status'],'CB_snapshot_T_mK':temperatures[cbid]['T_for_plot_mK'],
             'CB_strict_eligible':r['strict_fresh_CB_eligible'],
             'CB_age_s':c['CB_age_s'],'CB_slope_model_spread':s['models'],
             'saved_1d_bins':len(f),'saved_frames':r['undriven_frames'],
             'mean_1d_identical_to_map_mean':True}
        rows.append(row);spectra[rid]=(f,p)
    keys=['Julie_amplitude_min_area_pW','power_min_same_band_pW','power_sideband_same_band_pW',
          'existing_direct_area_pW','existing_CB_area_nW_V2_S2','Julie_area_CB_scaled_nW_V2_S2']
    grouped={key:group(rows,key) for key in keys}
    fits={key:fit_summary(values[:,0],values[:,1]) for key,values in grouped.items()}
    julie_fit=fits[keys[0]]
    np.testing.assert_allclose(julie_fit['through_origin_slope_per_mK']*1e-9,1.027e-11,rtol=5e-4)
    selected={r['map_run_id'] for r in rows}
    audit=read(DATA/'temperature/scaling/scaling_audit.json')
    protocol=next(p for p in audit['protocols'] if selected<=set(p['run_ids']))
    assert len(protocol['run_ids'])==48
    all_protocol=[]
    for rid in protocol['run_ids']:
        r=analysis[rid];q=np.load(DATA/f'spectra/{rid}/partner.npz')
        f=q['avg_avg_psd_nodrive_f'];p=q['avg_avg_psd_nodrive']
        all_protocol.append({'map_run_id':rid,'partner_run_id':metadata[rid]['next_1d_run_id'],
             'T_mK':r['T_for_plot_mK'],'selected_by_Julie':rid in selected,
             'existing_direct_area_pW':r['primary_area_W_savedaxis']*1e12,
             'Julie_amplitude_min_area_pW':float(np.trapz((np.sqrt(p)-np.sqrt(p.min()))**2,f))*1e12,
             'minimum_floor_fW_Hz':float(p.min())*1e15,
             'gate_V':metadata[rid]['metadata'].get('qdac_ch06_dc_constant_V')})
    with (OUT/(STEM+'_runs.csv')).open('w',newline='',encoding='utf-8') as file:
        fields=[k for k in rows[0] if k!='CB_slope_model_spread']
        writer=csv.DictWriter(file,fieldnames=fields,extrasaction='ignore');writer.writeheader();writer.writerows(rows)
    report={'notebook':str(notebook),'database_used_by_notebook':inv['database'],
        'database_opened_for_this_audit':False,'all_22_1d_means_identical_to_cached_map_means':True,
        'one_dimensional_bins':238,'map_bins':327,'same_1d_frequency_grid_for_all_22':True,
        'runs':rows,'method_fits':fits,'protocol_9_all_runs':all_protocol,
        'group_results':{key:[[float(v) if np.isfinite(v) else None for v in row] for row in values]
                         for key,values in grouped.items()},
        'Julie_notebook_100mK_temperature_typo_mK':100.380-100.038,
        'current_notebook_displacement_calibration_frequency_Hz':121e6,
        'measured_mode_frequency_Hz':166.393e6,
        'x_squared_overstatement_from_frequency_alone':(166.393/121.)**2,
        'original_files_modified':False}
    (OUT/(STEM+'_audit.json')).write_text(json.dumps(report,indent=2,allow_nan=False),encoding='utf-8')
    with PdfPages(OUT/(STEM+'.pdf')) as pdf:
        fig=page('March v3: why Julie\'s temperature plot differs',
                 'Controlled comparison: exactly the same 22 measurements; no Lorentzian fit enters any area on this page')
        axes=fig.subplots(2,2);fig.subplots_adjust(left=.09,right=.96,bottom=.19,top=.82,hspace=.48,wspace=.31)
        ax=axes[0,0];g=grouped[keys[0]];T,y=g[:,:2].T;tx=np.linspace(0,160,200)
        ax.errorbar(T,y,yerr=g[:,2],fmt='o',color=BLUE,capsize=3,label='Julie: run mean +/- population SD')
        ax.plot(tx,tx*julie_fit['affine_slope_per_mK']+julie_fit['affine_intercept'],color=RED,
                label=f"Affine fit: R$^2$={julie_fit['affine_R_squared']:.3f}")
        ax.plot(tx,tx*julie_fit['through_origin_slope_per_mK'],'--',color='.5',label='Fit through (0,0)')
        ax.set(xlim=(0,160),ylim=(0,1.9),xlabel='Julie assigned temperature (mK)',ylabel='Integrated area (pW)',
               title=r"Julie's $\int(\sqrt{P}-\sqrt{P_{min}})^2 df$")
        ax.legend(fontsize=7);ax.grid(alpha=.18)
        ax=axes[0,1]
        for key,color,label in [(keys[1],ORANGE,'Power minus minimum; same 1D band'),
                                 (keys[2],GREEN,'Power minus sideband; same 1D band'),
                                 (keys[3],BLUE,'Existing broad-window signed integral')]:
            g=grouped[key];ax.errorbar(g[:,0],g[:,1],yerr=g[:,2],fmt='o-',color=color,ms=3,capsize=2,label=label)
        ax.set(xlim=(0,160),ylim=(0,33),xlabel='Julie assigned temperature (mK)',ylabel='Integrated area (pW)',
               title='Changing the subtraction changes the trend')
        ax.legend(fontsize=6.8);ax.grid(alpha=.18)
        ax=axes[1,0]
        for key,color,label in [(keys[0],BLUE,'Julie amplitude subtraction, no CB'),
                                 (keys[3],GREEN,'Existing power subtraction, no CB'),
                                 (keys[4],RED,'Existing power area / CB slope squared')]:
            g=grouped[key];scale=g[np.argmin(abs(g[:,0]-100)),1]
            ax.plot(g[:,0],g[:,1]/scale,'o-',color=color,ms=4,label=label)
        ax.set(xlim=(0,160),ylim=(0,2.1),xlabel='Julie assigned temperature (mK)',ylabel='Relative area (100 mK = 1)',
               title='CB correction reverses the selected-run trend')
        ax.legend(fontsize=6.8);ax.grid(alpha=.18)
        ax=axes[1,1]
        representative=[next(r for r in rows if r['Julie_T_mK']==T) for T in sorted({r['Julie_T_mK'] for r in rows})]
        labels=set()
        for r in representative:
            for model in r['CB_slope_model_spread']:
                if not model.get('valid'):continue
                primary=model['degree']==3 and 'cubic_100.' in model['model']
                color=BLUE if model['degree']==3 else ORANGE
                label='Cubic local derivatives' if model['degree']==3 else 'Linear local derivatives'
                ax.plot(r['Julie_T_mK'],abs(model['slope_S_per_V'])*1e3,'o' if model['degree']==3 else 's',
                        color=color,ms=4,mfc='white',alpha=.7,label=label if label not in labels else None)
                labels.add(label)
        ax.plot([r['Julie_T_mK'] for r in representative],[abs(r['CB_slope_S_per_V'])*1e3 for r in representative],
                'k.-',lw=1,label='Existing primary derivative')
        ax.set(xlim=(0,160),ylim=(0,4.5),xlabel='Julie assigned temperature (mK)',ylabel=r'$|dG/dV_g|$ (mS/V)',
               title='Local CB derivative is method-dependent')
        ax.legend(fontsize=6.8);ax.grid(alpha=.18)
        prose(fig,.125,'The 1D spectra are exactly the cropped means of the same saved 2D maps (238 of 327 bins). Missing time steps or a different averaging source do not explain the disagreement.',size=9)
        prose(fig,.078,'Julie bars are population SD across repeats, as in her code. Blue/green/red relative curves on the lower left are normalized only for this comparison. The 150 mK primary CB slope fails the existing 3-sigma criterion.',size=8.5)
        save(pdf,fig,1)

        fig=page('The selected heating branch and the broader dataset',
                 'Julie uses 22 runs at 35.7-150 mK; the memo includes 68 maps, including 48 in the same recorded acquisition protocol')
        axes=fig.subplots(2,2);fig.subplots_adjust(left=.09,right=.96,bottom=.20,top=.82,hspace=.48,wspace=.31)
        ax=axes[0,0]
        for selected_flag,color,label in [(False,'.65','Other same-protocol runs'),(True,BLUE,"Julie's selected runs")]:
            rr=[r for r in all_protocol if r['selected_by_Julie']==selected_flag]
            ax.scatter([r['T_mK'] for r in rr],[r['existing_direct_area_pW'] for r in rr],s=20,color=color,label=label)
        ax.set(xlim=(0,215),ylim=(0,31),xlabel='Recorded MC point temperature (mK)',ylabel='Existing direct integral (pW)',title='Same subtraction: extra records change the picture')
        ax.annotate('175 mK signal drop',(175,2.2),xytext=(103,6),fontsize=8,arrowprops={'arrowstyle':'->','lw':.8})
        ax.legend(fontsize=7);ax.grid(alpha=.18)
        ax=axes[0,1]
        for selected_flag,color,label in [(False,'.65','Other same-protocol runs'),(True,BLUE,"Julie's selected runs")]:
            rr=[r for r in all_protocol if r['selected_by_Julie']==selected_flag]
            ax.scatter([r['T_mK'] for r in rr],[r['Julie_amplitude_min_area_pW'] for r in rr],s=20,color=color,label=label)
        ax.set(xlim=(0,215),ylim=(0,2.9),xlabel='Recorded MC point temperature (mK)',ylabel='Amplitude-subtracted integral (pW)',title="Julie's subtraction also sees the 175/200 mK drop")
        ax.legend(fontsize=7);ax.grid(alpha=.18)
        ax=axes[1,0]
        families=[(35.6766,[1262,1264,1266],BLUE),(149.994,[1338,1340,1342,1344],RED),
                  (174.979,[1348,1350,1352,1354],ORANGE),(199.989,[1361,1363,1365,1367],GREEN)]
        for T,ids,color in families:
            spectra_mean=[]
            for rid in ids:
                q=np.load(DATA/f'spectra/{rid}/partner.npz');spectra_mean.append(q['avg_avg_psd_nodrive'])
            ax.plot(q['avg_avg_psd_nodrive_f']*1e-6,np.mean(spectra_mean,axis=0)*1e15,color=color,label=f'{T:.1f} mK')
        ax.set(xlim=(166.377,166.410),xlabel='Saved frequency (MHz)',ylabel='Raw mean spectral density (fW/Hz)',title='The raw 175 mK noise floor also falls abruptly')
        ax.ticklabel_format(axis='x',useOffset=False);ax.legend(fontsize=7);ax.grid(alpha=.18)
        ax=axes[1,1]
        for selected_flag,color,label in [(False,'.65','Other same-protocol runs'),(True,BLUE,"Julie's selected runs")]:
            rr=[r for r in all_protocol if r['selected_by_Julie']==selected_flag]
            ax.scatter([r['T_mK'] for r in rr],[r['gate_V'] for r in rr],s=20,color=color,label=label)
        ax.set(xlim=(0,215),xlabel='Recorded MC point temperature (mK)',ylabel='Spectrum gate ch06 (V)',title='200 mK and later cold runs change gate position')
        ax.ticklabel_format(axis='y',useOffset=False);ax.legend(fontsize=7);ax.grid(alpha=.18)
        prose(fig,.13,'At 175 mK the mean direct area is about ten times smaller than at 150 mK and the raw floor drops from about 10.8 to 3.6 fW/Hz. This is already present in the saved spectra; the nominal settings do not establish its cause.',size=9)
        prose(fig,.079,'At 200 mK the gate moves by about 5.6 mV, and later cold runs deliberately sample other gate positions. The 50 mK run 1301 (map 1300) is also absent from Julie\'s list. Its origin and the high-temperature changes need experimental context.',size=8.5)
        save(pdf,fig,2)

        fig=page('Numerical audit and interpretation',
                 'Reproduced from saved data; no change to either original method or any spectrum selection')
        cells=[]
        for i,g in enumerate(grouped[keys[0]]):
            representative_row=representative[i]
            cells.append([f'{g[0]:.2f}',str(int(g[3])),f'{g[1]:.3f}',f'{grouped[keys[3]][i,1]:.2f}',
                          f'{grouped[keys[4]][i,1]:.0f}' if np.isfinite(grouped[keys[4]][i,1]) else 'unresolved',
                          f"{abs(representative_row['CB_slope_S_per_V'])*1e3:.3f}"])
        ax=fig.add_axes([.065,.60,.89,.225]);ax.axis('off')
        table=ax.table(cellText=cells,colLabels=['T (mK)','Runs','Julie area (pW)','Power area (pW)','CB area (nW*)','|s| (mS/V)'],
                       cellLoc='center',loc='center',colWidths=[.13,.08,.20,.20,.22,.17])
        table.auto_set_font_size(False);table.set_fontsize(9);table.scale(1,1.6)
        for (i,j),cell in table.get_celld().items():
            cell.set_edgecolor('#d6dde1')
            if i==0:cell.set_facecolor(INK);cell.get_text().set_color('white')
            elif i%2==0:cell.set_facecolor('#f1f5f7')
        y=.55
        y=prose(fig,y,'1. Different estimators. Julie uses B=min(P) per averaged run, then A_amp=integral[(sqrt(P)-sqrt(B))^2]df over the saved 1D band. The memo uses a signed integral of P-B_side over an independently located broad interval. For P=B+delta, Julie\'s residual equals delta^2/(sqrt(B+delta)+sqrt(B))^2: weak wings are suppressed nonlinearly. This is a different observable, not a constant area conversion.')-.015
        y=prose(fig,y,f"2. Quantified trend. On the identical 22 runs, Julie's group means give A_amp={julie_fit['affine_intercept']:.3f}+{julie_fit['affine_slope_per_mK']:.5f}T pW, R^2={julie_fit['affine_R_squared']:.3f}. The origin-fit slope is {julie_fit['through_origin_slope_per_mK']:.5f} pW/mK, reproducing the notebook's 1.027e-11 W/K. The existing power integral gives {fits[keys[3]]['affine_intercept']:.2f}+{fits[keys[3]]['affine_slope_per_mK']:.5f}T pW. Neither the affine fit nor a gain calibrated from its slope independently establishes equipartition.")-.015
        y=prose(fig,y,'3. CB calibration. Julie does not divide by a Coulomb-peak slope. The existing primary derivative increases from 1.25 to 2.75 mS/V between 36 and 125 mK, so its square suppresses the warmer areas by a factor of about 4.8 relative to the cold group. At 125 mK, wider/linear windows give roughly 1.7-1.8 mS/V instead. All 22 runs fail at least one existing strict CB check; CB MC snapshots often lag by one temperature step. An exact plate log is needed to distinguish cached readings from real temperature changes.')-.015
        y=prose(fig,y,f"4. Concrete notebook issues. The current displacement-calibration cell hardcodes f0=121 MHz although these spectra are near 166.393 MHz. For the same assumed mass this overstates inferred displacement variance by {report['x_squared_overstatement_from_frequency_alone']:.2f}x. Its gain is fitted by imposing equipartition, so agreement is conditional. The 100 mK label is 100.380 rather than the recorded 100.038 mK (small). Older area-axis labels say pW/Hz; the frequency integral has units pW.",size=8.8)-.015
        y=prose(fig,y,'5. What remains physical. Square-root subtraction reproduces Julie\'s result, but the saved scalar spectra cannot identify a unique coherent cross term or its phase. Related acquisition code averages FFT magnitudes and squares them; its exact historical implementation and magnitude statistics must be checked before choosing a physical background model. The current Kerr-fit output also sits at beta/Gamma=-2.5 for every group, the imposed bound; it is not an independent confirmation of the thermal calibration.',size=8.8)
        fig.text(.065,.061,'* CB area units: nW Vg^2/S^2. Sources: Julie notebook cells 0/1/4; March integrals, CB calibrations and protocol audit.',fontsize=8)
        save(pdf,fig,3)
    print(json.dumps({'pdf':str(OUT/(STEM+'.pdf')),'runs_reproduced':len(rows),'groups':6,
                      'Julie_origin_slope_W_K':julie_fit['through_origin_slope_per_mK']*1e-9,
                      'Julie_affine_R_squared':julie_fit['affine_R_squared'],
                      'original_files_modified':False},indent=2))


if __name__=='__main__':main()
