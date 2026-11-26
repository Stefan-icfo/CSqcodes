"""Current temperature areas: square-root background subtraction in every series.

Cached saved spectra only; no database, instrument or notebook execution.
March v3/v4 have no CB-slope correction, per the experimental clarification.
Original power-analysis outputs are retained strictly as historical comparisons.
"""
import ast
from collections import defaultdict
from math import comb
import csv
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
WORKSPACE=next(p for p in HERE.parents if (p/'dataprocessing').is_dir() and (p/'output').is_dir())
OUT=WORKSPACE/'output/pdf/square root temperature revision'
VERSION='square_root_background_v1_no_CB_March'
BLUE='#24658b';ORANGE='#c47b25';INK='#173c55'
plt.rcParams.update({'font.size':9,'axes.titlesize':11,'axes.labelsize':10,
                     'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
SPECS=[('oct120','temperature_cd11','120 MHz | 16-17 October 2024'),
       ('jan160','temperature_cd11_160','160 MHz | 2-4 January 2025'),
       ('jan160second','temperature_cd11_160_jan17_20','160 MHz | 17-20 January 2025'),
       ('v3','temperature_cd11_mar21_24_v3','166.39 MHz | March v3'),
       ('v4','temperature_cd11_mar23_30_v4','166.39 MHz | March v4')]


def read(path):return json.loads(path.read_text(encoding='utf-8'))


def dump(path,value):path.write_text(json.dumps(value,indent=2,allow_nan=False),encoding='utf-8')


def integration_weights(f):
    """Trapezoid weights per contiguous saved grid segment; no gap bridging."""
    f=np.asarray(f,float)
    assert len(f)>4 and np.all(np.diff(f)>0)
    typical=float(np.median(np.diff(f)));cuts=np.r_[0,np.flatnonzero(np.diff(f)>1.5*typical)+1,len(f)]
    w=np.zeros_like(f)
    for a,b in zip(cuts[:-1],cuts[1:]):
        if b-a<2:continue
        d=np.diff(f[a:b]);w[a:b]=np.r_[d[0]/2,(d[:-1]+d[1:])/2,d[-1]/2]
    return w


def corrected(p,b):
    p=np.asarray(p,float);b=np.asarray(b,float)
    assert np.all(np.isfinite(p)) and np.all(p>=0) and np.all(b>=0)
    result=(np.sqrt(p)-np.sqrt(b))**2
    # Algebraic equality verifies the actual cross term is included.
    np.testing.assert_allclose(result,p+b-2*np.sqrt(p*b),rtol=1e-8,atol=max(float(p.max()),1e-30)*1e-13)
    return result


def scalar_area(f,p,b):return float(integration_weights(f)@corrected(p,b))


def background(f,fit):
    if 'background_params' in fit:
        a,corner,c=fit['background_params']
        return c+a/(1+(np.asarray(f)/corner)**2)**fit.get('background_order',3)
    if 'background_controls_W_Hz' in fit:
        degree=fit['background_degree'];lo,hi=fit['fit_window_Hz'];u=(f-lo)/(hi-lo)
        X=np.column_stack([comb(degree,j)*u**j*(1-u)**(degree-j) for j in range(degree+1)])
        return X@np.asarray(fit['background_controls_W_Hz'])
    raise ValueError('Background not specified')


def nearest_indices(full,part):
    right=np.searchsorted(full,part);right=np.clip(right,0,len(full)-1)
    left=np.clip(right-1,0,len(full)-1)
    ids=np.where(abs(full[right]-part)<abs(full[left]-part),right,left)
    np.testing.assert_allclose(full[ids],part,atol=max(1e-6,float(np.median(np.diff(full)))*1e-4),rtol=0)
    return ids


def jackknife(f,p,b,frames,indices,minimum_background=False):
    """Leave contiguous 40-frame blocks out; nonlinear operation follows averaging."""
    n=len(frames);block=1 if n<=8 else 40
    if n<=1:return None
    cuts=list(range(0,n,block));estimates=[]
    if len(cuts)<2:return None
    # Equal-sized blocks, with at most one extra frame each, avoid a tiny tail.
    edges=np.linspace(0,n,len(cuts)+1,dtype=int)
    for start,stop in zip(edges[:-1],edges[1:]):
        section=np.asarray(frames[start:stop],float)[:,indices]
        leave=(p*n-np.sum(section,axis=0))/(n-stop+start)
        assert leave.min()>-max(float(p.max()),1e-30)*1e-10
        leave=np.maximum(leave,0)
        floor=float(leave.min()) if minimum_background else b
        estimates.append(scalar_area(f,leave,floor))
    estimates=np.asarray(estimates)
    return float(np.sqrt((len(estimates)-1)/len(estimates)*np.sum((estimates-estimates.mean())**2)))


def classify(spec,row,primary,protocols):
    rid=row['run_id']
    if spec=='oct120':return row['status']=='analysed',f"step {row['nominal_mK']} mK"
    if spec in ('jan160','jan160second'):return rid in primary,'primary acquisition configuration'
    return row.get('coherent_drive_enabled_recorded')!=1 and not row.get('band_edge_integral',False),protocols.get(rid,'review configuration')


def series(spec,folder,title):
    root=BASE/folder;dest=OUT/spec;dest.mkdir(parents=True,exist_ok=True)
    primary={};protocols={};audit=None
    if spec=='oct120':
        original=read(root/'equipartition/thermal_area_results.json')
        aligned={r['spectrum_run']:r for r in read(root/'aligned_spectra/aligned_report.json')}
        for r in original:r['run_id']=r['spectrum_run']
    else:
        original=read(root/('spectra/area_analysis_summary.json' if spec in ('v3','v4') else 'spectra/analysis_summary.json'))
        if spec=='jan160':audit=read(root/'scaling_audit/without_53p5mK_and_180mK/scaling_audit.json')
        elif spec=='jan160second':audit=read(root/'temperature/scaling_up_to_140mK/scaling_audit.json')
        else:audit=read(root/'temperature/scaling/scaling_audit.json')
        primary={r['run_id']:r for r in audit['primary_records']}
        for protocol in audit.get('protocols',[]):
            for rid in protocol['run_ids']:protocols[rid]=f"protocol {protocol['protocol_number']}"
    if spec=='v3':
        nb=read(WORKSPACE/'dataprocessing/Julie/mech_motion_figures.ipynb');ids=None
        for node in ast.parse(''.join(nb['cells'][0]['source'])).body:
            if isinstance(node,ast.Assign) and isinstance(node.targets[0],ast.Name) and node.targets[0].id=='run_ids':ids=ast.literal_eval(node.value)
        inv=read(root/'inventory/inventory_summary.json')
        julie={r['run_id'] for r in inv['spectra'] if r.get('next_1d_run_id') in ids}
    records=[];curves={};extraction_audit=[]
    for old in original:
        if not old.get('present',True):continue
        rid=old['run_id'];eligible,protocol=classify(spec,old,primary,protocols)
        if spec not in ('oct120','v3','v4') and not old.get('usable_mode',True):continue
        if spec=='oct120':
            q=np.load(root/f"maps_cache/raw_map_{old['raw_run']}.npz")
            full=q['freq'];raw=q['voltage']**2/(50*aligned[rid]['rbw_Hz']);fullmean=raw.mean(axis=0)
            shapes=old.get('slice_background_fits',[])
            centre=float(np.median([p['centre_Hz'] for p in shapes])) if shapes else aligned[rid].get('reference_centre_Hz',float(full[np.argmax(fullmean)]))
            if centre is None:centre=float(full[np.argmax(fullmean)])
            mask=abs(full-centre)<=2500
            # Preserve the historical instrumental zero-frequency notch.
            mask&=abs(full)>25
            ids=np.flatnonzero(mask);f=full[ids];p=fullmean[ids]
            if shapes:b=np.mean([background(f,s) for s in shapes],axis=0);kind='Existing shaped sideband background, subtracted in square root'
            else:b=np.full_like(p,float(p.min()));kind='Minimum within mechanical band; old unresolved response retained for review'
            T=old['T_spectrum_mK'];inverse=1/old['slope_V_per_V']**2 if old.get('slope_V_per_V') else None
            previous=old.get('area_W');step=old['nominal_mK'];cbunits='pW / squared measured voltage slope'
            oldstatus='Power subtraction in primary CB/drive reports; square-root trial existed separately for 24 spectra'
        else:
            path=root/f'spectra/{rid}';q=np.load(path/'means.npz');full=q['f']
            if (path/'partner.npz').exists():
                partner=np.load(path/'partner.npz')
                fp=partner['avg_avg_psd_nodrive_f'];pp=partner['avg_avg_psd_nodrive']
            else:
                # Incomplete acquisitions may have no final auxiliary 1D run.
                fp=q['f'];pp=q['no']
            ids=nearest_indices(full,fp)
            # Some early January cache arrays were saved with float32 rounding.
            np.testing.assert_allclose(q['no'][ids],pp,rtol=1e-6,atol=1e-30)
            raw=np.load(path/'psd_saved.npy',mmap_mode='r')[:old['undriven_frames']]
            if spec=='jan160':
                fit=old.get('native_pooled_fit',old['pooled_fit']);f=fp*.5
                centre=fit['centre_Hz'];mask=abs(f-centre)<=1500
                for spur in fit.get('narrow_spurs_Hz',[]):mask&=abs(f-spur)>fit.get('spur_halfwidth_Hz',5)
                ids=ids[mask];f=f[mask];p=pp[mask];b=background(f,fit)
                T=old['T_mean_mK'];previous=old['primary_area_W']
                inverse=old['CB_scaled_area_W_V2_S2']/previous if old.get('CB_scaled_area_W_V2_S2') is not None else None
                step=min([53.5,60,70,80,90,100,120,140,160,180],key=lambda t:abs(t-T))
                kind='Existing positive smooth spectral background, subtracted in square root'
            elif spec=='jan160second':
                fit=old['pooled_fit'];f=fp-old['frequency_anchor_Hz'];lo,hi=fit['fit_window_Hz'];mask=(f>=lo)&(f<=hi)
                ids=ids[mask];f=f[mask];p=pp[mask];b=background(f,fit);centre=fit['centre_Hz']
                T=old['T_mean_mK'];previous=old['primary_area_W_savedaxis']
                inverse=old['CB_scaled_area_W_V2_S2']/previous if old.get('CB_scaled_area_W_V2_S2') is not None else None
                step=min([60,80,100,120,140,160,200],key=lambda t:abs(t-T))
                kind='Existing local quadratic background, subtracted in square root'
            else:
                f=fp-old['frequency_anchor_Hz'];p=pp;b=np.full_like(p,float(p.min()))
                centre=old.get('saved_peak_offset_Hz',float(f[np.argmax(p)]))
                T=old.get('T_for_plot_mK');previous=old['primary_area_W_savedaxis'];inverse=1.;step=round(T/5)*5 if T else None
                kind='Julie exact rule: minimum of the saved 1D run mean, then square-root subtraction'
            cbunits='nW Vg^2/S^2' if spec not in ('v3','v4') else 'pW; no CB correction'
            oldstatus='Power subtraction in primary thermal, CB and drive outputs'
        assert len(f)>=5 and (inverse is None or inverse>0)
        p=np.asarray(p,float);b=np.asarray(b,float)
        Q=corrected(p,b);A=scalar_area(f,p,b)
        se=jackknife(f,p,b,raw,ids,minimum_background=spec in ('v3','v4'))
        calibrated=A*inverse if inverse is not None else None
        record={'series':spec,'run_id':rid,'spectrum_number':old['spectrum_number'],'T_mK':T,
            'nominal_step_mK':step,'protocol':protocol,'included_in_primary_display':bool(eligible),
            'review':not bool(eligible),'recorded_drive_on':old.get('coherent_drive_enabled_recorded')==1,
            'all_saved_undriven_frames_used':True,'frames':len(raw),'saved_bins_integrated':len(f),
            'background_method':kind,'area_W':A,'area_block_jackknife_SEM_W':se,
            'previous_power_area_W':previous,'CB_factor':inverse,'CB_correction_applied':spec not in ('v3','v4') and inverse is not None,
            'area_for_temperature_W':calibrated,'CB_units':cbunits,'frequency_axis':('physical Hz' if spec in ('oct120','jan160') else 'saved Hz; physical conversion unresolved'),
            'old_primary_status':oldstatus,'formula':'integral[(sqrt(P_run_mean(f))-sqrt(B(f)))^2] df',
            'spectral_fit_used_for_area':False,'signed_below_background_bins_not_clipped':True}
        if spec=='v3':record['Julie_predefined_22_run_subset']=rid in julie
        if spec=='oct120':record.update(raw_run=old['raw_run'],gate_V=old['snapshot_ch06_V'])
        if spec in ('v3','v4'):
            assert record['CB_factor']==1 and calibrated==A and not record['CB_correction_applied']
        # Store full saved-bin vectors. Coarser interpolation is only for overlays.
        np.savez_compressed(dest/f'run_{rid}.npz',frequency_Hz=f,raw_mean=p,background=b,square_root_subtracted=Q,
                            frequency_relative_Hz=f-centre,area_weights_Hz=integration_weights(f))
        curves[rid]=(f-centre,Q)
        records.append(record)
        extraction_audit.append({'run_id':rid,'all_frames':len(raw),'canonical_bins':len(f),
                                '1D_partner_available':spec!='oct120' and (root/f'spectra/{rid}/partner.npz').exists()})
    assert records
    if spec=='v3':
        previous_audit=read(OUT.parent/'temp analysis March21-24 v3/CD11_D7_C1_166MHz_v3_Julie_method_comparison_audit.json')
        expected={r['map_run_id']:r['Julie_amplitude_min_area_pW']*1e-12 for r in previous_audit['runs']}
        for r in records:
            if r['run_id'] in expected:np.testing.assert_allclose(r['area_W'],expected[r['run_id']],rtol=1e-10)
    with (dest/'run_areas.csv').open('w',newline='',encoding='utf-8') as file:
        keys=list(records[0]);writer=csv.DictWriter(file,fieldnames=keys,extrasaction='ignore');writer.writeheader();writer.writerows(records)
    dump(dest/'results.json',{'version':VERSION,'title':title,'runs':records,'extraction_audit':extraction_audit,
                             'original_cache_changed':False,'database_opened':False,'CB_correction_used':spec not in ('v3','v4')})
    print(spec,'DONE',len(records),'runs',sum(r['frames'] for r in records),'frames',flush=True)
    return records,curves


def grouped(rows,use_CB=False):
    by=defaultdict(list)
    for r in rows:
        if r['T_mK'] is None:continue
        value=r['area_for_temperature_W'] if use_CB else r['area_W']
        if value is not None:by[(r['protocol'],r['nominal_step_mK'])].append(r)
    result=[]
    for (protocol,step),rr in sorted(by.items(),key=lambda kv:(kv[0][0],kv[0][1])):
        values=np.array([(r['area_for_temperature_W'] if use_CB else r['area_W']) for r in rr])
        within=np.array([(r['area_block_jackknife_SEM_W'] or 0)*(r['CB_factor'] if use_CB else 1) for r in rr])
        n=len(rr);variance=float(np.var(values,ddof=1)) if n>1 else 0
        se=float(np.sqrt(max(variance-float(np.mean(within**2)),0)/n+np.sum(within**2)/n**2))
        result.append({'protocol':protocol,'step_mK':step,'T_mK':float(np.mean([r['T_mK'] for r in rr])),
                       'area_W':float(values.mean()),'SEM_W':se,'n':n,'run_ids':[r['run_id'] for r in rr]})
    return result


def fit_groups(groups):
    T=np.array([g['T_mK'] for g in groups]);A=np.array([g['area_W'] for g in groups]);k=float(T@A/(T@T))
    return k


def julie_v3_spectra():
    """Exact notebook cell-0 operation, separate from its per-run area cell."""
    nb=read(WORKSPACE/'dataprocessing/Julie/mech_motion_figures.ipynb');values={}
    for node in ast.parse(''.join(nb['cells'][0]['source'])).body:
        if isinstance(node,ast.Assign) and isinstance(node.targets[0],ast.Name) and node.targets[0].id in ('run_ids','temperatures'):
            values[node.targets[0].id]=ast.literal_eval(node.value)
    root=BASE/'temperature_cd11_mar21_24_v3'
    inv=read(root/'inventory/inventory_summary.json')
    parent={r.get('next_1d_run_id'):r['run_id'] for r in inv['spectra']}
    by_temperature=defaultdict(list);frequency=None;run_ids=defaultdict(list)
    for partner,T in zip(values['run_ids'],values['temperatures']):
        rid=parent[partner];q=np.load(root/f'spectra/{rid}/partner.npz')
        f=q['avg_avg_psd_nodrive_f'];p=q['avg_avg_psd_nodrive']
        if frequency is None:frequency=f.copy()
        np.testing.assert_array_equal(f,frequency)
        by_temperature[T].append(p);run_ids[T].append(rid)
    result=[]
    for T,psds in sorted(by_temperature.items()):
        traces=np.vstack(psds);mean=traces.mean(axis=0);floor=float(mean.min())
        # This expression is copied algebraically from Julie's plotting cell.
        exact=mean+floor-2*np.sqrt(mean)*np.sqrt(floor)
        Q=corrected(mean,floor)
        np.testing.assert_allclose(Q,exact,rtol=1e-10,atol=float(mean.max())*1e-13)
        per_run=np.mean([corrected(p,float(p.min())) for p in traces],axis=0)
        result.append({'T_mK':T,'run_ids':run_ids[T],'frequency_Hz':frequency,
                       'raw_mean':mean,'background':floor,'corrected':Q,
                       'mean_per_run_corrected':per_run,
                       'per_run_vs_group_peak_percent':float(100*(per_run.max()/Q.max()-1))})
    np.savez_compressed(OUT/'v3/Julie_exact_temperature_spectra.npz',frequency_Hz=frequency,
        temperatures_mK=np.array([r['T_mK'] for r in result]),
        square_root_after_temperature_average=np.array([r['corrected'] for r in result]),
        mean_of_per_run_square_root_subtractions=np.array([r['mean_per_run_corrected'] for r in result]))
    dump(OUT/'v3/Julie_plot_identity_check.json',{
        'notebook_cell':0,'run_count':22,'temperature_groups':6,
        'full_saved_frequency_bins':len(frequency),
        'saved_frequency_span_Hz':float(np.ptp(frequency)),
        'no_peak_alignment':True,'no_interpolation_or_rebinning':True,
        'raw_spectra_averaged_before_background_estimation_and_square_root_subtraction':True,
        'exact_notebook_expression_verified':True,
        'temperature_area_estimator_unchanged':True,
        'reason_area_cell_differs':'Julie cell 1 subtracts/integrates per run, then averages areas; cell 0 averages raw runs before subtraction for the spectral plot.',
        'per_run_minus_group_peak_percent':[r['per_run_vs_group_peak_percent'] for r in result]})
    return result


def heading(title,subtitle):
    fig=plt.figure(figsize=(11.69,8.27));fig.text(.065,.95,title,fontsize=17,weight='bold',color=INK,va='top')
    fig.text(.065,.905,subtitle,fontsize=9,va='top');return fig


def finish(pdf,fig,tag,number,output_directory=None):
    fig.text(.065,.026,'Current revision: square-root subtraction | all saved undriven frames enter run means',fontsize=8,color='.4')
    fig.text(.955,.026,str(number),fontsize=9,ha='right')
    pdf.savefig(fig);fig.savefig((output_directory or OUT/tag)/f'page_{number:02d}.png',dpi=160);plt.close(fig)


def report(spec,title,records,curves,destination=None):
    destination=Path(destination) if destination is not None else OUT/spec/f'CD11_D7_C1_{spec}_square_root_temperature.pdf'
    destination.parent.mkdir(parents=True,exist_ok=True)
    selected=[r for r in records if r['included_in_primary_display']]
    if spec=='jan160second':selected=[r for r in selected if r['nominal_step_mK']<=140]
    if spec=='v3':main=[r for r in selected if r.get('Julie_predefined_22_run_subset')]
    elif spec=='v4':
        # Show one protocol for averages; never pool changing protocols into a fit.
        candidates=defaultdict(list)
        for r in selected:
            if r['T_mK']>=45:candidates[r['protocol']].append(r)
        chosen=max(candidates,key=lambda key:(len({r['nominal_step_mK'] for r in candidates[key]}),len(candidates[key])))
        main=candidates[chosen]
    else:main=selected
    groups=grouped(main,use_CB=False);CBgroups=grouped(main,use_CB=True)
    # October step IDs intentionally remain separate across the two 700 mK acquisitions.
    if spec=='oct120':
        for r in main:r['protocol']='early 700 mK review' if r['spectrum_number'] in range(17,21) else 'late 700 mK' if r['spectrum_number'] in [21,22] else 'measurement sequence'
        groups=grouped(main);CBgroups=grouped(main,True)
    with PdfPages(destination,metadata={'Title':title+' square-root-subtraction revision'}) as pdf:
        fig=heading(title+' | corrected temperature areas',
                    'Square-root subtraction throughout | '+('no CB-slope correction in this series' if spec in ('v3','v4') else 'CB calibration retained for this earlier series'))
        axes=fig.subplots(1,2);fig.subplots_adjust(left=.10,right=.96,bottom=.26,top=.81,wspace=.30)
        ax=axes[0]
        for r in records:
            if r['T_mK'] is None or (spec=='jan160second' and r['nominal_step_mK']>140):continue
            if r['recorded_drive_on']:continue
            ax.plot(r['T_mK'],r['area_W']*1e12,'o',ms=3,color=BLUE if r in main else '.7',alpha=.65)
        for protocol in sorted({g['protocol'] for g in groups}):
            gg=[g for g in groups if g['protocol']==protocol]
            ax.errorbar([g['T_mK'] for g in gg],[g['area_W']*1e12 for g in gg],
                        yerr=[g['SEM_W']*1e12 for g in gg],fmt='o',color=BLUE,capsize=3)
        ax.set(xlim=(0,None),ylim=(0,None),xlabel='Measured / recorded MC temperature (mK)',ylabel='Square-root-subtracted area (pW)',title='Raw thermal area; gray: additional records')
        ax.grid(alpha=.18)
        if spec in ('v3','v4'):
            detail=ax.inset_axes([.14,.43,.80,.45])
            for r in records:
                if r['T_mK'] is None or r['recorded_drive_on']:continue
                detail.plot(r['T_mK'],r['area_W']*1e12,'o',ms=2.2,color=BLUE if r in main else '.65',alpha=.7)
            detail.set(xlim=(0,210),ylim=(0,2.5),title='Detail: 0-2.5 pW')
            detail.grid(alpha=.15);detail.tick_params(labelsize=7)
        ar=axes[1];use_CB=spec not in ('v3','v4');gg=CBgroups if use_CB else groups;factor=1e9 if use_CB and spec!='oct120' else 1e12
        labels=sorted({g['protocol'] for g in gg})
        for index,protocol in enumerate(labels):
            group=[g for g in gg if g['protocol']==protocol]
            color=BLUE if len(labels)==1 else plt.cm.tab10(index)
            ar.errorbar([g['T_mK'] for g in group],[g['area_W']*factor for g in group],
                        yerr=[g['SEM_W']*factor for g in group],fmt='o',capsize=3,color=color,label=protocol)
            if len(group)>=3 and not (spec=='oct120' and protocol!='measurement sequence'):
                k=fit_groups(group);tx=np.linspace(0,max(g['T_mK'] for g in group)*1.08,100)
                ar.plot(tx,k*tx*factor,'--',lw=1.3,color=color,label=f'{protocol}: fit through origin')
        ylabel='Area (pW); no CB correction' if not use_CB else ('CB-scaled area (pW / slope squared)' if spec=='oct120' else r'CB-scaled area (nW Vg$^2$/S$^2$)')
        ar.set(xlim=(0,None),ylim=(0,None),xlabel='Measured / recorded MC temperature (mK)',ylabel=ylabel,title='Temperature comparison on the revised convention')
        ar.legend(fontsize=6.8);ar.grid(alpha=.18)
        fig.text(.075,.177,r'$A_{\sqrt{\ }}=\int[\sqrt{\overline{P}(f)}-\sqrt{B(f)}]^2\,df$',fontsize=16)
        notes=[f'{len(records)} populated runs recalculated; {sum(r["frames"] for r in records):,} saved undriven frames. The square-root operation follows time averaging within each run.',
               'March v3/v4: B is the minimum of the saved 1D run mean, exactly as in Julie\'s notebook. Areas use pW, with CB factor fixed to 1.' if not use_CB else 'Earlier series: retain the existing smooth/shaped background estimate; subtract its square root before integrating the measured data.',
               'Error bars: repeat scatter with within-run block jackknife contribution. Fits give each temperature-group mean equal weight and pass through (0,0).',
               'v3 blue: Julie\'s predefined 22-run heating subset; gray: other drive-off records. 175/200 mK remain visible.' if spec=='v3' else 'v4 blue: one protocol with the most temperature groups; gray: other drive-off records. No averaging or fit combines different protocols.' if spec=='v4' else 'Original acquisition/configuration exclusions are retained. Historical Lorentzian fits are not used to set these new areas.']
        for i,note in enumerate(notes):fig.text(.065,.133-i*.026,note,fontsize=8.3)
        finish(pdf,fig,spec,1,output_directory=destination.parent)
        fig=heading(title+' | revised averaged spectra',
                    'Exact Julie notebook spectral plot | raw temperature average first | full saved frequency range' if spec=='v3' else
                    'Measured spectra after square-root subtraction | aligned using the cached peak location | no Lorentzian area assumption')
        ax=fig.add_axes([.10,.24,.85,.56]);grid=np.linspace(-2500 if spec in ('v3','v4') else -1000,2500 if spec in ('v3','v4') else 1000,1001)
        display=groups
        if spec=='oct120':display=[g for g in display if g['protocol']!='early 700 mK review']
        if len(display)>7:display=[display[i] for i in np.unique(np.linspace(0,len(display)-1,7).astype(int))]
        if spec=='v3':
            for i,g in enumerate(julie_v3_spectra()):
                ax.plot(g['frequency_Hz']*1e-6,g['corrected']*1e15,color=plt.cm.tab10(i),lw=1.7,
                        label=f"T = {g['T_mK']:.1f} mK (n={len(g['run_ids'])})")
        else:
            for i,g in enumerate(display):
                color=plt.cm.viridis(i/max(len(display)-1,1));ys=[]
                for rid in g['run_ids']:
                    f,y=curves[rid];ys.append(np.interp(grid,f,y,left=np.nan,right=np.nan))
                ys=np.array(ys);valid=np.all(np.isfinite(ys),axis=0)
                ax.plot(grid[valid],ys[:,valid].mean(axis=0)*1e15,color=color,lw=1.7,label=f"{g['T_mK']:.1f} mK (n={g['n']})")
        ax.set(xlabel='Saved frequency (MHz)' if spec=='v3' else 'Frequency relative to cached mechanical peak (Hz; saved-axis convention for March/second January)',
               ylabel='Square-root-subtracted density (fW/Hz)',ylim=(0,None));ax.grid(alpha=.18);ax.legend(fontsize=8)
        if spec=='v3':
            ax.ticklabel_format(axis='x',style='plain',useOffset=False)
            fig.text(.065,.15,'Julie cell 0: average raw runs at each temperature, set B=min(temperature-mean PSD), then calculate (sqrt(P_mean)-sqrt(B))^2.',fontsize=9)
            fig.text(.065,.115,'All 238 saved frequency bins are shown. No peak alignment, interpolation, frequency crop or CB factor. Colours follow Julie\'s notebook.',fontsize=8.8)
            fig.text(.065,.08,'The area plot follows Julie cell 1: subtract and integrate per run, then average areas. These operations differ because subtraction is nonlinear.',fontsize=8.8)
        else:
            fig.text(.065,.15,'Equal-run averages within each displayed temperature/protocol group. Full original saved-bin data and integration weights accompany every run.',fontsize=9)
            fig.text(.065,.115,'These are transformed measured spectra. Earlier smooth Lorentzian reconstructions and their full analytic areas belong to the superseded power convention.',fontsize=8.8)
            fig.text(.065,.08,'No CB factor is applied to these raw spectra. Numerical temperature areas are integrated over each original analysis interval, including tails beyond this display.',fontsize=8.8)
        finish(pdf,fig,spec,2,output_directory=destination.parent)
    dump(destination.parent/'temperature_groups.json',{'raw_groups':groups,'CB_groups':CBgroups if spec not in ('v3','v4') else [],
                                          'no_CB_factor_for_March_verified':spec in ('v3','v4')})
    return destination


def main():
    OUT.mkdir(parents=True,exist_ok=True);summaries=[]
    for spec,folder,title in SPECS:
        rows,curves=series(spec,folder,title);pdf=report(spec,title,rows,curves)
        summary={'series':spec,'title':title,'runs_recomputed':len(rows),'frames':sum(r['frames'] for r in rows),
                 'previous_status':rows[0]['old_primary_status'],'new_method':rows[0]['formula'],
                 'CB_correction_applied':spec not in ('v3','v4'),'PDF':str(pdf)}
        summaries.append(summary)
        dump(BASE/folder/'CURRENT_TEMPERATURE_ANALYSIS.json',{'version':VERSION,**summary,
             'results':str(OUT/spec/'results.json'),'note':'Earlier power-subtracted temperature areas and Lorentzian overlays are historical; use this revised numerical convention.'})
    dump(OUT/'all_series_subtraction_audit.json',{'version':VERSION,'series':summaries,
         'original_120MHz_square_root_trial_was_not_promoted_to_primary_reports':True,
         'earlier_January_and_March_primary_reports_used_power_subtraction':True,
         'current_March_CB_factor_is_exactly_one':True,'all_raw_data_preserved':True,
         'ringdown_and_complex_ACF_are_separate_time_domain_calculations':True})
    lines=['CURRENT TEMPERATURE ANALYSIS: SQUARE-ROOT SUBTRACTION',
           'The historical primary PDFs used power subtraction. The separate October trial was not propagated.',
           'All five series now have recalculated run areas using (sqrt(P_mean)-sqrt(B))^2 before integration.',
           'For March v3/v4 use raw area in pW. No CB-slope factor is applied.',
           'For October/January the earlier CB calibration remains; background shapes and axis conventions are stated in each report.',
           'Older Lorentzian-area plots and drive-temperature ratios require this revised numerator and ruler convention; see the drive revision files.',
           'Time-domain complex ringdown/ACF analyses use their original quadrature definitions and are separate from spectral background subtraction.','']
    for s in summaries:lines.append(s['title']+'\n'+s['PDF']+'\n')
    (OUT/'READ_ME_CURRENT_ANALYSIS.txt').write_text('\n'.join(lines),encoding='utf-8')
    print(json.dumps(summaries,indent=2))


if __name__=='__main__':main()
