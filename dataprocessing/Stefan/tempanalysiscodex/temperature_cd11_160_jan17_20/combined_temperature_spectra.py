"""Append area-preserving averaged spectra to the <=140 mK, origin-view memo.

Uses only cached signed slice amplitudes, widths, and measured CB derivatives.
Original memo pages and embedded raw matrices are copied without recompression.
"""
import hashlib
import importlib.util
import json
from pathlib import Path
import re

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

BASE=Path(__file__).resolve().parent
WORKSPACE=next(p for p in BASE.parents if (p/'dataprocessing').is_dir() and (p/'output').is_dir())
OUT=WORKSPACE/'output/pdf/temp analysis 160M 17-20 Jan2025'
TEMP=WORKSPACE/'tmp/pdfs/jan17_20_averaged_lorentzians'
MEMO='CD11_D7_C1_160MHz_second_temperature_series_up_to_140mK_origin'
STEM=MEMO+'_averaged_Lorentzians'
COLORS={60:'#4994bf',80:'#2466a4',100:'#53913a',120:'#c38413',140:'#cf4f3c'}
BLUE='#224f70';GOLD='#b78b27'
REF=re.compile(rb'(\d+)\s+0\s+R\b')
plt.rcParams.update({'font.size':10,'axes.titlesize':11,'axes.labelsize':10,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'pdf.fonttype':42,'figure.facecolor':'white'})


def read(path):return json.loads(path.read_text(encoding='utf-8'))


def header(fig,title,subtitle):
    fig.text(.065,.955,title,fontsize=18,weight='bold',color='#173c55',va='top')
    fig.text(.065,.91,subtitle,fontsize=9.5,va='top')


def split_stream(body):
    match=re.search(rb'\bstream\r?\n',body)
    return (body,b'') if match is None else (body[:match.end()],body[match.end():])


def pdf_tools():
    spec=importlib.util.spec_from_file_location('cached_pdf_audit',
                    BASE.parent/'temperature_cd11_mar21_24_v3/audit_pdf_embedding.py')
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def append_preserving_original(source,addition,destination,audit):
    original=source.read_bytes();old=audit.parse_objects(original)
    old_pages=audit.page_order(old)
    parents=[oid for oid,body in old.items() if re.search(rb'/Type /Pages\b',split_stream(body)[0])]
    assert len(parents)==1,'Expected flat original Matplotlib page tree'
    parent=parents[0]
    new=audit.parse_objects(addition.read_bytes());new_pages=audit.page_order(new)
    for page in new_pages:
        new[page]=re.sub(rb'/Parent\s+\d+\s+0\s+R',b'/Parent ORIGINAL_PARENT',new[page])
    reachable=set();pending=list(new_pages)
    while pending:
        oid=pending.pop()
        if oid in reachable:continue
        reachable.add(oid)
        dictionary,_=split_stream(new[oid])
        pending.extend(int(m[1]) for m in REF.finditer(dictionary))
    relocation={oid:max(old)+i+1 for i,oid in enumerate(sorted(reachable))}
    result=dict(old)
    for oid in sorted(reachable):
        dictionary,payload=split_stream(new[oid])
        dictionary=REF.sub(lambda m:f'{relocation[int(m[1])]} 0 R'.encode('ascii'),dictionary)
        dictionary=dictionary.replace(b'/Parent ORIGINAL_PARENT',f'/Parent {parent} 0 R'.encode('ascii'))
        result[relocation[oid]]=dictionary+payload
    pages=old_pages+[relocation[oid] for oid in new_pages]
    kids=b' '.join(f'{oid} 0 R'.encode('ascii') for oid in pages)
    body=re.sub(rb'/Kids\s*\[.*?\]',b'/Kids [ '+kids+b' ]',old[parent],flags=re.S)
    result[parent]=re.sub(rb'/Count\s+\d+',f'/Count {len(pages)}'.encode('ascii'),body)
    trailer=original[original.rfind(b'trailer'):]
    root=re.search(rb'/Root\s+(\d+)\s+0\s+R',trailer)[1]
    info=re.search(rb'/Info\s+(\d+)\s+0\s+R',trailer)
    blob=bytearray(original[:original.index(b'\n')+1]+b'%\xac\xdc\xab\xba\n')
    offsets={}
    for oid,body in sorted(result.items()):
        offsets[oid]=len(blob)
        blob.extend(f'{oid} 0 obj\n'.encode('ascii')+body+b'\nendobj\n')
    xref=len(blob);size=max(result)+1
    blob.extend(f'xref\n0 {size}\n0000000000 65535 f \n'.encode('ascii'))
    for oid in range(1,size):
        blob.extend((f'{offsets[oid]:010d} 00000 n \n' if oid in offsets else '0000000000 00000 f \n').encode('ascii'))
    info_text=b'' if info is None else b' /Info '+info[1]+b' 0 R'
    blob.extend(b'trailer\n<< /Size '+str(size).encode('ascii')+b' /Root '+root+b' 0 R'+info_text+
                b' >>\nstartxref\n'+str(xref).encode('ascii')+b'\n%%EOF\n')
    checked=audit.parse_objects(bytes(blob))
    assert audit.page_order(checked)==pages
    assert all(checked[oid]==body for oid,body in old.items() if oid!=parent)
    staging=TEMP/'completed_memo.pdf';staging.write_bytes(blob)
    staging.replace(destination)
    return {'original_pages':len(old_pages),'added_pages':len(new_pages),
            'total_pages':len(pages),'original_page_objects_and_resources_byte_identical':True,
            'sha256':hashlib.sha256(blob).hexdigest()}


def main():
    OUT.mkdir(parents=True,exist_ok=True);TEMP.mkdir(parents=True,exist_ok=True)
    tools=pdf_tools()
    original_memo=OUT/(MEMO+'.pdf')
    destination=OUT/(MEMO+'_with_averaged_Lorentzians.pdf')
    source=TEMP/(MEMO+'_before_spectral_append.pdf')
    if not source.exists():source.write_bytes(original_memo.read_bytes())
    original_page_count=len(tools.page_order(tools.parse_objects(source.read_bytes())))
    audit=read(BASE/'temperature/scaling_up_to_140mK/scaling_audit.json')
    analysis={r['run_id']:r for r in read(BASE/'spectra/analysis_summary.json')}
    primary={r['run_id']:r for r in audit['primary_records']}
    groups=audit['primary_groups'];assert len(primary)==32 and len(groups)==5
    x=np.arange(-2000.,2000.01,.5)
    curves={};means={};provenance=[]
    for rid,record in primary.items():
        row=analysis[rid]
        with np.load(BASE/f'spectra/{rid}/thermal_fits.npz') as q:
            areas=q['signed_slice_area_W'].copy();widths=q['independent_widths_Hz'].copy()
        assert len(areas)==row['undriven_frames'] and len(widths)==len(areas)
        assert np.all(np.isfinite(areas)) and np.all(widths>0)
        inverse=row['CB_scaled_area_W_V2_S2']/row['primary_area_W_savedaxis']
        weights=areas*inverse*1e9
        curve=np.zeros_like(x)
        for start in range(0,len(areas),100):
            gamma=widths[start:start+100,None]
            curve+=np.sum(weights[start:start+100,None]*gamma/(np.pi*(x[None,:]**2+gamma**2)),axis=0)
        curve/=len(areas)
        area=float(weights.mean())
        np.testing.assert_allclose(area,record['C_nW_V2_S2'],rtol=1e-12)
        fraction_integral=float(np.mean(weights*2/np.pi*np.arctan(x[-1]/widths)))
        np.testing.assert_allclose(np.trapz(curve,x),fraction_integral,rtol=1e-7,atol=1e-12)
        curves[rid]=curve
        provenance.append({'run_id':rid,'spectrum_number':record['spectrum_number'],
                           'frames':len(areas),'negative_signed_slices_retained':int(np.sum(areas<0)),
                           'full_curve_area_nW_V2_S2':area,'CB_inverse_slope_squared_V2_S2':inverse})
    for g in groups:
        step=g['temperature_group_mK'];ids=g['run_ids']
        means[step]=np.mean([curves[rid] for rid in ids],axis=0)
        np.testing.assert_allclose(np.mean([primary[rid]['C_nW_V2_S2'] for rid in ids]),
                                   g['C_mean_nW_V2_S2'],rtol=1e-12)
    T=np.array([g['T_mean_mK'] for g in groups]);C=np.array([g['C_mean_nW_V2_S2'] for g in groups])
    se=np.array([g['C_group_SEM'] for g in groups])
    slope=audit['primary_fits']['proportional_T']['parameters']['slope_per_mK']
    np.testing.assert_allclose(slope,np.dot(T,C)/np.dot(T,T),rtol=1e-12)
    long=audit['sensitivity_scenarios'][-1]
    addition=OUT/(STEM+'.pdf')
    with PdfPages(addition,metadata={'Title':'Second temperature series: CB-scaled averaged Lorentzians, up to 140 mK'}) as pdf:
        fig=plt.figure(figsize=(11.69,8.27))
        header(fig,'Second series: CB-scaled averaged Lorentzian spectra',
               '17-20 January 2025 | 32 eligible runs | five temperature groups | same inputs as the origin-fit comparison')
        ax=fig.add_axes([.09,.255,.53,.57])
        for g in groups:
            step=g['temperature_group_mK'];color=COLORS[step]
            for rid in g['run_ids']:ax.plot(x,curves[rid],color=color,lw=.6,alpha=.16)
            ax.plot(x,means[step],color=color,lw=2.1,label=f"{g['T_mean_mK']:.1f} mK (n={g['run_count']})")
        ax.set(xlim=(-700,700),ylim=(0,None),xlabel='Frequency relative to fitted resonance (saved Hz)',
               ylabel=r'CB-scaled fitted PSD (nW Vg$^2$/S$^2$/saved Hz)',
               title='Thick: temperature averages; faint: individual runs')
        ax.grid(alpha=.18);ax.legend(fontsize=9,loc='upper left')
        ar=fig.add_axes([.705,.30,.26,.45])
        ar.errorbar(T,C,yerr=se,fmt='o',color=BLUE,capsize=3,label='All eligible group means')
        for g in long['groups']:
            ar.errorbar(g['T_mean_mK'],g['C_mean_nW_V2_S2'],yerr=g['C_group_SEM'],
                        fmt='s',mfc='white',color=GOLD,capsize=2,ms=4)
        tx=np.linspace(0,155,200)
        ar.plot(tx,tx*slope,'--',color=BLUE,label='Proportional-T fit to all groups')
        ar.plot(tx,tx*long['fits']['proportional_T']['parameters']['slope_per_mK'],
                '--',color=GOLD,label='Proportional-T fit to long maps')
        ar.set(xlim=(0,155),ylim=(0,2.7),xlabel='Measured MC temperature (mK)',
               ylabel=r'Full fitted area $C_G$ (nW Vg$^2$/S$^2$)',title='Areas of the same curves')
        ar.grid(alpha=.18);ar.legend(fontsize=6.1,loc='upper left')
        fig.text(.09,.175,r'$\overline{S}_{G,T}(\nu)=\frac{1}{N_T}\sum_{r\in T}\frac{1}{s_{G,r}^{2}}\left\langle\frac{A_{rj}\gamma_{rj}}{\pi(\nu^2+\gamma_{rj}^2)}\right\rangle_j,\quad s_G=|dG/dV_g|$',fontsize=13)
        fig.text(.065,.115,'Saved fitted mechanical components; quadratic background omitted. Every signed held-out slice area is retained, including negatives.',fontsize=9)
        fig.text(.065,.089,'CB scaling precedes equal-run averaging within each temperature. Full analytic areas reproduce the existing group means exactly.',fontsize=9)
        fig.text(.065,.063,'Blue bars: original group SEM. Both fits pass through (0,0). Gold: existing long-map subset. No new spectral fits or area normalization.',fontsize=8.7)
        fig.text(.065,.037,'Frequency uses the second-series saved axis; its physical conversion remains unresolved. Displayed tails do not contain the full analytic area.',fontsize=8.5)
        fig.text(.955,.022,str(original_page_count+1),ha='right',fontsize=9)
        pdf.savefig(fig);fig.savefig(OUT/(STEM+'_overlay.png'),dpi=180);plt.close(fig)

        fig=plt.figure(figsize=(11.69,8.27))
        header(fig,'Second series: averaged spectra and contributing run_ids',
               'All 32 primary temperature-fit inputs | coloured curves: individual runs | black: equal-run temperature average')
        gs=fig.add_gridspec(2,3,left=.09,right=.96,bottom=.19,top=.83,hspace=.43,wspace=.30)
        ymax=max(float(c.max()) for c in curves.values())*1.08
        for i,g in enumerate(groups):
            ax=fig.add_subplot(gs[i//3,i%3]);step=g['temperature_group_mK']
            for j,rid in enumerate(g['run_ids']):
                ax.plot(x,curves[rid],color=plt.cm.tab10(j%10),lw=.8,alpha=.60,label=str(rid))
            ax.plot(x,means[step],color='black',lw=1.8,label='Group mean')
            ax.set(xlim=(-700,700),ylim=(0,ymax),xlabel='Relative frequency (saved Hz)',
                   title=f"{g['T_mean_mK']:.1f} mK (n={g['run_count']})")
            if i%3==0:ax.set_ylabel(r'Scaled fitted PSD (nW Vg$^2$/S$^2$/saved Hz)')
            ax.grid(alpha=.18);ax.tick_params(labelsize=8)
            ax.legend(fontsize=6,loc='upper left',ncol=1)
        notes=fig.add_subplot(gs[1,2]);notes.axis('off')
        notes.text(0,1,'Construction and checks',fontsize=11,weight='bold',va='top')
        notes.text(0,.83,'Each signed slice Lorentzian is centred\nat zero using its independently learned\nwidth. Its full fitted area is retained.\n\nDivide by that run\'s measured CB slope\nsquared, then average runs equally.\n\nNo peak-height or area normalization.\nNo new spectral fits or quality cuts.',fontsize=9,va='top',linespacing=1.5)
        fig.text(.065,.115,'The legend numbers are run_ids. All saved undriven slices from these runs contribute; review records remain in the original memo atlas.',fontsize=9)
        fig.text(.065,.083,'The lowest group is the measured 61-66 mK cooling tail, shown at its actual mean temperature; the rounded nominal step is 60 mK.',fontsize=9)
        fig.text(.065,.051,'All panels share one vertical scale. Spectral areas and CB corrections are unchanged; this is a visualization of the cached fit components.',fontsize=9)
        fig.text(.955,.022,str(original_page_count+2),ha='right',fontsize=9)
        pdf.savefig(fig);fig.savefig(OUT/(STEM+'_per_temperature.png'),dpi=180);plt.close(fig)
    preservation=append_preserving_original(source,addition,destination,tools)
    np.savez_compressed(OUT/(STEM+'_curves.npz'),frequency_offset_saved_Hz=x,
                        run_ids=np.array(list(curves)),run_curves_nW_V2_S2_saved_Hz=np.array(list(curves.values())),
                        temperature_steps_mK=np.array(list(means)),temperature_means_nW_V2_S2_saved_Hz=np.array(list(means.values())))
    report={'pdf':str(destination),'standalone_spectra_pdf':str(addition),**preservation,
            'original_pdf_backup':str(source),'primary_runs':provenance,'temperature_groups':groups,
            'all_signed_slices_retained':True,'full_analytic_area_identity_checked':True,
            'finite_window_integral_checked':True,'spectral_fits_or_calibration_changed':False,
            'database_opened':False,'frequency_axis':'saved Hz; physical conversion unresolved'}
    (OUT/(STEM+'_provenance.json')).write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k not in ('primary_runs','temperature_groups')},indent=2))


if __name__=='__main__':main()
