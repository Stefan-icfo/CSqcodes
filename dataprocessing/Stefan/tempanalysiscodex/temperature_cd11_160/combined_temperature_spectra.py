"""Compact CB-scaled fitted spectra matching the excluded-temperature memo.

Read cached spectral fits only; refit the page-3 temperature trend through zero.
No spectral refitting, spectral data selection changes, or database access.
"""
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

BASE=Path(__file__).resolve().parent
WORKSPACE=next(p for p in BASE.parents if (p/'dataprocessing').is_dir() and (p/'output').is_dir())
OUT=WORKSPACE/'output/pdf/temp analysis 160M'
STEM='CD11_D7_C1_160MHz_page4_CB_scaled_Lorentzians_without_53p5mK_and_180mK'
STEPS=np.array([53.5,60,70,80,90,100,120,140,160,180.])
COLORS={60:'#768695',70:'#526c7b',80:'#2466a4',90:'#158f91',100:'#53913a',
        120:'#c38413',140:'#cf4f3c',160:'#7d489a'}
plt.rcParams.update({'font.size':10,'axes.titlesize':11,'axes.labelsize':10,
                     'axes.spines.top':False,'axes.spines.right':False,
                     'pdf.fonttype':42,'figure.facecolor':'white'})


def read(path):return json.loads(path.read_text(encoding='utf-8'))


def header(fig,title,subtitle):
    fig.text(.065,.955,title,fontsize=18,weight='bold',color='#173c55',va='top')
    fig.text(.065,.910,subtitle,fontsize=9.5,va='top')


def main():
    analysis=read(BASE/'spectra/analysis_summary.json')
    scaling=read(BASE/'scaling_audit/without_53p5mK_and_180mK/scaling_audit.json')
    excluded=set(scaling['user_requested_excluded_run_ids'])
    primary_ids={r['run_id'] for r in scaling['primary_records']}
    provisional_ids={r['run_id'] for r in scaling['provisional_records']}
    rows=[r for r in analysis if r.get('usable_mode') and r['run_id'] not in excluded]
    assert len(primary_ids)==13 and len(rows)==18
    x=np.arange(-1500.,1500.01,.5)
    curves={};metadata=[]
    for r in rows:
        rid=r['run_id']
        with np.load(BASE/f'spectra/{rid}/thermal_fits.npz') as q:
            A=q['signed_slice_area_W'].copy()
            gamma=q['independent_widths_Hz'].copy()
        assert len(A)==r['undriven_frames'] and len(gamma)==len(A)
        assert np.all(gamma>0) and np.all(np.isfinite(A))
        inverse=r['CB_scaled_area_W_V2_S2']/r['primary_area_W']
        assert inverse>0
        # Centre every independently trained slice template at zero. Its full
        # analytic area is the signed primary slice area, with no renormalization.
        template=gamma[:,None]/(np.pi*(x[None,:]**2+gamma[:,None]**2))
        curve=np.mean((A*inverse*1e9)[:,None]*template,axis=0)
        C=float(np.mean(A)*inverse*1e9)
        np.testing.assert_allclose(C,r['CB_scaled_area_W_V2_S2']*1e9,rtol=1e-12)
        finite_expected=float(np.mean(A*inverse*1e9*2/np.pi*np.arctan(x[-1]/gamma)))
        np.testing.assert_allclose(np.trapz(curve,x),finite_expected,rtol=1e-7,atol=1e-12)
        curves[rid]=curve
        step=float(STEPS[np.argmin(abs(STEPS-r['T_mean_mK']))])
        status=('temperature-fit input' if rid in primary_ids else
                'provisional CB' if rid in provisional_ids else
                'one-frame partial' if r['partial'] else 'undriven-only acquisition')
        metadata.append({'run_id':rid,'spectrum_number':r['spectrum_number'],
                         'T_mean_mK':r['T_mean_mK'],'temperature_step_mK':step,
                         'undriven_frames':len(A),'negative_signed_slices_retained':int(sum(A<0)),
                         'full_curve_area_nW_V2_S2':C,'CB_inverse_slope_squared_V2_S2':inverse,
                         'status':status,'primary_fit_input':rid in primary_ids})
    means={};groups=[]
    for g in scaling['primary_groups']:
        ids=g['run_ids'];step=g['temperature_step_mK']
        assert set(ids)<=primary_ids
        mean=np.mean([curves[rid] for rid in ids],axis=0)
        C=np.mean([next(r['full_curve_area_nW_V2_S2'] for r in metadata if r['run_id']==rid) for rid in ids])
        np.testing.assert_allclose(C,g['C_mean_nW_V2_S2'],rtol=1e-12)
        means[step]=mean
        groups.append({**g,'full_curve_area_matches_original_group':True})

    OUT.mkdir(parents=True,exist_ok=True)
    destination=OUT/(STEM+'.pdf')
    with PdfPages(destination,metadata={'Title':'CB-scaled Lorentzians used in page 4 temperature comparison'}) as pdf:
        fig=plt.figure(figsize=(11.69,8.27))
        header(fig,'CB-scaled Lorentzian spectra behind page 4',
               '13 temperature-fit inputs | six temperature steps | excluded 53.5 mK and 180 mK remain excluded')
        ax=fig.add_axes([.09,.235,.58,.59])
        spectrum_artists={};area_artists={}
        for g in groups:
            step=g['temperature_step_mK'];color=COLORS[step]
            first_line=len(ax.lines)
            for rid in g['run_ids']:ax.plot(x,curves[rid],color=color,lw=.7,alpha=.22)
            ax.plot(x,means[step],color=color,lw=2.1,
                    label=f"{step:g} mK  (n={g['run_count']})")
            spectrum_artists[step]=list(ax.lines)[first_line:]
        ax.set(xlim=(-700,700),ylim=(0,None),xlabel='Frequency relative to fitted resonance (Hz)',
               ylabel=r'CB-scaled fitted PSD (nW Vg$^2$/S$^2$/Hz)',
               title='Thick: temperature averages; faint: individual runs')
        ax.grid(alpha=.18);ax.legend(fontsize=9,loc='upper left')
        ar=fig.add_axes([.755,.30,.21,.45])
        byid={r['run_id']:r for r in scaling['primary_records']}
        for g in groups:
            step=g['temperature_step_mK'];color=COLORS[step]
            area_artists[step]=[]
            for rid in g['run_ids']:
                r=byid[rid]
                area_artists[step].extend(ar.plot(r['T_mK'],r['C_nW_V2_S2'],'o',mfc='none',mec=color,ms=4,alpha=.6))
            area_artists[step].append(ar.errorbar(g['T_mean_mK'],g['C_mean_nW_V2_S2'],
                        yerr=g['C_run_SEM'] or 0,fmt='o',color=color,ms=6,capsize=3))
        # The page-4 line is an 80-mK-anchored guide, not a newly fitted curve.
        rr=[r for r in scaling['primary_records'] if 77<r['T_mK']<83]
        k=float(np.median([r['C_nW_V2_S2']/r['T_mK'] for r in rr]))
        tx=np.linspace(0,175,200)
        temperature_guide,=ar.plot(tx,k*tx,'--',color='.55',lw=1,label='Page-4 T guide')
        ar.set(xlim=(0,175),ylim=(0,None),xlabel='MC temperature (mK)',
               ylabel=r'Full fitted area $C_G$ (nW Vg$^2$/S$^2$)',title='Areas of the same curves')
        ar.grid(alpha=.18);ar.legend(fontsize=7,loc='upper left')
        fig.text(.09,.153,r'$\overline{S}_{G,T}(\nu)=\frac{1}{N_T}\sum_{r\in T}\frac{1}{s_{G,r}^{2}}\left\langle\frac{A_{rj}\gamma_{rj}}{\pi(\nu^2+\gamma_{rj}^2)}\right\rangle_j,\quad s_G=|dG/dV_g|$',fontsize=13)
        fig.text(.065,.095,'Saved fitted mechanical components only; background omitted. Each run uses all undriven slices, including signed amplitudes.',fontsize=9)
        fig.text(.065,.069,'CB scaling is applied before equal-run averaging at each temperature. Neither peak height nor area is normalized to unity.',fontsize=9)
        fig.text(.065,.043,'Full analytic areas exactly reproduce the existing temperature-group means. The displayed frequency interval contains only part of the Lorentzian tails.',fontsize=8.5)
        fig.text(.955,.022,'1',ha='right',fontsize=9)
        overlay_fig=fig;overlay_axes=ax
        pdf.savefig(fig);fig.savefig(OUT/(STEM+'_overlay.png'),dpi=180);plt.close(fig)

        fig=plt.figure(figsize=(11.69,8.27))
        header(fig,'All retained page-4 spectra, separated by temperature',
               'Solid: temperature-fit inputs | dashed: additional page-4 context | every curve carries its run_id')
        gs=fig.add_gridspec(2,4,left=.075,right=.98,bottom=.20,top=.835,wspace=.33,hspace=.48)
        steps=sorted({r['temperature_step_mK'] for r in metadata})
        ymax=max(float(c.max()) for c in curves.values())*1.12
        for i,step in enumerate(steps):
            ax=fig.add_subplot(gs[i//4,i%4])
            same=[r for r in metadata if r['temperature_step_mK']==step]
            for j,r in enumerate(same):
                primary=r['primary_fit_input'];rid=r['run_id']
                color=plt.cm.tab10(j%10)
                label=f"{rid}"+('' if primary else ' [provisional]' if r['status']=='provisional CB' else ' [partial]' if r['status']=='one-frame partial' else ' [off only]')
                ax.plot(x,curves[rid],color=color,ls='-' if primary else '--',
                        lw=1.2 if primary else 1.,alpha=.85,label=label)
            if step in means:
                ax.plot(x,means[step],color='black',lw=1.8,alpha=.65,label='Fit-input mean')
            ax.set(title=f'{step:g} mK',xlim=(-600,600),ylim=(0,ymax),xlabel='Relative frequency (Hz)')
            if i%4==0:ax.set_ylabel(r'Scaled fitted PSD (nW Vg$^2$/S$^2$/Hz)')
            ax.grid(alpha=.15);ax.tick_params(labelsize=8);ax.legend(fontsize=6.4,loc='upper left')
        fig.text(.065,.125,'All 18 usable, retained spectra drawn on original page 4 appear here. Only the 13 solid-curve runs enter the primary temperature fit.',fontsize=9)
        fig.text(.065,.095,'The 60/70 mK calibrations are provisional. At 140 mK, runs 2057 (partial), 2060 and 2069 (off only) remain context, as in the original memo.',fontsize=8.7)
        fig.text(.065,.065,'No curves are peak-normalized. Centring uses the stored independently learned slice centres; the original physical-frequency convention is retained.',fontsize=8.7)
        fig.text(.955,.022,'2',ha='right',fontsize=9)
        pdf.savefig(fig);fig.savefig(OUT/(STEM+'_per_temperature.png'),dpi=180);plt.close(fig)

        # Retain the saved spectral curves, but fit the temperature trend only
        # to the four displayed group means, with equal weight and zero intercept.
        hidden_steps=sorted(means)[:2]
        for step in hidden_steps:
            for artist in spectrum_artists[step]:artist.remove()
        for artists in area_artists.values():
            for artist in artists:artist.remove()
        overlay_axes.legend(fontsize=9,loc='upper left')
        retained_groups=[g for g in groups if g['temperature_step_mK'] not in hidden_steps]
        fit_T=np.array([g['T_mean_mK'] for g in retained_groups],dtype=float)
        fit_C=np.array([g['C_mean_nW_V2_S2'] for g in retained_groups],dtype=float)
        fit_slope=float(np.dot(fit_T,fit_C)/np.dot(fit_T,fit_T))
        temperature_guide.set_ydata(fit_slope*tx)
        temperature_guide.set_color('#224f70')
        temperature_guide.set_linewidth(1.5)
        temperature_guide.set_label('Proportional-T fit to retained groups')
        ar.errorbar(fit_T,fit_C,
                    yerr=[g['C_run_SEM'] or 0 for g in retained_groups],
                    fmt='o',color='#224f70',ms=6,capsize=3,
                    label='Retained group means')
        overlay_axes.set_position([.09,.235,.53,.59])
        ar.set_position([.705,.30,.26,.45])
        ar.set(xlabel='Measured MC temperature (mK)',ylim=(0,5.1))
        ar.legend(fontsize=6.5,loc='upper left')
        overlay_fig.texts[0].set_text('CB-scaled Lorentzian spectra: 100-160 mK')
        overlay_fig.texts[1].set_text('Third-page view | 80 and 90 mK omitted | same saved curves, CB scaling and temperature averages')
        overlay_fig.texts[-2].set_text(f'Dashed line: least-squares fit through (0,0) to the four temperature means, equally weighted; k = {fit_slope:.5f} nW Vg^2/S^2/mK.')
        overlay_fig.texts[-1].set_text('3')
        pdf.savefig(overlay_fig)
        overlay_fig.savefig(OUT/(STEM+'_overlay_without_80mK_and_90mK.png'),dpi=180)
        plt.close(overlay_fig)

    np.savez_compressed(OUT/(STEM+'_curves.npz'),frequency_offset_Hz=x,
                        run_ids=np.array([r['run_id'] for r in metadata]),
                        run_curves_nW_V2_S2_Hz=np.array([curves[r['run_id']] for r in metadata]),
                        primary_temperature_steps_mK=np.array(sorted(means)),
                        temperature_means_nW_V2_S2_Hz=np.array([means[t] for t in sorted(means)]))
    report={'source_memo':'CD11_D7_C1_160MHz_temperature_CB_drive_ringdown_without_53p5mK_and_180mK.pdf',
            'source_page':4,'excluded_run_ids':sorted(excluded),'page4_records':metadata,
            'primary_temperature_groups':groups,'primary_spectra':len(primary_ids),
            'all_page4_records':len(rows),'full_area_identity_checked':True,
            'finite_window_integral_checked':True,'all_saved_signed_slice_amplitudes_retained':True,
            'new_fit_performed':True,'new_spectral_fit_performed':False,'database_opened':False,
            'third_page_display_omitted_temperature_steps_mK':hidden_steps,
            'third_page_display_retained_temperature_steps_mK':[t for t in sorted(means) if t not in hidden_steps],
            'third_page_temperature_fit':{'model':'C_G = k*T; intercept fixed at zero',
                'weighting':'equal weight per retained temperature-group mean',
                'T_mean_mK':fit_T.tolist(),'C_mean_nW_V2_S2':fit_C.tolist(),
                'slope_nW_V2_S2_per_mK':fit_slope,'intercept_nW_V2_S2':0.0},
            'averaging_rule':'Mean all signed fitted slice components within each run; divide by that run CB slope squared; equal-run average within each original temperature group.'}
    (OUT/(STEM+'_provenance.json')).write_text(json.dumps(report,indent=2),encoding='utf-8')
    print(json.dumps({'pdf':str(destination),'pages':3,'primary_spectra':len(primary_ids),
                      'temperature_steps_mK':sorted(means),'all_page4_spectra':len(rows)},indent=2))


if __name__=='__main__':main()
