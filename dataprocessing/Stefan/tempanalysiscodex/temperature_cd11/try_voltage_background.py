"""Exploratory background subtraction; leaves the original analysis untouched.

Two deliberately specified alternatives to uncorrelated power subtraction:
1. Native-bin magnitude subtraction, squared, with a fitted residual floor.
2. Original-power fit to B + L + 2 sqrt(B L), i.e. fully constructive coherence.
Neither alternative measures the actual cross spectrum or phase.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_dilation, median_filter
from scipy.optimize import least_squares
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

import plot_temperature_scaled_areas as v
from analyze_equipartition import background, bins
from align_spectra import lorentzian

HERE = Path(__file__).resolve().parent
DEST = HERE / 'equipartition' / 'voltage_subtraction_trial'
PLOTS = v.OUT / 'voltage_subtraction_trial'
PDF = v.PDF.with_name('CD11_D7_C1_voltage_background_comparison.pdf')
REVIEW = {17, 18, 19, 20}
METHODS = ['magnitude', 'constructive']
NAMES = {'magnitude': 'Voltage-magnitude subtraction',
         'constructive': 'Explicit constructive cross-term fit'}


def fit_alternative(f, p, old, method):
    b = background(f, old['background_params'])
    assert np.min(p) >= 0 and np.min(b) >= 0
    target_native = (np.sqrt(p) - np.sqrt(b))**2
    x, y = bins(f, p)
    _, z = bins(f, target_native)
    _, bg = bins(f, b)
    c0, g0, a0 = (old[k] for k in
                  ['centre_Hz', 'gamma_HWHM_Hz', 'amplitude_W_Hz'])
    mask = (np.abs(x-c0) < max(1200, 4*g0)) & (np.abs(x) > 25)
    local = median_filter(y, 11)
    mask &= ~binary_dilation((y > 5*local) & (y > 5*np.median(y)), iterations=1)
    assert mask.sum() > 20
    scale = max(a0, 1e-17)
    original_line = lorentzian(x, a0, c0, g0, 0)
    weights = np.maximum((original_line + bg)/scale, .2)
    side = (np.abs(x-c0) > max(1200, 3*g0)) & (np.abs(x) > 25)
    side &= ~binary_dilation((y > 5*local) & (y > 5*np.median(y)), iterations=1)
    floor0 = float(np.median(z[side])) if side.any() else 0.
    bcentre = float(background(c0, old['background_params']))
    guess = max((np.sqrt(a0+bcentre)-np.sqrt(bcentre))**2/scale, 1e-5)
    xx, ww = x[mask], weights[mask]

    def residual(q):
        line = lorentzian(xx, q[0], q[1], q[2], 0)
        if method == 'magnitude':
            model = line + q[3]
            return (model-z[mask]/scale)/ww
        # Bin the entire forward model, since the square root is nonlinear.
        native = lorentzian(f, q[0]*scale, q[1], q[2], 0)
        _, predicted = bins(f, b+native+2*np.sqrt(b*native))
        return (predicted[mask]/scale-y[mask]/scale)/ww

    solutions = []
    for gamma in [g0, max(12., .5*g0)]:
        q0 = [guess, c0, gamma]
        lo, hi = [0, c0-400, 10], [100, c0+400, 1500]
        if method == 'magnitude':
            q0.append(floor0/scale)
            lo.append(0); hi.append(100)
        fit = least_squares(residual, q0, bounds=(lo, hi),
                            x_scale=[1, 100, 200]+([1] if method=='magnitude' else []),
                            max_nfev=600)
        solutions.append((float(np.sum(residual(fit.x)**2)), fit))
    sse, fit = min(solutions, key=lambda q: q[0])
    a, c, g = fit.x[:3]
    a *= scale
    floor = float(fit.x[3]*scale) if method=='magnitude' else 0.
    old_residual = (original_line[mask]+bg[mask]-y[mask])/scale/ww
    old_sse = float(np.sum(old_residual**2))
    flags = []
    if not fit.success: flags.append('solver did not converge')
    if g < 10.2 or g > 1498: flags.append('linewidth at bound')
    if abs(c-c0) > 398: flags.append('centre at bound')
    record = dict(time_index=old['time_index'], amplitude_W_Hz=float(a),
                  centre_Hz=float(c), gamma_HWHM_Hz=float(g),
                  area_W=float(np.pi*a*g), residual_floor_W_Hz=floor,
                  optimizer_success=bool(fit.success), flags=flags,
                  below_background_native_fraction=float(np.mean(p < b)),
                  fit_bin_count=int(mask.sum()), fit_sse=sse)
    if method=='constructive': record['power_fit_sse_ratio_to_original'] = sse/old_sse
    # Preserve all signed residuals for the explicit cross-term case.
    corrected = target_native-floor if method=='magnitude' else (
        p-b-2*np.sqrt(b*lorentzian(f,a,c,g,0)))
    return record, corrected


def compute():
    DEST.mkdir(exist_ok=True); PLOTS.mkdir(parents=True, exist_ok=True)
    aligned = {r['spectrum_run']:r for r in
               json.loads((HERE/'aligned_spectra'/'aligned_report.json').read_text())}
    results, curves = [], {}
    for r in v.valid:
        with np.load(HERE/'maps_cache'/f"raw_map_{r['raw_run']}.npz") as data:
            f, voltage = data['freq'], data['voltage']
        rbw = aligned[r['spectrum_run']]['rbw_Hz']
        p = voltage**2/(50*rbw)
        assert p.shape[0] == 8 and p.shape[1] == 32767
        df = float(np.median(np.diff(f)))
        # Same native spacing as the raw maps; this grid is only for display.
        rel = np.arange(-np.floor(2000/df), np.floor(2000/df)+1)*df
        rec = {k:r[k] for k in ['spectrum_number','spectrum_run','T_spectrum_mK',
               'nominal_mK','accepted_time_slices','slope_V_per_V','cb_age_hours']}
        rec['original_scaled_pW'] = r['scaled_pW']
        rec['methods'] = {}
        curves[r['spectrum_number']] = {'x':rel}
        for method in METHODS:
            fits, shifted, models = [], [], []
            for old in r['slice_background_fits']:
                fit, corrected = fit_alternative(f,p[old['time_index']],old,method)
                fits.append(fit)
                assert rel[0]+fit['centre_Hz'] >= f[0]
                assert rel[-1]+fit['centre_Hz'] <= f[-1]
                shifted.append(np.interp(rel+fit['centre_Hz'],f,corrected))
                models.append(lorentzian(rel,fit['amplitude_W_Hz'],0,
                                         fit['gamma_HWHM_Hz'],0))
            assert [s['time_index'] for s in fits] == [s['time_index'] for s in r['slice_background_fits']]
            areas = np.array([s['area_W'] for s in fits])
            c = float(areas.mean()/r['slope_V_per_V']**2/1e-12)
            rec['methods'][method] = dict(slice_fits=fits,area_W=float(areas.mean()),
                scaled_pW=c,scaled_sd_pW=float(areas.std(ddof=1)/r['slope_V_per_V']**2/1e-12),
                ratio_to_original=c/r['scaled_pW'],flagged_slices=sum(bool(s['flags']) for s in fits))
            curves[r['spectrum_number']][method] = dict(measured=np.mean(shifted,axis=0),
                mean=np.mean(models,axis=0),slices=np.array(models))
            assert np.isfinite(shifted).all()
            assert np.isclose(np.mean([np.pi*s['amplitude_W_Hz']*s['gamma_HWHM_Hz'] for s in fits]),
                              rec['methods'][method]['area_W'],rtol=1e-12)
        results.append(rec)
        print('FIT',r['spectrum_number'],'T',round(r['T_spectrum_mK'],2),
              'original',round(r['scaled_pW'],4),
              *[(m,round(rec['methods'][m]['scaled_pW'],4)) for m in METHODS],flush=True)
        payload = {'relative_freq_Hz':rel}
        for m in METHODS:
            payload.update({f'{m}_{k}':val for k,val in curves[r['spectrum_number']][m].items()})
        np.savez_compressed(DEST/f"curves_{r['spectrum_run']}.npz",**payload)
    assert len(results)==24 and sum(r['accepted_time_slices'] for r in results)==170
    (DEST/'results.json').write_text(json.dumps(results,indent=2))
    fields=['number','T_mK','slope','original_C_pW','magnitude_C_pW','constructive_C_pW',
            'magnitude_ratio','constructive_ratio','magnitude_flags','constructive_flags']
    with (DEST/'areas.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields); writer.writeheader()
        for r in results:
            writer.writerow(dict(number=r['spectrum_number'],T_mK=r['T_spectrum_mK'],
                slope=r['slope_V_per_V'],original_C_pW=r['original_scaled_pW'],
                **{f'{m}_C_pW':r['methods'][m]['scaled_pW'] for m in METHODS},
                **{f'{m}_ratio':r['methods'][m]['ratio_to_original'] for m in METHODS},
                **{f'{m}_flags':r['methods'][m]['flagged_slices'] for m in METHODS}))
    return results,curves


def footer(fig,page,lines):
    for i,line in enumerate(lines): fig.text(.075,.135-.027*i,line,fontsize=8.5)
    fig.text(.075,.024,'CD11_D7_C1 | 16-17 October 2024 | exploratory assumptions; original memo retained',fontsize=8,color='0.4')
    fig.text(.96,.024,str(page),fontsize=8,ha='right')


def scaling(results):
    fig,axes=plt.subplots(1,2,figsize=(13.5,8.5))
    fig.subplots_adjust(left=.075,right=.97,bottom=.23,top=.80,wspace=.26)
    v.header(fig,'Testing voltage subtraction and a constructive cross term',
             'Same 24 spectra, 170 accepted slices, sideband backgrounds and squared CB-slope correction as the original analysis.')
    for ax,method in zip(axes,METHODS):
        for r in results:
            d=r['methods'][method];color=v.COLORS[r['nominal_mK']];t=r['T_spectrum_mK']
            marker='D' if r['spectrum_number'] in REVIEW else ('s' if r['cb_age_hours']>6 else 'o')
            ax.plot(t,r['original_scaled_pW'],'o',ms=5,mfc='none',mec='0.7',alpha=.7)
            ax.errorbar(t,d['scaled_pW'],yerr=d['scaled_sd_pW'],fmt=marker,color=color,
                        mfc='none' if r['spectrum_number'] in REVIEW else color,
                        ms=5,lw=.8,capsize=2)
        anchor=np.mean([r['methods'][method]['scaled_pW']/r['T_spectrum_mK']
                        for r in results if r['spectrum_number'] in [9,10,11]])
        tt=np.linspace(0,750,250);ax.plot(tt,anchor*tt,'--',color='0.4',lw=1.2)
        ax.set_xlim(0,750);ax.set_ylim(bottom=0);ax.grid(alpha=.18)
        ax.set_xlabel('Measured MC temperature (mK)');ax.set_ylabel('CB-slope-scaled area C (pW)')
        ax.set_title(NAMES[method],fontsize=11)
        for nums,offset in [([12,13],(8,9)),([14],(8,12)),([15,16],(8,8)),
                            ([21,22],(-57,10)),([17,18,19,20],(-100,43))]:
            group=[r for r in results if r['spectrum_number'] in nums]
            label='#'+str(nums[0])+(('-'+str(nums[-1])) if len(nums)>1 else '')
            if nums[0]==17:label+=' (check notes)'
            ax.annotate(label,(np.mean([r['T_spectrum_mK'] for r in group]),
                        np.mean([r['methods'][method]['scaled_pW'] for r in group])),
                        xytext=offset,textcoords='offset points',fontsize=8)
        inset=ax.inset_axes([.08,.48,.47,.38])
        for r in results:
            if r['T_spectrum_mK']>130:continue
            inset.plot(r['T_spectrum_mK'],r['methods'][method]['scaled_pW'],'o',
                       ms=4,color=v.COLORS[r['nominal_mK']])
        tt=np.linspace(0,125,100);inset.plot(tt,anchor*tt,'--',color='0.4',lw=1)
        inset.set_xlim(0,125);inset.set_ylim(bottom=0);inset.grid(alpha=.15)
        inset.set_title('Low-temperature detail',fontsize=8);inset.tick_params(labelsize=8)
    footer(fig,1,[
        'Colored markers: trial areas; gray hollow circles: original power-subtracted areas. Bars: variation among slices (SD).',
        'Dashed lines: C proportional to T, anchored independently at #9-11 for each trial; these are guides, not fits.',
        '#17-20 remain here as a reminder to check notes, and stay excluded from the Lorentzian panels. #21-22 have an old CB calibration.'
    ])
    fig.savefig(PLOTS/'scaled_area_comparison.png',dpi=180)
    return fig


def diagnostics(results):
    fig=plt.figure(figsize=(13.5,8.5))
    v.header(fig,'How much the fitted areas change',
             'Arithmetic means within measurement steps; no spectra pooled across the two separate 700 mK acquisitions.')
    table=[];summary=[]
    for nums in v.STEPS:
        group=[r for r in results if r['spectrum_number'] in nums]
        if not group:continue
        a=np.mean([r['original_scaled_pW'] for r in group]);
        ma=np.mean([r['methods']['magnitude']['scaled_pW'] for r in group])
        co=np.mean([r['methods']['constructive']['scaled_pW'] for r in group])
        label=f"#{group[0]['spectrum_number']}-{group[-1]['spectrum_number']}"
        if nums[0]==17:label+=' (review)'
        t=float(np.mean([r['T_spectrum_mK'] for r in group]))
        table.append([label,f'{t:.2f}',f'{a:.3f}',f'{ma:.3f}',f'{co:.3f}',f'{ma/a:.3f}',f'{co/a:.3f}'])
        summary.append(dict(numbers=[r['spectrum_number'] for r in group],T_mK=t,
                       original_C_pW=float(a),magnitude_C_pW=float(ma),constructive_C_pW=float(co),
                       magnitude_ratio=float(ma/a),constructive_ratio=float(co/a)))
    ax=fig.add_axes([.075,.48,.885,.32]);ax.axis('off')
    tab=ax.table(cellText=table,colLabels=['Spectra','T (mK)','Original C\n(pW)',
        'Magnitude C\n(pW)','Cross-term C\n(pW)','Magnitude /\noriginal','Cross-term /\noriginal'],
        cellLoc='center',bbox=[0,0,1,1]);tab.auto_set_font_size(False);tab.set_fontsize(10)
    for (row,col),cell in tab.get_celld().items():
        cell.set_edgecolor('0.85')
        if row==0:cell.set_facecolor('#17344d');cell.set_text_props(color='white',weight='bold')
        elif row%2==0:cell.set_facecolor('#f1f5f8')
    fits=[s for r in results for s in r['methods']['constructive']['slice_fits']]
    ratios=np.array([s['power_fit_sse_ratio_to_original'] for s in fits])
    notes=[
        f'Original acceptance retained: 170 slices / 24 resolved spectra. #23-24 remain unresolved; no zero area assigned.',
        f'Constructive forward-model residual SSE / original: median {np.median(ratios):.2f}; '
        f'{np.sum(ratios>1)} of 170 slices have larger residuals with the constructive assumption.',
        'This residual comparison uses the same original-power data, fixed background, fit windows and weights.',
        'After referencing #9-11, constructive C/T is still 2.89 times higher at 400 mK and 2.70 times higher at 700 mK (#21-22).',
        'Magnitude subtraction includes a fitted constant residual floor to avoid integrating rectified off-resonance noise.',
        'The magnitude transformation and explicit cross-term fit need not coincide for noisy observations.',
        'Flag retained: #12, slice 8 reaches the allowed centre-shift boundary in the constructive fit; its area is tentative.',
    ]
    for i,line in enumerate(notes):fig.text(.075,.40-.038*i,line,fontsize=10)
    footer(fig,2,['The squared CB slope is unchanged. Its uncertainty and the 17.5-hour-old calibration for #21-22 remain.',
                  'Slice scatter is shown, not a confidence interval or a complete uncertainty budget.'])
    (DEST/'step_summary.json').write_text(json.dumps(dict(steps=summary,
        constructive_sse_median=float(np.median(ratios)),constructive_larger_sse_count=int(np.sum(ratios>1)),
        flagged_slices={m:sum(r['methods'][m]['flagged_slices'] for r in results) for m in METHODS}),indent=2))
    return fig


def overview(results,curves):
    fig,axes=plt.subplots(1,2,figsize=(13.5,8.5))
    fig.subplots_adjust(left=.075,right=.97,bottom=.23,top=.80,wspace=.25)
    v.header(fig,'Lorentzians after the trial background corrections',
             'Frequency aligned slice by slice; models divided by the squared CB slope; 20 retained spectra, 151 slices.')
    for nums in v.STEPS:
        group=[r for r in results if r['spectrum_number'] in nums and r['spectrum_number'] not in REVIEW]
        if not group:continue
        label=f"{np.mean([r['T_spectrum_mK'] for r in group]):.1f} mK | #{group[0]['spectrum_number']}-{group[-1]['spectrum_number']}"
        color=v.COLORS[group[0]['nominal_mK']]
        for ax,m in zip(axes,METHODS):
            models=[]
            for r in group:
                d=curves[r['spectrum_number']];x=d['x']/1000
                model=d[m]['mean']/r['slope_V_per_V']**2/1e-15;models.append(model)
                ax.plot(x,model,color=color,lw=.6,alpha=.2)
            ax.plot(x,np.mean(models,axis=0),color=color,lw=1.8,
                    ls='--' if group[0]['cb_age_hours']>6 else '-',label=label)
    for ax,m in zip(axes,METHODS):
        ax.set_title(NAMES[m]);ax.set_xlim(-2,2);ax.set_ylim(bottom=0);ax.grid(alpha=.18)
        ax.set_xlabel('Frequency relative to fitted centre (kHz)');ax.set_ylabel('Scaled mechanical PSD (fW/Hz)')
        ax.legend(fontsize=8,frameon=False)
    footer(fig,3,['Thick: means within measurement steps. Faint: individual spectrum means. No peak normalization.',
                  'Models exclude all fitted background and residual floor. Areas use the full integral pi H gamma.',
                  '#17-20 are excluded only from these Lorentzian panels. The later 700 mK repeat #21-22 is retained.'])
    fig.savefig(PLOTS/'lorentzian_comparison.png',dpi=180)
    return fig


def individual(chunk,curves,page):
    fig,axes=plt.subplots(2,3,figsize=(13.5,9))
    fig.subplots_adjust(left=.075,right=.97,bottom=.23,top=.82,hspace=.52,wspace=.3)
    v.header(fig,'Measured residuals and trial Lorentzians',
             'Gray: voltage-magnitude residual; blue: magnitude fit; orange: constructive cross-term fit; dotted black: original.')
    for ax,r in zip(axes.flat,chunk):
        d=curves[r['spectrum_number']];x=d['x']/1000;scale=r['slope_V_per_V']**2*1e-15
        data=d['magnitude']['measured']/scale
        ax.plot(x,data,color='0.6',lw=.35,alpha=.6,rasterized=True)
        for m,color in zip(METHODS,['#2878b5','#d57920']):
            ax.plot(x,d[m]['mean']/scale,color=color,lw=1.5)
        old=v.lookup[r['spectrum_number']]['slice_background_fits']
        original=np.mean([lorentzian(d['x'],s['amplitude_W_Hz'],0,s['gamma_HWHM_Hz'],0) for s in old],axis=0)
        ax.plot(x,original/scale,color='0.25',lw=1,ls=':')
        visible=np.abs(x)<=2
        ymax=max(np.max(original[visible]/scale)*1.1,np.quantile(data[visible],.99)*1.1)
        ymin=min(np.quantile(data[visible],.005)*1.1,-ymax*.025)
        ax.set_xlim(-2,2);ax.set_ylim(ymin,ymax);ax.grid(alpha=.16);ax.tick_params(labelsize=8)
        a,b=(r['methods'][m]['scaled_pW'] for m in METHODS)
        flag=' *' if any(r['methods'][m]['flagged_slices'] for m in METHODS) else ''
        ax.set_title(f"#{r['spectrum_number']}{flag} | {r['T_spectrum_mK']:.2f} mK | {r['accepted_time_slices']}/8 slices\n"
                     f"C: original {r['original_scaled_pW']:.3f}; magnitude {a:.3f}; cross {b:.3f} pW",fontsize=8.5)
        ax.set_xlabel('Relative frequency (kHz)',fontsize=9);ax.set_ylabel('Scaled PSD (fW/Hz)',fontsize=9)
    for ax in axes.flat[len(chunk):]:ax.set_visible(False)
    footer(fig,page,['Gray measured traces retain the native 0.419 Hz spacing; transformation occurs before frequency binning and time averaging.',
                     'Each method aligns using its own fitted centres. Orange is a fit to original power with an explicit cross term.',
                     'All 170 original accepted slices were refitted; the 151 slices retained in the Lorentzian panels are shown through spectrum means.',
                     '* #12 slice 8 reaches the constructive-fit centre boundary; retained and flagged for review. Areas include full Lorentzian tails.'])
    return fig


def methodology(page):
    fig=plt.figure(figsize=(13.5,8.5))
    v.header(fig,'What these two trials assume',
             'A sensitivity exercise while the correct background model is being assessed; no phase information is reconstructed.')
    lines=[
        ('Original subtraction',r'$P=V_{\rm FFT}^2/(50\,\Omega\,\mathrm{RBW});\quad S_0=P-B$',
         'Previously fitted frequency-dependent sideband background B is held fixed in both trials.'),
        ('Voltage-magnitude trial',r'$Q=(\sqrt{P}-\sqrt{B})^2;\quad Q\simeq L+F$',
         'Transform each raw frequency bin and slice, then fit Lorentzian L and nonnegative constant floor F.'),
        ('Explicit constructive cross-term trial',r'$P_{\rm model}=B+L+2\sqrt{BL};\quad L=H/[1+((f-f_0)/\gamma)^2]$',
         'Fit original power and subtract B plus the fitted cross term; assume perfect positive coherence at every frequency.'),
        ('Area and CB calibration',r'$C=\langle\pi H_i\gamma_i\rangle/s^2;\quad s=|d[V_{\rm CB}e^{i\phi_{\rm CB}}]/dV_g|_{\mathrm{ch06}}$',
         'Mean full Lorentzian area divided by the squared complex CB-voltage slope; unknown gain and coupling remain.'),
    ]
    for i,(title,formula,note) in enumerate(lines):
        yy=.80-.145*i
        fig.text(.075,yy,title,fontsize=12,weight='bold',color='#17344d')
        fig.text(.075,yy-.04,formula,fontsize=13)
        fig.text(.075,yy-.076,note,fontsize=10)
    notes=[
        'The algebraic inversion S=(sqrt(P)-sqrt(B))^2 assumes P >= B and constructive voltage addition.',
        'Noisy raw bins can have P < B. Squaring their negative voltage differences creates a positive residual floor.',
        'The magnitude trial retains those bins and estimates that floor; the forward-model trial avoids that squaring step.',
        'Neither trial identifies the real cross spectrum. Actual coherence may be zero, partial, negative, or frequency dependent.',
        'Background fits are not re-estimated under the trial assumptions, so this is a controlled comparison, not a full new calibration.'
    ]
    for i,line in enumerate(notes):fig.text(.075,.205-.028*i,line,fontsize=9)
    fig.text(.96,.024,str(page),fontsize=8,ha='right')
    return fig


def main():
    if '--plots-only' in sys.argv:
        results=json.loads((DEST/'results.json').read_text())
        curves={}
        for r in results:
            with np.load(DEST/f"curves_{r['spectrum_run']}.npz") as z:
                curves[r['spectrum_number']]={'x':z['relative_freq_Hz'].copy()}
                for m in METHODS:
                    curves[r['spectrum_number']][m]={k:z[f'{m}_{k}'].copy() for k in ['measured','mean','slices']}
    else:
        results,curves=compute()
    retained=[r for r in results if r['spectrum_number'] not in REVIEW]
    with PdfPages(PDF,metadata={'Title':'Exploratory voltage background and cross-term comparison'}) as pdf:
        for builder in [lambda:scaling(results),lambda:diagnostics(results),lambda:overview(results,curves)]:
            fig=builder();pdf.savefig(fig);plt.close(fig)
        for i in range(0,len(retained),6):
            fig=individual(retained[i:i+6],curves,4+i//6);pdf.savefig(fig);plt.close(fig)
        fig=methodology(8);pdf.savefig(fig);plt.close(fig)
        print('PDF',PDF,'pages',pdf.get_pagecount(),flush=True)
    print((DEST/'step_summary.json').read_text(),flush=True)


if __name__=='__main__':main()
