"""Append the actual stored Lorentzian models to the scaled-area report."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D

import plot_temperature_scaled_areas as v

EXCLUDED={17,18,19,20}
RETAINED=[r for r in v.valid if r['spectrum_number'] not in EXCLUDED]
PDF=v.PDF.with_name('CD11_D7_C1_scaled_area_with_Lorentzians_review.pdf')
CURVES={}
for r in RETAINED:
    with np.load(v.RESULTS/f"background_subtracted_{r['spectrum_run']}.npz") as z:
        x=z['relative_freq_Hz'].copy()
        measured=z['measured_mean_psd_W_Hz'].copy()
        cached=z['mean_mechanical_model_W_Hz'].copy()
        indices=z['accepted_slice_indices'].copy()
    slices=np.array([s['amplitude_W_Hz']/(1+(x/s['gamma_HWHM_Hz'])**2)
                     for s in r['slice_background_fits']])
    mean=slices.mean(axis=0)
    assert np.allclose(mean,cached,rtol=1e-12,atol=0)
    assert np.array_equal(indices,np.array(r['slice_numbers'])-1)
    full_area=np.mean([np.pi*s['amplitude_W_Hz']*s['gamma_HWHM_Hz']
                       for s in r['slice_background_fits']])
    assert np.isclose(full_area/r['slope_V_per_V']**2/1e-12,
                      r['scaled_pW'],rtol=1e-12,atol=0)
    assert np.isfinite(measured).all()
    CURVES[r['spectrum_number']]={'x':x,'measured':measured,
                                  'mean':mean,'slices':slices}


def footer(fig,page,notes):
    for i,line in enumerate(notes):
        fig.text(.075,.135-.029*i,line,fontsize=8.5)
    fig.text(.075,.023,'CD11_D7_C1 | 16-17 October 2024 | thermal records only',
             fontsize=8,color='0.4')
    fig.text(.96,.023,str(page),ha='right',fontsize=8,color='0.4')


def comparison():
    fig,axes=plt.subplots(1,2,figsize=(13.5,8))
    fig.subplots_adjust(left=.075,right=.96,bottom=.22,top=.80,wspace=.24)
    v.header(fig,'The fitted mechanical Lorentzians',
             'Frequency centres aligned slice by slice; no peak-height normalization; 20 retained thermal records included.')
    for nums in v.STEPS:
        group=[v.lookup[n] for n in nums if v.lookup[n]['status']=='analysed' and n not in EXCLUDED]
        if not group:continue
        color=v.COLORS[group[0]['nominal_mK']]
        temperature=np.mean([r['T_spectrum_mK'] for r in group])
        numbers='#'+str(group[0]['spectrum_number'])+'-'+str(group[-1]['spectrum_number'])
        style='--' if group[0]['cb_age_hours']>6 else '-'
        label=f'{temperature:.1f} mK | {numbers}'
        raw=[];scaled=[]
        for r in group:
            d=CURVES[r['spectrum_number']];x=d['x']/1000
            raw.append(d['mean']/1e-15)
            scaled.append(d['mean']/r['slope_V_per_V']**2/1e-15)
            axes[0].plot(x,raw[-1],color=color,lw=.6,alpha=.20)
            axes[1].plot(x,scaled[-1],color=color,lw=.6,alpha=.20)
        for ax,curves in zip(axes,[raw,scaled]):
            ax.plot(x,np.mean(curves,axis=0),color=color,ls=style,lw=1.8,label=label)
    for ax in axes:
        ax.set_xlim(-2,2);ax.set_ylim(bottom=0)
        ax.set_xlabel('Frequency relative to fitted centre (kHz)')
        ax.grid(alpha=.18);ax.legend(loc='upper right',fontsize=8,frameon=False)
    axes[0].set_title('Mechanical model in measured PSD units')
    axes[0].set_ylabel('Background-excluded PSD (fW/Hz)')
    axes[1].set_title('The same curves divided by the squared CB slope')
    axes[1].set_ylabel('CB-slope-scaled PSD (fW/Hz)')
    footer(fig,2,[
        'Thick lines: arithmetic mean for each measurement step. Faint lines: individual spectrum means. Both use accepted slice fits.',
        'Each slice contributes A / [1 + (delta-f / gamma)^2], with zero background. The area is the full integral pi A gamma.',
        '700 mK uses the later repeat #21-22 only (dashed; CB calibration 17.5 h old).',
        'Spectra #17-20 remain in the scaling plot for review: experimenter recalls a reason for repeating the measurement; notes pending.'
    ])
    return fig


def individual(chunk,page):
    fig,axes=plt.subplots(2,3,figsize=(13.5,9))
    fig.subplots_adjust(left=.075,right=.97,bottom=.21,top=.83,hspace=.48,wspace=.30)
    v.header(fig,'Measured spectra and their Lorentzian fits',
             'CB-slope-scaled, background-subtracted PSD | aligned accepted slices | original spectrum numbers retained')
    for ax,r in zip(axes.flat,chunk):
        d=CURVES[r['spectrum_number']];x=d['x']/1000
        scale=r['slope_V_per_V']**2*1e-15
        color=v.COLORS[r['nominal_mK']]
        ax.plot(x,d['measured']/scale,color='0.55',lw=.4,alpha=.65,rasterized=True)
        for model in d['slices']:
            ax.plot(x,model/scale,color=color,lw=.55,alpha=.20)
        ax.plot(x,d['mean']/scale,color=color,lw=1.8,
                ls='--' if r['cb_age_hours']>6 else '-')
        ax.axhline(0,color='0.35',lw=.5)
        keep=np.abs(x)<=2
        data=d['measured'][keep]/scale
        peak=np.max(d['mean'][keep])/scale
        upper=max(peak*1.30,float(np.quantile(data,.99))*1.08)
        lower=min(-peak*.06,float(np.quantile(data,.005))*1.15)
        ax.set_xlim(-2,2);ax.set_ylim(lower,upper)
        ax.set_title(f"#{r['spectrum_number']} | {r['T_spectrum_mK']:.2f} mK | {r['accepted_time_slices']}/8 slices\n"
                     f"C = {r['scaled_pW']:.3f} pW; sqrt(C) = {np.sqrt(r['scaled_pW']):.3f} sqrt(pW)",fontsize=9)
        ax.set_xlabel('Relative frequency (kHz)',fontsize=9)
        ax.set_ylabel('Scaled PSD (fW/Hz)',fontsize=9)
        ax.grid(alpha=.16);ax.tick_params(labelsize=8)
    for ax in axes.flat[len(chunk):]:ax.set_visible(False)
    handles=[Line2D([],[],color='0.55',lw=.7,label='Measured average minus fitted background'),
             Line2D([],[],color='#339561',lw=.6,alpha=.3,label='Individual slice Lorentzians'),
             Line2D([],[],color='#339561',lw=1.8,label='Mean fitted Lorentzians')]
    fig.legend(handles=handles,loc='lower left',bbox_to_anchor=(.075,.141),
               ncol=3,fontsize=8.5,frameon=False)
    footer(fig,page,[
        'Measured traces retain the native 0.419 Hz grid, signed residuals and spurs. The plotted vertical limits show the resonance region.',
        'C uses full fitted Lorentzian areas, including tails outside the displayed +/-2 kHz window; it is not the integral of the visible crop.',
        'Background is subtracted before alignment/averaging. #23-24 have no resolved response; no Lorentzian is assigned.'
    ])
    return fig


def main():
    v.OUT.mkdir(parents=True,exist_ok=True)
    with PdfPages(PDF,metadata={'Title':'Scaled area and actual mechanical Lorentzians',
                               'Subject':'Background-subtracted thermal spectra and CB-slope correction'}) as pdf:
        fig=v.linear_area_figure(review_numbers=EXCLUDED);pdf.savefig(fig)
        fig.savefig(v.OUT/'scaled_area_temperature_review.png',dpi=180)
        plt.close(fig)
        fig=comparison();pdf.savefig(fig)
        fig.savefig(v.OUT/'thermal_Lorentzian_comparison_700mK_repeat.png',dpi=180)
        plt.close(fig)
        for i in range(0,len(RETAINED),6):
            fig=individual(RETAINED[i:i+6],3+i//6);pdf.savefig(fig);plt.close(fig)
        pages=pdf.get_pagecount()
    print('Verified',len(RETAINED),'cached means and full fitted areas;',
          sum(r['accepted_time_slices'] for r in RETAINED),'accepted slice Lorentzians.',flush=True)
    print('PDF:',PDF,'pages:',pages,flush=True)
    print('Scaling plot:',len(v.valid),'records, with',sorted(EXCLUDED),'flagged for review.',flush=True)
    print('Excluded only from Lorentzian plots:',sorted(EXCLUDED),'(raw data and fits retained).',flush=True)
    print('PNG:',v.OUT/'thermal_Lorentzian_comparison_700mK_repeat.png',flush=True)


if __name__=='__main__':main()
