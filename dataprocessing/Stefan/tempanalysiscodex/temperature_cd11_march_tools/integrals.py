"""Signed data integrals with backgrounds learned only from off-peak sidebands."""
import numpy as np


def bin_widths(f):
    f=np.asarray(f,float)
    if len(f)<3 or not np.all(np.diff(f)>0):raise ValueError('Frequency grid must increase')
    df=float(np.median(np.diff(f)))
    # Uniform saved bins represent their own width; do not bridge omitted bins.
    multiples=np.diff(f)/df
    if np.max(abs(multiples-np.round(multiples)))>1e-4:
        raise ValueError('Nonuniform frequency grid needs explicit acquisition bin widths')
    return np.full(len(f),df),{'bin_width_Hz':df,
           'missing_bin_count':int(np.sum(np.round(multiples)-1)),
           'rule':'Sum saved-bin density times median physical bin width; missing bins are never filled or bridged.'}


def make_estimator(f,signal_interval,sidebands,degree=2,excluded_intervals=(),require_bracketing=True):
    f=np.asarray(f,float);widths,audit=bin_widths(f)
    signal=(f>=signal_interval[0])&(f<=signal_interval[1])
    bands=np.zeros(len(f),bool)
    for lo,hi in sidebands:
        if hi>lo:bands|=(f>=lo)&(f<=hi)
    excluded=np.zeros(len(f),bool)
    for lo,hi in excluded_intervals:excluded|=(f>=lo)&(f<=hi)
    if np.any(signal&bands):raise ValueError('Signal interval overlaps background sidebands')
    bands&=~excluded;signal&=~excluded
    if sum(signal)<5 or sum(bands)<max(12,4*(degree+1)):
        raise ValueError('Not enough saved bins for the requested integral/background')
    if require_bracketing and (not np.any(bands&(f<signal_interval[0])) or not np.any(bands&(f>signal_interval[1]))):
        raise ValueError('Primary background requires measured sidebands on both sides')
    centre=float(np.mean(signal_interval));scale=max(float(np.ptp(f[bands]))/2,1.)
    X=np.vander((f-centre)/scale,degree+1,increasing=True)
    projection=np.linalg.pinv(X[bands])
    integrated_design=np.sum(X[signal]*widths[signal,None],axis=0)
    # A linear contrast preserves negative residual bins and signed estimates.
    contrast=np.zeros(len(f));contrast[signal]=widths[signal]
    contrast[bands]-=integrated_design@projection
    return {'f':f,'widths':widths,'signal':signal,'sidebands':bands,
            'X':X,'background_projection':projection,'area_contrast':contrast,
            'signal_interval_Hz':list(map(float,signal_interval)),
            'sideband_intervals_Hz':[list(map(float,b)) for b in sidebands],
            'excluded_intervals_Hz':[list(map(float,b)) for b in excluded_intervals],
            'background_degree':degree,'frequency_bin_audit':audit,
            'background_bracketed':bool(np.any(bands&(f<signal_interval[0])) and np.any(bands&(f>signal_interval[1])))}


def measure(estimator,spectra,block_size=40):
    y=np.asarray(spectra);X=estimator['X'];bands=estimator['sidebands']
    if y.ndim==1:y=y[None,:]
    if y.shape[1]!=len(estimator['f']) or not np.all(np.isfinite(y)):
        raise ValueError('Spectrum/grid mismatch or nonfinite saved power')
    area=np.asarray(y@estimator['area_contrast'],float)
    coefficients=np.asarray(y[:,bands]@estimator['background_projection'].T,float)
    background=coefficients.mean(axis=0)@X.T
    mean=np.asarray(y.mean(axis=0,dtype=np.float64),float)
    blocks=np.array([area[i:i+block_size].mean() for i in range(0,len(area),block_size)])
    sem=float(np.std(blocks,ddof=1)/np.sqrt(len(blocks))) if len(blocks)>1 else None
    signal=estimator['signal'];widths=estimator['widths']
    sum_check=float(np.sum((mean-background)[signal]*widths[signal]))
    if not np.isclose(sum_check,area.mean(),rtol=1e-6,atol=1e-28):
        raise ValueError('Linear-integral/time-average consistency failed')
    side_residual=mean[bands]-background[bands]
    return {'mean_area':float(area.mean()),'block_SEM':sem,
            'slice_SD':float(np.std(area,ddof=1)) if len(area)>1 else None,
            'negative_area_frames':int(sum(area<0)), 'frame_count':len(area),
            'block_count':len(blocks),'block_size':block_size,
            'minimum_fitted_background':float(background.min()),
            'sideband_fit_residual_RMS':float(np.sqrt(np.mean(side_residual**2))),
            'integral_of_mean_matches_mean_of_frame_integrals':True,
            'all_frames_used':True,
            'signal_interval_Hz':estimator['signal_interval_Hz'],
            'sideband_intervals_Hz':estimator['sideband_intervals_Hz'],
            'excluded_intervals_Hz':estimator['excluded_intervals_Hz'],
            'background_degree':estimator['background_degree'],
            'background_bracketed':estimator['background_bracketed'],
            'frequency_bin_audit':estimator['frequency_bin_audit']}, {
                'f_Hz':estimator['f'],'mean_psd':mean,'background_psd':background,
                'background_subtracted_mean':mean-background,'frame_integrals':area,
                'block_mean_integrals':blocks,'signal_mask':signal,'sideband_mask':bands,
                'background_coefficients':coefficients}


def validation():
    rng=np.random.default_rng(32124)
    f=np.arange(-6000.,6000.1,10.)
    # Asymmetric compact signal, so the known finite-window area is exact.
    peak=np.where((f>0)&(f<2200),f/400*np.exp(-f/400),0.)*2e-15
    bg=4e-15+2e-19*f+8e-23*f*f
    est=make_estimator(f,(-1000,3000),[(-6000,-3500),(4000,6000)],degree=2)
    spectra=np.tile(bg+peak,(80,1))+rng.normal(0,1e-16,(80,len(f)))
    r,arrays=measure(est,spectra)
    true=float(np.sum(peak*10))
    assert abs(r['mean_area']/true-1)<.01
    neg,unused=measure(est,np.tile(bg-peak,(80,1)))
    assert neg['mean_area']<0 and neg['negative_area_frames']==80
    short=f[~((f>=100)&(f<=200))]
    widths,audit=bin_widths(short);assert audit['missing_bin_count']==11
    assert np.all(widths==10)
    # An edge window has one genuine sideband and one zero-width placeholder.
    edge=make_estimator(f,(-6000.,-1000.),[(-6000.,-6000.),(1000.,6000.)],degree=0,require_bracketing=False)
    assert not edge['background_bracketed'] and not np.any(edge['signal']&edge['sidebands'])
    return {'synthetic_asymmetric_area_true':true,'recovered':r['mean_area'],
            'negative_residual_integrals_preserved':True,'missing_bins_not_bridged':True,
            'integral_mean_identity_verified':True,'zero_width_sidebands_not_counted':True}


if __name__=='__main__':
    import json
    print(json.dumps(validation(),indent=2))
