"""All-frame fits and CB normalization, with explicit acquisition limitations."""
import sys
import json
import time
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d
from fit_models import fit_pooled_spectrum, fit_fixed_shape_slices, fixed_window_areas, background

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT/'temperature'))
from temperature import load as load_temperature


def dump(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf-8')


def fit(f,y,hint=None,width=120):
    if hint is None:
        mean=np.asarray(y).mean(axis=0) if np.asarray(y).ndim==2 else np.asarray(y)
        hint=float(f[np.argmax(gaussian_filter1d(mean,2))])
    return fit_pooled_spectrum(f,y,centre_hint_Hz=hint,width_hint_Hz=width,
                              centre_search_Hz=(hint-700,hint+700),
                              tau_s=8.115398486552294e-6,order=3,max_bins=800)


def analyze():
    log=load_temperature()
    extraction=json.loads((ROOT/'spectra/extraction_summary.json').read_text())
    cb=json.loads((ROOT/'conductance/calibrations.json').read_text())['calibrations']
    output=[]
    for r in extraction:
        rid=r['run_id']; folder=ROOT/'spectra'/str(rid)
        if not r['present']:
            output.append(r); continue
        cached=folder/'analysis.json'
        if cached.exists():
            output.append(json.loads(cached.read_text())); print('cached',rid,flush=True);continue
        start=time.monotonic()
        f=np.load(folder/'frequency_comparable_saved_Hz.npy')*.5
        y=np.load(folder/'psd_comparable_saved.npy')[:r['undriven_frames']].astype(float)
        anomalous=rid in (1995,2001)
        if anomalous:
            out=dict(spectrum_number=r['spectrum_number'],run_id=rid,present=True,
                     usable_mode=False,partial=False,undriven_frames=r['undriven_frames'],
                     driven_frames=r['driven_frames'],native_bins=r['frequency_points'],
                     T_mean_mK=log.at(r['start_unix']),CB_match_eligible=False,
                     quality_flags=['Recorded RF/drive configuration anomaly; no mechanical Lorentzian inferred.'])
            dump(cached,out);output.append(out);dump(ROOT/'spectra/analysis_summary.json',output)
            print(rid,'configuration anomaly: retained as map, no thermal fit',flush=True)
            continue
        pooled=fit(f,y)
        window=fixed_window_areas(f,y,pooled)
        diagnostics=[]
        # Shared shape fitted on opposite half of each 40-frame block; no
        # positive amplitude/signal-to-noise rejection of estimated frames.
        signed_areas=np.full(len(y),np.nan)
        independent_centres=np.full(len(y),np.nan)
        independent_widths=np.full(len(y),np.nan)
        for begin in range(0,len(y),40):
            ids=np.arange(begin,min(begin+40,len(y)))
            for parity in (0,1):
                held=ids[ids%2==parity]; train=ids[ids%2!=parity]
                if not len(held):continue
                trained=fit(f,y[train],pooled['centre_Hz'],pooled['gamma_HWHM_Hz']) if len(train)>=4 else pooled
                estimates=fit_fixed_shape_slices(f,y[held],trained)
                signed_areas[held]=[s['area_W'] for s in estimates['slices']]
                independent_centres[held]=trained['centre_Hz']
                independent_widths[held]=trained['gamma_HWHM_Hz']
                diagnostics.append(dict(begin_frame=int(begin),held_parity=parity,training_frames=len(train),
                                        centre_Hz=trained['centre_Hz'],gamma_HWHM_Hz=trained['gamma_HWHM_Hz'],
                                        mean_signed_area_W=estimates['mean_area_W']))
        blockmeans=np.array([np.mean(signed_areas[i:i+40]) for i in range(0,len(y),40)])
        area=float(np.mean(signed_areas))
        sem=float(np.std(blockmeans,ddof=1)/np.sqrt(len(blockmeans))) if len(blockmeans)>1 else pooled['area_error_W']
        # Free Lorentzians for every saved undriven slice are retained as a
        # diagnostic, never used to select only the best temperature records.
        slice_fits=[]
        for i,row in enumerate(y):
            fitted=fit(f,row,independent_centres[i],independent_widths[i])
            slice_fits.append({k:fitted[k] for k in ['amplitude_W_Hz','centre_Hz','gamma_HWHM_Hz','area_W','area_error_W','background_params','background_order','quality_flags']})
        shifted=np.array([np.interp(f+independent_centres[i]-pooled['centre_Hz'],f,row,left=np.nan,right=np.nan) for i,row in enumerate(y)])
        shifted_mean=np.nanmean(shifted,axis=0)
        common=np.all(np.isfinite(shifted),axis=0)
        shifted_fit=fit(f[common],shifted_mean[common],pooled['centre_Hz'],pooled['gamma_HWHM_Hz'])
        np.savez(folder/'thermal_fits.npz',f_Hz=f,mean_W_Hz=y.mean(axis=0),shifted_mean_W_Hz=shifted_mean,
                 signed_slice_area_W=signed_areas,independent_centres_Hz=independent_centres,
                 independent_widths_Hz=independent_widths,block_mean_area_W=blockmeans)
        dump(folder/'slice_fits.json',slice_fits)
        # DB completion is an upper endpoint, not a reliable wall-clock for
        # individual bursts. Compare nominal and fraction-of-interval windows.
        no_duration=r['undriven_frames']*4.772
        completion=r['completed_unix']; full_duration=(completion-r['start_unix']) if completion else None
        valid_end=full_duration is not None and 0<full_duration<6*3600
        high=no_duration
        if valid_end:
            high=max(no_duration,full_duration*r['undriven_frames']/r['frames_verified'])
        t_nom=log.acquisition(r['start_unix'],r['start_unix']+no_duration)
        t_bracket=log.acquisition(r['start_unix'],r['start_unix']+high)
        cal=cb[str(rid)]; slope=cal['local_slope']; inverse=slope.get('inverse_slope_squared_primary_V2_per_S2')
        scaled=area*inverse if inverse else None
        flags=[]
        if anomalous:flags.append('RF/drive configuration anomaly: excluded from thermal interpretation')
        if r['undriven_frames']<8:flags.append('Single saved frame: partial acquisition')
        if not cal['calibration_match_eligible']:flags.append('No strictly matched fresh same-temperature CB: provisional normalization')
        if r['frequency_points']<1000:flags.append('Compressed FFT; physical frequency factor1/2 is conditional')
        flags.append('Nominal and completion-bracket timing; per-burst wall-clock absent')
        out=dict(spectrum_number=r['spectrum_number'],run_id=rid,present=True,
                 usable_mode=not anomalous,partial=r['undriven_frames']<8,
                 undriven_frames=r['undriven_frames'],driven_frames=r['driven_frames'],
                 native_bins=r['frequency_points'],frequency_scale_physical_per_saved=.5,
                 frequency_convention='native factor1/2 validated by2071 tone; compressed factor1/2 conditional',
                 pooled_fit=pooled,shifted_fit=shifted_fit,primary_area_W=area,
                 area_block_SEM_W=sem,area_slice_SD_W=float(np.std(signed_areas,ddof=1)) if len(y)>1 else None,
                 pooled_area_W=pooled['area_W'],free_slice_mean_area_W=float(np.mean([s['area_W'] for s in slice_fits])),
                 free_slice_area_SD_W=float(np.std([s['area_W'] for s in slice_fits],ddof=1)) if len(y)>1 else None,
                 fixed_window_mean_area_W=window['mean_area_W'],crossfit_blocks=diagnostics,
                 signed_negative_slice_count=int(np.sum(signed_areas<0)),
                 independent_block_gamma_mean_Hz=float(np.mean(independent_widths)),
                 independent_block_gamma_SD_Hz=float(np.std([d['gamma_HWHM_Hz'] for d in diagnostics],ddof=1)) if len(diagnostics)>1 else None,
                 Q_spectral=164048500/(2*pooled['gamma_HWHM_Hz']),
                 temperature_nominal=t_nom,temperature_bracket=t_bracket,
                 T_mean_mK=t_nom['T_mean_mK'],T_bracket_min_mK=t_bracket['T_min_mK'],T_bracket_max_mK=t_bracket['T_max_mK'],
                 CB_match_eligible=cal['calibration_match_eligible'],CB_scaled_area_W_V2_S2=scaled,
                 CB_scaled_SEM_W_V2_S2=sem*inverse if inverse else None,
                 CB_model_scaled_min_W_V2_S2=area*slope['inverse_slope_squared_min_V2_per_S2'] if inverse else None,
                 CB_model_scaled_max_W_V2_S2=area*slope['inverse_slope_squared_max_V2_per_S2'] if inverse else None,
                 drive_amplitude_instrument_V=r['gateamp_instrument_V'],quality_flags=flags,
                 analysis_seconds=round(time.monotonic()-start,2))
        if r['frequency_points']>1000:
            means=np.load(folder/'means.npz'); fn=means['f']*.5
            nativefit=fit(fn,means['no'],pooled['centre_Hz'],pooled['gamma_HWHM_Hz'])
            out['native_pooled_fit']=nativefit
            out['native_to_comparable_area_ratio']=nativefit['area_W']/pooled['area_W']
        dump(cached,out);output.append(out)
        dump(ROOT/'spectra/analysis_summary.json',output)
        print(rid,'T',round(out['T_mean_mK'],2),'gamma',round(pooled['gamma_HWHM_Hz'],1),'area pW',round(area*1e12,3),'C',round(scaled*1e9,3) if scaled else None,'secs',out['analysis_seconds'],flush=True)
    dump(ROOT/'spectra/analysis_summary.json',output)


if __name__=='__main__':analyze()
