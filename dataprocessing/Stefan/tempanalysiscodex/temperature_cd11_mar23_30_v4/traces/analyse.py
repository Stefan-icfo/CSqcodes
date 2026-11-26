"""All March-v4 mechanical traces, read-only and cached per run."""
import argparse
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
import json
from pathlib import Path
import sqlite3
import sys
import time

import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.optimize import least_squares
from scipy.signal import welch

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT))
sys.path.insert(0, str(ROOT.parent/'temperature_cd11_march_tools'))
from pilot import stream_channel, split
from asymmetric_model import field_acf, fit_asymmetric

VERSION = 1
CONNECTION = None


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False), encoding='utf-8')


def compact_records():
    all_records = []
    for name in ['ringupdown_metadata.json', 'quadrature_trace_metadata.json']:
        all_records += json.loads((ROOT/'inventory'/name).read_text())
    result = []
    for r in all_records:
        vals = r['snapshot_values']
        proxy = 'x_proxy' in r['parameters']
        channel = 4 if proxy else 3
        cfg = {k.rsplit('.',1)[-1]:v for k,v in vals.items() if f'demods{channel}.parameters.' in k}
        pcfg = {k.rsplit('.',1)[-1]:v for k,v in vals.items() if 'demods5.parameters.' in k} if proxy else None
        oscillators = {int(k.split('zurich_oscs')[1].split('.')[0]):v for k,v in vals.items()
                       if 'zurich_oscs' in k and k.endswith('.freq')}
        mc = next((v for k,v in vals.items() if k.endswith('Triton.parameters.MC')), None)
        result.append({**{k:r[k] for k in ['run_id','family','experiment','result_table_name','parameters',
                       'run_timestamp','start_local','saved_data_present','max_result_id','snapshot_ch06_V']},
                       'metadata':r['metadata'],'mechanical_demod_channel':channel,
                       'mechanical_demod':cfg,'proxy_demod':pcfg,'oscillators':oscillators,
                       'temperature_snapshot_mK':None if mc is None else float(mc)*1000.})
    return sorted(result, key=lambda r:r['run_id'])


def init_worker(database):
    global CONNECTION
    CONNECTION = sqlite3.connect(Path(database).as_uri()+'?mode=ro', uri=True)
    CONNECTION.execute('PRAGMA query_only=ON')
    CONNECTION.execute('PRAGMA cache_size=-65536')


def load(r):
    table = r['result_table_name']
    arrays = {key:stream_channel(CONNECTION, table, key) for key in ['x','y','time_since_burst_start']}
    assert len(arrays['x']) and np.array_equal(arrays['x'][:,0],arrays['y'][:,0])
    assert np.array_equal(arrays['x'][:,0],arrays['time_since_burst_start'][:,0])
    data = dict(t=arrays['x'][:,0], x=arrays['x'][:,1], y=arrays['y'][:,1],
                burst_t=arrays['time_since_burst_start'][:,1])
    if 'x_proxy' in r['parameters']:
        for channel in ['x_proxy','y_proxy']:
            a = stream_channel(CONNECTION, table, channel)
            assert np.array_equal(a[:,0], data['t'])
            data[channel] = a[:,1]
    return data


def correlation(a, maxlag, b=None):
    # Return <conj(a(t))*b(t+tau)> with no circular wrap at retained lags.
    b = a if b is None else b
    n = len(a)
    fftsize = 1 << int(np.ceil(np.log2(n+maxlag+1)))
    fa = np.fft.fft(a, fftsize)
    fb = fa if b is a else np.fft.fft(b, fftsize)
    raw = np.fft.ifft(fb*np.conj(fa))[:maxlag+1]
    return raw/(n-np.arange(maxlag+1))


def statistics(segments, fs, max_s=.05):
    maxlag = int(max_s*fs)
    field, energy, x2, y2, prediction, mean_e, c0 = [], [], [], [], [], [], []
    for z in segments:
        maxlag = min(maxlag,len(z)//3)
        z0 = z.mean(); dz = z-z0; e = abs(z)**2
        C = correlation(dz,maxlag)
        D = correlation(dz.conj(),maxlag,dz)
        eraw = correlation(e,maxlag).real
        xraw = correlation(z.real**2,maxlag).real
        yraw = correlation(z.imag**2,maxlag).real
        em = float(e.mean())
        ref = em**2+abs(C)**2+abs(D)**2+2*abs(z0)**2*C.real+2*np.real(np.conj(z0)**2*D)
        field.append(C); energy.append(eraw); x2.append(xraw); y2.append(yraw)
        prediction.append(ref); mean_e.append(em); c0.append(C[0].real)
    E = np.mean(mean_e); divisor = E**2
    C = np.mean(field,axis=0); raw = np.mean(energy,axis=0)/divisor
    baseline = float(np.mean(np.array(mean_e)**2)/divisor)
    return dict(tau_s=np.arange(len(C))/fs, field_acf=C/max(C[0].real,1e-30),
                energy_raw_normalized=raw, energy_Isserlis_reference=np.mean(prediction,axis=0)/divisor,
                energy_x2_raw=np.mean(x2,axis=0), energy_y2_raw=np.mean(y2,axis=0),
                energy_baseline_from_burst_means=baseline, energy_mean_V2=E,
                energy_zero_ratio=float(raw[0]), field_variance_V2=float(np.mean(c0)))


def fit_decay(t, y, rate_factor, start, end):
    select=(t>=start)&(t<=end)&np.isfinite(y)
    x, target=t[select],np.asarray(y)[select]
    if len(x)<12:
        return dict(resolved=False, reason='too few lag points')
    scale=max(float(np.max(abs(target))),1e-10)
    yn=target/scale
    amplitude=max(float(np.mean(yn[:4])-np.median(yn[-10:])),.03)
    seed=[amplitude,100.,float(np.median(yn[-10:]))]
    def residual(q):return q[0]*np.exp(-rate_factor*q[1]*x)+q[2]-yn
    opt=least_squares(residual,seed,bounds=([0.,.1,-2.],[10.,6000.,2.]),
                      x_scale=[1.,100.,1.],max_nfev=200)
    a,g,c=opt.x
    late=float(np.std(target[-max(10,len(target)//4):]))
    resolved=bool(opt.success and g>1. and g<5900. and a*scale>max(3*late,1e-5))
    return dict(resolved=resolved, gamma_equivalent_Hz=float(g),tau_s=float(1/(rate_factor*g)),
                amplitude=float(a*scale),offset=float(c*scale),
                residual_RMS=float(np.sqrt(np.mean(residual(opt.x)**2))*scale),
                fit_window_s=[float(start),float(end)], reason='descriptive exponential; not proof of intrinsic damping')


def fit_field_asym(t, C, peak, gamma_seed=100., beta_seed=80.):
    select=(t>=max(4*(t[1]-t[0]),.00015))&(t<=.012)
    ids=np.flatnonzero(select)[::2];x=t[ids];target=C[ids]
    scale=max(float(np.max(abs(target))),1e-4)
    def residual(q):
        a,mu,gamma,beta,cr,ci=q
        model=a*field_acf(x,mu-2*beta,beta,gamma)+(cr+1j*ci)
        r=(model-target)/scale
        return np.r_[r.real,r.imag]
    best=None
    for beta in [0.,-abs(beta_seed),abs(beta_seed)]:
        seed=[min(.9,scale),peak+beta,gamma_seed,beta,0.,0.]
        opt=least_squares(residual,seed,bounds=([0.,peak-1200.,.5,-1200.,-.1,-.1],
                                             [1.5,peak+1200.,3000.,1200.,.1,.1]),
                          x_scale=[.1,200.,100.,100.,.01,.01],max_nfev=250,
                          ftol=2e-6,xtol=2e-6,gtol=2e-6)
        score=float(np.mean(residual(opt.x)**2))
        if best is None or score<best[0]:best=score,opt
    score,opt=best;a,mu,gamma,beta,cr,ci=opt.x
    late=float(np.std(target[-max(10,len(target)//4):]))
    resolved=bool(opt.success and a>3*late and gamma>1. and gamma<2900. and score<.35)
    return dict(resolved=resolved,gamma_HWHM_Hz=float(gamma),beta_Hz=float(beta),
                f0_Hz=float(mu-2*beta),centre_distribution_mean_Hz=float(mu),
                amplitude=float(a),offset_real=float(cr),offset_imag=float(ci),
                normalized_residual_RMS=float(np.sqrt(score)),
                reason='Empirical asymmetric-PSD Fourier shape; component gamma not identified as intrinsic damping')


def psd(segments,fs):
    items=[]
    for z in segments:
        f,p=welch(z-z.mean(),fs=fs,nperseg=min(8192,len(z)),noverlap=min(8192,len(z))//2,
                  return_onesided=False,scaling='density')
        items.append(p)
    order=np.argsort(f)
    return f[order],np.mean(items,axis=0)[order]


def filter_band(z,fs,centre,width):
    f=np.fft.fftfreq(len(z),1/fs)
    zf=np.fft.ifft(np.fft.fft(z)*np.exp(-.5*((f-centre)/width)**2))
    trim=int(.025*fs)
    return zf[trim:-trim]


def direct_fit(bt,z,plateau,variance,direction):
    distance=abs(z-plateau)**2
    smooth=gaussian_filter1d(distance,3)
    near=(bt>=.0001)&(bt<=.012)
    ids=np.flatnonzero(near)
    index=int(ids[np.argmax(smooth[near])])
    if smooth[index]<3*variance:
        return dict(resolved=False,reason='no initial mechanical excess above settled noise')
    switch=float(bt[index])
    fits=[]
    for lo,hi in [(0.00015,.012),(.0006,.015),(.0012,.020)]:
        selected=(bt>=switch+lo)&(bt<=switch+hi)
        x=bt[selected]-switch;y=smooth[selected]/max(variance,1e-30)
        if len(x)<15:continue
        def residual(q):return q[0]*np.exp(-2*x/q[1])+1-y
        opt=least_squares(residual,[max(float(y[0])-1.,.1),.003],
                          bounds=([0.,1e-5],[1e5,.1]),x_scale=[10.,.003],max_nfev=250)
        amp,tau=opt.x
        error=float(np.sqrt(np.mean(residual(opt.x)**2)))
        good=bool(opt.success and amp>1. and tau>2e-5 and tau<.095 and error<max(3.,.4*amp))
        fits.append(dict(resolved=good,tau_amplitude_s=float(tau),
                         gamma_amplitude_Hz=float(1/(2*np.pi*tau)),
                         initial_excess_over_noise=float(amp),fit_window_s=[lo,hi],
                         relative_residual_RMS=error/max(amp,1e-12)))
    valid=[q for q in fits if q['resolved']]
    return dict(resolved=bool(valid),direction=direction,switch_candidate_s=switch,window_fits=fits,
                gamma_amplitude_Hz=None if not valid else float(np.median([q['gamma_amplitude_Hz'] for q in valid])),
                reason='Apparent complex-distance envelope; physical switch timing and nonlinear chirp remain separate')


def process(r):
    rid=r['run_id'];path=OUT/'records'/f'{rid}.json'
    if path.exists():
        cached=json.loads(path.read_text())
        if cached.get('version')==VERSION:return cached
    started=time.monotonic()
    result={**r,'version':VERSION,'status':'empty' if not r['saved_data_present'] else 'processing',
            'flags':[]}
    if not r['saved_data_present']:
        save(path,result);return result
    try:
        data=load(r);spans,dt=split(data);fs=1/dt;result['saved_samples']=len(data['t'])
        result['saved_fs_Hz']=fs;result['exact_time_grids_verified']=True
        result['saved_over_demod_rate']=fs/r['mechanical_demod']['rate']
        if abs(result['saved_over_demod_rate']-1)>0.05:
            result['flags'].append('saved sampling differs from demod rate; interpolation/downsampling affects short-lag/background statistics')
        channel=r['mechanical_demod_channel'];cfg=r['mechanical_demod']
        osc=r['oscillators'].get(cfg.get('oscselect'),r['oscillators'].get(str(cfg.get('oscselect'))))
        result['derived_demod_carrier_Hz']=osc
        if osc is not None and abs(osc-cfg['freq'])>1.:
            result['flags'].append('selected oscillator and cached demod frequency differ; carrier provenance must be resolved')
        if channel!=3:result['flags'].append('source-declared demod4 mechanical channel has distinct direct-RF configuration; not pooled with demod3')
        segments=[];means=[];powers=[];intervals=[]
        for first,last in spans:
            b=data['burst_t'][first:last];z=data['x'][first:last]+1j*data['y'][first:last]
            mask=(b>=.05)&(b<=.95);s=z[mask]
            segments.append(s);means.append(abs(s.mean()));powers.append(float(np.mean(abs(s)**2)))
            intervals.append(dict(first_index=int(first),last_index=int(last),samples=int(last-first),
                                  start_saved_s=float(data['t'][first]),coherent_mean_abs_V=float(abs(s.mean()))))
        result['bursts']=intervals
        if r['family']=='ringupdown':
            if 'x_proxy' in data:
                proxies=[]
                for first,last in spans:
                    b=data['burst_t'][first:last];zp=data['x_proxy'][first:last]+1j*data['y_proxy'][first:last]
                    proxies.append(float(np.sqrt(np.mean(abs(zp[(b>=.05)&(b<=.95)])**2))))
                midpoint=.5*(max(proxies)+min(proxies));off=[i for i,p in enumerate(proxies) if p<midpoint]
                validated=max(proxies)>3*min(proxies)
                result['proxy_RMS_by_burst_V']=proxies;result['state_evidence']='physical proxy magnitude'
            else:
                off=[1] if len(segments)==3 else [i for i in range(len(segments)) if i%2==1]
                on=[i for i in range(len(segments)) if i not in off]
                high=np.mean([means[i] for i in on]);low=np.mean([means[i] for i in off])
                validated=bool(high>5*max(low,1e-7))
                result['state_evidence']='alternating source pattern, verified against mechanical coherent mean contrast'
            result['drive_state_validated']=bool(validated);result['undriven_burst_indices']=off
            if not validated:result['flags'].append('ring off-state is source-assumed; coherent/proxy contrast did not validate it')
            chosen=[segments[i] for i in off]
        else:
            chosen=segments;result['undriven_burst_indices']=list(range(len(segments)))
            result['drive_state_validated']=True;result['state_evidence']='stationary autocorrelation source does not switch drive'
        f,p=psd(chosen,fs);df=float(np.median(np.diff(f)))
        sm=gaussian_filter1d(median_filter(p,7),max(1.,35/df))
        search=(abs(f)<4000)&(abs(f)>5);ix=np.flatnonzero(search)[np.argmax(sm[search])]
        peak=float(f[ix]);floor=float(np.median(p[(abs(f)>4000)&(abs(f)<min(10000,.45*fs))]))
        result['PSD_peak_smoothed_Hz']=peak;result['PSD_peak_over_floor']=float(sm[ix]/floor)
        signal=(f>peak-1800)&(f<peak+1800)
        try:
            linefit=fit_asymmetric(f[signal],p[signal]-floor,centre_hint_Hz=peak,gamma_hint_Hz=100.,max_points=600)
            result['asymmetric_PSD_fit']=linefit
        except Exception as error:
            linefit=None;result['asymmetric_PSD_fit']=dict(flags=[str(error)],area=None)
        stats=statistics(chosen,fs);t=stats['tau_s'];C=stats['field_acf']
        result['field_exponential_fit']=fit_decay(t,abs(C),2*np.pi,max(4/fs,.00015),.012)
        result['field_asymmetric_fit']=fit_field_asym(t,C,peak,
            max(10.,min(1000.,linefit['gamma_HWHM_Hz'])) if linefit else 100.,
            min(500.,max(20.,abs(linefit['beta_Hz']))) if linefit else 80.)
        result['energy_raw_zero_ratio']=stats['energy_zero_ratio'];result['energy_mean_V2']=stats['energy_mean_V2']
        result['raw_energy_connected_fit']=fit_decay(t,stats['energy_raw_normalized']-stats['energy_baseline_from_burst_means'],
                                                    4*np.pi,max(4/fs,.00015),.012)
        arrays=dict(f_Hz=f,PSD_V2_Hz=p,PSD_floor_V2_Hz=np.full_like(f,floor),
                    tau_s=t,field_acf=C,energy_raw_normalized=stats['energy_raw_normalized'],
                    energy_Isserlis_reference=stats['energy_Isserlis_reference'],
                    energy_x2_raw=stats['energy_x2_raw'],energy_y2_raw=stats['energy_y2_raw'])
        energy=[]
        for width in [600.,1800.]:
            filtered=[filter_band(z,fs,peak,width) for z in chosen]
            bstats=statistics(filtered,fs);bt=bstats['tau_s'];start=max(4/fs,3/(2*np.pi*width))
            target=bstats['energy_raw_normalized']-bstats['energy_baseline_from_burst_means']
            fits=[fit_decay(bt,target,4*np.pi,start,end) for end in [.008,.012,.020]]
            energy.append(dict(gaussian_sigma_Hz=width,zero_ratio=bstats['energy_zero_ratio'],
                               mean_energy_V2=bstats['energy_mean_V2'],window_fits=fits,
                               baseline_from_burst_means=bstats['energy_baseline_from_burst_means']))
            label=str(int(width));arrays['band'+label+'_tau_s']=bt
            arrays['band'+label+'_energy_raw_normalized']=bstats['energy_raw_normalized']
            arrays['band'+label+'_energy_Isserlis_reference']=bstats['energy_Isserlis_reference']
            arrays['band'+label+'_field_acf']=bstats['field_acf']
        result['band_energy_fits']=energy
        direct=[]
        if r['family']=='ringupdown':
            for i,(first,last) in enumerate(spans):
                b=data['burst_t'][first:last];z=data['x'][first:last]+1j*data['y'][first:last]
                plateau=z[(b>.05)&(b<.95)].mean();variance=float(np.mean(abs(z[(b>.05)&(b<.95)]-plateau)**2))
                fit=direct_fit(b,z,plateau,variance,'down' if i in result['undriven_burst_indices'] else 'up')
                fit['burst_index']=i;direct.append(fit)
                near=b<=.035;step=max(1,int(fs*.0001))
                arrays[f'direct_{i}_time_s']=b[near][::step]
                arrays[f'direct_{i}_distance_power_V2']=abs(z[near][::step]-plateau)**2
                arrays[f'direct_{i}_noise_variance_V2']=np.array(variance)
            result['direct_envelope_fits']=direct
        result['status']='analysed';result['processing_seconds']=time.monotonic()-started
        result['PSD_parseval_ratio']=float(np.trapz(p,f)/np.mean([np.var(z) for z in chosen]))
        np.savez_compressed(OUT/'curves'/f'{rid}.npz',**arrays)
    except Exception as error:
        result['status']='unresolved acquisition/analysis';result['flags'].append(f'{type(error).__name__}: {error}')
    save(path,result)
    return result


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=2)
    parser.add_argument('--pilot',action='store_true');parser.add_argument('--numbers',default='')
    args=parser.parse_args()
    (OUT/'records').mkdir(exist_ok=True);(OUT/'curves').mkdir(exist_ok=True)
    records=compact_records()
    if args.pilot:records=[r for r in records if r['run_id'] in [60,218,219,239,333,335,1509,1510]]
    if args.numbers:ids=set(map(int,args.numbers.split(',')));records=[r for r in records if r['run_id'] in ids]
    database=json.loads((ROOT/'inventory/inventory_summary.json').read_text())['database']
    output=[];started=time.monotonic()
    iterator=iter(records)
    with ProcessPoolExecutor(max_workers=args.workers,initializer=init_worker,initargs=(database,)) as pool:
        pending={}
        for _ in range(min(len(records),2*args.workers)):
            r=next(iterator);pending[pool.submit(process,r)]=r['run_id']
        while pending:
            done,_=wait(pending,return_when=FIRST_COMPLETED)
            for future in done:
                rid=pending.pop(future)
                try:output.append(future.result())
                except Exception as error:output.append(dict(run_id=rid,status='worker failure',flags=[str(error)]))
                try:r=next(iterator);pending[pool.submit(process,r)]=r['run_id']
                except StopIteration:pass
            if len(output)%20==0 or not pending:
                print('processed',len(output),'/',len(records),'seconds',round(time.monotonic()-started,1),flush=True)
    output.sort(key=lambda r:r['run_id'])
    suffix='_pilot' if args.pilot or args.numbers else ''
    save(OUT/f'results{suffix}.json',dict(database=database,query_only=True,status='complete',records=output,
         supplied_records=len(records),populated_records=sum(r.get('saved_data_present',False) for r in records),
         processing_seconds=time.monotonic()-started,method_version=VERSION,
         definitions=dict(field='Complex mean-subtracted mechanical field correlation, per physical burst.',
                          energy='Raw E=x^2+y^2 after optional stated band filter; no subtraction before squaring.',
                          energy_fit='Connected part above per-burst mean-energy-squared baseline is fitted only for rate diagnostics.',
                          Gamma_field='Descriptive exponential HWHM=1/(2*pi*tau_field).',
                          Gamma_energy='Damping-equivalent HWHM=1/(4*pi*tau_energy), conditional on energy relaxation.',
                          asymmetric='Empirical shell-model Fourier shape; gamma is not proven intrinsic dissipation.')))


if __name__=='__main__':main()
