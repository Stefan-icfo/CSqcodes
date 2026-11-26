"""Separate-stream ring traces; descriptive ACF/direct decay rates, read-only.

PSD areas are never inferred from a single Lorentzian. Asymmetric field-ACF
parameters are empirical line-shape parameters, not established energy damping.
"""
import argparse
import json
from pathlib import Path
import sqlite3
import sys
import time

import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.optimize import least_squares
from scipy.signal import welch
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent
ROOT=OUT.parent
sys.path.insert(0,str(ROOT.parent/'temperature_cd11_march_tools'))
from asymmetric_model import field_acf


def dump(path,value):
    path.write_text(json.dumps(value,indent=2,allow_nan=False),encoding='utf-8')


def val(record,suffix):
    found=[v for k,v in record['snapshot_values'].items() if k.endswith(suffix)]
    return found[0] if len(found)==1 else None


def acf(z,nlag):
    size=1<<(2*len(z)-1).bit_length();s=np.fft.fft(z,size)
    return np.fft.ifft(s*s.conj())[:nlag]/(len(z)-np.arange(nlag))


def expfit(lag,y,start=.0001,end=.008,energy=False):
    keep=(lag>=start)&(lag<=end);t=lag[keep];yy=np.asarray(y)[keep]
    best=None
    for seed in (.00015,.0005,.002,.01):
        result=least_squares(lambda q:q[0]*np.exp(-t/q[1])+q[2]-yy,[max(.001,float(yy[0]-.01)),seed,.01],
                             bounds=([0,1e-5,-.2],[3,.1,.4]),x_scale=[.2,.001,.02],max_nfev=700)
        if best is None or np.sum(result.fun**2)<np.sum(best.fun**2):best=result
    A,tau,b=best.x;flags=[]
    if tau<1.2e-5 or tau>.05:flags.append('Decay parameter near resolution/fit boundary.')
    if A*np.exp(-start/tau)<3*np.std(yy[-max(10,len(yy)//4):]):flags.append('Decay weak relative to late-lag correlation scatter.')
    return {'amplitude':float(A),'tau_ms':float(tau*1000),'offset':float(b),'gamma_Hz':float(1/((4 if energy else 2)*np.pi*tau)),
            'RMS_residual':float(np.sqrt(np.mean(best.fun**2))),'start_ms':start*1000,'end_ms':end*1000,'flags':flags}


def asymfit(lag,g1,centre_hint):
    use=(lag>=.0001)&(lag<=.008);t=lag[use];y=g1[use]
    best=None
    for gamma in (80,300,1000):
        for beta in (0,-300,300):
            def residual(q):
                A,mu,width,skew=q;model=field_acf(t,mu-2*skew,skew,width,A);r=model-y
                return np.r_[r.real,r.imag]
            candidate=least_squares(residual,[min(1,float(abs(y[0]))+.05),centre_hint,gamma,beta],
                                     bounds=([0,-5000,.5,-2500],[2,5000,6000,2500]),x_scale=[.5,500,300,300],max_nfev=600)
            if best is None or np.sum(candidate.fun**2)<np.sum(best.fun**2):best=candidate
    A,mu,gamma,beta=best.x
    return {'field_fraction':float(A),'f0_Hz':float(mu-2*beta),'mean_shell_frequency_Hz':float(mu),
            'gamma_component_Hz':float(gamma),'beta_Hz':float(beta),'RMS_complex_residual':float(np.sqrt(np.mean(best.fun**2))),
            'start_ms':.1,'end_ms':8.,'flags':['Component gamma and beta describe an empirical field spectrum; they do not by themselves establish energy damping.']+(['Parameter bound active.'] if np.any(best.active_mask) else [])}


def bandconnected(off,dt,centre,sigma,nlag):
    f=np.fft.fftfreq(len(off),dt);filtered=np.fft.ifft(np.fft.fft(off)*np.exp(-.5*((f-centre)/sigma)**2))
    trim=max(1,int(.025/dt));filtered=filtered[trim:-trim];energy=np.abs(filtered)**2
    connected=acf(energy-energy.mean(),nlag).real;connected/=connected[0]
    return connected


def directfit(u,z,reference,floor,t0,lower,upper):
    keep=(u>=t0+lower)&(u<=t0+upper);t=u[keep]-t0;power=np.abs(z[keep]-reference)**2
    scale=max(float(np.percentile(power,90)),floor,1e-30);y=power/scale;base=floor/scale;best=None
    for tau in (.0002,.001,.004):
        candidate=least_squares(lambda q:q[0]*np.exp(-2*t/q[1])+base-y,[max(.01,float(y[:5].mean()-base)),tau],
                                 bounds=([0,1e-5],[200,.05]),x_scale=[1,.001],max_nfev=600)
        if best is None or np.sum(candidate.fun**2)<np.sum(best.fun**2):best=candidate
    A,tau=best.x;flags=[]
    if A*scale<3*floor:flags.append('Initial excess not resolved above stationary variance.')
    if tau<1.2e-5 or tau>.03:flags.append('Decay outside reliable fit range.')
    return {'tau_amplitude_ms':float(tau*1000),'gamma_Hz':float(1/(2*np.pi*tau)),
            'amplitude2_V2':float(A*scale),'floor_V2':float(floor),'RMS_relative':float(np.sqrt(np.mean(best.fun**2))),
            'switch_time_s':float(t0),'lower_ms':lower*1000,'upper_ms':upper*1000,'flags':flags}


def extract_raw(record,conn):
    rid=record['run_id'];path=OUT/f'raw_{rid}.npz'
    if path.exists():return
    table='"'+record['result_table_name'].replace('"','""')+'"';parts={k:[] for k in ('x','y','burst_t')};timeparts={k:[] for k in parts};rows_seen=0
    cursor=conn.execute(f'SELECT time_param,x,y,time_since_burst_start FROM {table} ORDER BY id')
    while True:
        rows=cursor.fetchmany(50000)
        if not rows:break
        a=np.asarray(rows,dtype=float);rows_seen+=len(a)
        for name,col in (('x',1),('y',2),('burst_t',3)):
            keep=np.isfinite(a[:,col]);timeparts[name].append(a[keep,0]);parts[name].append(a[keep,col])
    arrays={k:np.concatenate(v) for k,v in parts.items()};times={k:np.concatenate(v) for k,v in timeparts.items()}
    if not np.array_equal(times['x'],times['y']) or not np.array_equal(times['x'],times['burst_t']):
        raise ValueError(f'Separate x/y/burst time coordinates differ inrun{rid}')
    np.savez(path,t=times['x'],x=arrays['x'],y=arrays['y'],burst_t=arrays['burst_t'],source_rows_seen=np.asarray(rows_seen))


def analyze(record):
    rid=record['run_id'];raw=np.load(OUT/f'raw_{rid}.npz');t=raw['t'];z=raw['x']+1j*raw['y'];bt=raw['burst_t']
    dt=float(np.median(np.diff(t)));resets=np.flatnonzero((np.diff(bt)<0)|(np.diff(t)<=0)|(np.diff(t)>1.5*dt))+1
    blocks=list(zip(np.r_[0,resets].tolist(),np.r_[resets,len(t)].tolist()))
    if len(blocks)!=3:raise ValueError(f'Expected protocol3savedbursts, found{len(blocks)} inrun{rid}; inspect before correlation pooling.')
    a,b=blocks[1];u=t[a:b]-t[a];down=z[a:b];off=down[(u>=.05)&(u<=.95)]
    nlag=int(.03/dt)+1;lag=np.arange(nlag)*dt;C=acf(off-off.mean(),nlag);g1=C/C[0].real
    E=np.abs(off)**2;CE=acf(E-E.mean(),nlag).real;CE/=CE[0];rawE=acf(E,nlag).real/E.mean()**2
    f,p=welch(off-off.mean(),fs=1/dt,nperseg=8192,noverlap=4096,return_onesided=False,scaling='density');order=np.argsort(f);f,p=f[order],p[order]
    smooth=uniform_filter1d(p,5);core=np.flatnonzero(np.abs(f)<4000);peak=float(f[core[np.argmax(smooth[core])]])
    field=expfit(lag,abs(g1));energy=expfit(lag,CE,energy=True)
    field_windows=[expfit(lag,abs(g1),lo,hi) for lo,hi in ((.0001,.003),(.0003,.008),(.0007,.015))]
    energy_windows=[expfit(lag,CE,lo,hi,energy=True) for lo,hi in ((.0001,.003),(.0003,.008),(.0007,.015))]
    asymmetric=asymfit(lag,g1,peak)
    band_fits={};band_arrays={}
    for sigma in (1500,5000):
        connected=bandconnected(off,dt,peak,sigma,nlag);start=max(.0001,3/(2*np.pi*sigma));band_arrays[f'energy_connected_sigma{sigma}']=connected
        band_fits[str(sigma)]=expfit(lag,connected,start,.008,energy=True)
    carrier=record['metadata'].get('probe_freq');demod=val(record,'.zurich_demods3.parameters.freq');drive=record['metadata'].get('center_freq')
    drive_offset=drive-carrier-demod if None not in (drive,carrier,demod) else None
    offrot=off*np.exp(-2j*np.pi*drive_offset*u[(u>=.05)&(u<=.95)]) if drive_offset is not None else off
    downrot=down*np.exp(-2j*np.pi*drive_offset*u) if drive_offset is not None else down
    reference=offrot.mean();floor=float(np.var(offrot));power=np.abs(downrot-reference)**2
    smooth_power=uniform_filter1d(power,size=max(3,int(.0002/dt)));first=np.flatnonzero(u<.03)
    derivative=np.diff(smooth_power[first]);t0=float(u[first[np.argmin(derivative)]])
    direct=[directfit(u,downrot,reference,floor,t0,lo,hi) for lo,hi in ((.00005,.0015),(.00015,.003),(.0003,.006),(.0005,.010))]
    spread=max(d['gamma_Hz'] for d in direct)/min(d['gamma_Hz'] for d in direct)
    if spread>2:
        for d in direct:d['flags'].append('Rate changes by more than2x across fit windows.')
    # On/off identity and direct transients are checked independently of names.
    on_stats=[];up=[]
    for block_index in (0,2):
        aa,bb=blocks[block_index];on=z[aa:bb];on_u=t[aa:bb]-t[aa]
        onrot=on*np.exp(-2j*np.pi*drive_offset*on_u) if drive_offset is not None else on
        stationary=(on_u>.1)&(on_u<.95);steady=onrot[stationary];on_stats.append({'block_index':block_index,'RMS_V':float(np.sqrt(np.mean(np.abs(steady)**2))),
                                  'coherent_amplitude_at_expected_drive_V':float(abs(steady.mean())),'variance_V2':float(np.var(steady))})
        initial=np.abs(onrot-steady.mean())**2;sm=uniform_filter1d(initial,size=max(3,int(.0002/dt)));first_ids=np.flatnonzero(on_u<.03)
        edge=float(on_u[first_ids[np.argmin(np.diff(sm[first_ids]))]])
        fit=directfit(on_u,onrot,steady.mean(),float(np.var(steady)),edge,.00015,.006);fit['block_index']=block_index;up.append(fit)
        if abs(steady.mean())**2<floor:
            fit['flags'].append('Nominal ON burst has no large coherent drive; ringup inference is unresolved.')
    peak_power_ratio=float(max(s['coherent_amplitude_at_expected_drive_V']**2 for s in on_stats)/max(floor,1e-30))
    flags=[]
    if peak_power_ratio<1:
        flags.append('Coherent driven displacement is not larger than stationary thermal/noise RMS; direct ringdown is provisional.')
        for d in direct+up:d['flags'].append('Drive step unresolved relative to stationary fluctuations.')
    temperature=val(record,'.Triton.parameters.MC');gate=val(record,'.ch06.parameters.dc_constant_V')
    result={'run_id':rid,'start_local':record['start_local'],'experiment':record['experiment'],'temperature_mK_snapshot':temperature*1000 if temperature is not None else None,
            'temperature_source':'Triton.MC snapshot, not an independent minute log','gate_V':gate,'samples_per_quadrature':len(t),'source_rows_seen':int(raw['source_rows_seen']),
            'sampling_Hz':1/dt,'dt_s':dt,'bursts':[{'start_index':aa,'stop_index':bb,'samples':bb-aa,'saved_t_start':float(t[aa]),'saved_t_end':float(t[bb-1])} for aa,bb in blocks],
            'undriven_interval_within_middle_burst_s':[.05,.95],'undriven_samples':len(off),'off_RMS_V':float(np.sqrt(np.mean(E))),
            'PSD_peak_physical_demod_offset_Hz':peak,'field_exp':field,'field_exp_windows':field_windows,
            'connected_energy_exp':energy,'connected_energy_exp_windows':energy_windows,'band_energy_exp':band_fits,'asymmetric_field_acf':asymmetric,
            'direct_ringdown_windows':direct,'direct_window_rate_ratio':spread,'direct_ringup':up,'on_burst_statistics':on_stats,'on_drive_coherent_power_to_off_variance':peak_power_ratio,
            'expected_drive_physical_demod_offset_Hz':drive_offset,'stored_gate_amplitude_instrument_V':record['metadata'].get('gate_amp_at_instr'),
            'metadata':record['metadata'],'flags':flags,
            'interpretation':'Rates are descriptive with window dependence. Gamma_field=1/(2pi*tau_field), gamma_energy=1/(4pi*tau_energy), gamma_direct=1/(2pi*tau_amplitude). Multimode/asymmetric dephasing means these need not equal intrinsic damping.',
            'checks':{'separate_xy_burst_time_coordinates_equal':True,'source_samples_finite':bool(np.isfinite(z).all()),
                      'raw_energy_acf_zero_lag_matches_second_moment':bool(np.isclose(rawE[0],np.mean(E**2)/E.mean()**2)),
                      'PSD_variance_ratio':float(np.sum(p)*(f[1]-f[0])/np.var(off)),
                      'field_first_four_lags_direct_max_error':float(max(abs(C[k]-np.mean((off-off.mean())[k:]*np.conj((off-off.mean())[:len(off)-k]))) for k in range(4)))}}
    np.savez(OUT/f'processed_{rid}.npz',lag_s=lag,field_g1=g1,energy_connected=CE,energy_raw_normalized=rawE,
             PSD_frequency_Hz=f,PSD_V2_Hz=p,down_u_s=u,down_power_V2=power,**band_arrays)
    dump(OUT/f'result_{rid}.json',result);plot_record(result,raw,lag,g1,CE,f,p,direct,asymmetric);plot_direct(result,u,power)
    return result


def plot_record(r,raw,lag,g1,energy,f,p,direct,asymmetric):
    fig,axes=plt.subplots(2,2,figsize=(12,7.2));rid=r['run_id'];t=raw['t'];z=raw['x']+1j*raw['y']
    axes[0,0].plot(t[::100],np.abs(z[::100])*1e6,lw=.35,color='#9bb5c6');axes[0,0].plot(t[::20],uniform_filter1d(np.abs(z),500)[::20]*1e6,lw=1,color='#245571')
    axes[0,0].set(xlabel='Saved time (s; three distinct bursts)',ylabel='|x+iy| (µV)')
    axes[0,1].semilogy(f,p,color='#245571',lw=1);axes[0,1].set(xlim=(-4000,4000),xlabel='Physical demod offset (Hz)',ylabel='Undriven PSD (V²/Hz)')
    axes[1,0].plot(lag*1000,abs(g1),label='Measured |field ACF|');q=r['field_exp'];axes[1,0].plot(lag*1000,q['amplitude']*np.exp(-lag/(q['tau_ms']/1000))+q['offset'],'--',label=f"Exp Γ={q['gamma_Hz']:.0f}Hz")
    axes[1,0].plot(lag*1000,abs(field_acf(lag,asymmetric['f0_Hz'],asymmetric['beta_Hz'],asymmetric['gamma_component_Hz'],asymmetric['field_fraction'])),':',label=f"Asymmetric γ={asymmetric['gamma_component_Hz']:.0f}Hz, β={asymmetric['beta_Hz']:.0f}Hz")
    axes[1,0].set(xlim=(0,8),ylim=(-.08,1.05),xlabel='Lag (ms)',ylabel='Field ACF envelope');axes[1,0].legend(fontsize=7)
    axes[1,1].plot(lag*1000,energy,label='Raw connected energy ACF');q=r['connected_energy_exp'];axes[1,1].plot(lag*1000,q['amplitude']*np.exp(-lag/(q['tau_ms']/1000))+q['offset'],'--',label=f"Exp Γ={q['gamma_Hz']:.0f}Hz")
    axes[1,1].set(xlim=(0,8),ylim=(-.15,1.05),xlabel='Lag (ms)',ylabel='Connected energy ACF');axes[1,1].legend(fontsize=7)
    for ax in axes.flat:ax.grid(alpha=.15)
    fig.suptitle(f"run_id={rid} | MC snapshot={r['temperature_mK_snapshot']:.3f} mK | fs={r['sampling_Hz']:.2f} Hz | 3×{r['bursts'][0]['samples']} points",fontsize=10)
    fig.text(.07,.025,'Exponential rates are descriptive; asymmetric field parameters are not established intrinsic damping. Direct decay/window diagnostics are retained in JSON.',fontsize=8)
    fig.subplots_adjust(left=.08,right=.98,top=.91,bottom=.12,wspace=.25,hspace=.38);fig.savefig(OUT/f'overview_{rid}.png',dpi=160);fig.savefig(OUT/f'overview_{rid}.pdf');plt.close(fig)


def plot_direct(r,u,power):
    fig,axes=plt.subplots(1,2,figsize=(12,4.3));q0=r['direct_ringdown_windows'][0];relative=(u-q0['switch_time_s'])*1000
    for ax,limit in zip(axes,(2,10)):
        ax.plot(relative,uniform_filter1d(power,size=max(3,int(.00015/r['dt_s'])))*1e12,color='#7e9caf',lw=.8,label='Measured power,150µs average')
        ax.axhline(q0['floor_V2']*1e12,color='#555555',ls=':',lw=1,label='Late off variance')
        for fit in r['direct_ringdown_windows']:
            x=np.linspace(fit['lower_ms'],fit['upper_ms'],120);y=fit['amplitude2_V2']*np.exp(-2*x/fit['tau_amplitude_ms'])+fit['floor_V2']
            ax.plot(x,y*1e12,lw=1,label=f"{fit['lower_ms']:.2f}–{fit['upper_ms']:.1f}ms: τA={fit['tau_amplitude_ms']:.3f}ms")
        ax.set(xlim=(-.3,limit),xlabel='Time from estimated switch (ms)',ylabel='Power relative to off mean (µV²)');ax.grid(alpha=.16)
    axes[1].legend(fontsize=7)
    fig.suptitle(f"Direct decay sensitivity | run_id={r['run_id']} | MC snapshot={r['temperature_mK_snapshot']:.3f} mK",fontsize=10)
    fig.text(.07,.025,f"Window rate ratio={r['direct_window_rate_ratio']:.1f}. Switch estimated from data; rates with unresolved excess, bounds, or window sensitivity remain provisional.",fontsize=8)
    fig.subplots_adjust(left=.08,right=.98,bottom=.19,top=.86,wspace=.24);fig.savefig(OUT/f'direct_{r["run_id"]}.png',dpi=160);fig.savefig(OUT/f'direct_{r["run_id"]}.pdf');plt.close(fig)


def main(run_ids=None):
    OUT.mkdir(exist_ok=True);inv=json.loads((ROOT/'inventory/detailed_inventory.json').read_text());records=[r for r in inv['runs'] if r['target_date'] and r['family']=='ringupdown']
    chosen=[r for r in records if run_ids is None or r['run_id'] in run_ids];results=[]
    with sqlite3.connect(Path(inv['database']).as_uri()+'?mode=ro',uri=True) as conn:
        conn.execute('PRAGMA query_only=ON')
        for r in chosen:
            cached=OUT/f'result_{r["run_id"]}.json'
            if cached.exists() and (OUT/f'direct_{r["run_id"]}.png').exists():
                result=json.loads(cached.read_text());results.append(result);dump(OUT/'results.json',results);print('cached',r['run_id'],flush=True);continue
            start=time.monotonic();extract_raw(r,conn);result=analyze(r);results.append(result)
            dump(OUT/'results.json',results)
            print(r['run_id'],'field',round(result['field_exp']['gamma_Hz'],1),'energy',round(result['connected_energy_exp']['gamma_Hz'],1),
                  'asym_gamma',round(result['asymmetric_field_acf']['gamma_component_Hz'],1),'beta',round(result['asymmetric_field_acf']['beta_Hz'],1),
                  'PSDpeak',round(result['PSD_peak_physical_demod_offset_Hz'],1),'drive_ratio',round(result['on_drive_coherent_power_to_off_variance'],2),'seconds',round(time.monotonic()-start,2),flush=True)
    return results


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--run-id',type=int,action='append');args=parser.parse_args();main(set(args.run_id) if args.run_id else None)
