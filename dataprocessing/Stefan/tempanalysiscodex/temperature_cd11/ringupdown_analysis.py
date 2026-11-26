"""Read-only CD11 ring-up/down and undriven correlation analysis."""
import csv
import json
import sqlite3
import sys
from pathlib import Path
import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.signal import welch
from scipy.optimize import least_squares
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
OUT = HERE / 'ringupdown'
DB = Path(r'D:\databases CD11_D7_C1\CD11_D7_C1.db')


def walk(obj, path=''):
    if isinstance(obj, dict):
        if 'value' in obj and not isinstance(obj['value'], (dict, list)):
            yield path, obj['value']
        for k, v in obj.items():
            if k != 'value':
                yield from walk(v, path + '/' + str(k))
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            yield from walk(v, path + '/' + str(i))


def temperature(ts):
    rows = json.loads((HERE / 'temperature_check.json').read_text())['runs']
    match = next((r for r in rows if abs(r['run_start_utc_s'] - ts) < .01), None)
    return match['T_mean_mK'] if match else None


def load_all(pilot=False):
    OUT.mkdir(exist_ok=True)
    runs = [r for r in json.loads((HERE/'target_runs.json').read_text())
            if 'ring' in r['experiment'].lower() and r['start_local'][:10] in ('2024-10-16', '2024-10-17')]
    chosen = [2786, 2826, 2872, 2902, 2918] if pilot else [r['run_id'] for r in runs]
    inventory = []
    with sqlite3.connect(DB.as_uri()+'?mode=ro', uri=True) as c:
        c.execute('PRAGMA query_only=ON')
        c.row_factory = sqlite3.Row
        for r in runs:
            rid = r['run_id']
            if rid not in chosen:
                continue
            md = dict(c.execute('SELECT * FROM runs WHERE run_id=?', (rid,)).fetchone())
            snap = dict(walk(json.loads(md.pop('snapshot'))))
            settings = {k:v for k,v in snap.items() if
                ('/dc_constant_V' in k) or ('/freq' in k and 'oscs' in k) or
                ('demods' in k and k.rsplit('/',1)[-1] in ('rate','timeconstant','order','freq','oscselect','enable')) or
                ('sigouts1' in k and any(p in k for p in ('/amplitudes','/enables','/on')))}
            md = {k:v for k,v in md.items() if k not in ('run_description', 'parent_datasets', 'guid') and v is not None}
            cache = OUT/f'raw_{rid}.npz'
            if not cache.exists():
                table = '"'+r['result_table_name'].replace('"','""')+'"'
                channels = [np.asarray([tuple(v) for v in c.execute(
                    f'SELECT time_param,{ch} FROM {table} WHERE {ch} IS NOT NULL ORDER BY id')], float)
                    for ch in ('x','y')]
                if not len(channels[0]):
                    print('EMPTY', rid, flush=True);continue
                assert np.array_equal(channels[0][:,0], channels[1][:,0]), 'x/y time bases differ'
                bt = np.asarray([tuple(v) for v in c.execute(
                    f'SELECT time_param,time_since_burst_start FROM {table} WHERE time_since_burst_start IS NOT NULL ORDER BY id')], float)
                assert np.array_equal(channels[0][:,0],bt[:,0])
                np.savez_compressed(cache, t=channels[0][:,0], x=channels[0][:,1], y=channels[1][:,1], burst_t=bt[:,1])
            with np.load(cache) as a:
                t = a['t']; dt = float(np.median(np.diff(t)))
                # Saved offsets join distinct triggered bursts without a visible time gap.
                bt = a['burst_t'] if 'burst_t' in a.files else np.mod(t+.0000001,1.)
                edge = np.flatnonzero((np.diff(t)>1.5*dt)|(np.diff(t)<=0)|(np.diff(bt)<0))+1
                blocks = list(zip(np.r_[0,edge].tolist(), np.r_[edge,len(t)].tolist()))
                entry = {**r, 'T_mK':temperature(r['run_timestamp']), 'metadata':md, 'settings':settings,
                         'dt':dt, 'sampling_Hz':1/dt, 'samples':len(t), 'blocks':blocks,
                         'time_range':[float(t[0]),float(t[-1])]}
                inventory.append(entry)
                print('RUN', rid, entry['T_mK'], len(t), 'fs', round(1/dt,3), 'blocks',
                      [(j-i, round(float(t[i]),5),round(float(t[j-1]),5)) for i,j in blocks], flush=True)
                print('CONFIG', rid, {k.rsplit('/',1)[-1]:v for k,v in settings.items() if
                    ('demods3/' in k or '/ch06/' in k)}, flush=True)
    (OUT/('pilot_inventory.json' if pilot else 'inventory.json')).write_text(json.dumps(inventory,indent=2))
    return inventory


def pilot_plots(inventory):
    for r in inventory:
        with np.load(OUT/f"raw_{r['run_id']}.npz") as a:
            t=a['t']; z=a['x']+1j*a['y']
        fig,ax=plt.subplots(3,1,figsize=(12,8),constrained_layout=True)
        step=max(1,len(t)//30000)
        ax[0].plot(t[::step],abs(z[::step])*1e6,lw=.3)
        ax[0].plot(t,uniform_filter1d(abs(z),size=max(1,int(.01/r['dt'])))*1e6,lw=1)
        for i,j in r['blocks']:
            n=min(j,i+int(.06/r['dt']))
            ax[1].plot((t[i:n]-t[i])*1000,uniform_filter1d(abs(z[i:n]),size=15)*1e6,label=f'{t[i]:.3f}s')
            ax[2].plot((t[i:n]-t[i])*1000,z[i:n].real*1e6,lw=.3)
        ax[0].set(title=f"Run {r['run_id']} | T={r['T_mK']:.2f} mK",ylabel='|x+iy| (uV)',xlabel='Saved time (s)')
        ax[1].set(ylabel='Smoothed |z| (uV)',xlabel='Time from saved block start (ms)');ax[1].legend()
        ax[2].set(ylabel='x (uV)',xlabel='Time from saved block start (ms)')
        fig.savefig(OUT/f"pilot_{r['run_id']}.png",dpi=140);plt.close(fig)


def acf(z, nlag):
    n = 1 << (2*len(z)-1).bit_length()
    f = np.fft.fft(z,n)
    return np.fft.ifft(f*f.conj())[:nlag]/(len(z)-np.arange(nlag))


def quick(inventory):
    rows = json.loads((HERE/'equipartition'/'thermal_area_results.json').read_text())
    print('THERMAL_KEYS',list(rows[0]),flush=True)
    for r in inventory:
        with np.load(OUT/f"raw_{r['run_id']}.npz") as a:
            t=a['t'];z=a['x']+1j*a['y']
        dt=r['dt'];i,j=r['blocks'][1]
        s=z[i+int(.05/dt):j-int(.05/dt)]
        f,p=welch(s-s.mean(),fs=1/dt,nperseg=4096,noverlap=2048,return_onesided=False,scaling='density')
        order=np.argsort(f);f,p=f[order],p[order]
        lag=np.arange(int(.06/dt))*dt
        c=acf(s-s.mean(),len(lag));e=abs(s)**2;ee=acf(e,len(lag)).real/e.mean()**2
        fig,ax=plt.subplots(2,2,figsize=(12,8),constrained_layout=True)
        ax[0,0].semilogy(f,p);ax[0,0].set(xlim=(-3000,3000),ylabel='PSD (V²/Hz)',xlabel='Physical demod frequency (Hz)')
        ax[0,1].plot(lag*1000,abs(c)/c[0].real);ax[0,1].set(xlim=(0,12),ylabel='|g1|',xlabel='Lag (ms)')
        ax[1,0].plot(lag*1000,ee);ax[1,0].axhline(1,color='k',ls='--');ax[1,0].set(xlim=(0,12),ylabel='Raw <EE> / <E>²',xlabel='Lag (ms)')
        ax[1,1].plot((t[i:i+int(.025/dt)]-t[i])*1000,z[i:i+int(.025/dt)].real*1e6,label='x')
        ax[1,1].plot((t[i:i+int(.025/dt)]-t[i])*1000,z[i:i+int(.025/dt)].imag*1e6,label='y')
        ax[1,1].set(ylabel='Quadratures (uV)',xlabel='Ring-down block time (ms)');ax[1,1].legend()
        fig.suptitle(f"Run {r['run_id']} | T={r['T_mK']:.2f} mK | off RMS {np.std(s)*1e6:.2f} uV")
        fig.savefig(OUT/f"quick_{r['run_id']}.png",dpi=130);plt.close(fig)
        print('QUICK',r['run_id'],'peak',f[np.argmax(p)],'PSD/median',p.max()/np.median(p),'acf4',abs(c[4])/c[0].real,
              'E0',ee[0],'delta_x_std_uV',np.std(np.diff(s.real))*1e6,flush=True)


def exp_fit(t,y,start=.0003,end=.012,energy=False):
    keep=(t>=start)&(t<=end)
    tt=t[keep]*1000; yy=np.asarray(y)[keep]
    model=lambda q:q[0]*np.exp(-tt/q[1])+q[2]
    fits=[]
    base=float(np.mean(yy[-max(5,len(yy)//5):]))
    for tau in (.4,1.,3.,10.):
        fit=least_squares(lambda q:model(q)-yy,[min(20,max(.002,float(yy[0]-base))),tau,np.clip(base,-1.9,9.9)],
                          bounds=([0,.03,-2],[30,100,10]),x_scale=[.1,1,.1],max_nfev=1200)
        fits.append(fit)
    fit=min(fits,key=lambda ff:sum(ff.fun**2));A,tau,b=fit.x
    noise=float(np.std(yy[-max(5,len(yy)//3):]))
    flags=[]
    if tau<.035 or tau>30:flags.append('decay outside resolvable window')
    if A*np.exp(-tt[0]/tau)<3*noise:flags.append('weak decay relative to correlation scatter')
    if b<-.1 or b>1.2:flags.append('unphysical fitted offset')
    return dict(amplitude=float(A),tau_ms=float(tau),offset=float(b),rms=float(np.std(fit.fun)),
                gamma_Hz=float(1000/((4 if energy else 2)*np.pi*tau)),
                start_ms=start*1000,end_ms=end*1000,flags=flags)


def lor(f,H,fc,g,b):
    return b+H/(1+((f-fc)/g)**2)


def psd_fit(f,p):
    keep=(abs(f)<1500)&(abs(f)>8)
    x=f[keep];y=p[keep]
    scale=float(np.median(p[(abs(f)>1500)&(abs(f)<3000)]))
    y=y/scale
    search=abs(f)<600
    smooth=uniform_filter1d(p,15)
    center=float(f[np.flatnonzero(search)[np.argmax(smooth[search])]])
    def dev(q):
        m=lor(x,*q);r=y/m
        return np.sign(r-1)*np.sqrt(np.maximum(0,2*(r-np.log(r)-1)))
    fits=[]
    for g in (40,100,300):
        fit=least_squares(dev,[min(9000,max(1,float(smooth[search].max()/scale-1))),center,g,1],
              bounds=([0,-800,5,.1],[10000,800,1500,10]),x_scale=[10,100,100,1],max_nfev=1600)
        fits.append(fit)
    fit=min(fits,key=lambda q:sum(q.fun**2));H,fc,g,b=fit.x
    flags=[]
    if H/b<1:flags.append('broad mechanical line not resolved above floor')
    if g<5.2 or g>1498 or abs(fc)>798:flags.append('Lorentzian parameter boundary')
    return dict(height_V2_Hz=float(H*scale),center_Hz=float(fc),gamma_Hz=float(g),
                floor_V2_Hz=float(b*scale),contrast=float(H/b),flags=flags)


def direct_fit(u,z,off_mean,off_var,t0,lower=.0005,upper=.015):
    keep=(u>=t0+lower)&(u<=t0+upper)
    tt=(u[keep]-t0)*1000
    power=abs(z[keep]-off_mean)**2
    scale=max(float(np.percentile(power,90)),off_var)
    yy=power/scale;floor=off_var/scale
    def model(q):return q[0]*np.exp(-2*tt/q[1])+floor
    fits=[]
    for tau in (1,3,8):
        fit=least_squares(lambda q:model(q)-yy,[max(.1,float(yy[:5].mean()-floor)),tau],
             bounds=([0,.05],[100,50]),x_scale=[1,3],max_nfev=1000)
        fits.append(fit)
    fit=min(fits,key=lambda q:sum(q.fun**2));A,tau=fit.x
    err=float(np.sqrt(np.mean(fit.fun**2)))
    flags=[]
    if tau<.15 or tau>30:flags.append('decay outside resolvable window')
    if A<2*floor:flags.append('weak initial excess above undriven power')
    return dict(tau_ms=float(tau),gamma_Hz=float(1000/(2*np.pi*tau)),amplitude2_V2=float(A*scale),
                floor_V2=float(off_var),rms_relative=err,start_ms=lower*1000,end_ms=upper*1000,
                t0_s=t0,flags=flags)


def gaussian_reference(z,nlag):
    v=z-z.mean();C=acf(v,nlag);z0=z.mean();size=1<<(2*len(z)-1).bit_length()
    fx=np.fft.fft(v.real,size);fy=np.fft.fft(v.imag,size);den=len(z)-np.arange(nlag)
    cxx=np.fft.ifft(fx*fx.conj())[:nlag].real/den
    cyy=np.fft.ifft(fy*fy.conj())[:nlag].real/den
    cxy=np.fft.ifft(fy*fx.conj()+fx*fy.conj())[:nlag].real/den
    D=cxx-cyy+1j*cxy
    return 1+(abs(C)**2+abs(D)**2+2*abs(z0)**2*C.real+2*np.real(z0.conjugate()**2*D))/np.mean(abs(z)**2)**2


def band_energy(off,dt,center,nlag,sigma):
    freq=np.fft.fftfreq(len(off),dt)
    z=np.fft.ifft(np.fft.fft(off)*np.exp(-.5*((freq-center)/sigma)**2))
    trim=int(.025/dt);z=z[trim:-trim]
    e=abs(z)**2
    raw=acf(e,nlag).real/e.mean()**2
    gauss=gaussian_reference(z,nlag)
    lag=np.arange(nlag)*dt
    fit=exp_fit(lag,raw,start=max(4*dt,3/(2*np.pi*sigma)),energy=True)
    extra=exp_fit(lag,raw-gauss,start=max(4*dt,3/(2*np.pi*sigma)),energy=True)
    return raw,gauss,fit,extra


def switch_time(u,z,on_mean,off_mean,up=False):
    delta=on_mean-off_mean
    projection=np.real((z-off_mean)*delta.conjugate())/abs(delta)**2
    smooth=uniform_filter1d(projection,size=5)
    state=(smooth>.6) if up else (smooth<.4)
    n=5
    persistent=np.convolve(state.astype(int),np.ones(n,dtype=int),'valid')>=n
    candidates=np.flatnonzero(persistent & (u[:len(persistent)]<.03))
    return float(u[candidates[0]]) if len(candidates) else 0.


def analyse(inventory):
    thermal=json.loads((HERE/'equipartition'/'thermal_area_results.json').read_text())
    details={r['run_id']:r for r in json.loads((HERE/'run_details.json').read_text())}
    results=[]
    for r in inventory:
        rid=r['run_id'];dt=r['dt'];md=r['metadata']
        with np.load(OUT/f'raw_{rid}.npz') as a:
            t=a['t'];z=a['x']+1j*a['y']
        gate=next(v for k,v in r['settings'].items() if '/ch06/' in k)
        candidates=[s for s in thermal if s['status']=='analysed' and
            abs(s['snapshot_ch06_V']-gate)<=5e-6 and abs(s['T_spectrum_mK']-r['T_mK'])<max(2,.015*r['T_mK']) and
            abs(details[s['spectrum_run']]['metadata']['run_timestamp']-r['run_timestamp'])<5400]
        refs=[]
        for s in candidates:
            gammas=[v['gamma_HWHM_Hz']/2 for v in s['slice_background_fits']]
            refs.append(dict(number=s['spectrum_number'],run=s['spectrum_run'],T_mK=s['T_spectrum_mK'],
                             gamma_Hz=float(np.mean(gammas)),gamma_SD_Hz=float(np.std(gammas,ddof=1)),
                             minutes_before=(r['run_timestamp']-details[s['spectrum_run']]['metadata']['run_timestamp'])/60))
        i,j=r['blocks'][1];u=t[i:j]-t[i];down=z[i:j]
        good=(u>=.05)&(u<=.95);off=down[good]
        nlag=int(.06/dt)+1;lag=np.arange(nlag)*dt
        C=acf(off-off.mean(),nlag);g1=C/C[0].real
        E=abs(off)**2;EE=acf(E,nlag).real/E.mean()**2
        xx=acf(off.real**2,nlag).real/np.mean(off.real**2)**2
        yy=acf(off.imag**2,nlag).real/np.mean(off.imag**2)**2
        f,p=welch(off-off.mean(),fs=1/dt,nperseg=4096,noverlap=2048,return_onesided=False,scaling='density')
        order=np.argsort(f);f,p=f[order],p[order]
        band_ratio=float(np.median(p[(abs(f)>1500)&(abs(f)<2500)])/np.median(p[(abs(f)>30)&(abs(f)<100)]))
        filtered=band_ratio<1e-5
        lf=psd_fit(f,p)
        qf=exp_fit(lag,abs(g1),start=max(4*dt,.0003))
        ef=exp_fit(lag,EE,energy=True,start=max(4*dt,.0003))
        gaussian=gaussian_reference(off,nlag)
        on0,on1=r['blocks'][0]
        on_mean=z[on0+int(.1/dt):on1-int(.05/dt)].mean()
        metadata_t0=float(md['gate_off_time_1']-md['post_trig_time_2'])
        t0=switch_time(u,down,on_mean,off.mean())
        df=direct_fit(u,down,off.mean(),np.var(off),t0)
        windows=[direct_fit(u,down,off.mean(),np.var(off),t0,lo,hi) for lo,hi in [(.0015,.012),(.0025,.018)]]
        rate_spread=max(v['gamma_Hz'] for v in windows+[df])/min(v['gamma_Hz'] for v in windows+[df])
        if rate_spread>1.8:df['flags'].append('ringdown rate changes strongly with fit window')
        out=dict(run=rid,T_mK=r['T_mK'],gate_V=gate,filtered=filtered,PSD_band_ratio=band_ratio,
                 ref_spectra=refs,PSD=lf,field=qf,energy=ef,ringdown=df,ringdown_windows=windows,
                 energy_zero_lag=float(EE[0]),off_samples=len(off),off_mean_real=float(off.mean().real),
                 off_mean_imag=float(off.mean().imag),off_RMS_V=float(np.std(off)),
                 field_mode_fraction=float(abs(g1[4])),sampling_Hz=1/dt)
        out['metadata_switch_delay_s']=metadata_t0
        out['ringup']=[]
        for block in (0,2):
            bi,bj=r['blocks'][block];uz=t[bi:bj]-t[bi];zz=z[bi:bj]
            steady=zz[(uz>.1)&(uz<.95)]
            tu=switch_time(uz,zz,steady.mean(),off.mean(),up=True)
            upfit=direct_fit(uz,zz,steady.mean(),np.var(steady),tu)
            if abs(zz[:max(3,int(.001/dt))].mean()-steady.mean())<np.std(steady):
                upfit['flags'].append('no resolved initial ring-up transient')
            upfit['block']=block
            out['ringup'].append(upfit)
        arrays={}
        if not filtered and not lf['flags']:
            out['band_energy']={}
            for sigma in (600,1800):
                raw,gg,bfit,extra=band_energy(off,dt,lf['center_Hz'],nlag,sigma)
                out['band_energy'][str(sigma)]={'raw_fit':bfit,'excess_fit':extra}
                arrays[f'energy_{sigma}']=raw;arrays[f'gaussian_{sigma}']=gg
        if filtered:
            for name in ['PSD','field','energy','ringdown']:
                out[name]['flags'].append('strong low-pass response; mechanical damping not resolved')
        results.append(out)
        np.savez_compressed(OUT/f'processed_{rid}.npz',lag=lag,g1=g1,EE=EE,EXX=xx,EYY=yy,gaussian=gaussian,
                            f=f,PSD=p,down_time=u,down_z=down,**arrays)
        (OUT/'results.json').write_text(json.dumps(results,indent=2))
        print('FIT',rid,'T',round(r['T_mK'],2),'filtered',filtered,'PSD',round(lf['gamma_Hz'],1),
              'field',round(qf['gamma_Hz'],1),'energy',round(ef['gamma_Hz'],1),'ring',round(df['gamma_Hz'],1),
              'refs',[(v['number'],round(v['gamma_Hz'],1)) for v in refs],
              'flags',{k:out[k]['flags'] for k in ['PSD','field','energy','ringdown']},flush=True)
    return results


if __name__ == '__main__':
    inv = (json.loads((OUT/'inventory.json').read_text()) if any(a in sys.argv for a in ['--quick','--analyse']) else load_all('--pilot' in sys.argv))
    if '--pilot' in sys.argv:
        pilot_plots(inv)
    if '--quick' in sys.argv:
        quick([r for r in inv if r['run_id'] in [2786,2826,2872,2902,2918]])
    if '--analyse' in sys.argv:
        analyse(inv)
