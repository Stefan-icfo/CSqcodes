"""Read-only analysis of six 160 MHz ringup/down records, 2 January 2025."""
import importlib.util
import json
import sqlite3
import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.optimize import least_squares
from scipy.signal import welch

HERE = Path(__file__).resolve().parent
DB = Path(r'D:\databases CD11_D7_C1\CD11_D7_C1_part2.db')
RUNS = list(range(1978, 1984))

# This old module defines helpers only; its database analysis is __main__ guarded.
spec = importlib.util.spec_from_file_location('prior_ring_helpers', HERE.parents[1] / 'temperature_cd11' / 'ringupdown_analysis.py')
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
acf, exp_fit, gaussian_reference = old.acf, old.exp_fit, old.gaussian_reference


def load_all():
    rows = json.loads((HERE.parent / 'inventory' / 'ringupdown_metadata.json').read_text())
    temps = {r['run_id']:r for r in json.loads((HERE.parent / 'temperature' / 'per_run_temperatures.json').read_text())}
    inventory = []
    with sqlite3.connect(DB.as_uri() + '?mode=ro', uri=True) as c:
        c.execute('PRAGMA query_only=ON')
        for row in rows:
            rid = row['run_id']
            if rid not in RUNS:
                continue
            cached = HERE / f'raw_{rid}.npz'
            table = '"' + row['result_table_name'].replace('"', '""') + '"'
            if not cached.exists():
                arrays = {}
                for channel in ('x', 'y', 'time_since_burst_start'):
                    arrays[channel] = np.asarray(c.execute(f'SELECT time_param,"{channel}" FROM {table} WHERE "{channel}" IS NOT NULL ORDER BY id').fetchall(), float)
                assert np.array_equal(arrays['x'][:,0], arrays['y'][:,0])
                assert np.array_equal(arrays['x'][:,0], arrays['time_since_burst_start'][:,0])
                np.savez_compressed(cached, t=arrays['x'][:,0], x=arrays['x'][:,1], y=arrays['y'][:,1], burst_t=arrays['time_since_burst_start'][:,1])
            a = np.load(cached)
            t, bt = a['t'], a['burst_t']
            dt = float(np.median(np.diff(t)))
            edges = np.flatnonzero((np.diff(t)>1.5*dt) | (np.diff(t)<=0) | (np.diff(bt)<0)) + 1
            blocks = list(zip(np.r_[0,edges].tolist(),np.r_[edges,len(t)].tolist()))
            assert len(blocks) == 3
            counts = dict(zip(('x','y','burst_t','rows'),c.execute(f'SELECT COUNT(x),COUNT(y),COUNT(time_since_burst_start),COUNT(*) FROM {table}').fetchone()))
            assert counts['x'] == counts['y'] == counts['burst_t'] == len(t)
            settings = row['snapshot_values']
            demod = {k.rsplit('.',1)[-1]:v for k,v in settings.items() if 'zurich_demods3.parameters' in k}
            gate = next(v for k,v in settings.items() if k.endswith('.ch06.parameters.dc_constant_V'))
            entry = dict(run_id=rid, database=str(DB), table=row['result_table_name'], counts=counts,
                run_timestamp=row['run_timestamp'], start_local=row['start_local'],
                temperature=temps[rid], T_mK=temps[rid]['T_mean_mK'], metadata=row['metadata'],
                demod3=demod, gate_V=gate, dt_s=dt, sampling_Hz=1/dt,
                metadata_sampling_ratio=(1/dt)/float(demod['rate']),
                sample_interval_max_fractional_error=float(np.max(abs(np.diff(t)-dt))/dt),
                burst_blocks=blocks, samples=len(t),
                burst_durations_s=[float((j-i)*dt) for i,j in blocks],
                filter_3db_Hz=float(np.sqrt(2**(1/demod['order'])-1)/(2*np.pi*demod['timeconstant'])),
                nominal_mechanical_frequency_Hz=float(row['metadata']['center_freq']),
                probe_frequency_Hz=float(row['metadata']['probe_freq']))
            entry['coherent_drive_demod_offset_Hz']=float(row['metadata']['center_freq']-row['metadata']['probe_freq']-row['metadata']['rlc_freq'])
            inventory.append(entry)
            print('CACHED',rid,len(t),blocks,'fs',round(1/dt,3),'T',round(entry['T_mK'],3),flush=True)
    (HERE/'inventory.json').write_text(json.dumps(inventory,indent=2))
    return inventory


def psd_fit(f, p):
    keep=(abs(f)<1500)&(abs(f)>8)
    x=f[keep]
    floor=float(np.median(p[(abs(f)>1800)&(abs(f)<3000)]))
    y=p[keep]/floor
    smooth=uniform_filter1d(p,15)
    search=(abs(f)<800)&(abs(f)>8)
    center=float(f[np.flatnonzero(search)[np.argmax(smooth[search])]])
    def dev(q):
        model=q[3]+q[0]/(1+((x-q[1])/q[2])**2)
        ratio=y/model
        return np.sign(ratio-1)*np.sqrt(np.maximum(0,2*(ratio-np.log(ratio)-1)))
    fits=[]
    for g in (30,100,300,700):
        fit=least_squares(dev,[max(.1,float(smooth[search].max()/floor-1)),center,g,1],
            bounds=([0,-1000,4,.05],[10000,1000,1500,10]),x_scale=[10,100,100,1],max_nfev=1800)
        fits.append(fit)
    fit=min(fits,key=lambda q:sum(q.fun**2))
    H,center,gamma,bg=fit.x
    flags=[]
    if H/bg<1:
        flags.append('peak height below broadband floor; linewidth model-sensitive')
    if gamma<4.2 or gamma>1498 or abs(center)>998:
        flags.append('Lorentzian parameter boundary')
    return dict(height_V2_Hz=float(H*floor),center_Hz=float(center),gamma_HWHM_Hz=float(gamma),
        floor_V2_Hz=float(bg*floor),height_over_floor=float(H/bg),
        full_Lorentzian_area_V2=float(np.pi*H*floor*gamma),
        fit_window_Hz=[-1500,1500],excluded_DC_Hz=8,flags=flags,
        rss_whittle_deviance=float(sum(fit.fun**2)))


def stationary_curves(off, dt, center=None, sigma=None):
    if sigma is not None:
        f=np.fft.fftfreq(len(off),dt)
        off=np.fft.ifft(np.fft.fft(off)*np.exp(-.5*((f-center)/sigma)**2))
        trim=int(.025/dt)
        off=off[trim:-trim]
    nlag=int(.06/dt)+1
    lag=np.arange(nlag)*dt
    dz=off-off.mean()
    c=acf(dz,nlag)
    g1=c/c[0].real
    energy=off.real**2+off.imag**2
    ee=acf(energy,nlag).real/energy.mean()**2
    gaussian=gaussian_reference(off,nlag)
    connected=(ee-1)/(ee[0]-1)
    x2=off.real**2
    y2=off.imag**2
    xx=acf(x2,nlag).real/x2.mean()**2
    yy=acf(y2,nlag).real/y2.mean()**2
    return dict(lag=lag,g1=g1,EE=ee,gaussian=gaussian,connected_energy=connected,
                EXX=xx,EYY=yy,mean_energy_V2=float(energy.mean()),
                mean_z=complex(off.mean()),samples=len(off)),off


def gaussian_field_fit(lag,g1):
    mask=(lag>=.0003)&(lag<=.012)
    t=lag[mask]*1000
    y=np.abs(g1[mask])
    fits=[]
    for tau in (1,3,10):
        fit=least_squares(lambda q:q[0]*np.exp(-(t/q[1])**2)+q[2]-y,
            [.15,tau,.01],bounds=([0,.03,-.2],[2,100,1]),max_nfev=1000)
        fits.append(fit)
    best=min(fits,key=lambda q:sum(q.fun**2))
    return dict(amplitude=float(best.x[0]),tau_ms=float(best.x[1]),offset=float(best.x[2]),rss=float(sum(best.fun**2)))


def direct_transient(u,z,off_mean,off_var,on_mean,up=False):
    # Detect switch from the measured projection, not software-wallclock delays.
    delta=on_mean-off_mean
    if abs(delta)**2 < .2*off_var:
        return dict(resolved=False,flags=['driven coherent displacement unresolved above undriven noise'])
    projection=np.real((z-off_mean)*delta.conjugate())/abs(delta)**2
    projection=uniform_filter1d(projection,size=5)
    state=(projection>.6) if up else (projection<.4)
    persistent=np.convolve(state.astype(int),np.ones(5,dtype=int),'valid')>=5
    candidates=np.flatnonzero(persistent & (u[:len(persistent)]<.04))
    t0=float(u[candidates[0]]) if len(candidates) else 0.0
    background=on_mean if up else off_mean
    floor=np.var(z[(u>.1)&(u<.95)]) if up else off_var
    fits=[old.direct_fit(u,z,background,floor,t0,lo,hi) for lo,hi in ((.0005,.015),(.0015,.012),(.0025,.018))]
    width_ratio=max(f['gamma_Hz'] for f in fits)/min(f['gamma_Hz'] for f in fits)
    flags=list(fits[0]['flags'])
    if width_ratio>1.8:
        flags.append('strong fit-window dependence')
    initial=z[(u>=t0)&(u<=t0+.002)]
    if len(initial) and abs(initial.mean()-background)**2 < floor:
        flags.append('initial transient below single-record noise')
    return dict(resolved=not flags,primary=fits[0],window_checks=fits[1:],window_rate_ratio=width_ratio,
                switch_s=t0,coherent_driven_power_V2=float(abs(delta)**2),flags=flags)


def analyse(inventory):
    results=[]
    for r in inventory:
        rid=r['run_id'];dt=r['dt_s']
        a=np.load(HERE/f'raw_{rid}.npz')
        z=a['x']+1j*a['y']
        i,j=r['burst_blocks'][1]
        u=a['t'][i:j]-a['t'][i]
        down=z[i:j]
        off=down[(u>=.05)&(u<=.95)]
        f,p=welch(off-off.mean(),fs=1/dt,nperseg=4096,noverlap=2048,return_onesided=False,scaling='density')
        idx=np.argsort(f);f,p=f[idx],p[idx]
        psd=psd_fit(f,p)
        full,_=stationary_curves(off,dt)
        lag=full['lag']
        field=exp_fit(lag,abs(full['g1']),start=max(4*dt,.0003))
        raw_energy=exp_fit(lag,full['EE'],start=max(4*dt,.0003),energy=True)
        gauss=gaussian_field_fit(lag,full['g1'])
        field['rss']=float(np.sum((field['amplitude']*np.exp(-lag[(lag>=.0003)&(lag<=.012)]*1000/field['tau_ms'])+field['offset']-abs(full['g1'][(lag>=.0003)&(lag<=.012)]))**2))
        field['gaussian_shape_rss_over_exponential']=gauss['rss']/field['rss']
        band={};arrays={k:v for k,v in full.items() if isinstance(v,np.ndarray)}
        for sigma in (600,1800):
            curves,band_z=stationary_curves(off,dt,psd['center_Hz'],sigma)
            begin=max(4*dt,3/(2*np.pi*sigma))
            fits=[exp_fit(lag,curves['EE'],start=begin,end=end,energy=True) for end in (.012,.008,.020)]
            extras=exp_fit(lag,curves['EE']-curves['gaussian'],start=begin,end=.012,energy=True)
            band[str(sigma)]=dict(primary=fits[0],window_checks=fits[1:],excess_above_Isserlis_fit=extras,
                energy_zero_lag=float(curves['EE'][0]),mean_energy_V2=curves['mean_energy_V2'],
                filter_sigma_Hz=sigma,post_filter_trim_ms=25,
                raw_minus_Isserlis_at_2ms=float(np.interp(.002,lag,curves['EE']-curves['gaussian'])))
            for name in ('EE','gaussian','connected_energy','EXX','EYY','g1'):
                arrays[f'{name}_{sigma}']=curves[name]
        drive_offset=float(r['metadata']['center_freq']-r['metadata']['probe_freq']-r['metadata']['rlc_freq'])
        rotated_down=down*np.exp(-2j*np.pi*drive_offset*u)
        rotated_off=rotated_down[(u>=.05)&(u<=.95)]
        on=[];ringups=[];power_means=[]
        for block in (0,2):
            bi,bj=r['burst_blocks'][block]
            uz=a['t'][bi:bj]-a['t'][bi]
            zz=z[bi:bj]*np.exp(-2j*np.pi*drive_offset*uz)
            steady=zz[(uz>.1)&(uz<.95)]
            on_mean=steady.mean();on.append(on_mean)
            power_means.append(float(np.mean(abs(steady)**2)))
            ringups.append(dict(block=block,**direct_transient(uz,zz,rotated_off.mean(),np.var(rotated_off),on_mean,up=True)))
        downfit=direct_transient(u,rotated_down,rotated_off.mean(),np.var(rotated_off),on[0],up=False)
        ncheck=20
        direct=np.array([np.vdot(off[:len(off)-k]-off.mean(),off[k:]-off.mean())/(len(off)-k) for k in range(ncheck)])
        assert np.max(abs(direct-acf(off-off.mean(),ncheck))) < max(1e-25,1e-11*np.var(off))
        energy=off.real**2+off.imag**2
        assert np.isclose(full['EE'][0],np.mean(energy**2)/np.mean(energy)**2,rtol=1e-12)
        arrays.update(f=f,PSD=p,down_t=u,down_z=down,all_t=a['t'],all_z=z)
        np.savez_compressed(HERE/f'processed_{rid}.npz',**arrays)
        row=dict(run_id=rid,T_mK=r['T_mK'],gate_V=r['gate_V'],samples=r['samples'],sampling_Hz=r['sampling_Hz'],
            off_samples=len(off),off_trim_ms=[50,50],PSD=psd,field=field,field_gaussian_fit=gauss,
            raw_energy=raw_energy,band_energy=band,ringdown=downfit,ringup=ringups,
            raw_energy_zero_lag=float(full['EE'][0]),
            broadband_raw_minus_Isserlis_at_2ms=float(np.interp(.002,lag,full['EE']-full['gaussian'])),
            off_mean_real_V=float(off.mean().real),off_mean_imag_V=float(off.mean().imag),
            off_variance_V2=float(np.var(off)),
            drive_demod_offset_Hz=drive_offset,
            steady_driven_power_V2=power_means,
            steady_undriven_power_V2=float(np.mean(abs(off)**2)),
            PSD_integral_over_variance=float(np.sum(p)*(f[1]-f[0])/np.var(off)),
            coherent_driven_power_over_off_variance=[float(abs(v-rotated_off.mean())**2/np.var(rotated_off)) for v in on],
            numerical_checks=dict(own_channel_time_indices=True,burst_boundaries_respected=True,
                field_fft_matches_direct=True,raw_energy_zero_lag_identity=True))
        results.append(row)
        (HERE/'results.json').write_text(json.dumps(results,indent=2))
        print('FIT',rid,'PSD',round(psd['gamma_HWHM_Hz'],1),'contrast',round(psd['height_over_floor'],2),
            'field',round(field['gamma_Hz'],1),'raw E',round(raw_energy['gamma_Hz'],1),'band600',round(band['600']['primary']['gamma_Hz'],1),
            'band1800',round(band['1800']['primary']['gamma_Hz'],1),'direct',downfit['flags'],flush=True)
    return results


def summary(results,inventory):
    values={}
    for name,getter in (
        ('PSD_HWHM_Hz',lambda r:r['PSD']['gamma_HWHM_Hz']),
        ('field_HWHM_equivalent_Hz',lambda r:r['field']['gamma_Hz']),
        ('raw_energy_HWHM_equivalent_Hz',lambda r:r['raw_energy']['gamma_Hz']),
        ('band600_energy_HWHM_equivalent_Hz',lambda r:r['band_energy']['600']['primary']['gamma_Hz']),
        ('band1800_energy_HWHM_equivalent_Hz',lambda r:r['band_energy']['1800']['primary']['gamma_Hz']),
    ):
        data=[getter(r) for r in results]
        values[name]=dict(mean=float(np.mean(data)),SD_across_six_off_bursts=float(np.std(data,ddof=1)),
            min=float(min(data)),max=float(max(data)),values=data)
    result=dict(database=str(DB),nonempty_run_ids=RUNS,empty_run_ids=list(range(1971,1978)),
        T_mean_mK=float(np.mean([r['T_mK'] for r in results])),T_range_mK=[float(min(r['T_mK'] for r in results)),float(max(r['T_mK'] for r in results))],
        mechanical_frequency_Hz=inventory[0]['nominal_mechanical_frequency_Hz'],
        total_saved_quadrature_samples=sum(r['samples'] for r in results),
        total_undriven_retained_samples=sum(r['off_samples'] for r in results),
        summary=values,
        prior_cold_spectrum_reference=[
            dict(run_id=1969,physical_HWHM_Hz=113.2),
            dict(run_id=1984,physical_HWHM_Hz=106.2),
            dict(run_id=1986,physical_HWHM_Hz=108.4)],
        PSD_Q_from_mean_linewidth=float(inventory[0]['nominal_mechanical_frequency_Hz']/(2*values['PSD_HWHM_Hz']['mean'])),
        PSD_Q_range_across_six_records=[float(inventory[0]['nominal_mechanical_frequency_Hz']/(2*values['PSD_HWHM_Hz'][k])) for k in ('max','min')],
        interpretation='The six off-burst PSD widths agree with the cold thermal-spectrum fits. Field exponential rates are somewhat higher. Band-energy rates are lower but filter-sensitive, with large record scatter and excess above the measured-field Isserlis reference. Direct transient fits are unstable even after drive-phase rotation; no direct mechanical Q is retained. Raw x²+y² energy is preserved before correlation; connected diagnostics are derived afterward and cached separately. These cold-only rings cannot establish an absolute mode temperature or temperature dependence.',
        rate_conventions=dict(field_gamma='1/(2*pi*tau_A)',energy_gamma='1/(4*pi*tau_E)',Q='f_mode/(2*gamma)',PSD='Physical HWHM from real saved time intervals; no spectrum-axis conversion is applied.'))
    (HERE/'summary.json').write_text(json.dumps(result,indent=2))
    print('SUMMARY',json.dumps(result['summary'],indent=2),flush=True)
    return result


def refresh_frequency_metadata():
    """Correct f_mode/Q from the cached oscillator snapshot without refitting."""
    inv=json.loads((HERE/'inventory.json').read_text())
    source=json.loads((HERE.parent/'inventory'/'ringupdown_metadata.json').read_text())
    source={r['run_id']:r for r in source}
    for row in inv:
        metadata=row['metadata']
        snapshot=source[row['run_id']]['snapshot_values']
        oscillator1=next(v for k,v in snapshot.items() if k.endswith('zurich_oscs1.parameters.freq'))
        assert abs(float(oscillator1)-float(metadata['center_freq']))<1e-8
        row['nominal_mechanical_frequency_Hz']=float(metadata['center_freq'])
        row['probe_frequency_Hz']=float(metadata['probe_freq'])
        row['frequency_provenance']='Mechanical frequency is center_freq, matching Zurich oscillator1; probe_freq is the RF probe/oscillator0.'
    (HERE/'inventory.json').write_text(json.dumps(inv,indent=2))
    summary(json.loads((HERE/'results.json').read_text()),inv)
    print('Frequency corrected from verified snapshot oscs1:',inv[0]['nominal_mechanical_frequency_Hz'],flush=True)


if __name__=='__main__' and '--refresh-frequency' in sys.argv:
    refresh_frequency_metadata()
elif __name__=='__main__':
    inv=load_all() if not (HERE/'inventory.json').exists() else json.loads((HERE/'inventory.json').read_text())
    if '--cache-only' not in sys.argv:
        rows=analyse(inv)
        summary(rows,inv)
