"""Physical drive-proxy switching audit from the two already cached raw runs."""
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter1d

OUT=Path(__file__).resolve().parent


def build():
    results=[]
    for rid in [218,219]:
        r=json.loads((OUT/'records'/f'{rid}.json').read_text());a=np.load(OUT/f'raw_{rid}.npz')
        fs=r['saved_fs_Hz'];on=[];off=[];bursts=[];curves={}
        lows=[];highs=[]
        for b in r['bursts']:
            first,last=b['first_index'],b['last_index'];t=a['burst_t'][first:last]
            proxy=a['x_proxy'][first:last]+1j*a['y_proxy'][first:last]
            late=abs(proxy[(t>.05)&(t<.95)]).mean();lows.append(float(late))
        threshold=(min(lows)+max(lows))/2.
        for i,b in enumerate(r['bursts']):
            first,last=b['first_index'],b['last_index'];t=a['burst_t'][first:last]
            proxy=a['x_proxy'][first:last]+1j*a['y_proxy'][first:last]
            z=a['x'][first:last]+1j*a['y'][first:last]
            smooth=gaussian_filter1d(abs(proxy),max(1.,fs*.00006))
            settled=bool(lows[i]>threshold);early=bool(np.median(smooth[t<.0002])>threshold)
            # A visible threshold crossing provides relative physical timing;
            # an already-settled first sample cannot establish earlier timing.
            changed=np.flatnonzero(np.diff(smooth>threshold)!=0)+1
            changed=[j for j in changed if t[j]<.025 and bool(smooth[j]>threshold)==settled]
            edge=None if not changed else float(t[changed[0]])
            mean=z[(t>.05)&(t<.95)].mean()
            (on if settled else off).append(mean)
            bursts.append(dict(burst_index=i,settled_proxy_state='ON' if settled else 'OFF',
                    initial_proxy_state='ON' if early else 'OFF',proxy_transition_saved_s=edge,
                    transition_observed=edge is not None,
                    mechanical_settled_complex_mean_V=[float(mean.real),float(mean.imag)],
                    note='Proxy is used only as a drive marker, never as motion. No observed crossing means earlier switch timing is unrecorded.'))
            near=t<.035;step=max(1,int(fs*.0001));label=str(i)
            curves[f'burst{label}_time_s']=t[near][::step]
            curves[f'burst{label}_proxy_amplitude_V']=smooth[near][::step]
            curves[f'burst{label}_mechanical_distance_power_V2']=abs(z[near][::step]-mean)**2
        offmean=np.mean(off)
        D=float(np.mean([abs(z-offmean)**2 for z in on]))
        command=[]
        m=r['metadata']
        for i in range(1,6):
            switch=m.get(f'gate_on_time_{(i+1)//2}') if i%2 else m.get(f'gate_off_time_{i//2}')
            trigger=m.get(f'post_trig_time_{i}')
            if switch is not None and trigger is not None:command.append(float(switch-trigger))
        results.append(dict(run_id=rid,temperature_snapshot_mK=r['temperature_snapshot_mK'],
                mechanical_demod=4,proxy_demod=5,bursts=bursts,
                exact_complex_ON_minus_OFF_drive_V2=D,
                command_wallclock_delay_after_trigger_s=command,
                note='Wall-clock command delays cannot be substituted for relative saved proxy edges because DAQ read/trigger association and read-before-trigger latency differ.'))
        np.savez_compressed(OUT/f'proxy_audit_{rid}.npz',**curves)
    result=dict(status='complete',records=results)
    (OUT/'proxy_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    return result


if __name__=='__main__':
    print(json.dumps(build(),indent=2))
