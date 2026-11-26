import json
from pathlib import Path
import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.signal import welch
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
inventory=json.loads((HERE/'inventory.json').read_text())
for r in inventory:
    a=np.load(HERE/f"raw_{r['run_id']}.npz")
    z=a['x']+1j*a['y'];dt=r['dt_s']
    fig,axes=plt.subplots(2,3,figsize=(13.5,7.5),constrained_layout=True)
    print('RUN',r['run_id'])
    for k,(i,j) in enumerate(r['burst_blocks']):
        u=a['t'][i:j]-a['t'][i];zz=z[i:j]
        steady=zz[(u>.1)&(u<.95)]
        f,p=welch(steady-steady.mean(),fs=1/dt,nperseg=8192,noverlap=4096,return_onesided=False)
        order=np.argsort(f);f,p=f[order],p[order]
        axes[0,k].plot(u*1000,uniform_filter1d(abs(zz)**2,size=60)*1e12,lw=.8)
        axes[0,k].set(xlim=(0,60),xlabel='Burst time (ms)',ylabel='Smoothed |z|² (µV²)',title=['First driven','Undriven','Second driven'][k])
        axes[1,k].semilogy(f,p)
        axes[1,k].set(xlim=(-1500,1500),xlabel='Physical frequency (Hz)',ylabel='PSD (V²/Hz)')
        print(k,'raw power',np.mean(abs(steady)**2),'mean_z_abs',abs(steady.mean()),'PSD top',f[np.argmax(p)],p.max(),flush=True)
    fig.suptitle(f"run_id={r['run_id']} | T={r['T_mK']:.3f} mK")
    fig.savefig(HERE/f"pilot_{r['run_id']}.png",dpi=140)
    plt.close(fig)
