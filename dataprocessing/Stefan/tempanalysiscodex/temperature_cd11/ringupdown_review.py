import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ringupdown_analysis import OUT, lor


def main():
    rows=json.loads((OUT/'results.json').read_text())
    for group in [rows[:8],rows[8:12],rows[12:17],rows[17:20],rows[20:]]:
        fig,axes=plt.subplots(len(group),3,figsize=(15,max(4,len(group)*2.1)),squeeze=False,constrained_layout=True)
        for row,ax in zip(group,axes):
            with np.load(OUT/f"processed_{row['run']}.npz") as a:
                t=a['down_time'];z=a['down_z'];lag=a['lag']*1000
                mu=row['off_mean_real']+1j*row['off_mean_imag']
                ax[0].plot(t*1000,abs(z-mu)*1e6,lw=.5,color='0.7')
                p=row['ringdown'];tt=t-p['t0_s']
                pred=np.sqrt(np.maximum(0,p['amplitude2_V2']*np.exp(-2*tt/(p['tau_ms']/1000))+p['floor_V2']))
                ax[0].plot(t*1000,pred*1e6,color='r');ax[0].axvline(p['t0_s']*1000,color='k',ls=':')
                ax[0].set(xlim=(0,30),title=f"{row['run']} | {row['T_mK']:.1f}mK | ring tau={p['tau_ms']:.2f}ms")
                ax[1].plot(lag,abs(a['g1']),color='k',lw=.8)
                p=row['field'];ax[1].plot(lag,p['amplitude']*np.exp(-lag/p['tau_ms'])+p['offset'],color='r')
                p=row['PSD'];pred=lor(a['f'],p['height_V2_Hz'],p['center_Hz'],p['gamma_Hz'],p['floor_V2_Hz'])
                ax[2].plot(a['f'],a['PSD'],color='0.7',lw=.4);ax[2].plot(a['f'],pred,color='r')
                ax[2].set(xlim=(-600,600),ylim=(0,np.percentile(a['PSD'][abs(a['f'])<600],98)*1.1),
                          title=f"PSD {p['gamma_Hz']:.0f} Hz; ACF {row['field']['gamma_Hz']:.0f} Hz")
                ax[1].set(xlim=(0,12),ylim=(0,.4 if not row['filtered'] else 1.1))
        fig.savefig(OUT/f"review_{group[0]['run']}.png",dpi=120);plt.close(fig)
    for r in rows:
        if r['filtered'] or 'band_energy' not in r:continue
        print(r['run'], 'energy',round(r['energy']['gamma_Hz'],1), 'bands',
            {k:(round(v['raw_fit']['gamma_Hz'],1),v['raw_fit']['flags'],round(v['excess_fit']['gamma_Hz'],1)) for k,v in r['band_energy'].items()})


if __name__=='__main__':main()
