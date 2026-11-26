import json
import sqlite3
import numpy as np
from scipy.signal import savgol_filter
from inspect_runs import DB, OUT
from preview import ident

fits=json.loads((OUT/'aligned_spectra'/'aligned_report.json').read_text())
details={r['run_id']:r for r in json.loads((OUT/'run_details.json').read_text())}
cb={}
extra={}
with sqlite3.connect(DB.as_uri()+'?mode=ro',uri=True) as c:
    c.execute('PRAGMA query_only=ON')
    for rid in sorted(set(r['conductance_run'] for r in fits)):
        table=c.execute('SELECT result_table_name FROM runs WHERE run_id=?',(rid,)).fetchone()[0]
        cols=[row[1] for row in c.execute(f'PRAGMA table_info({ident(table)})')]
        print('COLUMNS',rid,cols)
        if 'drive_mag' in cols:
            rows=np.array(c.execute(f'SELECT drive_mag,QDAC_ch06_dc_constant_V,G FROM {ident(table)} WHERE G IS NOT NULL ORDER BY id').fetchall(),float)
            rows=rows[rows[:,0]==rows[-1,0],1:]
        else:
            rows=np.array(c.execute(f'SELECT QDAC_ch06_dc_constant_V,G FROM {ident(table)} WHERE G IS NOT NULL ORDER BY id').fetchall(),float)
        order=np.argsort(rows[:,0]);x,y=rows[order].T
        channel='V_aux' if 'V_aux' in cols else 'V_r'
        if 'drive_mag' in cols:
            vv=np.array(c.execute(f'SELECT drive_mag,QDAC_ch06_dc_constant_V,{ident(channel)} FROM {ident(table)} WHERE {ident(channel)} IS NOT NULL ORDER BY id').fetchall(),float)
            vv=vv[vv[:,0]==vv[-1,0],1:]
        else:
            vv=np.array(c.execute(f'SELECT QDAC_ch06_dc_constant_V,{ident(channel)} FROM {ident(table)} WHERE {ident(channel)} IS NOT NULL ORDER BY id').fetchall(),float)
        vv=vv[np.argsort(vv[:,0])]
        assert np.array_equal(x,vv[:,0])
        volts=vv[:,1]
        phase_channel='Phase_aux' if 'Phase_aux' in cols else 'Phase'
        if 'drive_mag' in cols:
            pp=np.array(c.execute(f'SELECT drive_mag,QDAC_ch06_dc_constant_V,{ident(phase_channel)} FROM {ident(table)} WHERE {ident(phase_channel)} IS NOT NULL ORDER BY id').fetchall(),float)
            pp=pp[pp[:,0]==pp[-1,0],1:]
        else:
            pp=np.array(c.execute(f'SELECT QDAC_ch06_dc_constant_V,{ident(phase_channel)} FROM {ident(table)} WHERE {ident(phase_channel)} IS NOT NULL ORDER BY id').fetchall(),float)
        pp=pp[np.argsort(pp[:,0])]
        assert np.array_equal(x,pp[:,0])
        factor=np.median(volts[y>.2*y.max()]/y[y>.2*y.max()])
        extra[rid]={'voltage':volts,'phase':pp[:,1],'voltage_over_G':factor}
        slopes=[]
        for window in [7,11,21]:
            dy=savgol_filter(y,window,3,deriv=1,delta=np.median(np.diff(x)))
            slopes.append(dy)
        cb[rid]=(x,y,slopes)
        print('CB',rid,len(x),'step_uV',np.median(np.diff(x))*1e6,'Gmax_uS',y.max()*1e6,'V/G',factor,'Vmax',volts.max(),'Phase range',pp[:,1].min(),pp[:,1].max())
    np.savez_compressed(OUT/'conductance_calibration_cache.npz',**{f'{rid}_{key}':v for rid,(x,y,slopes) in cb.items() for key,v in [('gate',x),('G',y),('slope7',slopes[0]),('slope11',slopes[1]),('slope21',slopes[2]),('voltage',extra[rid]['voltage']),('phase',extra[rid]['phase'])]})
print('No Run T n area_pW /T slope_S/V corr_area/T [relunit] FWHM floorfW Gfrac')
for r in fits:
    if r['kind']!='Thermal':continue
    good=[s for s in r['slice_fits'] if s['accepted']]
    if not good:continue
    areas=np.array([np.pi*s['amplitude_W_Hz']*s['gamma_HWHM_Hz'] for s in good])
    x,y,slopes=cb[r['conductance_run']]
    ds=np.array([np.interp(r['snapshot_ch06_V'],x,s) for s in slopes])
    ratio=extra[r['conductance_run']]['voltage_over_G']
    print(r['spectrum_number'],r['spectrum_run'],round(r['T_spectrum_mK'],2),len(good),round(areas.mean()/1e-12,2),round(areas.mean()/1e-12/r['T_spectrum_mK'],3),np.round(ds*ratio,2),round(50*areas.mean()/(ds[1]*ratio)**2/(r['T_spectrum_mK']/1000)/1e-10,3),round(r['FWHM_mean_Hz']),round(np.mean([s['floor_W_Hz'] for s in good])/1e-15,2),round(r['G_fraction'],2))
