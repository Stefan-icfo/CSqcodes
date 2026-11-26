"""Read-only measured CB calibrations for the separate March datasets."""
import argparse
import importlib.util
import json
from pathlib import Path
import sqlite3
import re

import numpy as np

HERE=Path(__file__).resolve().parent


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def write(path,obj):
    Path(path).parent.mkdir(parents=True,exist_ok=True)
    Path(path).write_text(json.dumps(obj,indent=2,allow_nan=False),encoding='utf-8')


def quote(name):
    return '"'+name.replace('"','""')+'"'


def snapshot(record,suffix):
    values=[v for k,v in record.get('snapshot_values',{}).items() if k.endswith(suffix)]
    return values[0] if len(values)==1 else None


def measured_gate(record):
    m=record.get('metadata',{})
    value=m.get('qdac_ch06_dc_constant_V')
    return value if value is not None else snapshot(record,'.ch06.parameters.dc_constant_V')


def source_voltage(record):
    m=record.get('metadata',{})
    for key in ('self_sigouts_sigouts0_amplitudes_amplitudes0_value',
                'source_amplitude_instrumentlevel_GVg','source_amp_at_instr',
                'source_amplitude_instrumentlevel'):
        if isinstance(m.get(key),(int,float)):return float(m[key])
    vals=[v for k,v in record.get('snapshot_values',{}).items()
          if ('sigouts0' in k or '.sigouts.0.' in k) and
          ('amplitudes0' in k or '.amplitudes.0.' in k) and k.endswith('.value')]
    if len(vals)==1 and isinstance(vals[0],(int,float)):return float(vals[0])
    match=re.search(r'vsac@inst\s*=\s*([\d.eE+-]+)\s*mV',record['experiment'])
    return float(match.group(1))*1e-3 if match else None


def measured_local_models(curve,gate,helper):
    if gate is None:return {'status':'missing_gate','models':[]}
    spacing=float(np.median(np.diff(curve['gate'])))*1e6
    # March CB scans can have ~100uV spacing: a 100uV fit has only two points.
    hw=max(100.,8*spacing)
    windows=sorted(set([max(50.,4*spacing),hw,max(200.,12*spacing)]))
    models=[helper.local_model(curve['gate'],curve['G'],gate,w,d) for w in windows for d in (3,1)]
    primary=next(m for m in models if m['degree']==3 and m['halfwidth_uV']==hw)
    accepted=[m for m in models if m.get('valid') and not m['near_zero_or_less_than_3sigma']]
    good=primary.get('valid') and not primary.get('near_zero_or_less_than_3sigma',True)
    out={'gate_V':gate,'status':'ok' if good else 'unresolved_local_slope','models':models,
         'primary_model':primary['model'],'primary_halfwidth_uV':hw,
         'gate_step_uV':spacing,'window_rule':'Primary halfwidth=max(100uV,8 measured gate steps); alternate4/12-step windows, no extrapolation.',
         'measured_interpolated_G_S':float(np.interp(gate,curve['gate'],curve['G'])) if curve['gate'][0]<=gate<=curve['gate'][-1] else None}
    if primary.get('valid'):
        out.update(slope_S_per_V=primary['slope_S_per_V'],slope_formal_SE_S_per_V=primary['slope_formal_SE_S_per_V'])
    if accepted:
        ss=[abs(m['slope_S_per_V']) for m in accepted]
        out.update(inverse_slope_squared_primary_V2_per_S2=1/primary['slope_S_per_V']**2 if good else None,
                   inverse_slope_squared_min_V2_per_S2=1/max(ss)**2,
                   inverse_slope_squared_max_V2_per_S2=1/min(ss)**2,
                   local_models_have_sign_disagreement=len(set(np.sign(m['slope_S_per_V']) for m in accepted))>1)
    return out


def local_complex_slope(gate,z,at,halfwidth=100.,degree=3):
    use=abs(gate-at)<=halfwidth*1e-6+1e-12
    x,y=gate[use],z[use]
    if len(x)<8 or min(at-x.min(),x.max()-at)<.8*halfwidth*1e-6:
        return {'valid':False,'reason':'Local complex-voltage window lacks bracketing points'}
    X=np.vander((x-at)/(halfwidth*1e-6),degree+1,increasing=True)
    coef=np.linalg.lstsq(X,y,rcond=None)[0]
    residual=y-X@coef;d=coef[1]/(halfwidth*1e-6)
    return {'valid':True,'halfwidth_uV':halfwidth,'degree':degree,
            'dX_dVg':float(d.real),'dY_dVg':float(d.imag),
            'abs_complex_derivative_V_per_V':float(abs(d)),
            'complex_residual_RMS_V':float(np.sqrt(np.mean(abs(residual)**2))),
            'note':'Ordinary V_r and Phase reconstruct X+iY; never differentiate the already modulated V_r_sens response as if it were the ordinary CB peak.'}


def calibrate(folder):
    folder=Path(folder);dest=folder/'conductance';dest.mkdir(exist_ok=True)
    helper=HERE.parent/'temperature_cd11_160_jan17_20/conductance/slope_models.py'
    spec=importlib.util.spec_from_file_location('march_measured_cb_models',helper)
    slope_models=importlib.util.module_from_spec(spec);spec.loader.exec_module(slope_models)
    inv=read(folder/'inventory/inventory_summary.json')
    records=read(folder/'inventory/detailed_inventory.json')['runs'];by_id={r['run_id']:r for r in records}
    curves={};calibrations={}
    with sqlite3.connect(Path(inv['database']).as_uri()+'?mode=ro',uri=True) as conn:
        conn.execute('PRAGMA query_only=ON')
        for s in inv['spectra']:
            rid=s['run_id'];r=by_id[rid];gate=measured_gate(r);cbid=s.get('preceding_conductance_run_id')
            cb=by_id.get(cbid);out={'run_id':rid,'spectrum_number':s['spectrum_number'],
                                  'conductance_run_id':cbid,'gate_V_used':gate,
                                  'snapshot_ch06_V':snapshot(r,'.ch06.parameters.dc_constant_V'),
                                  'metadata_ch06_V':r.get('metadata',{}).get('qdac_ch06_dc_constant_V'),
                                  'source_instrument_peak_V':source_voltage(r),
                                  'present':s['present'],'local_slope':None,'flags':[]}
            if cb is None or not cb['saved_data_present']:
                out.update(status='No populated preceding CB scan',calibration_match_eligible=False)
                calibrations[str(rid)]=out;continue
            if cbid not in curves:
                cols=[c['name'] for c in cb['table_columns']]
                gate_col=next((c for c in cols if c.endswith('_dc_constant_V')),None)
                if gate_col is None:raise ValueError(f'CB {cbid} gate column unresolved: {cols}')
                arrays={}
                for col in ('G','V_r','Phase','V_r_sens','Phase_sens','I','I_sens'):
                    if col not in cols:continue
                    a=np.asarray(conn.execute(f'SELECT {quote(gate_col)},{quote(col)} FROM {quote(cb["result_table_name"])} WHERE {quote(col)} IS NOT NULL ORDER BY id').fetchall(),float)
                    a=a[np.all(np.isfinite(a),axis=1)]
                    order=np.argsort(a[:,0]);a=a[order]
                    if len(np.unique(a[:,0]))!=len(a):raise ValueError(f'Repeated gate points in CB {cbid}/{col}; inspect before averaging')
                    arrays[col+'_gate_V']=a[:,0];arrays[col]=a[:,1]
                if 'G' not in arrays or len(arrays['G'])<8:raise ValueError(f'Measured conductance unavailable in CB {cbid}')
                arrays['gate']=arrays['G_gate_V'];curves[cbid]=arrays
                np.savez_compressed(dest/f'cb_{cbid}.npz',**arrays)
            a=curves[cbid]
            local=measured_local_models({'gate':a['gate'],'G':a['G']},gate,slope_models)
            complex_model=None
            if gate is not None and 'V_r' in a and 'Phase' in a and np.array_equal(a['V_r_gate_V'],a['Phase_gate_V']):
                complex_model=local_complex_slope(a['V_r_gate_V'],a['V_r']*np.exp(1j*a['Phase']),gate,
                                                halfwidth=local.get('primary_halfwidth_uV',100.))
            source=source_voltage(r);cb_source=source_voltage(cb)
            source_match=source is not None and cb_source is not None and cb_source>0 and abs(source/cb_source-1)<.01
            outer=True
            for ch in (1,2,3,4,5,7):
                x=snapshot(r,f'.ch{ch:02d}.parameters.dc_constant_V');y=snapshot(cb,f'.ch{ch:02d}.parameters.dc_constant_V')
                if x is not None and y is not None and abs(x-y)>5e-6:outer=False
            age=r['run_timestamp']-cb['run_timestamp']
            eligible=0<=age<3600 and outer and source_match and local['status']=='ok'
            if age>=3600:out['flags'].append('CB scan is at least one hour old')
            if not outer:out['flags'].append('Outer gate configuration differs from preceding CB scan')
            if not source_match:out['flags'].append('Recorded source amplitude mismatch/unavailable')
            if not cb.get('metadata') and cb_source is not None:out['flags'].append('CB source amplitude is encoded in its experiment name; no numeric source metadata saved')
            out['flags'].append('Same-temperature match awaits exact March MC plate log')
            out.update(status='Fresh CB by recorded configuration' if eligible else 'Provisional CB calibration',
                       calibration_match_eligible=bool(eligible),CB_age_s=float(age),
                       same_outer_gates=bool(outer),recorded_source_matched=bool(source_match),
                       CB_source_instrument_peak_V=cb_source,CB_experiment=cb['experiment'],
                       local_slope=local,ordinary_complex_voltage_derivative=complex_model,
                       CB_sensed_response_available=('V_r_sens' in a))
            calibrations[str(rid)]=out
    write(dest/'calibrations.json',{'database':inv['database'],'query_only':True,'calibrations':calibrations,
          'primary_formula':'C_G=A_data/abs(dG/dVg)^2','primary_units':'W Vg^2/S^2',
          'primary_slope_method':'Measured local cubic over max(100uV,8 gate steps); linear/cubic4/8/12-step alternatives retained.',
          'secondary_formula':'C_V=A_data/abs(d(V_r exp(i Phase))/dVg)^2, using ordinary CB voltage only.',
          'sensed_response_note':'V_r_sens is a separate response under injected LF/RF gate modulation; its physical use as direct transduction requires matching modulation and frequency settings.'})
    print('CB CALIBRATIONS',folder.name,len(calibrations),'unique curves',len(curves),
          'fresh',sum(c['calibration_match_eligible'] for c in calibrations.values()),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('folder',type=Path)
    calibrate(parser.parse_args().folder)
