"""Annotate completed caches with observed state; never redo trace numerics."""
import csv
import json
from pathlib import Path
from summarise import build, read_records

OUT=Path(__file__).resolve().parent


def main():
    result=build()
    assert result['status']=='complete','Do not finalise a partial extraction.'
    rows={r['run_id']:r for r in result['records']}
    for r in read_records():
        s=rows[r['run_id']]
        r['classification_version']=1
        if r['family']=='quadrature_trace':r['drive_state_validated']=False
        for key in ['state_class','settled_coherent_to_fluctuation_power_ratio','T_for_plot_mK',
                    'temperature_source','matched_map_run_ids_same_gate_within_20min']:
            if key in s:r[key]=s[key]
        r['flags']=list(dict.fromkeys(s['flags']))
        (OUT/'records'/f"{r['run_id']}.json").write_text(json.dumps(r,indent=2,allow_nan=False))
    allfile=OUT/'results.json'
    central=json.loads(allfile.read_text())
    central['records']=read_records();central['classification_version']=1
    central['definitions']['stationary_state']='Hardware OFF is not verified from a stationary label. Observed coherent displacement classes are recorded, and stationary drive_state_validated is False.'
    allfile.write_text(json.dumps(central,indent=2,allow_nan=False))
    result=build()
    columns=['run_id','family','status','T_for_plot_mK','temperature_source','state_class',
             'mechanical_demod_channel','saved_fs_Hz','saved_over_demod_rate',
             'settled_coherent_to_fluctuation_power_ratio','energy_raw_zero_ratio',
             'field_gamma_exponential_Hz','field_exponential_resolved','field_gamma_shell_Hz',
             'field_shell_resolved','energy_gamma_band600_Hz','energy_gamma_band1800_Hz',
             'A_over_D_unadjusted','A_over_D_demod_background_alternative','drive_state_validated',
             'matched_map_run_ids_same_gate_within_20min','flags']
    with (OUT/'complete_trace_index.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=columns);writer.writeheader()
        for r in result['records']:
            d={k:r.get(k) for k in columns}
            e=r.get('field_exponential_fit') or {};a=r.get('field_asymmetric_fit') or {}
            d.update(field_gamma_exponential_Hz=e.get('gamma_equivalent_Hz'),field_exponential_resolved=e.get('resolved'),
                     field_gamma_shell_Hz=a.get('gamma_HWHM_Hz'),field_shell_resolved=a.get('resolved'))
            for width in [600,1800]:
                b=next((b for b in r.get('band_energy_diagnostics',[]) if b['gaussian_sigma_Hz']==width),{})
                d[f'energy_gamma_band{width}_Hz']=b.get('median_gamma_Hz')
            native=r.get('native_integral_diagnostic') or {}
            d['A_over_D_unadjusted']=native.get('A_over_D_unadjusted')
            d['A_over_D_demod_background_alternative']=native.get('A_over_D_demod_background_alternative')
            writer.writerow(d)
    print(json.dumps(result['counts'],indent=2))


if __name__=='__main__':main()
