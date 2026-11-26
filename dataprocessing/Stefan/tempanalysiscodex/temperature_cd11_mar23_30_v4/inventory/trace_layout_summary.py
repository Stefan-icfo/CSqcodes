"""Use cached tiny trace previews and snapshots; no database scans."""
import json
from pathlib import Path
import numpy as np

OUT=Path(__file__).resolve().parent


def main():
    early=json.loads((OUT/'early_schema_summary.json').read_text())
    detailed=json.loads((OUT/'detailed_inventory.json').read_text())['runs']
    byid={r['run_id']:r for r in detailed}
    representatives=[]
    for r in early:
        if r['family'] not in ('ringupdown','quadrature_trace'):continue
        full=byid[r['run_id']]
        sv=full['snapshot_values']
        main_settings={k.rsplit('.',1)[-1]:v for k,v in sv.items() if 'zurich_demods3.parameters' in k}
        proxy_settings={k.rsplit('.',1)[-1]:v for k,v in sv.items() if 'zurich_demods4.parameters' in k}
        sample=r['tiny_channel_samples']['x']
        times=np.array([s[0] for s in sample],float)
        fs=float(1/np.median(np.diff(times)))
        proxied='x_proxy' in r['tiny_channel_samples']
        saved_dependents_candidate=8 if proxied else 6
        candidates=full['max_result_id']/saved_dependents_candidate
        main=dict(run_id=r['run_id'],family=r['family'],start_local=r['start_local'],
            metadata=full['metadata'],snapshot_ch06_V=full['snapshot_ch06_V'],
            first_saved_times_s=times.tolist(),saved_sampling_Hz_from_first_eight_samples=fs,
            main_demod3=main_settings,proxy_demod4=proxy_settings if proxied else None,
            saved_rate_over_main_demod_rate=fs/main_settings['rate'],
            saved_rate_over_proxy_demod_rate=fs/proxy_settings['rate'] if proxied else None,
            max_result_id=full['max_result_id'],saved_dependent_channel_count_candidate=saved_dependents_candidate,
            total_quadrature_sample_count_candidate_from_id=candidates,
            candidate_count_is_integral=bool(candidates.is_integer()),
            candidate_count_note='Endpoint-derived only, assuming contiguous IDs and six/eight saved dependent parameters per time. Actual per-channel counts and reset boundaries require a selected-trace stream.',
            first_saved_time_s=full['first_rows'][0]['time_param'],last_saved_time_s=full['last_rows'][0]['time_param'],
            registered_columns=[c['name'] for c in full['table_columns']],
            channel_meaning='x/y are main Zurich demodulator3 quadratures; x_proxy/y_proxy are demodulator4 in repository ringupdown_v5 acquisition. Proxy frequency/rate may differ; use own time indices. Physical interpretation is a downmixed voltage, not intrinsic mechanical energy.',
            burst_time_note='time_param contains artificial cumulative burst offsets. time_since_burst_start resets identify actual separate DAQ bursts; do not correlate across resets.',
            tiny_channel_samples=r['tiny_channel_samples'])
        representatives.append(main)
    report=dict(database=r'D:\databases CD11_D7_C1\CD11_D7_C1_part4.db',
        total_ring_records=sum(r['family']=='ringupdown' for r in detailed),
        nonempty_ring_records=sum(r['family']=='ringupdown' and r['saved_data_present'] for r in detailed),
        total_quadrature_records=sum(r['family']=='quadrature_trace' for r in detailed),
        nonempty_quadrature_records=sum(r['family']=='quadrature_trace' and r['saved_data_present'] for r in detailed),
        representative_records=representatives,
        no_bulk_trace_streaming_performed=True,
        parameter_layout_note='One dependent parameter per database row; channels must be read separately and compared using their own time_param arrays. code_time is registered in these schemas but not assumed populated.')
    (OUT/'trace_layout_summary.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print([(r['run_id'],r['saved_sampling_Hz_from_first_eight_samples'],r['total_quadrature_sample_count_candidate_from_id']) for r in representatives])


if __name__=='__main__':main()
