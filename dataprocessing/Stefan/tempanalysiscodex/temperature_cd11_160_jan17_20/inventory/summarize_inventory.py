import collections
import csv
import json
from pathlib import Path
import sqlite3

from probe_inventory import DB, OUT
from detailed_inventory import qname


def main():
    payload = json.loads((OUT / 'detailed_inventory.json').read_text(encoding='utf-8'))
    runs = payload['runs']
    spectra = []
    rings = []
    with sqlite3.connect(DB.as_uri() + '?mode=ro', uri=True) as conn:
        conn.execute('PRAGMA query_only=ON')
        conn.row_factory = sqlite3.Row
        for number, record in enumerate((r for r in runs if r['family'] == 'spectrum_map' and r['start_local'][:10]>='2025-01-17'), 1):
            meta = record['metadata']
            present = record['saved_data_present']
            snapshot = record['snapshot_values']
            first = record['first_rows']
            last = record['last_rows']
            step = first[1]['freq_param'] - first[0]['freq_param'] if len(first) > 1 else None
            nf = int(round((last[0]['freq_param'] - first[0]['freq_param']) / step)) + 1 if step else None
            nburst = meta.get('nr_bursts')
            nno=meta.get('nr_reps_nodrive',meta.get('nr_reps'))
            nd=meta.get('nr_reps_drive',0)
            expected = (nno + nd) * nburst * nf if nf and nburst and nno is not None and nd is not None else None
            nno_rows = nno * nburst * nf if nf and nburst and nno is not None else None
            endpoint = record['max_result_id']
            if not present:
                state = 'empty'
            elif endpoint == expected:
                state = 'endpoint_matches_all_undriven_frames' if nd==0 else 'endpoint_matches_full_nodrive_plus_drive'
            elif endpoint == nno_rows:
                state = 'endpoint_matches_nodrive_only'
            else:
                state = 'partial_or_unexpected_endpoint'
            frame_samples = []
            if present and nf:
                candidates = [1, nf + 1, nno_rows + 1 if nno_rows else None]
                for index in candidates:
                    if index and index <= endpoint:
                        value = conn.execute(f'SELECT * FROM {qname(record["result_table_name"])} WHERE id=?', (index,)).fetchone()
                        if value:
                            frame_samples.append(dict(value))
            summary = {'spectrum_number': number, 'run_id': record['run_id'],
                       'start_local': record['start_local'], 'end_local': record['end_local'],
                       'experiment': record['experiment'], 'table': record['result_table_name'],
                       'present': present, 'state': state, 'max_result_id': endpoint,
                       'frequency_points_candidate': nf, 'frequency_saved_step_Hz': step,
                       'saved_frames_candidate': endpoint // nf if endpoint and nf else 0,
                       'expected_frames_metadata': (nno + nd) * nburst if nburst and nno is not None and nd is not None else None,
                       'first_next_drive_frame_samples': frame_samples,
                       'main_metadata': meta,
                       'oscillator_Hz': {key.split('.')[-3]: value for key, value in snapshot.items() if '.oscs.' in key and key.endswith('.freq')},
                       'snapshot_ch06_V': next((value for key, value in snapshot.items() if '.ch06.parameters.dc_constant_V' in key), None),
                       'preceding_conductance_run_id': record['preceding_conductance_run_id'],
                       'following_conductance_run_id': record['following_conductance_run_id'],
                       'next_1d_run_id': record['next_1d_run_id']}
            spectra.append(summary)
        for record in runs:
            if record['family'] != 'ringupdown':
                continue
            earlier = [r for r in spectra if r['main_metadata'] and r['start_local'] <= record['start_local']]
            later = [r for r in spectra if r['main_metadata'] and r['start_local'] > record['start_local']]
            rings.append({'run_id': record['run_id'], 'start_local': record['start_local'],
                          'present': record['saved_data_present'], 'max_result_id': record['max_result_id'],
                          'nearest_preceding_spectrum': earlier[-1]['run_id'] if earlier else None,
                          'nearest_following_spectrum': later[0]['run_id'] if later else None,
                          'preceding_conductance_run_id': record['preceding_conductance_run_id'],
                          'snapshot_ch06_V': next((value for key, value in record['snapshot_values'].items() if '.ch06.parameters.dc_constant_V' in key), None),
                          'metadata': record['metadata']})
    summary = {'database': str(DB), 'counts_by_family_availability': [
        {'family': family, 'present': present, 'count': count}
        for (family, present), count in collections.Counter((r['family'], r['saved_data_present']) for r in runs).items()],
        'spectra': spectra, 'ringupdown': rings,
        'target_dates_local': ['2025-01-17','2025-01-20'],
        'context_date_local': '2025-01-16',
        'acquisition_source_reference': str(Path('experiments/zurich_experiments/old/take_spectra_and_fit.py')),
        'acquisition_source_caveat': 'Local archived acquisition script matches recorded experiment names and schemas; the database does not store its exact version.',
        'acquisition_source_observations': [
            'Target maps contain undriven frames only; nr_reps_nodrive times nr_bursts equals all saved frame counts.',
            'Archived script saved time increment38.176s per4.772s FFTburst, a factor8. Saved time must not be treated as wallclock time.',
            'Absolute saved frequencies differ from the earlier January set. Subtract the recorded post-acquisition RF frequency plus mixdown frequency before fitting a baseband response.',
            'All populated target maps have1310 acquisition-compressed bins; preserve all of them without another compression.',
            'Snapshot RF oscillator and probe_freq metadata reflect the low-frequency CB configuration. freq_rf_ records the later mechanical RF measurement; do not classify all maps as RF failures from the earlier snapshot.',
            'Stored area_under_lorentzian_scaled_by_slope numerically equals area/slope, not area/slope squared. Recompute the inverse-square normalization from measured CB curves.'
        ]}
    (OUT / 'inventory_summary.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
    fields = ['spectrum_number', 'run_id', 'start_local', 'present', 'state', 'frequency_points_candidate',
              'frequency_saved_step_Hz', 'saved_frames_candidate', 'expected_frames_metadata',
              'snapshot_ch06_V', 'preceding_conductance_run_id', 'next_1d_run_id']
    with (OUT / 'spectrum_index.csv').open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows({field: r[field] for field in fields} for r in spectra)
    print('SPECTRUM_STATES', dict(collections.Counter(r['state'] for r in spectra)))
    for record in spectra:
        print(record['spectrum_number'], record['run_id'], record['state'], record['frequency_points_candidate'], record['saved_frames_candidate'], record['first_next_drive_frame_samples'])


if __name__ == '__main__':
    main()
