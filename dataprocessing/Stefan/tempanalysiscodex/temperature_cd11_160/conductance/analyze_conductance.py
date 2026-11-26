"""Read-only conductance extraction and local measured-slope calibration.

The resulting C_G=A_thermal/(dG/dVg)^2 is a conductance proxy in W Vg^2/S^2.
Converting it to gate displacement needs the source RMS voltage and the
frequency-dependent voltage/current transfer gain of the mechanical readout.
"""
import collections
import csv
import json
import math
from pathlib import Path
import sqlite3

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
DB = Path(r'D:\databases CD11_D7_C1\CD11_D7_C1_part2.db')


def qname(value):
    return '"' + value.replace('"', '""') + '"'


def snapshot_value(record, suffix):
    found = [value for key, value in record['snapshot_values'].items() if key.endswith(suffix)]
    return found[0] if len(found) == 1 else None


def config(record):
    md = record['metadata']
    source = md.get('self_sigouts_sigouts0_amplitudes_amplitudes0_value', md.get('source_amplitude_instrumentlevel_GVg'))
    attenuation = md.get('attn_dB_source', md.get('att_source_dB'))
    return {'source_amplitude_instrument_peak_V': source,
            'source_attenuation_stored_dB': attenuation,
            'source_device_rms_V_nominal': source / np.sqrt(2) * 10**(-attenuation / 20) if source is not None and attenuation is not None else None,
            'source_device_rms_assumption': 'Instrument amplitude is peak; stored attenuation applies to voltage. Frequency dependence is not calibrated.',
            'source_output_enabled': md.get('self_sigout0_amp0_enabled_param'),
            'mechanical_output_enabled_at_snapshot': md.get('self_sigout1_amp1_enabled_param'),
            'rf_oscillator0_Hz': snapshot_value(record, '.zurich_oscs0.parameters.freq'),
            'drive_oscillator1_Hz': snapshot_value(record, '.zurich_oscs1.parameters.freq'),
            'mixdown_oscillator2_Hz': snapshot_value(record, '.zurich_oscs2.parameters.freq'),
            'demod0_rate_Hz': snapshot_value(record, '.zurich_demods0.parameters.rate'),
            'demod0_timeconstant_s': snapshot_value(record, '.zurich_demods0.parameters.timeconstant'),
            'demod0_order': snapshot_value(record, '.zurich_demods0.parameters.order'),
            'demod3_rate_Hz': snapshot_value(record, '.zurich_demods3.parameters.rate'),
            'demod3_timeconstant_s': snapshot_value(record, '.zurich_demods3.parameters.timeconstant'),
            'demod3_order': snapshot_value(record, '.zurich_demods3.parameters.order'),
            'dc_gates_V': {str(i): snapshot_value(record, f'.ch{i:02d}.parameters.dc_constant_V') for i in range(1, 8)}}


def local_model(x, y, x0, halfwidth_uV, degree):
    use = np.abs(x - x0) <= halfwidth_uV * 1e-6 + 1e-12
    xx, yy = x[use], y[use]
    key = ('cubic' if degree == 3 else 'linear') + f'_{halfwidth_uV}uV'
    out = {'model': key, 'halfwidth_uV': halfwidth_uV, 'degree': degree,
           'gate_V': x0, 'points': int(use.sum())}
    if x0 < x.min() or x0 > x.max():
        return {**out, 'valid': False, 'reason': 'gate outside scan; no extrapolation'}
    if len(xx) < max(8, degree + 3):
        return {**out, 'valid': False, 'reason': 'insufficient local points'}
    if min((x0 - xx.min()), (xx.max() - x0)) < .8 * halfwidth_uV * 1e-6:
        return {**out, 'valid': False, 'reason': 'local window truncated by scan boundary'}
    u = (xx - x0) * 1e6
    matrix = np.vander(u / halfwidth_uV, degree + 1, increasing=True)
    beta, _, rank, _ = np.linalg.lstsq(matrix, yy, rcond=None)
    residual = yy - matrix @ beta
    dof = len(xx) - degree - 1
    sigma2 = float(np.dot(residual, residual) / dof)
    covariance = sigma2 * np.linalg.inv(matrix.T @ matrix)
    slope = float(beta[1] * 1e6 / halfwidth_uV)
    slope_se = float(np.sqrt(covariance[1, 1]) * 1e6 / halfwidth_uV)
    near_zero = abs(slope) <= max(3 * slope_se, 1e-9)
    out.update(valid=True, rank=int(rank), slope_S_per_V=slope,
               slope_formal_SE_S_per_V=slope_se, G_at_gate_S=float(beta[0]),
               residual_rms_S=float(np.sqrt(np.mean(residual**2))),
               near_zero_or_less_than_3sigma=near_zero,
               coefficients_S_in_normalized_gate=beta.tolist(),
               formal_covariance_assumption='Independent equal-variance residuals; model sensitivity handled separately.')
    return out


def calibrate_at_gate(curve, gate):
    if gate is None or not np.isfinite(gate):
        return {'gate_V': gate, 'status': 'missing_gate', 'models': []}
    models = [local_model(curve['gate'], curve['G'], gate, hw, degree)
              for hw in (50, 100, 200) for degree in (3, 1)]
    primary = next(m for m in models if m['model'] == 'cubic_100uV')
    accepted = [m for m in models if m.get('valid') and not m['near_zero_or_less_than_3sigma']]
    slopes = [abs(m['slope_S_per_V']) for m in accepted]
    out = {'gate_V': gate, 'models': models, 'primary_model': 'cubic_100uV',
           'status': 'ok' if primary.get('valid') and not primary['near_zero_or_less_than_3sigma'] else 'unresolved_local_slope',
           'measured_interpolated_G_S': float(np.interp(gate, curve['gate'], curve['G'])) if curve['gate'].min() <= gate <= curve['gate'].max() else None}
    if primary.get('valid'):
        out.update(slope_S_per_V=primary['slope_S_per_V'],
                   slope_formal_SE_S_per_V=primary['slope_formal_SE_S_per_V'],
                   G_local_model_at_gate_S=primary['G_at_gate_S'])
    if slopes:
        out.update(slope_abs_min_S_per_V=min(slopes), slope_abs_max_S_per_V=max(slopes),
                   inverse_slope_squared_primary_V2_per_S2=1 / primary['slope_S_per_V']**2 if out['status'] == 'ok' else None,
                   inverse_slope_squared_min_V2_per_S2=1 / max(slopes)**2,
                   inverse_slope_squared_max_V2_per_S2=1 / min(slopes)**2,
                   local_models_have_sign_disagreement=len(set(np.sign(m['slope_S_per_V']) for m in accepted)) > 1)
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cb_records = json.loads((BASE / 'inventory' / 'conductance_metadata.json').read_text(encoding='utf-8'))
    sp_records = [r for r in json.loads((BASE / 'inventory' / 'spectra_metadata.json').read_text(encoding='utf-8')) if r['family'] == 'spectrum_map']
    temperatures = {r['run_id']: r for r in json.loads((BASE / 'temperature' / 'per_run_temperatures.json').read_text(encoding='utf-8'))}
    cb_info = {}
    curves = {}
    with sqlite3.connect(DB.as_uri() + '?mode=ro', uri=True) as connection:
        connection.execute('PRAGMA query_only=ON')
        for record in cb_records:
            table = qname(record['result_table_name'])
            columns = [r['name'] for r in record['table_columns']]
            gate_column = next(c for c in columns if c.endswith('_dc_constant_V'))
            values = np.asarray(connection.execute(f'SELECT {qname(gate_column)},G FROM {table} WHERE G IS NOT NULL ORDER BY id').fetchall(), dtype=float)
            good = np.all(np.isfinite(values), axis=1)
            values = values[good]
            order = np.argsort(values[:, 0], kind='stable')
            x, y = values[order, 0], values[order, 1]
            if len(np.unique(x)) != len(x):
                raise ValueError(f"Repeated gate points in CB{record['run_id']}; handle rather than implicitly averaging.")
            arrays = {'gate': x, 'G': y}
            for column in ('fit', 'sitpos', 'slope', 'V_r', 'Phase'):
                if column in columns:
                    saved = np.asarray(connection.execute(f'SELECT {qname(gate_column)},{qname(column)} FROM {table} WHERE {qname(column)} IS NOT NULL ORDER BY id').fetchall(), dtype=float)
                    arrays[column + '_gate'] = saved[:, 0]
                    arrays[column] = saved[:, 1]
            rid = record['run_id']
            np.savez_compressed(OUT / f'cb_{rid}.npz', **arrays)
            curves[rid] = arrays
            peak_index = int(np.argmax(y))
            cb_info[rid] = {'run_id': rid, 'experiment': record['experiment'], 'start_local': record['start_local'],
                            'run_timestamp': record['run_timestamp'], 'points': len(x), 'gate_min_V': float(x.min()),
                            'gate_max_V': float(x.max()), 'G_peak_S': float(y[peak_index]), 'gate_at_peak_V': float(x[peak_index]),
                            'G_baseline_S': float(np.median(np.r_[y[:max(5, len(y)//10)], y[-max(5, len(y)//10):]])),
                            'stored_slope_S_per_V': record['metadata'].get('slope'),
                            'stored_sitpos_V': record['metadata'].get('sitpos'),
                            'metadata_ch06_V': record['metadata'].get('qdac_ch06_dc_constant_V'),
                            'snapshot_ch06_V': snapshot_value(record, '.ch06.parameters.dc_constant_V'),
                            'configuration': config(record), 'temperature': temperatures.get(rid),
                            'scan_recorded_duration_caveat': 'GVg timestamps describe saving an already collected scan, not its full physical acquisition; scan duration is not recoverable exactly.'}
            cb_info[rid]['stored_sitposition_measured_models'] = calibrate_at_gate(arrays, cb_info[rid]['stored_sitpos_V'])
    calibrations = {}
    for number, spectrum in enumerate(sp_records, 1):
        rid = spectrum['run_id']
        cf = config(spectrum)
        temperature = temperatures.get(rid, {})
        Ts = temperature.get('T_start_mK')
        gate_snapshot = cf['dc_gates_V']['6']
        gate_metadata = spectrum['metadata'].get('qdac_ch06_dc_constant_V')
        gate = gate_metadata if gate_metadata is not None else gate_snapshot
        candidates = []
        for cb in cb_info.values():
            if cb['run_timestamp'] > spectrum['run_timestamp'] or gate is None or not (cb['gate_min_V'] <= gate <= cb['gate_max_V']):
                continue
            gate_differences = [abs(cf['dc_gates_V'][str(i)] - cb['configuration']['dc_gates_V'][str(i)])
                                for i in range(1, 6) if cf['dc_gates_V'][str(i)] is not None and cb['configuration']['dc_gates_V'][str(i)] is not None]
            if len(gate_differences) != 5 or max(gate_differences) > 100e-6:
                continue
            a, b = cf['source_amplitude_instrument_peak_V'], cb['configuration']['source_amplitude_instrument_peak_V']
            amp_matches = a is not None and b is not None and abs(a-b) <= .01*max(abs(a),abs(b))
            Tc = (cb['temperature'] or {}).get('T_start_mK')
            deltaT = Ts - Tc if Ts is not None and Tc is not None else None
            tolerance = max(1.0, .01 * Ts) if Ts is not None else None
            strict_same_temperature = deltaT is not None and abs(deltaT) <= tolerance
            age = (spectrum['run_timestamp'] - cb['run_timestamp']) / 3600
            candidates.append({'cb_run_id': cb['run_id'], 'age_hours': age, 'source_amp_matches': amp_matches,
                               'T_CB_start_mK': Tc, 'delta_T_start_mK': deltaT,
                               'strict_same_temperature': strict_same_temperature,
                               'max_other_dc_gate_difference_uV': max(gate_differences)*1e6})
        candidates.sort(key=lambda c: c['age_hours'])
        eligible = [c for c in candidates if c['strict_same_temperature'] and c['source_amp_matches'] and c['age_hours'] <= 2]
        chosen = eligible[0] if eligible else (candidates[0] if candidates else None)
        row = {'spectrum_number': number, 'run_id': rid, 'saved_spectrum_data_present': spectrum['saved_data_present'],
               'start_local': spectrum['start_local'], 'temperature': temperature,
               'spectrum_configuration': cf, 'snapshot_ch06_V': gate_snapshot,
               'metadata_ch06_V': gate_metadata, 'gate_V_used': gate,
               'gate_choice': 'metadata post-tuning gate' if gate_metadata is not None else 'snapshot gate',
               'snapshot_minus_metadata_gate_uV': (gate_snapshot-gate_metadata)*1e6 if gate_snapshot is not None and gate_metadata is not None else None,
               'calibration_match_eligible': bool(eligible), 'candidate_matches': candidates,
               'match': chosen, 'flags': []}
        if chosen:
            cb = cb_info[chosen['cb_run_id']]
            measured = calibrate_at_gate(curves[cb['run_id']], gate)
            snapshot_models = calibrate_at_gate(curves[cb['run_id']], gate_snapshot)
            row.update(conductance_run_id=cb['run_id'], local_slope=measured,
                       snapshot_gate_local_slope=snapshot_models,
                       stored_slope_S_per_V=cb['stored_slope_S_per_V'], stored_sitpos_V=cb['stored_sitpos_V'],
                       metadata_gate_minus_stored_sitpos_uV=(gate-cb['stored_sitpos_V'])*1e6 if cb['stored_sitpos_V'] is not None else None,
                       G_fraction_of_measured_peak=measured['measured_interpolated_G_S']/cb['G_peak_S'] if measured['measured_interpolated_G_S'] is not None else None,
                       delta_gate_from_measured_peak_uV=(gate-cb['gate_at_peak_V'])*1e6,
                       cb_configuration=cb['configuration'])
            if measured.get('slope_S_per_V') and cb['stored_slope_S_per_V'] is not None:
                row['measured_over_stored_slope'] = measured['slope_S_per_V'] / cb['stored_slope_S_per_V']
            if measured['status'] != 'ok':
                row['flags'].append('Local slope unresolved; no normalization recommended.')
            if not chosen['strict_same_temperature']:
                row['flags'].append('Closest preceding CB temperature differs beyond max(1mK,1%); this remains a provisional slope only.')
            if chosen['age_hours'] > 2:
                row['flags'].append('Preceding CB older than2hours; unknown gate/gain drift.')
            if not chosen['source_amp_matches']:
                if cf['source_amplitude_instrument_peak_V'] is None:
                    row['flags'].append('Spectrum source instrument amplitude missing; source matching unverified.')
                else:
                    row['flags'].append('Source instrument amplitude differs between conductance and spectrum.')
            rf_cb, rf_sp = cb['configuration']['rf_oscillator0_Hz'], cf['rf_oscillator0_Hz']
            row['rf_frequency_differs_CB_vs_spectrum'] = rf_cb is not None and rf_sp is not None and abs(rf_cb-rf_sp)>1e3
            row['assumed_common_source_attenuation_dB'] = cb['configuration']['source_attenuation_stored_dB']
            row['source_device_rms_V_nominal_inferred_from_CB'] = cb['configuration']['source_device_rms_V_nominal']
            row['source_attenuation_transfer_assumption'] = 'Spectrum has no explicit source attenuation; CB39dB is carried only as nominal context, not an independently established mechanical-frequency voltage.'
        else:
            row['flags'].append('No preceding conductance with matching other gates and gate coverage.')
        if cf['rf_oscillator0_Hz'] is not None and cf['rf_oscillator0_Hz'] < 100e6:
            row['flags'].append('RF probe remains nearRLC frequency rather than164MHz-mode sideband; preserve as configuration diagnostic.')
        if cf['drive_oscillator1_Hz'] is not None and cf['drive_oscillator1_Hz'] < 100e6:
            row['flags'].append('Mechanical oscillator is outside160MHz family; preserve as configuration diagnostic.')
        if not spectrum['saved_data_present']:
            row['flags'].append('Spectrum table empty; slope calculated for metadata audit only.')
        if row['snapshot_minus_metadata_gate_uV'] is not None and abs(row['snapshot_minus_metadata_gate_uV']) > 1:
            row['flags'].append('Snapshot and explicit metadata gates differ; both derivative calibrations retained, primary uses explicit metadata gate.')
        if temperature.get('plate_varying_during_acquisition'):
            row['flags'].append('Plate temperature varies during spectrum; one preceding CB slope may not represent the entire record.')
        row['normalization_eligible_with_primary_guards'] = bool(row['calibration_match_eligible']
            and spectrum['saved_data_present'] and row.get('local_slope', {}).get('status') == 'ok'
            and cf['rf_oscillator0_Hz'] is not None and cf['rf_oscillator0_Hz'] > 100e6
            and cf['drive_oscillator1_Hz'] is not None and cf['drive_oscillator1_Hz'] > 100e6)
        calibrations[str(rid)] = row
    output = {'database': str(DB), 'read_only': True, 'primary_slope_model': 'Local cubic, symmetric±100µV, directly fitted to measuredG(Vg).',
              'sensitivity_models': 'Cubic and linear fits at±50,±100,±200µV; range is model sensitivity, not a confidence interval.',
              'area_scaling_formula': 'C_G = A_thermal / |dG/dVg|^2',
              'area_scaling_units': 'W Vg^2/S^2 when A_thermal is inW and measured slope inS/Vg.',
              'RF_voltage_slope_formula': '|dV_det/dVg| = |Z_eff(f_mix) * g_el * Vsd_rms(f_RF) * dG/dVg|, subject to mixing convention and phase response.',
              'gate_noise_equivalent_formula': 'Equivalent gate variance = 50ohm * A_thermal / |Z_eff*g_el*Vsd_rms*dG/dVg|^2; physical displacement further needs dVg/dx.',
              'CB_to_RF_assumptions': ['G is saved after acquisition-code current/gain conversion.',
                                       'CB transport at1.25MHz and mechanical RF probe at~162.8MHz require frequency-dependent transfer assumptions.',
                                       'Source instrument amplitude and assumed39dB attenuation are constant; absolute voltage/gain at mechanical RF frequency is not independently calibrated.',
                                       'The scalar conductance derivative does not measure the complex RF-vector derivative or phase rotation.',
                                       'GVg saving timestamps follow underlying acquisition; exact scan temperature interval is unavailable.'],
              'conductances': {str(k): v for k,v in cb_info.items()}, 'calibrations': calibrations}
    (OUT / 'calibrations.json').write_text(json.dumps(output, indent=2, allow_nan=False), encoding='utf-8')
    fields = ['spectrum_number', 'run_id', 'conductance_run_id', 'saved_spectrum_data_present',
              'calibration_match_eligible', 'normalization_eligible_with_primary_guards',
              'gate_V_used', 'snapshot_minus_metadata_gate_uV', 'slope_S_per_V',
              'slope_formal_SE_S_per_V', 'slope_abs_min_S_per_V', 'slope_abs_max_S_per_V',
              'inverse_slope_squared_primary_V2_per_S2', 'inverse_slope_squared_min_V2_per_S2',
              'inverse_slope_squared_max_V2_per_S2', 'stored_slope_S_per_V', 'measured_over_stored_slope', 'flags']
    with (OUT / 'calibrations_summary.csv').open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in calibrations.values():
            flat = {**row, **row.get('local_slope', {})}
            writer.writerow({field: '; '.join(row['flags']) if field == 'flags' else flat.get(field) for field in fields})
    checks = {'CB_saved_curves': len(curves), 'spectrum_metadata_records': len(calibrations),
              'all_CB_gates_unique_and_sorted': all(np.all(np.diff(curve['gate']) > 0) for curve in curves.values()),
              'all_CB_arrays_finite': all(np.isfinite(curve['gate']).all() and np.isfinite(curve['G']).all() for curve in curves.values()),
              'all_regular_GVg_curves_have_600_measured_points': all(len(curves[r['run_id']]['gate']) == 600 for r in cb_records if '_GVg_' in r['experiment']),
              'no_extrapolated_local_models_retained': all(not any(m.get('valid') and (r['gate_V_used'] < cb_info[r['conductance_run_id']]['gate_min_V'] or r['gate_V_used'] > cb_info[r['conductance_run_id']]['gate_max_V']) for m in r.get('local_slope', {}).get('models', [])) for r in calibrations.values() if r.get('conductance_run_id')),
              'same_gate_other_channels_threshold_uV': 100,
              'temperature_match_tolerance': 'max(1mK,1% of spectrum start temperature)',
              'CB_age_primary_guard_hours': 2,
              'formal_and_model_sensitivity_are_distinct': True,
              'primary_norm_guard_records': sum(r['normalization_eligible_with_primary_guards'] for r in calibrations.values())}
    if not all(value for key, value in checks.items() if key.startswith('all_') or key.startswith('no_')):
        raise AssertionError(checks)
    (OUT / 'numerical_checks.json').write_text(json.dumps(checks, indent=2), encoding='utf-8')
    plot_curves(output, curves)
    print('CB_CURVES', len(cb_info), 'SPECTRUM_CALIBRATIONS', len(calibrations))
    print('MATCH_ELIGIBLE', sum(r['calibration_match_eligible'] for r in calibrations.values()))
    for row in calibrations.values():
        slope = row.get('local_slope', {})
        print(row['run_id'], row.get('conductance_run_id'), row['calibration_match_eligible'], slope.get('slope_S_per_V'),
              row.get('stored_slope_S_per_V'), row.get('measured_over_stored_slope'), row['flags'])


def plot_curves(output, curves):
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'axes.spines.top': False, 'axes.spines.right': False})
    for key, row in output['calibrations'].items():
        if row.get('conductance_run_id') is None:
            continue
        curve = curves[row['conductance_run_id']]
        gate = row['gate_V_used']
        fg, axes = plt.subplots(1, 2, figsize=(12, 4.1))
        for ax in axes:
            ax.plot((curve['gate'] - gate)*1e3, curve['G']*1e6, color='#244a68', lw=1.3, label=f"Measured CB run_id={row['conductance_run_id']}")
            ax.axvline(0, color='#bd4e35', lw=1.3, label=f"Spectrum #{row['spectrum_number']}, run_id={row['run_id']}")
            if row['stored_sitpos_V'] is not None:
                ax.axvline((row['stored_sitpos_V']-gate)*1e3, color='#78957e', lw=1, ls='--', label='Stored CB sit position')
            if row['snapshot_minus_metadata_gate_uV'] is not None and abs(row['snapshot_minus_metadata_gate_uV']) > 1:
                ax.axvline(row['snapshot_minus_metadata_gate_uV']/1000, color='#8e5b99', lw=1, ls=':', label='Spectrum snapshot gate')
            ax.set(xlabel='Gate relative to spectrum position (mV)', ylabel='Conductance (µS)')
            ax.grid(alpha=.16)
        axes[0].legend(fontsize=7.5, loc='best')
        for model in row['local_slope']['models']:
            if model.get('valid') and model['degree'] == 3:
                u = np.linspace(-model['halfwidth_uV'], model['halfwidth_uV'], 100)
                fit = np.polynomial.polynomial.polyval(u/model['halfwidth_uV'], model['coefficients_S_in_normalized_gate'])
                axes[1].plot(u/1000, fit*1e6, lw=1, label=f"Cubic±{model['halfwidth_uV']}µV: {model['slope_S_per_V']:.4f} S/V")
        axes[1].set_xlim(-.25, .25)
        local = np.abs(curve['gate']-gate)<.25e-3
        if local.any():
            lo, hi = np.min(curve['G'][local])*1e6, np.max(curve['G'][local])*1e6
            span = max(hi-lo, .001)
            axes[1].set_ylim(lo-.08*span, hi+.08*span)
        axes[1].legend(fontsize=7.2, loc='best')
        T = row['temperature'].get('T_start_mK')
        Tc = row['match'].get('T_CB_start_mK')
        fg.suptitle(f"Spectrum #{row['spectrum_number']} run_id={row['run_id']} | CB run_id={row['conductance_run_id']} | MC startT={T:.2f}mK, CB={Tc:.2f}mK" if T is not None and Tc is not None else f"Spectrum run_id={row['run_id']} | CB run_id={row['conductance_run_id']}", fontsize=10)
        notes = f"Gate={gate:.7f}V | cubic±100µV={row['local_slope'].get('slope_S_per_V',float('nan')):.4f}S/V | stored slope={row.get('stored_slope_S_per_V',float('nan')):.4f}S/V"
        if not row['calibration_match_eligible']:
            notes += ' | Provisional pairing: see calibration flags.'
        fg.text(.07, .025, notes, fontsize=8)
        fg.subplots_adjust(left=.07, right=.985, bottom=.18, top=.86, wspace=.25)
        fg.savefig(OUT / f'cb_spectrum_{row["run_id"]}.png', dpi=160)
        fg.savefig(OUT / f'cb_spectrum_{row["run_id"]}.pdf')
        plt.close(fg)


if __name__ == '__main__':
    main()
