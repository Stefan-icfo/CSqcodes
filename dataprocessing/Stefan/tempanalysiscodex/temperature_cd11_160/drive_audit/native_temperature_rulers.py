"""Native per-repetition fixed-force rulers; reads cached spectra only."""
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import fit_models as fm

GAMMA_REF_HZ = 100.
VREF_V = 1.1444091796875e-6


def summary(values):
    a = np.asarray(values, dtype=float)
    sd = float(a.std(ddof=1)) if len(a) > 1 else 0.
    return dict(mean_W=float(a.mean()), block_SD_W=sd,
                block_SEM_W=float(sd / np.sqrt(len(a))), blocks=len(a))


def calculate(record, inventory, calibration):
    rid = record['run_id']
    folder = ROOT / 'spectra' / str(rid)
    ext = json.loads((folder / 'extraction.json').read_text())
    f = np.load(folder / 'frequency_saved_Hz.npy') / 2.
    power = np.load(folder / 'psd_saved.npy', mmap_mode='r')
    nb = int(ext['metadata'].get('nr_bursts', 8))
    on = np.asarray(power[ext['undriven_frames']:], dtype=float)
    assert len(on) % nb == 0
    repetitions = on.reshape(-1, nb, len(f)).mean(axis=1)
    signed_D = np.asarray(record['known_frequency_narrow_template_fit']['signed_block_areas_W'], dtype=float)
    assert len(repetitions) == len(signed_D)
    fd = record['expected_tone_physical_Hz']
    prototype = record['broad_fit']
    amp = float(record['nominal_drive_instrument_V'])
    factor = 1. / GAMMA_REF_HZ ** 2 / (amp / VREF_V) ** 2
    width = prototype['gamma_HWHM_Hz']
    centre = prototype['centre_Hz']
    settings = dict(centre_hint_Hz=centre, width_hint_Hz=width,
                    centre_search_Hz=(centre - max(350., 3 * width), centre + max(350., 3 * width)),
                    fit_window_Hz=(-1800., 1800.), tau_s=prototype['tau_s'],
                    order=prototype['background_order'], max_bins=1100, averages=nb)
    fits = []
    for i, (row, D) in enumerate(zip(repetitions, signed_D)):
        masks = {}
        for exclusion in [30, 50]:
            fit = fm.fit_pooled_spectrum(f, row, narrow_spurs_Hz=[(0., 3.), (fd, float(exclusion))], **settings)
            delta = float(fd - fit['centre_Hz'])
            gamma = float(fit['gamma_HWHM_Hz'])
            flags = list(fit['quality_flags'])
            if fit['gamma_error_Hz'] > .5 * gamma:
                flags.append('broad spectral linewidth poorly constrained at nominal covariance level')
            masks[str(exclusion)] = dict(centre_Hz=fit['centre_Hz'], gamma_HWHM_Hz=gamma,
                                         detuning_Hz=delta, gamma_error_Hz=fit['gamma_error_Hz'],
                                         centre_error_Hz=fit['centre_error_Hz'],
                                         broad_area_W=fit['area_W'], quality_flags=flags,
                                         drive_ruler_W=float(D * (delta ** 2 + gamma ** 2) * factor))
        fits.append(dict(block_index=i, frames_per_block=nb,
                         signed_narrow_template_area_W=float(D), tone_exclusion_fits=masks))
        if (i + 1) % 10 == 0:
            print('run', rid, 'blocks', i + 1, '/', len(signed_D), flush=True)
    primary = summary([r['tone_exclusion_fits']['30']['drive_ruler_W'] for r in fits])
    wider = summary([r['tone_exclusion_fits']['50']['drive_ruler_W'] for r in fits])
    pooled_factor = ((fd - prototype['centre_Hz']) ** 2 + prototype['gamma_HWHM_Hz'] ** 2) * factor
    pooled = summary(signed_D * pooled_factor)
    temp = calibration.get('temperature', {})
    flags = list(temp.get('flags', []))
    if not temp.get('valid_completion_timestamp', True):
        flags.append('reported completion is stale; temperature interval is estimated separately')
    md = inventory['metadata']
    snapshot = inventory['snapshot_values']
    gate = next((v for k, v in snapshot.items() if '.ch06.' in k and k.endswith('dc_constant_V')), None)
    md_gate = md.get('qdac_ch06_dc_constant_V')
    if gate is not None and md_gate is not None and abs(gate - md_gate) > 5e-6:
        flags.append('run-start snapshot gate differs from acquisition metadata by more than5uV')
    if not calibration.get('normalization_eligible_with_primary_guards', False):
        flags.append('CB guard failed; CB calibration is not used in this drive ruler')
    if rid == 2081:
        flags.append('no post-acquisition corrected drive frequency; candidate selected from undriven maximum')
    flags.append('spectral linewidth is a driven-susceptibility proxy; intrinsic dissipation linewidth is not independently established')
    flags.append('run-start snapshots do not observe subsequent enables, output autoranging or external attenuation')
    return dict(run_id=rid, spectrum_number=record['spectrum_number'],
                temperature_mK=record['temperature_mK'], expected_drive_physical_Hz=fd,
                expected_drive_frequency_source=record['expected_tone_source'],
                nominal_drive_instrument_V=amp, gamma_ref_physical_Hz=GAMMA_REF_HZ,
                Vref_instrument_V=VREF_V, blocks=fits, acquisition_frames_per_repetition=nb,
                signed_negative_narrow_area_blocks=int(np.count_nonzero(signed_D < 0)),
                primary_drive_ruler=primary, exclusion50_drive_ruler=wider,
                pooled_shape_approximation=pooled,
                individual_product_over_pooled_shape_ratio=float(primary['mean_W'] / pooled['mean_W']),
                exclusion50_over_exclusion30_ratio=float(wider['mean_W'] / primary['mean_W']),
                reported_start_local=inventory['start_local'], reported_end_local=inventory['end_local'],
                temperature_flags=temp.get('flags', []), temperature_interval_valid_completion=temp.get('valid_completion_timestamp'),
                snapshot_ch06_V=gate, acquisition_metadata_ch06_V=md_gate,
                intrinsic_gamma_unresolved=True,
                intrinsic_gamma_note='Fitted gamma is the driven broad spectral HWHM; independent intrinsic damping has not been established.',
                flags=flags, all_signed_blocks_retained=True,
                uncertainty_note='SD and SEM are the scatter of individual corrected products, preserving D/susceptibility covariance. Shared template, baseline family, finite-fit bias, source-force coupling and temperature-interval uncertainty remain separate.')


def main():
    started = time.monotonic()
    audit = json.loads((OUT / 'results.json').read_text())
    inventory = {r['run_id']: r for r in json.loads((ROOT / 'inventory/spectra_metadata.json').read_text())}
    calibrations = json.loads((ROOT / 'conductance/calibrations.json').read_text())['calibrations']
    output = dict(status='in_progress',
                  method='Mean of individual D_i*(Delta_i^2+gamma_i^2)/gamma_ref^2/(Vdrive/Vref)^2; no CB-slope division; no D clipping or SNR-based block selection.',
                  gamma_ref_physical_Hz=GAMMA_REF_HZ, Vref_instrument_V=VREF_V,
                  power_convention='Native stored PSD ordinate unchanged; physical frequency axis saved/2. A and D are integrated powers under the acquisition normalization.',
                  runs=[])
    for record in audit['results']:
        result = calculate(record, inventory[record['run_id']], calibrations[str(record['run_id'])])
        output['runs'].append(result)
        (OUT / 'native_temperature_rulers.json').write_text(json.dumps(output, indent=2, allow_nan=False), encoding='utf-8')
        print('FINISHED', record['run_id'], 'ruler', result['primary_drive_ruler']['mean_W'],
              'SEM', result['primary_drive_ruler']['block_SEM_W'], 'product/pooled',
              result['individual_product_over_pooled_shape_ratio'], flush=True)
    output['status'] = 'complete'
    output['elapsed_seconds'] = round(time.monotonic() - started, 2)
    (OUT / 'native_temperature_rulers.json').write_text(json.dumps(output, indent=2, allow_nan=False), encoding='utf-8')
    print('JSON', OUT / 'native_temperature_rulers.json', flush=True)


if __name__ == '__main__':
    main()
