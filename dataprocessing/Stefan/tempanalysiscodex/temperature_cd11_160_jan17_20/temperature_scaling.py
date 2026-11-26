"""Temperature-group scaling audit using cached all-frame fits and the plate log.

No spectrum is removed from the atlas. Fit eligibility uses recorded acquisition
coverage, plate settling and source/CB configuration; never fitted signal size.
"""
import copy
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import t as student_t, chi2

ROOT = Path(__file__).resolve().parent
DEST = ROOT / 'temperature/scaling'
STEPS = np.array([60., 80., 100., 120., 140., 160., 200.])
SLOPE_MODELS = ['cubic_50uV', 'linear_50uV', 'cubic_100uV',
                'linear_100uV', 'cubic_200uV', 'linear_200uV']


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def groups(records):
    result = []
    for step in STEPS:
        rr = [r for r in records if r['temperature_group_mK'] == step]
        if not rr:
            continue
        C = np.array([r['C_nW_V2_S2'] for r in rr])
        T = np.array([r['T_mean_mK'] for r in rr])
        se = np.array([r['block_SEM_nW_V2_S2'] for r in rr])
        n = len(rr)
        variance = float(np.var(C, ddof=1)) if n > 1 else 0.
        between = max(variance - float(np.mean(se**2)), 0.)
        # Equal contributions from independent acquisitions, not from frames.
        group_sem = np.sqrt(between/n + np.sum(se**2)/n**2)
        result.append({'temperature_group_mK':float(step), 'T_mean_mK':float(T.mean()),
                       'T_mean_min_mK':float(T.min()), 'T_mean_max_mK':float(T.max()),
                       'T_acquisition_min_mK':min(r['T_min_mK'] for r in rr),
                       'T_acquisition_max_mK':max(r['T_max_mK'] for r in rr),
                       'C_mean_nW_V2_S2':float(C.mean()), 'C_run_SD':float(np.sqrt(variance)),
                       'C_group_SEM':float(group_sem), 'between_run_variance':between,
                       'C_over_T':float(C.mean()/T.mean()),
                       'A_mean_pW':float(np.mean([r['area_pW'] for r in rr])),
                       'HWHM_mean_saved_Hz':float(np.mean([r['gamma_Hz'] for r in rr])),
                       'run_count':n, 'run_ids':[r['run_id'] for r in rr],
                       'spectrum_numbers':[r['spectrum_number'] for r in rr],
                       'independent_CB_scan_count':len(set(r['conductance_run_id'] for r in rr))})
    return result


def fit_models(grouped, weighted=False):
    T = np.array([g['T_mean_mK'] for g in grouped])
    C = np.array([g['C_mean_nW_V2_S2'] for g in grouped])
    sigma = np.array([g['C_group_SEM'] for g in grouped]) if weighted else np.ones(len(T))
    output = {}
    for name, k in [('proportional_T',1), ('affine_T',2), ('power_law',2)]:
        if len(T) <= k:
            continue
        if name in ('proportional_T', 'affine_T'):
            jac = T[:,None] if k == 1 else np.c_[T,np.ones(len(T))]
            jw = jac/sigma[:,None]
            estimates = np.linalg.lstsq(jw,C/sigma,rcond=None)[0]
            prediction = jac@estimates
            parameters = {'slope_per_mK':float(estimates[0]),
                          'intercept':0. if k == 1 else float(estimates[1])}
        else:
            fit = least_squares(lambda p:(np.exp(p[0])*(T/100.)**p[1]-C)/sigma,
                                [np.log(np.mean(C)),1.],bounds=([-30.,-5.],[30.,5.]))
            estimates = fit.x
            prediction = np.exp(estimates[0])*(T/100.)**estimates[1]
            jw = fit.jac
            parameters = {'amplitude_at_100mK':float(np.exp(estimates[0])),
                          'exponent':float(estimates[1])}
        residual = C-prediction
        dof = len(T)-k
        rss = float(np.dot(residual,residual))
        objective = float(np.dot(residual/sigma,residual/sigma))
        # Intervals condition on the chosen slope/background/gain model.
        scale = max(1.,objective/dof) if weighted else objective/dof
        cov = np.linalg.pinv(jw.T@jw)*scale
        se = np.sqrt(np.diag(cov))
        quantile = student_t.ppf(.975,dof)
        ci = np.c_[estimates-quantile*se,estimates+quantile*se]
        if name == 'power_law':
            parameters['exponent_conditional95_interval'] = ci[1].tolist()
            parameters['amplitude_conditional95_interval'] = np.exp(ci[0]).tolist()
        else:
            parameters['slope_conditional95_interval'] = ci[0].tolist()
            if k == 2:
                parameters['intercept_conditional95_interval'] = ci[1].tolist()
        aicc = (len(T)*np.log(max(rss/len(T),1e-300))+2*k+2*k*(k+1)/(len(T)-k-1)
                if len(T)>k+1 else None)
        output[name] = {'parameters':parameters,'degrees_of_freedom':dof,
                        'n_temperature_groups':len(T),
                        'n_spectra':sum(g['run_count'] for g in grouped),
                        'RMSE':float(np.sqrt(rss/len(T))), 'RSS':rss,
                        'prediction':prediction.tolist(),
                        'AICc_descriptive_OLS':float(aicc) if not weighted and aicc is not None else None,
                        'chi_square':objective if weighted else None,
                        'chi_square_conditional_p':float(chi2.sf(objective,dof)) if weighted else None,
                        'fit_note':('Group-SEM weighted; covariance inflated if residual variance exceeds stated SEM.' if weighted else
                                    'Equal weight for each temperature-group mean; Student-t interval from group residuals.')+
                                   ' Omits shared derivative/background/RF-gain systematics and does not test absolute thermal equilibrium.'}
    return output


def fitted_scenario(label, records):
    gg=groups(records)
    return {'label':label,'groups':gg,'fits':fit_models(gg),
            'n_spectra':len(records),'run_ids':[r['run_id'] for r in records]}


def main(max_temperature_step=None):
    destination=DEST if max_temperature_step is None else ROOT/f'temperature/scaling_up_to_{max_temperature_step:g}mK'
    destination.mkdir(parents=True,exist_ok=True)
    analysis=read(ROOT/'spectra/analysis_summary.json')
    temps={r['run_id']:r for r in read(ROOT/'temperature/per_run_temperatures.json')}
    cal=read(ROOT/'conductance/calibrations.json')['calibrations']
    all_rows=[]
    for r in analysis:
        if not r['present']:
            continue
        rid=r['run_id'];t=temps[rid];stats=t['acquisition_stats'];c=cal[str(rid)]
        reasons=[]
        if not stats['valid_completion_timestamp']:reasons.append('Missing/invalid completion timestamp: only start temperature is known')
        if stats['log_coverage_fraction']<1.-1e-9:reasons.append('Incomplete plate-log coverage')
        if stats['plate_varying_during_acquisition']:reasons.append('Plate range exceeds max(3 mK, 5% mean) during acquisition')
        if stats['plate_step_within_preceding_20min']:reasons.append('Plate step in preceding 20 minutes')
        if not c['normalization_eligible_with_temperature']:reasons.append('CB configuration/temperature mismatch')
        if r['source_amplitude_ambiguity']:reasons.append('10 mV name disagrees with 20 mV saved source')
        T=r['T_mean_mK']
        row={'run_id':rid,'spectrum_number':r['spectrum_number'],'conductance_run_id':c['conductance_run_id'],
             'start_local':r['start_local'],'T_mean_mK':T,
             'T_min_mK':r['T_min_mK'],'T_max_mK':r['T_max_mK'],
             'temperature_group_mK':float(STEPS[np.argmin(abs(STEPS-T))]) if T is not None else None,
             'C_nW_V2_S2':r['CB_scaled_area_W_V2_S2']*1e9,
             'block_SEM_nW_V2_S2':r['CB_scaled_SEM_W_V2_S2']*1e9,
             'area_pW':r['primary_area_W_savedaxis']*1e12,
             'gamma_Hz':r['pooled_fit']['gamma_HWHM_Hz'],
             'slope_S_per_V':abs(c['local_slope']['slope_S_per_V']),
             'eligible_for_primary_fit':not reasons,'review_reasons':reasons,
             'source_amplitude_ambiguity':r['source_amplitude_ambiguity'],
             'plate_range_mK':stats['T_range_mK'],
             'preceding_20min_range_mK':stats['preceding_20min_temperature_range_mK'],
             'CB_slope_model_range_nW':np.array(r['CB_slope_model_range']).tolist(),
             'CB_background_model_range_nW':np.array(r['CB_background_model_range']).tolist()}
        # Stored ranges are in SI; convert to plotted units.
        row['CB_slope_model_range_nW']=[x*1e9 for x in row['CB_slope_model_range_nW']]
        row['CB_background_model_range_nW']=[x*1e9 for x in row['CB_background_model_range_nW']]
        all_rows.append(row)
    removed=[]
    if max_temperature_step is not None:
        removed=[r for r in all_rows if r['temperature_group_mK']>max_temperature_step]
        all_rows=[r for r in all_rows if r['temperature_group_mK']<=max_temperature_step]
    primary=[r for r in all_rows if r['eligible_for_primary_fit']]
    gg=groups(primary)
    sensitivities=[]
    for key in SLOPE_MODELS:
        changed=copy.deepcopy(primary)
        for r in changed:
            models=cal[str(r['run_id'])]['local_slope']['models']
            m=next(m for m in models if m['model']==key)
            if not m.get('valid') or m['near_zero_or_less_than_3sigma']:
                break
            factor=(r['slope_S_per_V']/m['slope_S_per_V'])**2
            r['C_nW_V2_S2']*=factor;r['block_SEM_nW_V2_S2']*=factor
        else:
            sensitivities.append(fitted_scenario('CB '+key,changed))
    for halfwidth in (1000.,2000.):
        changed=copy.deepcopy(primary)
        for r in changed:
            src=next(x for x in analysis if x['run_id']==r['run_id'])
            m=next(m for m in src['background_alternatives'] if m['background_degree']==2 and
                   m['fit_halfwidth_saved_Hz']==halfwidth)
            factor=m['area_W']/src['primary_area_W_savedaxis']
            r['C_nW_V2_S2']*=factor;r['block_SEM_nW_V2_S2']*=factor
        sensitivities.append(fitted_scenario('Quadratic background +/-'+str(int(halfwidth))+' Hz',changed))
    # These never change the displayed set; they expose fit-eligibility dependence.
    only_during=[r for r in all_rows if all(reason=='Plate step in preceding 20 minutes' for reason in r['review_reasons'])]
    sensitivities.append(fitted_scenario('Stable during acquisition, without lookback requirement',only_during))
    sensitivities.append(fitted_scenario(f'All {len(all_rows)} maps, including review/start-only records',all_rows))
    tighter=[r for r in primary if r['plate_range_mK']<=max(1.,.02*r['T_mean_mK']) and
             r['preceding_20min_range_mK']<=max(1.,.02*r['T_mean_mK'])]
    sensitivities.append(fitted_scenario('Stricter plate stability: max(1 mK, 2%)',tighter))
    long_only=[r for r in primary if next(x for x in analysis if x['run_id']==r['run_id'])['undriven_frames']==800]
    sensitivities.append(fitted_scenario('Long 800-frame maps only',long_only))
    # Descriptive within-step resampling; does not resample/calibrate common RF gain.
    rng=np.random.default_rng(20250120);bs=[]
    for _ in range(2000):
        sampled=[]
        for step in STEPS:
            rr=[r for r in primary if r['temperature_group_mK']==step]
            if not rr:continue
            sampled.extend(rr[i] for i in rng.integers(0,len(rr),len(rr)))
        fit=fit_models(groups(sampled))['power_law']['parameters']
        bs.append(fit['exponent'])
    pfit=fit_models(gg)
    result={'temperature_csv':read(ROOT/'temperature/status.json')['temperature_csv'],
            'user_requested_max_temperature_step_mK':max_temperature_step,
            'temperature_cut_rule':'Keep the nominal/nearest measured temperature step, including small fluctuations about 140 mK. No cut within a retained spectrum.',
            'user_requested_removed_run_ids':[r['run_id'] for r in removed],
            'selection_rule':'All maps shown; primary fit uses complete endpoints, full log coverage, fresh same-temperature CB, '
                             'unambiguous recorded source, plate range <=max(3 mK,5%) during acquisition and preceding 20 min. No SNR/area cut.',
            'grouping_rule':'Nearest observed step (60,80,100,120,140,160,200 mK); use actual group mean T, not rounded step. '
                            'The lowest group comprises the 61-66 mK cooling tail. Equal weight per run within groups and per group in primary OLS.',
            'all_records':all_rows,'primary_records':primary,
            'review_records':[r for r in all_rows if not r['eligible_for_primary_fit']],
            'primary_groups':gg,'primary_fits':pfit,'group_SEM_weighted_fits':fit_models(gg,weighted=True),
            'sensitivity_scenarios':sensitivities,
            'within_step_run_bootstrap':{'resamples':len(bs),'seed':20250120,
                                        'exponent_percentile95_interval':np.quantile(bs,[.025,.975]).tolist(),
                                        'note':'Conditional on observed steps and fixed derivative/background models; shared gain or calibration errors are not bootstrapped.'},
            'C_over_T_high_to_low_ratio':gg[-1]['C_over_T']/gg[0]['C_over_T'],
            'absolute_mode_temperature_established':False,
            'interpretation':'Rising relative thermal-motion proxy; absolute mode temperature is not established. '
                             'Offsets, temperature-dependent transduction and saved-magnitude compression remain calibration limits.'}
    (destination/'scaling_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    with (destination/'temperature_groups.csv').open('w',newline='',encoding='utf-8') as f:
        keys=['temperature_group_mK','T_mean_mK','run_count','C_mean_nW_V2_S2','C_group_SEM','C_run_SD','C_over_T','A_mean_pW','HWHM_mean_saved_Hz']
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows({k:g[k] for k in keys} for g in gg)
    summary_path=ROOT/'thermal_area_summary.csv'
    with summary_path.open(newline='',encoding='utf-8') as f:
        reader=csv.DictReader(f);summary=list(reader);keys=reader.fieldnames
    by_id={r['run_id']:r for r in all_rows}
    extra=['eligible_for_primary_temperature_fit','temperature_fit_review_reasons']
    keys=[k for k in keys if k not in extra]+extra
    for row in summary:
        src=by_id.get(int(row['run_id']))
        row['eligible_for_primary_temperature_fit']=src['eligible_for_primary_fit'] if src else False
        row['temperature_fit_review_reasons']='; '.join(src['review_reasons']) if src else 'Empty result table'
    if max_temperature_step is not None:
        retained_ids={r['run_id'] for r in analysis if r.get('T_mean_mK') is not None and
                      STEPS[np.argmin(abs(STEPS-r['T_mean_mK']))]<=max_temperature_step}
        summary=[r for r in summary if int(r['run_id']) in retained_ids]
        summary_path=destination/'thermal_area_summary.csv'
    with summary_path.open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows(summary)
    print('PRIMARY',len(primary),'runs',len(gg),'temperature groups',flush=True)
    print('REVIEW',[(r['run_id'],r['review_reasons']) for r in result['review_records']],flush=True)
    print('GROUPS',[(round(g['T_mean_mK'],2),g['run_count'],round(g['C_mean_nW_V2_S2'],3)) for g in gg],flush=True)
    print('POWER LAW',pfit['power_law']['parameters'],flush=True)
    print('AFFINE',pfit['affine_T']['parameters'],flush=True)
    print('SENSITIVITIES',[(s['label'],round(s['fits']['power_law']['parameters']['exponent'],3)) for s in sensitivities],flush=True)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-temperature-step-mK',type=float,choices=STEPS.tolist())
    args=parser.parse_args()
    main(args.max_temperature_step_mK)
