"""Independent run/temperature-level equipartition-scaling audit.

No signal-amplitude threshold selects records. Frequency and CB derivative
model sensitivity are reported separately from replicate scatter.
"""
import argparse
import collections
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import t as student_t
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent
BASE = OUT.parent
STEPS = np.array([53.5, 60, 70, 80, 90, 100, 120, 140, 160, 180.])
MODEL_KEYS = ['cubic_50uV', 'linear_50uV', 'cubic_100uV', 'linear_100uV', 'cubic_200uV', 'linear_200uV']


def groups(records, area_key='C_nW_V2_S2'):
    output = []
    for step in STEPS:
        found = [r for r in records if r['temperature_step_mK'] == step]
        if not found:
            continue
        T = np.array([r['T_mK'] for r in found])
        C = np.array([r[area_key] for r in found])
        SD = float(np.std(C, ddof=1)) if len(C) > 1 else None
        output.append({'temperature_step_mK': float(step), 'T_mean_mK': float(T.mean()),
                       'C_mean_nW_V2_S2': float(C.mean()), 'run_count': len(C),
                       'run_ids': [r['run_id'] for r in found], 'C_run_SD': SD,
                       'C_run_SEM': SD / np.sqrt(len(C)) if SD is not None else None,
                       'within_run_block_SEM_quadrature_of_mean': float(np.linalg.norm([r['within_run_block_SEM'] for r in found]) / len(C)),
                       'C_min_nW_V2_S2': float(C.min()), 'C_max_nW_V2_S2': float(C.max()),
                       'C_over_T': float(C.mean()/T.mean()),
                       'independent_temperature_repeats': len(set(r['cb_run_id'] for r in found)),
                       'caveat': 'Several spectra share one CB derivative calibration; repeated frame counts do not increase independent run count.'})
    return output


def fit_models(grouped):
    T = np.array([r['T_mean_mK'] for r in grouped])
    C = np.array([r['C_mean_nW_V2_S2'] for r in grouped])
    if len(T) < 2:
        return {'status': 'fewer than 2 temperature groups'}
    n = len(T)
    output = {}
    names = ('proportional_T', 'affine_T', 'power_law') if n >= 3 else ('proportional_T',)
    for name in names:
        if name == 'proportional_T':
            slope = float(np.dot(T,C)/np.dot(T,T))
            prediction = slope*T
            k = 1
            parameters = {'slope_nW_V2_S2_per_mK': slope, 'intercept_nW_V2_S2': 0.}
            jac = T[:, None]
            estimates = np.array([slope])
        elif name == 'affine_T':
            jac = np.c_[T, np.ones(n)]
            estimates = np.linalg.lstsq(jac,C,rcond=None)[0]
            prediction = jac@estimates
            k = 2
            parameters = {'slope_nW_V2_S2_per_mK': float(estimates[0]), 'intercept_nW_V2_S2': float(estimates[1])}
        else:
            result = least_squares(lambda p: np.exp(p[0])*(T/100.)**p[1]-C,
                                   [np.log(max(np.mean(C),1e-20)),1.],bounds=([-50,-5],[50,5]))
            estimates = result.x
            prediction = np.exp(result.x[0])*(T/100.)**result.x[1]
            jac = result.jac
            k = 2
            parameters = {'amplitude_at100mK_nW_V2_S2': float(np.exp(result.x[0])), 'exponent': float(result.x[1])}
        residual = C-prediction
        rss = float(np.dot(residual,residual))
        dof = n-k
        covariance = np.linalg.pinv(jac.T@jac)*rss/dof
        se = np.sqrt(np.diag(covariance))
        quantile = float(student_t.ppf(.975,dof))
        interval = np.c_[estimates-quantile*se,estimates+quantile*se]
        if name == 'power_law':
            parameters['exponent_formal_SE'] = float(se[1])
            parameters['exponent_conditional95_interval'] = interval[1].tolist()
            parameters['amplitude_conditional95_interval'] = np.exp(interval[0]).tolist()
        elif name == 'affine_T':
            parameters['slope_conditional95_interval'] = interval[0].tolist()
            parameters['intercept_conditional95_interval'] = interval[1].tolist()
        else:
            parameters['slope_conditional95_interval'] = interval[0].tolist()
        aicc = n*np.log(max(rss/n,1e-300))+2*k+2*k*(k+1)/(n-k-1) if n>k+1 else None
        output[name] = {'parameters': parameters, 'n_temperature_groups': n, 'n_independent_spectra': sum(g['run_count'] for g in grouped),
                        'degrees_of_freedom': dof, 'RSS': rss, 'RMSE_nW_V2_S2': float(np.sqrt(rss/n)),
                        'AICc_diagnostic': float(aicc) if aicc is not None else None,
                        'predicted_C': prediction.tolist(), 'fractional_residual': (residual/prediction).tolist(),
                        'conditional_interval_note': 'OLS across equally weighted temperature group means; assumes independent homoscedastic group residuals. Intervals omit shared CB derivative model/systematic RF gain uncertainties.',
                        'AICc_note': f'Descriptive model comparison for {n} temperature groups; not a hypothesis test of mode equilibrium.'}
    if n < 3:
        for name in ('affine_T', 'power_law'):
            output[name] = {'status': 'not estimated', 'reason': 'Only 2 temperature groups; a 2-parameter curve would have no residual degrees of freedom.',
                            'n_temperature_groups': n, 'n_independent_spectra': sum(g['run_count'] for g in grouped)}
    return output


def change_slope_model(records, calibrations, model_key):
    changed = []
    for row in records:
        models = calibrations[str(row['run_id'])]['local_slope']['models']
        match = next(m for m in models if m['model'] == model_key)
        if not match.get('valid') or match['near_zero_or_less_than_3sigma']:
            return None
        new = dict(row)
        old_slope = calibrations[str(row['run_id'])]['local_slope']['slope_S_per_V']
        factor = (old_slope/match['slope_S_per_V'])**2
        new['C_nW_V2_S2'] *= factor
        new['within_run_block_SEM'] *= factor
        changed.append(new)
    return changed


def model_sensitivity(records, calibrations):
    models = []
    for key in MODEL_KEYS:
        changed = change_slope_model(records,calibrations,key)
        if changed:
            grouped = groups(changed)
            models.append({'slope_model': key, 'groups': grouped, 'fits': fit_models(grouped)})
    return models


def main(exclude_run_ids=(), output_dir=None):
    excluded_ids = set(map(int, exclude_run_ids))
    destination = Path(output_dir).resolve() if output_dir is not None else OUT
    if excluded_ids and destination.resolve() == OUT.resolve():
        raise ValueError('Run exclusions require a separate --output-dir to preserve the original cached audit outputs.')
    destination.mkdir(parents=True,exist_ok=True)
    analysis = json.loads((BASE/'spectra'/'analysis_summary.json').read_text())
    if len(analysis) != 38:
        raise RuntimeError(f'Analysis still running: {len(analysis)}/38 records. Run this audit after completion.')
    missing_ids = excluded_ids - {r['run_id'] for r in analysis}
    if missing_ids:
        raise ValueError(f'Requested excluded run IDs absent from cached analysis: {sorted(missing_ids)}')
    cb = json.loads((BASE/'conductance'/'calibrations.json').read_text())['calibrations']
    extraction = {r['run_id']:r for r in json.loads((BASE/'spectra'/'extraction_summary.json').read_text())}
    rows = []
    exclusions = []
    for record in analysis:
        rid = record['run_id']
        if rid in excluded_ids:
            exclusions.append({'run_id': rid, 'spectrum_number': record.get('spectrum_number'),
                               'T_mean_mK': record.get('T_mean_mK'), 'reason': 'User-requested exclusion',
                               'scientific_reason_assumed': False})
            continue
        if not record.get('present'):
            exclusions.append({'run_id':rid,'reason':'Empty result table'})
            continue
        ext = extraction[rid]
        cal = cb[str(rid)]
        expected_no = (ext.get('nr_reps_nodrive') or ext.get('expected_nodrive_frames'))
        # The extraction assigns an acquisition class; additionally compare
        # against authoritative metadata expectedcounts without any SNRcut.
        inv = next(r for r in json.loads((BASE/'inventory'/'spectra_metadata.json').read_text()) if r['run_id']==rid)
        md = inv['metadata']
        full_no = (md.get('nr_reps_nodrive') or 0)*(md.get('nr_bursts') or 0)
        full_drive = (md.get('nr_reps_drive') or 0)*(md.get('nr_bursts') or 0)
        complete = record['undriven_frames']==full_no and record['driven_frames']==full_drive and full_no>0
        proper = bool(record.get('usable_mode')) and cal['spectrum_configuration']['rf_oscillator0_Hz']>100e6 and cal['spectrum_configuration']['drive_oscillator1_Hz']>100e6
        if not proper or not complete or record.get('partial'):
            exclusions.append({'run_id':rid,'reason':'Configuration anomaly' if not proper else 'Acquisition incomplete','undriven_frames':record['undriven_frames'],'driven_frames':record['driven_frames']})
            continue
        C = record.get('CB_scaled_area_W_V2_S2')
        if C is None:
            exclusions.append({'run_id':rid,'reason':'Measured CB slope unavailable'})
            continue
        T = record['T_mean_mK']
        row = {'run_id':rid,'spectrum_number':record['spectrum_number'],'T_mK':T,
               'temperature_step_mK':float(STEPS[np.argmin(np.abs(STEPS-T))]),
               'C_nW_V2_S2':C*1e9,'within_run_block_SEM':record['CB_scaled_SEM_W_V2_S2']*1e9,
               'C_slope_model_min':record['CB_model_scaled_min_W_V2_S2']*1e9,
               'C_slope_model_max':record['CB_model_scaled_max_W_V2_S2']*1e9,
               'cb_run_id':cal['conductance_run_id'],'fresh_strict_CB':cal['calibration_match_eligible'],
               'native':record['native_bins']>1000,'native_bins':record['native_bins'],
               'temperature_bracket_min_mK':record['T_bracket_min_mK'],
               'temperature_bracket_max_mK':record['T_bracket_max_mK'],
               'fit_quality_flags':record['quality_flags'],
               'native_to_comparable_area_ratio':record.get('native_to_comparable_area_ratio')}
        if record.get('native_pooled_fit'):
            slope=cal['local_slope']['slope_S_per_V']
            row['native_C_nW_V2_S2']=record['native_pooled_fit']['area_W']/slope**2*1e9
            row['native_C_nominal_SE']=record['native_pooled_fit']['area_error_W']/slope**2*1e9
        rows.append(row)
    primary = [r for r in rows if r['fresh_strict_CB']]
    provisional = [r for r in rows if not r['fresh_strict_CB']]
    grouped=groups(primary)
    grouped_all=groups(rows)
    if len(grouped) < 3:
        raise ValueError('At least 3 retained primary temperature groups are required for this full scaling audit.')
    fit_primary=fit_models(grouped)
    fit_all=fit_models(grouped_all)
    sensitivity=model_sensitivity(primary,cb)
    frequency_scenarios=[]
    for early_factor in (.5,1.,2.):
        changed=[]
        for row in primary:
            new=dict(row)
            if not row['native']:
                new['C_nW_V2_S2']*=early_factor
                new['within_run_block_SEM']*=early_factor
            changed.append(new)
        frequency_scenarios.append({'early_C_multiplier':early_factor,
                                   'early_physical_per_saved_axis':.5*early_factor,
                                   'native_physical_per_saved_axis':.5,
                                   'groups':groups(changed),'fits':fit_models(groups(changed))})
    native=[{**r,'C_nW_V2_S2':r['native_C_nW_V2_S2'], 'within_run_block_SEM':r['native_C_nominal_SE']} for r in primary if r['native']]
    native_groups=groups(native)
    native_temperature_steps = [g['temperature_step_mK'] for g in native_groups]
    native_temperature_text = ', '.join(f'{temperature:g}' for temperature in native_temperature_steps)
    singleton_steps = [g['temperature_step_mK'] for g in native_groups if g['run_count'] == 1]
    singleton_text = ', '.join(f'{temperature:g}' for temperature in singleton_steps)
    ratios=np.array([g['C_over_T'] for g in grouped])
    output={'selection_rule':'All complete, proper RF maps with a fresh strict CB match; no amplitude, SNR, or fit quality threshold. Complete provisional CB maps retained separately. Frame counts do not count as independent measurements.',
            'units':'C_G plotted in nW*Vg^2/S^2; C_G=Athermal/|dG/dVg|^2.',
            'user_requested_excluded_run_ids': sorted(excluded_ids),
            'exclusion_note': 'Exclusion explicitly requested by the user; no scientific reason assumed.' if excluded_ids else None,
            'primary_records':primary,'provisional_records':provisional,'excluded_records':exclusions,
            'primary_groups':grouped,'groups_with_provisional':grouped_all,
            'primary_fits':fit_primary,'fits_with_provisional':fit_all,
            'slope_model_sensitivity':sensitivity,'frequency_axis_sensitivity':frequency_scenarios,
            'native_only_records':native,'native_only_groups':native_groups,'native_only_fits':fit_models(native_groups),
            'equipartition_ratio_summary':{'C_over_T_min':float(ratios.min()),'C_over_T_max':float(ratios.max()),
                                          'range_ratio':float(ratios.max()/ratios.min()),
                                          'CV_across_temperature_groups':float(np.std(ratios,ddof=1)/np.mean(ratios))},
            'important_limits':['Absolute mode temperature cannot be inferred without independent motion/drive force/gain calibration.',
                                f'The native only check has {len(native_groups)} temperatures: {native_temperature_text} mK. Runs 2071 and 2075 are both 140 mK.',
                                f'{singleton_text} mK has one full map per temperature; its block SEM does not establish repeatability between runs.',
                                'Early physical frequency conversion factor1/2 remains conditional; converting all axes by a common factor rescales areas but does not change exponent. Changing only early axes changes the relative early/native trend.',
                                'Shared CB slope uncertainty is correlated for runs sharing CB. Model sensitivity applies one common derivative method to each CB; shaded ranges are not confidence intervals.',
                                'C_G still assumes stable sourceRFvoltage/electronicgain and a temperature-independent displacement-to-gate coupling.',
                                'Comparison models fit equally weighted temperature group means to prevent4 maps at80 mK dominating the temperature trend.',
                                'Physical axis scenarios are Jacobian rescalings of integrated fit areas; they do not refit background functions.'],
            'checks':{'input_records':len(analysis),'primary_spectra':len(primary),'primary_temperature_groups':len(grouped),
                      'provisional_complete_spectra':len(provisional), 'user_requested_excluded_records':len(excluded_ids),
                      'native_only_spectra':len(native), 'native_only_temperature_groups':len(native_groups),
                      'requested_exclusions_absent_from_retained_records':not any(r['run_id'] in excluded_ids for r in rows),
                      'all_records_accounted_for':len(rows)+len(exclusions)==38}}
    if excluded_ids:
        output['selection_rule'] += ' Explicit user-requested exclusions: ' + ', '.join(map(str, sorted(excluded_ids))) + '; no scientific reason assumed.'
    output['summary_table']=[
        {'model':name,'n_runs':len(primary),'n_temperature_groups':len(grouped),
         'RMSE_nW_V2_S2':result['RMSE_nW_V2_S2'],
         'AICc_diagnostic':result['AICc_diagnostic'],'parameters':result['parameters']}
        for name,result in fit_primary.items()]
    output['sensitivity_summary']={
        'CB_shared_derivative_model_exponent_range':[min(s['fits']['power_law']['parameters']['exponent'] for s in sensitivity),max(s['fits']['power_law']['parameters']['exponent'] for s in sensitivity)],
        'early_axis_scenarios':[{'early_physical_per_saved_axis':s['early_physical_per_saved_axis'],'early_C_multiplier':s['early_C_multiplier'],'power_exponent':s['fits']['power_law']['parameters']['exponent']} for s in frequency_scenarios],
        'native_pooled_vs_comparable_pooled_area_ratio_range':[min(r['native_to_comparable_area_ratio'] for r in native),max(r['native_to_comparable_area_ratio'] for r in native)],
        'pale_plot_bars':'CB derivative model range, not confidence intervals.',
        'replicate_unit':f'Spectrum run; group means at {len(grouped)} unique temperatures. CB calibration is shared by spectra using the same CB scan.'}
    output['revision_summary'] = {
        'primary_spectra':len(primary), 'primary_temperature_groups':len(grouped),
        'primary_temperature_steps_mK':[g['temperature_step_mK'] for g in grouped],
        'native_only_spectra':len(native), 'native_only_temperature_groups':len(native_groups),
        'native_only_temperature_steps_mK':native_temperature_steps,
        'power_exponent':fit_primary['power_law']['parameters']['exponent'],
        'power_exponent_conditional95_interval':fit_primary['power_law']['parameters']['exponent_conditional95_interval'],
        'native_only_model_limit':'Two temperatures cannot independently test a free affine or power-law scaling model.' if len(native_groups)==2 else 'Only a few native temperature groups; do not infer absolute mode temperature.',
        'user_requested_exclusion':sorted(excluded_ids)}
    if not output['checks']['all_records_accounted_for'] or not output['checks']['requested_exclusions_absent_from_retained_records']:
        raise AssertionError(output['checks'])
    (destination/'scaling_audit.json').write_text(json.dumps(output,indent=2,allow_nan=False),encoding='utf-8')
    make_plots(output, destination)
    print('PRIMARY',[(r['run_id'],round(r['T_mK'],2),round(r['C_nW_V2_S2'],4)) for r in primary])
    print('PRIMARY_FITS',fit_primary)
    print('NATIVE_FITS',output['native_only_fits'])
    print('SLOPE_EXPONENT_RANGE',[s['fits']['power_law']['parameters']['exponent'] for s in sensitivity])
    print('FREQUENCY_EXPONENTS',[(s['early_C_multiplier'],s['fits']['power_law']['parameters']['exponent']) for s in frequency_scenarios])
    return output


def make_plots(data, output_dir=None):
    destination = Path(output_dir) if output_dir is not None else OUT
    plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(1,2,figsize=(13,5.4))
    primary=data['primary_records']; provisional=data['provisional_records']; grouped=data['primary_groups']
    slope=data['primary_fits']['proportional_T']['parameters']['slope_nW_V2_S2_per_mK']
    for ax,ratio in zip(axes,(False,True)):
        for row in primary:
            factor=1/(slope*row['T_mK']) if ratio else 1
            ax.errorbar(row['T_mK'],row['C_nW_V2_S2']*factor,yerr=row['within_run_block_SEM']*factor,
                        marker='o',ms=4,color='#367895',alpha=.48,capsize=2,lw=.75)
        for row in provisional:
            factor=1/(slope*row['T_mK']) if ratio else 1
            ax.errorbar(row['T_mK'],row['C_nW_V2_S2']*factor,yerr=row['within_run_block_SEM']*factor,
                        marker='o',mfc='white',ms=5,color='#777777',capsize=2,lw=.75)
        for group in grouped:
            step=group['temperature_step_mK']
            relevant=[r for r in primary if r['temperature_step_mK']==step]
            low=min(np.mean([r['C_slope_model_min'] for r in relevant]),group['C_mean_nW_V2_S2'])
            high=max(np.mean([r['C_slope_model_max'] for r in relevant]),group['C_mean_nW_V2_S2'])
            factor=1/(slope*group['T_mean_mK']) if ratio else 1
            ax.plot([group['T_mean_mK']]*2,[low*factor,high*factor],color='#60a0bc',lw=9,alpha=.17,solid_capstyle='butt')
            ax.plot(group['T_mean_mK'],group['C_mean_nW_V2_S2']*factor,'o',ms=6,color='#164963')
            if group['C_run_SEM'] is not None:
                ax.errorbar(group['T_mean_mK'],group['C_mean_nW_V2_S2']*factor,yerr=group['C_run_SEM']*factor,color='#164963',capsize=3,lw=1.5)
            ax.annotate(f"n={group['run_count']}",(group['T_mean_mK'],group['C_mean_nW_V2_S2']*factor),xytext=(5,7),textcoords='offset points',fontsize=8)
        ax.grid(alpha=.17)
        ax.set_xlabel('Measured MC plate temperature (mK)')
    max_temperature = max(r['T_mK'] for r in primary)
    T=np.linspace(40,max_temperature+10,250)
    axes[0].plot(T,slope*T,'--',color='#25485f',lw=1.5,label='Proportional T fit: fresh CB group means')
    pars=data['primary_fits']['affine_T']['parameters']
    axes[0].plot(T,pars['slope_nW_V2_S2_per_mK']*T+pars['intercept_nW_V2_S2'],':',color='#b57932',label='Free affine fit')
    axes[0].set_ylabel(r'$C_G=A_{thermal}/|dG/dV_g|^2$ (nW Vg$^2$/S$^2$)')
    axes[1].axhline(1,ls='--',color='#25485f',lw=1.5)
    axes[1].set_ylabel(r'$C_G/(aT)$; $a$ from proportional fit')
    axes[0].legend(fontsize=8,loc='upper left')
    axes[0].set_title('Integrated thermal area vs plate temperature',fontsize=11)
    axes[1].set_title('Equipartition predicts a constant ratio',fontsize=10)
    fig.text(.07,.065,f"{len(primary)} complete spectra at {len(grouped)} temperatures; records sharing a CB scan also share calibration uncertainty. Gray: provisional older CB.",fontsize=8)
    fig.text(.07,.041,'Pale bars: CB derivative model range, not confidence intervals. Thin: within run block SEM. Large points: means with equal run weights.',fontsize=8)
    exclusion_note = 'User-requested exclusion: run_id=' + ', '.join(map(str,data['user_requested_excluded_run_ids'])) + '. Other selection rules unchanged; mode temperature remains uncalibrated.' if data['user_requested_excluded_run_ids'] else 'Group SEM shown when repeated spectra exist. No signal strength selection. Absolute mode temperature remains uncalibrated.'
    fig.text(.07,.017,exclusion_note,fontsize=8)
    fig.subplots_adjust(left=.07,right=.985,bottom=.16,top=.89,wspace=.28)
    fig.savefig(destination/'temperature_scaling.png',dpi=180)
    fig.savefig(destination/'temperature_scaling.pdf')
    fig.savefig(destination/'scaling_comparison.png',dpi=180)
    plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(13,5.4))
    colors=['#c47d35','#2a718e','#914b5d']
    for scenario,color in zip(data['frequency_axis_sensitivity'],colors):
        g=scenario['groups']
        label=f"Early area ×{scenario['early_C_multiplier']:g}; native fixed"
        axes[0].plot([x['T_mean_mK'] for x in g],[x['C_mean_nW_V2_S2'] for x in g],'o-',ms=4,color=color,label=label)
    for model in data['slope_model_sensitivity']:
        axes[0].plot([g['T_mean_mK'] for g in model['groups']],[g['C_mean_nW_V2_S2'] for g in model['groups']],color='#2a718e',alpha=.13,lw=1)
    axes[0].set_title('Conditional early frequency axis sensitivity',fontsize=11)
    axes[0].set_ylabel('Conductance normalized area (nW Vg²/S²)')
    axes[0].legend(fontsize=8)
    native=data['native_only_records']
    for row in native:
        axes[1].errorbar(row['T_mK'],row['C_nW_V2_S2'],yerr=row['within_run_block_SEM'],marker='o',capsize=3,color='#22556e')
        offset=(5,-18) if row['run_id']==2071 else ((-68,7) if row['run_id']==2081 else (5,9))
        axes[1].annotate(f"run_id={row['run_id']}",(row['T_mK'],row['C_nW_V2_S2']),xytext=offset,textcoords='offset points',fontsize=8)
    p=data['native_only_fits']['proportional_T']['parameters']
    Tn=np.linspace(min(r['T_mK'] for r in native)-10,max(r['T_mK'] for r in native)+10,100)
    axes[1].plot(Tn,p['slope_nW_V2_S2_per_mK']*Tn,'--',color='#6c7880',label='Native pooled area ∝T fit')
    native_temperatures = ', '.join(f"{g['temperature_step_mK']:g}" for g in data['native_only_groups'])
    axes[1].set_title(f'Native only: {native_temperatures} mK',fontsize=11)
    axes[1].set_ylabel('Native pooled fit area / CB slope² (nW Vg²/S²)')
    axes[1].legend(fontsize=8)
    for ax in axes:
        ax.set_xlabel('Measured MC plate temperature (mK)')
        ax.grid(alpha=.17)
    fig.text(.07,.065,'Early physical/saved axis baseline=0.5. Alternatives rescale only early areas; native factor 0.5 is independently validated.',fontsize=8)
    fig.text(.07,.041,f"Faint blue curves: six shared CB derivative choices. Native pooled fits: {len(native)} maps at {len(data['native_only_groups'])} temperatures, including two at 140 mK.",fontsize=8)
    native_limit = 'Only two native temperatures; free affine/power-law comparison is not estimated. Excluded run_id=' + ', '.join(map(str,data['user_requested_excluded_run_ids'])) + '.' if len(data['native_only_groups'])==2 else 'Native error bars: nominal pooled fit covariance; 160/180 mK each have one full map. Neither panel establishes absolute mode temperature.'
    fig.text(.07,.017,native_limit,fontsize=8)
    fig.subplots_adjust(left=.07,right=.985,bottom=.16,top=.89,wspace=.28)
    fig.savefig(destination/'sensitivity_models.png',dpi=180)
    fig.savefig(destination/'sensitivity_models.pdf')
    fig.savefig(destination/'native_only_scaling.png',dpi=180)
    plt.close(fig)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exclude-run-id', type=int, action='append', default=[], help='Explicit user-requested run exclusion; repeat for several IDs.')
    parser.add_argument('--output-dir', type=Path, help='Destination for revised artifacts; required with run exclusions to preserve original outputs.')
    args = parser.parse_args()
    main(exclude_run_ids=args.exclude_run_id, output_dir=args.output_dir)
