"""March temperature linkage; distinguish named temperatures from matched plate logs."""
import argparse
import csv
from datetime import datetime,timezone
import importlib.util
import json
from pathlib import Path
import re

import numpy as np

HERE=Path(__file__).resolve().parent


def read(path):
    return json.loads(Path(path).read_text(encoding='utf-8'))


def named_temperature(name):
    match=re.search(r'temp\s*=\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?)\s*(mk|k)?',name,re.I)
    if not match:return None
    value=float(match.group(1));unit=(match.group(2) or '').lower()
    return value if unit=='mk' or (not unit and value>2.) else value*1000.


def match_temperatures(folder,csv_path=None):
    folder=Path(folder);dest=folder/'temperature';dest.mkdir(exist_ok=True)
    inv=read(folder/'inventory/inventory_summary.json');records=read(folder/'inventory/detailed_inventory.json')['runs']
    log=None
    if csv_path:
        source=HERE.parent/'temperature_cd11_160_jan17_20/temperature/log_helpers.py'
        spec=importlib.util.spec_from_file_location('march_plate_log_helpers',source)
        module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
        log=module.load(csv_path)
        with Path(csv_path).open(newline='',encoding='utf-8-sig') as f:csvrows=list(csv.DictReader(f))
        audit=log.audit
        audit['acquisition_display_timezone']='Europe/Paris; timezone-aware CET/CEST with March30 transition'
        audit['logger_timezone']='Offsets are taken from timezone-aware sample timestamps in the supplied CSV'
        audit['utc_alignment']='Actual sample_timestamp_utc checked against other timezone-aware sample columns; no fitted time shift.'
        audit['target_dates']=inv.get('target_dates_local')
        target=[r['run_timestamp'] for r in records]
        lo,hi=min(target),max(target)
        for gap in audit['gaps_longer_than_90s']:
            a=datetime.fromisoformat(gap['start_local']).timestamp();b=datetime.fromisoformat(gap['end_local']).timestamp()
            gap['overlaps_target_dates']=a<hi and b>lo
        (dest/'log_audit.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
        np.savez_compressed(dest/'samples.npz',times_utc_s=log.times,temperature_mK=log.temps)
    daily_path=HERE.parents[2]/'CD11_D7_C1_mc_plate_daily_min_max_2024-03_to_2025-05.txt'
    daily={}
    if daily_path.exists():
        a=np.genfromtxt(daily_path,names=True,dtype=None,encoding='utf-8')
        for r in a:daily[str(r[0])]=[float(r[1])*1000.,float(r[2])*1000.]
    result=[]
    for r in records:
        nominal=named_temperature(r['experiment']);bounds=daily.get(r['start_local'][:10]);end=r.get('completed_timestamp')
        mc=[v for k,v in r.get('snapshot_values',{}).items() if 'triton' in k.lower() and k.endswith('.parameters.MC')]
        snap_T=1000.*float(mc[0]) if len(mc)==1 and isinstance(mc[0],(int,float)) else None
        saved_T=r.get('metadata',{}).get('Temperature')
        saved_T=1000.*float(saved_T) if isinstance(saved_T,(int,float)) else None
        recorded=saved_T if saved_T is not None else snap_T
        valid=end is not None and 0<=end-r['run_timestamp']<=6*3600
        item={'run_id':r['run_id'],'start_local':r['start_local'],'T_named_mK':nominal,
              'daily_plate_range_mK':bounds,'T_mean_mK':None,'T_start_mK':None,
              'T_min_mK':None,'T_max_mK':None,'T_for_plot_mK':nominal,
              'temperature_source':'Experiment-name value; no exact MC log supplied',
              'temperature_confirmed_by_exact_log':False,'valid_completion_endpoint':valid,
              'flags':[]}
        item.update(T_snapshot_MC_mK=snap_T,T_saved_MC_mK=saved_T,T_recorded_mK=recorded,
                    T_recorded_endpoint_difference_mK=saved_T-snap_T if snap_T is not None and saved_T is not None else None)
        if recorded is not None:
            item.update(T_for_plot_mK=recorded,T_start_mK=snap_T,
                        temperature_source='Recorded Triton.MC point reading in metadata' if saved_T is not None else 'Recorded Triton.MC point reading in snapshot')
            points=[v for v in (saved_T,snap_T) if v is not None]
            item['T_min_mK']=min(points);item['T_max_mK']=max(points)
            item['flags'].append('Recorded MC start/end points do not establish the full acquisition-temperature history')
        if nominal is not None and bounds and not(bounds[0]-2<=nominal<=bounds[1]+2):
            item['flags'].append('Named temperature lies outside recorded daily MC range')
        if log is not None:
            stats=log.acquisition(r['run_timestamp'],end if valid else None)
            item.update(T_mean_mK=stats['T_mean_mK'],T_start_mK=log.at(r['run_timestamp']),
                        T_min_mK=stats['T_min_mK'],T_max_mK=stats['T_max_mK'],
                        acquisition_stats=stats,temperature_confirmed_by_exact_log=stats['T_mean_mK'] is not None)
            if stats['T_mean_mK'] is not None:
                item.update(T_for_plot_mK=stats['T_mean_mK'],temperature_source=stats['temperature_statistic'])
            else:
                item['flags'].append('Exact acquisition-interval temperature coverage unavailable')
            item['flags'].extend(stats['flags'])
        result.append(item)
    (dest/'per_run_temperatures.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    (dest/'status.json').write_text(json.dumps({'temperature_csv':str(Path(csv_path).resolve()) if csv_path else None,
            'exact_temperature_log_available':log is not None,
            'nominal_temperature_rule':'Explicit temp=number in experiment name; K multiplied by1000. No Zurich electronics sensor used.',
            'recorded_temperature_rule':'Prefer metadata Temperature=Triton.MC() after acquisition; otherwise snapshot Triton.MC start point. Recorded endpoints are not a time mean or a full min/max history.',
            'daily_log_path':str(daily_path),'daily_log_rule':'Bounds only, never assign their midpoint to a stepped-temperature acquisition.',
            'actual_log_rule':'Use actual UTC sample timestamps, valid acquisition endpoints and plate settling flags.'},indent=2),encoding='utf-8')
    print('TEMPERATURES',folder.name,'records',len(result),'named',sum(r['T_named_mK'] is not None for r in result),'recorded',sum(r['T_recorded_mK'] is not None for r in result),
          'exact',sum(r['temperature_confirmed_by_exact_log'] for r in result),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder',type=Path);p.add_argument('--temperature-csv',type=Path)
    args=p.parse_args();match_temperatures(args.folder,args.temperature_csv)
