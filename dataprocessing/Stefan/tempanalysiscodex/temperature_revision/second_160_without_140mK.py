"""Separate <=120 mK view of the square-root-corrected second January series."""
import hashlib
import numpy as np

from revise_square_root import OUT,read,dump,report,grouped,fit_groups


def main():
    source=OUT/'jan160second'
    original=source/'CD11_D7_C1_jan160second_square_root_temperature.pdf'
    source_hash=hashlib.sha256(original.read_bytes()).hexdigest()
    all_rows=read(source/'results.json')['runs']
    retained=[r for r in all_rows if r['nominal_step_mK']<140]
    omitted=[r for r in all_rows if r['nominal_step_mK']==140]
    primary=[r for r in retained if r['included_in_primary_display']]
    groups=grouped(primary,use_CB=True)
    assert {g['step_mK'] for g in groups}=={60,80,100,120}
    assert len(primary)==26 and len(omitted)==6
    curves={}
    for row in retained:
        with np.load(source/f"run_{row['run_id']}.npz") as q:
            curves[row['run_id']]=(q['frequency_relative_Hz'].copy(),q['square_root_subtracted'].copy())
    destination=source/'without_140mK/CD11_D7_C1_jan160second_square_root_temperature_without_140mK.pdf'
    report('jan160second','160 MHz second series | 140 mK omitted',retained,curves,destination=destination)
    assert hashlib.sha256(original.read_bytes()).hexdigest()==source_hash
    slope=fit_groups(groups)
    T=np.array([g['T_mK'] for g in groups]);A=np.array([g['area_W'] for g in groups])
    np.testing.assert_allclose(T@(A-slope*T),0,atol=1e-18)
    check={'pdf':str(destination),'pages':2,'original_pdf_preserved':True,
           'retained_temperature_steps_mK':sorted({g['step_mK'] for g in groups}),
           'primary_runs':len(primary),'omitted_140mK_run_ids':[r['run_id'] for r in omitted],
           'temperature_fit':'equal weight per group, intercept fixed at zero',
           'slope_nW_V2_S2_per_mK':slope*1e9,
           'square_root_subtraction_and_CB_calibration_unchanged':True,'new_spectral_fits':False}
    dump(destination.parent/'version_manifest.json',check)
    print(check)


if __name__=='__main__':main()
