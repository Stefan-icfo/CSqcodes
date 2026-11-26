"""Audit every revised scalar area and collect the five series into one PDF."""
import importlib.util
from pathlib import Path
import shutil

import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.pyplot as plt

from revise_square_root import BASE,WORKSPACE,OUT,SPECS,read,dump,heading,corrected


def main(output_suffix=''):
    checked=0;frames=0
    for spec,folder,title in SPECS:
        data=read(OUT/spec/'results.json')
        for r in data['runs']:
            q=np.load(OUT/spec/f"run_{r['run_id']}.npz")
            expected=corrected(q['raw_mean'],q['background'])
            np.testing.assert_allclose(q['square_root_subtracted'],expected,rtol=1e-12,atol=0)
            A=float(q['area_weights_Hz']@expected)
            np.testing.assert_allclose(A,r['area_W'],rtol=1e-12,atol=0)
            if spec in ('v3','v4'):
                assert r['CB_factor']==1 and not r['CB_correction_applied'] and r['area_for_temperature_W']==A
            checked+=1;frames+=r['frames']
    assert checked==405 and frames==137605
    october=read(OUT/'oct120/drive_results.json')
    january=read(OUT/'jan160/drive_results.json')
    assert october['both_numerator_and_denominator_use_square_root_subtraction']
    assert january['both_numerator_and_denominator_use_square_root_subtraction']
    assert all(d['halfwidth_Hz']==(20 if d['drive_number']==27 else 10) for d in october['driven_rulers'])
    for spec,data in [('oct120',october),('jan160',january)]:
        assert not data['CB_correction_used']
        for r in data['thermal_runs']:
            if r['ratio'] is not None:np.testing.assert_allclose(r['ratio'],r['area_W']/r['ruler_W'],rtol=1e-12)
    temp=WORKSPACE/'tmp/pdfs/square_root_revision/pack';temp.mkdir(parents=True,exist_ok=True)
    cover=temp/'cover.pdf'
    with PdfPages(cover) as pdf:
        fig=heading('Temperature analysis: subtraction audit and correction',
                    'Current convention: square-root background subtraction in every series; no CB-slope correction in March v3/v4')
        labels=[['October 120 MHz','26','Power; separate square-root trial','Retained','2-4'],
                ['2-4 January 160 MHz','22','Power subtraction','Retained','5-7'],
                ['17-20 January 160 MHz','50','Power subtraction','Retained','8-9'],
                ['March v3, 166.39 MHz','68','Power subtraction','Removed','10-11'],
                ['March v4, 166.39 MHz','239','Power subtraction','Removed','12-13']]
        ax=fig.add_axes([.065,.58,.89,.23]);ax.axis('off')
        table=ax.table(cellText=labels,colLabels=['Series','Runs','Previous primary subtraction','CB in revision','PDF pages'],
                       cellLoc='left',loc='center',colWidths=[.25,.07,.36,.17,.15])
        table.auto_set_font_size(False);table.set_fontsize(9);table.scale(1,2.)
        for (i,j),cell in table.get_celld().items():
            cell.set_edgecolor('#d6dde1')
            if i==0:cell.set_facecolor('#173c55');cell.get_text().set_color('white')
            elif i%2==0:cell.set_facecolor('#f1f5f7')
        fig.text(.08,.50,r'$A_{\sqrt{\ }}=\int[\sqrt{\overline{P}(f)}-\sqrt{B(f)}]^2df$',fontsize=20)
        paragraphs=[
            ('What went wrong', 'The October square-root trial was not propagated to the subsequent primary temperature, CB and drive reports. Both January series and both March reports still used power subtraction. Those earlier area and Lorentzian-area plots are superseded.'),
            ('What is recalculated', '405 spectra using 137,605 saved undriven frames. Averaging precedes the nonlinear square-root operation. Existing frequency conventions and acquisition/configuration exclusions are documented. Two January maps with the wrong RF configuration remain outside the thermal analysis.'),
            ('March calibration', 'v3/v4 use the exact Julie rule: B=min(P_run_mean) over each saved 1D band, then integrate the square-root-subtracted data. CB factor is exactly 1 for every March record. Records formerly lacking a valid CB derivative can therefore be evaluated.'),
            ('Earlier-series calibration', 'October/January retain their previous shaped or local smooth background B(f), but its square root is now subtracted before integration. Their previous CB calibrations are retained. Numerical arrays and block-jackknife statistical errors are supplied for every run.'),
            ('Driven rulers', 'October: 28 eligible driven measurements recalculated; the doubled window remains exclusive to #27. January: four native driven lines recalculated; scalar-only legacy estimates are explicitly superseded where the exact subtraction cannot be recovered. Both numerator and denominator use the revised convention.'),
            ('Independent time traces', 'Complex ringdown and field/energy autocorrelation calculations use their time-domain quadratures and remain separate. They are not PSD-background-subtraction calculations. Old spectral linewidth fits must not be presented as refitted square-root spectra.')]
        import textwrap
        y=.44
        for title,text in paragraphs:
            lines=textwrap.wrap(title+': '+text,145)
            fig.text(.065,y,'\n'.join(lines),fontsize=8.8,va='top',linespacing=1.4)
            y-=len(lines)*.020+.014
        fig.text(.065,.026,'All 405 exported area identities and all March CB factors verified. Original raw data and historical PDFs are preserved.',fontsize=8,color='.4')
        fig.text(.955,.026,'1',fontsize=9,ha='right')
        pdf.savefig(fig);fig.savefig(temp/'cover.png',dpi=160);plt.close(fig)
    helper_path=BASE/'temperature_cd11_160_jan17_20/combined_temperature_spectra.py'
    spec=importlib.util.spec_from_file_location('preserve_pdf_objects',helper_path)
    helper=importlib.util.module_from_spec(spec);spec.loader.exec_module(helper)
    helper.TEMP=temp;pdf_audit=helper.pdf_tools()
    parts=[]
    for name,_,_ in SPECS:
        parts.append(OUT/name/f'CD11_D7_C1_{name}_square_root_temperature.pdf')
        drive=OUT/name/f'CD11_D7_C1_{name}_square_root_drive_calibration.pdf'
        if drive.exists():parts.append(drive)
    current=cover
    for i,part in enumerate(parts):
        next_pdf=temp/f'pack_{i+1}.pdf'
        helper.append_preserving_original(current,part,next_pdf,pdf_audit)
        current=next_pdf
    final=OUT/f'CD11_D7_C1_all_series_square_root_revision{output_suffix}.pdf'
    shutil.copy2(current,final)
    pages=len(pdf_audit.page_order(pdf_audit.parse_objects(final.read_bytes())))
    assert pages==13
    aliases={
        'v3':('temp analysis March21-24 v3','CD11_D7_C1_166MHz_temperature_analysis_v3_square_root_no_CB.pdf'),
        'v4':('temp analysis March23-30 v4','CD11_D7_C1_166MHz_temperature_analysis_v4_square_root_no_CB.pdf')}
    for name,(folder,filename) in aliases.items():
        if output_suffix:
            if name!='v3':continue
            filename=Path(filename).stem+output_suffix+'.pdf'
        shutil.copy2(OUT/name/f'CD11_D7_C1_{name}_square_root_temperature.pdf',OUT.parent/folder/filename)
    for folder in ['temp analysis 120M','temp analysis 160M','temp analysis 160M 17-20 Jan2025','temp analysis March21-24 v3','temp analysis March23-30 v4']:
        (OUT.parent/folder/'CURRENT_SQUARE_ROOT_REVISION.txt').write_text(
            'The older primary temperature areas and area-based calibration plots used power subtraction.\n'
            'Use the current all-series square-root revision:\n'+str(final)+'\n'
            'March v3/v4 have no CB-slope factor. The original raw data/atlases and historical outputs are preserved.\n',encoding='utf-8')
    summary={'pdf':str(final),'pages':pages,'run_area_identities_verified':checked,
             'saved_undriven_frames':frames,'all_March_CB_factors_equal_one':True,
             'both_driven_ruler_revisions_use_square_root_subtraction':True,
             'original_raw_data_changed':False}
    dump(OUT/'verification.json',summary);print(summary)


if __name__=='__main__':main()
