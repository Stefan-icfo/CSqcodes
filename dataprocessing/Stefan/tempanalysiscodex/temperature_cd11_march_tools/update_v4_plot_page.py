"""Replace only the temperature-detail page in the existing classic-format PDF."""
import hashlib
import importlib.util
import json
from pathlib import Path
import re

import matplotlib.pyplot as plt

from build_memo import Memo

HERE=Path(__file__).resolve().parent
DATA=HERE.parent/'temperature_cd11_mar23_30_v4'
spec=importlib.util.spec_from_file_location('pdf_matrix_audit',HERE.parent/'temperature_cd11_mar21_24_v3/audit_pdf_embedding.py')
audit=importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)
REF=re.compile(rb'(\d+)\s+0\s+R\b')


def split_stream(body):
    match=re.search(rb'\bstream\r?\n',body)
    return (body,b'') if match is None else (body[:match.end()],body[match.end():])


def main():
    memo=Memo(DATA)
    out=memo.output_dir
    temp=memo.output_dir.parents[2]/'tmp/pdfs/v4_memo_plot_update'
    temp.mkdir(parents=True,exist_ok=True)
    figures=memo.scaling_pages()
    fig=figures[0]
    fig.text(.057,.021,f'CD11_D7_C1 {memo.version} | {memo.dates} | protocol and calibration scaling',fontsize=7.5,color='0.35')
    fig.text(.973,.021,'8',fontsize=8.5,ha='right',color='0.35')
    panel=fig.axes[1]
    labels=[artist.get_label() for artist in panel.collections]
    assert labels==['Provisional calibrated records'],labels
    assert len(panel.collections[0].get_offsets())==131
    assert panel.get_ylim()[1]==2.5e4
    replacement=temp/'page_08_replacement.pdf'
    fig.savefig(replacement)
    fig.savefig(temp/'page_08_replacement.png',dpi=150)
    for f in figures:plt.close(f)

    source=out/'CD11_D7_C1_166MHz_temperature_analysis_v4.pdf'
    original=source.read_bytes()
    old=audit.parse_objects(original)
    old_pages=audit.page_order(old)
    target=old_pages[7]
    new=audit.parse_objects(replacement.read_bytes())
    new_pages=audit.page_order(new)
    assert len(new_pages)==1 and len(old_pages)==268
    new_page=new_pages[0]
    parent=re.search(rb'/Parent\s+\d+\s+0\s+R',old[target])[0]
    new[new_page]=re.sub(rb'/Parent\s+\d+\s+0\s+R',b'/Parent ORIGINAL_PARENT',new[new_page])
    old_box=re.search(rb'/MediaBox\s*\[[^\]]+\]',old[target])[0]
    new_box=re.search(rb'/MediaBox\s*\[[^\]]+\]',new[new_page])[0]
    assert old_box==new_box,(old_box,new_box)
    reachable=set();pending=[new_page]
    while pending:
        oid=pending.pop()
        if oid in reachable:continue
        reachable.add(oid)
        header,_=split_stream(new[oid])
        pending.extend(int(m[1]) for m in REF.finditer(header))
    relocation={new_page:target}
    next_id=max(old)+1
    for oid in sorted(reachable-{new_page}):
        relocation[oid]=next_id
        next_id+=1
    result=dict(old)
    for oid in reachable:
        header,payload=split_stream(new[oid])
        header=REF.sub(lambda m:f'{relocation[int(m[1])]} 0 R'.encode('ascii'),header)
        if oid==new_page:header=header.replace(b'/Parent ORIGINAL_PARENT',parent)
        result[relocation[oid]]=header+payload
    trailer=original[original.rfind(b'trailer'):]
    root=re.search(rb'/Root\s+(\d+)\s+0\s+R',trailer)[1]
    info=re.search(rb'/Info\s+(\d+)\s+0\s+R',trailer)
    output=out/'CD11_D7_C1_166MHz_temperature_analysis_v4_gray_only.pdf'
    blob=bytearray(original[:original.index(b'\n')+1]+b'%\xac\xdc\xab\xba\n')
    offsets={}
    for oid,body in sorted(result.items()):
        offsets[oid]=len(blob)
        blob.extend(f'{oid} 0 obj\n'.encode('ascii')+body+b'\nendobj\n')
    xref=len(blob);size=max(result)+1
    blob.extend(f'xref\n0 {size}\n0000000000 65535 f \n'.encode('ascii'))
    for oid in range(1,size):
        blob.extend((f'{offsets[oid]:010d} 00000 n \n' if oid in offsets else '0000000000 00000 f \n').encode('ascii'))
    info_text=b'' if info is None else b' /Info '+info[1]+b' 0 R'
    blob.extend(b'trailer\n<< /Size '+str(size).encode('ascii')+b' /Root '+root+b' 0 R'+info_text+b' >>\nstartxref\n'+str(xref).encode('ascii')+b'\n%%EOF\n')
    output.write_bytes(blob)
    checked=audit.parse_objects(bytes(blob))
    assert audit.page_order(checked)==old_pages
    assert all(checked[oid]==body for oid,body in old.items() if oid!=target)
    assert checked[target]!=old[target]
    manifest=json.loads((out/'CD11_D7_C1_166MHz_temperature_analysis_v4_build_manifest.json').read_text())
    manifest.update(pdf=str(output),source_pdf=str(source),modified_page=8,
                    edit='Only C_G(T) detail: recorded drive-on points omitted; upper y limit 2.5e4.',
                    other_original_objects_byte_identical=True,
                    sha256=hashlib.sha256(blob).hexdigest())
    (out/(output.stem+'_build_manifest.json')).write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    print(json.dumps({'pdf':str(output),'pages':len(old_pages),'modified_page':8,
                      'other_pages_preserved':True,'gray_points':131,'ymax':2.5e4},indent=2))


if __name__=='__main__':main()
