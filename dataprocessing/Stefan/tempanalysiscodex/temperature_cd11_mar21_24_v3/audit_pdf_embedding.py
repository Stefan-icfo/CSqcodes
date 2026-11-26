"""Check native Matplotlib PDF image dimensions using only standard PDF bytes.

Classic xref/uncompressed object dictionaries and Flate content streams are
supported. No database access, image recompression, or external PDF packages.
"""
import argparse
import collections
import hashlib
import json
from pathlib import Path
import re
import zlib

import numpy as np

HERE=Path(__file__).resolve().parent


def parse_objects(raw):
    if not raw.rstrip().endswith(b'%%EOF'):
        raise RuntimeError('PDF is incomplete or is currently being written; retry after the build closes.')
    position=int(re.findall(rb'startxref\s+(\d+)\s+%%EOF',raw)[-1])
    lines=raw[position:].splitlines()
    if lines[0]!=b'xref':raise ValueError('Expected the classic Matplotlib PDF xref table')
    offsets={};i=1
    while lines[i]!=b'trailer':
        first,count=map(int,lines[i].split());i+=1
        for j in range(count):
            entry=lines[i+j].split()
            if entry[2]==b'n':offsets[first+j]=int(entry[0])
        i+=count
    ordered=sorted((offset,rid) for rid,offset in offsets.items());objects={}
    for k,(offset,rid) in enumerate(ordered):
        end=ordered[k+1][0] if k+1<len(ordered) else position
        block=raw[offset:end]
        body=re.split(rb'\r?\n',block,maxsplit=1)[1]
        objects[rid]=body.rsplit(b'endobj',1)[0].strip()
    return objects


def page_order(objects):
    parents=[rid for rid,body in objects.items() if re.search(rb'/Type /Pages\b',body.split(b'stream')[0])]
    children={rid:[int(x) for x in re.findall(rb'(\d+) 0 R',re.search(rb'/Kids\s*\[(.*?)\]',objects[rid],re.S)[1])] for rid in parents}
    root=next(rid for rid in parents if not any(rid in kids for kids in children.values()))
    def descend(rid):
        if rid not in children:return [rid]
        return [page for kid in children[rid] for page in descend(kid)]
    return descend(root)


def content_bytes(body,objects):
    prefix,payload=re.split(rb'stream\r?\n',body,maxsplit=1)
    ref=re.search(rb'/Length\s+(\d+) 0 R',prefix)
    length=int(objects[int(ref[1])]) if ref else int(re.search(rb'/Length\s+(\d+)',prefix)[1])
    data=payload[:length]
    return zlib.decompress(data) if b'/FlateDecode' in prefix else data


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--folder',type=Path,default=HERE)
    parser.add_argument('--manifest',type=Path,default=Path('output/pdf/temp analysis March21-24 v3/CD11_D7_C1_166MHz_temperature_analysis_v3_build_manifest.json'))
    parser.add_argument('--output',type=Path,default=HERE/'PDF_raw_matrix_embedding_audit.json')
    args=parser.parse_args();manifest=json.loads(args.manifest.read_text(encoding='utf-8'));pdf=Path(manifest['pdf'])
    before=pdf.stat();raw=pdf.read_bytes();after=pdf.stat()
    if (before.st_mtime_ns,before.st_size)!=(after.st_mtime_ns,after.st_size):raise RuntimeError('PDF changed during reading; retry after the build closes.')
    objects=parse_objects(raw);pages=page_order(objects);records=[]
    for rid,number in manifest['atlas_page_by_run_id'].items():
        shape=np.load(args.folder/f'spectra/{rid}/psd_saved.npy',mmap_mode='r').shape;page=objects[pages[number-1]]
        resources=objects[int(re.search(rb'/Resources (\d+) 0 R',page)[1])]
        names=objects[int(re.search(rb'/XObject (\d+) 0 R',resources)[1])]
        references={name:int(ref) for name,ref in re.findall(rb'/([A-Za-z]\w*)\s+(\d+) 0 R',names)}
        content=content_bytes(objects[int(re.search(rb'/Contents (\d+) 0 R',page)[1])],objects)
        used=set(re.findall(rb'/([A-Za-z]\w*)\s+Do\b',content));dimensions=[]
        for name in used:
            header=objects[references[name]].split(b'stream')[0]
            if b'/Subtype /Image' not in header:continue
            dimensions.append([int(re.search(rb'/Width (\d+)',header)[1]),int(re.search(rb'/Height (\d+)',header)[1])])
        records.append({'run_id':int(rid),'PDF_page':number,'saved_frames':shape[0],'saved_bins':shape[1],
                        'embedded_image_dimensions':dimensions,'raw_matrix_dimensions_present':[shape[1],shape[0]] in dimensions})
    result={'pdf':str(pdf),'PDF_sha256':hashlib.sha256(raw).hexdigest(),'PDF_pages':len(pages),'atlas_maps_checked':len(records),
            'all_original_matrices_embedded':all(r['raw_matrix_dimensions_present'] for r in records),
            'expected_dimension_counts':[{'width_frequency_bins':w,'height_saved_frames':h,'map_count':n} for (w,h),n in collections.Counter((r['saved_bins'],r['saved_frames']) for r in records).items()],
            'records':records,
            'interpretation':'Each atlas page invokes a PDF image whose dimensions equal the complete original cached saved matrix. No additional frequency/time resampling is introduced in PDF embedding; original acquisition compression and displayed color scaling are separate issues.'}
    args.output.write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k!='records'},indent=2))
    if not result['all_original_matrices_embedded']:raise ValueError('At least one map lacks its original matrix dimensions')


if __name__=='__main__':main()
