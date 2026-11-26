import json
import re
from pathlib import Path

from inspect_runs import OUT

root = OUT.parents[2]
before = json.loads((OUT / 'atlas_pairing_coarse.json').read_text())
after = json.loads((OUT / 'atlas_pairing.json').read_text())
assert after['maps'] == 72 and after['pdf_pages'] == 41
assert [p['spectrum_number'] for p in after['pairs']] == list(range(1, 73))
old = {p['spectrum_run']: p for p in before['pairs']}
for pair in after['pairs']:
    assert pair['raw_frequency_bins'] == 32767 and pair['time_rows'] == 8
    assert abs(pair['raw_bin_spacing_Hz'] - .4190191351053727) < 1e-9
    for key, value in old[pair['spectrum_run']].items():
        assert pair[key] == value, (pair['spectrum_number'], key)
pdf = Path(after['pdf']).read_bytes()
dimensions = []
for match in re.finditer(rb'/Subtype /Image\b(.*?)\nstream\b', pdf, re.S):
    fields = match.group(1)
    width = int(re.search(rb'/Width (\d+)', fields).group(1))
    height = int(re.search(rb'/Height (\d+)', fields).group(1))
    if height == 8:
        dimensions.append(width)
assert len(dimensions) == 72, len(dimensions)
assert min(dimensions) > 4000, min(dimensions)
print('Verified 72 numbered spectra, 41 pages; all temperature, CB and gate fields unchanged.')
print('Native PDF map images:', len(dimensions), 'width range:', min(dimensions), max(dimensions), 'height: 8')
for pair in after['pairs']:
    if pair['spectrum_run'] == 2944:
        print('Run 2944 is spectrum', pair['spectrum_number'], 'on page', pair['pdf_page'])
