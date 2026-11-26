import json
from pathlib import Path

here = Path(__file__).resolve().parent
rows = json.loads((here.parent / 'inventory' / 'ringupdown_metadata.json').read_text())
for row in rows:
    if row['run_id'] not in range(1978, 1984):
        continue
    print('RUN', row['run_id'], 'keys', list(row), flush=True)
    print('META', row['metadata'], flush=True)
    settings = row['snapshot_values']
    print('DEM3', {k.rsplit('.', 1)[-1]: v for k, v in settings.items() if 'zurich_demods3.parameters' in k}, flush=True)
    print('COUNT', {k:v for k,v in row.items() if 'count' in k or 'rows' in k or 'range' in k}, flush=True)
    print('OSC', {k.rsplit('.', 2)[0]:v for k,v in settings.items() if 'oscs' in k and k.endswith('.freq')}, flush=True)
