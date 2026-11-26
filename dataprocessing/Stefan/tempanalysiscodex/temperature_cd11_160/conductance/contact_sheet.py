from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent
files = sorted(OUT.glob('cb_spectrum_*.png'), key=lambda p: int(p.stem.rsplit('_', 1)[1]))
assert len(files) == 38, len(files)
fig, axes = plt.subplots(10, 4, figsize=(20, 19.6))
for ax, path in zip(axes.flat, files):
    ax.imshow(plt.imread(path))
    ax.set_title('run_id=' + path.stem.rsplit('_', 1)[1], fontsize=8, pad=1)
    ax.axis('off')
for ax in list(axes.flat)[len(files):]:
    ax.axis('off')
fig.subplots_adjust(left=.01, right=.99, bottom=.01, top=.975, wspace=.025, hspace=.13)
fig.savefig(OUT / 'contact_sheet.png', dpi=120)
plt.close(fig)
print('Verified38plotfiles and generatedcontactsheet.')
