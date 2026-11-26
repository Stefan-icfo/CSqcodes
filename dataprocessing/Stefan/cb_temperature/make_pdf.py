import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
with PdfPages("cb_temp_v7_plots.pdf") as pdf:
    for f in ("cb_temp_v7_Te.png", "cb_temp_v7_fits.png", "cb_temp_v7_forcedT.png"):
        im = plt.imread(f); fig = plt.figure(figsize=(im.shape[1] / 130, im.shape[0] / 130))
        fig.add_axes([0, 0, 1, 1]).imshow(im); fig.axes[0].axis("off"); pdf.savefig(fig, dpi=130); plt.close(fig)
