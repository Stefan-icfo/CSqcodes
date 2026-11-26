"""Quick overlay: stamp the extracted K (driven) on the K-vs-drive panel and K_th on the thermal-fit
panel of each per-dataset figure.  Operates on the rendered PNGs so it takes seconds."""
import os
from PIL import Image, ImageDraw, ImageFont
import kerr_fit as K

VALS = {  # label -> (K driven, K_th)   as in the results table
    "1_v2_951":    (2796, 1183),
    "3_v4_29":     (239,  -352),
    "4_v4_152":    (469,  -347),
    "5_v5_4":      (585,  1309),
    "6_v5_66":     (1703, 1309),
    "7_v8_1074":   (14.1, 17.3),
    "9_v8_1708":   (153,  -82.5),
    "10_v11_2948": (91.0, -74),
}
SRC, OUT = K.FIGS, os.path.join(K.FIGS, "annot")
os.makedirs(OUT, exist_ok=True)

for fnt in ("C:/Windows/Fonts/arialbd.ttf", "C:/Windows/Fonts/Arialbd.ttf", "arialbd.ttf"):
    try:
        _probe = ImageFont.truetype(fnt, 40)
        FONT = fnt
        break
    except Exception:
        FONT = None

for lab, (kd, kth) in VALS.items():
    p = os.path.join(SRC, "kerr_%s.png" % lab)
    if not os.path.exists(p):
        print("missing", p); continue
    im = Image.open(p).convert("RGB")
    W, H = im.size
    d = ImageDraw.Draw(im)
    f = ImageFont.truetype(FONT, int(H * 0.028)) if FONT else ImageFont.load_default()

    def stamp(txt, fx, fy):
        x, y = int(W * fx), int(H * fy)
        b = d.textbbox((x, y), txt, font=f)
        d.rectangle([b[0] - 6, b[1] - 4, b[2] + 6, b[3] + 4], fill="white", outline=(120, 120, 120),
                    width=1)
        d.text((x, y), txt, fill="black", font=f)

    kd_s = ("%.1f" % kd) if abs(kd) < 100 else ("%.0f" % kd)
    kt_s = ("%.1f" % kth) if abs(kth) < 100 else ("%.0f" % kth)
    stamp("K = %s Hz" % kd_s, 0.715, 0.115)      # top-right panel: K vs drive
    stamp("K_th = %s Hz" % kt_s, 0.715, 0.60)    # bottom-right panel: thermal spectrum + fit
    q = os.path.join(OUT, "kerr_%s.png" % lab)
    im.save(q)
    print("wrote", os.path.basename(q))
