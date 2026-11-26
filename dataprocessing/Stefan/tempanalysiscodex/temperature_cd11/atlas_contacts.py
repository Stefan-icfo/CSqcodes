from pathlib import Path
import sys
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parents[3]
FOLDER = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "tmp" / "pdfs" / "cd11_atlas"
pages = sorted(FOLDER.glob("page_*.png"))
font = ImageFont.truetype(r"C:\Windows\Fonts\arial.ttf", 19)
for start in range(0, len(pages), 6):
    chunk = pages[start:start + 6]
    canvas = Image.new("RGB", (1480, 1640), "#e2e7eb")
    draw = ImageDraw.Draw(canvas)
    for i, path in enumerate(chunk):
        col, row = i % 2, i // 2
        x, y = 20 + 740 * col, 15 + 545 * row
        draw.text((x, y), path.stem, fill="black", font=font)
        with Image.open(path) as img:
            img.thumbnail((710, 505))
            canvas.paste(img.convert("RGB"), (x, y + 28))
    target = FOLDER / f"contact_{start // 6 + 1:02d}.png"
    canvas.save(target)
    print(target)
