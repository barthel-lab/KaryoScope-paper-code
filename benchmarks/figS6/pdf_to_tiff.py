#!/usr/bin/env python3
# Recovered 2026-11-29 from the session that wrote it (round-1 Nature export, 2026-10-20,
# nature_prep/round2/R1/scripts/pdf_to_tiff.py, lost in the 2026-11-27 /scratch purge). Unchanged below
# this header. ED Fig. 6: pdf_to_tiff.py repeat_speedup_icelake.pdf ED_Fig6.tif --letters a,b,c gives the
# submitted ED_Fig6.tif with 0 differing pixels (PyMuPDF 1.26.5 and 1.28.2).
"""Rasterise a one-page vector PDF to a Nature Extended Data TIFF and report it.

    pdf_to_tiff.py IN.pdf OUT.tif [--dpi 300] [--letters a,b,c]

- Renders at the PDF's own size (it must already be drawn at final size,
  <= 183 x 247 mm) at --dpi, RGB, alpha flattened onto white, LZW TIFF with the
  resolution tag set.
- Reports page size (mm), pixel size, file size, the embedded fonts, and the
  min / max text size in pt at final size, separately for the panel letters
  (single-character bold spans in --letters) and for all other text.
Prints one TSV row (figure_table columns) on the last line, prefixed "ROW\t".
"""
import argparse
import io
import os

import fitz  # PyMuPDF
from PIL import Image


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pdf")
    ap.add_argument("tif")
    ap.add_argument("--dpi", type=int, default=300)
    ap.add_argument("--letters", default="a,b,c,d")
    a = ap.parse_args()
    letters = set(a.letters.split(","))

    doc = fitz.open(a.pdf)
    page = doc[0]
    w_mm, h_mm = page.rect.width / 72 * 25.4, page.rect.height / 72 * 25.4

    body, lett, fonts = [], [], set()
    for b in page.get_text("dict")["blocks"]:
        for line in b.get("lines", []):
            for s in line["spans"]:
                t = s["text"].strip()
                if not t:
                    continue
                fonts.add(s["font"])
                bold = "Bold" in s["font"] or (s["flags"] & 16)
                (lett if (t in letters and bold) else body).append(s["size"])
    emb = sorted({f[3] for f in page.get_fonts(full=True)})

    pix = page.get_pixmap(dpi=a.dpi, alpha=False, colorspace=fitz.csRGB)
    img = Image.open(io.BytesIO(pix.tobytes("png"))).convert("RGB")
    img.save(a.tif, compression="tiff_lzw", dpi=(a.dpi, a.dpi))
    mb = os.path.getsize(a.tif) / 1e6
    im = Image.open(a.tif)
    print(f"page {w_mm:.1f} x {h_mm:.1f} mm; {im.size[0]} x {im.size[1]} px; mode {im.mode}; "
          f"{mb:.2f} MB; dpi {im.info.get('dpi')}")
    print("embedded fonts:", ", ".join(emb))
    print(f"body text {min(body):.2f}-{max(body):.2f} pt (n={len(body)}); "
          f"panel letters {sorted(set(round(x, 2) for x in lett))} (n={len(lett)})")
    mm = f"{im.size[0] / a.dpi * 25.4:.1f}x{im.size[1] / a.dpi * 25.4:.1f}"
    print("ROW\t" + "\t".join([os.path.basename(a.tif), f"{im.size[0]}x{im.size[1]}", mm, f"{mb:.2f}",
                              ";".join(emb), f"{min(body):.2f}", f"{max(body + lett):.2f}"]))


if __name__ == "__main__":
    main()
