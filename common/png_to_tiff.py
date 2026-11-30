#!/usr/bin/env python3
"""Flatten a PNG onto white and write an RGB LZW TIFF at 300 ppi (Extended Data figures).

Usage: png_to_tiff.py IN.png OUT.tif

Made the submitted TIFFs of Extended Data Figs. 4, 7, and 8 from the 2161-pixel PNG renders
(rsvg-convert -w 2161) of their SVGs.
"""
import sys

from PIL import Image

im = Image.open(sys.argv[1]).convert("RGBA")
bg = Image.new("RGB", im.size, "white")
bg.paste(im, mask=im.split()[3])
bg.save(sys.argv[2], compression="tiff_lzw", dpi=(300, 300))
print(f"{sys.argv[2]}: {bg.size[0]} x {bg.size[1]} px, "
      f"{bg.size[0] / 300 * 25.4:.1f} x {bg.size[1] / 300 * 25.4:.1f} mm at 300 ppi")
