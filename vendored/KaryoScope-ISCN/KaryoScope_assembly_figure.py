#!/usr/bin/env python3
# Vendored from barthel-lab/KaryoScope-ISCN at commit 68a9816baab659c5b710f265c3713844cc2729d2, file KaryoScope_assembly_figure.py.
# Authors (git log): Floris Barthel <fbarthel@tgen.org>.
# Part of the KaryoScope-paper-code snapshot; see vendored/README.md.
# Changed in KaryoScope-paper-code (2026-11-21), for Fig. 1b at the Nature main-figure size:
# --chroms-per-row, --no-trees and --width-mm (with the --*-pt text sizes). Without these
# options the output is unchanged. Added 2026-11-23: --colour-key with --key-*
# and --legend-with-key; 2026-11-25: --display-names (common/display_names.py).
"""
KaryoScope Assembly Figure - Combined letter-format visualization.

Combines all chromosomes (TACCAT genome plot) with featureset hierarchy
legends on a single portrait letter page.

Layout:
    Row 1: chr1-chr8
    Row 2: chr9-chr16
    Row 3: chr17-chr22, X+Y
    Bottom: chromosome / region / subtelomeric hierarchy trees

Usage:
    python KaryoScope_assembly_figure.py \\
        --bed-dir data/ \\
        --colors-dir /path/to/KS_human_CHM13/ \\
        --centromeres HG002.assembly.KS_human_CHM13.region.presmoothed.scaffolded.centromeres.bed \\
        --sample HG002.assembly \\
        --database KS_human_CHM13 \\
        --sex XY \\
        --output HG002_figure.svg
"""

import argparse
import subprocess
import sys
from pathlib import Path

import drawsvg as draw
from PIL import Image as PILImage

PROJECT_DIR = Path(__file__).resolve().parent

sys.path.insert(0, str(PROJECT_DIR))
import KaryoScope_assembly_genome_plot as gp
sys.path.insert(0, str(PROJECT_DIR.parent.parent / "common"))
from display_names import display_name  # noqa: E402  (KaryoScope-paper-code common/)
import plot_featureset_tree_bars as tp

# Text sizes in drawing units (px). --width-mm replaces them with sizes that print at the
# requested points at that width (see apply_final_size()).
CHROM_FONT = 14        # chromosome names
HAP_FONT = 14          # h1 / h2
SIZE_FONT = 10         # Mb labels under the genome and centromere tracks
LEGEND_FONT = 9        # scale legend
LEGEND_LINE_H = 18
LEGEND_LABEL_W = 70    # space reserved for the legend row labels
LEGEND_BAR_H = 2
LEGEND_TICK_H = 5
LEGEND_TICK_SW = 0.8
LEGEND_LABEL_PAD = 8
LEGEND_COLONS = True    # 'Genome:' (False: 'Genome', as in the published Fig. 1b)
LEGEND_BASELINE_DY = 3   # legend text baseline below the bar's top
ROW_LABEL_SPACE = 40   # space below each row's tallest track for its Mb labels
SIZE_LABELS = []       # (chrom, hap, x, bottom) of every Mb label drawn (for --key-centre-on)

# Advance widths of Arial glyphs (em) for the characters of the Mb labels, to size the space
# the rotated labels need
_ARIAL_EM = {**{c: 0.556 for c in "0123456789"}, ".": 0.278, " ": 0.278, "M": 0.833,
             "b": 0.556, "k": 0.5, "p": 0.556}


def text_length(s, font_px):
    return sum(_ARIAL_EM.get(c, 0.6) for c in s) * font_px


# plot_featureset_tree_bars.py's built-in defaults point to sibling directories
# in KaryoScope-ISCN (featuresets-hierarchy/, databases/KS_human_CHM13_v2/, ...)
# which is where this script also lives -- so no path overrides are needed.
# Users can override via --hierarchy-dir / --v2-db-dir if they have custom data.


def draw_scale_legend(d, x, y, pixels_per_bp_genome, cen_ppb_fixed,
                      telo_ppb_fixed, text_color):
    """Draw horizontal genome, centromere, and telomere scale bars + zoom ratios.

    Layout (top-left):
        Genome:     [====] 50 Mb
        Centromere: [====] 10 Mb  (4.9x zoom)
        Subtelomere: [====] 25 kb  (2157x zoom)
    """
    label_font = LEGEND_FONT
    bar_h = LEGEND_BAR_H
    tick_h = LEGEND_TICK_H
    label_x_pad = LEGEND_LABEL_PAD
    line_height = LEGEND_LINE_H

    rows = [
        ("Genome:", 50_000_000, pixels_per_bp_genome, "Mb", False),
        ("Centromere:", 10_000_000, cen_ppb_fixed, "Mb", True),
        ("Subtelomere:", 25_000, telo_ppb_fixed, "kb", True),
    ]

    label_width = LEGEND_LABEL_W  # space reserved for the row labels
    bar_x = x + label_width

    for i, (row_label, length_bp, ppb, unit, show_zoom) in enumerate(rows):
        ry = y + i * line_height
        d.append(draw.Text(row_label if LEGEND_COLONS else row_label.rstrip(":"), font_size=label_font, x=x, y=ry + LEGEND_BASELINE_DY,
                           fill=text_color, font_family="sans-serif",
                           text_anchor="start"))
        bar_w = length_bp * ppb
        d.append(draw.Rectangle(bar_x, ry, bar_w, bar_h, fill=text_color))
        d.append(draw.Line(bar_x, ry - tick_h / 2 + bar_h / 2,
                           bar_x, ry + tick_h / 2 + bar_h / 2,
                           stroke=text_color, stroke_width=LEGEND_TICK_SW))
        d.append(draw.Line(bar_x + bar_w, ry - tick_h / 2 + bar_h / 2,
                           bar_x + bar_w, ry + tick_h / 2 + bar_h / 2,
                           stroke=text_color, stroke_width=LEGEND_TICK_SW))
        if unit == "Mb":
            length_str = f"{length_bp // 1_000_000} Mb"
        else:
            length_str = f"{length_bp // 1_000} kb"
        if show_zoom and pixels_per_bp_genome > 0:
            zoom = ppb / pixels_per_bp_genome
            label = f"{length_str}  ({zoom:.0f}\u00d7 zoom)" if zoom >= 100 \
                    else f"{length_str}  ({zoom:.1f}\u00d7 zoom)"
        else:
            label = length_str
        d.append(draw.Text(label, font_size=label_font,
                           x=bar_x + bar_w + label_x_pad, y=ry + LEGEND_BASELINE_DY,
                           fill=text_color, font_family="sans-serif",
                           text_anchor="start"))

    return line_height * len(rows)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Combined KaryoScope assembly figure")
    # Required data paths
    parser.add_argument("--bed-dir", required=True,
                        help="Directory containing pre-binned BED feature files")
    parser.add_argument("--colors-dir", required=True,
                        help="Directory with color files")
    parser.add_argument("--centromeres", required=True,
                        help="Centromeres BED file path")
    parser.add_argument("--sample", required=True,
                        help="Sample / assembly name (e.g. HG002.assembly)")
    parser.add_argument("--database", default="KS_human_CHM13",
                        help="Database name (default: KS_human_CHM13)")
    parser.add_argument("--output", "-o", required=True,
                        help="Output SVG file")
    # Visual options
    parser.add_argument("--background", default="white",
                        choices=["white", "black"])
    parser.add_argument("--sex", default="XY")
    parser.add_argument("--scale", type=float, default=1.4,
                        help="Pixels per Mb for genome track")
    parser.add_argument("--subtelo-span", type=int, default=25_000)
    parser.add_argument("--layout", default="grid", choices=["grid", "packed"],
                        help="Layout: grid (3 rows + trees) or packed (shelf bin-packing)")
    # Final-size options (grid layout)
    parser.add_argument("--chroms-per-row", type=int, default=None,
                        help="grid: chromosomes per row (default: 8, 8, then the rest)")
    parser.add_argument("--no-trees", action="store_true",
                        help="grid: leave out the hierarchy trees (the scale legend goes "
                             "below the last row)")
    parser.add_argument("--chrom-gap", type=float, default=None,
                        help="grid: gap between chromosomes, drawing units (default: 30)")
    parser.add_argument("--margin", type=float, default=None,
                        help="grid: page margin, drawing units (default: 30)")
    parser.add_argument("--width-mm", type=float, default=None,
                        help="grid: write the page this many mm wide, with text sized in "
                             "printed points by the --*-pt options")
    parser.add_argument("--justify-rows", action="store_true",
                        help="grid: spread each row's chromosomes so every row runs from the left "
                             "margin to the right margin, with equal gaps between chromosomes")
    parser.add_argument("--legend-in-row", action="store_true",
                        help="grid, with --no-trees: put the scale legend in the free space of the "
                             "last row (under the chromosomes that end highest) instead of a band "
                             "below it; stops if it does not fit")
    parser.add_argument("--colour-key", default=None, metavar="SETS",
                        help="grid, with --no-trees, --width-mm and --legend-in-row: a swatch key of "
                             "the labels drawn in the zoom panels, for these feature sets "
                             "(comma-separated: region, subtelomeric), set in the free space under "
                             "the chromosomes of one row; stops if it does not fit")
    parser.add_argument("--display-names", action="store_true",
                        help="with --colour-key: print each label by its display name "
                             "(common/display_names.py, v2 database) instead of the raw label; applied "
                             "before --key-merge-colours and --key-label")
    parser.add_argument("--key-merge-colours", action="store_true",
                        help="with --colour-key: one entry per colour within a group, its labels "
                             "joined with ' / ' (first occurrence's place)")
    parser.add_argument("--key-label", action="append", default=[], metavar="OLD=NEW",
                        help="with --colour-key: print entry OLD as NEW (after merging); repeatable")
    parser.add_argument("--key-centre-on", default=None, metavar="CHROM",
                        help="with --colour-key: place the key horizontally so the gap between the "
                             "two group headers is centred under CHROM's lowest Mb labels")
    parser.add_argument("--legend-with-key", action="store_true",
                        help="with --colour-key: the scale legend in the key's row, left of the key, "
                             "its last line on the key's last baseline, instead of in the last row")
    parser.add_argument("--key-pt", type=float, default=5.0,
                        help="with --colour-key: key entries (pt)")
    parser.add_argument("--key-header-pt", type=float, default=6.0,
                        help="with --colour-key: key headers, bold (pt)")
    parser.add_argument("--no-legend-colons", action="store_true",
                        help="scale legend rows read 'Genome', not 'Genome:'")
    parser.add_argument("--chrom-pt", type=float, default=6.5,
                        help="with --width-mm: chromosome names (pt)")
    parser.add_argument("--hap-pt", type=float, default=5.5,
                        help="with --width-mm: h1/h2 labels (pt)")
    parser.add_argument("--size-pt", type=float, default=5.0,
                        help="with --width-mm: Mb labels (pt)")
    parser.add_argument("--legend-pt", type=float, default=6.0,
                        help="with --width-mm: scale legend (pt)")
    # Hierarchy tree data overrides (default: ISCN's built-in data)
    parser.add_argument("--hierarchy-dir", default=None,
                        help="Override hierarchy (v1) directory (default: ISCN built-in)")
    parser.add_argument("--v2-db-dir", default=None,
                        help="Override V2 hierarchy database directory")
    parser.add_argument("--v2-output-dir", default=None,
                        help="Override V2 hierarchy output directory")
    parser.add_argument("--hierarchy-version", default="v1", choices=["v1", "v2"],
                        help="Which hierarchy version to load for legends (default: v1)")
    # G-banding overlay
    parser.add_argument("--gbanding-dir", default=None,
                        help="Directory with per-chromosome G-banding PNG images")
    parser.add_argument("--gbanding-position", default="above",
                        choices=["above", "below"],
                        help="Place G-banding images above or below centromere panels")
    return parser.parse_args()


# G-banding image constants
GBAND_PAD = 4          # vertical padding between g-band image and centromere panel


def get_gbanding_path(gbanding_dir, chrom):
    """Return the path to a g-banding PNG for a chromosome, or None."""
    if gbanding_dir is None:
        return None
    d = Path(gbanding_dir)
    # Try chrXX.png (zero-padded) and chrX.png
    num = chrom.replace("chr", "")
    for name in [f"chr{num.zfill(2)}.png", f"chr{num}.png"]:
        p = d / name
        if p.exists():
            return str(p)
    return None


def get_gbanding_height(gbanding_path, display_width):
    """Return display height for a g-banding image at given width, preserving aspect ratio."""
    im = PILImage.open(gbanding_path)
    return display_width * im.height / im.width


def cen_on_right(sex, chrom, hap):
    if sex == "male" and chrom == "chrX" and hap.startswith("hap2"):
        return True
    if sex == "male" and chrom == "chrY" and hap.startswith("hap1"):
        return False
    return hap.startswith("hap1")


def row_positions(chromosomes, chrom_draw_haps, chrom_map, scaffold_lengths,
                  centromere_coords, pixels_per_bp_genome, subtelo_h, cen_ppb_fixed,
                  sex, x_offset, chrom_gap):
    """X positions of a row: chromosome starts, haplotype starts, and each haplotype's
    header extent (label_x, label_w). Also returns the row width."""
    # Compute X positions for this row
    cx = x_offset
    chrom_positions = {}  # chrom -> x_start
    hap_positions = {}    # (chrom, hap) -> hx
    hap_label_info = {}   # (chrom, hap) -> (label_x, label_w)

    offset_extra = gp.TRACK_W + gp.SUBTELO_OFFSET_GAP

    drawable_in_row = [c for c in chromosomes if c in chrom_draw_haps]
    for idx, chrom in enumerate(drawable_in_row):
        draw_haps = chrom_draw_haps[chrom]
        chrom_positions[chrom] = cx

        hx = cx
        for i, hap in enumerate(draw_haps):
            is_h1 = cen_on_right(sex, chrom, hap)
            # Check if offset needed
            scaf = chrom_map.get(chrom, {}).get(hap)
            has_off = False
            if scaf and scaf in scaffold_lengths:
                scaf_len = scaffold_lengths[scaf]
                scaf_h = scaf_len * pixels_per_bp_genome
                cen_s, cen_e = centromere_coords.get(scaf, (None, None))
                this_cen_h = (cen_e - cen_s) * cen_ppb_fixed if cen_s is not None else 0
                eff_h = max(scaf_h, this_cen_h)
                has_off = (subtelo_h * 2 > eff_h)

            hap_positions[(chrom, hap)] = hx
            if has_off and is_h1:
                lx = hx - offset_extra
                lw = gp.hap_width() + offset_extra
            elif has_off and not is_h1:
                lx = hx
                lw = gp.hap_width() + offset_extra
                hx += offset_extra
            else:
                lx = hx
                lw = gp.hap_width()

            hap_label_info[(chrom, hap)] = (lx, lw)
            hx += gp.hap_width()
            if i < len(draw_haps) - 1:
                hx += gp.HAP_GAP

        # No chromosome gap between chrX and chrY (treat them as a unit)
        next_chrom = drawable_in_row[idx + 1] if idx + 1 < len(drawable_in_row) else None
        if {chrom, next_chrom} == {"chrX", "chrY"}:
            cx = hx + gp.HAP_GAP
        else:
            cx = hx + chrom_gap

    row_width = cx - chrom_gap - x_offset
    return chrom_positions, hap_positions, hap_label_info, row_width


def draw_genome_row(d, chromosomes, chrom_draw_haps, chrom_map, scaffold_lengths,
                    centromere_coords, all_chrom_features, colors,
                    pixels_per_bp_genome, genome_height, subtelo_h, cen_ppb_fixed,
                    max_cen_panel_h, subtelo_span, sex, background,
                    x_offset, y_offset, chrom_gap,
                    gbanding_dir=None, gbanding_position="above"):
    """Draw a row of chromosomes at given position. Returns row width."""
    text_color = "black" if background == "white" else "white"
    haplotypes = ["hap1", "hap2"]

    def _cen_on_right(chrom, hap):
        return cen_on_right(sex, chrom, hap)

    chrom_positions, hap_positions, hap_label_info, row_width = row_positions(
        chromosomes, chrom_draw_haps, chrom_map, scaffold_lengths, centromere_coords,
        pixels_per_bp_genome, subtelo_h, cen_ppb_fixed, sex, x_offset, chrom_gap)
    offset_extra = gp.TRACK_W + gp.SUBTELO_OFFSET_GAP

    # Header labels
    for chrom in chromosomes:
        if chrom not in chrom_draw_haps:
            continue
        draw_haps = chrom_draw_haps[chrom]
        first_lx, first_lw = hap_label_info[(chrom, draw_haps[0])]
        last_lx, last_lw = hap_label_info[(chrom, draw_haps[-1])]
        cl_x = first_lx
        cl_w = (last_lx + last_lw) - first_lx

        d.append(draw.Rectangle(cl_x, y_offset + gp.CHROM_LINE_Y, cl_w, 1,
                                fill=text_color))
        d.append(draw.Text(chrom, font_size=CHROM_FONT,
                           x=cl_x + cl_w / 2, y=y_offset + gp.CHROM_LABEL_Y,
                           fill=text_color, font_family="sans-serif",
                           text_anchor="middle"))

        for hap in draw_haps:
            lx, lw = hap_label_info[(chrom, hap)]
            d.append(draw.Rectangle(lx, y_offset + gp.HAP_LINE_Y, lw, 1,
                                    fill=text_color))
            hap_text = f"h{hap[3:]}" if hap.startswith("hap") else hap
            d.append(draw.Text(hap_text, font_size=HAP_FONT,
                               x=lx + lw / 2, y=y_offset + gp.HAP_LABEL_Y,
                               fill=text_color, font_family="sans-serif",
                               text_anchor="middle"))

    y0 = y_offset + gp.INITIAL_Y

    # Helper to compute positions (same logic as genome plot)
    def compute_positions(scaf, scaf_len, is_h1, hx):
        scaf_h = scaf_len * pixels_per_bp_genome
        if is_h1:
            base_stx = hx
            genome_x = hx + gp.TRACK_W + gp.FAN_GAP
            cen_x = genome_x + gp.GENOME_TRACK_W + gp.FAN_GAP
        else:
            cen_x = hx
            genome_x = hx + gp.TRACK_W + gp.FAN_GAP
            base_stx = genome_x + gp.GENOME_TRACK_W + gp.FAN_GAP

        cen_s, cen_e = centromere_coords.get(scaf, (None, None))
        this_cen_h = (cen_e - cen_s) * cen_ppb_fixed if cen_s is not None else 0

        if this_cen_h > scaf_h:
            gy_off = (this_cen_h - scaf_h) / 2
        else:
            gy_off = 0
        gy0 = y0 + gy_off

        cpy = y0
        if cen_s is not None:
            cen_mid = gy0 + ((cen_s + cen_e) / 2) * pixels_per_bp_genome
            cpy = cen_mid - this_cen_h / 2
            cpy = max(y0, min(y0 + genome_height - this_cen_h, cpy))

        if this_cen_h > scaf_h and cen_s is not None:
            eff_top, eff_bot = cpy, cpy + this_cen_h
        else:
            eff_top, eff_bot = gy0, gy0 + scaf_h

        p_y = eff_top
        q_y = max(eff_top, eff_bot - subtelo_h)

        p_stx = base_stx
        if p_y + subtelo_h > q_y:
            if is_h1:
                p_stx = base_stx - gp.TRACK_W - gp.SUBTELO_OFFSET_GAP
            else:
                p_stx = base_stx + gp.TRACK_W + gp.SUBTELO_OFFSET_GAP

        return {
            "genome_y0": gy0, "p_panel_y": p_y, "q_panel_y": q_y,
            "p_stx": p_stx, "q_stx": base_stx,
            "genome_x": genome_x, "cen_x": cen_x,
            "cen_panel_y": cpy, "cen_panel_h": this_cen_h,
        }

    # Pass 1: fans
    for chrom in chromosomes:
        if chrom not in chrom_draw_haps:
            continue
        hap_data = chrom_map.get(chrom, {})
        for hap in chrom_draw_haps[chrom]:
            scaf = hap_data.get(hap)
            if not scaf or scaf not in scaffold_lengths:
                continue
            scaf_len = scaffold_lengths[scaf]
            scaf_h = scaf_len * pixels_per_bp_genome
            hx = hap_positions[(chrom, hap)]
            is_h1 = _cen_on_right(chrom, hap)
            pos = compute_positions(scaf, scaf_len, is_h1, hx)
            gy0 = pos["genome_y0"]

            # p-arm fan
            gp_top = gy0
            gp_bot = gy0 + subtelo_span * pixels_per_bp_genome
            if gp_bot - gp_top < 2: gp_bot = gp_top + 2
            if is_h1:
                gp.draw_zoom_fan(d, gp_top, gp_bot, pos["p_panel_y"], pos["p_panel_y"] + subtelo_h,
                                 pos["genome_x"], pos["p_stx"] + gp.TRACK_W, direction="left")
            else:
                gp.draw_zoom_fan(d, gp_top, gp_bot, pos["p_panel_y"], pos["p_panel_y"] + subtelo_h,
                                 pos["genome_x"] + gp.GENOME_TRACK_W, pos["p_stx"], direction="right")

            # q-arm fan
            q_start = max(0, scaf_len - subtelo_span)
            gq_top = gy0 + q_start * pixels_per_bp_genome
            gq_bot = gy0 + scaf_h
            if gq_bot - gq_top < 2: gq_top = gq_bot - 2
            if is_h1:
                gp.draw_zoom_fan(d, gq_top, gq_bot, pos["q_panel_y"], pos["q_panel_y"] + subtelo_h,
                                 pos["genome_x"], pos["q_stx"] + gp.TRACK_W, direction="left")
            else:
                gp.draw_zoom_fan(d, gq_top, gq_bot, pos["q_panel_y"], pos["q_panel_y"] + subtelo_h,
                                 pos["genome_x"] + gp.GENOME_TRACK_W, pos["q_stx"], direction="right")

            # centromere fan
            cen_s, cen_e = centromere_coords.get(scaf, (None, None))
            this_cen_h = pos["cen_panel_h"]
            if cen_s is not None and this_cen_h > 0:
                gc_top = gy0 + cen_s * pixels_per_bp_genome
                gc_bot = min(gy0 + cen_e * pixels_per_bp_genome, gy0 + scaf_h)
                cpy = pos["cen_panel_y"]
                if is_h1:
                    gp.draw_zoom_fan(d, gc_top, gc_bot, cpy, cpy + this_cen_h,
                                     pos["genome_x"] + gp.GENOME_TRACK_W, pos["cen_x"], direction="right")
                else:
                    gp.draw_zoom_fan(d, gc_top, gc_bot, cpy, cpy + this_cen_h,
                                     pos["genome_x"], pos["cen_x"] + gp.TRACK_W, direction="left")

    # Pass 2: tracks + labels
    for chrom in chromosomes:
        if chrom not in chrom_draw_haps:
            continue
        hap_data = chrom_map.get(chrom, {})
        for hap in chrom_draw_haps[chrom]:
            scaf = hap_data.get(hap)
            if not scaf or scaf not in scaffold_lengths:
                continue
            feats = all_chrom_features.get(chrom, {}).get(hap)
            if feats is None:
                continue
            scaf_len = scaffold_lengths[scaf]
            scaf_h = scaf_len * pixels_per_bp_genome
            hx = hap_positions[(chrom, hap)]
            is_h1 = _cen_on_right(chrom, hap)
            pos = compute_positions(scaf, scaf_len, is_h1, hx)
            gy0 = pos["genome_y0"]

            gp.draw_feature_track(d, feats["genome"], colors["chromosome"],
                                  pos["genome_x"], gy0, gp.GENOME_TRACK_W, 0, pixels_per_bp_genome)
            gp.draw_track_outline(d, pos["genome_x"], gy0, gp.GENOME_TRACK_W, scaf_h, text_color)

            p_ppb = subtelo_h / subtelo_span
            gp.draw_feature_track(d, feats["p_arm"], colors["subtelomeric"],
                                  pos["p_stx"], pos["p_panel_y"], gp.TRACK_W, 0, p_ppb)
            gp.draw_track_outline(d, pos["p_stx"], pos["p_panel_y"], gp.TRACK_W, subtelo_h, text_color)

            q_start = max(0, scaf_len - subtelo_span)
            q_ppb = subtelo_h / max(1, scaf_len - q_start)
            gp.draw_feature_track(d, feats["q_arm"], colors["subtelomeric"],
                                  pos["q_stx"], pos["q_panel_y"], gp.TRACK_W, q_start, q_ppb)
            gp.draw_track_outline(d, pos["q_stx"], pos["q_panel_y"], gp.TRACK_W, subtelo_h, text_color)

            cen_s, cen_e = centromere_coords.get(scaf, (None, None))
            this_cen_h = pos["cen_panel_h"]
            if cen_s is not None and feats["centromere"] and this_cen_h > 0:
                cen_span = cen_e - cen_s
                cpy = pos["cen_panel_y"]
                cen_ppb = this_cen_h / cen_span
                gp.draw_feature_track(d, feats["centromere"], colors["region"],
                                      pos["cen_x"], cpy, gp.TRACK_W, cen_s, cen_ppb)
                gp.draw_track_outline(d, pos["cen_x"], cpy, gp.TRACK_W, this_cen_h, text_color)

            # Size labels
            label_pad = 4
            genome_label = gp.format_size_label(scaf_len)
            glx = pos["genome_x"] + gp.GENOME_TRACK_W / 2
            gly = gy0 + scaf_h + label_pad
            SIZE_LABELS.append((chrom, hap, glx, gly + text_length(genome_label, SIZE_FONT)))
            d.append(draw.Text(genome_label, font_size=SIZE_FONT, x=glx, y=gly,
                               fill=text_color, font_family="sans-serif",
                               text_anchor="end", dominant_baseline="middle",
                               transform=f"rotate(-90 {glx} {gly})"))
            if cen_s is not None and this_cen_h > 0:
                cen_span = cen_e - cen_s
                cen_label = gp.format_size_label(cen_span)
                clx = pos["cen_x"] + gp.TRACK_W / 2
                cly = pos["cen_panel_y"] + this_cen_h + label_pad
                SIZE_LABELS.append((chrom, hap, clx, cly + text_length(cen_label, SIZE_FONT)))
                d.append(draw.Text(cen_label, font_size=SIZE_FONT, x=clx, y=cly,
                                   fill=text_color, font_family="sans-serif",
                                   text_anchor="end", dominant_baseline="middle",
                                   transform=f"rotate(-90 {clx} {cly})"))

    # Pass 3: g-banding images (above or below centromere panels)
    if gbanding_dir:
        for chrom in chromosomes:
            if chrom not in chrom_draw_haps:
                continue
            draw_haps = chrom_draw_haps[chrom]
            if len(draw_haps) != 2:
                continue
            gb_path = get_gbanding_path(gbanding_dir, chrom)
            if not gb_path:
                continue

            # Compute centromere positions for both haplotypes
            cen_positions = []
            for hap in draw_haps:
                scaf = chrom_map.get(chrom, {}).get(hap)
                if not scaf or scaf not in scaffold_lengths:
                    continue
                scaf_len = scaffold_lengths[scaf]
                hx = hap_positions[(chrom, hap)]
                is_h1 = _cen_on_right(chrom, hap)
                pos = compute_positions(scaf, scaf_len, is_h1, hx)
                cen_positions.append(pos)

            if len(cen_positions) != 2:
                continue

            # G-band image spans the two centromere bars
            cen_x_left = min(p["cen_x"] for p in cen_positions)
            cen_x_right = max(p["cen_x"] for p in cen_positions) + gp.TRACK_W
            gb_w = cen_x_right - cen_x_left
            gb_h = get_gbanding_height(gb_path, gb_w)

            # Get centromere panel vertical extent
            cen_top = min(p["cen_panel_y"] for p in cen_positions)
            cen_bot = max(p["cen_panel_y"] + p["cen_panel_h"] for p in cen_positions)

            if gbanding_position == "above":
                gb_y = cen_top - GBAND_PAD - gb_h
            else:  # below
                gb_y = cen_bot + GBAND_PAD

            d.append(draw.Image(cen_x_left, gb_y, gb_w, gb_h,
                                path=gb_path, embed=True))

    return row_width


def main():
    args = parse_args()
    # Data paths come directly from CLI args.
    paths = {
        "bed_dir": args.bed_dir,
        "colors_dir": args.colors_dir,
        "centromeres": args.centromeres,
        "sample": args.sample,
        "database": args.database,
    }

    # Optional hierarchy-tree path overrides (modifies the tp module at runtime).
    if args.hierarchy_dir:
        tp.HIERARCHY_DIR = Path(args.hierarchy_dir)
        tp.OUTPUT_DIR = tp.HIERARCHY_DIR
    if args.v2_db_dir:
        tp.V2_DB_DIR = Path(args.v2_db_dir)
    if args.v2_output_dir:
        tp.V2_OUTPUT_DIR = Path(args.v2_output_dir)

    pixels_per_bp_genome = args.scale / 1_000_000
    if args.no_legend_colons:
        global LEGEND_COLONS
        LEGEND_COLONS = False
    background = args.background
    text_color = "black" if background == "white" else "white"
    sex = gp.normalize_sex(args.sex)

    # Load genome data
    featuresets = ["chromosome", "subtelomeric", "region"]
    colors = gp.load_colors(paths["colors_dir"], paths["database"], featuresets,
                            background=background)
    centromere_coords = gp.load_centromeres(paths["centromeres"])

    genome_bed_base = f"{paths['sample']}.{paths['database']}.chromosome.presmoothed.scaffolded.binned1000000.features.bed"
    genome_bed = str(Path(paths["bed_dir"]) / genome_bed_base)
    if not Path(genome_bed).exists():
        genome_bed += ".gz"
    scaffold_lengths, chrom_map = gp.discover_scaffolds(genome_bed)

    haplotypes = sorted(set(h for haps in chrom_map.values() for h in haps)) or ["hap1", "hap2"]
    all_chroms = sorted(chrom_map.keys(), key=gp.chromosome_sort_key)

    chrom_draw_haps = {}
    for chrom in all_chroms:
        hap_data = chrom_map.get(chrom, {})
        expected = gp.get_expected_haps(chrom, sex, haplotypes)
        actual = [h for h in haplotypes if h in hap_data]
        # Always draw actual haplotypes (don't show empty synthetic-hap
        # placeholders inherited from other chromosomes). For sex chroms
        # only fall back to expected when no data exists at all.
        if actual:
            draw_haps = actual
        elif chrom in ("chrX", "chrY"):
            draw_haps = [h for h in haplotypes if h in expected]
        else:
            draw_haps = []
        if draw_haps or actual:
            chrom_draw_haps[chrom] = draw_haps

    max_genome_len = max(
        scaffold_lengths.get(chrom_map.get(c, {}).get(h, ""), 0)
        for c in chrom_draw_haps for h in chrom_draw_haps[c]
    )
    genome_height = max_genome_len * pixels_per_bp_genome
    subtelo_h = genome_height * gp.SUBTELO_FRAC

    max_cen_span = max((ce - cs for cs, ce in centromere_coords.values()), default=0)
    max_cen_panel_h = genome_height * gp.CEN_FRAC
    cen_ppb_fixed = max_cen_panel_h / max_cen_span if max_cen_span > 0 else 0

    # Load all chromosome features
    print("Loading features...")
    all_chrom_features = {}
    for chrom in all_chroms:
        if chrom not in chrom_draw_haps:
            continue
        hap_data = chrom_map.get(chrom, {})
        chrom_feats = {}
        for hap in chrom_draw_haps[chrom]:
            scaf = hap_data.get(hap)
            if not scaf or scaf not in scaffold_lengths:
                continue
            scaf_len = scaffold_lengths[scaf]
            cen_s, cen_e = centromere_coords.get(scaf, (None, None))
            hap_info = {"scaffold": scaf, "scaffold_length": scaf_len,
                        "cen_start": cen_s, "cen_end": cen_e}
            chrom_feats[hap] = gp.load_scaffold_features(
                hap_info, paths["bed_dir"], paths["sample"],
                paths["database"], "presmoothed", args.subtelo_span)
        all_chrom_features[chrom] = chrom_feats

    # Load hierarchy trees
    tree_panels = {}
    if not args.no_trees:
        print("Loading hierarchy trees...")
        if args.hierarchy_version == "v2":
            tree_fs = tp.load_all_featuresets_v2()
        else:
            tree_fs = tp.load_all_featuresets()
        for root in tree_fs.values():
            tp._apply_color_overrides(root)

        for fs_name in ["chromosome", "region", "subtelomeric"]:
            if fs_name in tree_fs:
                tree_panels[fs_name] = tp.draw_panel(tree_fs[fs_name], fs_name)

    MARGIN = 30

    if args.layout == "grid":
        # Original grid layout: 3 rows of chromosomes + 1 row of hierarchies
        draw_grid_layout(
            d=None,  # will create drawing inside
            args=args, chrom_draw_haps=chrom_draw_haps, chrom_map=chrom_map,
            scaffold_lengths=scaffold_lengths, centromere_coords=centromere_coords,
            all_chrom_features=all_chrom_features, colors=colors,
            pixels_per_bp_genome=pixels_per_bp_genome, genome_height=genome_height,
            subtelo_h=subtelo_h, cen_ppb_fixed=cen_ppb_fixed,
            max_cen_panel_h=max_cen_panel_h, sex=sex, background=background,
            all_chroms=all_chroms, tree_panels=tree_panels,
        )
        return
    else:
        draw_packed_layout(
            args=args, chrom_draw_haps=chrom_draw_haps, chrom_map=chrom_map,
            scaffold_lengths=scaffold_lengths, centromere_coords=centromere_coords,
            all_chrom_features=all_chrom_features, colors=colors,
            pixels_per_bp_genome=pixels_per_bp_genome, genome_height=genome_height,
            subtelo_h=subtelo_h, cen_ppb_fixed=cen_ppb_fixed,
            max_cen_panel_h=max_cen_panel_h, sex=sex, background=background,
            all_chroms=all_chroms, tree_panels=tree_panels,
        )
        return


def draw_grid_layout(d, args, chrom_draw_haps, chrom_map, scaffold_lengths,
                     centromere_coords, all_chrom_features, colors,
                     pixels_per_bp_genome, genome_height, subtelo_h,
                     cen_ppb_fixed, max_cen_panel_h, sex, background,
                     all_chroms, tree_panels):
    pixels_per_bp_genome = args.scale / 1_000_000
    text_color = "black" if background == "white" else "white"

    drawable_all = [c for c in all_chroms if c in chrom_draw_haps]
    if args.chroms_per_row:
        n = args.chroms_per_row
        rows = [drawable_all[i:i + n] for i in range(0, len(drawable_all), n)]
    else:
        # Layout: 3 rows of chromosomes + 1 row of hierarchies
        rows = [
            drawable_all[:8],
            drawable_all[8:16],
            drawable_all[16:],
        ]

    CHROM_GAP_FIG = 30 if args.chrom_gap is None else args.chrom_gap
    MARGIN = 30 if args.margin is None else args.margin
    ROW_GAP = 15
    TREE_GAP = 20

    def hap_box_h(scaf):
        scaf_h = scaffold_lengths[scaf] * pixels_per_bp_genome
        cen_s, cen_e = centromere_coords.get(scaf, (None, None))
        this_cen_h = (cen_e - cen_s) * cen_ppb_fixed if cen_s is not None else 0
        return max(scaf_h, this_cen_h)

    # Compute genome row heights (max scaffold height per row)
    row_heights = []
    for row_chroms in rows:
        max_h = 0
        for c in row_chroms:
            for h in chrom_draw_haps.get(c, []):
                scaf = chrom_map.get(c, {}).get(h)
                if scaf and scaf in scaffold_lengths:
                    max_h = max(max_h, hap_box_h(scaf))
        row_heights.append(max_h)

    # Compute actual row widths accounting for multi-scaffold chroms
    # (each chrom width depends on its number of haplotypes)
    gbanding_dir = getattr(args, 'gbanding_dir', None)
    gbanding_position = getattr(args, 'gbanding_position', 'above')

    def chrom_actual_width(chrom):
        haps = chrom_draw_haps.get(chrom, [])
        if not haps:
            return 0
        base_w = len(haps) * gp.hap_width() + max(0, len(haps) - 1) * gp.HAP_GAP
        # Add overhang for short-chrom p-arm offset on either side
        extra = 0
        for hap in haps:
            scaf = chrom_map.get(chrom, {}).get(hap)
            if not scaf or scaf not in scaffold_lengths:
                continue
            if subtelo_h * 2 > hap_box_h(scaf):
                extra += gp.TRACK_W + gp.SUBTELO_OFFSET_GAP
        return base_w + extra

    max_row_width = 0
    for row_chroms in rows:
        drawable = [c for c in row_chroms if c in chrom_draw_haps]
        rw = sum(chrom_actual_width(c) for c in drawable)
        # Sum gaps; X/Y use the smaller HAP_GAP instead of CHROM_GAP_FIG
        for i in range(len(drawable) - 1):
            if {drawable[i], drawable[i + 1]} == {"chrX", "chrY"}:
                rw += gp.HAP_GAP
            else:
                rw += CHROM_GAP_FIG
        max_row_width = max(max_row_width, rw)
    tree_total_w = sum(tw for _, tw, _ in tree_panels.values()) + TREE_GAP * 2 if tree_panels else 0
    total_width = max(max_row_width, tree_total_w) + MARGIN * 2

    # --width-mm: text sizes in printed points at that page width
    row_label_space = [ROW_LABEL_SPACE] * len(rows)
    if args.width_mm:
        apply_final_size(args, total_width)
        row_label_space = [label_space(r, chrom_draw_haps, chrom_map, scaffold_lengths,
                                       centromere_coords, pixels_per_bp_genome,
                                       cen_ppb_fixed, genome_height, rh)
                           for r, rh in zip(rows, row_heights)]

    # --justify-rows: per-row start and gap so each row spans MARGIN .. total_width - MARGIN
    row_x = [MARGIN] * len(rows)
    row_gap_x = [CHROM_GAP_FIG] * len(rows)
    if args.justify_rows:
        for i, row_chroms in enumerate(rows):
            ext = []
            for g in (0.0, 1.0):
                _, _, info, _ = row_positions(row_chroms, chrom_draw_haps, chrom_map,
                                              scaffold_lengths, centromere_coords,
                                              pixels_per_bp_genome, subtelo_h, cen_ppb_fixed,
                                              sex, 0.0, g)
                ext.append((min(lx for lx, _ in info.values()),
                            max(lx + lw for lx, lw in info.values())))
            (left, right0), (_, right1) = ext
            n_gaps = round(right1 - right0)
            if n_gaps > 0:
                row_gap_x[i] = (total_width - 2 * MARGIN - (right0 - left)) / n_gaps
            row_x[i] = MARGIN - left
            print(f"  Row {i + 1}: justified, gap {row_gap_x[i]:.1f} (default {CHROM_GAP_FIG})")

    # Tree panel heights
    tree_max_h = max(tp_h for _, _, tp_h in tree_panels.values()) if tree_panels else 0

    # Total image dimensions (extra ~50px for the scale legend below trees)
    if tree_panels:
        SCALE_LEGEND_H = 70
        total_height = (MARGIN + sum(gp.INITIAL_Y + rh + ls for rh, ls in zip(row_heights, row_label_space)) +
                        len(rows) * ROW_GAP + tree_max_h + SCALE_LEGEND_H + MARGIN + 20)
    elif args.legend_in_row:
        total_height = (MARGIN + sum(gp.INITIAL_Y + rh + ls for rh, ls in zip(row_heights, row_label_space)) +
                        (len(rows) - 1) * ROW_GAP + MARGIN)
    else:
        # legend: first bar one text height below the last row, three rows, then the margin
        total_height = (MARGIN + sum(gp.INITIAL_Y + rh + ls for rh, ls in zip(row_heights, row_label_space)) +
                        (len(rows) - 1) * ROW_GAP + LEGEND_FONT + 2 * LEGEND_LINE_H +
                        max(LEGEND_BAR_H, LEGEND_TICK_H) + 0.3 * LEGEND_FONT + MARGIN)

    # Create drawing
    d = draw.Drawing(total_width, total_height, id_prefix="fig")
    d.append(draw.Rectangle(0, 0, total_width, total_height, fill=background))

    # Draw chromosome rows
    print("Drawing chromosomes...")
    current_y = MARGIN
    row_tops = []

    for row_idx, row_chroms in enumerate(rows):
        draw_genome_row(
            d, row_chroms, chrom_draw_haps, chrom_map, scaffold_lengths,
            centromere_coords, all_chrom_features, colors,
            pixels_per_bp_genome, genome_height, subtelo_h, cen_ppb_fixed,
            max_cen_panel_h, args.subtelo_span, sex, background,
            x_offset=row_x[row_idx], y_offset=current_y, chrom_gap=row_gap_x[row_idx],
            gbanding_dir=gbanding_dir, gbanding_position=gbanding_position,
        )
        row_top = current_y
        row_tops.append(row_top)
        current_y += gp.INITIAL_Y + row_heights[row_idx] + row_label_space[row_idx] + ROW_GAP
        print(f"  Row {row_idx + 1}: {', '.join(row_chroms)}")

    telo_ppb_fixed = subtelo_h / args.subtelo_span if args.subtelo_span > 0 else 0
    if args.colour_key:
        if tree_panels or not args.legend_in_row or not args.width_mm:
            sys.exit("--colour-key needs --no-trees, --legend-in-row and --width-mm")
        legend_xy = draw_colour_key(d, args, rows, row_tops, row_heights, row_label_space, row_x,
                                    row_gap_x, chrom_draw_haps, chrom_map, scaffold_lengths,
                                    centromere_coords, all_chrom_features, colors,
                                    pixels_per_bp_genome, subtelo_h, cen_ppb_fixed, genome_height,
                                    sex, MARGIN, total_width, text_color, telo_ppb_fixed)
        if legend_xy:
            draw_scale_legend(d, *legend_xy, pixels_per_bp_genome, cen_ppb_fixed,
                              telo_ppb_fixed, text_color)
            report_zoom(pixels_per_bp_genome, cen_ppb_fixed, telo_ppb_fixed)
            save_drawing(d, args.output, total_width, total_height, args.width_mm)
            return
    if not tree_panels and args.legend_in_row:
        lx, ly = place_legend_in_row(
            rows[-1], row_top, row_heights[-1], row_label_space[-1], row_x[-1], row_gap_x[-1],
            chrom_draw_haps, chrom_map, scaffold_lengths, centromere_coords,
            pixels_per_bp_genome, subtelo_h, cen_ppb_fixed, genome_height, sex,
            MARGIN, total_width, telo_ppb_fixed)
        draw_scale_legend(d, lx, ly, pixels_per_bp_genome, cen_ppb_fixed,
                          telo_ppb_fixed, text_color)
        report_zoom(pixels_per_bp_genome, cen_ppb_fixed, telo_ppb_fixed)
        save_drawing(d, args.output, total_width, total_height, args.width_mm)
        return
    if not tree_panels:
        legend_y = current_y - ROW_GAP + LEGEND_FONT
        draw_scale_legend(d, MARGIN, legend_y, pixels_per_bp_genome, cen_ppb_fixed,
                          telo_ppb_fixed, text_color)
        report_zoom(pixels_per_bp_genome, cen_ppb_fixed, telo_ppb_fixed)
        save_drawing(d, args.output, total_width, total_height, args.width_mm)
        return

    # Draw hierarchy trees
    print("Drawing hierarchy trees...")
    tree_x = MARGIN
    tree_y = current_y + 10
    max_tree_bottom = tree_y

    for fs_name in ["chromosome", "region", "subtelomeric"]:
        if fs_name not in tree_panels:
            continue
        grp, tw, th = tree_panels[fs_name]
        container = draw.Group(transform=f"translate({tree_x},{tree_y})")
        container.append(grp)
        d.append(container)
        tree_x += tw + TREE_GAP
        max_tree_bottom = max(max_tree_bottom, tree_y + th)

    # Scale legend below the trees
    draw_scale_legend(d, MARGIN, max_tree_bottom + 20,
                      pixels_per_bp_genome, cen_ppb_fixed,
                      telo_ppb_fixed, text_color)
    report_zoom(pixels_per_bp_genome, cen_ppb_fixed, telo_ppb_fixed)

    save_drawing(d, args.output, total_width, total_height, args.width_mm)


def report_zoom(pixels_per_bp_genome, cen_ppb_fixed, telo_ppb_fixed):
    """Print the zoom factors the scale legend shows."""
    if pixels_per_bp_genome > 0:
        print(f"Zoom factors: centromere {cen_ppb_fixed / pixels_per_bp_genome:.1f}x, "
              f"telomere {telo_ppb_fixed / pixels_per_bp_genome:.0f}x")


def apply_final_size(args, total_width):
    """Set every text size so it prints at the requested points on a page args.width_mm wide,
    and fit the chromosome/haplotype header rows to those sizes."""
    global CHROM_FONT, HAP_FONT, SIZE_FONT, LEGEND_FONT, LEGEND_LINE_H, LEGEND_LABEL_W
    global LEGEND_BAR_H, LEGEND_TICK_H, LEGEND_TICK_SW, LEGEND_LABEL_PAD, LEGEND_BASELINE_DY
    px_per_pt = total_width / (args.width_mm * 72 / 25.4)
    CHROM_FONT = round(args.chrom_pt * px_per_pt, 3)
    HAP_FONT = round(args.hap_pt * px_per_pt, 3)
    SIZE_FONT = round(args.size_pt * px_per_pt, 3)
    LEGEND_FONT = round(args.legend_pt * px_per_pt, 3)
    LEGEND_LINE_H = round(1.5 * LEGEND_FONT, 3)
    LEGEND_LABEL_W = round(6.4 * LEGEND_FONT, 3)   # room for "Subtelomere" (was 6.0)
    LEGEND_BAR_H = round(0.8 * px_per_pt, 3)       # 0.8 pt bar, 0.4 pt end ticks
    LEGEND_TICK_SW = round(0.4 * px_per_pt, 3)
    LEGEND_TICK_H = round(0.6 * LEGEND_FONT, 3)
    LEGEND_LABEL_PAD = round(0.6 * LEGEND_FONT, 3)
    LEGEND_BASELINE_DY = round(LEGEND_BAR_H / 2 + 0.36 * LEGEND_FONT, 3)
    # Header: chromosome name, its rule, h1/h2, their rule, then the tracks (cap height 0.72 em)
    gp.CHROM_LABEL_Y = round(0.75 * CHROM_FONT, 3)
    gp.CHROM_LINE_Y = round(gp.CHROM_LABEL_Y + 0.3 * CHROM_FONT, 3)
    gp.HAP_LABEL_Y = round(gp.CHROM_LINE_Y + 1 + 0.3 * HAP_FONT + 0.75 * HAP_FONT, 3)
    gp.HAP_LINE_Y = round(gp.HAP_LABEL_Y + 0.3 * HAP_FONT, 3)
    gp.INITIAL_Y = round(gp.HAP_LINE_Y + 12, 3)
    print(f"Final size: {args.width_mm} mm wide; {px_per_pt:.3f} drawing units per printed pt")


def label_space(row_chroms, chrom_draw_haps, chrom_map, scaffold_lengths, centromere_coords,
                pixels_per_bp_genome, cen_ppb_fixed, genome_height, row_h):
    """Room below a row's tallest track for the rotated Mb labels (positions as in
    draw_genome_row: genome label under the genome track, centromere label under its panel)."""
    pad = 4
    bottom = row_h
    for c in row_chroms:
        for h in chrom_draw_haps.get(c, []):
            scaf = chrom_map.get(c, {}).get(h)
            if not scaf or scaf not in scaffold_lengths:
                continue
            scaf_len = scaffold_lengths[scaf]
            scaf_h = scaf_len * pixels_per_bp_genome
            cen_s, cen_e = centromere_coords.get(scaf, (None, None))
            cen_h = (cen_e - cen_s) * cen_ppb_fixed if cen_s is not None else 0
            gy_off = (cen_h - scaf_h) / 2 if cen_h > scaf_h else 0
            bottom = max(bottom, gy_off + scaf_h + pad +
                         text_length(gp.format_size_label(scaf_len), SIZE_FONT))
            if cen_s is not None and cen_h > 0:
                cen_mid = gy_off + (cen_s + cen_e) / 2 * pixels_per_bp_genome
                cpy = max(0, min(genome_height - cen_h, cen_mid - cen_h / 2))
                bottom = max(bottom, cpy + cen_h + pad +
                             text_length(gp.format_size_label(cen_e - cen_s), SIZE_FONT))
    return bottom - row_h + 6


def legend_size(pixels_per_bp_genome, cen_ppb_fixed, telo_ppb_fixed):
    """Width and height of the scale legend as draw_scale_legend() draws it, and the offset of
    its top edge above the y it is given (the first bar). Text widths are Arial advances (0.6 em
    for characters not in the table, which is at least Arial's width for them)."""
    rows = [(50_000_000, pixels_per_bp_genome, "50 Mb"),
            (10_000_000, cen_ppb_fixed, f"10 Mb  ({cen_ppb_fixed / pixels_per_bp_genome:.1f}\u00d7 zoom)"),
            (25_000, telo_ppb_fixed, f"25 kb  ({telo_ppb_fixed / pixels_per_bp_genome:.0f}\u00d7 zoom)")]
    width = LEGEND_LABEL_W + max(bp * ppb + LEGEND_LABEL_PAD + text_length(t, LEGEND_FONT)
                                 for bp, ppb, t in rows)
    top = max(0.75 * LEGEND_FONT - LEGEND_BASELINE_DY, LEGEND_TICK_H / 2)
    bottom = 2 * LEGEND_LINE_H + max(LEGEND_BASELINE_DY + 0.22 * LEGEND_FONT, LEGEND_TICK_H / 2 + LEGEND_BAR_H)
    return width, top + bottom, top


def place_legend_in_row(row_chroms, row_top, row_h, row_label_h, x_offset, chrom_gap,
                        chrom_draw_haps, chrom_map, scaffold_lengths, centromere_coords,
                        pixels_per_bp_genome, subtelo_h, cen_ppb_fixed, genome_height, sex,
                        margin, total_width, telo_ppb_fixed):
    """Where the scale legend goes in the last row: in the widest stretch of chromosomes whose
    tracks and Mb labels end high enough to leave the legend's height free above the row's
    bottom, centred in that free rectangle. Returns the (x, y) for draw_scale_legend()."""
    pad = 0.6 * LEGEND_FONT
    w, h, top_off = legend_size(pixels_per_bp_genome, cen_ppb_fixed, telo_ppb_fixed)
    _, _, info, _ = row_positions(row_chroms, chrom_draw_haps, chrom_map, scaffold_lengths,
                                  centromere_coords, pixels_per_bp_genome, subtelo_h,
                                  cen_ppb_fixed, sex, x_offset, chrom_gap)
    y0 = row_top + gp.INITIAL_Y
    row_bottom = y0 + row_h + row_label_h - 6
    chroms = [c for c in row_chroms if c in chrom_draw_haps]
    spans, bottoms = [], []
    for c in chroms:
        ext = [info[(c, h)] for h in chrom_draw_haps[c]]
        spans.append((min(lx for lx, _ in ext), max(lx + lw for lx, lw in ext)))
        # label_space() of this chromosome alone with row height 0: where its tracks and Mb
        # labels end below y0, plus 6
        bottoms.append(y0 + label_space([c], chrom_draw_haps, chrom_map, scaffold_lengths,
                                        centromere_coords, pixels_per_bp_genome,
                                        cen_ppb_fixed, genome_height, 0) - 6)
    best = None
    for i in range(len(chroms)):
        for j in range(i, len(chroms)):
            free_top = max(bottoms[i:j + 1]) + pad
            if row_bottom - free_top < h:
                break
            x0 = spans[i - 1][1] + pad if i > 0 else margin
            x1 = spans[j + 1][0] - pad if j + 1 < len(chroms) else total_width - margin
            if x1 - x0 >= w and (best is None or (x1 - x0) * (row_bottom - free_top) > best[0]):
                best = ((x1 - x0) * (row_bottom - free_top), x0, x1, free_top, chroms[i], chroms[j])
    if best is None:
        sys.exit(f"--legend-in-row: the scale legend ({w:.0f} x {h:.0f}) fits under no run of "
                 f"chromosomes in the last row; leave out --legend-in-row")
    _, x0, x1, free_top, c0, c1 = best
    x = (x0 + x1 - w) / 2
    y = (free_top + row_bottom - h) / 2 + top_off
    print(f"  Scale legend in the last row under {c0}..{c1}: {w:.0f} x {h:.0f} in a free area "
          f"{x1 - x0:.0f} x {row_bottom - free_top:.0f}")
    return x, y


# Short headers: with the feature-set names ("Centromere zoom (region feature set)") the key is
# about 97 mm wide at 6 pt and no longer fits under chr8-chr12 of Fig. 1b (74.7 mm free).
KEY_HEADERS = {"region": "Centromere zoom", "subtelomeric": "Subtelomere zoom"}
KEY_LINE = 1.2      # entry line pitch, em of the entry font
KEY_HEAD = 1.3      # header line, em of the header font
KEY_SWATCH = 0.75   # swatch side, em of the entry font
_KEY_FONTS = {}


def arial_length(s, font_px, bold=False):
    """Advance width of s in Arial (the face fontconfig returns for Arial, as cairosvg uses)."""
    from PIL import ImageFont
    if bold not in _KEY_FONTS:
        path = subprocess.run(["fc-match", "-f", "%{file}", "Arial:bold" if bold else "Arial"],
                              capture_output=True, text=True, check=True).stdout.strip()
        _KEY_FONTS[bold] = ImageFont.truetype(path, 1000)
    return _KEY_FONTS[bold].getlength(s) / 1000 * font_px


def drawn_zoom_labels(fs, all_chrom_features, chrom_draw_haps, chrom_map, scaffold_lengths,
                      centromere_coords):
    """bp of each label drawn in the zoom panels of feature set fs (region: the centromere
    panels; subtelomeric: the p- and q-arm panels), under the conditions draw_genome_row draws
    them."""
    bp = {}
    for chrom, haps in chrom_draw_haps.items():
        for hap in haps:
            scaf = chrom_map.get(chrom, {}).get(hap)
            feats = all_chrom_features.get(chrom, {}).get(hap)
            if not scaf or scaf not in scaffold_lengths or feats is None:
                continue
            if fs == "region":
                cs, ce = centromere_coords.get(scaf, (None, None))
                tracks = [feats["centromere"]] if cs is not None and ce > cs else []
            else:
                tracks = [feats["p_arm"], feats["q_arm"]]
            for t in tracks:
                for f in t:
                    bp[f["feature"]] = bp.get(f["feature"], 0) + f["end"] - f["start"]
    return bp


def colour_file_order(colors_dir, database, fs):
    order = []
    with open(Path(colors_dir) / f"{database}.{fs}.colors.txt") as f:
        for i, line in enumerate(f):
            parts = line.split()
            if len(parts) >= 2 and not (i == 0 and parts[0].lower() == "feature"):
                order.append(parts[0])
    return order


def key_layout(groups, novel, lines, ef, hf):
    """Columns of the key with `lines` entries per column: each group under its header, its
    entries filled column by column; the novel entry in a column of its own, with no header,
    after the last group. Returns (width, height, items), items as (kind, x, y, text, colour)
    relative to the key's top-left (y = top of the line)."""
    sw, sgap, cgap, ggap = KEY_SWATCH * ef, 0.45 * ef, 1.1 * ef, 2.0 * ef
    line_h = KEY_LINE * ef
    head_h = KEY_HEAD * hf
    items, x = [], 0.0
    for header, entries in groups + ([(None, [novel])] if novel else []):
        cols = [entries[i:i + lines] for i in range(0, len(entries), lines)]
        cx = x
        for col in cols:
            for k, (label, colour) in enumerate(col):
                items.append(("entry", cx, head_h + k * line_h, label, colour))
            cx += sw + sgap + max(arial_length(lb, ef) for lb, _ in col) + cgap
        w = cx - cgap - x
        if header:
            items.append(("header", x, 0.0, header, None))
            w = max(w, arial_length(header, hf, bold=True))
        x += w + ggap
    height = head_h + min(lines, max(len(e) for _, e in groups)) * line_h - (line_h - ef) / 2
    return x - ggap, height, items


def draw_colour_key(d, args, rows, row_tops, row_heights, row_label_space, row_x, row_gap_x,
                    chrom_draw_haps, chrom_map, scaffold_lengths, centromere_coords,
                    all_chrom_features, colors, pixels_per_bp_genome, subtelo_h, cen_ppb_fixed,
                    genome_height, sex, margin, total_width, text_color, telo_ppb_fixed):
    """--colour-key: the labels drawn in the zoom panels, with their colours from the same colour
    files the tracks use, in the free space under the chromosomes of a row (the first row in
    which it fits), in as few columns as fit."""
    px_per_pt = total_width / (args.width_mm * 72 / 25.4)
    ef, hf = args.key_pt * px_per_pt, args.key_header_pt * px_per_pt
    groups, novel_bp = [], 0
    print("Colour key:")
    for fs in [f.strip() for f in args.colour_key.split(",") if f.strip()]:
        if fs not in KEY_HEADERS:
            sys.exit(f"--colour-key: no key for feature set {fs!r} (one of {sorted(KEY_HEADERS)})")
        bp = drawn_zoom_labels(fs, all_chrom_features, chrom_draw_haps, chrom_map,
                               scaffold_lengths, centromere_coords)
        novel_bp += bp.pop("novel", 0)
        order = colour_file_order(args.colors_dir, args.database, fs)
        missing = sorted(lb for lb in bp if lb not in colors[fs] or lb not in order)
        if missing:
            sys.exit(f"--colour-key: {fs} labels without a colour in the colour file: {missing}")
        labels = sorted(bp, key=order.index)
        entries = [(display_name(lb, "v2") if args.display_names else lb.replace("_", " "), colors[fs][lb][0])
                   for lb in labels]
        for lb, (name, colour) in zip(labels, entries):
            print(f"  {fs}\t{name}\t{colour}\t{bp[lb]} bp")
        if args.key_merge_colours:
            merged = {}
            for name, colour in entries:
                merged.setdefault(colour.lower(), (colour, []))[1].append(name)
            entries = [(" / ".join(names), colour) for colour, names in merged.values()]
        rename = dict(kv.split("=", 1) for kv in args.key_label)
        entries = [(rename.get(name, name), colour) for name, colour in entries]
        if args.key_merge_colours or rename:
            print(f"  {fs} entries: " + "; ".join(f"{n} {c}" for n, c in entries))
        groups.append((KEY_HEADERS[fs], entries))
    novel = ("novel", colors["region"]["novel"][0]) if novel_bp else None
    if novel:
        print(f"  novel\tnovel\t{novel[1]}\t{novel_bp} bp")

    mm = total_width / args.width_mm
    pad = 0.6 * LEGEND_FONT
    best = None
    for r, row_chroms in enumerate(rows):
        _, _, info, _ = row_positions(row_chroms, chrom_draw_haps, chrom_map, scaffold_lengths,
                                      centromere_coords, pixels_per_bp_genome, subtelo_h,
                                      cen_ppb_fixed, sex, row_x[r], row_gap_x[r])
        y0 = row_tops[r] + gp.INITIAL_Y
        row_bottom = y0 + row_heights[r] + row_label_space[r] - 6
        chroms = [c for c in row_chroms if c in chrom_draw_haps]
        spans, bottoms = [], []
        for c in chroms:
            ext = [info[(c, h)] for h in chrom_draw_haps[c]]
            spans.append((min(lx for lx, _ in ext), max(lx + lw for lx, lw in ext)))
            bottoms.append(y0 + label_space([c], chrom_draw_haps, chrom_map, scaffold_lengths,
                                            centromere_coords, pixels_per_bp_genome,
                                            cen_ppb_fixed, genome_height, 0) - 6)
        for i in range(len(chroms)):
            for j in range(i, len(chroms)):
                free_top = max(bottoms[i:j + 1]) + pad
                x0 = spans[i - 1][1] + pad if i > 0 else margin
                x1 = spans[j + 1][0] - pad if j + 1 < len(chroms) else total_width - margin
                n = max(len(e) for _, e in groups)
                for lines in range(n, 0, -1):
                    w, h, items = key_layout(groups, novel, lines, ef, hf)
                    if h <= row_bottom - free_top and w <= x1 - x0:
                        # the most compact key (most entries per column), then the tallest free
                        # area, then the narrowest (the key sits under as few chromosomes as fit)
                        score = (lines, row_bottom - free_top, -(x1 - x0))
                        print(f"    fits under {chroms[i]}..{chroms[j]}: {lines} per column, "
                              f"{w / mm:.1f} x {h / mm:.1f} mm in {(x1 - x0) / mm:.1f} x "
                              f"{(row_bottom - free_top) / mm:.1f} mm")
                        if best is None or score > best[0]:
                            best = (score, r, x0, x1, free_top, row_bottom, w, h, items, lines,
                                    chroms[i], chroms[j], chroms, spans, bottoms)
                        break
        if best is not None:
            break
    if best is None:
        sys.exit("--colour-key: the key fits under no run of chromosomes in any row")
    _, r, x0, x1, free_top, row_bottom, w, h, items, lines, c0, c1, chroms, spans, bottoms = best
    kx = (x0 + x1 - w) / 2
    ky = (free_top + row_bottom - h) / 2

    def free_top_under(a, b):
        """Top of the free space under [a, b]: below every chromosome of the row it overlaps."""
        if a < margin - 1e-6 or b > total_width - margin + 1e-6:
            return None
        hit = [bt for (s0, s1), bt in zip(spans, bottoms) if s1 + pad > a and s0 - pad < b]
        return (max(hit) if hit else -1e9) + pad

    if args.key_centre_on:
        labs = [(x, bt, hap) for c, hap, x, bt in SIZE_LABELS if c == args.key_centre_on]
        if not labs:
            sys.exit(f"--key-centre-on: no Mb labels drawn for {args.key_centre_on}")
        low_hap = max(labs, key=lambda t: t[1])[2]
        ax = sum(x for x, _, hp in labs if hp == low_hap) / sum(1 for *_, hp in labs if hp == low_hap)
        heads = [(x, text) for kind, x, _, text, _ in items if kind == "header"]
        if len(heads) < 2:
            sys.exit("--key-centre-on needs two groups")
        (hx0, ht0), (hx1, _) = sorted(heads)[:2]
        gap_c = (hx0 + arial_length(ht0, hf, bold=True) + hx1) / 2
        kx = ax - gap_c
        ft = free_top_under(kx, kx + w)
        if ft is None or row_bottom - ft < h:
            sys.exit(f"--key-centre-on {args.key_centre_on}: the key would touch a track or label "
                     f"or leave the page")
        free_top = ft
        ky = (ft + row_bottom - h) / 2
        print(f"  Key centred on {args.key_centre_on} {low_hap}'s lowest Mb labels (x {ax:.1f}): the "
              f"gap between the headers is centred there")
    print(f"  Key in row {r + 1} under {c0}..{c1}: {w / mm:.1f} x {h / mm:.1f} mm, {lines} entries "
          f"per column, in a free area {(x1 - x0) / mm:.1f} x {(row_bottom - free_top) / mm:.1f} mm; "
          f"key box x {kx:.1f}-{kx + w:.1f}, y {ky:.1f}-{ky + h:.1f}")
    sw, sgap = KEY_SWATCH * ef, 0.45 * ef
    line_h = KEY_LINE * ef
    g = draw.Group(id="colour_key")
    for kind, x, y, text, colour in items:
        if kind == "header":
            g.append(draw.Text(text, font_size=hf, x=kx + x, y=ky + y + 0.75 * hf,
                               fill=text_color, font_family="sans-serif", font_weight="bold",
                               text_anchor="start"))
        else:
            sy = ky + y + (line_h - sw) / 2 - (line_h - ef) / 2
            g.append(draw.Rectangle(kx + x, sy, sw, sw, fill=colour, stroke=text_color,
                                    stroke_width=0.25 * px_per_pt))
            g.append(draw.Text(text, font_size=ef, x=kx + x + sw + sgap, y=sy + sw / 2 + 0.36 * ef,
                               fill=text_color, font_family="sans-serif", text_anchor="start"))
    d.append(g)
    if not args.legend_with_key:
        return None
    # scale legend left of the key, its last baseline on the key's last baseline
    lw, lh, ltop = legend_size(pixels_per_bp_genome, cen_ppb_fixed, telo_ppb_fixed)
    last = max(y for kind, _, y, _, _ in items if kind == "entry")
    key_base = ky + last + (ef - sw) / 2 + sw / 2 + 0.36 * ef
    ly = key_base - 2 * LEGEND_LINE_H - LEGEND_BASELINE_DY
    l_top, l_bot = ly - ltop, ly - ltop + lh
    right = kx - 2.0 * ef            # the gap between the two groups of the key
    left = right
    while left - 1 >= margin:        # extend left while the space stays free
        ft = free_top_under(left - 1, right)
        if ft is None or ft > l_top:
            break
        left -= 1
    if right - left < lw or l_bot > row_bottom + 1e-6:
        sys.exit(f"--legend-with-key: the scale legend ({lw / mm:.1f} x {lh / mm:.1f} mm) does not fit "
                 f"left of the key (free {(right - left) / mm:.1f} mm)")
    lx = (left + right - lw) / 2
    print(f"  Scale legend left of the key: {lw / mm:.1f} x {lh / mm:.1f} mm in a free stretch "
          f"{(right - left) / mm:.1f} mm wide; legend box x {lx:.1f}-{lx + lw:.1f}, y {l_top:.1f}-{l_bot:.1f}")
    return lx, ly


def save_drawing(d, output, total_width, total_height, width_mm=None):
    if width_mm:
        # print size in mm; the viewBox keeps the drawing units
        d.set_render_size(f"{width_mm}mm", f"{round(width_mm * total_height / total_width, 4)}mm")
    d.save_svg(output)
    print(f"\nSaved: {output}")
    print(f"Image size: {total_width:.0f} x {total_height:.0f} px")
    if width_mm:
        print(f"Print size: {width_mm} x {width_mm * total_height / total_width:.1f} mm")
    out_png = Path(output).with_suffix(".png")
    from karyoplot.svg.export import svg_to_png
    if svg_to_png(output, str(out_png), dpi=300, quiet=True):
        print(f"Saved: {out_png}")


def draw_packed_layout(args, chrom_draw_haps, chrom_map, scaffold_lengths,
                       centromere_coords, all_chrom_features, colors,
                       pixels_per_bp_genome, genome_height, subtelo_h,
                       cen_ppb_fixed, max_cen_panel_h, sex, background,
                       all_chroms, tree_panels):
    """Shelf-packed chromosomes aligned by centromere, with trees in a
    contiguous column on the right (not interrupted by chromosomes)."""
    text_color = "black" if background == "white" else "white"

    CHROM_GAP_FIG = 12
    MARGIN = 30
    SHELF_GAP = 25
    HEADER_PAD = gp.INITIAL_Y  # 60
    LABEL_PAD = 45
    TREE_GAP = 20

    # -----------------------------------------------------------------------
    # Compute per-chrom element dimensions + centromere metrics
    # -----------------------------------------------------------------------
    chrom_elements = []
    drawable_chroms = [c for c in all_chroms if c in chrom_draw_haps]

    for chrom in drawable_chroms:
        hap_data = chrom_map.get(chrom, {})
        draw_haps = chrom_draw_haps[chrom]
        max_box_h = 0
        max_pre = 0    # max distance from element top to genome cen midpoint
        max_post = 0   # max distance from genome cen midpoint to element bottom
        extra_w_left = 0
        extra_w_right = 0

        for hap in draw_haps:
            scaf = hap_data.get(hap)
            if not scaf or scaf not in scaffold_lengths:
                continue
            scaf_len = scaffold_lengths[scaf]
            scaf_h = scaf_len * pixels_per_bp_genome
            cen_s, cen_e = centromere_coords.get(scaf, (None, None))
            if cen_s is None:
                continue
            this_cen_h = (cen_e - cen_s) * cen_ppb_fixed
            box_h = max(scaf_h, this_cen_h)
            # Genome y_offset within box (if cen panel is taller, genome is centered)
            genome_y_off = max(0, (this_cen_h - scaf_h) / 2)
            # Centromere midpoint position in genome track
            cen_mid_bp = (cen_s + cen_e) / 2
            cen_mid_in_genome = cen_mid_bp * pixels_per_bp_genome
            # pre: from top of chrom element (header top) to cen midpoint
            pre_h = HEADER_PAD + genome_y_off + cen_mid_in_genome
            # post: from cen midpoint to bottom of chrom element
            post_h = HEADER_PAD + box_h + LABEL_PAD - pre_h
            max_pre = max(max_pre, pre_h)
            max_post = max(max_post, post_h)
            max_box_h = max(max_box_h, box_h)

            # Check if p-arm is offset (telomere overlap)
            if subtelo_h * 2 > box_h:
                is_h1 = hap.startswith("hap1")
                if sex == "male" and chrom == "chrX" and hap.startswith("hap2"):
                    is_h1 = True
                if sex == "male" and chrom == "chrY" and hap.startswith("hap1"):
                    is_h1 = False
                if is_h1:
                    extra_w_left = gp.TRACK_W + gp.SUBTELO_OFFSET_GAP
                else:
                    extra_w_right = gp.TRACK_W + gp.SUBTELO_OFFSET_GAP

        base_w = len(draw_haps) * gp.hap_width() + max(0, len(draw_haps) - 1) * gp.HAP_GAP
        elem_w = base_w + extra_w_left + extra_w_right
        elem_h = HEADER_PAD + max_box_h + LABEL_PAD

        chrom_elements.append({
            "id": chrom,
            "width": elem_w,
            "height": elem_h,
            "pre_h": max_pre,
            "post_h": max_post,
            "extra_left": extra_w_left,
        })

    # -----------------------------------------------------------------------
    # Shelf-pack chromosomes ONLY (no trees), target width ~900
    # -----------------------------------------------------------------------
    def shelf_pack(els, max_width, x_gap=CHROM_GAP_FIG):
        els_sorted = sorted(els, key=lambda e: -e["height"])
        shelves = []
        for el in els_sorted:
            placed = False
            for s in shelves:
                if s["next_x"] + el["width"] <= max_width:
                    s["items"].append(el)
                    s["next_x"] += el["width"] + x_gap
                    placed = True
                    break
            if not placed:
                shelves.append({
                    "next_x": el["width"] + x_gap,
                    "items": [el],
                })
        return shelves

    # Dynamic shelf width: at least 950, but big enough to fit ~3-4 of the
    # widest chrom elements per shelf (multi-scaffold samples have wide chroms)
    max_el_w = max(el["width"] for el in chrom_elements)
    CHROM_PACK_WIDTH = max(950, max_el_w * 4 + 50)
    shelves = shelf_pack(chrom_elements, CHROM_PACK_WIDTH)

    # Sort items within shelves by chromosome number
    for s in shelves:
        s["items"].sort(key=lambda el: gp.chromosome_sort_key(el["id"]))

    # Compute shelf dimensions using centromere alignment
    # Each chrom's cen midpoint aligns to shelf_pre_max within the shelf
    for s in shelves:
        s["pre_max"] = max(el["pre_h"] for el in s["items"])
        s["post_max"] = max(el["post_h"] for el in s["items"])
        s["height"] = s["pre_max"] + s["post_max"]
        s["width"] = sum(el["width"] for el in s["items"]) + \
                     (len(s["items"]) - 1) * CHROM_GAP_FIG

    chrom_block_w = max(s["width"] for s in shelves)
    chrom_block_h = sum(s["height"] for s in shelves) + SHELF_GAP * (len(shelves) - 1)

    # -----------------------------------------------------------------------
    # Tree block: stacked vertically on the right (contiguous)
    # -----------------------------------------------------------------------
    tree_order = ["chromosome", "region", "subtelomeric"]
    tree_items = []
    for fs_name in tree_order:
        if fs_name in tree_panels:
            grp, tw, th = tree_panels[fs_name]
            tree_items.append({"id": fs_name, "width": tw, "height": th, "group": grp})

    tree_block_w = max((t["width"] for t in tree_items), default=0)
    tree_block_h = sum(t["height"] for t in tree_items) + \
                   TREE_GAP * max(0, len(tree_items) - 1)

    # -----------------------------------------------------------------------
    # Compose: chromosomes on left, trees on right
    # -----------------------------------------------------------------------
    SCALE_LEGEND_H = 70
    total_width = chrom_block_w + 2 * MARGIN + (TREE_GAP + tree_block_w if tree_items else 0)
    total_height = max(chrom_block_h, tree_block_h) + SCALE_LEGEND_H + 2 * MARGIN

    d = draw.Drawing(total_width, total_height, id_prefix="fig")
    d.append(draw.Rectangle(0, 0, total_width, total_height, fill=background))

    # Draw chromosomes
    print("Drawing chromosomes (packed + centromere-aligned)...")
    shelf_y = MARGIN
    for shelf_idx, s in enumerate(shelves):
        # Shelf centromere line (absolute y)
        shelf_cen_y = shelf_y + s["pre_max"]
        # Draw each chrom in the shelf
        cx = MARGIN
        for el in s["items"]:
            chrom = el["id"]
            # y_offset = shelf_cen_y - chrom.pre_h (so chrom cen aligns with shelf line)
            chrom_y = shelf_cen_y - el["pre_h"]
            base_x = cx + el.get("extra_left", 0)
            draw_genome_row(
                d, [chrom], chrom_draw_haps, chrom_map, scaffold_lengths,
                centromere_coords, all_chrom_features, colors,
                pixels_per_bp_genome, genome_height, subtelo_h,
                cen_ppb_fixed, max_cen_panel_h, args.subtelo_span,
                sex, background,
                x_offset=base_x, y_offset=chrom_y, chrom_gap=0,
            )
            cx += el["width"] + CHROM_GAP_FIG
        items_str = ", ".join(el["id"] for el in s["items"])
        print(f"  Shelf {shelf_idx + 1} (h={s['height']:.0f}): {items_str}")
        shelf_y += s["height"] + SHELF_GAP

    # Draw trees on right (stacked vertically)
    print("Drawing hierarchy trees (right column)...")
    tree_x = MARGIN + chrom_block_w + TREE_GAP
    tree_y = MARGIN
    for t in tree_items:
        container = draw.Group(transform=f"translate({tree_x},{tree_y})")
        container.append(t["group"])
        d.append(container)
        print(f"  {t['id']}_tree at ({tree_x}, {tree_y})")
        tree_y += t["height"] + TREE_GAP

    # Scale legend below the chromosome block
    legend_y = MARGIN + max(chrom_block_h, tree_block_h) + 20
    telo_ppb_fixed = subtelo_h / args.subtelo_span if args.subtelo_span > 0 else 0
    draw_scale_legend(d, MARGIN, legend_y,
                      pixels_per_bp_genome, cen_ppb_fixed,
                      telo_ppb_fixed, text_color)

    save_drawing(d, args.output, total_width, total_height)


if __name__ == "__main__":
    main()
