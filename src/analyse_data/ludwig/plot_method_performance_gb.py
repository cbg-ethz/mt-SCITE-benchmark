"""Genome Biology-styled Ludwig method-performance figure (purity + coverage only).

Renders only two panels -- Node purity (A) and Clone coverage (B) -- dropping the
RMSE panel of the main figure. Reuses the palette, family order, error bars,
convergence-gap flags, hatched N/A bars, italic mt-SCITE labels and dashed-red
"optimal" line from `plot_method_performance.plot_metrics` via its `style` hook, so
the figure stays consistent with the main one.

Genome Biology / BMC figure conventions applied (source:
genomebiology.biomedcentral.com submission guidelines and BMC "preparing figures"):
  * vector PDF output, with all fonts embedded (matplotlib pdf.fonttype = 42 ->
    editable TrueType), plus a >=300 dpi PNG companion;
  * sans-serif font throughout (Helvetica, falling back to Arial / DejaVu Sans);
  * print-appropriate full-page width (~170 mm) sized in mm, not arbitrary units;
  * small but legible fonts (>=8 pt min; ~7-9 pt used);
  * minimal non-data ink: thin axis lines, light gridlines, no suptitle;
  * bold panel labels A, B at the top-left of each panel.

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/plot_method_performance_gb.py \
        --csv results/data_analysis/ludwig/method_performance.csv \
        --out results/data_analysis/ludwig/method_performance_gb.png
"""

import argparse

import pandas as pd
import matplotlib

import plot_method_performance as base

MM = 1.0 / 25.4  # mm -> inches

# Genome Biology figure styling overrides for plot_metrics.
GB_STYLE = {
    "rc": {"axes.edgecolor": "#666666", "axes.linewidth": 0.6},
    "panel_w": 170.0 * MM,   # GB full-page width ~170 mm
    "panel_h": 55.0 * MM,    # per-panel height (mm) -> compact 2-panel figure
    "fig_pad": 16.0 * MM,    # room for the horizontal legend on top
    "ylabel_fs": 9,
    "tick_fs": 7,
    "xlabel_fs": 9,
    "show_values": False,    # journal convention: read values off the axis, not bar tops
    "show_gap_flag": False,  # no optimality-gap text or MERLIN hatching (note in caption)
    "val_fs": 7,
    "na_fs": 7,
    "gap_fs": 6,
    "legend_fs": 8,
    "legend_title_fs": 8,
    "edgecolor": "0.2",
    "bar_lw": 0.4,           # > 0.25 pt per BMC line-width minimum
    "grid_color": "#ebebeb",
    "grid_lw": 0.5,
    "opt_lw": 1.0,
    "panel_labels": ["A", "B"],
    "panel_label_fs": 11,
    "tight_rect": (0, 0, 1, 0.93),
    "dpi": 400,              # >= 300 dpi for the PNG companion
}

# Only purity and coverage (drop the RMSE panel of the main figure).
GB_METRICS = [
    ("purity", "Node purity", 1.0),
    ("coverage", "Clone coverage", 1.0),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", required=True)
    ap.add_argument("--out", required=True,
                    help="output path; a .pdf vector copy is written alongside")
    args = ap.parse_args()

    # Embed fonts as editable TrueType in the vector PDF; sans-serif throughout.
    matplotlib.rcParams["pdf.fonttype"] = 42
    matplotlib.rcParams["ps.fonttype"] = 42
    matplotlib.rcParams["font.family"] = "sans-serif"
    matplotlib.rcParams["font.sans-serif"] = [
        "Helvetica", "Arial", "Helvetica Neue", "DejaVu Sans",
    ]
    matplotlib.rcParams["svg.fonttype"] = "none"

    df = pd.read_csv(args.csv)
    base.plot_metrics(df, GB_METRICS, args.out, style=GB_STYLE)


if __name__ == "__main__":
    main()
