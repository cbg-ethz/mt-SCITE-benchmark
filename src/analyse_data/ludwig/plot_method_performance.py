"""Plot the Ludwig method-comparison performance figure (ggplot-benchmark style).

Reads method_performance.csv and draws one panel per metric -- normalised cell-cell
RMSE (edge counts; lower better), node purity, and multi-cell-clone coverage (higher
better) -- as a bar chart over methods, styled to match the simulation-benchmark
figure: grey facet-style strip headers, white panels with light gridlines, a top
horizontal legend, italic mt-SCITE labels, and the benchmark palette (green =
mt-SCITE, blues = SCITE, grey = Merlin / NJ / UPGMA), shaded within each family by
filter condition. Methods with no valid tree (MERLIN on all 44 -> no perfect
phylogeny) are shown as a hatched N/A bar.

Usage:
    conda run -n merlin-env python src/analyse_data/ludwig/plot_method_performance.py \
        --csv results/data_analysis/ludwig/method_performance.csv \
        --out results/data_analysis/ludwig/method_performance.png
"""

import argparse
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D

# benchmark palette: green = mt-SCITE (learns error rate), blues = SCITE,
# purple = Merlin, grey = NJ / UPGMA; shaded within family by condition.
COLORS = {
    "UPGMA": "#7f7f7f",
    "NJ": "#7f7f7f",
    "MERLIN (all 44)": "#d6cce4",
    "MERLIN (VAF>5%)": "#bca9d6",
    "MERLIN (VAF>1%)": "#9583B5",
    "MERLIN (VAF>5%, rand30)": "#7a66a0",
    "MERLIN (VAF>1%, rand30)": "#5d4a85",
    "SCITE (no filter)": "#a9cdeb",
    "SCITE (VAF>5%)": "#7b99c2",
    "SCITE (VAF>1%)": "#3e597f",
    "mt-SCITE (no filter)": "#b6d7b6",
    "mt-SCITE (VAF>5%)": "#7fb47f",
    "mt-SCITE (VAF>1%)": "#5a945a",
    "mt-SCITE (P(mut) filter)": "#34602f",
}
# left-to-right order (distance methods, then SCITE, then mt-SCITE), as in the benchmark
ORDER = [
    "UPGMA", "NJ",
    "MERLIN (all 44)", "MERLIN (VAF>5%)", "MERLIN (VAF>1%)",
    "MERLIN (VAF>5%, rand30)", "MERLIN (VAF>1%, rand30)",
    "SCITE (no filter)", "SCITE (VAF>5%)", "SCITE (VAF>1%)",
    "mt-SCITE (no filter)", "mt-SCITE (VAF>5%)", "mt-SCITE (VAF>1%)", "mt-SCITE (P(mut) filter)",
]
FAMILY_OF = {m: ("mt-SCITE" if m.startswith("mt-SCITE")
                 else "SCITE" if m.startswith("SCITE")
                 else "MERLIN" if m.startswith("MERLIN")
                 else "distance") for m in ORDER}
LEGEND = [("mt-SCITE", "#4c804c"), ("SCITE", "#7b99c2"),
          ("Merlin", "#9583B5"), ("NJ / UPGMA", "#7f7f7f")]
# (column, y-axis label, optimal value -> dashed red line)
METRICS = [
    ("norm_rmse", "Normalised cell-cell distance RMSE", 0.0),
    ("purity", "Node purity", 1.0),
    ("coverage", "Clone coverage", 1.0),
]

# Styling knobs for plot_metrics; the defaults reproduce the original benchmark
# figure exactly. The Genome Biology variant overrides a few of these.
DEFAULT_STYLE = {
    "rc": {"axes.edgecolor": "#999999", "axes.linewidth": 0.8},
    "panel_w": 11.0,            # figure width (inches)
    "panel_h": 3.2,            # per-panel height (inches)
    "fig_pad": 0.8,            # extra figure height (inches) for the legend
    "ylabel_fs": 10,           # y-axis label font size
    "tick_fs": 9,              # x tick label font size
    "xlabel_fs": 10,           # x-axis label font size
    "show_gap_flag": True,     # hatch + "gap X%" text on non-converged (MERLIN) bars
    "show_values": True,       # annotate each bar with its numeric value
    "val_fs": 8,               # bar value annotation font size
    "na_fs": 8,                # "N/A" annotation font size
    "gap_fs": 6.5,             # gap-flag annotation font size
    "legend_fs": 9,
    "legend_title_fs": 9,
    "legend_title": "Method family",
    "edgecolor": "black",      # bar edge colour
    "bar_lw": 0.5,             # bar edge line width
    "grid_color": "#e6e6e6",
    "grid_lw": 0.8,
    "opt_lw": 1.1,             # optimal-line width
    "panel_labels": None,      # list like ["A","B"] -> bold top-left panel tags
    "panel_label_fs": 12,
    "tight_rect": (0, 0, 1, 0.96),
    "dpi": 150,
}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    df = pd.read_csv(args.csv)
    plot_metrics(df, METRICS, args.out)


def plot_metrics(df, metrics, out, style=None):
    """Benchmark-style bar chart: one panel per (column, y-label, optimal) in
    `metrics`, methods on x (family-ordered, family-coloured), dashed-red optimal
    line, hatched N/A bars. Writes PNG + PDF. Shared by the performance figure and
    the RF/triplet supplement figure.

    `style` is an optional dict of overrides for figure dimensions, fonts, panel
    labels, etc. (used by the Genome Biology variant); when None the original
    benchmark styling is used and outputs are unchanged."""
    style = dict(DEFAULT_STYLE if style is None else {**DEFAULT_STYLE, **style})
    df = df.set_index("method")
    methods = [m for m in ORDER if m in df.index]

    # x positions with a small gap between method families
    xs, x, prev_fam = [], 0.0, None
    for m in methods:
        fam = FAMILY_OF[m]
        if prev_fam is not None and fam != prev_fam:
            x += 0.8
        xs.append(x); x += 1.0; prev_fam = fam
    xs = np.array(xs)
    colors = [COLORS[m] for m in methods]
    # optimality gap per method (>1% -> ILP did not converge); flagged with a hatch
    gap = (df["opt_gap"].reindex(methods).to_numpy(dtype=float)
           if "opt_gap" in df.columns else np.full(len(methods), np.nan))
    not_conv = np.nan_to_num(gap, nan=0.0) > 0.01

    plt.rcParams.update(style["rc"])
    fig, axes = plt.subplots(
        len(metrics), 1,
        figsize=(style["panel_w"], style["panel_h"] * len(metrics) + style["fig_pad"]),
        sharex=True, squeeze=False)
    axes = axes[:, 0]
    for pi, (ax, (col, title, optimal)) in enumerate(zip(axes, metrics)):
        vals = df[col].reindex(methods).to_numpy(dtype=float)
        sd = (df[col + "_sd"].reindex(methods).to_numpy(dtype=float)
              if (col + "_sd") in df.columns else np.full(len(methods), np.nan))
        na = np.isnan(vals)
        dmax = np.nanmax(vals + np.nan_to_num(sd)) if np.any(~na) else 1.0
        hi = max(optimal, dmax) * 1.20
        lo = -0.05 * hi if optimal == 0.0 else 0.0
        ax.set_ylim(lo, hi)
        ok = np.where(~na)[0]
        ax.bar(xs[ok], vals[ok], width=0.82, color=[colors[i] for i in ok],
               yerr=np.nan_to_num(sd[ok]), capsize=3, ecolor="0.3",
               error_kw={"elinewidth": 0.8}, edgecolor=style["edgecolor"],
               linewidth=style["bar_lw"], zorder=3)
        # convergence-gap flag: hatch bars whose ILP did not converge
        nc = [i for i in ok if not_conv[i]]
        if style["show_gap_flag"] and nc:
            ax.bar(xs[nc], vals[nc], width=0.82, color="none", edgecolor="black",
                   hatch="xxx", linewidth=0.0, zorder=4)
        for i in np.where(na)[0]:
            ax.bar(xs[i], hi, width=0.82, color="white", edgecolor="0.6",
                   hatch="///", linewidth=0.5, zorder=2)
            ax.text(xs[i], hi / 2, "N/A", ha="center", va="center", rotation=90,
                    fontsize=style["na_fs"], color="0.4")
        if style["show_values"]:
            for i in ok:
                ax.text(xs[i], vals[i] + np.nan_to_num(sd[i]), f"{vals[i]:.2f}",
                        ha="center", va="bottom", fontsize=style["val_fs"])
        # annotate the optimality gap on non-converged bars (top panel only)
        if style["show_gap_flag"] and ax is axes[0]:
            for i in nc:
                ax.text(xs[i], hi * 0.99, f"gap {gap[i]*100:.0f}%", ha="center",
                        va="top", fontsize=style["gap_fs"], color="0.25", rotation=90)
        # dashed red line at the optimal (perfect-recovery) value
        ax.axhline(optimal, color="red", linestyle="--", linewidth=style["opt_lw"], zorder=5)
        ax.set_facecolor("white")
        ax.grid(axis="y", color=style["grid_color"], linewidth=style["grid_lw"], zorder=0)
        ax.set_axisbelow(True)
        ax.set_ylabel(title, fontsize=style["ylabel_fs"])
        # bold top-left panel label (A, B, ...) for the Genome Biology variant
        if style["panel_labels"] is not None and pi < len(style["panel_labels"]):
            ax.text(-0.06, 1.02, style["panel_labels"][pi], transform=ax.transAxes,
                    ha="right", va="bottom", fontsize=style["panel_label_fs"],
                    fontweight="bold")

    axes[-1].set_xticks(xs)
    labels = axes[-1].set_xticklabels(methods, rotation=40, ha="right",
                                      fontsize=style["tick_fs"])
    for lab, m in zip(labels, methods):       # italicise mt-SCITE method labels
        if m.startswith("mt-SCITE"):
            lab.set_fontstyle("italic")
    axes[-1].set_xlabel("Method", fontsize=style["xlabel_fs"])

    handles = [Rectangle((0, 0), 1, 1, color=c) for _, c in LEGEND]
    handles.append(Line2D([0], [0], color="red", linestyle="--", linewidth=style["opt_lw"]))
    names = [n for n, _ in LEGEND] + ["optimal"]
    fig.legend(handles, names, title=style["legend_title"],
               loc="upper center", ncol=len(names), frameon=False,
               fontsize=style["legend_fs"], title_fontsize=style["legend_title_fs"],
               bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=list(style["tight_rect"]))
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fig.savefig(out, dpi=style["dpi"], bbox_inches="tight")
    pdf_out = os.path.splitext(out)[0] + ".pdf"   # vector copy alongside the PNG
    fig.savefig(pdf_out, bbox_inches="tight")
    print(f"wrote {out}\nwrote {pdf_out}")


if __name__ == "__main__":
    main()
