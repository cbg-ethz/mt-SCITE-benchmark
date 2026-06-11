import marimo

__generated_with = "0.9.14"
app = marimo.App(width="medium")


@app.cell
def _(mo):
    mo.md(
        r"""
        # Inspecting the Ludwig TF1 mgatk → mt-SCITE conversion

        This notebook lets you convince yourself that
        `convert_ludwig_mgatk_to_mtscite.py` is **correct, complete, and
        thorough**. It does three things:

        1. Shows the **raw input** files (Caleb Lareau's mgatk output + the
           deposited allele frequencies) exactly as they arrive.
        2. Runs the **actual conversion functions** (imported from the script —
           not reimplemented here) and shows the resulting per-clone count tables.
        3. **Validates**: reconstructs the alternate-allele frequency at every
           published variant and compares it to the deposited file, both
           numerically and visually.

        Run with: `marimo edit src/analyse_data/ludwig/marimo-inspect-ludwig-conversion.py`
        """
    )
    return


@app.cell
def _(__file__):
    import marimo as mo
    import os
    import sys
    import gzip

    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt

    # Import the real conversion module so this notebook inspects the same code
    # the pipeline runs.
    try:
        _here = os.path.dirname(os.path.abspath(__file__))
    except NameError:
        _here = os.path.abspath(".")
    if _here not in sys.path:
        sys.path.insert(0, _here)
    import convert_ludwig_mgatk_to_mtscite as conv
    return conv, gzip, mo, np, os, pd, plt, sys


@app.cell
def _(conv, mo):
    mo.md(
        f"""
        ## Paths in use

        - **mgatk input dir:** `{conv.DEFAULT_CALEB_DIR}`
        - **deposited allele frequencies:** `{conv.DEFAULT_ALLELE_FREQ}`
        - **conversion output dir:** `{conv.DEFAULT_OUT_DIR}`
        """
    )
    return


@app.cell
def _(mo):
    mo.md(
        r"""
        ## 1. Raw inputs

        ### 1a. mgatk reference allele (`chrM_refAllele.txt`)
        One row per mitochondrial position (1-based): the reference base. This
        defines the full position axis that every output table shares.
        """
    )
    return


@app.cell
def _(conv):
    reference = conv.load_reference()
    ref_preview = reference.head(10).rename("ref_base").to_frame()
    ref_counts = reference.value_counts().rename("n_positions").to_frame()
    reference, ref_preview, ref_counts
    return ref_counts, ref_preview, reference


@app.cell
def _(mo, reference):
    mo.md(
        f"""
        **{len(reference)} positions** total; reference base composition:
        {reference.value_counts().to_dict()} — note there are **no `N` bases**,
        so nothing is dropped on that account.
        """
    )
    return


@app.cell
def _(mo):
    mo.md(
        r"""
        ### 1b. mgatk sparse base & coverage files
        Each base file (`atac_TF1.{A,C,G,T}.txt.gz`) and the coverage file are in
        **long, sparse** form: `position, sample, value[, mean_quality]`, listing
        only nonzero entries. Below are the raw first rows of the `A` and coverage
        files, straight from disk.
        """
    )
    return


@app.cell
def _(conv, gzip, os, pd):
    def _peek_gz(name, n=6):
        path = os.path.join(conv.DEFAULT_CALEB_DIR, name)
        with gzip.open(path, "rt") as fh:
            rows = [next(fh).rstrip("\n") for _ in range(n)]
        return pd.DataFrame({name: rows})

    raw_A_preview = _peek_gz("atac_TF1.A.txt.gz")
    raw_cov_preview = _peek_gz("atac_TF1.coverage.txt.gz")
    raw_A_preview
    return raw_A_preview, raw_cov_preview


@app.cell
def _(raw_cov_preview):
    raw_cov_preview
    return


@app.cell
def _(conv, mo, os, pd):
    depth_table = pd.read_csv(
        os.path.join(conv.DEFAULT_CALEB_DIR, "atac_TF1.depthTable.txt"),
        sep="\t",
        header=None,
        names=["sample", "mean_depth"],
    )
    mo.md(
        f"""
        ### 1c. Per-clone mean depth (`depthTable.txt`)
        **{len(depth_table)} clones.** This should match the
        `MitochondriaCoverage` column in the published metadata
        (e.g. S0066 = 12916.83). Mean depth across clones:
        **{depth_table['mean_depth'].mean():.0f}×** (min
        {depth_table['mean_depth'].min():.0f}×, max
        {depth_table['mean_depth'].max():.0f}×).
        """
    )
    return (depth_table,)


@app.cell
def _(depth_table):
    depth_table.sort_values("mean_depth").reset_index(drop=True)
    return


@app.cell
def _(conv, mo):
    published = conv.load_published_allele_freq()
    mo.md(
        f"""
        ### 1d. Deposited allele frequencies (GSE115208)
        The published ground-truth-adjacent file: **{published.shape[0]} variant
        positions × {published.shape[1]} clones**, values are ALT-allele
        frequencies (0–1), rounded to 4 decimals. Row labels are `POS_ALT`
        (e.g. `824_A`). This is what we validate the conversion against.
        """
    )
    return (published,)


@app.cell
def _(published):
    published.iloc[:8, :6]
    return


@app.cell
def _(mo):
    mo.md(
        r"""
        ## 2. Run the conversion

        `build_count_tables()` pivots the sparse mgatk files onto the shared
        (position × sample) axes, **filling absent entries with 0**, and assembles
        one wide table per clone with columns
        `#CHR, POS, Count_A, Count_C, Count_G, Count_T, Good_depth` — exactly the
        format `compute_mutation_prob_matrix` consumes.
        """
    )
    return


@app.cell
def _(conv):
    tables, _ref, samples, diagnostics = conv.build_count_tables()
    diagnostics
    return diagnostics, samples, tables


@app.cell
def _(diagnostics, mo):
    mo.md(
        f"""
        **Diagnostics:** {diagnostics['n_samples']} clones ×
        {diagnostics['n_positions']} positions. The **coverage zero-fill
        fraction is {diagnostics['coverage_zero_fraction']:.4f}** — i.e. nearly
        every (position, clone) cell has real coverage (dense bulk ATAC), so
        zero-filling is doing very little work here.
        """
    )
    return


@app.cell
def _(mo, samples):
    clone_picker = mo.ui.dropdown(
        options=samples, value=samples[0], label="Inspect a clone's count table:"
    )
    clone_picker
    return (clone_picker,)


@app.cell
def _(clone_picker, mo, tables):
    chosen = clone_picker.value
    tbl = tables[chosen]
    mo.md(
        f"""
        **{chosen}** — {len(tbl)} rows (one per position). Note row 1 (the
        circular-genome boundary) typically has zero depth, which is expected and
        gets filtered downstream. Below: the first rows, and the highest-coverage
        positions.
        """
    )
    return chosen, tbl


@app.cell
def _(tbl):
    tbl.head(8)
    return


@app.cell
def _(tbl):
    tbl.sort_values("Good_depth", ascending=False).head(8)
    return


@app.cell
def _(mo):
    mo.md(
        r"""
        ### 2a. Internal consistency: do the four base counts sum to depth?
        mgatk's `coverage` counts reads spanning a position, while the base counts
        only tally A/C/G/T (excluding N / indels / low-quality), so
        `Count_A+C+G+T` should be **≤ Good_depth** and usually very close. The
        histogram below shows `(Good_depth − sum_bases) / Good_depth` over all
        covered (position, clone) cells — it should sit near 0.
        """
    )
    return


@app.cell
def _(np, plt, tables):
    _fracs = []
    for _s, _t in tables.items():
        _d = _t["Good_depth"].to_numpy()
        _sum = (
            _t["Count_A"] + _t["Count_C"] + _t["Count_G"] + _t["Count_T"]
        ).to_numpy()
        _mask = _d > 0
        _fracs.append((_d[_mask] - _sum[_mask]) / _d[_mask])
    base_vs_depth_frac = np.concatenate(_fracs)

    _fig, _ax = plt.subplots(figsize=(6, 3.5))
    _ax.hist(base_vs_depth_frac, bins=80, color="steelblue")
    _ax.set_xlabel("(Good_depth − ΣCount_base) / Good_depth")
    _ax.set_ylabel("(position, clone) cells")
    _ax.set_title("Base counts vs reported depth")
    _ax.axvline(0, color="k", lw=0.8, ls="--")
    _fig
    return (base_vs_depth_frac,)


@app.cell
def _(base_vs_depth_frac, mo, np):
    mo.md(
        f"""
        Median discrepancy = **{np.median(base_vs_depth_frac):.4f}**, mean =
        **{np.mean(base_vs_depth_frac):.4f}**. A small positive value is normal
        (a few reads are N/indel/low-quality and counted in depth but not in any
        base).
        """
    )
    return


@app.cell
def _(mo):
    mo.md(
        r"""
        ## 3. Validation against the deposited allele frequencies

        `validate_against_allele_freq()` recomputes, for every published variant
        and clone, `reconstructed_freq = Count_ALT / Good_depth`, and compares it
        to the deposited frequency. If the reshape and reference orientation are
        correct, the two should agree to within the deposited file's 4-decimal
        rounding (≤ 5e-5).
        """
    )
    return


@app.cell
def _(conv, samples, tables):
    validation = conv.validate_against_allele_freq(tables, samples)
    stats = conv.summarize_validation(validation)
    stats
    return stats, validation


@app.cell
def _(mo, stats):
    mo.md(
        f"""
        **Headline agreement** ({stats['n_compared']} variant×clone comparisons):

        | metric | value |
        |---|---|
        | Pearson r | {stats['pearson_r']:.8f} |
        | max abs diff | {stats['max_abs_diff']:.2e} |
        | mean abs diff | {stats['mean_abs_diff']:.2e} |
        | median abs diff | {stats['median_abs_diff']:.2e} |

        The max difference (~5e-5) is exactly the rounding error from the deposited
        file storing frequencies at 1e-4 precision → the conversion is faithful.
        """
    )
    return


@app.cell
def _(plt, stats, validation):
    _paired = validation.dropna(subset=["reconstructed_freq"])
    _fig, _axes = plt.subplots(1, 2, figsize=(11, 4.2))

    _axes[0].scatter(
        _paired["published_freq"],
        _paired["reconstructed_freq"],
        s=8,
        alpha=0.4,
        color="darkorange",
    )
    _lim = [0, max(_paired["published_freq"].max(), _paired["reconstructed_freq"].max())]
    _axes[0].plot(_lim, _lim, "k--", lw=0.8)
    _axes[0].set_xlabel("published ALT freq")
    _axes[0].set_ylabel("reconstructed ALT freq")
    _axes[0].set_title(f"r = {stats['pearson_r']:.6f}")

    _axes[1].hist(_paired["abs_diff"], bins=60, color="darkorange")
    _axes[1].set_xlabel("|published − reconstructed|")
    _axes[1].set_ylabel("comparisons")
    _axes[1].set_title("Absolute differences")
    _fig.tight_layout()
    _fig
    return


@app.cell
def _(mo):
    mo.md(
        r"""
        ### 3a. Clonal structure is preserved (side-by-side heatmaps)
        The deposited frequencies and our reconstruction should show the **same
        clonal mutation pattern** — each variant marking a specific lineage. The
        two heatmaps (variants × clones) should look identical.
        """
    )
    return


@app.cell
def _(np, plt, published, validation):
    # Pivot reconstructed freqs into the same (variant x clone) shape as published.
    _recon = validation.pivot(
        index="variant", columns="clone", values="reconstructed_freq"
    ).reindex(index=published.index, columns=published.columns)

    _fig, _axes = plt.subplots(1, 2, figsize=(13, 6), sharey=True)
    _vmax = float(np.nanmax(published.values))
    for _ax, _mat, _title in (
        (_axes[0], published.values, "Deposited"),
        (_axes[1], _recon.values, "Reconstructed"),
    ):
        _im = _ax.imshow(_mat, aspect="auto", cmap="magma", vmin=0, vmax=_vmax)
        _ax.set_title(_title)
        _ax.set_xlabel("clone (S0001 … S0069)")
    _axes[0].set_ylabel("variant")
    _axes[0].set_yticks(range(len(published.index)))
    _axes[0].set_yticklabels(published.index, fontsize=6)
    _fig.colorbar(_im, ax=_axes, fraction=0.025, label="ALT freq")
    _fig
    return


@app.cell
def _(mo):
    mo.md(
        r"""
        ### 3b. Coverage per clone
        Total depth across positions per clone, for context on data quality going
        into mt-SCITE.
        """
    )
    return


@app.cell
def _(plt, samples, tables):
    _med = [tables[s]["Good_depth"].median() for s in samples]
    _short = [s.split("_")[0] for s in samples]
    _fig, _ax = plt.subplots(figsize=(13, 3.5))
    _ax.bar(range(len(samples)), _med, color="seagreen")
    _ax.set_xticks(range(len(samples)))
    _ax.set_xticklabels(_short, rotation=90, fontsize=5)
    _ax.set_ylabel("median per-position depth")
    _ax.set_title("Median mtDNA coverage per clone")
    _fig.tight_layout()
    _fig
    return


@app.cell
def _(mo):
    mo.md(
        r"""
        ## Summary

        If you've reached here and seen: a near-1.0 correlation with ≤5e-5 max
        difference, identical clonal heatmaps, base counts summing to ~depth, and
        a near-zero zero-fill fraction — the conversion is faithful and the
        `*_ac.txt` files in the output dir are ready for the existing P9855
        mt-SCITE pipeline (mutation-probability grid → `cv.py` →
        `pick_best_error_rate_5.py` → `mtscite`).
        """
    )
    return


if __name__ == "__main__":
    app.run()
