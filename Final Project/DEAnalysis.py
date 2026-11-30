### DIFFERENTIAL EXPRESSION ANALYSIS
#   Uses DESeq2 results to identify upregulated/downregulated genes,
#   then generates heatmaps of the differentially expressed genes.
###
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import config
from load_data import load_counts

## Label each gene Up, Down, or NS using the cutoffs in config.
def call_genes(results):
    sig = results.padj <= config.PADJ_CUTOFF # Genes are considered significantly DE if its padj is less than or equal to the cutoff
    up = sig & (results.log2FoldChange > config.LFC_UP_CUTOFF)
    down = sig & (results.log2FoldChange < config.LFC_DOWN_CUTOFF)
    return np.where(up, "Up", np.where(down, "Down", "NS"))

## Heatmap of z-scored log2 normalized counts for each sample. Control samples are before Treatment samples.
def heatmap(genes, title, filename, show_names=True):
    expr = np.log2(load_counts(config.NORM_PREFIX).loc[genes] + 1)
    z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1), axis=0)
    order = [s for s in config.SAMPLES if config.SAMPLES[s] == config.CONTROL] + \
            [s for s in config.SAMPLES if config.SAMPLES[s] == config.TREATMENT]
    z = z[order]

    height = 0.25 * len(genes) + 2 if show_names else 8
    fig, ax = plt.subplots(figsize=(6, height))
    im = ax.imshow(z, cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto", interpolation="nearest")
    ax.set_xticks(range(len(order)), order, rotation=90, fontsize=8)
    if show_names:
        ax.set_yticks(range(len(genes)), genes, fontsize=8)
    else:
        ax.set_yticks([])
        ax.set_ylabel(f"{len(genes)} genes")
    ax.set_title(title)
    fig.colorbar(im, ax=ax, label="z-score")
    fig.tight_layout()
    fig.savefig(os.path.join(config.OUTPUT_DIR, filename), dpi=config.DPI)
    plt.close(fig)


def run(results):
    results = results.copy()
    results["call"] = call_genes(results)
    sig = results[results.call != "NS"].sort_values("padj")
    sig.to_csv(os.path.join(config.OUTPUT_DIR, "DE_genes.csv"))
    print(results.call.value_counts())

    comparison = f"{config.TREATMENT} vs {config.CONTROL}"

    # Top genes with gene names
    top = sig.index[:config.N_HEATMAP]
    heatmap(top, f"Top {len(top)} DE genes ({comparison})", "DE_heatmap.png")

    # All differentially expressed genes sorted by fold change (no gene names)
    all_genes = sig.sort_values("log2FoldChange", ascending=False).index
    heatmap(all_genes, f"All {len(all_genes)} DE genes ({comparison})", "DE_heatmap_all.png",
            show_names=False)
    return results


if __name__ == "__main__": ## Used to make this script runnable on its own
    run(pd.read_csv(os.path.join(config.OUTPUT_DIR, "deseq_results.csv"), index_col=0))
