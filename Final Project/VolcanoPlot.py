### VOLCANO PLOT
#   log2 fold change vs -log10 adjusted p-value from the DESeq2 results.
###
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from adjustText import adjust_text
import config
from DEAnalysis import call_genes


def run(results):
    results = results.copy()
    results["call"] = call_genes(results)
    results["neglog10"] = -np.log10(results.padj.clip(lower=1e-300))  # avoid log(0)

    fig, ax = plt.subplots(figsize=(6, 5))
    for call in ["NS", "Down", "Up"]:
        sub = results[results.call == call]
        ax.scatter(sub.log2FoldChange, sub.neglog10, s=6, color=config.COLORS[call],
                   label=f"{call} ({len(sub)})")

    # Cutoff lines determined by values in config file
    ax.axhline(-np.log10(config.PADJ_CUTOFF), color="grey", ls="--", lw=0.8)
    ax.axvline(config.LFC_UP_CUTOFF, color="grey", ls="--", lw=0.8)
    ax.axvline(config.LFC_DOWN_CUTOFF, color="grey", ls="--", lw=0.8)

    # Label the most significant genes
    top = results[results.call != "NS"].nsmallest(config.N_LABELS, "padj")
    texts = [ax.text(row.log2FoldChange, row.neglog10, gene, fontsize=7) for gene, row in top.iterrows()]
    adjust_text(texts, ax=ax)   # nudge labels so they don't overlap using my favorite module, adjustText!

    ax.set_xlabel(f"log2 fold change ({config.TREATMENT} / {config.CONTROL})")
    ax.set_ylabel("-log10 adjusted p-value")
    ax.set_title("Differential expression of genes in " + config.CELL_TYPE)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(config.OUTPUT_DIR, "volcano.png"), dpi=config.DPI)
    plt.close(fig)


if __name__ == "__main__": ## Used to make this script runnable on its own
    run(pd.read_csv(os.path.join(config.OUTPUT_DIR, "deseq_results.csv"), index_col=0))
