### GSEA
#   Every tested gene is ranked by its DESeq2 Wald statistic.
#   Gene sets are downloaded using gseapy.
###
import os
import pandas as pd
import matplotlib.pyplot as plt
import gseapy as gp
import config


def run(results):
    ranking = results["stat"].sort_values(ascending=False)

    gsea = gp.prerank(rnk=ranking, gene_sets=config.GENE_SETS,
                      permutation_num=config.GSEA_PERMUTATIONS, seed=config.SEED,
                      outdir=None, verbose=False)
    res = gsea.res2d[["Term", "NES", "NOM p-val", "FDR q-val"]].copy()
    res[["NES", "NOM p-val", "FDR q-val"]] = res[["NES", "NOM p-val", "FDR q-val"]].astype(float) # Make float so it can be sorted
    res = res.sort_values("NES", ascending=False) # Sorts the results from highest NES to lowest
    res.to_csv(os.path.join(config.OUTPUT_DIR, "gsea_results.csv"), index=False) # OUTPUT -> gsea_results.csv
    print(f"{(res['FDR q-val'] < config.GSEA_FDR_CUTOFF).sum()} gene sets with FDR < {config.GSEA_FDR_CUTOFF}")

    # Bar plot: top pathways in each direction
    top = pd.concat([res.head(config.N_PATHWAYS), res.tail(config.N_PATHWAYS)]).drop_duplicates("Term")
    top = top.sort_values("NES") # So that only the gene sets with the highest NES will be shown
    colors = [config.COLORS["Up"] if n > 0 else config.COLORS["Down"] for n in top.NES]

    fig, ax = plt.subplots(figsize=(7, 0.3 * len(top) + 1.5))
    ax.barh(top.Term, top.NES, color=colors)
    for i, q in enumerate(top["FDR q-val"]): # Bars representing gene sets with an FDR < cutoff (by default, 0.25) get a * next to them
        if q < config.GSEA_FDR_CUTOFF:
            ax.text(top.NES.iloc[i], i, " *", va="center")
    ax.axvline(0, color="black", lw=0.8)
    ax.set_xlabel(f"Normalized enrichment score (+ = higher in {config.TREATMENT})")
    ax.set_title(f"GSEA: {config.GENE_SETS}  (* FDR < {config.GSEA_FDR_CUTOFF})")
    ax.tick_params(axis="y", labelsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(config.OUTPUT_DIR, "GSEA.png"), dpi=config.DPI)
    plt.close(fig)
    return res


if __name__ == "__main__": ## Used to make this script runnable on its own
    run(pd.read_csv(os.path.join(config.OUTPUT_DIR, "deseq_results.csv"), index_col=0))
