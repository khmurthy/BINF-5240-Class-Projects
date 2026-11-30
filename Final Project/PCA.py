### PCA
#   PCA of log2 normalized counts, plotted as PC1 vs PC2.
#   Followed by DBSCAN clustering on the PCA.
###
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from adjustText import adjust_text
import config
from load_data import load_counts
from sklearn.cluster import DBSCAN

## Scatter PC1 vs PC2, one colour per value of `color_col`, with sample labels.
def plot(pcs, pct, color_col, colors, title, filename, centroids=None):
    fig, ax = plt.subplots(figsize=(6, 5))
    for value, color in colors.items():
        sub = pcs[pcs[color_col] == value]
        ax.scatter(sub.PC1, sub.PC2, s=80, color=color, label=value)
    if centroids is not None:
        ax.scatter(centroids[:, 0], centroids[:, 1], s=150, color="black", marker="x", label="Centroid")
    texts = [ax.text(row.PC1, row.PC2, name, fontsize=8) for name, row in pcs.iterrows()]
    adjust_text(texts, ax=ax)   # nudge labels so they don't overlap
    ax.set_xlabel(f"PC1 ({pct[0]:.1f}%)")
    ax.set_ylabel(f"PC2 ({pct[1]:.1f}%)")
    ax.set_title(title)
    ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(config.OUTPUT_DIR, filename), dpi=config.DPI)
    plt.close(fig)

def run():
    counts = load_counts(config.NORM_PREFIX)   # every gene is kept
    logged = np.log2(counts + 1)

    pca = PCA(n_components=2)
    scores = pca.fit_transform(logged.T)       # rows = samples
    pct = pca.explained_variance_ratio_ * 100
    pcs = pd.DataFrame(scores, index=logged.columns, columns=["PC1", "PC2"])
    pcs["group"] = pd.Series(config.SAMPLES)

    # PCA colored by treatment group
    group_colors = {g: config.COLORS[g] for g in [config.CONTROL, config.TREATMENT]}
    plot(pcs, pct, "group", group_colors, "PCA of gene expression in " + config.CELL_TYPE + " samples", "PCA.png")

    # PCA colored by DBSCAN clustering
    labels = DBSCAN(eps=config.DBSCAN_EPSILON, min_samples=config.DBSCAN_MIN_SAMPLES).fit_predict(pcs[["PC1", "PC2"]])
    pcs["cluster"] = ["Noise" if c == -1 else f"Cluster {c + 1}" for c in labels]
    clusters = sorted(set(labels) - {-1})
    cluster_colors = {f"Cluster {c + 1}": config.CLUSTER_COLORS[c] for c in clusters}
    cluster_colors["Noise"] = config.COLORS["NS"]
    centroids = np.array([pcs.loc[labels == c, ["PC1", "PC2"]].mean() for c in clusters]) # Centroids are calculated for visualization
    plot(pcs, pct, "cluster", cluster_colors,
         f"PCA with DBSCAN clustering (epsilon = {config.DBSCAN_EPSILON}, min_samples = {config.DBSCAN_MIN_SAMPLES})",
         "PCA_dbscan.png", centroids=centroids)
    print(pcs.round(2))

if __name__ == "__main__": ## Used to make this script runnable on its own
    os.makedirs(config.OUTPUT_DIR, exist_ok=True)
    run()
