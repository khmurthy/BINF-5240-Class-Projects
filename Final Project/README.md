# Medin vs Vehicle RNA-seq Analysis (GSE339287)

This project analyzes RNA-seq data from human coronary artery endothelial cells (HCAEC). The cells were treated either with medin or with a vehicle control. The pipeline does five things:

- runs a PCA, with DBSCAN clustering on the PCA scores;
- runs a DESeq2 differential expression analysis;
- makes heatmaps of the differentially expressed (DE) genes;
- makes a volcano plot;
- runs a preranked GSEA.

The data comes from GEO accession [GSE339287](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE339287), which was generated for Morrow et al. (bioRxiv 2026, doi:10.64898/2026.07.02.736227). The DE cutoffs used here are the same as the paper's.
The scripts included here can be used to analyze other differentially-expressed RNAseq data too.
Data that can be analyzed here should be:
- From 2 sample groups: 1 control and 1 treatment group;
- In the form of gene-level read counts, i.e. gene expression data;
- In just one individual .tsv file, with different prefixes for raw and normalized counts;
- From human cells.

To change which data you analyze, to adjust the analysis settings, or to change the appearance of the output graphics, edit config.py.

## Samples

There are 8 samples, 4 per group, and no sample is dropped from any analysis.

| Group | Samples |
|---|---|
| Vehicle (control) | HCAEC04221B, HCAEC1, HCAEC1A, HCAEC1B |
| Medin (treatment) | HCAEC04222B, HCAEC2, HCAEC2A, HCAEC2B |

## Quick start

1. Install the requirements. The pipeline was tested on Python 3.9:
   ```bash
   pip install pandas numpy matplotlib scikit-learn adjustText pydeseq2==0.4.12 gseapy==1.3.2
   ```
2. Download `GSE339287_gene_expression.txt.gz` from GEO.
3. Point `DATA_FILE` in `config.py` at the downloaded file.
4. Run everything:
   ```bash
   python main.py
   ```

All outputs are written to `results/`. The GSEA step downloads gene sets through gseapy, so it needs an internet connection.

Each analysis script can also be run on its own. Note, `python PCA.py`. `DEAnalysis.py`, `VolcanoPlot.py` and `GSEA.py` read `results/deseq_results.csv`, so run `DESeq.py` (or `main.py`) once before running them.

## Files

| File | What it does |
|---|---|
| `config.py` | All settings: data path, sample labels, cutoffs, colours, GSEA and DBSCAN parameters |
| `main.py` | Runs every analysis in order |
| `load_data.py` | Reads the expression file and returns one block of count columns (genes × samples) |
| `PCA.py` | PCA of log2 normalized counts, plus DBSCAN clustering of the samples on PC1/PC2 |
| `DESeq.py` | DESeq2 on raw counts, comparing Medin against Vehicle |
| `DEAnalysis.py` | Labels genes Up, Down or NS, then draws heatmaps of the DE genes |
| `VolcanoPlot.py` | Plots log2 fold change against −log10 adjusted p-value |
| `GSEA.py` | Preranked GSEA on Hallmark gene sets, with genes ranked by the DESeq2 Wald statistic |

## Methods

**Input data.** The gene-level file has RSEM counts for 17,355 genes. Two kinds of column are used:
- `read_count_*`: raw expected counts, used by DESeq2.
- `norm_read_count_*`: normalized counts, used by the PCA and the heatmaps.

**PCA.**
- **Input:** log2(normalized count + 1) for every gene, including genes with zero reads. Genes with no variance have no effect on the result.
- **Method:** two components, computed with scikit-learn.
- **Clustering:** DBSCAN on the PC1/PC2 scores (`eps = 40`, `min_samples = 2`). Samples that don't belong to any cluster are labeled noise. Each black X marks the mean position of a cluster.

**DESeq2** (pydeseq2).
- **Input:** raw counts rounded to whole numbers. No genes are filtered out beforehand.
- **Model:** design `~ condition`, with Vehicle as the reference level.
- **Normalization and testing:** median-of-ratios size factors; Wald test; Benjamini–Hochberg adjusted p-values.
- **Filtering:** the default Cook's outlier filtering and independent filtering both apply. Genes they set to padj = NA are dropped from the results table.

**DE gene selection.** These cutoffs are the same as the paper's and can be changed in `config.py`.
- **Up:** padj ≤ 0.05 and log2FC > 0.58, an increase of at least 50%.
- **Down:** padj ≤ 0.05 and log2FC < −1, a decrease of at least 50%.

**Heatmaps.**
- **Rows:** chosen from the DESeq2 results. One heatmap shows the top 30 DE genes by padj. The other shows all DE genes, sorted by fold change.
- **Cells:** log2 normalized counts, z-scored for each gene.
- **Column order:** Vehicle samples first, then Medin samples.

**GSEA** (gseapy prerank).
- **Ranking:** all tested genes, ranked by the DESeq2 Wald statistic.
- **Gene sets:** `MSigDB_Hallmark_2020`.
- **Settings:** 1,000 gene-label permutations and seed 42. Gene sets with FDR < 0.25 count as significant.
- **Plot:** a bar plot of the top 10 pathways in each direction, ranked by normalized enrichment score (NES).

## Outputs (`results/`)

| File | Contents |
|---|---|
| `PCA.png` | PC1 vs PC2, colored by treatment group |
| `PCA_dbscan.png` | PC1 vs PC2, colored by DBSCAN cluster, with centroids |
| `deseq_results.csv` | Full DESeq2 results for every gene with a valid padj |
| `DE_genes.csv` | The DE genes (Up and Down), sorted by padj |
| `DE_heatmap.png` | Heatmap of the top 30 DE genes, with gene names |
| `DE_heatmap_all.png` | Heatmap of all DE genes |
| `volcano.png` | Volcano plot, with the top 10 DE genes labeled |
| `gsea_results.csv` | NES, nominal p-value and FDR for every gene set |
| `GSEA.png` | Bar plot of the top and bottom pathways by NES |

## Results with the default settings

| Analysis | Result |
|---|---|
| PCA | PC1 explains 40.0% of the variance and PC2 explains 23.3% |
| DBSCAN | Finds a Vehicle cluster and a Medin cluster; HCAEC1A is labelled noise |
| DESeq2 | 13,228 genes have a valid padj |
| DE genes | 501 up and 125 down in Medin |
| GSEA | 35 of the Hallmark gene sets have FDR < 0.25 |
