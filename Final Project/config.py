### CONFIG
#   Every setting that is used by the analysis can be changed here.
###

# ---- Input / output ----
DATA_FILE = "/Users/khmurthy/Documents/Course Materials/Bioinformatics Computing/Final Project/GSE339287_gene_expression.txt.gz"
OUTPUT_DIR = "results"

# ---- Samples ----
# Column prefixes in the data file
RAW_PREFIX = "read_count_"         # raw counts -> used for DESeq2
NORM_PREFIX = "norm_read_count_"   # normalized counts -> used for PCA and heatmap

# Labels for cell and sample type
CELL_TYPE = "HCAEC"
CONTROL = "Vehicle"
TREATMENT = "Medin"

# Sample name: group name,
SAMPLES = {
    "HCAEC04221B": "Vehicle",
    "HCAEC1":      "Vehicle",
    "HCAEC1A":     "Vehicle",
    "HCAEC1B":     "Vehicle",
    "HCAEC04222B": "Medin",
    "HCAEC2":      "Medin",
    "HCAEC2A":     "Medin",
    "HCAEC2B":     "Medin",
}

# ---- Differential expression cutoffs (current values from original paper) ----
PADJ_CUTOFF = 0.05       # adjusted p-value must be less than or equal to this
LFC_UP_CUTOFF = 0.58     # up:   log2-fold change >  0.58  (at least 50% increase)
LFC_DOWN_CUTOFF = -1.0   # down: log2-fold change < -1     (at least 50% decrease)

# ---- Plots ----
COLORS = {
    "Vehicle": "#1c5cab",   # blue
    "Medin":   "#c94f7c",   # rose
    "Up":      "#c94f7c",   # rose
    "Down":    "#1c5cab",   # blue
    "NS":      "#cccccc",   # gray (for not significant)
}
N_LABELS = 10   # genes labeled on the volcano plot
N_HEATMAP = 30  # top genes shown in the heatmap
DPI = 150       # resolution of the plots

# ---- GSEA ----
GENE_SETS = "MSigDB_Hallmark_2020"   # Enrichr library name (to be downloaded using gseapy)
GSEA_PERMUTATIONS = 1000    # number of times to shuffle the GSEA
GSEA_FDR_CUTOFF = 0.25      # an FDR less than this is considered a significant FDR for a gene set
N_PATHWAYS = 10             # pathways shown in each direction on the GSEA plot
SEED = 42                   # change this or make random to shuffle the GSEA differently; it will run the same every time if you keep this the same

# ---- DBSCAN Clustering for PCA ----
DBSCAN_EPSILON = 40     # max distance (in PC units) for two samples to count as neighbors
DBSCAN_MIN_SAMPLES = 2  # samples needed within epsilon distance to start a new cluster
CLUSTER_COLORS = ["#e69f00", "#009e73", "#7b5ea7"]   # clusters 1, 2, 3 (orange, green, purple) for DBSCAN. You can add more if you have to.