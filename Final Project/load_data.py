### LOAD DATA
#   Reads the expression file and pulls out one block of count columns.
###
import pandas as pd
import config

## Return a table (genes x samples) for the columns that start with the prefix of interest
def load_counts(prefix):
    df = pd.read_csv(config.DATA_FILE, sep="\t", index_col="gene_symbol")
    cols = [prefix + s for s in config.SAMPLES] # for each sample, grabs the column with the prefix of interest
    counts = df[cols]
    counts.columns = list(config.SAMPLES)
    return counts
