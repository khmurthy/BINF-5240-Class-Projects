### DESEQ2
#   Runs DESeq2 (pydeseq2) on raw counts: Medin vs Vehicle.
#   Saves the full results table to results/deseq_results.csv.
###
import os
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import config
from load_data import load_counts


def run():
    counts = load_counts(config.RAW_PREFIX)
    counts = counts.round().astype(int)   # DESeq2 needs whole numbers

    metadata = pd.DataFrame({"condition": pd.Series(config.SAMPLES)})

    dds = DeseqDataSet(counts=counts.T, metadata=metadata, design_factors="condition",
                       ref_level=["condition", config.CONTROL], quiet=True)
    dds.deseq2()

    stats = DeseqStats(dds, contrast=["condition", config.TREATMENT, config.CONTROL], quiet=True)
    stats.summary()

    results = stats.results_df.dropna(subset=["padj"])  # Drops any genes that do not have a padj value
                                                        # Genes are not given a padj by DESeq2 if they:
                                                        # Have 0 reads;
                                                        # Have such low average counts that DESeq2 deems them certainly insignifcant;
                                                        # Have outlying values beyond Cook's distance.
                                                        # Read DESeq2 documentation to learn more.
    results.to_csv(os.path.join(config.OUTPUT_DIR, "deseq_results.csv")) # OUTPUT -> deseq_results.csv
    print(f"DESeq2 tested {len(results)} genes")
    return results


if __name__ == "__main__": ## Used to make this script runnable on its own
    os.makedirs(config.OUTPUT_DIR, exist_ok=True)
    run()
