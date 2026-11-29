### FINAL PROJECT
#   Run this script to perform all the analyses for this project.
#   Settings are in config.py
#   Outputs go to the results folder specified in config.py
###
import os
import config
import PCA
import DESeq
import DEAnalysis
import VolcanoPlot
import GSEA

os.makedirs(config.OUTPUT_DIR, exist_ok=True)

print("\n== PCA ==")
PCA.run()

print("\n== DESeq2 ==")
results = DESeq.run()

print("\n== Differential expression ==")
DEAnalysis.run(results)

print("\n== Volcano plot ==")
VolcanoPlot.run(results)

print("\n== GSEA ==")
GSEA.run(results)

print(f"\nDone. Outputs are in {config.OUTPUT_DIR}/")
