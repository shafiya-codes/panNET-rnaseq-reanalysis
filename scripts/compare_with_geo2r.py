#!/usr/bin/env python3
"""Cross-platform concordance check: RNA-seq results vs a GEO2R (limma) top table.

Compares effect DIRECTION and rank correlation, not effect size (array fold changes
are compressed relative to RNA-seq). Genes missing from the array are reported, not counted as failures.
"""
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

NONCODING = {"ncRNA", "snoRNA", "snRNA", "tRNA", "rRNA", "scRNA"}
MARKERS = ["CHGA", "CHGB", "SYP", "INSM1", "ISL1", "NKX2-2", "PDX1", "PCSK2", "ABCC8", "PART1",
           "CPA1", "PRSS1", "CPB1", "PNLIP"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--rnaseq", default="results/differential_expression_all_genes.csv")
    p.add_argument("--geo2r", required=True, help="GEO2R top table (tab-separated)")
    p.add_argument("--symbol-col", default="ORF", help="gene symbol column in the GEO2R table")
    a = p.parse_args()

    arr = pd.read_csv(a.geo2r, sep="\t").rename(columns={a.symbol_col: "symbol", "logFC": "array_logFC",
                                                          "adj.P.Val": "array_padj"})
    arr = arr.dropna(subset=["symbol"]).sort_values("array_padj").drop_duplicates("symbol")
    rs = pd.read_csv(a.rnaseq, index_col=0).dropna(subset=["padj"]).sort_values("padj").drop_duplicates("symbol")
    m = rs.merge(arr[["symbol", "array_logFC", "array_padj"]], on="symbol")
    m["same_direction"] = np.sign(m["log2FoldChange"]) == np.sign(m["array_logFC"])
    m[["symbol", "gene_type", "log2FoldChange", "padj", "array_logFC", "array_padj", "same_direction"]] \
        .to_csv("results/concordance_gse73338_shared_genes.csv", index=False)

    print(f"Genes tested by RNA-seq: {len(rs)}; shared with array: {len(m)}")
    rho = spearmanr(m["log2FoldChange"], m["array_logFC"]).correlation
    print(f"Spearman correlation of log fold changes (all shared genes): {rho:.2f}")
    sig = m[m["significant"]]
    print(f"RNA-seq significant and on array: {len(sig)}; same direction: {sig['same_direction'].sum()} "
          f"({sig['same_direction'].mean() * 100:.0f}%)")
    both = sig[sig["array_padj"] < 0.05]
    print(f"Also significant on array: {len(both)}; same direction: {both['same_direction'].sum()} "
          f"({both['same_direction'].mean() * 100:.0f}%)")
    nc = rs[rs["gene_type"].isin(NONCODING) & rs["significant"]]
    ncm = m[m["symbol"].isin(nc["symbol"])]
    print(f"Significant non-coding genes: {len(nc)}; on array: {len(ncm)}; same direction: {ncm['same_direction'].sum()}")
    print(ncm[["symbol", "log2FoldChange", "array_logFC", "array_padj"]].round(2).to_string(index=False))
    print("\nMarker genes:")
    print(m[m["symbol"].isin(MARKERS)][["symbol", "log2FoldChange", "array_logFC", "array_padj", "same_direction"]]
          .round(3).to_string(index=False))

    fig, ax = plt.subplots(figsize=(5.5, 5))
    ax.scatter(m["array_logFC"], m["log2FoldChange"], s=4, c="lightgrey")
    ax.scatter(both["array_logFC"], both["log2FoldChange"], s=6, c="#555555", label="significant in both")
    for g in ["PART1", "PCSK2", "ISL1", "PDX1", "SYP"]:
        r = m[m["symbol"] == g]
        if len(r):
            ax.annotate(g, (r["array_logFC"].iloc[0], r["log2FoldChange"].iloc[0]), fontsize=8, color="#c0392b")
    ax.axhline(0, c="k", lw=0.5)
    ax.axvline(0, c="k", lw=0.5)
    ax.set_xlabel("Array log fold change (GSE73338, tumour / normal)")
    ax.set_ylabel("RNA-seq log2 fold change (GSE280271)")
    ax.set_title(f"Cross-platform concordance (Spearman rho = {rho:.2f})")
    ax.legend(loc="lower right", fontsize=8)
    plt.tight_layout()
    plt.savefig("figures/concordance_gse73338.png", dpi=150)


if __name__ == "__main__":
    main()
