#!/usr/bin/env python3
"""Plot the tiered shortlist: tumour fold change against maximum normal-tissue expression (GTEx)."""
import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

COLORS = {"Tier 1": "#c0392b", "Tier 2": "#e69f00", "Tier 3": "#9aa0a6"}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--shortlist", default="results/shortlist_tiers.csv")
    p.add_argument("--out", default="figures/shortlist_tiers.png")
    a = p.parse_args()

    d = pd.read_csv(a.shortlist)
    fig, ax = plt.subplots(figsize=(7, 5.5))
    for tier, colr in COLORS.items():
        s = d[d["tier"] == tier]
        ax.scatter(s["log2FoldChange"], s["normal_max_tpm"] + 0.05, s=18 + 60 * np.log10(s["baseMean"] + 1) / 3,
                   c=colr, label=f"{tier} (n={len(s)})", alpha=0.85, edgecolor="k", linewidth=0.4)
    up = d[d["neighbour_also_up"].fillna(False).astype(bool)]
    ax.scatter(up["log2FoldChange"], up["normal_max_tpm"] + 0.05, marker="x", c="k", s=40,
               label="named neighbour also higher in tumour")
    for _, r in d[d["tier"] == "Tier 1"].iterrows():
        ax.annotate(r["symbol"], (r["log2FoldChange"], r["normal_max_tpm"] + 0.05), fontsize=8,
                    xytext=(4, 4), textcoords="offset points")
    ax.set_yscale("log")
    ax.axhline(1, ls="--", c="k", lw=0.6)
    ax.axhline(5, ls=":", c="k", lw=0.6)
    ax.set_xlabel("log2 fold change (tumour / normal)")
    ax.set_ylabel("Maximum normal-tissue expression, GTEx TPM (+0.05, log scale)")
    ax.set_title("Named shortlist of non-coding candidates (n = %d)" % len(d))
    ax.legend(fontsize=8, loc="upper right")
    plt.tight_layout()
    plt.savefig(a.out, dpi=150)


if __name__ == "__main__":
    main()
