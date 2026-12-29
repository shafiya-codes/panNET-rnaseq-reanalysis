# Re-analysis of pancreatic neuroendocrine tumour RNA-seq (GSE280271)

Differential expression of well-differentiated pancreatic neuroendocrine tumours (PanNETs) versus non-diseased pancreas, using a public RNA-seq dataset, with a focus on non-coding genes.

**Author:** Shafiya Sakina

## Summary

| | |
|---|---|
| Dataset | GEO [GSE280271](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280271), FFPE tissue |
| Samples | 6 PanNET, 7 non-diseased pancreas |
| Genes tested | 18,435 |
| Significant genes (adjusted p < 0.05, \|log2FC\| > 1) | 5,006 (2,860 higher in tumour, 2,146 lower) |
| Significant non-coding genes | 363 (327 ncRNA, 21 snoRNA, 11 snRNA, 2 scRNA, 2 tRNA); a further 425 are pseudogenes |

## Key observations

- **Tumour identity is clear.** Genes higher in tumour are enriched for neurotransmitter secretion, synaptic vesicle exocytosis and the Hallmark *Pancreas Beta Cells* set, consistent with endocrine tissue.
- **The strongest signal is a tissue-composition effect.** The most significantly lower genes in tumour are digestive enzymes of exocrine (acinar) pancreas, such as *CPB1*, *PRSS1*, *CPA1*, *PNLIP* and *CEL*. Normal pancreas is mostly acinar tissue, so this mainly reflects cell type, not tumour-specific regulation.
- **Non-coding genes.** 363 non-coding genes are significant. Among the strongest up in tumour are *ISL1-DT* (log2FC 5.5), *MIR7-3HG* (3.4) and *A1BG-AS1* (2.8). Non-coding genes make up 7.3% of significant genes versus 6.1% of tested genes, a modest difference, so I do not claim strong enrichment.
- These are candidates for further study, not validated targets.

## Sanity check with known markers

As a positive control, I checked canonical neuroendocrine and pancreatic endocrine genes (`results/marker_gene_check.csv`).

| Gene | log2FC (tumour / normal) | Adjusted p |
|---|---|---|
| *CHGB* | 6.1 | 1.4e-16 |
| *CHGA* | 5.0 | 2.2e-12 |
| *SYP* | 4.5 | 3.6e-34 |
| *INSM1* | 4.0 | 1.9e-09 |
| *ISL1* | 4.8 | 1.7e-16 |
| *ARX* | 5.0 | 6.9e-28 |
| *NKX2-2* | 3.3 | 6.5e-05 |
| *PDX1* | -1.8 | 5.4e-03 |

All of these neuroendocrine markers are strongly higher in tumour, as expected, which supports the quality of the analysis. This is a sanity check, not an independent replication. Three genes reported in an earlier PanNET expression analysis (Xiao et al., 2019) are also significant here (*ABCC8*, *PCSK2* and the non-coding gene *PART1*); *KLKB1* is not. I have not compared effect directions with that paper.

## Cross-platform concordance check (GSE73338, microarray)

To test whether the main findings hold in independent data, I compared the results with [GSE73338](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73338), a microarray dataset of PanNETs and normal pancreas. I used GEO2R (limma) with **non-functional primary PanNETs versus normal pancreas**; insulinomas, metastases and islets were excluded. The comparison covers effect direction and rank correlation, not effect size, because array fold changes are compressed relative to RNA-seq. Code: `scripts/compare_with_geo2r.py`.

| Measure | Result |
|---|---|
| Genes shared by both datasets (unique gene symbols) | 9,550 of 18,356 |
| Spearman correlation of log fold changes | 0.34 |
| RNA-seq significant genes on the array with the same direction | 1,659 of 2,280 (73%) |
| Of those, also significant on the array, same direction | 970 of 1,189 (82%) |
| Top 20 RNA-seq genes present on the array, same direction | 15 of 15 (5 not on the array) |

![Concordance](figures/concordance_gse73338.png)

**What agrees.** All 15 of the top genes that are on the array (digestive enzymes, lower in tumour) go the same way. *PCSK2*, *ABCC8*, *ISL1*, *INSM1*, *NKX2-2*, *CHGA*, *CHGB* and the non-coding gene *PART1* are all higher in tumour in both datasets.

**What does not agree.**
- *PDX1* is lower in tumour by RNA-seq (log2FC -1.8) but higher on the array (+0.6).
- *SYP* is strongly higher by RNA-seq (log2FC 4.5) but shows no change on the array (logFC 0.07, adjusted p = 0.84).
- The correlation across all shared genes is modest (rho = 0.34). Differences in samples, tissue handling, tumour subtype mix and platform are all plausible reasons, and I did not test which applies.

**Non-coding genes cannot be replicated with this array.** Only 5 of the 363 significant non-coding genes are on the array, and none of the top 10 is. *PART1* agrees; of the five, four go the same direction, but only *PART1* is significant on the array. This check therefore supports the overall analysis, not the individual non-coding candidates.

## Module 2: non-coding candidates, normal-tissue specificity and immune profile

**Question.** Which non-coding genes that are higher in PanNET are absent from healthy tissues and consistent across tumours, and do they relate to immune activity? Notebook: `notebooks/03_immune_profiling_and_target_ranking.ipynb`.

**Methods.**
- *Immune activity:* single-sample GSEA (gseapy) of eight MSigDB Hallmark immune pathways and nine marker-gene panels (immune and stromal cell types, antigen presentation) on log2 CPM. Groups were compared with Mann-Whitney tests and Benjamini-Hochberg correction. Marker panels give relative scores, not cell fractions.
- *Candidates:* non-coding genes with adjusted p < 0.05, log2FC >= 1 and baseMean >= 10 (270 genes).
- *Specificity:* maximum median TPM across GTEx v8 normal tissues (52 tissues; cell lines excluded; testis reported separately), combined with tumour fold change into a 0-100 score. The top-10 ranking was rechecked with alternative weights (7, 10 and 9 of 10 genes retained at weights 0.3, 0.5 and 0.7).
- *Consistency:* fraction of tumour samples above the highest normal sample.
- *Immune link:* Spearman correlation of the top 30 candidates with each immune score after centring on group means, so that group differences alone do not create correlations.
- *Shortlist:* "robust" candidates (restricted or low in GTEx, above normal in at least 80% of tumours) after removing small RNAs and uncharacterised `LOC` genes. Tiers were defined after inspecting the ranked list, so the cut-offs are arbitrary.
- *Neighbour check:* for `-AS`/`-DT` genes, whether the named protein-coding neighbour is also higher in tumour (name-based).

**Results.**

| Step | Result |
|---|---|
| Immune scores different between tumour and normal (q < 0.05) | 0 of 17 |
| Nominal differences (p = 0.035, q = 0.145) | Complement, IL-6/JAK/STAT3, Inflammatory Response and TNF-alpha signalling were lower in tumour |
| Candidate-immune correlations significant within group | 0 of 510 (lowest q = 0.59) |
| Non-coding candidates assessed in GTEx | 262 of 270 (8 not found, so unknown) |
| Normal-tissue class | 46 restricted (<= 1 TPM), 90 low (<= 5 TPM), 126 broad |
| Robust candidates | 101 |
| Named shortlist (23 small RNAs and 8 `LOC` genes removed) | 70 genes: 4 in Tier 1, 41 in Tier 2, 25 in Tier 3 |

**Tier 1** (restricted in normal tissue, at least 4-fold higher in tumour, above normal in at least 5 of 6 tumours):

| Gene | log2FC | Max normal TPM (tissue) | Tumours above normal | Named neighbour |
|---|---|---|---|---|
| *LINC00907* | 4.58 | 0.36 (liver) | 6/6 | none |
| *LINC01091* | 2.89 | 0.44 (pituitary) | 6/6 | none |
| *TUB-AS1* | 3.46 | 0.10 (pituitary) | 5/6 | *TUB* also higher (log2FC 2.05) |
| *METTL14-DT* | 2.54 | 0.52 (pituitary) | 6/6 | *METTL14* also higher (log2FC 1.39) |

![Shortlist](figures/shortlist_tiers.png)

**Observations.**
- **No immune difference was detectable at this sample size.** The immune scores are heterogeneous: one tumour (GSM8593724) had the highest mean immune score of all 13 samples, while three tumours had the lowest. Lower inflammatory scores in tumour were nominal only and may reflect tissue composition.
- **Normal-tissue filtering changes the picture.** Several of the strongest tumour-associated genes are expressed in healthy tissue: *LINC01370* (log2FC 6.7) reaches 13 TPM in liver and *ISL1-DT* (log2FC 5.5) 7.8 TPM in prostate. Six of the ten highest-scoring genes before filtering were small nucleolar RNAs (the *SNORD115* cluster) or `LOC` genes. Small RNAs may be under-detected by poly(A)-based GTEx data, so their "absence" from normal tissue is not reliable.
- **Neighbour caution.** 9 of the 70 shortlisted genes, including *TUB-AS1*, *METTL14-DT* and *IQSEC3-AS3*, have a named neighbouring gene that is also higher in tumour. Their signal may partly follow that gene. *LINC00907* and *LINC01091* have no named neighbour.
- **Pituitary.** The pituitary is the top normal tissue for 13 of the 45 Tier 1-2 genes. It is itself a neuroendocrine organ, so some candidates may mark neuroendocrine identity more than tumour biology.
- In a brief literature search I found no PanNET-specific studies of the four Tier 1 genes, and little functional information for any of them.

**Limitations.** 13 samples; exploratory immune and correlation analyses; marker scores are not formal deconvolution; GTEx is a different study with different methods; tier cut-offs are arbitrary; no evidence that any candidate encodes a peptide or is presented on HLA; no experimental validation. These are candidates for further study, not validated targets.

Tables: `results/integrated_candidate_ranking.csv`, `results/shortlist_tiers.csv`, `results/immune_scores_tumour_vs_normal.csv`, `results/candidate_immune_correlations.csv`, `results/target_candidates_not_in_gtex.csv`. Figures: [immune score heatmap](figures/immune_scores_heatmap.png), [immune score boxplots](figures/immune_scores_boxplots.png), [correlation heatmap](figures/candidate_immune_correlation.png), [top 20 by score](figures/target_scores.png) and [their GTEx expression](figures/target_tissue_heatmap.png). The last two figures show the top 20 *before* small RNAs and `LOC` genes were removed. The shortlist figure is drawn by `scripts/plot_shortlist.py`.

## Figures

| PCA | Volcano plot |
|---|---|
| ![PCA](figures/pca.png) | ![Volcano](figures/volcano.png) |

![Top 30 genes](figures/heatmap_top30.png)

Pathway enrichment: [higher in tumour](figures/enrichment_higher_in_tumour.png), [lower in tumour](figures/enrichment_lower_in_tumour.png).

## Methods

1. **Data.** Per-sample gene count files from the GEO supplementary archive (`GSE280271_RAW.tar`) were merged into one count matrix with `scripts/merge_geo_counts.py`. Alignment and quantification were done by the original data providers, not in this project.
2. **Filtering.** Genes were kept if they had at least 10 counts in at least 6 samples (the size of the smaller group).
3. **QC.** Library sizes and PCA on log2 counts per million.
4. **Differential expression.** [PyDESeq2](https://github.com/owkin/PyDESeq2), tumour versus normal. Significant: Benjamini-Hochberg adjusted p < 0.05 and |log2 fold change| > 1.
5. **Annotation.** Gene symbols and gene types from MyGene.info. Its "ncRNA" class includes lncRNAs and does not separate them from other non-coding RNAs.
6. **Enrichment.** Enrichr through `gseapy` (MSigDB Hallmark 2020 and GO Biological Process 2023), run separately on genes higher and lower in tumour.

The analysis was run in Google Colab (`notebooks/`).

## Limitations

- **Small sample size** (6 vs 7), so results are exploratory and effect sizes for individual genes are uncertain.
- **Tissue composition.** Whole normal pancreas is a mix of acinar, ductal and islet cells, so many differences reflect cell-type proportions.
- **FFPE material.** RNA quality can affect expression, so the strong decrease in translation-related genes in tumour should not be read as biology without further checks.
- **Annotation.** MyGene.info gene types are coarse; lncRNAs are not separated.
- **No validation cohort or experimental validation.**

## Repository layout

```
main.nf, nextflow.config   Nextflow workflow (QC -> DESeq2 -> annotation -> enrichment)
bin/                       analysis scripts used by the workflow
data/samplesheet.csv       sample-to-group table (counts are not stored here)
scripts/                   merge GEO counts; concordance with GEO2R; shortlist plot
notebooks/                 Colab notebooks: Module 1 (differential expression) and Module 2 (immune profile, GTEx ranking)
results/                   tables: differential expression, significant genes, non-coding genes,
                           enrichment, marker check, concordance with GSE73338
figures/                   plots (Module 1 and Module 2)
environment.yml            conda environment (requirements.txt for pip)
```

## Reproducing the analysis

Download `GSE280271_RAW.tar` from the supplementary files on the GEO page, then build the count matrix and sample sheet:

```bash
python scripts/merge_geo_counts.py --tar GSE280271_RAW.tar --out data/counts.csv --samplesheet data/samplesheet.csv
```

This gives genes in rows and samples in columns, with sample names matching `data/samplesheet.csv`.

**Notebooks:** open `notebooks/NET_RNAseq_reanalysis_GSE280271.ipynb` in Google Colab (set `COUNTS_URL` and run all cells), then `notebooks/03_immune_profiling_and_target_ranking.ipynb`, which uploads `counts.csv`, `data/samplesheet.csv` and `results/differential_expression_all_genes.csv`.

**Nextflow** (version 23.04 or newer, Java 11 or newer):

```bash
pip install -r requirements.txt
nextflow run main.nf --counts data/counts.csv -profile standard
# or build the environment automatically:
nextflow run main.nf --counts data/counts.csv -profile conda
```

Outputs are written to `results_nf/`. Options: `--padj` (default 0.05), `--lfc` (default 1.0), `--outdir`. An experimental Nextflow implementation of the same steps is included. It has been tested on synthetic data only and has not yet been compared with the results in this repository, which come from the Colab notebook.

## References

- Muzellec B, Teleńczuk M, Cabeli V, Andreux M. PyDESeq2: a Python package for bulk RNA-seq differential expression analysis. *Bioinformatics* 2023;39(9):btad547.
- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 2014;15:550.
- Kuleshov MV et al. Enrichr: a comprehensive gene set enrichment analysis web server 2016 update. *Nucleic Acids Research* 2016;44:W90-W97.
- Xin J et al. High-performance web services for querying gene and variant annotation. *Genome Biology* 2016;17:91.
- Original dataset: see the publication linked from the GEO record for GSE280271.

## License

MIT
