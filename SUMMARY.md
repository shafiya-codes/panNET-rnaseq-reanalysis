# Project summary: non-coding RNAs in pancreatic neuroendocrine tumours

**Author:** Shafiya Sakina

## Question
Which non-coding genes are higher in pancreatic neuroendocrine tumours (PanNETs), are absent from healthy tissues and consistent across tumours, and do they relate to immune activity?

## Data
Public RNA-seq counts from GEO GSE280271: 6 PanNET and 7 non-diseased pancreas samples (FFPE). Alignment and counting were done by the data providers.

## Methods
1. **Differential expression** with PyDESeq2 (tumour vs normal), gene-type annotation and pathway enrichment.
2. **Cross-platform check** against an independent microarray dataset (GSE73338).
3. **Immune profile:** ssGSEA of Hallmark immune pathways and marker-gene panels per sample.
4. **Candidate ranking:** non-coding genes higher in tumour were checked against GTEx normal tissues, scored, and tested for consistency across tumours; small RNAs and placeholder genes were set aside.

## Results
- 5,006 differentially expressed genes (2,860 higher in tumour), including 363 non-coding genes. Canonical neuroendocrine markers (*CHGA*, *CHGB*, *INSM1*, *ISL1*) were strongly higher in tumour, as expected.
- In the independent array, 82% of genes significant in both datasets moved in the same direction. The array lacked probes for most non-coding genes, so the non-coding candidates could not be replicated.
- No immune score differed between tumour and normal after correction (0 of 17), and no candidate-immune correlation was significant (0 of 510). Immune activity was heterogeneous between tumours.
- Of 270 non-coding candidates, 262 were assessable in GTEx: 46 restricted, 90 low and 126 broadly expressed in normal tissue. Several strong tumour-associated genes (for example *LINC01370* and *ISL1-DT*) are expressed in healthy tissue.
- A named shortlist of 70 genes remained; four met the strictest criteria: ***LINC00907***, ***LINC01091***, ***TUB-AS1*** and ***METTL14-DT***. The last two have a neighbouring protein-coding gene that is also higher in tumour, so their signal may not be independent.

![Shortlist](figures/shortlist_tiers.png)

## What this does and does not show
It shows a reproducible workflow that recovers known neuroendocrine biology and narrows a large list of non-coding genes to a small, defensible set of candidates. It does **not** show that any candidate encodes a peptide, is presented on HLA, or is a valid target. The sample is small, the immune analyses are exploratory, GTEx comes from a different study, and the tier cut-offs are arbitrary.

## Next steps
Find open reading frames in the shortlisted genes, predict HLA binding of the encoded peptides, look for ribosome-profiling evidence of translation, and test the findings in a larger NET cohort.

Code, tables and figures: see `README.md`.
