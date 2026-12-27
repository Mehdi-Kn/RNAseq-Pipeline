# Colorectal cancer · Paired differential expression

Across 18 patients, 850 genes had higher RNA abundance and 1,817 had lower abundance in primary tumors than in matched normal colon at Benjamini–Hochberg FDR < 0.05 and absolute log₂ fold change ≥ 1. The full edgeR analysis starts with 36 public count libraries.

[Kim et al., Molecular Oncology](https://doi.org/10.1016/j.molonc.2014.06.016) · [GSE50760](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50760) · [NCBI count processing](https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html) · [edgeR](https://bioconductor.org/packages/edgeR/) · [BEST4-positive intestinal cells](https://pubmed.ncbi.nlm.nih.gov/35176508/)

## Reproduce the study

From the repository root on macOS or Linux, run the following in a shell with Conda available.

```bash
cd examples/colorectal-cancer
conda env create -f environment.yml
conda activate paired-colon
python -m pip install -r requirements.txt
python reproduce.py
```

The verifier checks SHA-256 digests, rebuilds in a temporary directory without downloads, compares every result table with numeric tolerance and checks that PNG and SVG files render. To regenerate the working files in this directory, run `Rscript --vanilla model.R` then `python run.py`.

The full test table is matched by GeneID because near-tied P values can change order across numerical libraries. The DEG and top lists must preserve their order. Counts, identifiers and calls must match exactly. Floating-point comparisons use relative tolerance 0.00001 with absolute tolerance 1e−10 for P values and adjusted P values, 1e−7 for other continuous estimates. This accommodates rounding near zero without changing any classification rule.

## Inputs and provenance

[Data](data/) · [Input digests](inputs.json) · [Sources and usage terms](sources.json)

NCBI GRCh38.p13 GeneID counts, primary tumor and normal colon. Filter out metastases. Current symbols are for display. Freeze the names as the annotation source changes. To repeat the extraction, save each download under the key listed in sources.json in a separate cache. Check each SHA-256 against that manifest and run `python prepare.py /path/to/cache /path/to/new-folder`. Compare with the frozen data before updating. Source annotations can change.

## 1. Are the paired samples comparable?

The study includes patients with colorectal cancer and liver metastases. We select one primary tumor and one normal colon sample per person. Excluding liver lesions keeps the organ constant. Normal tissue here comes from people with cancer, so the comparison cannot estimate differences against healthy volunteers.

Match accessions to the count header before fitting. We use NCBI GRCh38.p13 integer counts and stable GeneIDs. Symbols are display labels. Of 39,376 rows, edgeR filterByExpr grouped by tissue retained 19,174. TMM adjusts for differences in library composition. PCA uses centered log₂ counts per million (CPM) with prior count 2 and no gene scaling.

PC1 and PC2 capture 34.05% and 17.51% of variance. P07 tumor and P11 normal have extreme PC2 scores. Check their library summaries and the influence analysis below. A PCA position alone cannot distinguish tissue composition from a technical issue. All samples remain in the primary fit.

![Are the paired samples comparable?](results/figures/pca.png)

[Open scalable figure](results/figures/pca.svg)

## 2. Which genes changed?

Fit a negative binomial quasi-likelihood model to counts with design ~ pair + tissue and robust dispersion moderation. Each patient has their own baseline. The tissue coefficient estimates the shared tumor effect. Zero on the horizontal axis means no estimated change. +1 means twice as much RNA and −1 means half as much. The vertical axis shows −log₁₀ of the Benjamini–Hochberg adjusted P value across all tested genes.

We call a gene differentially expressed (DEG) when its adjusted P value is below 0.05 and the estimated absolute log₂ fold change is at least 1. FDR concerns the expected fraction of false discoveries across a rejection set. It does not assign a probability to an individual gene. The additional fold-change screen is descriptive.

![Which genes changed?](results/figures/volcano.png)

[Open scalable figure](results/figures/volcano.svg)

## 3. What do the ten leading genes show?

Sort DEGs by adjusted P value, breaking ties by raw P value then GeneID. Standardize each gene’s log₂ CPM across all 36 samples by subtracting its mean and dividing by its sample standard deviation. Compare colors across a row. The same color on different rows can represent very different RNA concentrations.

BEST4 RNA is lower in every tumor pair. BEST4-positive intestinal epithelial cells have been described in human intestine. A lower bulk signal could reflect fewer of those cells, less expression within cells, or both. Cell-resolved measurements could separate these explanations. These genes were selected on the same samples shown here, so the separation cannot establish prediction accuracy.

![What do the ten leading genes show?](results/figures/top10_heatmap.png)

[Open scalable figure](results/figures/top10_heatmap.svg)

| Rank | Gene | log₂ fold change | BH adjusted P | Pairs agreeing with direction |
|---:|---|---:|---:|---:|
| 1 | OTOP3 | -5.67 | 1.21e-07 | 18/18 |
| 2 | UNC5C | -1.83 | 3.42e-05 | 18/18 |
| 3 | BEST4 | -6.08 | 3.42e-05 | 18/18 |
| 4 | HBD | -2.62 | 5.36e-05 | 18/18 |
| 5 | CA7 | -5.34 | 5.36e-05 | 18/18 |
| 6 | SH2D6 | -3.31 | 5.36e-05 | 18/18 |
| 7 | SALL4 | +3.14 | 5.36e-05 | 17/18 |
| 8 | S100A11 | +1.57 | 5.36e-05 | 18/18 |
| 9 | KRT80 | +5.35 | 5.36e-05 | 17/18 |
| 10 | OTOP2 | -7.02 | 5.36e-05 | 17/18 |

## 4. Does the average represent individuals?

Pairs with two zero counts are ties and contribute to neither direction. Subtract each normal log₂ CPM from its matched tumor value. OTOP3 is lower in all 18 pairs and KRT80 is higher in 17. Look for points across zero before relying on the average. The plotted differences use a prior count for display. The fitted coefficient comes from the count model and can differ from the median point.

![Does the average represent individuals?](results/figures/paired_changes.png)

[Open scalable figure](results/figures/paired_changes.svg)

## 5. Does any single patient drive the result?

Omit each pair in turn. Hold the tested genes and the original ten targets fixed, recompute TMM factors, refit the paired model and adjust across all 19,174 genes. All 180 estimates retain their original direction. The largest adjusted P value is 0.0002044. The refits share most of their data. They measure influence within this cohort and do not provide independent replication.

![Does any single patient drive the result?](results/figures/influence.png)

[Open scalable figure](results/figures/influence.svg)

## 6. How strong is the twofold claim?

The ordinary test against zero gives 9,093 discoveries. Screening these by estimated magnitude gives 2,667. Testing directly against a twofold threshold with glmTreat and adjusting those P values independently gives 384. Use the third result for questions about evidence beyond a specified minimum change.

**Try it.** Compare the sensitivity grid at FDR 0.01 and 0.05. Then compare the FDR and TREAT_FDR columns for S100A11. Changing the null hypothesis changes what the evidence supports. For a downstream analysis see the [STRING mapping audit](https://github.com/Mehdi-Kn/DEG_to_ProteinInteraction/tree/main/medical).

![How strong is the twofold claim?](results/figures/sensitivity.png)

[Open scalable figure](results/figures/sensitivity.svg)

## Result tables

[DEGs](results/tables/DEGs.tsv) · [all genes](results/tables/all_genes.tsv) · [heatmap z](results/tables/heatmap_z.tsv) · [leave one pair out](results/tables/leave_one_pair_out.tsv) · [libraries](results/tables/libraries.tsv) · [pca](results/tables/pca.tsv) · [sensitivity](results/tables/sensitivity.tsv) · [summary](results/tables/summary.tsv) · [top10](results/tables/top10.tsv) · [top100](results/tables/top100.tsv) · [top10 logCPM](results/tables/top10_logCPM.tsv) · [variance](results/tables/variance.tsv)

This educational reanalysis addresses a specific question using public data. It is separate from the original authors’ full analyses and is unsuitable for clinical decisions.
