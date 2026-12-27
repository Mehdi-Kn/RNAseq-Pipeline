# Data origin

[Xu et al. (2023), Supplementary Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10387551/) · DOI 10.3389/fpls.2023.1220928 · GSE202931 · CC BY. See the [source manifest](source.json) for URLs, retrieval date and SHA-256 fingerprints.

The [GenomicsLab extractor](https://github.com/Mehdi-Kn/genomicslab/blob/de5f8d10df63724e44eca9c96df3f6c636b3d0f1/modules/public/extract.py) retained four fields from the published workbook. Target identifiers were replaced with integers in order of first appearance. Days 6, 9, 12 and 15 are each contrasted with day 0. The remaining columns are the authors’ adjusted P values and log2 fold changes. These are selected estimates, not an expression matrix or all genes tested.

The original study used the Arabidopsis TAIR10 reference and Araport11 annotation. This exercise only counts comparisons and distinct identifiers. No raw reads were processed or models refitted. The original data retain their attribution terms.
