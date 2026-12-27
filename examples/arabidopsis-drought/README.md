# Arabidopsis drought · Counting unique targets

## Reproduce a published result

Run these commands from the repository root using R 4.5.

```bash
cd examples/arabidopsis-drought
Rscript --vanilla scripts/example.R
Rscript --vanilla tests/example.R
```

![Counts at four time points and their union. At adjusted P below 0.01, 12,523 unique targets pass. At 0.05, 13,250 pass.](results/figures/drought.png)

**Why count each target once?** A target can pass on several days. With absolute log2 fold change at least one and adjusted P below 0.01, the 28,454 qualifying comparisons represent 12,523 distinct targets. The methods and Figure 1C cutoff reproduces the reported total. The 0.05 cutoff mentioned in the Results text yields 727 more.

**Biological interpretation.** More targets meet the threshold late in this time course. The comparisons share day 0 as a baseline, so plant age also changes with time without water. This count cannot establish which changes confer drought tolerance. The supplement was preselected and does not allow us to refit the full expression model.

[Source and reuse terms](data/README.md) · [Published estimates](data/t3.tsv) · [Result table](results/tables/drought.tsv) · [Interactive lesson](https://mehdi-kn.github.io/genomicslab/website/public/08-transcriptomics.html#explorer)
