# Colorectal cancer results

[Study design and analysis](../README.md) · [All tables](tables/) · [All plots](figures/)

| Question | Figure | Underlying data |
|---|---|---|
| Which samples stand out? | [PCA](figures/pca.png) | [Coordinates](tables/pca.tsv) · [Library sizes](tables/libraries.tsv) |
| Which genes change? | [Volcano](figures/volcano.png) | [All tested genes](tables/all_genes.tsv) · [DEGs](tables/DEGs.tsv) |
| How do the ten leading genes vary? | [Heatmap](figures/top10_heatmap.png) | [Ranking](tables/top10.tsv) · [Row scores](tables/heatmap_z.tsv) |
| Do individual pairs agree? | [Paired changes](figures/paired_changes.png) | [Expression values](tables/top10_logCPM.tsv) |
| Does one patient drive the estimate? | [Influence](figures/influence.png) | [All refits](tables/leave_one_pair_out.tsv) |
| What changes with the threshold? | [Sensitivity](figures/sensitivity.png) | [Filter grid](tables/sensitivity.tsv) · [Model summary](tables/summary.tsv) |

Each plot has an SVG version in the figures directory. The [top 100 genes](tables/top100.tsv) provide the input for the [protein association example](https://github.com/Mehdi-Kn/DEG_to_ProteinInteraction/tree/main/medical).
