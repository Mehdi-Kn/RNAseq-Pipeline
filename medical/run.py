"""Regenerate figures and validate the paired edgeR estimates."""

from charts import (
    DATA,
    TABLE,
    figure,
    finish,
    read,
    save,
    verify,
    INK,
    TEAL,
    RUST,
    BLUE,
    GRAY,
    DIV,
    np,
    pd,
)
from matplotlib.lines import Line2D
from scipy.stats import false_discovery_control

source = "GSE50760   /   NCBI GRCh38.p13 counts   •   18 matched tissue pairs   •   GenomicsLab reanalysis"


def run():
    verify()
    a = read(TABLE / "all_genes.tsv")
    hits = read(TABLE / "DEGs.tsv")
    top = read(TABLE / "top10.tsv")
    pca = read(TABLE / "pca.tsv")
    var = read(TABLE / "variance.tsv").percent
    qc = read(TABLE / "libraries.tsv")
    assert len(a) == 19174 and a.GeneID.is_unique and np.isfinite(a.logFC).all()
    assert np.allclose(a.FDR, false_discovery_control(a.PValue), rtol=1e-6, atol=1e-13)
    expected = a.loc[(a.FDR < 0.05) & (a.logFC.abs() >= 1)].sort_values(
        ["FDR", "PValue", "GeneID"]
    )
    assert hits.GeneID.tolist() == expected.GeneID.tolist()
    assert top.GeneID.tolist() == hits.head(10).GeneID.tolist()
    assert (len(hits), (hits.logFC > 0).sum(), (a.TREAT_FDR < 0.05).sum()) == (
        2667,
        850,
        384,
    )
    assert sorted(qc.groupby(["pair", "tissue"]).size()) == [1] * 36
    assert qc.accession.tolist() == pca.accession.tolist()
    assert np.isclose(np.log(qc.tmm).sum(), 0, atol=1e-6)
    fig = figure(
        "Colorectal cancer  /  paired differential expression",
        "Primary tumor relative to matched colon   •   dashed lines mark BH FDR 0.05 and a twofold change",
        11,
        7,
    )
    ax = fig.add_axes([0.1, 0.16, 0.65, 0.67])
    y = -np.log10(np.maximum(a.FDR, 1e-300))
    for label, c, sz in [("Other", GRAY, 7), ("Lower", BLUE, 12), ("Higher", RUST, 12)]:
        ix = a.status == label
        ax.scatter(
            a.logFC[ix],
            y[ix],
            s=sz,
            c=c,
            alpha=0.28 if label == "Other" else 0.68,
            linewidths=0,
            rasterized=True,
        )
    for x in (-1, 1):
        ax.axvline(x, color=INK, lw=0.8, ls="--")
    ax.axhline(-np.log10(0.05), color=INK, lw=0.8, ls="--")
    ax.set(
        xlabel="log₂ fold change  ·  tumor / normal",
        ylabel="−log₁₀ adjusted P",
        ylim=(-0.12, max(y) + 0.6),
    )
    for j, r in enumerate(top.itertuples()):
        ax.scatter(
            r.logFC, -np.log10(r.FDR), s=42, facecolors="none", edgecolors=INK, zorder=4
        )
        fig.text(
            0.78,
            0.67 - j * 0.043,
            f"{j+1:02}   {r.symbol}",
            color=RUST if r.logFC > 0 else BLUE,
            weight="bold",
        )
        fig.text(0.95, 0.67 - j * 0.043, f"{r.logFC:+.2f}", ha="right")
    fig.text(0.78, 0.75, "Top 10 by FDR", weight="bold", fontsize=12)
    fig.text(0.95, 0.71, "log₂ FC", ha="right", fontsize=9)
    ax.legend(
        handles=[
            Line2D([], [], marker="o", ls="", color=c, label=s)
            for s, c in [
                ("1,817 lower", BLUE),
                ("850 higher", RUST),
                ("Other tested genes", GRAY),
            ]
        ],
        loc="upper right",
        frameon=False,
    )
    finish(fig, "volcano", source)
    expr = read(TABLE / "top10_logCPM.tsv")
    assert expr.GeneID.tolist() == top.GeneID.tolist()
    ordered = qc.sort_values(["tissue", "pair"])
    m = expr[ordered.accession].to_numpy()
    delta = m[:, 18:] - m[:, :18]
    assert np.array_equal(
        (np.sign(delta) == np.sign(top.logFC.to_numpy()[:, None])).sum(axis=1),
        top.concordant_pairs,
    )
    z = (m - m.mean(axis=1, keepdims=True)) / m.std(axis=1, ddof=1, keepdims=True)
    save(
        pd.DataFrame(z, index=top.symbol, columns=ordered.accession)
        .rename_axis("symbol")
        .reset_index(),
        "heatmap_z",
    )
    fig = figure(
        "The ten highest-ranked DEGs across all 18 pairs",
        "Each row is standardized separately from TMM log₂ CPM. Matching numbers identify paired specimens.",
        12,
        6.1,
    )
    ax = fig.add_axes([0.13, 0.24, 0.82, 0.51])
    im = ax.imshow(z, cmap=DIV, vmin=-2.5, vmax=2.5, aspect="auto")
    ax.set_yticks(range(10), top.symbol)
    ax.set_xticks(range(36), [s[1:] for s in ordered.pair], fontsize=8)
    ax.axvline(17.5, color="white", lw=4)
    for x, t, c in [
        (0.25, "Matched normal colon", BLUE),
        (0.75, "Primary tumor", RUST),
    ]:
        ax.text(x, 1.05, t, transform=ax.transAxes, ha="center", color=c, weight="bold")
    fig.colorbar(
        im,
        cax=fig.add_axes([0.4, 0.12, 0.28, 0.024]),
        orientation="horizontal",
        ticks=[-2, 0, 2],
        extend="both",
    )
    fig.text(0.33, 0.12, "Row Z", fontsize=9)
    finish(fig, "top10_heatmap", source)
    fig = figure(
        "Do the paired tissues separate across the transcriptome?",
        "PCA uses all 19,174 filtered genes before differential testing. Lines link samples from the same person.",
        10,
        6.6,
    )
    ax = fig.add_axes([0.11, 0.17, 0.82, 0.64])
    for _, g in pca.groupby("pair"):
        ax.plot(g.PC1, g.PC2, color="#c2cdd5", lw=1, zorder=1)
    for tissue, color, marker in [("Normal", BLUE, "o"), ("Tumor", RUST, "s")]:
        g = pca[pca.tissue == tissue]
        ax.scatter(
            g.PC1,
            g.PC2,
            color=color,
            s=48,
            marker=marker,
            edgecolors="white",
            label=tissue,
            zorder=3,
        )
    ax.set(xlabel=f"PC1 ({var[0]:.1f}%)", ylabel=f"PC2 ({var[1]:.1f}%)")
    ax.legend(frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1))
    finish(fig, "pca", source)
    fig = figure(
        "How consistent is the direction within patients?",
        "Each point is one within-pair difference in log₂ CPM. Black ticks mark medians, not model coefficients.",
        10,
        6.5,
    )
    ax = fig.add_axes([0.15, 0.15, 0.72, 0.66])
    ax.axvline(0, ls="--", lw=1, color=GRAY)
    for i, row in enumerate(delta):
        ax.scatter(
            row,
            i + np.linspace(-0.22, 0.22, 18),
            s=19,
            c=np.where(row > 0, RUST, BLUE),
            alpha=0.78,
        )
        ax.plot(np.median(row), i, "|", color=INK, markersize=18, mew=2)
        ax.text(
            1.04,
            i,
            f"{top.concordant_pairs[i]} / 18",
            transform=ax.get_yaxis_transform(),
            va="center",
        )
    ax.text(1.04, 1.03, "Agree", transform=ax.transAxes, weight="bold")
    ax.set_yticks(range(10), top.symbol)
    ax.invert_yaxis()
    ax.set_xlabel("Tumor minus normal  ·  log₂ CPM")
    finish(fig, "paired_changes", source)
    results = []
    for fdr in (0.01, 0.05, 0.10):
        for fc in (0, 1, 1.5, 2):
            sel = a[(a.FDR < fdr) & (a.logFC.abs() >= fc)]
            results.append([fdr, fc, len(sel), sum(sel.logFC > 0), sum(sel.logFC < 0)])
    save(
        pd.DataFrame(
            results, columns=["FDR_below", "min_abs_logFC", "genes", "higher", "lower"]
        ),
        "sensitivity",
    )
    fig = figure(
        "How many genes pass each reporting rule?",
        "Bars count genes passing the estimated effect-size filter. The formal twofold test is shown separately.",
        10,
        5.5,
    )
    ax = fig.add_axes([0.24, 0.16, 0.69, 0.6])
    values = [sum(a.FDR < 0.05), len(hits), sum(a.TREAT_FDR < 0.05)]
    bars = ax.barh(
        ["FDR only", "FDR + |log₂ FC| ≥ 1", "TREAT, twofold null"],
        values,
        color=[GRAY, TEAL, INK],
    )
    ax.bar_label(bars, labels=[f"{v:,}" for v in values], padding=6)
    ax.set_xlim(0, max(values) * 1.14)
    ax.invert_yaxis()
    ax.set_xlabel("Number of genes at BH FDR < 0.05")
    finish(fig, "sensitivity", source)

    loo = read(TABLE / "leave_one_pair_out.tsv")
    assert len(loo) == 180 and not loo.duplicated(["omitted", "symbol"]).any()
    assert loo.same_direction.all()
    fig = figure(
        "Does one patient determine the sign?",
        "Each dot is a refit after removing one matched pair. Diamonds show all 18 pairs.",
        10,
        6.4,
    )
    ax = fig.add_axes([0.17, 0.15, 0.76, 0.66])
    ax.axvline(0, color=GRAY, ls="--")
    for i, r in enumerate(top.itertuples()):
        x = loo[loo.symbol == r.symbol]
        assert len(x) == 18 and (np.sign(x.logFC) == np.sign(r.logFC)).all()
        ax.scatter(
            x.logFC,
            i + np.linspace(-0.23, 0.23, len(x)),
            s=18,
            color=RUST if r.logFC > 0 else BLUE,
            alpha=0.65,
        )
        ax.scatter(r.logFC, i, s=50, color=INK, marker="D")
    ax.set_yticks(range(10), top.symbol)
    ax.invert_yaxis()
    ax.set_xlabel("Estimated log₂ fold change  ·  tumor / normal")
    finish(fig, "influence", source)


if __name__ == "__main__":
    run()
