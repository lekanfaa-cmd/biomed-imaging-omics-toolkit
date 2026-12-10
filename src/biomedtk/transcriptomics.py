"""Bulk RNA-seq differential expression: pasilla knockdown in Drosophila S2-DRSC cells.

Data: Brooks et al. (2011) Genome Research 21:193-202, GEO GSE18508. Gene-level exon
counts as distributed with the Bioconductor `pasilla` package (7 libraries: 3 pasilla
RNAi-treated, 4 untreated; a mix of single-read and paired-end libraries).

Pipeline
--------
1. Pre-filter (row sum >= 10), DESeq2 median-of-ratios size factors.
2. Negative-binomial GLM, design ``~ type + condition`` (library type as a blocking
   covariate), Wald test treated vs untreated, BH-adjusted, Cook's outlier filtering,
   independent filtering; apeGLM-style LFC shrinkage for ranking/plots.
3. Variance-stabilising transform -> PCA (top 500 variable genes) + sample-distance
   clustering, before and after regressing out library type.
4. GO Biological Process over-representation (hypergeometric, BH) for up- and
   down-regulated genes separately, against the tested-gene universe.
5. Positive control (pasilla itself) and a redox / xenobiotic-response gene panel.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import pdist, squareform
from statsmodels.stats.multitest import multipletests

from . import pzfx, style

PASILLA_FBGN = "FBgn0261552"
REDOX_SYMBOLS = ["Sod", "Sod1", "Sod2", "Cat", "Trxr-1", "Trxr1", "Jafrac1", "Prx2540-1",
                 "GstD1", "GstD2", "GstE1", "GstS1", "cnc", "Keap1", "Gclc", "Gclm",
                 "MtnA", "Hsp70Aa", "Hsp68", "Cyp6a2", "Cyp6g1", "Trx-2", "TrxT", "Pxn"]


def load(data_dir):
    counts = pd.read_csv(os.path.join(data_dir, "raw/transcriptomics/pasilla_gene_counts.tsv"),
                         sep="\t", index_col=0)
    ann = pd.read_csv(os.path.join(data_dir, "raw/transcriptomics/pasilla_sample_annotation.csv"))
    ann["sample"] = ann["file"].str.replace("fb", "", regex=False)
    ann["type"] = ann["type"].str.replace("-read", "", regex=False).str.replace("-end", "", regex=False)
    meta = ann.set_index("sample").loc[counts.columns, ["condition", "type"]]
    genes = pd.read_csv(os.path.join(data_dir, "reference/dmel_gene_annotation.tsv.gz"),
                        sep="\t").set_index("gene_id")
    go = pd.read_csv(os.path.join(data_dir, "reference/dmel_go_bp_propagated.tsv.gz"), sep="\t")
    return counts, meta, genes, go


def run_deseq2(counts, meta):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    keep = counts.sum(axis=1) >= 10
    dds = DeseqDataSet(counts=counts.loc[keep].T, metadata=meta,
                       design="~ type + condition", quiet=True)
    dds.deseq2()
    ds = DeseqStats(dds, contrast=["condition", "treated", "untreated"], alpha=0.05, quiet=True)
    ds.summary()
    res = ds.results_df.copy()
    coeff = [c for c in dds.varm["LFC"].columns if "condition" in c][0]
    ds.lfc_shrink(coeff=coeff)
    res["log2FC_shrunk"] = ds.results_df["log2FoldChange"]
    dds.vst(use_design=False)
    vst = pd.DataFrame(dds.layers["vst_counts"], index=dds.obs_names, columns=dds.var_names).T
    norm = pd.DataFrame(dds.layers["normed_counts"], index=dds.obs_names, columns=dds.var_names).T
    sf = pd.Series(dds.obs["size_factors"].values if "size_factors" in dds.obs else dds.obsm["size_factors"], index=dds.obs_names, name="size_factor")
    return res, vst, norm, sf, int((~keep).sum())


def pca(vst, meta, n_top=500, remove=None):
    m = vst.copy()
    if remove is not None:  # regress out a nuisance factor per gene (limma removeBatchEffect logic)
        design = pd.get_dummies(meta[remove], drop_first=True).astype(float).values
        design = design - design.mean(0)
        beta, *_ = np.linalg.lstsq(design, m.T.values, rcond=None)
        m = pd.DataFrame(m.T.values - design @ beta, index=m.columns, columns=m.index).T
    top = m.var(axis=1).sort_values(ascending=False).index[:n_top]
    x = m.loc[top].T
    x = x - x.mean()
    u, s, vt = np.linalg.svd(x.values, full_matrices=False)
    var = s ** 2 / np.sum(s ** 2)
    pcs = pd.DataFrame(u * s, index=x.index, columns=[f"PC{i + 1}" for i in range(len(s))])
    return pcs.iloc[:, :3].join(meta), var[:3]


def go_enrichment(gene_set, universe, go, min_size=10, max_size=500):
    go = go[go.gene_id.isin(universe)]
    sizes = go.groupby("go_id").gene_id.nunique()
    ok = sizes[(sizes >= min_size) & (sizes <= max_size)].index
    go = go[go.go_id.isin(ok)]
    hits = go[go.gene_id.isin(gene_set)]
    k = hits.groupby("go_id").gene_id.nunique()
    terms = go.drop_duplicates("go_id").set_index("go_id")["term"]
    N, n = len(set(universe)), len(set(gene_set) & set(universe))
    rows = []
    for gid, kk in k.items():
        K = sizes[gid]
        p = stats.hypergeom.sf(kk - 1, N, K, n)
        rows.append({"go_id": gid, "term": terms[gid], "set_size": K, "overlap": kk,
                     "expected": K * n / N, "fold_enrichment": kk / (K * n / N), "p": p})
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df["padj_BH"] = multipletests(df["p"], method="fdr_bh")[1]
    return df.sort_values("p").reset_index(drop=True)


def rank_enrichment(score, go, min_size=15, max_size=500):
    """Competitive rank-based test (Wilcoxon/Mann-Whitney on the DESeq2 Wald statistic).

    Uses the whole ranked list, so it detects coordinated small shifts that a cut-off
    based over-representation test misses. Effect size = AUC-0.5 rescaled to [-1, 1].
    """
    go = go[go.gene_id.isin(score.index)]
    sizes = go.groupby("go_id").gene_id.nunique()
    keep = sizes[(sizes >= min_size) & (sizes <= max_size)].index
    go = go[go.go_id.isin(keep)]
    ranks = score.rank()
    n = len(score)
    terms = go.drop_duplicates("go_id").set_index("go_id")["term"]
    rows = []
    for gid, members in go.groupby("go_id").gene_id:
        m = members.unique()
        k = len(m)
        r_in = ranks.loc[m].sum()
        u = r_in - k * (k + 1) / 2
        auc = u / (k * (n - k))
        mu, sd = k * (n - k) / 2, np.sqrt(k * (n - k) * (n + 1) / 12)
        z = (u - mu) / sd
        rows.append({"go_id": gid, "term": terms[gid], "set_size": k,
                     "mean_wald_stat": score.loc[m].mean(), "effect": 2 * auc - 1,
                     "direction": "up" if z > 0 else "down", "z": z, "p": 2 * stats.norm.sf(abs(z))})
    df = pd.DataFrame(rows)
    df["padj_BH"] = multipletests(df["p"], method="fdr_bh")[1]
    return df.sort_values("p").reset_index(drop=True)


def figures(res, pcs, var, pcs_corr, var_corr, vst, meta, norm, outdir):
    import matplotlib.pyplot as plt

    style.apply()
    colour = {"untreated": style.BLUE, "treated": style.ORANGE}
    marker = {"single": "o", "paired": "s"}

    # PCA before/after library-type correction
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.4))
    for ax, p, v, ttl in [(axes[0], pcs, var, "VST, top 500 variable genes"),
                          (axes[1], pcs_corr, var_corr, "After regressing out library type")]:
        for s, r in p.iterrows():
            ax.scatter(r.PC1, r.PC2, s=60, c=colour[r.condition], marker=marker[r.type],
                       edgecolor="white", linewidth=1.5, zorder=3)
            ax.annotate(s, (r.PC1, r.PC2), xytext=(5, 4), textcoords="offset points",
                        fontsize=7, color=style.INK2)
        ax.set_xlabel(f"PC1 ({v[0]:.0%} variance)")
        ax.set_ylabel(f"PC2 ({v[1]:.0%} variance)")
        ax.set_title(ttl)
    from matplotlib.lines import Line2D
    h = [Line2D([], [], ls="", marker="o", color=colour[c], label=c) for c in colour] + \
        [Line2D([], [], ls="", marker=marker[t], color=style.INK2, label=f"{t}-end/read") for t in marker]
    axes[1].legend(handles=h, loc="best", fontsize=7)
    style.save(fig, os.path.join(outdir, "rnaseq_pca.png"))

    # Sample distance heatmap
    d = squareform(pdist(vst.T.values))
    order = leaves_list(linkage(vst.T.values, "average"))
    lab = [f"{s} ({meta.loc[s, 'type'][0].upper()})" for s in vst.columns[order]]
    fig, ax = plt.subplots(figsize=(4.6, 4))
    im = ax.imshow(d[np.ix_(order, order)], cmap="Blues_r")
    ax.set_xticks(range(len(lab)), lab, rotation=90, fontsize=7)
    ax.set_yticks(range(len(lab)), lab, fontsize=7)
    ax.grid(False)
    fig.colorbar(im, ax=ax, label="Euclidean distance (VST)")
    ax.set_title("Sample-to-sample distances")
    style.save(fig, os.path.join(outdir, "rnaseq_sample_distances.png"))

    # Volcano
    r = res.dropna(subset=["padj"])
    sig = (r.padj < 0.05) & (r.log2FoldChange.abs() >= 1)
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.scatter(r.log2FoldChange[~sig], -np.log10(r.padj[~sig]), s=4, c=style.GREY, lw=0, rasterized=True)
    up = sig & (r.log2FoldChange > 0)
    dn = sig & (r.log2FoldChange < 0)
    ax.scatter(r.log2FoldChange[up], -np.log10(r.padj[up]), s=8, c=style.ORANGE, lw=0, label=f"Up ({up.sum()})")
    ax.scatter(r.log2FoldChange[dn], -np.log10(r.padj[dn]), s=8, c=style.BLUE, lw=0, label=f"Down ({dn.sum()})")
    for gid in r[sig].nsmallest(8, "padj").index:
        ax.annotate(r.loc[gid, "symbol"], (r.loc[gid, "log2FoldChange"], -np.log10(r.loc[gid, "padj"])),
                    fontsize=7, xytext=(3, 2), textcoords="offset points", color=style.INK)
    ax.axhline(-np.log10(0.05), color=style.INK2, lw=0.8, ls="--")
    for v in (-1, 1):
        ax.axvline(v, color=style.INK2, lw=0.8, ls="--")
    ax.set_xlabel("log2 fold change (pasilla RNAi / untreated)")
    ax.set_ylabel("-log10 adjusted P")
    ax.set_title("Differential expression, padj < 0.05 and |log2FC| >= 1")
    ax.legend(loc="center left", fontsize=7)
    style.save(fig, os.path.join(outdir, "rnaseq_volcano.png"))

    # MA plot with shrunken LFC
    fig, ax = plt.subplots(figsize=(5, 3.4))
    s2 = res.padj < 0.05
    ax.scatter(np.log10(res.baseMean[~s2] + 1), res.log2FC_shrunk[~s2], s=3, c=style.GREY, lw=0, rasterized=True)
    ax.scatter(np.log10(res.baseMean[s2] + 1), res.log2FC_shrunk[s2], s=5, c=style.BLUE, lw=0,
               label="padj < 0.05", rasterized=True)
    ax.axhline(0, color=style.INK2, lw=0.8)
    ax.set_xlabel("log10 mean normalised count")
    ax.set_ylabel("shrunken log2 fold change")
    ax.set_title("MA plot (LFC shrinkage)")
    ax.legend(fontsize=7)
    style.save(fig, os.path.join(outdir, "rnaseq_ma_plot.png"))

    # Heatmap of top 40 DE genes (row z-scores)
    top = r.nsmallest(40, "padj").index
    z = vst.loc[top]
    z = z.sub(z.mean(1), axis=0).div(z.std(1), axis=0)
    zo = z.iloc[leaves_list(linkage(z.values, "average"))]
    cols = meta.sort_values("condition", ascending=False).index
    fig, ax = plt.subplots(figsize=(4.2, 7))
    im = ax.imshow(zo[cols].values, cmap="RdBu_r", vmin=-2, vmax=2, aspect="auto")
    ax.set_xticks(range(len(cols)), cols, rotation=90, fontsize=7)
    ax.set_yticks(range(len(zo)), res.loc[zo.index, "symbol"], fontsize=6)
    ax.grid(False)
    fig.colorbar(im, ax=ax, label="row z-score (VST)", shrink=0.5)
    ax.set_title("Top 40 DE genes")
    style.save(fig, os.path.join(outdir, "rnaseq_top40_heatmap.png"))


def go_figure(up, down, outdir):
    import matplotlib.pyplot as plt

    style.apply()
    fig, axes = plt.subplots(2, 1, figsize=(6.5, 6))
    for ax, df, c, ttl in [(axes[0], up, style.ORANGE, "Up-regulated after pasilla RNAi"),
                           (axes[1], down, style.BLUE, "Down-regulated after pasilla RNAi")]:
        d = df.head(10).iloc[::-1]
        if d.empty:
            ax.set_axis_off()
            continue
        ax.barh(range(len(d)), -np.log10(d.padj_BH), color=c, height=0.6)
        ax.set_yticks(range(len(d)), [t[:55] for t in d.term], fontsize=7)
        for i, (fe, ov) in enumerate(zip(d.fold_enrichment, d.overlap)):
            ax.text(0.05, i, f"{fe:.1f}x, n={ov}", va="center", fontsize=6, color="white")
        ax.set_xlabel("-log10 BH-adjusted P")
        ax.set_title(f"GO Biological Process: {ttl}")
    fig.tight_layout()
    style.save(fig, os.path.join(outdir, "rnaseq_go_enrichment.png"))


def run(data_dir, out_tables, out_figs, out_prism):
    counts, meta, genes, go = load(data_dir)
    res, vst, norm, sf, n_removed = run_deseq2(counts, meta)
    res = res.join(genes[["symbol", "gene_name"]], how="left")
    res["symbol"] = res["symbol"].fillna(pd.Series(res.index, index=res.index))
    pcs, var = pca(vst, meta)
    pcs_c, var_c = pca(vst, meta, remove="type")
    figures(res, pcs, var, pcs_c, var_c, vst, meta, norm, out_figs)

    tested = res.dropna(subset=["padj"])
    sig = tested[(tested.padj < 0.05) & (tested.log2FoldChange.abs() >= 1)]
    universe = list(tested.index)
    de = tested[tested.padj < 0.05]
    up = go_enrichment(list(de[de.log2FoldChange > 0].index), universe, go)
    down = go_enrichment(list(de[de.log2FoldChange < 0].index), universe, go)
    ranked = rank_enrichment(tested["stat"], go)
    ranked.to_csv(os.path.join(out_tables, "go_bp_rank_based_wald_stat.csv"), index=False)
    go_figure(up[up.padj_BH < 0.05] if not up.empty else up,
              down[down.padj_BH < 0.05] if not down.empty else down, out_figs)

    res.sort_values("padj").to_csv(os.path.join(out_tables, "deseq2_results_treated_vs_untreated.csv"))
    sig.sort_values("padj").to_csv(os.path.join(out_tables, "deseq2_significant_padj0.05_lfc1.csv"))
    up.to_csv(os.path.join(out_tables, "go_bp_enrichment_up.csv"), index=False)
    down.to_csv(os.path.join(out_tables, "go_bp_enrichment_down.csv"), index=False)
    norm.to_csv(os.path.join(out_tables, "normalised_counts.csv.gz"))
    pd.concat([sf, meta], axis=1).to_csv(os.path.join(out_tables, "sample_size_factors.csv"))

    # Redox / xenobiotic panel (links to Drosophila toxicology work)
    sym2id = {s: g for g, s in genes["symbol"].items()}
    panel_ids = [sym2id[s] for s in REDOX_SYMBOLS if s in sym2id and sym2id[s] in res.index]
    panel = res.loc[panel_ids, ["symbol", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj"]]
    panel.to_csv(os.path.join(out_tables, "redox_gene_panel.csv"))

    # ---- Prism export -------------------------------------------------------------
    untr = [s for s in meta.index if meta.loc[s, "condition"] == "untreated"]
    trt = [s for s in meta.index if meta.loc[s, "condition"] == "treated"]
    proj = pzfx.Project(
        "Pasilla RNAi RNA-seq (Drosophila S2 cells) - DESeq2 outputs",
        notes=("Data: Brooks et al. 2011 Genome Res (GEO GSE18508), Bioconductor pasilla counts.\n"
               "Values are DESeq2 median-of-ratios normalised counts.\n"
               "Analyses to add in Prism: see prism/PRISM_ANALYSIS_GUIDE.md section 1."))

    def grouped(ids, title):
        rows = list(res.loc[ids, "symbol"])
        mk = lambda samples: [[norm.loc[g, s] for g in ids] for s in samples]  # noqa: E731
        reps = max(len(untr), len(trt))
        u = mk(untr) + [[None] * len(ids)] * (reps - len(untr))
        t = mk(trt) + [[None] * len(ids)] * (reps - len(trt))
        return pzfx.Table(title, "grouped", {"Untreated": u, "Pasilla RNAi": t},
                          row_titles=rows, replicates=reps, decimals=1)

    top12 = list(sig.nsmallest(12, "padj").index)
    if PASILLA_FBGN in res.index and PASILLA_FBGN not in top12:
        top12 = [PASILLA_FBGN] + top12[:11]
    proj.add(grouped(top12, "Top DE genes - normalised counts"))
    proj.add(grouped(panel_ids, "Redox and xenobiotic gene panel"))
    proj.add(pzfx.Table("PCA scores (VST)", "xy", {"PC2": list(pcs.PC2)}, x=list(pcs.PC1),
                        x_title="PC1", row_titles=[f"{s} {meta.loc[s, 'condition']}" for s in pcs.index]))
    vol = tested.copy()
    vol["nl10"] = -np.log10(vol.padj.clip(lower=1e-300))
    proj.add(pzfx.Table("Volcano data", "xy",
                        {"-log10 padj": list(vol.nl10)}, x=list(vol.log2FoldChange),
                        x_title="log2 fold change", row_titles=list(vol.symbol), decimals=4))
    lib = pd.concat([sf, meta], axis=1)
    proj.add(pzfx.Table("Size factors by condition", "column",
                        {c: list(lib.loc[lib.condition == c, "size_factor"]) for c in ["untreated", "treated"]}))
    pzfx.write(proj, os.path.join(out_prism, "01_rnaseq_pasilla_deseq2.pzfx"))

    summary = {
        "genes_in_matrix": int(counts.shape[0]), "genes_removed_lowcount": n_removed,
        "genes_tested_padj_notNA": int(len(tested)),
        "DE_padj0.05": int((tested.padj < 0.05).sum()),
        "DE_padj0.05_lfc1_up": int((sig.log2FoldChange > 0).sum()),
        "DE_padj0.05_lfc1_down": int((sig.log2FoldChange < 0).sum()),
        "pasilla_log2FC": float(res.loc[PASILLA_FBGN, "log2FoldChange"]),
        "pasilla_padj": float(res.loc[PASILLA_FBGN, "padj"]),
        "PC1_var": float(var[0]), "PC2_var": float(var[1]),
        "GO_up_terms_padj0.05": int((up.padj_BH < 0.05).sum()) if not up.empty else 0,
        "GO_down_terms_padj0.05": int((down.padj_BH < 0.05).sum()) if not down.empty else 0,
        "GO_rank_based_terms_padj0.05": int((ranked.padj_BH < 0.05).sum()),
    }
    return summary, up, down, panel
