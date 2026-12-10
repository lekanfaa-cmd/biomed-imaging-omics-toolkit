#!/usr/bin/env python3
"""Run the full reproducible pipeline.

    python scripts/run_pipeline.py            # everything
    python scripts/run_pipeline.py --only imaging

Writes results/tables/*.csv, results/figures/*.png, prism/*.pzfx and
results/run_summary.json. The Fiji macros in fiji/macros/ implement the same image
analyses inside Fiji; scripts/compare_fiji_python.py checks the two agree.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import warnings

import numpy as np
import pandas as pd
import skimage.io as skio
import tifffile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
warnings.filterwarnings("ignore")

from biomedtk import fundus, ihc, nuclei, pzfx, segmentation_qc, stats, style  # noqa: E402
from biomedtk import transcriptomics  # noqa: E402

DATA = os.path.join(ROOT, "data")
TAB = os.path.join(ROOT, "results", "tables")
FIG = os.path.join(ROOT, "results", "figures")
PRISM = os.path.join(ROOT, "prism")
for d in (TAB, FIG, PRISM):
    os.makedirs(d, exist_ok=True)

import matplotlib.pyplot as plt  # noqa: E402
from skimage import segmentation  # noqa: E402

style.apply()
EXPECTED = []  # rows for prism_expected_results.csv


def expect(analysis, table, quantity, value, note=""):
    EXPECTED.append({"prism_file": analysis, "data_table": table, "quantity": quantity,
                     "value": value, "note": note})


# --------------------------------------------------------------------------------------
def run_rnaseq():
    s, up, down, panel = transcriptomics.run(DATA, TAB, FIG, PRISM)
    f = "01_rnaseq_pasilla_deseq2.pzfx"
    expect(f, "-", "DESeq2 genes padj<0.05 (reference, computed in Python)", s["DE_padj0.05"])
    expect(f, "-", "pasilla (ps) log2FC, positive control", round(s["pasilla_log2FC"], 3))
    # Prism 'Multiple t tests' on the grouped table: Welch per gene, Holm-Sidak
    norm = pd.read_csv(os.path.join(TAB, "normalised_counts.csv.gz"), index_col=0)
    meta = pd.read_csv(os.path.join(TAB, "sample_size_factors.csv"), index_col=0)
    res = pd.read_csv(os.path.join(TAB, "deseq2_results_treated_vs_untreated.csv"), index_col=0)
    tbl = pzfx.read(os.path.join(PRISM, f))["Top DE genes - normalised counts"]
    genes = tbl["columns"]["_row_titles"]
    sym2id = {r.symbol: g for g, r in res.iterrows()}
    long = norm.loc[[sym2id[g] for g in genes]].T.join(meta.condition)
    long.columns = genes + ["condition"]
    mt = stats.multiple_t_holm_sidak(long, "condition", genes, "treated", "untreated")
    mt.to_csv(os.path.join(TAB, "prism_check_multiple_t_tests_topDE.csv"), index=False)
    for _, r in mt.iterrows():
        expect(f, "Top DE genes - normalised counts", f"Welch t, {r.variable}: P (Holm-Sidak adj.)",
               f"{r.p_holm_sidak:.3g}", "Analyze > Multiple t tests, unpaired Welch, Holm-Sidak")
    return s


# --------------------------------------------------------------------------------------
def overlay_tp_fp_fn(img, gt, pred, path, title):
    iou = segmentation_qc.iou_matrix(gt, pred)
    from scipy.optimize import linear_sum_assignment
    r, c = linear_sum_assignment(-iou)
    ok = iou[r, c] >= 0.5
    gt_ids, pr_ids = np.unique(gt)[1:], np.unique(pred)[1:]
    tp_pred = set(pr_ids[c[ok]])
    tp_gt = set(gt_ids[r[ok]])
    fn = np.isin(gt, [g for g in gt_ids if g not in tp_gt])
    fp = np.isin(pred, [p for p in pr_ids if p not in tp_pred])
    tp = np.isin(pred, list(tp_pred))
    fig, ax = plt.subplots(1, 2, figsize=(8.4, 4.4))
    v = np.clip(img / np.percentile(img, 99.5), 0, 1)
    ax[0].imshow(v, cmap="gray")
    ax[0].set_title("Input (StarDist DSB-style nuclei)")
    rgb = np.dstack([v, v, v]) * 0.55
    for m, col in [(tp, (0.15, 0.49, 0.88)), (fp, (0.96, 0.45, 0.19)), (fn, (0.0, 0.72, 0.58))]:
        b = segmentation.find_boundaries(np.where(m, (pred if m is not fn else gt), 0), mode="inner")
        rgb[b] = col
    ax[1].imshow(rgb)
    ax[1].set_title(title)
    from matplotlib.patches import Patch
    ax[1].legend(handles=[Patch(color=(0.15, 0.49, 0.88), label=f"TP ({len(tp_pred)})"),
                          Patch(color=(0.96, 0.45, 0.19), label=f"FP ({len(pr_ids) - len(tp_pred)})"),
                          Patch(color=(0.0, 0.72, 0.58), label=f"FN ({len(gt_ids) - len(tp_gt)})")],
                 loc="lower right", fontsize=7, framealpha=0.9, frameon=True)
    for a in ax:
        a.axis("off")
    style.save(fig, path)


def run_nuclei():
    out = {}
    img = tifffile.imread(os.path.join(DATA, "raw/microscopy/stardist_nuclei_img2d.tif"))
    gt = tifffile.imread(os.path.join(DATA, "raw/microscopy/stardist_nuclei_mask2d_groundtruth.tif"))
    from skimage import filters as F
    methods = {"Otsu": F.threshold_otsu, "Li": F.threshold_li, "Triangle": F.threshold_triangle,
               "Mean": F.threshold_mean}
    sweep_rows, best = [], None
    for name, fn in methods.items():
        lab = segment_with(img, fn)
        sw = segmentation_qc.sweep(gt, lab)
        sw["method"] = name
        sw["pixel_dice"] = segmentation_qc.pixel_dice(gt, lab)
        sweep_rows.append(sw)
        f1 = sw.loc[sw.thresh == 0.5, "f1"].item()
        if best is None or f1 > best[1]:
            best = (name, f1, lab)
        if name == "Li":
            tifffile.imwrite(os.path.join(ROOT, "results", "python_stardist_countmask.tif"),
                             lab.astype(np.uint16), compression="zlib")
            overlay_tp_fp_fn(img, gt, lab, os.path.join(FIG, "nuclei_validation_overlay.png"),
                             "Classical pipeline (Li) vs ground truth, IoU >= 0.5")
    sweep = pd.concat(sweep_rows)
    sweep.to_csv(os.path.join(TAB, "nuclei_segmentation_benchmark.csv"), index=False)
    fig, ax = plt.subplots(figsize=(5, 3.4))
    for (name, d), c in zip(sweep.groupby("method", sort=False), style.SERIES):
        ax.plot(d.thresh, d.f1, marker="o", ms=5, color=c, label=f"{name} (Dice {d.pixel_dice.iloc[0]:.2f})")
    ax.set_xlabel("IoU matching threshold")
    ax.set_ylabel("Object F1")
    ax.set_ylim(0, 1)
    ax.set_title("Nuclear segmentation accuracy vs ground truth (n=125)")
    ax.legend(fontsize=7)
    style.save(fig, os.path.join(FIG, "nuclei_benchmark_f1_vs_iou.png"))
    li = sweep[(sweep.method == "Li") & (sweep.thresh == 0.5)].iloc[0]
    out["benchmark_best_method"] = best[0]
    out["Li_F1_at_IoU0.5"] = round(li.f1, 3)
    out["Li_mean_matched_IoU"] = round(li.mean_matched_iou, 3)

    # ---- HeLa fields (EBImage): morphometry + DNA content + N:C ratio ----------------
    nuc_stack = tifffile.imread(os.path.join(DATA, "raw/microscopy/nuclei.tif"))
    cell_stack = tifffile.imread(os.path.join(DATA, "raw/microscopy/cells.tif"))
    allm, allnc = [], []
    fig, axes = plt.subplots(2, 4, figsize=(12, 6.2))
    for i in range(nuc_stack.shape[0]):
        lab = segment_with(nuc_stack[i], F.threshold_li, exclude_edges=True)
        m = nuclei.morphometry(lab, nuc_stack[i])
        m["field"] = f"Field {i + 1}"
        allm.append(m)
        lab_all = segment_with(nuc_stack[i], F.threshold_li, exclude_edges=False)
        cells = nuclei.cell_territories(lab_all, cell_stack[i])
        cells_in = segmentation.clear_border(cells)
        nc = nuclei.nc_ratio(lab_all, cells_in)
        nc["field"] = f"Field {i + 1}"
        allnc.append(nc)
        rgb = np.dstack([cell_stack[i] / 255, np.zeros_like(cell_stack[i], float), nuc_stack[i] / 255]) * 0.9
        axes[0, i].imshow(rgb)
        axes[0, i].set_title(f"Field {i + 1}: DAPI (blue) + tubulin (red)", fontsize=8)
        ov = np.dstack([nuc_stack[i] / 255] * 3) * 0.6
        ov[segmentation.find_boundaries(lab, mode="inner")] = (0.0, 0.72, 0.58)
        ov[segmentation.find_boundaries(cells_in, mode="inner")] = (0.96, 0.45, 0.19)
        axes[1, i].imshow(ov)
        axes[1, i].set_title(f"{len(m)} nuclei, {len(nc)} whole cells", fontsize=8)
    for a in axes.ravel():
        a.axis("off")
    style.save(fig, os.path.join(FIG, "hela_fields_segmentation.png"))
    morph = pd.concat(allm, ignore_index=True)
    ncdf = pd.concat(allnc, ignore_index=True)
    morph.to_csv(os.path.join(TAB, "hela_nuclear_morphometry.csv"), index=False)
    ncdf.to_csv(os.path.join(TAB, "hela_nc_ratio_per_cell.csv"), index=False)

    # DNA-content histogram (integrated DAPI) -> G1 / G2-M proportions by 2-component GMM
    from sklearn.mixture import GaussianMixture
    x = np.log2(morph.integrated_density.values).reshape(-1, 1)
    gmm = GaussianMixture(2, random_state=0).fit(x)
    order = np.argsort(gmm.means_.ravel())
    lab_g = np.array(["G1-like", "G2/M-like"])[np.argsort(order)][gmm.predict(x)]
    morph["dna_content_class"] = lab_g
    mu = 2 ** gmm.means_.ravel()[order]
    fig, ax = plt.subplots(figsize=(5, 3.2))
    ax.hist(x.ravel(), bins=30, color=style.BLUE, edgecolor="white", linewidth=0.8)
    for m_, c in zip(np.log2(mu), (style.ORANGE, style.AQUA)):
        ax.axvline(m_, color=c, ls="--", lw=1.5)
    ax.set_xlabel("log2 integrated DAPI intensity (DNA content proxy)")
    ax.set_ylabel("Nuclei")
    ax.set_title(f"DNA content, n={len(morph)}; GMM means ratio {mu[1] / mu[0]:.2f}")
    style.save(fig, os.path.join(FIG, "hela_dna_content_histogram.png"))
    out["hela_nuclei"] = int(len(morph))
    out["hela_whole_cells"] = int(len(ncdf))
    out["gmm_G2_over_G1_intensity_ratio"] = round(float(mu[1] / mu[0]), 2)
    out["pct_G2M_like"] = round(100 * float((lab_g == "G2/M-like").mean()), 1)

    # Stats (mirrors Prism)
    groups = {f: g.area.values for f, g in morph.groupby("field")}
    desc = stats.describe(groups)
    an, tk = stats.one_way_anova_tukey(groups)
    kw, dunn = stats.kruskal_dunn(groups)
    desc.to_csv(os.path.join(TAB, "prism_check_nuclear_area_descriptives.csv"), index=False)
    tk.to_csv(os.path.join(TAB, "prism_check_nuclear_area_tukey.csv"), index=False)
    dunn.to_csv(os.path.join(TAB, "prism_check_nuclear_area_dunn.csv"), index=False)
    f = "02_nuclear_morphometry_hela.pzfx"
    expect(f, "Nuclear area by field", "One-way ANOVA F", round(an["F"], 3), f"DFn={an['df_between']}, DFd={an['df_within']}")
    expect(f, "Nuclear area by field", "One-way ANOVA P", f"{an['p']:.3g}")
    expect(f, "Nuclear area by field", "Brown-Forsythe P", f"{an['brown_forsythe_p']:.3g}")
    expect(f, "Nuclear area by field", "Kruskal-Wallis H", round(kw["H"], 3))
    expect(f, "Nuclear area by field", "Kruskal-Wallis P", f"{kw['p']:.3g}")
    for _, r in desc.iterrows():
        expect(f, "Nuclear area by field", f"{r.group}: mean +/- SD (n)", f"{r['mean']:.1f} +/- {r.sd:.1f} ({r.n})")
    nc_groups = {fl: g.nc_ratio.values for fl, g in ncdf.groupby("field")}
    kw2, _ = stats.kruskal_dunn(nc_groups)
    expect(f, "N:C ratio by field", "Kruskal-Wallis P", f"{kw2['p']:.3g}")
    cor = stats.correlation(morph.area, morph.integrated_density)
    expect(f, "Area vs DNA content (XY)", "Pearson r", round(cor["pearson_r"], 4))
    expect(f, "Area vs DNA content (XY)", "Linear regression slope", round(cor["slope"], 4))
    expect(f, "Area vs DNA content (XY)", "R squared", round(cor["r_squared"], 4))

    proj = pzfx.Project("HeLa nuclear morphometry (EBImage sample fields)",
                        notes="Per-nucleus measurements from the Li-threshold + watershed pipeline (fiji/macros/01).\n"
                              "Analyses to add: PRISM_ANALYSIS_GUIDE.md section 2.")
    proj.add(pzfx.Table("Nuclear area by field", "column", {k: list(v) for k, v in groups.items()}, decimals=0))
    proj.add(pzfx.Table("Circularity by field", "column",
                        {f_: list(g.circularity) for f_, g in morph.groupby("field")}))
    proj.add(pzfx.Table("N:C ratio by field", "column", {k: list(v) for k, v in nc_groups.items()}))
    proj.add(pzfx.Table("Area vs DNA content (XY)", "xy", {"Integrated DAPI": list(morph.integrated_density)},
                        x=list(morph.area), x_title="Nuclear area (px)", decimals=0))
    proj.add(pzfx.Table("Segmentation benchmark F1", "xy",
                        {m_: list(d.f1) for m_, d in sweep.groupby("method", sort=False)},
                        x=list(sweep[sweep.method == "Otsu"].thresh), x_title="IoU threshold"))
    pzfx.write(proj, os.path.join(PRISM, f))
    return out


def segment_with(img, thresh_fn, exclude_edges=False):
    return nuclei.segment(img, method=thresh_fn, exclude_edges=exclude_edges)


# --------------------------------------------------------------------------------------
def run_ihc():
    rgb = skio.imread(os.path.join(DATA, "raw/histopathology/ihc_hdab_colon.png"))
    whole, tiles, nd, (h8, dab8, tissue, dab_pos, nuc) = ihc.quantify(rgb)
    tiles.to_csv(os.path.join(TAB, "ihc_tiles.csv"), index=False)
    nd.to_csv(os.path.join(TAB, "ihc_nuclei.csv"), index=False)
    pd.Series(whole).to_csv(os.path.join(TAB, "ihc_whole_image.csv"), header=["value"])
    os.makedirs(os.path.join(ROOT, "results", "python_images"), exist_ok=True)
    tifffile.imwrite(os.path.join(ROOT, "results", "python_images", "ihc_Colour_1_hematoxylin.tif"), h8)
    tifffile.imwrite(os.path.join(ROOT, "results", "python_images", "ihc_Colour_2_DAB.tif"), dab8)
    fig, ax = plt.subplots(1, 4, figsize=(13, 3.6))
    ax[0].imshow(rgb)
    ax[0].set_title("IHC: FHL2 (DAB) + hematoxylin")
    ax[1].imshow(h8, cmap="gray", vmin=0, vmax=255)
    ax[1].set_title("Colour_1: hematoxylin (8-bit)")
    ax[2].imshow(dab8, cmap="gray", vmin=0, vmax=255)
    ax[2].set_title("Colour_2: DAB (8-bit)")
    cls = np.zeros(dab8.shape, int)
    cls[tissue] = 1
    for k, (lo, hi) in enumerate([(121, 180), (61, 120), (0, 60)], start=2):
        cls[tissue & (dab8 >= lo) & (dab8 <= hi)] = k
    from matplotlib.colors import ListedColormap
    ax[3].imshow(cls, cmap=ListedColormap(["#ffffff", "#d9d9d9", "#fdd0a2", "#f47230", "#8c2d04"]),
                 vmin=0, vmax=4, interpolation="nearest")
    ty = rgb.shape[0] // 4
    for k in range(1, 4):
        ax[3].axhline(k * ty, color=style.INK2, lw=0.6)
        ax[3].axvline(k * ty, color=style.INK2, lw=0.6)
    ax[3].set_title(f"IHC Profiler zones (low/pos/high); H-score {whole['h_score']:.0f}", fontsize=9)
    for a in ax:
        a.axis("off")
    style.save(fig, os.path.join(FIG, "ihc_colour_deconvolution.png"))

    f = "03_ihc_dab_quantification.pzfx"
    t = tiles[tiles.tissue_pct > 0]
    cor = stats.correlation(t.nuclei_per_10k_px_tissue, t.dab_positive_area_pct)
    expect(f, "DAB area vs nuclear density (XY)", "Spearman r", round(cor["spearman_r"], 4))
    expect(f, "DAB area vs nuclear density (XY)", "Spearman P", f"{cor['spearman_p']:.3g}")
    expect(f, "DAB area vs nuclear density (XY)", "Pearson r", round(cor["pearson_r"], 4))
    hs = tiles.h_score.dropna()
    expect(f, "Tile H-score (column)", "mean +/- SD (n=16)", f"{hs.mean():.1f} +/- {hs.std():.1f}")
    expect(f, "Tile H-score (column)", "median [IQR]", f"{hs.median():.1f} [{hs.quantile(.25):.1f}-{hs.quantile(.75):.1f}]")
    # epithelial (DAB-rich, top two rows) vs lower rows (stroma-rich) per tile - Mann-Whitney
    from scipy.stats import mannwhitneyu
    top, bottom = tiles[tiles.row <= 2].dab_positive_area_pct, tiles[tiles.row > 2].dab_positive_area_pct
    mw = mannwhitneyu(top, bottom)
    expect(f, "DAB area: upper vs lower tiles", "Mann-Whitney U", float(mw.statistic))
    expect(f, "DAB area: upper vs lower tiles", "Mann-Whitney P (exact)", f"{mw.pvalue:.3g}")
    proj = pzfx.Project("IHC FHL2 DAB quantification (colon)",
                        notes="Fiji Colour Deconvolution, vectors=[H DAB]; IHC Profiler zones on Colour_2. 4x4 tile grid = 16 fields.\n"
                              "Analyses: PRISM_ANALYSIS_GUIDE.md section 3.")
    proj.add(pzfx.Table("Tile H-score (column)", "column", {"H-score": list(tiles.h_score),
                                                            "DAB+ area %": list(tiles.dab_positive_area_pct)}))
    proj.add(pzfx.Table("DAB area vs nuclear density (XY)", "xy", {"DAB+ area %": list(t.dab_positive_area_pct)},
                        x=list(t.nuclei_per_10k_px_tissue), x_title="Nuclei per 10k px tissue",
                        row_titles=list(t.tile)))
    proj.add(pzfx.Table("DAB area: upper vs lower tiles", "column",
                        {"Upper rows (gland-rich)": list(top), "Lower rows (stroma-rich)": list(bottom)}))
    proj.add(pzfx.Table("DAB intensity distribution", "column",
                        {"% low positive": [whole["pct_low_positive"]], "% positive": [whole["pct_positive"]],
                         "% high positive": [whole["pct_high_positive"]], "% negative": [whole["pct_negative"]]}))
    pzfx.write(proj, os.path.join(PRISM, f))
    return {k: (round(v, 2) if isinstance(v, float) else v) for k, v in whole.items()}


# --------------------------------------------------------------------------------------
def run_fundus():
    rgb = skio.imread(os.path.join(DATA, "raw/fundus/retina_fundus.jpg"))
    st, quads, a = fundus.analyse(rgb)
    quads.to_csv(os.path.join(TAB, "fundus_vessel_quadrants.csv"), index=False)
    pd.Series(st).to_csv(os.path.join(TAB, "fundus_vessel_summary.csv"), header=["value"])
    fig, ax = plt.subplots(1, 4, figsize=(14, 3.8))
    ax[0].imshow(a["small"])
    ax[0].plot(a["od"][1], a["od"][0], "+", color="white", ms=16, mew=2)
    ax[0].set_title("Fundus (left eye); + optic disc")
    ax[1].imshow(a["g"], cmap="gray")
    ax[1].set_title("Green channel + CLAHE")
    ax[2].imshow(a["v"], cmap="magma")
    ax[2].set_title("Hessian tubeness (Sato)")
    ov = np.dstack([a["g"]] * 3) * 0.7
    ov[a["ves"]] = (0.15, 0.49, 0.88)
    ov[a["sk"]] = (0.96, 0.45, 0.19)
    ax[3].imshow(ov)
    ax[3].set_title(f"Vessels {st['vessel_density_pct']:.1f}% FOV; {st['junctions']} junctions")
    for x in ax:
        x.axis("off")
    style.save(fig, os.path.join(FIG, "fundus_vessel_segmentation.png"))

    ma = skio.imread(os.path.join(DATA, "raw/fundus/microaneurysms.png"))
    cand, bth = fundus.microaneurysms(ma)
    cand.to_csv(os.path.join(TAB, "microaneurysm_candidates.csv"), index=False)
    acc = cand[cand.accepted]
    fig, ax = plt.subplots(1, 2, figsize=(7, 3.6))
    ax[0].imshow(ma, cmap="gray")
    ax[0].set_title("HRF crop (diabetic retinopathy)")
    ax[1].imshow(ma, cmap="gray")
    for _, r in cand[cand["round"] & ~cand.accepted].iterrows():
        ax[1].add_patch(plt.Circle((r.x, r.y), r.radius_px + 1.5, fill=False, color=style.GREY, lw=0.8, ls="--"))
    for _, r in acc.iterrows():
        ax[1].add_patch(plt.Circle((r.x, r.y), r.radius_px + 1.5, fill=False, color=style.ORANGE, lw=1.5))
    ax[1].set_title(f"Detected MAs: {len(acc)} (dashed: round, low-contrast blobs)", fontsize=9)
    for x in ax:
        x.axis("off")
    style.save(fig, os.path.join(FIG, "fundus_microaneurysm_candidates.png"))

    f = "04_fundus_vessel_morphometry.pzfx"
    proj = pzfx.Project("Retinal fundus vessel morphometry",
                        notes="Hessian tubeness + Otsu + skeleton analysis (fiji/macros/03).\n"
                              "Analyses: PRISM_ANALYSIS_GUIDE.md section 4.")
    proj.add(pzfx.Table("Vessel density by quadrant", "column",
                        {q: [v] for q, v in zip(quads.quadrant, quads.vessel_density_pct)}))
    proj.add(pzfx.Table("Length density by quadrant", "column",
                        {q: [v] for q, v in zip(quads.quadrant, quads.length_density_px_per_kpx2)}))
    proj.add(pzfx.Table("MA candidates: size vs contrast (XY)", "xy", {"Top-hat contrast": list(cand.tophat_contrast)},
                        x=list(cand.radius_px), x_title="Radius (px)"))
    proj.add(pzfx.Table("MA candidate contrast by decision", "column",
                        {"Round blobs": list(cand[cand["round"]].tophat_contrast),
                         "Elongated (vessel-like) blobs": list(cand[~cand["round"]].tophat_contrast)}))
    pzfx.write(proj, os.path.join(PRISM, f))
    from scipy.stats import mannwhitneyu
    mw = mannwhitneyu(cand[cand["round"]].tophat_contrast, cand[~cand["round"]].tophat_contrast)
    expect(f, "MA candidate contrast by decision", "Mann-Whitney P", f"{mw.pvalue:.3g}")
    nasal = quads[quads.quadrant.str.contains("nasal")].length_density_px_per_kpx2.mean()
    temporal = quads[quads.quadrant.str.contains("temporal")].length_density_px_per_kpx2.mean()
    expect(f, "Length density by quadrant", "nasal / temporal ratio", round(nasal / temporal, 3), "descriptive, n=1 eye")
    st["ma_candidates_total"] = int(len(cand))
    st["ma_candidates_round"] = int(cand["round"].sum())
    st["ma_detected"] = int(len(acc))
    return {k: (round(v, 3) if isinstance(v, float) else v) for k, v in st.items()}


# --------------------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", choices=["rnaseq", "imaging", "all"], default="all")
    args = ap.parse_args()
    t0 = time.time()
    summary = {}
    if args.only in ("rnaseq", "all"):
        print("[1/4] RNA-seq (pasilla) ...", flush=True)
        summary["rnaseq"] = run_rnaseq()
    if args.only in ("imaging", "all"):
        print("[2/4] Nuclear segmentation + morphometry ...", flush=True)
        summary["nuclei"] = run_nuclei()
        print("[3/4] IHC colour deconvolution ...", flush=True)
        summary["ihc"] = run_ihc()
        print("[4/4] Retinal fundus ...", flush=True)
        summary["fundus"] = run_fundus()
    pd.DataFrame(EXPECTED).to_csv(os.path.join(TAB, "prism_expected_results.csv"), index=False)
    summary["runtime_s"] = round(time.time() - t0, 1)
    with open(os.path.join(ROOT, "results", "run_summary.json"), "w") as fh:
        json.dump(summary, fh, indent=2, default=float)
    print(json.dumps(summary, indent=2, default=float))


if __name__ == "__main__":
    main()
