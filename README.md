# BioMed Imaging & Omics Toolkit

**Quantitative biology from microscope to genome: Fiji (ImageJ) image analysis, GraphPad Prism statistics, and RNA-seq bioinformatics, all run on real, public, citable datasets.**

![CI](https://github.com/lekanfaa-cmd/biomed-imaging-omics-toolkit/actions/workflows/ci.yml/badge.svg)
![Python](https://img.shields.io/badge/python-3.10%2B-blue) ![Fiji](https://img.shields.io/badge/Fiji-ImageJ%201.54-orange) ![Prism](https://img.shields.io/badge/GraphPad-Prism%2010-0057a8) ![License](https://img.shields.io/badge/license-MIT-green)

This repository contains four connected case studies. Each one goes from raw data to a statistical result:

| # | Domain | Data (real, public) | Tools | Headline result |
|---|--------|------|-------|-----------------|
| 1 | **Bioinformatics:** bulk RNA-seq | *Drosophila* S2 cells, *pasilla* RNAi vs control, 7 libraries (Brooks *et al.* 2011, GEO GSE18508) | PyDESeq2, GO enrichment, **Prism** | 1,115 DE genes (padj < 0.05). The knocked-down gene *ps* is the positive control: log2FC −1.87, padj 1e-33 |
| 2 | **Cell biology:** fluorescence microscopy | HeLa DAPI + α-tubulin (4 fields) and a nuclei image with expert ground truth (125 nuclei) | **Fiji macro** + scikit-image mirror, **Prism** | Object F1 0.74–0.75 at IoU 0.5 against ground truth. 268 nuclei measured, N:C ratio per cell, DNA-content (G1 vs G2/M) classes |
| 3 | **Histopathology:** IHC | Human colon, FHL2-DAB with hematoxylin counterstain | **Fiji Colour Deconvolution**, **Prism** | H-score 137.6, DAB+ area 70.5%. DAB+ area is inversely correlated with nuclear density (Spearman r −0.67, P 0.005) |
| 4 | **Medical imaging:** ophthalmology | Normal fundus photograph (CC0) and a diabetic-retinopathy crop from the HRF database | **Fiji** Tubeness, Analyze Skeleton, Top Hat, **Prism** | Vessel density 7.3% of the field of view. Optic disc found automatically. 2 of 2 visible microaneurysms detected, 0 false positives |

All the numbers in this README come from `results/run_summary.json`, which `scripts/run_pipeline.py` regenerates. The Fiji numbers come from `fiji/results/`.

---

## Why this design

* **Fiji does the image analysis, and a Python mirror checks it.** Every Fiji macro has a Python version built step for step from the same ImageJ commands. `scripts/compare_fiji_python.py` checks that the two agree within set tolerances. For colour deconvolution, the check is pixel for pixel: `biomedtk.ihc.fiji_colour_deconvolution` is a direct port of Fiji's `StainMatrix.java`.
* **Prism does the statistics, and the expected answers are written down in advance.** The pipeline exports Prism-native `.pzfx` data tables. It also writes `results/tables/prism_expected_results.csv`, which lists every F, H, U, P and r value Prism should report. You can check each Prism result against that file.
* **Segmentation is scored against ground truth.** The scores are object-level matching (Hungarian algorithm on IoU), precision, recall, F1, panoptic quality and pixel Dice, swept across IoU thresholds. Four ImageJ auto-threshold methods are benchmarked side by side.
* **Every step has a control.** RNA-seq uses the knocked-down gene as a built-in positive control. Library type (single vs paired-end) is modelled as a covariate, and the PCA is shown before and after removing it.

---

## 1. RNA-seq: *pasilla* knockdown in *Drosophila* cells

*pasilla* (*ps*) is the fly homologue of the mammalian splicing regulators NOVA1/2. The analysis models the counts with a negative binomial GLM, design `~ type + condition`, then applies a Wald test, Benjamini–Hochberg FDR, Cook's distance filtering, independent filtering and LFC shrinkage.

| PCA (VST, top 500 genes) | Volcano |
|---|---|
| ![](results/figures/rnaseq_pca.png) | ![](results/figures/rnaseq_volcano.png) |

* PC1 (57% of variance) separates RNAi-treated from untreated samples. PC2 (30%) is the library-type batch effect. After regressing out library type, PC1 explains 81%.
* Top hits are *sesB*, *Kal1*, *SPARC* and *Hml* (down) and *Ant2* and *Ama* (up). These are consistent with the published DESeq2 analysis of this dataset. Note the reciprocal switch between the two adenine-nucleotide-translocase paralogs, *sesB* (down) and *Ant2* (up).
* **GO Biological Process** was tested in two ways. The first is over-representation (hypergeometric, tested-gene universe). The second is a rank-based Wilcoxon test on the Wald statistic, which uses the whole ranked list. Up-regulated genes are enriched for septate-junction / blood–brain-barrier assembly (8–11× enrichment, padj ≈ 1e-7). Down-regulated genes are enriched for humoral immune response. The rank-based test also finds cytoplasmic translation (padj 1e-9).
* **Redox / xenobiotic panel** (`results/tables/redox_gene_panel.csv`): *Sod*, *Sod2*, *Cat*, *GstD1*, *Keap1*, *Gclc* and others. Most core antioxidant genes do not change. *MtnA* (metallothionein) is strongly down (log2FC −2.0, padj 4e-16) and *Trx-2* is modestly up (padj 0.02). This panel links to my published *Drosophila* redox-toxicology work.

![](results/figures/rnaseq_go_enrichment.png)

## 2. Fluorescence microscopy: segmentation, validation, morphometry

**Fiji macro** `fiji/macros/01_nuclei_segmentation_morphometry.ijm`: Subtract Background (rolling ball, 50 px) → Gaussian blur (σ 1.5) → auto-threshold → Fill Holes → Watershed → Analyze Particles (Count Masks, shape descriptors, intensity redirected to the raw image). Nuclear-to-cytoplasmic ratio comes from Voronoi (SKIZ) cell territories combined with a tubulin cell mask.

![](results/figures/nuclei_validation_overlay.png)

| Threshold | F1 @ IoU 0.5 | F1 @ IoU 0.7 | Pixel Dice |
|---|---|---|---|
| Otsu | **0.750** | 0.543 | 0.833 |
| **Li** (default) | 0.738 | **0.609** | **0.872** |
| Triangle | 0.716 | 0.509 | 0.852 |
| Mean | 0.655 | 0.402 | 0.823 |

Li is the default because its boundaries are the most accurate (mean matched IoU 0.80). Otsu counts slightly more objects at the lenient IoU 0.5. Most of the remaining errors are merged clumps (false negatives in the overlay), which is the usual failure mode of classical watershed pipelines. A deep-learning model such as StarDist or Cellpose is the natural next step, and this benchmark can score it directly.

| HeLa fields: nuclei (green) and Voronoi cell territories (orange) | DNA content |
|---|---|
| ![](results/figures/hela_fields_segmentation.png) | ![](results/figures/hela_dna_content_histogram.png) |

Integrated DAPI intensity forms two Gaussian-mixture components whose mean ratio is 1.74, close to the 2:1 DNA ratio of G2/M to G1. 27.6% of nuclei fall in the G2/M-like class. Nuclear area does not differ between fields (one-way ANOVA P = 0.79; Kruskal–Wallis P = 0.92), so the fields are technically consistent and can be pooled.

## 3. IHC: colour deconvolution and H-score

**Fiji macro** `02_ihc_colour_deconvolution.ijm` runs Image › Color › **Colour Deconvolution** (`vectors=[H DAB]`). It then scores the DAB channel with the published **IHC Profiler** intensity zones (Varghese *et al.* 2014): high positive 0–60, positive 61–120, low positive 121–180. Scoring is done for the whole image and for a 4×4 tile grid (16 fields). Hematoxylin nuclei are segmented from Colour_1.

![](results/figures/ihc_colour_deconvolution.png)

H-score 137.6 / 300. FHL2 is concentrated in the colonic gland epithelium: DAB+ area is higher in the gland-rich upper tiles than in the stroma-rich lower tiles (Mann–Whitney P = 0.015), and it is inversely correlated with nuclear density across tiles (Spearman r = −0.67, P = 0.005).

## 4. Retinal fundus imaging

**Fiji macros** `03_retinal_vessel_analysis.ijm` and `04_microaneurysm_detection.ijm`: green channel → CLAHE → invert → top-hat → **Tubeness** (Hessian) → Otsu threshold inside the field of view → **Skeletonize + Analyze Skeleton** → quadrant densities and optic-disc localisation. Microaneurysms are found with a black top-hat and Find Maxima, then shape-tested by wand tracing.

![](results/figures/fundus_vessel_segmentation.png)

| Metric | Value |
|---|---|
| Vessel density | 7.3% of the field of view |
| Skeleton junctions / end-points | 60 / 77 |
| Mean vessel calibre | 4.6 px (at 0.5× scale) |
| Length density, nasal vs temporal | 1.8× higher nasally, as expected near the optic disc |
| Microaneurysms (HRF crop) | 2 detected; the 72 other blobs were rejected as vessel-like or low-contrast |

![](results/figures/fundus_microaneurysm_candidates.png)

---

## Fiji validation (run on Fiji 2.18.0 / ImageJ 1.54p, macOS arm64)

All four macros were run in Fiji (`fiji/run_all_macros.ijm`, about 8 s in total). Their outputs are committed in `fiji/results/`, and `scripts/compare_fiji_python.py` checks them against the Python mirror and the ground truth. **Result: 33/33 checks pass** (`results/tables/fiji_vs_python_agreement.csv`).

![](results/figures/fiji_qc_overlays.png)
*Fiji QC overlays, left to right: nuclei on the benchmark image, a HeLa field, retinal vessels with the optic disc, IHC Profiler zones, and the two detected microaneurysms.*

| Check | Fiji | Python |
|---|---|---|
| Colour Deconvolution, Colour_1 and Colour_2 | **100% of pixels identical** (max difference 0) | port of `StainMatrix.java` |
| IHC H-score / DAB+ area | 137.6 / 70.5% | 137.6 / 70.5% |
| Nuclei F1 vs ground truth @ IoU 0.5 | 0.728 | 0.738 |
| Fiji vs Python nuclei, object agreement | F1 0.967 | – |
| HeLa nuclei per field | 62 / 69 / 71 / 67 | 62 / 68 / 72 / 66 |
| Vessel density | 7.65% | 7.30% |
| Skeleton junctions on the same vessel mask | 88 (Analyze Skeleton) | 89 |
| Optic disc (x, y) | (128, 327) | (126, 331) |
| Microaneurysms | 2, at the same positions | 2 |

---

## GraphPad Prism

### Results run in GraphPad Prism 11.2 (macOS)

Finished projects with their analysis sheets and graphs are in [`prism/completed/`](prism/completed). Every Prism result was checked against `results/tables/prism_expected_results.csv`:

| Project | Prism analysis | Prism result | Python (expected) |
|---|---|---|---|
| 01 RNA-seq | Multiple unpaired Welch t tests, Holm-Šídák (12 genes) | *ps* P = 0.002880, adjusted P = 0.011469; *Hml* adjusted P = 0.000045 | identical for all 12 genes |
| 02 Nuclei | Ordinary one-way ANOVA + Tukey | F(3, 264) = 0.3439, P = 0.7936; Brown-Forsythe P = 0.1349 | F = 0.344, P = 0.794, BF P = 0.135 |
| 02 Nuclei | Kruskal-Wallis + Dunn | H = 0.4918, P = 0.9207 | H = 0.492, P = 0.921 |
| 02 Nuclei | Simple linear regression, area vs DNA content | slope = 184.9, R² = 0.9521 | slope = 184.91, R² = 0.9521 |
| 03 IHC | Spearman correlation, DAB area vs nuclear density | r = −0.6676, P = 0.0059 (exact) | r = −0.6676, P = 0.0047 (asymptotic) |
| 03 IHC | Mann-Whitney, upper vs lower tiles | U = 9, P = 0.0148 (exact) | U = 55 (= 64 − 9), P = 0.0148 |
| 04 Fundus | Mann-Whitney, round vs elongated blobs | P = 0.0060 (exact) | P = 0.0058 |

Small P-value differences come only from Prism computing exact P values where SciPy uses a normal approximation. The test statistics are identical.

### Opening the data tables

`prism/*.pzfx` opens directly in Prism 8–11 (**File › Open**). Each file contains the data tables plus project notes. [`prism/PRISM_ANALYSIS_GUIDE.md`](prism/PRISM_ANALYSIS_GUIDE.md) gives the exact menu path for each analysis and graph. Check the Prism output against [`results/tables/prism_expected_results.csv`](results/tables/prism_expected_results.csv).

| File | Tables | Prism analyses |
|---|---|---|
| `01_rnaseq_pasilla_deseq2.pzfx` | Top DE genes (grouped), redox panel, PCA (XY), volcano (XY), size factors | Multiple unpaired Welch t tests with Holm–Šídák; XY scatter |
| `02_nuclear_morphometry_hela.pzfx` | Area / circularity / N:C by field, area vs DNA content, segmentation F1 | Normality tests, one-way ANOVA + Tukey, Brown–Forsythe, Kruskal–Wallis + Dunn, linear regression, Pearson |
| `03_ihc_dab_quantification.pzfx` | Tile H-score, DAB area vs nuclear density, upper vs lower tiles, zone distribution | Descriptive stats, Spearman, Mann–Whitney (exact), parts of whole |
| `04_fundus_vessel_morphometry.pzfx` | Quadrant densities, microaneurysm candidates | Descriptives, XY scatter, Mann–Whitney |

## Fiji

See [`fiji/README.md`](fiji/README.md). In Fiji, choose **Plugins › Macros › Run…** and select `fiji/run_all_macros.ijm` to run all four macros, or run any single macro from `fiji/macros/`. The outputs (CSV tables, label masks and QC overlays) go to `fiji/results/`. Then run:

```bash
python scripts/compare_fiji_python.py   # Fiji vs Python agreement report
```

## Reproduce

```bash
git clone https://github.com/lekanfaa-cmd/biomed-imaging-omics-toolkit.git
cd biomed-imaging-omics-toolkit
python -m venv .venv && source .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python scripts/run_pipeline.py        # ~1.5 min on a laptop; regenerates results/ and prism/
pytest -q                              # 7 unit tests
```

## Repository layout

```
├── data/
│   ├── raw/transcriptomics/    pasilla gene counts + sample sheet
│   ├── raw/microscopy/         HeLa DAPI/tubulin stacks, nuclei image + ground-truth labels
│   ├── raw/histopathology/     IHC H-DAB colon image
│   ├── raw/fundus/             fundus photograph, HRF microaneurysm crop
│   ├── reference/              D. melanogaster gene + GO BP annotation (org.Dm.eg.db / GO.db)
│   └── DATA_SOURCES.md         provenance, citations and licences
├── fiji/macros/                01–04 ImageJ macros (script parameters, batch mode)
├── fiji/results/               Fiji outputs land here
├── prism/                      .pzfx projects + PRISM_ANALYSIS_GUIDE.md
├── src/biomedtk/               Python package (pzfx I/O, stats, nuclei, ihc, fundus, transcriptomics)
├── scripts/                    run_pipeline.py, compare_fiji_python.py
├── results/                    figures, tables, run_summary.json
└── tests/                      pytest suite (run in GitHub Actions CI)
```

## Methods references

Love, Huber & Anders 2014 *Genome Biol* (DESeq2) · Muzellec *et al.* 2023 *Bioinformatics* (PyDESeq2) · Brooks *et al.* 2011 *Genome Res* (pasilla) · Ruifrok & Johnston 2001 *Anal Quant Cytol Histol* (colour deconvolution) · Varghese *et al.* 2014 *PLoS ONE* (IHC Profiler) · Sato *et al.* 1998 *Med Image Anal* (Hessian vesselness) · Arganda-Carreras *et al.* 2010 *Microsc Res Tech* (AnalyzeSkeleton) · Budai *et al.* 2013 *Int J Biomed Imaging* (HRF) · Schmidt *et al.* 2018 MICCAI (StarDist ground truth) · Schindelin *et al.* 2012 *Nat Methods* (Fiji) · Dunn 1964 *Technometrics*.

## Author

**Francis Olamilekan Ajayi**, B.Sc. Human Anatomy (Redeemer's University). My research background is *Drosophila* toxicology and redox biology (publications in *Biometals* and *Xenobiotica*, 2026). This toolkit applies that background to quantitative imaging and bioinformatics. GitHub: [@lekanfaa-cmd](https://github.com/lekanfaa-cmd)

Code: MIT licence. Data keep their original licences (see `data/DATA_SOURCES.md`).
