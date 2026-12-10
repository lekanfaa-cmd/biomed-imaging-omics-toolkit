# Data sources, citations and licences

All data are public. None are patient-identifiable. Files are stored unmodified unless noted below.

| File | Content | Source | Citation | Licence |
|---|---|---|---|---|
| `raw/transcriptomics/pasilla_gene_counts.tsv` | Gene-level exon read counts, 14,599 genes × 7 libraries | Bioconductor `pasilla` data package (copy distributed with the `inmoose` Python package) | Brooks AN *et al.* (2011) Conservation of an RNA regulatory map between *Drosophila* and mammals. *Genome Res* 21:193–202. GEO **GSE18508** | Artistic-2.0 / LGPL (Bioconductor) |
| `raw/transcriptomics/pasilla_sample_annotation.csv` | Condition and library type per sample | same | same | same |
| `raw/microscopy/nuclei.tif`, `cells.tif` | HeLa cells, 4 fields, DAPI and α-tubulin, 510×510 | Bioconductor `EBImage` sample images | Pau G *et al.* (2010) EBImage. *Bioinformatics* 26:979–981 | LGPL |
| `raw/microscopy/stardist_nuclei_img2d.tif`, `..._mask2d_groundtruth.tif` | Fluorescent nuclei, 512×512, with expert instance labels (125 nuclei) | StarDist package test data (example 2D nuclei image derived from the DSB2018 data used in the StarDist paper) | Schmidt U *et al.* (2018) MICCAI; Caicedo JC *et al.* (2019) *Nat Methods* 16:1247 | BSD-3 (StarDist), CC0 (DSB2018) |
| `raw/histopathology/ihc_hdab_colon.png` | Human colonic glands, FHL2 IHC (DAB) with hematoxylin | scikit-image `data.immunohistochemistry` (Center for Microscopy and Molecular Imaging) | van der Walt S *et al.* (2014) *PeerJ* 2:e453 | No known copyright restrictions |
| `raw/fundus/retina_fundus.jpg` | Normal left-eye fundus photograph, 1411×1411 | Wikimedia Commons via scikit-image `data.retina` | Häggström M (2014) *WikiJournal of Medicine* 1(2) | CC0 1.0 |
| `raw/fundus/microaneurysms.png` | 102×102 green-channel crop with microaneurysms | HRF database image 07_dr via scikit-image | Budai A *et al.* (2013) *Int J Biomed Imaging* 2013:154860 | CC0 |
| `reference/dmel_gene_annotation.tsv.gz` | FlyBase ID → symbol, gene name | Extracted from Bioconductor `org.Dm.eg.db` (Entrez Gene, 2016-09) | Carlson M. org.Dm.eg.db | Artistic-2.0 |
| `reference/dmel_go_bp_propagated.tsv.gz` | FlyBase ID → GO Biological Process (ancestor-propagated) + term names | `org.Dm.eg.db` `go_bp_all` table joined to `GO.db` (GO release 2016-09) | Gene Ontology Consortium | CC BY 4.0 |

**Note on annotation age.** The GO mapping is the 2016 release bundled with the Bioconductor packages used. To refresh it, replace the two reference files with a current FlyBase/GO download in the same format: columns `gene_id, go_id, term`.
