"""biomedtk - reproducible bioimage analysis (Fiji) + transcriptomics + GraphPad Prism export.

Modules
-------
pzfx            Writer/reader for GraphPad Prism XML (.pzfx) tables.
stats           Prism-equivalent statistics (normality, ANOVA/Tukey, Kruskal-Wallis/Dunn, t-tests).
style           Shared figure style (colour-vision-deficiency safe palette).
nuclei          Fluorescence nuclear segmentation + morphometry (mirrors fiji/macros/01).
segmentation_qc Object-level segmentation validation against ground truth (IoU matching, F1, Dice).
ihc             IHC H-DAB colour deconvolution + DAB quantification (mirrors fiji/macros/02).
fundus          Retinal fundus vessel + microaneurysm analysis (mirrors fiji/macros/03, 04).
transcriptomics DESeq2 differential expression, PCA, GO enrichment on the pasilla RNA-seq dataset.
"""

__version__ = "1.0.0"
