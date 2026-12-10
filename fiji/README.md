# Fiji macros

Four ImageJ-macro pipelines. Each one asks for the repository folder through a script-parameter dialog and writes to `fiji/results/`.

| Macro | What it does | Key Fiji commands |
|---|---|---|
| `01_nuclei_segmentation_morphometry.ijm` | Nuclear segmentation of a ground-truth benchmark image and 4 HeLa fields; morphometry; N:C ratio | Subtract Background, Gaussian Blur, setAutoThreshold (Li/Otsu/Triangle/Mean), Fill Holes, Watershed, Analyze Particles (Count Masks), Voronoi, Image Calculator, ROI Manager, Flatten |
| `02_ihc_colour_deconvolution.ijm` | H-DAB colour deconvolution, IHC Profiler zones, pixel H-score per 4×4 tile, hematoxylin nuclei | **Colour Deconvolution** (`vectors=[H DAB]`), thresholding, Watershed, Analyze Particles with redirect |
| `03_retinal_vessel_analysis.ijm` | Fundus FOV mask, vessel enhancement and segmentation, skeleton analysis, quadrants, optic disc | Scale, Split Channels, **CLAHE**, Top Hat, **Tubeness**, Skeletonize (2D/3D), **Analyze Skeleton (2D/3D)**, Find Maxima |
| `04_microaneurysm_detection.ijm` | Microaneurysm candidates on a diabetic-retinopathy crop | Top Hat (light background), Find Maxima, doWand, shape descriptors |

All the plugins used ship with a standard Fiji download. No update sites are needed.

Tested on Fiji 2.18.0 (ImageJ 1.54p, Java 21) on macOS arm64. All four macros run in about 8 s in total.

## Run interactively

1. Start Fiji (https://fiji.sc).
2. Choose **Plugins › Macros › Run…** and select `fiji/run_all_macros.ijm` to run all four in order. Alternatively, drag a single macro onto the Fiji bar and click **Run** in the Script Editor.
3. The macros look for the repository in `~/Documents/biomed-imaging-omics-toolkit`. If it isn't there, they ask you to choose the folder. You can also pass `repoDir=/path/to/repo` as the macro argument.
4. Check `fiji/results/` for the CSV tables, `*_countmask.tif` label images, `*_overlay.png` QC images, `run_log_0X.txt` and `run_all_status.txt`.

## Run headless (command line)

```bash
# macOS
/Applications/Fiji.app/Contents/MacOS/ImageJ-macosx --headless --console \
  -macro fiji/macros/01_nuclei_segmentation_morphometry.ijm "repoDir=$(pwd),method=Li,minArea=40"
# Windows (PowerShell)
& "C:\Fiji.app\ImageJ-win64.exe" --headless --console -macro fiji\macros\02_ihc_colour_deconvolution.ijm "repoDir=$PWD,grid=4,tissueMax=220,dabMax=180"
```

Some commands that draw overlays (Flatten) behave differently in true headless mode. If a QC PNG is missing, run that macro from the GUI.

## Cross-check with Python

```bash
python scripts/compare_fiji_python.py
```

The script compares Fiji's outputs with the Python mirror and with ground truth, and writes `results/tables/fiji_vs_python_agreement.csv`. It checks:

* **IHC:** Colour_1 and Colour_2 must match the Python port of the plugin pixel for pixel (≤ 1 grey level).
* **Nuclei:** object count, F1 against ground truth, and Fiji-vs-Python object agreement.
* **Fundus:** field of view, vessel density, junctions and optic-disc position, with moderate tolerances. Fiji's Tubeness and scikit-image's Sato filter use different scale normalisation.
* **Microaneurysms:** both implementations must report the same detections, within 3 px.

When you record the screen while running a macro, show the Log window. Each macro prints a one-line summary there, such as the H-score, vessel density or nucleus count.
