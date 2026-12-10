// =====================================================================================
// 01_nuclei_segmentation_morphometry.ijm
// Fiji / ImageJ macro - fluorescence nuclear segmentation, morphometry, validation
// export and nuclear-to-cytoplasmic (N:C) ratio from a two-channel HeLa dataset.
//
// Run:  Fiji or ImageJ > Plugins > Macros > Run... > choose this file.
// Headless: ImageJ-<platform> --headless --console -macro 01_nuclei_segmentation_morphometry.ijm \
//           "repoDir=/path/to/biomed-imaging-omics-toolkit,method=Li,minArea=40"
//
// Inputs  data/raw/microscopy/stardist_nuclei_img2d.tif   (benchmark image, GT available)
//         data/raw/microscopy/nuclei.tif, cells.tif         (4 HeLa fields: DAPI, tubulin)
// Outputs fiji/results/stardist_nuclei.csv, stardist_countmask.tif, stardist_overlay.png
//         fiji/results/hela_field<N>_nuclei.csv, _countmask.tif, _overlay.png, _cells_nc.csv
//         fiji/results/run_log_01.txt
// Python mirror: src/biomedtk/nuclei.py ; validation: scripts/compare_fiji_python.py
// =====================================================================================

// ---- Parameters --------------------------------------------------------------------------
// Runs in Fiji AND in plain ImageJ 1.x. Defaults below; override by passing a macro argument
// "repoDir=/path/to/repo,key=value,..." (e.g. from runMacro() or --headless -macro).
// If the repo is not at the default location you are asked to choose the folder.
repoDir = getArgValue("repoDir", getDirectory("home") + "Documents" + File.separator + "biomed-imaging-omics-toolkit");
method = getArgValue("method", "Li");                 // Li | Otsu | Triangle | Mean
minArea = parseInt(getArgValue("minArea", "40"));       // px
repoDir = checkRepo(repoDir);
requires("1.53t");
sep = File.separator;
inDir = repoDir + sep + "data" + sep + "raw" + sep + "microscopy" + sep;
outDir = repoDir + sep + "fiji" + sep + "results" + sep;
File.makeDirectory(outDir);

setBatchMode(true);
run("Close All");
print("\\Clear");
roiManager("reset");
setOption("BlackBackground", true);
run("Options...", "iterations=1 count=1 black edm=Overwrite");
run("Colors...", "foreground=white background=black selection=yellow");
print("01 nuclei | ImageJ " + getVersion() + " | threshold=" + method + " | minArea=" + minArea);

// ---- A. Benchmark image: keep edge nuclei, because the ground truth contains them ----
openPx(inDir + "stardist_nuclei_img2d.tif");
rename("bench");
n = segmentNuclei("bench", false, outDir + "stardist", method, minArea);
print("Benchmark image: " + n + " nuclei detected (ground truth contains 125)");

// ---- B. HeLa fields: morphometry (edge nuclei excluded) + N:C ratio --------------------
openPx(inDir + "nuclei.tif");
rename("nucStack");
nFields = nSlices;
openPx(inDir + "cells.tif");
rename("cellStack");
for (f = 1; f <= nFields; f++) {
    selectImage("nucStack"); setSlice(f); run("Duplicate...", "title=nuc" + f);
    selectImage("cellStack"); setSlice(f); run("Duplicate...", "title=cell" + f);
    // the binary mask keeps edge nuclei (exclusion only filters the measurements),
    // so it can be reused as Voronoi seeds by ncRatio()
    nIn = segmentNuclei("nuc" + f, true, outDir + "hela_field" + f, method, minArea);
    nCells = ncRatio("nuc" + f, "cell" + f, outDir + "hela_field" + f);
    print("Field " + f + ": " + nIn + " nuclei (edge-excluded), " + nCells + " whole cells with N:C ratio");
}
run("Close All");
selectWindow("Log");
saveAs("Text", outDir + "run_log_01.txt");
setBatchMode(false);
print("Done. Results in " + outDir);

// =====================================================================================
// segmentNuclei: Subtract Background -> Gaussian -> auto-threshold -> Fill Holes ->
// Watershed -> Analyze Particles (Count Masks + per-nucleus measurements)
// Leaves the binary mask open as "mask_<src>" for downstream use.
// =====================================================================================
function segmentNuclei(src, excludeEdges, prefix, method, minArea) {
    if (isOpen("mask_" + src)) { selectImage("mask_" + src); close(); }
    selectImage(src);
    run("Duplicate...", "title=mask_" + src);
    run("Subtract Background...", "rolling=50");      // uneven illumination
    run("Gaussian Blur...", "sigma=1.5");             // noise suppression before thresholding
    setAutoThreshold(method + " dark");               // nuclei are bright on dark background
    run("Convert to Mask");
    run("Fill Holes");                                 // nucleoli / dim chromatin holes
    run("Watershed");                                  // split touching nuclei (EDM-based)
    run("Set Measurements...", "area mean standard modal min centroid perimeter fit shape feret's integrated median redirect=" + src + " decimal=3");
    opts = "size=" + minArea + "-Infinity show=[Count Masks] display clear add";
    if (excludeEdges) opts = opts + " exclude";
    roiManager("reset");
    run("Analyze Particles...", opts);
    nFound = nResults;
    Table.save(prefix + "_nuclei.csv", "Results");
    selectImage("Count Masks of mask_" + src);
    saveAs("Tiff", prefix + "_countmask.tif");
    close();
    // QC overlay: outlines on contrast-stretched original
    selectImage(src);
    run("Duplicate...", "title=ov");
    run("Enhance Contrast", "saturated=0.35");
    run("8-bit");
    run("RGB Color");
    roiManager("Set Color", "#00b894");
    roiManager("Set Line Width", 1);
    run("From ROI Manager");
    run("Flatten");
    saveAs("PNG", prefix + "_overlay.png");
    close();
    selectImage("ov"); close();
    run("Set Measurements...", "area mean redirect=None decimal=3");
    return nFound;
}

// =====================================================================================
// ncRatio: cell territories = (cytoplasm mask OR nuclei) AND NOT Voronoi(nuclei) lines.
// Measuring the nucleus mask inside each territory gives the nuclear fraction f:
//   nucleus area = A*f, cytoplasm area = A*(1-f), N:C = f/(1-f)
// =====================================================================================
function ncRatio(nucTitle, cellTitle, prefix) {
    selectImage("mask_" + nucTitle);
    run("Duplicate...", "title=vor");
    run("Voronoi");                       // SKIZ lines between nuclei (EDM-valued, 0 elsewhere)
    setThreshold(1, 255);
    run("Convert to Mask");
    run("Invert");                         // territories white, boundaries black
    selectImage(cellTitle);
    run("Duplicate...", "title=cmask");
    run("Gaussian Blur...", "sigma=2");
    setAutoThreshold("Otsu dark");
    run("Convert to Mask");
    imageCalculator("OR", "cmask", "mask_" + nucTitle);
    imageCalculator("AND create", "cmask", "vor");
    rename("cells");
    run("Set Measurements...", "area mean centroid redirect=[mask_" + nucTitle + "] decimal=4");
    run("Analyze Particles...", "size=100-Infinity display clear exclude");
    for (i = 0; i < nResults; i++) {
        frac = getResult("Mean", i) / 255;
        a = getResult("Area", i);
        setResult("NucleusArea", i, a * frac);
        setResult("CytoplasmArea", i, a * (1 - frac));
        if (frac < 1 && frac > 0) setResult("NC_ratio", i, frac / (1 - frac));
        else setResult("NC_ratio", i, NaN);
    }
    updateResults();
    nC = nResults;
    Table.save(prefix + "_cells_nc.csv", "Results");
    selectImage("cells"); close();
    selectImage("vor"); close();
    selectImage("cmask"); close();
    run("Set Measurements...", "area mean redirect=None decimal=3");
    return nC;
}

function getArgValue(key, dflt) {
    a = getArgument();
    if (a == "") return dflt;
    parts = split(a, ",");
    for (i = 0; i < parts.length; i++) {
        kv = split(parts[i], "=");
        if (kv.length == 2 && String.trim(kv[0]) == key) return String.trim(kv[1]);
    }
    return dflt;
}
function checkRepo(dir) {
    if (endsWith(dir, "/") || endsWith(dir, "\\")) dir = substring(dir, 0, lengthOf(dir) - 1);
    if (!File.exists(dir + File.separator + "data")) dir = getDirectory("Choose the biomed-imaging-omics-toolkit folder");
    if (endsWith(dir, "/") || endsWith(dir, "\\")) dir = substring(dir, 0, lengthOf(dir) - 1);
    return dir;
}

// Open without the Bio-Formats options dialog (Fiji) and drop any physical calibration,
// so every measurement is in pixels and matches the Python mirror.
function openPx(path) {
    List.setCommands;
    if (List.get("Bio-Formats Importer") != "")
        run("Bio-Formats Importer", "open=[" + path + "] autoscale color_mode=Default view=Hyperstack stack_order=XYCZT");
    else
        open(path);
    run("Set Scale...", "distance=0 known=0 unit=pixel");
    if (Stack.isHyperstack) run("Hyperstack to Stack");
}
