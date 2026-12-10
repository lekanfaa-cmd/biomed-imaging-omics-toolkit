// =====================================================================================
// 02_ihc_colour_deconvolution.ijm
// Fiji macro - IHC (FHL2-DAB + hematoxylin) quantification of human colon tissue.
//
//   1. Tissue mask: RGB -> 8-bit (unweighted), tissue = grey <= 220
//   2. Colour Deconvolution, vectors=[H DAB] (Ruifrok & Johnston 2001, Landini plugin)
//   3. IHC Profiler zones on Colour_2 (DAB, 8-bit): high positive 0-60, positive 61-120,
//      low positive 121-180, negative 181-255  (Varghese et al. 2014 PLoS ONE)
//   4. Pixel H-score = 1*%low + 2*%positive + 3*%high (0-300), whole image and per tile
//   5. Hematoxylin nuclei (Colour_1) -> watershed -> nuclei inside DAB+ compartment
//
// Inputs  data/raw/histopathology/ihc_hdab_colon.png
// Outputs fiji/results/ihc_Colour_1.tif, ihc_Colour_2.tif, ihc_tiles.csv, ihc_summary.csv,
//         ihc_nuclei.csv, ihc_zones_overlay.png, run_log_02.txt
// Python mirror: src/biomedtk/ihc.py (identical deconvolution maths, verified pixel-wise)
// =====================================================================================

// ---- Parameters --------------------------------------------------------------------------
// Runs in Fiji AND in plain ImageJ 1.x. Defaults below; override by passing a macro argument
// "repoDir=/path/to/repo,key=value,..." (e.g. from runMacro() or --headless -macro).
// If the repo is not at the default location you are asked to choose the folder.
repoDir = getArgValue("repoDir", getDirectory("home") + "Documents" + File.separator + "biomed-imaging-omics-toolkit");
grid = parseInt(getArgValue("grid", "4"));              // tile grid n x n
tissueMax = parseInt(getArgValue("tissueMax", "220"));  // tissue = 8-bit grey <= this
dabMax = parseInt(getArgValue("dabMax", "180"));        // DAB positive = Colour_2 <= this
repoDir = checkRepo(repoDir);
requires("1.53t");
sep = File.separator;
inFile = repoDir + sep + "data" + sep + "raw" + sep + "histopathology" + sep + "ihc_hdab_colon.png";
outDir = repoDir + sep + "fiji" + sep + "results" + sep;
File.makeDirectory(outDir);
setBatchMode(true);
run("Close All");
print("\\Clear");
setOption("BlackBackground", true);
run("Options...", "iterations=1 count=1 black edm=Overwrite");
print("02 IHC | Fiji " + getVersion());

open(inFile);
rename("ihc");
W = getWidth(); H = getHeight();

// ---- 1. tissue mask ---------------------------------------------------------------------
run("Conversions...", "scale");             // unweighted RGB -> 8-bit, matches Python mirror
run("Duplicate...", "title=tissue");
run("8-bit");
setThreshold(0, tissueMax);
run("Convert to Mask");

// ---- 2. colour deconvolution --------------------------------------------------------------
selectImage("ihc");
run("Colour Deconvolution", "vectors=[H DAB] hide");
selectImage("ihc-(Colour_1)"); saveAs("Tiff", outDir + "ihc_Colour_1.tif"); rename("hema");
selectImage("ihc-(Colour_2)"); saveAs("Tiff", outDir + "ihc_Colour_2.tif"); rename("dab");
selectImage("ihc-(Colour_3)"); close();

// ---- 3/4. zones + H-score: single pass over pixels, accumulated per tile ------------------
tw = floor(W / grid); th = floor(H / grid);
nT = grid * grid;
tTissue = newArray(nT); tHigh = newArray(nT); tPos = newArray(nT); tLow = newArray(nT); tNeg = newArray(nT);
// combined image: DAB value inside tissue, >= 1020 outside tissue -> one getPixel per pixel
selectImage("tissue"); run("Duplicate...", "title=nontissue"); run("Invert");
run("16-bit"); run("Multiply...", "value=4");            // 0 in tissue, 1020 outside
selectImage("dab"); run("Duplicate...", "title=dab16"); run("16-bit");
imageCalculator("Add create", "dab16", "nontissue");
rename("dabT");
for (y = 0; y < grid * th; y++) {
    for (x = 0; x < grid * tw; x++) {
        v = getPixel(x, y);
        if (v < 1000) {
            k = floor(y / th) * grid + floor(x / tw);
            tTissue[k]++;
            if (v <= 60) tHigh[k]++;
            else if (v <= 120) tPos[k]++;
            else if (v <= 180) tLow[k]++;
            else tNeg[k]++;
        }
    }
}
selectImage("nontissue"); close(); selectImage("dab16"); close();

// ---- 5. hematoxylin nuclei -----------------------------------------------------------------
selectImage("hema");
run("Duplicate...", "title=nucmask");
run("Invert");
run("Gaussian Blur...", "sigma=1.5");
setAutoThreshold("Otsu dark");
run("Convert to Mask");
run("Fill Holes");
run("Open");
run("Watershed");
run("Set Measurements...", "area mean centroid redirect=dab decimal=3");
run("Analyze Particles...", "size=30-Infinity display clear");
nNuc = nResults;
tNuc = newArray(nT); tNucPos = newArray(nT); nNucPos = 0;
for (i = 0; i < nNuc; i++) {
    cx = getResult("X", i); cy = getResult("Y", i);
    k = minOf(grid - 1, floor(cy / th)) * grid + minOf(grid - 1, floor(cx / tw));
    pos = getResult("Mean", i) <= dabMax;
    setResult("InDABPositiveCompartment", i, pos);
    tNuc[k]++;
    if (pos) { tNucPos[k]++; nNucPos++; }
}
updateResults();
Table.save(outDir + "ihc_nuclei.csv", "Results");

// ---- write per-tile table ------------------------------------------------------------------
run("Clear Results");
sT = 0; sH = 0; sP = 0; sL = 0; sN = 0;
for (k = 0; k < nT; k++) {
    r = floor(k / grid) + 1; c = (k % grid) + 1;
    setResult("tile", k, "r" + r + "c" + c);
    setResult("tissue_pct", k, 100 * tTissue[k] / (tw * th));
    if (tTissue[k] > 0) {
        hp = 100 * tHigh[k] / tTissue[k]; p = 100 * tPos[k] / tTissue[k]; lp = 100 * tLow[k] / tTissue[k];
        setResult("dab_positive_area_pct", k, hp + p + lp);
        setResult("h_score", k, lp + 2 * p + 3 * hp);
        setResult("nuclei_per_10k_px_tissue", k, 1e4 * tNuc[k] / tTissue[k]);
    } else {
        setResult("dab_positive_area_pct", k, NaN); setResult("h_score", k, NaN);
        setResult("nuclei_per_10k_px_tissue", k, NaN);
    }
    setResult("n_nuclei", k, tNuc[k]);
    if (tNuc[k] > 0) setResult("dab_positive_cell_index_pct", k, 100 * tNucPos[k] / tNuc[k]);
    else setResult("dab_positive_cell_index_pct", k, NaN);
    sT += tTissue[k]; sH += tHigh[k]; sP += tPos[k]; sL += tLow[k]; sN += tNeg[k];
}
updateResults();
Table.save(outDir + "ihc_tiles.csv", "Results");

run("Clear Results");
keys = newArray("tissue_area_px", "dab_positive_area_pct", "pct_high_positive", "pct_positive",
                "pct_low_positive", "pct_negative", "h_score", "n_nuclei", "n_nuclei_in_dab_pos",
                "dab_positive_cell_index_pct");
vals = newArray(sT, 100 * (sH + sP + sL) / sT, 100 * sH / sT, 100 * sP / sT, 100 * sL / sT, 100 * sN / sT,
                100 * (sL + 2 * sP + 3 * sH) / sT, nNuc, nNucPos, 100 * nNucPos / nNuc);
for (i = 0; i < keys.length; i++) { setResult("metric", i, keys[i]); setResult("value", i, vals[i]); }
updateResults();
Table.save(outDir + "ihc_summary.csv", "Results");
print("H-score = " + d2s(vals[6], 1) + " | DAB+ area = " + d2s(vals[1], 1) + "% | nuclei = " + nNuc);

// ---- QC overlay: zones as LUT on DAB channel -----------------------------------------------
selectImage("dab");
run("Duplicate...", "title=zones");
run("Macro...", "code=[if (v<=60) v=3; else if (v<=120) v=2; else if (v<=180) v=1; else v=0;]");
imageCalculator("AND", "zones", "tissue");     // tissue is 255/0 -> keeps zone bits only where tissue
run("Macro...", "code=v=v*80");
run("Fire");
run("RGB Color");
saveAs("PNG", outDir + "ihc_zones_overlay.png");
run("Set Measurements...", "area mean centroid redirect=None decimal=3");
run("Close All");
selectWindow("Log");
saveAs("Text", outDir + "run_log_02.txt");
setBatchMode(false);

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
