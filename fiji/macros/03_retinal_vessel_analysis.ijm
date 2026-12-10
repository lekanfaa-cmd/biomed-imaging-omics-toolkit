// =====================================================================================
// 03_retinal_vessel_analysis.ijm
// Fiji macro - retinal fundus photograph (normal left eye, CC0, Haggstrom 2014):
// field-of-view mask, vessel enhancement, Hessian tubeness segmentation, skeleton
// morphometry (Analyze Skeleton), quadrant vessel density and optic-disc localisation.
//
//   Scale 0.5 -> Split channels -> FOV from red channel
//   Green -> CLAHE (127, 256, 3) -> Invert -> Top Hat r=15 -> Tubeness sigma=2
//   Otsu inside FOV -> remove objects < 100 px -> Skeletonize -> Analyze Skeleton
//
// Inputs  data/raw/fundus/retina_fundus.jpg
// Outputs fiji/results/fundus_vessels_mask.tif, fundus_skeleton.tif,
//         fundus_skeleton_summary.csv, fundus_branch_info.csv, fundus_quadrants.csv,
//         fundus_summary.csv, fundus_overlay.png, run_log_03.txt
// Python mirror: src/biomedtk/fundus.py
// =====================================================================================

// ---- Parameters --------------------------------------------------------------------------
// Runs in Fiji AND in plain ImageJ 1.x. Defaults below; override by passing a macro argument
// "repoDir=/path/to/repo,key=value,..." (e.g. from runMacro() or --headless -macro).
// If the repo is not at the default location you are asked to choose the folder.
repoDir = getArgValue("repoDir", getDirectory("home") + "Documents" + File.separator + "biomed-imaging-omics-toolkit");
sigma = parseFloat(getArgValue("sigma", "2.0"));        // Hessian scale (px)
minVessel = parseInt(getArgValue("minVessel", "100"));  // px
repoDir = checkRepo(repoDir);
requires("1.53t");
sep = File.separator;
inFile = repoDir + sep + "data" + sep + "raw" + sep + "fundus" + sep + "retina_fundus.jpg";
outDir = repoDir + sep + "fiji" + sep + "results" + sep;
File.makeDirectory(outDir);
setBatchMode(true);
run("Close All");
print("\\Clear");
run("Set Measurements...", "area mean centroid redirect=None decimal=3");  // reset redirect left by other macros
setOption("BlackBackground", true);
run("Options...", "iterations=1 count=1 black edm=Overwrite");
print("03 fundus | Fiji " + getVersion());

open(inFile);
rename("fundus");
run("Scale...", "x=0.5 y=0.5 interpolation=Bilinear average create title=small");
selectImage("fundus"); close();
selectImage("small");
run("Split Channels");

// ---- field-of-view mask from the red channel --------------------------------------------
selectImage("small (red)");
getStatistics(area, mean, min, max);
setThreshold(0.08 * max, 255);
run("Convert to Mask");
run("Fill Holes");
run("Options...", "iterations=8 count=1 black edm=Overwrite");
run("Erode");
run("Options...", "iterations=1 count=1 black edm=Overwrite");
rename("fov");

// ---- vessel enhancement --------------------------------------------------------------------
selectImage("small (green)");
run("Enhance Local Contrast (CLAHE)", "blocksize=127 histogram=256 maximum=3 mask=*None* fast_(less_accurate)");
run("Duplicate...", "title=clahe");          // keep for optic-disc search and overlay
selectImage("small (green)");
run("Invert");                                // vessels become bright ridges
run("Top Hat...", "radius=15");               // remove background, keep thin bright structures
run("Tubeness", "sigma=" + sigma + " use");   // Hessian-eigenvalue vesselness (Sato et al. 1998)
rename("tube");

// Otsu threshold computed on FOV pixels only
selectImage("fov"); run("Create Selection");
selectImage("tube"); run("Restore Selection");
setAutoThreshold("Otsu dark");
getThreshold(lower, upper);
run("Select None");
setThreshold(lower, upper);
run("Convert to Mask");
imageCalculator("AND", "tube", "fov");
run("Analyze Particles...", "size=" + minVessel + "-Infinity show=Masks");
if (is("Inverting LUT")) run("Invert LUT");  // objects are 255 either way; normalise the display
rename("vessels");
saveAs("Tiff", outDir + "fundus_vessels_mask.tif");
rename("vessels");

// ---- skeleton morphometry ---------------------------------------------------------------
run("Duplicate...", "title=skel");
run("Skeletonize (2D/3D)");
saveAs("Tiff", outDir + "fundus_skeleton.tif");
rename("skel");
run("Analyze Skeleton (2D/3D)", "prune=none show");
Table.save(outDir + "fundus_skeleton_summary.csv", "Results");
titles = getList("window.titles");
for (i = 0; i < titles.length; i++) if (titles[i] == "Branch information") Table.save(outDir + "fundus_branch_info.csv", "Branch information");
nBranch = 0; nJunc = 0; nEnd = 0;
for (i = 0; i < nResults; i++) {                 // one row per skeleton (tree)
    nBranch += getResult("# Branches", i);
    nJunc += getResult("# Junctions", i);
    nEnd += getResult("# End-point voxels", i);
}

// ---- global and quadrant densities ----------------------------------------------------------
fovPx = countWhite("fov", 0, 0, getWidth(), getHeight());
vesPx = countWhite("vessels", 0, 0, getWidth(), getHeight());
skPx = countWhite("skel", 0, 0, getWidth(), getHeight());
selectImage("fov");
run("Set Measurements...", "area centroid redirect=None decimal=3");
run("Create Selection");
List.setMeasurements;
cx = round(List.getValue("X")); cy = round(List.getValue("Y"));
run("Select None");
W = getWidth(); H = getHeight();
names = newArray("superior-nasal", "superior-temporal", "inferior-nasal", "inferior-temporal");
x0 = newArray(0, cx, 0, cx); y0 = newArray(0, 0, cy, cy);
ww = newArray(cx, W - cx, cx, W - cx); hh = newArray(cy, cy, H - cy, H - cy);
run("Clear Results");
for (q = 0; q < 4; q++) {
    f = countWhite("fov", x0[q], y0[q], ww[q], hh[q]);
    v = countWhite("vessels", x0[q], y0[q], ww[q], hh[q]);
    s = countWhite("skel", x0[q], y0[q], ww[q], hh[q]);
    setResult("quadrant", q, names[q]);
    setResult("fov_px", q, f);
    setResult("vessel_density_pct", q, 100 * v / f);
    setResult("skeleton_length_px", q, s);
    setResult("length_density_px_per_kpx2", q, 1000 * s / f);
}
updateResults();
Table.save(outDir + "fundus_quadrants.csv", "Results");

// ---- optic disc = brightest region of heavily smoothed CLAHE image inside FOV ------------
selectImage("clahe");
run("Duplicate...", "title=od");
run("Gaussian Blur...", "sigma=25");
imageCalculator("AND", "od", "fov");
run("Find Maxima...", "prominence=100000 output=[Point Selection]");  // global maximum only
getSelectionCoordinates(px, py);
odx = px[0]; ody = py[0];

run("Clear Results");
keys = newArray("fov_area_px", "vessel_area_px", "vessel_density_pct", "skeleton_px",
                "skeleton_length_density_px_per_kpx2", "branches", "junctions", "endpoints",
                "optic_disc_x", "optic_disc_y", "scale");
vals = newArray(fovPx, vesPx, 100 * vesPx / fovPx, skPx, 1000 * skPx / fovPx, nBranch, nJunc, nEnd, odx, ody, 0.5);
for (i = 0; i < keys.length; i++) { setResult("metric", i, keys[i]); setResult("value", i, vals[i]); }
updateResults();
Table.save(outDir + "fundus_summary.csv", "Results");
print("Vessel density " + d2s(100 * vesPx / fovPx, 2) + "% | branches " + nBranch + " | junctions " + nJunc + " | optic disc (" + odx + "," + ody + ")");

// ---- QC overlay ------------------------------------------------------------------------------
selectImage("clahe");
run("RGB Color");
selectImage("vessels"); run("Create Selection");
selectImage("clahe"); run("Restore Selection");
setForegroundColor(37, 125, 224); run("Fill", "slice");
selectImage("skel"); run("Create Selection");
selectImage("clahe"); run("Restore Selection");
setForegroundColor(244, 114, 48); run("Fill", "slice");
run("Select None");
makePoint(odx, ody, "large white cross");
run("Add Selection...");
run("Flatten");
saveAs("PNG", outDir + "fundus_overlay.png");
setForegroundColor(255, 255, 255);
run("Close All");
selectWindow("Log");
saveAs("Text", outDir + "run_log_03.txt");
setBatchMode(false);

function countWhite(title, x, y, w, h) {
    selectImage(title);
    makeRectangle(x, y, w, h);
    getHistogram(values, counts, 256);
    run("Select None");
    return counts[255];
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
