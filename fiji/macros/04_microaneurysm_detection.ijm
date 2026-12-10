// =====================================================================================
// 04_microaneurysm_detection.ijm
// Fiji macro - microaneurysm (MA) candidate detection on a green-channel fundus crop
// from the HRF database (diabetic retinopathy image 07_dr; Budai et al. 2013, CC0).
//
//   Black top-hat (Top Hat, light background, r=5, then Invert): keeps dark structures narrower than
//   the structuring element (MAs, thin vessel segments) and removes background.
//   Find Maxima (prominence) -> candidate points.
//   For each candidate: wand-trace the half-maximum region and keep it if it is round
//   (aspect ratio < 1.9, i.e. eccentricity < 0.85) and not touching the image border.
//
// Inputs  data/raw/fundus/microaneurysms.png
// Outputs fiji/results/microaneurysm_candidates.csv, microaneurysm_overlay.png, run_log_04.txt
// Python mirror: biomedtk.fundus.microaneurysms
// =====================================================================================

// ---- Parameters --------------------------------------------------------------------------
// Runs in Fiji AND in plain ImageJ 1.x. Defaults below; override by passing a macro argument
// "repoDir=/path/to/repo,key=value,..." (e.g. from runMacro() or --headless -macro).
// If the repo is not at the default location you are asked to choose the folder.
repoDir = getArgValue("repoDir", getDirectory("home") + "Documents" + File.separator + "biomed-imaging-omics-toolkit");
radius = parseInt(getArgValue("radius", "5"));
prominence = parseInt(getArgValue("prominence", "60"));
maxAR = parseFloat(getArgValue("maxAR", "1.9"));
repoDir = checkRepo(repoDir);
requires("1.53t");
sep = File.separator;
inFile = repoDir + sep + "data" + sep + "raw" + sep + "fundus" + sep + "microaneurysms.png";
outDir = repoDir + sep + "fiji" + sep + "results" + sep;
File.makeDirectory(outDir);
setBatchMode(true);
run("Close All");
print("\\Clear");
run("Set Measurements...", "area mean centroid redirect=None decimal=3");  // reset redirect left by other macros
print("04 microaneurysms | Fiji " + getVersion());

open(inFile);
rename("ma");
run("Enhance Contrast...", "saturated=0 normalize");   // stretch to full 0-255 (cf. rescale_intensity)
run("Duplicate...", "title=bth");
run("Top Hat...", "radius=" + radius + " light");      // 'light' = light background -> black top-hat
run("Invert");                                          // ImageJ returns img-closing+255; invert -> closing-img (dark spots become bright peaks)
W = getWidth(); H = getHeight();
run("Find Maxima...", "prominence=" + prominence + " exclude output=List");
n = nResults;
xs = newArray(n); ys = newArray(n);
for (i = 0; i < n; i++) { xs[i] = getResult("X", i); ys[i] = getResult("Y", i); }

run("Clear Results");
nAcc = 0;
selectImage("bth");
for (i = 0; i < n; i++) {
    v = getPixel(xs[i], ys[i]);
    doWand(xs[i], ys[i], v / 2, "8-connected");        // region within +/- 50% of peak value
    getSelectionBounds(bx, by, bw, bh);
    ar = getValue("AR"); circ = getValue("Circ."); a = getValue("Area");
    border = (bx <= 0 || by <= 0 || bx + bw >= W || by + bh >= H);
    accepted = (ar < maxAR) && !border;
    setResult("x", i, xs[i]); setResult("y", i, ys[i]);
    setResult("tophat_value", i, v); setResult("area_px", i, a);
    setResult("aspect_ratio", i, ar); setResult("circularity", i, circ);
    setResult("at_border", i, border); setResult("accepted", i, accepted);
    if (accepted) nAcc++;
    run("Select None");
}
updateResults();
Table.save(outDir + "microaneurysm_candidates.csv", "Results");
print(n + " candidate maxima, " + nAcc + " accepted as microaneurysms");

selectImage("ma");
run("RGB Color");
for (i = 0; i < n; i++) {
    if (getResult("accepted", i)) {
        makeOval(xs[i] - 5, ys[i] - 5, 11, 11);
        run("Add Selection...", "stroke=#f47230 width=1");
    }
}
run("Select None");
run("Flatten");
saveAs("PNG", outDir + "microaneurysm_overlay.png");
run("Close All");
selectWindow("Log");
saveAs("Text", outDir + "run_log_04.txt");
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
