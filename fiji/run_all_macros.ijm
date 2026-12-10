// Runs the four analysis macros in order and writes fiji/results/run_all_status.txt.
// Fiji: Plugins > Macros > Run... > choose this file  (or pass the repo path as the argument).
repo = getArgument();
if (repo == "") repo = getDirectory("home") + "Documents" + File.separator + "biomed-imaging-omics-toolkit";
if (!File.exists(repo + File.separator + "data")) repo = getDirectory("Choose the biomed-imaging-omics-toolkit folder");
sep = File.separator;
mdir = repo + sep + "fiji" + sep + "macros" + sep;
out = repo + sep + "fiji" + sep + "results" + sep;
File.makeDirectory(out);
names = newArray("01_nuclei_segmentation_morphometry.ijm", "02_ihc_colour_deconvolution.ijm",
                 "03_retinal_vessel_analysis.ijm", "04_microaneurysm_detection.ijm");
status = "ImageJ " + getVersion() + " | started " + getTimeString() + "\n";
for (i = 0; i < names.length; i++) {
    t0 = getTime();
    r = runMacro(mdir + names[i], "repoDir=" + repo);
    status = status + names[i] + " | finished in " + d2s((getTime() - t0) / 1000, 1) + " s | return=" + r + "\n";
    File.saveString(status, out + "run_all_status.txt");
}
status = status + "ALL DONE " + getTimeString() + "\n";
File.saveString(status, out + "run_all_status.txt");
print(status);

function getTimeString() {
    getDateAndTime(y, mo, dw, d, h, mi, s, ms);
    return "" + y + "-" + IJ.pad(mo + 1, 2) + "-" + IJ.pad(d, 2) + " " + IJ.pad(h, 2) + ":" + IJ.pad(mi, 2) + ":" + IJ.pad(s, 2);
}
