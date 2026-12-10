d = getDirectory("home") + "Documents/biomed-imaging-omics-toolkit/";
setBatchMode(true);
run("Close All");
open(d + "data/raw/fundus/microaneurysms.png");
s = "type=" + bitDepth() + " w=" + getWidth() + " h=" + getHeight() + " invLUT=" + is("Inverting LUT");
getStatistics(a, mean, min, max); s = s + " | raw min/mean/max=" + min + "/" + d2s(mean,1) + "/" + max;
run("Enhance Contrast...", "saturated=0 normalize");
getStatistics(a, mean, min, max); s = s + " | norm=" + min + "/" + d2s(mean,1) + "/" + max;
run("Duplicate...", "title=bth");
run("Top Hat...", "radius=5 light");
getStatistics(a, mean, min, max); s = s + " | tophat=" + min + "/" + d2s(mean,1) + "/" + max + " px(23,16)=" + getPixel(23,16) + " px(71,49)=" + getPixel(71,49);
p = newArray(10, 20, 40, 60);
for (i = 0; i < p.length; i++) { run("Find Maxima...", "prominence=" + p[i] + " exclude output=Count"); s = s + " | maxima@" + p[i] + "=" + getResult("Count", nResults-1); }
selectImage("bth"); run("Invert"); 
for (i = 0; i < p.length; i++) { run("Find Maxima...", "prominence=" + p[i] + " exclude output=Count"); s = s + " | inv maxima@" + p[i] + "=" + getResult("Count", nResults-1); }
File.saveString(s, d + "fiji/results/debug_04.txt");
run("Close All");
