// SRS Lambda Scan ROI — Fiji/ImageJ macro
// ------------------------------------------------------------------
// Run on an OPEN lambda scan opened from a Leica .lif (Bio-Formats): one image
// whose frames (T, or Z) are the steps of the pump-wavelength scan.
//
// 1. Wavenumber per slice is read from the image metadata (Image > Show Info):
//      DimensionDescription #k with DimID = 9 (excitation lambda scan)
//        Origin = first pump wavelength, Length = last - first (both in m),
//        NumberOfElements = number of steps
//      (fallback: LambdaExcitationBeginDouble / EndDouble / StepCount)
//      Stokes wavelength = Laser #n|PumpWavelength (1031.7 nm)
//    wavelength of slice i  = first + i * (last - first) / (N - 1)   [nm]
//    Raman shift            = 1e7/lambda_pump - 1e7/lambda_Stokes    [cm-1]
//    All values are shown in the dialog and can be corrected there.
// 2. A max intensity projection is shown; you place ROIs (rectangles) on it,
//    as many as you like (1, 2, 3 ...).
// 3. Mean intensity of every ROI is measured in every slice.
//
// Output (folder of your choice, default = folder of the lif file):
//   <name>_spectra.csv   long format: one row per ROI x slice
//   <name>_report.png    max projection (Fire) with the ROIs drawn and numbered and a
//                        Fire calibration bar (min / mid / max of the display range)
//   <name>_report.svg    the same report as an editable vector file (Inkscape /
//                        Illustrator): ROI rectangles, labels, gradient colour bar and
//                        text are separate elements (the projection itself is embedded
//                        as a pixel image)
//   <name>_spectra.png   plot of mean intensity vs Raman shift for all ROIs
//
// Headless / testing:  argument  "<output folder>|x,y,w,h;x,y,w,h"  skips all
// dialogs and uses the given ROIs (pixels).
// ------------------------------------------------------------------

var metaLines = newArray(0);
var metaSeries = "";

// ---- value of a metadata key ("" if missing); keys in the Info are
// "<series name> <key> = <value>" (or without series name for single-series files)
function metaValue(key) {
    p1 = metaSeries + " " + key + " = ";
    p2 = key + " = ";
    n1 = lengthOf(p1);
    n2 = lengthOf(p2);
    if (metaSeries != "") {
        for (i = 0; i < metaLines.length; i++) {
            if (startsWith(metaLines[i], p1)) {
                return String.trim(substring(metaLines[i], n1));
            }
        }
    }
    for (i = 0; i < metaLines.length; i++) {
        if (startsWith(metaLines[i], p2)) {
            return String.trim(substring(metaLines[i], n2));
        }
    }
    return "";
}

// first value among the lines that start with <start> and contain <contains>
function metaFind(start, contains) {
    p1 = metaSeries + " " + start;
    for (i = 0; i < metaLines.length; i++) {
        l = metaLines[i];
        if ((startsWith(l, p1) || startsWith(l, start)) && indexOf(l, contains) >= 0) {
            j = indexOf(l, " = ");
            if (j >= 0) {
                return String.trim(substring(l, j + 3));
            }
        }
    }
    return "";
}

function toNm(v, unit) {
    if (unit == "m") {
        return v * 1e9;
    } else if (unit == "mm") {
        return v * 1e6;
    } else if (unit == "um" || unit == "µm") {
        return v * 1e3;
    }
    return v;   // assume nm
}

function fnum(v, d) {
    return d2s(v, d);
}

// legend number format
function numFmt(v, ref) {
    if (abs(ref) >= 100) {
        return d2s(v, 0);
    } else if (abs(ref) >= 10) {
        return d2s(v, 1);
    }
    return d2s(v, 2);
}

// ROI colour name -> hex (for the svg)
function colorHex(name) {
    if (name == "cyan") { return "#00ffff"; }
    if (name == "yellow") { return "#ffff00"; }
    if (name == "magenta") { return "#ff00ff"; }
    if (name == "lime") { return "#00ff00"; }
    if (name == "orange") { return "#ffa500"; }
    if (name == "red") { return "#ff0000"; }
    if (name == "pink") { return "#ffc0cb"; }
    return "#ffffff";
}

function xmlEsc(t) {
    t = replace(t, "&", "&amp;");
    t = replace(t, "<", "&lt;");
    t = replace(t, ">", "&gt;");
    return t;
}

// base64 of a file (read as raw bytes), for embedding the projection in the svg
function base64File(path) {
    n = File.length(path);
    d = File.openAsRawString(path, n);
    alpha = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    out = "";
    chunk = "";
    for (i = 0; i < n; i += 3) {
        b0 = charCodeAt(d, i);
        b1 = 0;
        b2 = 0;
        if (i + 1 < n) {
            b1 = charCodeAt(d, i + 1);
        }
        if (i + 2 < n) {
            b2 = charCodeAt(d, i + 2);
        }
        v = b0 * 65536 + b1 * 256 + b2;
        c0 = floor(v / 262144);
        c1 = floor(v / 4096) % 64;
        c2 = floor(v / 64) % 64;
        c3 = v % 64;
        chunk = chunk + substring(alpha, c0, c0 + 1) + substring(alpha, c1, c1 + 1);
        if (i + 1 < n) {
            chunk = chunk + substring(alpha, c2, c2 + 1);
        } else {
            chunk = chunk + "=";
        }
        if (i + 2 < n) {
            chunk = chunk + substring(alpha, c3, c3 + 1);
        } else {
            chunk = chunk + "=";
        }
        if (lengthOf(chunk) > 8000) {
            out = out + chunk;
            chunk = "";
        }
    }
    return out + chunk;
}

if (nImages == 0) {
    exit("Open a lambda scan first.");
}
srcID = getImageID();
srcTitle = getTitle();
nS = nSlices;
if (nS < 3) {
    exit("The active image has only " + nS + " slice(s): not a lambda scan.");
}
Stack.getDimensions(imgW, imgH, nC, nZ, nT);
if (nC > 1) {
    exit("The image has " + nC + " channels. Duplicate the channel to analyse first (one channel only).");
}

outArg = getArgument();
interactive = (outArg == "");
argParts = split(outArg, "|");

// ------------------------------------------------------------------
// Series name from the window title: "<file>.lif - <series> [- C=0]"
// ------------------------------------------------------------------
metaSeries = "";
ti = indexOf(srcTitle, " - ");
if (ti >= 0) {
    metaSeries = substring(srcTitle, ti + 3);
    ci = lastIndexOf(metaSeries, " - C=");
    if (ci >= 0) {
        metaSeries = substring(metaSeries, 0, ci);
    }
    metaSeries = String.trim(metaSeries);
}
metaLines = split(getImageInfo(), "\n");

// ------------------------------------------------------------------
// Wavelength axis from the metadata
// ------------------------------------------------------------------
lam0 = 0;
lam1 = 0;
nSteps = 0;
src = "none";
for (k = 1; k <= 8; k++) {
    dimKey = "Image #0|DimensionDescription #" + k + "|";
    vID = metaValue(dimKey + "DimID");
    if (vID == "9") {
        unit = metaValue(dimKey + "Unit");
        vO = metaValue(dimKey + "Origin");
        vL = metaValue(dimKey + "Length");
        vN = metaValue(dimKey + "NumberOfElements");
        o = parseFloat(vO);
        l = parseFloat(vL);
        nn = parseFloat(vN);
        if (!isNaN(o) && !isNaN(l) && !isNaN(nn)) {
            lam0 = toNm(o, unit);
            lam1 = toNm(o + l, unit);
            nSteps = nn;
            src = "DimensionDescription #" + k;
        }
    }
}
if (nSteps == 0) {
    exKey = "Image #0|ATLConfocalSettingDefinition #0|LambdaDefinition #0|LambdaExcitation #0|";
    vB = metaValue(exKey + "LambdaExcitationBeginDouble");
    vE = metaValue(exKey + "LambdaExcitationEndDouble");
    vN = metaValue(exKey + "LambdaExcitationStepCount");
    b = parseFloat(vB);
    e = parseFloat(vE);
    nn = parseFloat(vN);
    if (!isNaN(b) && !isNaN(e) && !isNaN(nn)) {
        lam0 = b;
        lam1 = e;
        nSteps = nn;
        src = "LambdaExcitationBegin/EndDouble";
    }
}
stokes = 0;
sv = metaFind("Image #0|ATLConfocalSettingDefinition #0|Laser #", "|PumpWavelength = ");
if (sv != "") {
    stokes = parseFloat(sv);
}
if (isNaN(stokes)) {
    stokes = 0;
}
if (nSteps == 0) {
    nSteps = nS;
}

// ------------------------------------------------------------------
// Dialog: check / correct the wavelength axis, ROI size, output folder
// ------------------------------------------------------------------
roiW = 10;
roiH = 10;
outDir = "";
imgDir = getInfo("image.directory");
if (imgDir == "" || !File.exists(imgDir)) {
    imgDir = File.getDirectory(getDirectory("home"));
}
outDir = imgDir;

if (interactive) {
    Dialog.create("SRS Lambda Scan ROI");
    Dialog.addMessage("Image: " + srcTitle + "\nSeries: " + metaSeries + "\nSlices: " + nS + "   (wavelength source: " + src + ")");
    Dialog.addNumber("First pump wavelength:", lam0, 4, 10, "nm");
    Dialog.addNumber("Last pump wavelength:", lam1, 4, 10, "nm");
    Dialog.addNumber("Number of steps:", nSteps, 0, 5, "(must equal the slices)");
    Dialog.addNumber("Stokes (fixed) wavelength:", stokes, 1, 8, "nm");
    Dialog.addNumber("Default ROI width:", roiW, 0, 5, "px");
    Dialog.addNumber("Default ROI height:", roiH, 0, 5, "px");
    Dialog.addDirectory("Output folder:", outDir);
    Dialog.show();
    lam0 = Dialog.getNumber();
    lam1 = Dialog.getNumber();
    nSteps = Dialog.getNumber();
    stokes = Dialog.getNumber();
    roiW = maxOf(1, round(Dialog.getNumber()));
    roiH = maxOf(1, round(Dialog.getNumber()));
    outDir = Dialog.getString();
} else {
    outDir = argParts[0];
}
outDir = replace(outDir, "\\", "/");
if (!endsWith(outDir, "/")) {
    outDir = outDir + "/";
}
if (!File.exists(outDir)) {
    File.makeDirectory(outDir);
}
if (lam0 <= 0 || lam1 <= 0 || stokes <= 0 || nSteps < 2) {
    exit("Wavelength axis incomplete (first " + lam0 + " nm, last " + lam1 + " nm, steps " + nSteps + ", Stokes " + stokes + " nm). Enter the values from the metadata.");
}
if (nSteps != nS) {
    print("WARNING: " + nSteps + " wavelength steps but " + nS + " slices. Using the first " + minOf(nSteps, nS) + ".");
}
nUse = minOf(nSteps, nS);
step = (lam1 - lam0) / (nSteps - 1);
lam = newArray(nUse);
wn = newArray(nUse);
for (i = 0; i < nUse; i++) {
    lam[i] = lam0 + i * step;
    wn[i] = 1e7 / lam[i] - 1e7 / stokes;
}
print("--- SRS Lambda Scan ROI: " + srcTitle + " ---");
print("Series '" + metaSeries + "', " + nUse + " steps, pump " + fnum(lam[0], 3) + " - " + fnum(lam[nUse - 1], 3)
      + " nm (step " + fnum(step, 4) + " nm), Stokes " + stokes + " nm");
print("Raman shift " + fnum(wn[0], 1) + " -> " + fnum(wn[nUse - 1], 1) + " cm-1");

// ------------------------------------------------------------------
// Max projection (frames are treated as one plain stack)
// ------------------------------------------------------------------
selectImage(srcID);
run("Duplicate...", "title=lam_stack duplicate");
Stack.setDimensions(1, nS, 1);
run("Z Project...", "projection=[Max Intensity]");
mipTitle = "MAX_lambda";
rename(mipTitle);
run("Enhance Contrast", "saturated=0.35");
close("lam_stack");

// ------------------------------------------------------------------
// Place ROIs
// ------------------------------------------------------------------
roiX = newArray(0);
roiY = newArray(0);
roiWd = newArray(0);
roiHt = newArray(0);
imgColors = newArray("cyan", "yellow", "magenta", "lime", "orange", "red", "white", "pink");

if (interactive) {
    selectWindow(mipTitle);
    dx = round((imgW - roiW) / 2);
    dy = round((imgH - roiH) / 2);
    more = true;
    while (more) {
        nR = roiX.length + 1;
        selectWindow(mipTitle);
        makeRectangle(dx, dy, roiW, roiH);
        waitForUser("Place ROI " + nR, "Move / resize the rectangle on the max projection (or draw a new one),\nthen click OK.");
        selectWindow(mipTitle);
        if (selectionType() != 0) {
            showMessage("ROI " + nR, "Please use a rectangle selection. Try again.");
        } else {
            getSelectionBounds(bx, by, bw, bh);
            roiX = Array.concat(roiX, bx);
            roiY = Array.concat(roiY, by);
            roiWd = Array.concat(roiWd, bw);
            roiHt = Array.concat(roiHt, bh);
            // keep the ROI visible (coloured, numbered) on the max projection
            Roi.setName("" + nR);
            Overlay.addSelection(imgColors[(nR - 1) % imgColors.length], 1);
            Overlay.drawLabels(true);
            Overlay.show;
            run("Select None");
            roiW = bw;
            roiH = bh;
            dx = minOf(imgW - roiW, bx + bw + 5);
            dy = by;
            more = getBoolean("ROI " + nR + " saved (" + bx + ", " + by + ", " + bw + " x " + bh + " px).\nPlace another ROI?");
        }
    }
    if (roiX.length == 0) {
        exit("No ROI placed.");
    }
} else {
    parts = split(argParts[1], ";");
    for (r = 0; r < parts.length; r++) {
        q = split(parts[r], ",");
        roiX = Array.concat(roiX, parseInt(q[0]));
        roiY = Array.concat(roiY, parseInt(q[1]));
        roiWd = Array.concat(roiWd, parseInt(q[2]));
        roiHt = Array.concat(roiHt, parseInt(q[3]));
    }
}
nROI = roiX.length;

// ------------------------------------------------------------------
// Measure every ROI in every slice
// ------------------------------------------------------------------
base = srcTitle;
ci = lastIndexOf(base, " - C=");
if (ci >= 0) {
    base = substring(base, 0, ci);
}
base = replace(base, ".lif - ", "_");
base = replace(base, ".lif", "");
base = replace(base, "[^A-Za-z0-9_\\-]+", "_");

meanV = newArray(nROI * nUse);
sdV = newArray(nROI * nUse);
selectImage(srcID);
for (i = 0; i < nUse; i++) {
    setSlice(i + 1);
    for (r = 0; r < nROI; r++) {
        makeRectangle(roiX[r], roiY[r], roiWd[r], roiHt[r]);
        getStatistics(area, mean, mn, mx, sd);
        meanV[r * nUse + i] = mean;
        sdV[r * nUse + i] = sd;
    }
}
run("Select None");
setSlice(1);

// ------------------------------------------------------------------
// CSV
// ------------------------------------------------------------------
csvPath = outDir + base + "_spectra.csv";
f = File.open(csvPath);
print(f, "Image,Series,ROI,Slice,Pump_Wavelength_nm,Raman_Shift_cm-1,Mean_Intensity,SD,ROI_X,ROI_Y,ROI_W,ROI_H");
for (r = 0; r < nROI; r++) {
    for (i = 0; i < nUse; i++) {
        print(f, base + "," + replace(metaSeries, ",", ";") + "," + (r + 1) + "," + (i + 1) + "," + fnum(lam[i], 4) + "," + fnum(wn[i], 2)
              + "," + fnum(meanV[r * nUse + i], 4) + "," + fnum(sdV[r * nUse + i], 4)
              + "," + roiX[r] + "," + roiY[r] + "," + roiWd[r] + "," + roiHt[r]);
    }
}
File.close(f);

// ------------------------------------------------------------------
// Report image: max projection (Fire), ROIs as numbered rectangles, caption strip
// ------------------------------------------------------------------
selectWindow(mipTitle);
run("Select None");
run("Remove Overlay");
run("Duplicate...", "title=rep_tmp");
getMinAndMax(dispLo, dispHi);
run("Fire");
getLut(lr, lg, lb);
run("RGB Color");

// unscaled RGB projection (embedded in the svg)
mipPng = outDir + base + "_mip_tmp.png";
saveAs("PNG", mipPng);
rename("rep_tmp");

sc = maxOf(1, round(1200 / imgW));
if (sc > 1) {
    run("Scale...", "x=" + sc + " y=" + sc + " interpolation=None average create title=rep_scaled");
    close("rep_tmp");
    selectWindow("rep_scaled");
    rename("rep_tmp");
}
rw = getWidth();
rh = getHeight();
fs = maxOf(14, round(rw / 70));

// layout of the strip below the image: colour bar, ticks, labels, caption
strip = round(fs * 5.2);
barW = round(rw * 0.4);
barX = round((rw - barW) / 2);
barY = rh + round(fs * 0.8);
barH = round(fs * 1.1);
tickLen = round(fs * 0.35);
capY = rh + round(fs * 4.6);
capText = base + "   |   max projection of " + nUse + " steps, " + fnum(wn[0], 0) + " to " + fnum(wn[nUse - 1], 0)
          + " cm-1   |   " + nROI + " ROI(s)";
barTitle = "Intensity (counts)";

setLineWidth(maxOf(2, sc));
setFont("SansSerif", fs, "bold antialiased");
for (r = 0; r < nROI; r++) {
    col = imgColors[r % imgColors.length];
    x0 = roiX[r] * sc;
    y0 = roiY[r] * sc;
    w0 = roiWd[r] * sc;
    h0 = roiHt[r] * sc;
    setColor(col);
    drawRect(x0, y0, w0, h0);
    ly = y0 - 4;
    if (ly < fs) {
        ly = y0 + h0 + fs + 2;
    }
    setColor(0, 0, 0);
    drawString("" + (r + 1), x0 + 1, ly + 1);
    setColor(col);
    drawString("" + (r + 1), x0, ly);
}
setBackgroundColor(0, 0, 0);
run("Canvas Size...", "width=" + rw + " height=" + (rh + strip) + " position=Top-Left");

// Fire calibration bar with frame, ticks (min / mid / max) and labels
for (x = 0; x < barW; x++) {
    idx = round(x / (barW - 1) * 255);
    setColor(lr[idx], lg[idx], lb[idx]);
    fillRect(barX + x, barY, 1, barH);
}
setColor(255, 255, 255);
setLineWidth(1);
drawRect(barX - 1, barY - 1, barW + 2, barH + 2);
setFont("SansSerif", fs, "antialiased");
tickLab = newArray(3);
tickX = newArray(3);
for (k = 0; k <= 2; k++) {
    tickX[k] = barX + round(k * (barW - 1) / 2);
    tickLab[k] = numFmt(dispLo + k * (dispHi - dispLo) / 2, dispHi);
    drawLine(tickX[k], barY + barH + 1, tickX[k], barY + barH + 1 + tickLen);
    tw = getStringWidth(tickLab[k]);
    drawString(tickLab[k], tickX[k] - round(tw / 2), barY + barH + 1 + tickLen + fs);
}
drawString(barTitle, barX + barW + round(fs * 1.2), barY + round(barH * 0.85));
drawString(capText, 6, capY);
rename(base + "_report");
reportPath = outDir + base + "_report.png";
saveAs("PNG", reportPath);
repTitle = getTitle();
close(mipTitle);

// ------------------------------------------------------------------
// Editable SVG version of the report (same layout as the png)
// ------------------------------------------------------------------
svgPath = outDir + base + "_report.svg";
q1 = "\"";
b64 = base64File(mipPng);
File.delete(mipPng);
totH = rh + strip;
fam = "font-family=" + q1 + "Arial, Helvetica, sans-serif" + q1;
svg = "<?xml version=" + q1 + "1.0" + q1 + " encoding=" + q1 + "UTF-8" + q1 + "?>\n";
svg += "<svg xmlns=" + q1 + "http://www.w3.org/2000/svg" + q1 + " xmlns:xlink=" + q1 + "http://www.w3.org/1999/xlink" + q1
     + " width=" + q1 + rw + q1 + " height=" + q1 + totH + q1 + " viewBox=" + q1 + "0 0 " + rw + " " + totH + q1 + ">\n";
svg += "<g id=" + q1 + "background" + q1 + "><rect x=" + q1 + "0" + q1 + " y=" + q1 + "0" + q1 + " width=" + q1 + rw + q1 + " height=" + q1 + totH + q1 + " fill=" + q1 + "#000000" + q1 + "/></g>\n";
svg += "<g id=" + q1 + "max-projection" + q1 + "><image id=" + q1 + "mip" + q1 + " x=" + q1 + "0" + q1 + " y=" + q1 + "0" + q1
     + " width=" + q1 + rw + q1 + " height=" + q1 + rh + q1 + " preserveAspectRatio=" + q1 + "none" + q1
     + " style=" + q1 + "image-rendering:pixelated" + q1 + " xlink:href=" + q1 + "data:image/png;base64," + b64 + q1 + "/></g>\n";
svg += "<g id=" + q1 + "rois" + q1 + ">\n";
for (r = 0; r < nROI; r++) {
    hex = colorHex(imgColors[r % imgColors.length]);
    x0 = roiX[r] * sc;
    y0 = roiY[r] * sc;
    w0 = roiWd[r] * sc;
    h0 = roiHt[r] * sc;
    ly = y0 - 4;
    if (ly < fs) {
        ly = y0 + h0 + fs + 2;
    }
    svg += "  <g id=" + q1 + "roi-" + (r + 1) + q1 + ">";
    svg += "<rect x=" + q1 + x0 + q1 + " y=" + q1 + y0 + q1 + " width=" + q1 + w0 + q1 + " height=" + q1 + h0 + q1
         + " fill=" + q1 + "none" + q1 + " stroke=" + q1 + hex + q1 + " stroke-width=" + q1 + maxOf(2, sc) + q1 + "/>";
    svg += "<text x=" + q1 + x0 + q1 + " y=" + q1 + ly + q1 + " " + fam + " font-size=" + q1 + fs + q1 + " font-weight=" + q1 + "bold" + q1
         + " fill=" + q1 + hex + q1 + " style=" + q1 + "paint-order:stroke;stroke:#000000;stroke-width:3px;stroke-linejoin:round" + q1 + ">" + (r + 1) + "</text>";
    svg += "</g>\n";
}
svg += "</g>\n";
svg += "<g id=" + q1 + "colorbar" + q1 + ">\n  <defs><linearGradient id=" + q1 + "fire" + q1 + " x1=" + q1 + "0" + q1 + " y1=" + q1 + "0" + q1 + " x2=" + q1 + "1" + q1 + " y2=" + q1 + "0" + q1 + ">";
for (q = 0; q <= 255; q += 15) {
    svg += "<stop offset=" + q1 + d2s(q / 255, 4) + q1 + " stop-color=" + q1 + "rgb(" + lr[q] + "," + lg[q] + "," + lb[q] + ")" + q1 + "/>";
}
svg += "<stop offset=" + q1 + "1" + q1 + " stop-color=" + q1 + "rgb(" + lr[255] + "," + lg[255] + "," + lb[255] + ")" + q1 + "/></linearGradient></defs>\n";
svg += "  <rect id=" + q1 + "colorbar-gradient" + q1 + " x=" + q1 + barX + q1 + " y=" + q1 + barY + q1 + " width=" + q1 + barW + q1 + " height=" + q1 + barH + q1
     + " fill=" + q1 + "url(#fire)" + q1 + "/>\n";
svg += "  <rect id=" + q1 + "colorbar-frame" + q1 + " x=" + q1 + (barX - 0.5) + q1 + " y=" + q1 + (barY - 0.5) + q1 + " width=" + q1 + (barW + 1) + q1
     + " height=" + q1 + (barH + 1) + q1 + " fill=" + q1 + "none" + q1 + " stroke=" + q1 + "#ffffff" + q1 + " stroke-width=" + q1 + "1" + q1 + "/>\n";
for (k = 0; k <= 2; k++) {
    svg += "  <line x1=" + q1 + tickX[k] + q1 + " y1=" + q1 + (barY + barH + 1) + q1 + " x2=" + q1 + tickX[k] + q1 + " y2=" + q1 + (barY + barH + 1 + tickLen) + q1
         + " stroke=" + q1 + "#ffffff" + q1 + " stroke-width=" + q1 + "1" + q1 + "/>\n";
    svg += "  <text x=" + q1 + tickX[k] + q1 + " y=" + q1 + (barY + barH + 1 + tickLen + fs) + q1 + " " + fam + " font-size=" + q1 + fs + q1
         + " fill=" + q1 + "#ffffff" + q1 + " text-anchor=" + q1 + "middle" + q1 + ">" + tickLab[k] + "</text>\n";
}
svg += "  <text id=" + q1 + "colorbar-title" + q1 + " x=" + q1 + (barX + barW + round(fs * 1.2)) + q1 + " y=" + q1 + (barY + round(barH * 0.85)) + q1 + " " + fam
     + " font-size=" + q1 + fs + q1 + " fill=" + q1 + "#ffffff" + q1 + ">" + barTitle + "</text>\n";
svg += "</g>\n";
svg += "<g id=" + q1 + "caption" + q1 + "><text x=" + q1 + "6" + q1 + " y=" + q1 + capY + q1 + " " + fam + " font-size=" + q1 + fs + q1
     + " fill=" + q1 + "#ffffff" + q1 + " xml:space=" + q1 + "preserve" + q1 + ">" + xmlEsc(capText) + "</text></g>\n";
svg += "</svg>\n";
File.saveString(svg, svgPath);

// ------------------------------------------------------------------
// Plot: mean intensity vs Raman shift
// ------------------------------------------------------------------
plotColors = newArray("blue", "red", "green", "orange", "magenta", "cyan", "black", "gray");
Plot.create(base + "_spectra", "Raman shift (cm-1)", "Mean intensity");
legend = "";
for (r = 0; r < nROI; r++) {
    y = Array.slice(meanV, r * nUse, (r + 1) * nUse);
    Plot.setColor(plotColors[r % plotColors.length]);
    Plot.add("connected circle", wn, y);
    if (r > 0) {
        legend = legend + "\t";
    }
    legend = legend + "ROI " + (r + 1);
}
Array.getStatistics(meanV, yLo, yHi);
yPad = 0.05 * maxOf(1, yHi - yLo);
Array.getStatistics(wn, xLo, xHi);
Plot.setLimits(xLo - 2, xHi + 2, yLo - yPad, yHi + yPad);
Plot.setLegend(legend, "top-right");
Plot.show();
plotPath = outDir + base + "_spectra.png";
selectWindow(base + "_spectra");
saveAs("PNG", plotPath);

print("Saved: " + csvPath);
print("Saved: " + plotPath);
print("Saved: " + svgPath);
print("Saved: " + reportPath);
if (interactive) {
    showMessage("Lambda scan ROI analysis done", "CSV:    " + csvPath + "\nPlot:   " + plotPath + "\nReport: " + reportPath + "\nSVG:    " + svgPath);
}
