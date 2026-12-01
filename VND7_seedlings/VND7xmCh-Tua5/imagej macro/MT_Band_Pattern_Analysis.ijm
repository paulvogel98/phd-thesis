/*
 * MT_Band_Pattern_Analysis.ijm
 *
 * Microtubule band-pattern analysis on maximum-intensity projections.
 * ImageJ/Fiji port of the pattern-analysis part of RadProj_4_Pattern_Analysis_Batch
 * (no vessel segmentation / unrolling / FibrilTool - only bands, gaps and spacing).
 *
 * WORKFLOW
 *   1. Choose the folder with your MIP images (.tif/.tiff/.png/.jpg).
 *   2. For every image: "Analyze this image?"  No = skip, Yes = continue, Cancel = quit.
 *   3. Draw a polygon ROI around one cell, press OK.
 *      (optional: draw a line parallel to the vessel axis, see "Linescan direction")
 *   4. The macro places N random linescans (default 100 x 25 um) completely inside the ROI,
 *      reads the intensity profile along each one and detects
 *          bands = intensity peaks,  gaps = intensity valleys (peaks of the inverted profile)
 *      exactly like MATLAB findpeaks: width = width at half prominence.
 *   5. "Analyze another cell in this image?"  Yes = back to 3, No = next image.
 *
 * PRE-PROCESSING (same idea as the MATLAB script: flatten background, then Gaussian sigma 1)
 *   - Gaussian smoothing (sigma in um)
 *   - Background flattening: image / Gaussian-blurred image, computed inside the ROI only
 *     (so the dark area outside the cell does not leak in). Set sigma = 0 to switch it off.
 *   - Min. peak prominence = factor x SD of the processed ROI intensity (0 = keep every local
 *     maximum like the MATLAB script did). Weak noise peaks are rejected with this.
 *
 * OUTPUT (in <image folder>/Pattern_Analysis/ ; every cell is appended right after it is analysed,
 *         nothing is lost if you quit - rerunning the macro continues cell numbering)
 *   Pattern_Analysis_SUMMARY.txt   one row per cell (tab-separated)
 *   Pattern_Analysis_Bands.txt     one row per band  (line no., position, width, prominence, ...)
 *   Pattern_Analysis_Gaps.txt      one row per gap
 *   <image>_cell<k>.roi            the polygon ROI
 *   <image>_cell<k>_overlay.png    image + ROI + linescans (yellow) + bands (green) + gaps (cyan)
 *
 * DEFINITIONS
 *   Band width / Gap width   width at half prominence of the peak / valley [um]
 *   Distance                 centre-to-centre distance of neighbouring bands (or gaps) on one
 *                            linescan [um]
 *   Spacing                  mean band width + mean gap width [um] (as in the MATLAB summary)
 */

requires("1.52a");

// ---- settings (filled from the start dialog) ----
var nLines = 100;
var lineLenUm = 25;
var dirMode = "Vertical (image y-axis)";
var sigSmUm = 0.2;
var sigBgUm = 5;
var promK = 0.5;
var saveOverlays = true;
var outDir = "";
var pxUm = 1;

// ---- results of the helper functions ----
var pkN, pkIdx, pkVal, pkProm, pkW;     // findPeaks()
var lnX1, lnY1, lnX2, lnY2;             // makeLines()

//==== MAIN ====
dirV = "Vertical (image y-axis)";
dirH = "Horizontal (image x-axis)";
dirD = "Draw a line for every cell";

Dialog.create("Microtubule band pattern analysis");
Dialog.addNumber("Number of linescans per cell", nLines);
Dialog.addNumber("Linescan length", lineLenUm, 1, 5, "um");
Dialog.addChoice("Linescan direction (= across the bands)", newArray(dirV, dirH, dirD), dirV);
Dialog.addNumber("Gaussian smoothing sigma", sigSmUm, 2, 5, "um");
Dialog.addNumber("Background flattening sigma (0 = off)", sigBgUm, 1, 5, "um");
Dialog.addNumber("Min. peak prominence", promK, 2, 5, "x SD of ROI intensity (0 = all peaks)");
Dialog.addCheckbox("Save ROI and overlay image for every cell", saveOverlays);
Dialog.show();
nLines = round(Dialog.getNumber());
lineLenUm = Dialog.getNumber();
sigSmUm = Dialog.getNumber();
sigBgUm = Dialog.getNumber();
promK = Dialog.getNumber();
dirMode = Dialog.getChoice();
saveOverlays = Dialog.getCheckbox();
if (nLines < 1 || lineLenUm <= 0) exit("Number of linescans and linescan length must be > 0.");

dir = getDirectory("Choose the folder with the MIP images");
list = getFileList(dir);
imgs = newArray(0);
for (i = 0; i < list.length; i++)
	if (isImageFile(list[i])) imgs = Array.concat(imgs, newArray(list[i]));
if (imgs.length == 0) exit("No .tif/.tiff/.png/.jpg images found in\n" + dir);

outDir = dir + "Pattern_Analysis" + File.separator;
File.makeDirectory(outDir);
summaryPath = outDir + "Pattern_Analysis_SUMMARY.txt";

print("\\Clear");
print("Pattern analysis: " + imgs.length + " images in " + dir);
print("Results are written to " + outDir);

nCellsTotal = 0;
for (f = 0; f < imgs.length; f++) {
	name = imgs[f];
	base = substring(name, 0, lastIndexOf(name, "."));
	open(dir + name);
	origID = getImageID();
	run("Enhance Contrast", "saturated=0.35");     // display only, pixel data stay untouched
	pxUm = pixelSizeUm();

	cellNo = lastCellNumber(summaryPath, name);
	msg = "Image " + (f + 1) + " of " + imgs.length + ":\n" + name + "\n \nAnalyze this image?";
	if (cellNo > 0) msg = msg + "\n(" + cellNo + " cell(s) of this image are already in the summary file)";
	msg = msg + "\n \nYes = analyze     No = skip     Cancel = quit macro";
	if (!getBoolean(msg)) {
		selectImage(origID);
		close();
		continue;
	}

	more = true;
	while (more) {
		cellNo++;
		if (analyseCell(origID, name, base, cellNo)) nCellsTotal++;
		else cellNo--;
		selectImage(origID);
		run("Select None");
		more = getBoolean("Analyze another cell in this image?\n \nYes = another cell     No = next image     Cancel = quit macro");
	}
	selectImage(origID);
	close();
}
print("DONE - " + nCellsTotal + " cell(s) analysed. Results: " + outDir);
showMessage("Pattern analysis finished", nCellsTotal + " cell(s) analysed.\n \nResults are in:\n" + outDir);
exit();

//==== FUNCTIONS ====

function isImageFile(name) {
	n = toLowerCase(name);
	return endsWith(n, ".tif") || endsWith(n, ".tiff") || endsWith(n, ".png") || endsWith(n, ".jpg");
}

// pixel size of the active image in um (asks if the image is not calibrated)
function pixelSizeUm() {
	getPixelSize(unit, pw, ph);
	u = toLowerCase(unit);
	f = 0;
	if (u == "micron" || u == "microns" || u == "um" || u == fromCharCode(181) + "m" || u == fromCharCode(956) + "m") f = 1;
	else if (u == "nm") f = 0.001;
	else if (u == "mm") f = 1000;
	if (f > 0) return pw * f;
	Dialog.create("Pixel size");
	Dialog.addMessage("This image has no spatial calibration (unit: '" + unit + "').");
	Dialog.addNumber("Pixel size", 0.13, 4, 8, "um");
	Dialog.show();
	return Dialog.getNumber();
}

// highest cell number already stored for this image in the summary file (0 = none)
function lastCellNumber(summaryPath, imageName) {
	last = 0;
	if (!File.exists(summaryPath)) return 0;
	rows = split(File.openAsString(summaryPath), "\n");
	for (i = 1; i < rows.length; i++) {
		c = split(rows[i], "\t");
		if (c.length > 1) {
			if (c[0] == imageName) last = Math.max(last, parseInt(c[1]));
		}
	}
	return last;
}

// interactive part: ROI (+ direction), then measureCell(). Returns true if the cell was analysed.
function analyseCell(origID, imgName, base, cellNo) {
	selectImage(origID);
	run("Select None");
	setTool("polygon");
	ok = false;
	while (!ok) {
		waitForUser("Cell " + cellNo + " - draw ROI",
			"Draw a polygon around the cell:\nclick the corners, double-click (or click the first point) to close it.\n \nThen click OK.");
		st = selectionType();
		if (st >= 0 && st <= 4) ok = true;
		else if (!getBoolean("No area selection found. Draw the ROI again?\n(No = skip this cell, Cancel = quit)")) return false;
	}
	getSelectionCoordinates(rx, ry);

	dx = 0; dy = 1;                                    // default: along image y
	if (dirMode == "Horizontal (image x-axis)") {
		dx = 1; dy = 0;
	} else if (dirMode == "Draw a line for every cell") {
		got = false;
		setTool("line");
		while (!got) {
			run("Select None");
			waitForUser("Cell " + cellNo + " - linescan direction",
				"Draw a straight line ALONG the vessel axis (= across the bands),\nthe linescans will run parallel to it.\n \nThen click OK.");
			if (selectionType() == 5) {
				getLine(x1, y1, x2, y2, lw);
				len = Math.sqrt((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1));
				if (len > 0) {
					dx = (x2 - x1) / len;
					dy = (y2 - y1) / len;
					got = true;
				}
			}
			if (!got) {
				if (!getBoolean("No straight line found. Draw it again?\n(No = skip this cell, Cancel = quit)")) return false;
			}
		}
	}
	run("Select None");
	return measureCell(origID, imgName, base, cellNo, rx, ry, dx, dy);
}

// everything non-interactive: preprocessing, linescans, peak detection, output files
function measureCell(origID, imgName, base, cellNo, rx, ry, dx, dy) {
	tab = "\t";
	selectImage(origID);
	getDimensions(w, h, nc, nz, nt);
	run("Select None");

	// ---- processed copy (32-bit): smoothing + background flattening inside the ROI ----
	run("Duplicate...", "title=pa_work");
	workID = getImageID();
	run("32-bit");
	getStatistics(a, meanAll);
	if (sigSmUm > 0) run("Gaussian Blur...", "sigma=" + (sigSmUm / pxUm));
	if (sigBgUm > 0) {
		sb = sigBgUm / pxUm;
		newImage("pa_mask", "32-bit black", w, h, 1);
		maskID = getImageID();
		makeSelection("polygon", rx, ry);
		run("Add...", "value=1");
		run("Select None");
		imageCalculator("Multiply create 32-bit", workID, maskID);
		numID = getImageID();
		run("Gaussian Blur...", "sigma=" + sb);
		selectImage(maskID);
		run("Gaussian Blur...", "sigma=" + sb);
		imageCalculator("Divide create 32-bit", numID, maskID);     // masked local mean = background
		bgID = getImageID();
		run("Min...", "value=" + Math.max(meanAll * 0.001, 0.000001));
		imageCalculator("Divide 32-bit", workID, bgID);             // work = work / background
		selectImage(numID); close();
		selectImage(maskID); close();
		selectImage(bgID); close();
	}
	selectImage(workID);
	makeSelection("polygon", rx, ry);
	getStatistics(roiArea, roiMean, roiMin, roiMax, roiSD);
	run("Select None");
	minProm = promK * roiSD;

	// ---- place the linescans inside the ROI ----
	selectImage(origID);
	makeSelection("polygon", rx, ry);
	getSelectionBounds(bx, by, bw, bh);
	lenPx = lineLenUm / pxUm;
	nFound = makeLines(dx, dy, lenPx, nLines, bx, by, bw, bh);
	run("Select None");
	if (nFound == 0) {
		selectImage(workID); close();
		showMessage("ROI too small", "No linescan of " + lineLenUm + " um fits completely into this ROI.\nDraw a larger ROI or reduce the linescan length.");
		return false;
	}
	if (nFound < nLines) print("  Cell " + cellNo + ": only " + nFound + " of " + nLines + " linescans of " + lineLenUm + " um fit into the ROI.");

	// ---- profiles, peaks (bands) and valleys (gaps) ----
	nS = floor(lenPx) + 1;                              // 1 sample per pixel
	cap = floor(nS / 2) + 2;
	prof = newArray(nS);
	neg = newArray(nS);
	bandW = newArray(nFound * cap); bandD = newArray(nFound * cap);
	gapW = newArray(nFound * cap); gapD = newArray(nFound * cap);
	bandX = newArray(nFound * cap); bandY = newArray(nFound * cap);
	gapX = newArray(nFound * cap); gapY = newArray(nFound * cap);
	nB = 0; nG = 0; nBD = 0; nGD = 0;
	bandRows = ""; gapRows = "";
	selectImage(workID);
	for (li = 0; li < nFound; li++) {
		for (s = 0; s < nS; s++) {
			prof[s] = getPixel(lnX1[li] + dx * s - 0.5, lnY1[li] + dy * s - 0.5);
			neg[s] = -prof[s];
		}
		// bands
		findPeaks(prof, nS, minProm);
		for (k = 0; k < pkN; k++) {
			dist = NaN;
			if (k > 0) {
				dist = (pkIdx[k] - pkIdx[k - 1]) * pxUm;
				bandD[nBD] = dist; nBD++;
			}
			bandW[nB] = pkW[k] * pxUm;
			bandX[nB] = lnX1[li] + dx * pkIdx[k]; bandY[nB] = lnY1[li] + dy * pkIdx[k];
			nB++;
			bandRows = bandRows + imgName + tab + cellNo + tab + (li + 1) + tab + (k + 1) + tab + d2s(pkIdx[k] * pxUm, 4) + tab
				+ d2s(pkW[k] * pxUm, 4) + tab + d2s(pkProm[k], 4) + tab + d2s(pkVal[k], 4) + tab + d2s(dist, 4) + "\n";
		}
		// gaps
		findPeaks(neg, nS, minProm);
		for (k = 0; k < pkN; k++) {
			dist = NaN;
			if (k > 0) {
				dist = (pkIdx[k] - pkIdx[k - 1]) * pxUm;
				gapD[nGD] = dist; nGD++;
			}
			gapW[nG] = pkW[k] * pxUm;
			gapX[nG] = lnX1[li] + dx * pkIdx[k]; gapY[nG] = lnY1[li] + dy * pkIdx[k];
			nG++;
			gapRows = gapRows + imgName + tab + cellNo + tab + (li + 1) + tab + (k + 1) + tab + d2s(pkIdx[k] * pxUm, 4) + tab
				+ d2s(pkW[k] * pxUm, 4) + tab + d2s(pkProm[k], 4) + tab + d2s(-pkVal[k], 4) + tab + d2s(dist, 4) + "\n";
		}
	}
	selectImage(workID); close();

	// ---- statistics ----
	mBW = meanOf(bandW, nB); sBW = sdOf(bandW, nB);
	mGW = meanOf(gapW, nG);  sGW = sdOf(gapW, nG);
	mBD = meanOf(bandD, nBD); sBD = sdOf(bandD, nBD);
	mGD = meanOf(gapD, nGD);  sGD = sdOf(gapD, nGD);
	spacing = mBW + mGW;
	angle = Math.atan2(dy, dx) * 180 / PI;

	// ---- write results (appended, so nothing is lost if the macro is stopped) ----
	sumHeader = "Image" + tab + "Cell" + tab + "N linescans" + tab + "Linescan length [um]" + tab + "Linescan angle [deg]" + tab
		+ "ROI area [um^2]" + tab + "Pixel size [um]" + tab + "Smoothing sigma [um]" + tab + "Flattening sigma [um]" + tab
		+ "Min prominence [x SD]" + tab + "N bands" + tab + "Mean band width [um]" + tab + "SD band width [um]" + tab
		+ "N gaps" + tab + "Mean gap width [um]" + tab + "SD gap width [um]" + tab
		+ "N band-band distances" + tab + "Mean band-band distance [um]" + tab + "SD band-band distance [um]" + tab
		+ "N gap-gap distances" + tab + "Mean gap-gap distance [um]" + tab + "SD gap-gap distance [um]" + tab
		+ "Mean spacing (band+gap width) [um]";
	sumRow = imgName + tab + cellNo + tab + nFound + tab + d2s(lineLenUm, 2) + tab + d2s(angle, 1) + tab
		+ d2s(roiArea, 2) + tab + d2s(pxUm, 4) + tab + d2s(sigSmUm, 2) + tab + d2s(sigBgUm, 1) + tab + d2s(promK, 2) + tab
		+ nB + tab + d2s(mBW, 4) + tab + d2s(sBW, 4) + tab
		+ nG + tab + d2s(mGW, 4) + tab + d2s(sGW, 4) + tab
		+ nBD + tab + d2s(mBD, 4) + tab + d2s(sBD, 4) + tab
		+ nGD + tab + d2s(mGD, 4) + tab + d2s(sGD, 4) + tab + d2s(spacing, 4);
	pkHeader = "Image" + tab + "Cell" + tab + "Linescan" + tab + "No. on linescan" + tab + "Position on linescan [um]" + tab
		+ "Width [um]" + tab + "Prominence" + tab + "Peak intensity" + tab + "Distance to previous [um]";
	bandsPath = outDir + "Pattern_Analysis_Bands.txt";
	gapsPath = outDir + "Pattern_Analysis_Gaps.txt";
	summaryPath = outDir + "Pattern_Analysis_SUMMARY.txt";
	if (!File.exists(summaryPath)) File.append(sumHeader, summaryPath);
	if (!File.exists(bandsPath)) File.append(pkHeader, bandsPath);
	if (!File.exists(gapsPath)) File.append(replace(pkHeader, "Peak intensity", "Valley intensity"), gapsPath);
	File.append(sumRow, summaryPath);
	if (nB > 0) File.append(substring(bandRows, 0, lengthOf(bandRows) - 1), bandsPath);
	if (nG > 0) File.append(substring(gapRows, 0, lengthOf(gapRows) - 1), gapsPath);

	// ---- overlay image (QC) + mark the cell on the image on screen ----
	cellTag = base + "_cell" + cellNo;
	if (saveOverlays) {
		selectImage(origID);
		run("Select None");
		run("Duplicate...", "title=pa_overlay");
		ovID = getImageID();
		makeSelection("polygon", rx, ry);
		run("Add Selection...", "stroke=yellow width=2");
		saveAs("Selection", outDir + cellTag + ".roi");
		run("Select None");
		selectImage(ovID);
		setLineWidth(1);
		setColor("yellow");
		for (li = 0; li < nFound; li++)
			Overlay.drawLine(lnX1[li], lnY1[li], lnX2[li], lnY2[li]);
		Overlay.add;
		setLineWidth(2);
		setColor("green");
		for (k = 0; k < nB; k++) Overlay.drawEllipse(bandX[k] - 1.5, bandY[k] - 1.5, 3, 3);
		Overlay.add;
		setColor("cyan");
		for (k = 0; k < nG; k++) Overlay.drawEllipse(gapX[k] - 1.5, gapY[k] - 1.5, 3, 3);
		Overlay.add;
		Overlay.show;
		run("Flatten");
		saveAs("PNG", outDir + cellTag + "_overlay.png");
		close();
		selectImage(ovID);
		close();
	}
	selectImage(origID);
	makeSelection("polygon", rx, ry);
	run("Add Selection...", "stroke=yellow width=2");
	run("Select None");

	print("Cell " + cellNo + " of " + imgName + ": " + nFound + " linescans | bands " + nB + ", width " + d2s(mBW, 3) + " +/- " + d2s(sBW, 3)
		+ " um | gaps " + nG + ", width " + d2s(mGW, 3) + " +/- " + d2s(sGW, 3) + " um | band-band distance " + d2s(mBD, 3)
		+ " +/- " + d2s(sBD, 3) + " um | spacing " + d2s(spacing, 3) + " um");
	return true;
}

// place n random linescans of length lenPx (direction dx,dy) completely inside the active selection.
// Fills lnX1.. and returns the number found. Positions are in pixel coordinates.
function makeLines(dx, dy, lenPx, n, bx, by, bw, bh) {
	lnX1 = newArray(n); lnY1 = newArray(n); lnX2 = newArray(n); lnY2 = newArray(n);
	count = 0;
	tries = 0;
	while (count < n && tries < 200000) {
		tries++;
		cx = bx + random() * bw;
		cy = by + random() * bh;
		x1 = cx - dx * lenPx / 2; y1 = cy - dy * lenPx / 2;
		x2 = cx + dx * lenPx / 2; y2 = cy + dy * lenPx / 2;
		if (selectionContains(x1, y1)) {
			if (selectionContains(x2, y2)) {
				if (lineInside(x1, y1, x2, y2)) {
					lnX1[count] = x1; lnY1[count] = y1; lnX2[count] = x2; lnY2[count] = y2;
					count++;
				}
			}
		}
	}
	return count;
}

// true if every 2nd pixel along the line lies inside the active selection (ROIs can be concave)
function lineInside(x1, y1, x2, y2) {
	len = Math.sqrt((x2 - x1) * (x2 - x1) + (y2 - y1) * (y2 - y1));
	n = Math.ceil(len / 2);
	for (s = 1; s < n; s++) {
		t = s / n;
		if (!selectionContains(x1 + t * (x2 - x1), y1 + t * (y2 - y1))) return false;
	}
	return true;
}

// Equivalent of MATLAB findpeaks(y) with a minimum prominence.
// Sets pkN, pkIdx (sample index), pkVal, pkProm and pkW (width at half prominence, in samples).
function findPeaks(y, n, minProm) {
	cap = floor(n / 2) + 2;
	pkN = 0;
	pkIdx = newArray(cap); pkVal = newArray(cap); pkProm = newArray(cap); pkW = newArray(cap);
	i = 1;
	while (i < n - 1) {
		if (y[i] > y[i - 1]) {
			j = i;                                       // walk over a flat top
			while (j < n - 1) {
				if (y[j + 1] != y[j]) break;
				j++;
			}
			if (j < n - 1) {
				if (y[j + 1] < y[j]) {
					k = floor((i + j) / 2);
					v = y[k];
					// prominence: lowest point on each side before the signal gets higher than the peak
					lmin = v; l = k - 1;
					while (l >= 0) {
						if (y[l] > v) break;
						if (y[l] < lmin) lmin = y[l];
						l--;
					}
					lb = l + 1;
					rmin = v; r = k + 1;
					while (r < n) {
						if (y[r] > v) break;
						if (y[r] < rmin) rmin = y[r];
						r++;
					}
					rb = r - 1;
					prom = v - Math.max(lmin, rmin);
					if (prom >= minProm) {
						level = v - prom / 2;
						l = k - 1;                       // crossing of the half-prominence level, left
						while (l > lb) {
							if (y[l] <= level) break;
							l--;
						}
						if (y[l] > level) xl = l;
						else xl = l + (level - y[l]) / (y[l + 1] - y[l]);
						r = k + 1;                       // ... and right
						while (r < rb) {
							if (y[r] <= level) break;
							r++;
						}
						if (y[r] > level) xr = r;
						else xr = r - (level - y[r]) / (y[r - 1] - y[r]);
						pkIdx[pkN] = k; pkVal[pkN] = v; pkProm[pkN] = prom; pkW[pkN] = xr - xl;
						pkN++;
					}
				}
			}
			i = j + 1;
		} else {
			i++;
		}
	}
}

function meanOf(a, n) {
	if (n < 1) return NaN;
	s = 0;
	for (i = 0; i < n; i++) s += a[i];
	return s / n;
}

function sdOf(a, n) {
	if (n < 2) return NaN;
	m = meanOf(a, n);
	s = 0;
	for (i = 0; i < n; i++) s += (a[i] - m) * (a[i] - m);
	return Math.sqrt(s / (n - 1));
}
