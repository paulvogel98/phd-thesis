// Root_Xylem_Onset.ijm
// Interactive measurement of xylem onset along straightened Arabidopsis roots
// from large LIF tile scans (Fiji, Bio-Formats required).
//
// Per series in every .lif of a folder:
//   max-intensity projection over z -> skip option -> draw segmented line (tip first)
//   -> spline fit + straighten (default 200 um wide) -> place 4 points
//   (tip, protoxylem, metaxylem, mature metaxylem) -> save images + CSV row
//   -> "another root in this image?"
//
// Output (in <input folder>/analysis/):
//   root_measurements.csv                  one row per root (and per skipped series)
//   <lif>_S<nn>_root<k>_lowres.tif         downscaled composite (channels kept)
//   <lif>_S<nn>_root<k>_lowres.png         RGB quick-look with scale bar
//   <lif>_S<nn>_root<k>_line.roi           drawn segmented line (full-res MIP coordinates)
//   <lif>_S<nn>_root<k>_points.roi         the 4 points (straightened-image coordinates)
//   <lif>_S<nn>_root<k>_straightened_fullres.tif   (optional)

requires("1.53k");

// ---- global state (shared with functions) ----
var lineWidthUm = 200;
var downscale = 0.25;
var saveFullRes = false;
var resume = true;
var outDir = "";
var csvPath = "";
var mipID = 0;
var nCh = 1;
var pxUm = 1;
var lifName = "";
var lifBase = "";
var seriesIdx = 0;
var seriesName = "";

// ---- setup ----
run("Bio-Formats Macro Extensions");
inDir = getDirectory("Choose the folder containing the .lif files");

Dialog.create("Root xylem onset - settings");
Dialog.addNumber("Straighten line width (um):", 200);
Dialog.addNumber("Downscale factor for saved images (0-1):", 0.25, 2, 5, "");
Dialog.addCheckbox("Also save full-resolution straightened TIFF", false);
Dialog.addCheckbox("Skip series already listed in the CSV (resume)", true);
Dialog.show();
lineWidthUm = Dialog.getNumber();
downscale = Dialog.getNumber();
saveFullRes = Dialog.getCheckbox();
resume = Dialog.getCheckbox();
if (downscale <= 0 || downscale > 1) exit("Downscale factor must be between 0 and 1.");

outDir = inDir + "analysis" + File.separator;
File.makeDirectory(outDir);
csvPath = outDir + "root_measurements.csv";
if (!File.exists(csvPath)) {
	File.saveString("lif_file,series_index,series_name,root_number,status,pixel_size_um,line_width_um,root_length_um,"
		+ "tip_x_px,protoxylem_x_px,metaxylem_x_px,mature_metaxylem_x_px,"
		+ "tip_to_protoxylem_um,tip_to_metaxylem_um,tip_to_mature_metaxylem_um,metaxylem_minus_protoxylem_um,"
		+ "image_file\n", csvPath);
}

list = getFileList(inDir);
lifs = newArray(0);
for (i = 0; i < list.length; i++)
	if (endsWith(toLowerCase(list[i]), ".lif")) lifs = Array.concat(lifs, list[i]);
if (lifs.length == 0) exit("No .lif files found in\n" + inDir);
print("\\Clear");
print("Found " + lifs.length + " .lif file(s). Output: " + outDir);

// ---- main loop ----
for (f = 0; f < lifs.length; f++) {
	lifName = lifs[f];
	lifBase = substring(lifName, 0, lastIndexOf(lifName, "."));
	Ext.setId(inDir + lifName);
	Ext.getSeriesCount(nSeries);
	Ext.close();
	print("\n" + lifName + ": " + nSeries + " series");

	for (s = 1; s <= nSeries; s++) {
		seriesIdx = s;
		if (resume && alreadyDone(lifName, s)) {
			print("  series " + s + ": already in CSV, skipping");
			continue;
		}

		// open one series as composite hyperstack
		run("Bio-Formats Importer", "open=[" + inDir + lifName + "] autoscale color_mode=Composite view=Hyperstack stack_order=XYCZT series_" + s);
		origID = getImageID();
		title = getTitle();
		seriesName = title;
		p = indexOf(title, " - ");
		if (p >= 0) seriesName = substring(title, p + 3);

		getDimensions(w, h, nCh, nZ, nT);
		getPixelSize(unit, pw, ph);
		uf = unitToUm(unit);
		if (uf <= 0) {
			closeID(origID);
			exit("Series " + s + " of " + lifName + " has no usable spatial calibration (unit: '" + unit + "').");
		}
		pxUm = pw * uf;

		// max-intensity projection over z
		if (nZ > 1) {
			run("Z Project...", "projection=[Max Intensity]");
			mipID = getImageID();
			closeID(origID);
		} else {
			mipID = origID;
		}
		selectImage(mipID);
		rename(lifBase + "_S" + pad2(s) + "_MIP");
		if (nCh > 1) Stack.setDisplayMode("composite");
		autoContrast();

		// skip / process / quit
		Dialog.createNonBlocking("Series " + s + " of " + nSeries + " - " + lifName);
		Dialog.addMessage(seriesName + "\n" + w + " x " + h + " px, " + d2s(pxUm, 3) + " um/px, " + nCh + " ch, " + nZ + " z\n"
			+ "Inspect the image, then choose:");
		Dialog.addChoice("Action", newArray("Process this image", "Skip this image", "Quit macro"));
		Dialog.show();
		action = Dialog.getChoice();
		if (action == "Quit macro") {
			closeID(mipID);
			exit("Stopped by user.");
		}
		if (action == "Skip this image") {
			writeRow("skipped", 0, "", "", "", "", "", "");
			closeID(mipID);
			print("  series " + s + ": skipped");
			continue;
		}

		// roots in this image
		rootNum = 0;
		nMeasured = 0;
		do {
			rootNum++;
			res = processRoot(rootNum);
			if (res == "measured") nMeasured++;
			anotherRoot = getBoolean("Another root in this image?\n(" + nMeasured + " root(s) measured so far)");
		} while (anotherRoot);
		if (nMeasured == 0) writeRow("no_root_measured", 0, "", "", "", "", "", "");
		print("  series " + s + ": " + nMeasured + " root(s) measured");

		closeID(mipID);
		run("Collect Garbage");
	}
}
run("Line Width...", "line=1");
print("\nDone. Results: " + csvPath);
showMessage("Done", "All files processed.\n" + csvPath);


// =====================================================================
// Draw -> straighten -> place points -> save. Returns "measured" or "discarded".
function processRoot(rootNum) {
	base = lifBase + "_S" + pad2(seriesIdx) + "_root" + rootNum;
	lwPx = round(lineWidthUm / pxUm);

	// --- draw line, spline fit, straighten; repeat until accepted ---
	while (true) {
		selectImage(mipID);
		run("Select None");
		setTool("polyline");
		waitForUser("Draw root " + rootNum,
			"Draw a SEGMENTED LINE along the root, starting at the ROOT TIP.\n"
			+ "Click along the root; finish with a double-click (or right-click).\n"
			+ "Then click OK here.");
		st = selectionType();
		if (st != 6 && st != 7) {
			if (getBoolean("No segmented/freehand line found.\nTry again?  (No = no root to measure here)")) continue;
			return "discarded";
		}
		saveAs("Selection", outDir + base + "_line.roi");
		run("Fit Spline");
		getSelectionCoordinates(lx, ly);
		len = 0;
		for (i = 1; i < lx.length; i++)
			len += sqrt(pow((lx[i] - lx[i - 1]) * pxUm, 2) + pow((ly[i] - ly[i - 1]) * pxUm, 2));

		run("Line Width...", "line=" + lwPx);
		run("Straighten...", "title=straightened line=" + lwPx + " process");
		strID = getImageID();
		getDimensions(sw, sh, sc, sz, stt);
		if (sc != nCh) {
			exit("Straighten returned " + sc + " channels instead of " + nCh + ".");
		}
		rename(base + "_straightened");
		if (nCh > 1) Stack.setDisplayMode("composite");
		autoContrast();

		Dialog.createNonBlocking("Check straightening - root " + rootNum);
		Dialog.addMessage("Straightened: " + sw + " x " + sh + " px; traced length " + d2s(len, 0) + " um");
		Dialog.addChoice("Action", newArray("Accept", "Redraw line", "Discard this root"));
		Dialog.show();
		a = Dialog.getChoice();
		if (a == "Accept") break;
		closeID(strID);
		if (a == "Discard this root") return "discarded";
	}

	// keep accepted line visible on the MIP so finished roots are recognisable
	selectImage(mipID);
	Overlay.addSelection("yellow", 3);
	Overlay.show;
	run("Select None");

	// --- place 4 points on the straightened root ---
	while (true) {
		selectImage(strID);
		run("Select None");
		setTool("multipoint");
		waitForUser("Place 4 points - root " + rootNum,
			"Click in this order on the straightened root:\n"
			+ "  1. Root tip\n"
			+ "  2. Start of protoxylem\n"
			+ "  3. Start of metaxylem\n"
			+ "  4. Start of MATURE metaxylem (two fully established strands)\n"
			+ "Then click OK here.");
		msg = "No points found.";
		if (selectionType() == 10) {
			getSelectionCoordinates(px, py);
			if (px.length == 4) {
				d1 = abs(px[1] - px[0]) * pxUm;
				d2 = abs(px[2] - px[0]) * pxUm;
				d3 = abs(px[3] - px[0]) * pxUm;
				if (d1 <= d2 && d2 <= d3) break;
				if (getBoolean("Distances from the tip are not increasing:\n"
					+ "  protoxylem " + d2s(d1, 0) + " um, metaxylem " + d2s(d2, 0) + " um, mature " + d2s(d3, 0) + " um\n"
					+ "Keep these points anyway?")) break;
				continue;
			}
			msg = "Found " + px.length + " points, expected 4.";
		}
		if (!getBoolean(msg + "\nTry again?  (No = discard this root)")) {
			closeID(strID);
			return "discarded";
		}
	}
	saveAs("Selection", outDir + base + "_points.roi");
	selectImage(strID);
	run("Select None");

	// --- save images ---
	selectImage(strID);
	lw = round(sw * downscale);
	lh = round(sh * downscale);
	run("Scale...", "x=" + downscale + " y=" + downscale + " width=" + lw + " height=" + lh
		+ " interpolation=Bilinear average process create title=" + base + "_lowres");
	lowID = getImageID();
	if (nCh > 1) Stack.setDisplayMode("composite");
	autoContrast();
	saveAs("Tiff", outDir + base + "_lowres.tif");

	run("Stack to RGB");
	rgbID = getImageID();
	sb = 500;
	if (len < 2000) sb = 100;
	run("Scale Bar...", "width=" + sb + " height=3 font=12 color=White background=None location=[Lower Right] bold");
	saveAs("PNG", outDir + base + "_lowres.png");
	closeID(rgbID);
	closeID(lowID);

	if (saveFullRes) {
		selectImage(strID);
		saveAs("Tiff", outDir + base + "_straightened_fullres.tif");
	}
	closeID(strID);

	// --- CSV ---
	writeRow("measured", rootNum, d2s(len, 1),
		d2s(px[0], 1) + "," + d2s(px[1], 1) + "," + d2s(px[2], 1) + "," + d2s(px[3], 1),
		d2s(d1, 2), d2s(d2, 2), d2s(d3, 2), d2s(d2 - d1, 2));
	return "measured";
}

// status, root number, length, "x0,x1,x2,x3", d1, d2, d3, d2-d1
// (image_file is derived from the root number)
function writeRow(status, rootNum, len, xs, dPX, dMX, dMat, dDiff) {
	if (xs == "") xs = ",,,";
	img = "";
	if (status == "measured")
		img = lifBase + "_S" + pad2(seriesIdx) + "_root" + rootNum + "_lowres.tif";
	qLif = csvQ(lifName);
	qSeries = csvQ(seriesName);
	qImg = csvQ(img);
	row = "" + qLif + "," + seriesIdx + "," + qSeries + "," + rootNum + "," + status + ","
		+ d2s(pxUm, 4) + "," + lineWidthUm + "," + len + "," + xs + ","
		+ dPX + "," + dMX + "," + dMat + "," + dDiff + "," + qImg;
	File.append(row, csvPath);
}

function alreadyDone(name, s) {
	if (!File.exists(csvPath)) return false;
	txt = File.openAsString(csvPath);
	if (indexOf(txt, "\n" + csvQ(name) + "," + s + ",") >= 0) return true;
	return false;
}

function csvQ(s) {
	return "\"" + replace(s, "\"", "\"\"") + "\"";
}

function pad2(n) {
	if (n < 10) return "0" + n;
	return "" + n;
}

function closeID(id) {
	if (isOpen(id)) {
		selectImage(id);
		close();
	}
}

// display-only contrast, per channel: B&C "Reset" (display range = min/max of the pixel data)
function autoContrast() {
	getDimensions(w, h, c, z, t);
	for (i = 1; i <= c; i++) {
		if (c > 1) Stack.setChannel(i);
		resetMinAndMax();
	}
	if (c > 1) Stack.setChannel(1);
}

// multiplier to convert the image's pixel unit to um; -1 if unusable
function unitToUm(u) {
	u = toLowerCase(u);
	if (u == "micron" || u == "microns" || u == "um") return 1;
	if (lengthOf(u) == 2 && endsWith(u, "m")) {
		if (charCodeAt(u, 0) > 127) return 1; // micro sign + m
	}
	if (u == "mm") return 1000;
	if (u == "nm") return 0.001;
	if (u == "cm") return 10000;
	if (u == "m") return 1000000;
	return -1;
}
