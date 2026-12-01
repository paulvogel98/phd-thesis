// ============================================================================
//  VND7_1b_Carve_Protoplasts.ijm      (version B of VND7_1_Carve_Protoplasts.ijm)
//  Carve single protoplasts out of 3D (Z x 2-channel) stacks of a SlideBook file.
//
//  What is new in B
//   - Every carved ball is CUT OUT (set to 0 in all channels) of the Z-stack window,
//     so you see in the stack which cells are already done. The max projection is
//     not touched. The cells are carved from an untouched copy of the series
//     (temporary file), so a cell that overlaps an earlier one still keeps all of
//     its data in the saved file.
//   - Auto contrast ("Auto" of Brightness/Contrast, every channel) on the max
//     projection AND the Z-stack. Display only: pixel values never change, and the
//     saved cells keep the display range chosen in the settings dialog.
//   - The dialogs sit in a reserved column at the right edge of the screen and the
//     two image windows are sized to leave that column free, so nothing sticks out.
//
//  Workflow
//   1. Pick the .sld (or any Bio-Formats readable) file and an output folder.
//   2. Every series is checked from metadata only; series without a Z-stack and
//      >= 2 channels (= probably a max projection) are skipped automatically.
//   3. Each remaining series is opened ALONE (the 10 GB file is never loaded as
//      a whole): max projection on the left, composite Z-stack in the middle.
//      You are asked whether to analyze it.
//   4. Scroll the Z-stack to the EQUATORIAL plane of a protoplast, draw an ellipse
//      around it, choose an action in the little dialog and press OK.
//   5. The ROI is turned into a 3D ellipsoid ("ball"):
//        - centre x,y  = centroid of your ROI, centre z = the current slice
//        - in-plane semi-axes a,b (+ angle) = best-fit ellipse of your ROI
//        - z semi-axis c = z-stretch * sqrt(a*b), in um, using the Z step read
//          from the file metadata (taken from the opened image's calibration; asks
//          only if it is missing) so the ball is round in real space.
//      Channel 1 is shown cyan, channel 2 magenta (also in the saved cells).
//      Everything outside the ball is set to 0 in ALL channels, the result is
//      cropped to the ball's bounding box and saved as an own .tif.
//   Outputs (in the output folder) - same names as version A, so the two versions
//   can be mixed and a session can be resumed with either of them
//      <file>__<series>__cellNN.tif   composite hyperstack, equator slice active
//      <file>__<series>__overview.tif/.png   max projection with every carved ROI
//      carve_log.csv                  geometry of every carved ball
//      _carve_progress.txt            which series were handled (for resuming)
//   Temporary: <temp folder>/_vnd7_carve_source.tif (untouched copy of the open
//   series, ~size of the series, deleted when the macro ends).
// ============================================================================
requires("1.53k");

var UM = fromCharCode(181) + "m";
var PROGRESS_FILE = "_carve_progress.txt";
var LOG_FILE = "carve_log.csv";
var DLG_W = 500;      // width reserved at the right screen edge for the dialogs

// ----------------------------- start-up dialogs -----------------------------
inPath = File.openDialog("Select the SlideBook (.sld) / image file");
outDir = getDirectory("Choose the OUTPUT folder for the carved protoplasts");

AUTO_WIN = "Auto-contrast every channel (like the Auto button)";
SAME_WIN = "Same as the saved cells (see below)";
FIXED_SAVE = "Same fixed range for all channels (min/max below)";
STORED_SAVE = "As stored in the file (differs per channel)";

Dialog.create("Carve protoplasts: settings");
Dialog.addNumber("Z-stretch of the ball", 1.0, 2, 5, "x   (z semi-axis = stretch * sqrt(a*b))");
Dialog.addNumber("Enlarge / shrink ball by", 0, 0, 4, "%");
Dialog.addNumber("XY pixel size override (0 = file metadata)", 0.325, 4, 8, UM + "/px");
Dialog.addCheckbox("Crop output in Z to the ball (else keep all slices)", true);
Dialog.addChoice("Display range of the two windows (display only)", newArray(AUTO_WIN, SAME_WIN), AUTO_WIN);
Dialog.addChoice("Display range stored in the saved cells", newArray(FIXED_SAVE, STORED_SAVE), FIXED_SAVE);
Dialog.addNumber("Fixed display range: min", 0, 0, 7, "");
Dialog.addNumber("Fixed display range: max", 65535, 0, 7, "(display only, pixel values never change)");
Dialog.addCheckbox("Skip series already handled in an earlier session", true);
Dialog.show();
zStretch = Dialog.getNumber();
growPct = Dialog.getNumber();
xyOverride = Dialog.getNumber();
cropZ = Dialog.getCheckbox();
winMode = Dialog.getChoice();
saveMode = Dialog.getChoice();
rangeMin = Dialog.getNumber();
rangeMax = Dialog.getNumber();
skipDone = Dialog.getCheckbox();
winAuto = (winMode == AUTO_WIN);
fixedRange = (saveMode == FIXED_SAVE);
grow = 1 + growPct / 100;

sldBase = File.getNameWithoutExtension(inPath);
progressPath = outDir + PROGRESS_FILE;
logPath = outDir + LOG_FILE;
srcPath = getDirectory("temp") + "_vnd7_carve_source.tif";
if (!File.exists(logPath))
	File.saveString("file,series_index,series_name,cell,output_file,cx_px,cy_px,equator_z,semi_a_um,semi_b_um,semi_z_um,angle_deg,voxel_xy_um,voxel_z_um,z_first,z_last\n", logPath);
doneText = "";
if (File.exists(progressPath)) doneText = "\n" + File.openAsString(progressPath);

// ------------------------ read series info (metadata only) ------------------
run("Bio-Formats Macro Extensions");
Ext.setId(inPath);
Ext.getSeriesCount(nSeries);
sName = newArray(nSeries);
sZ = newArray(nSeries);
sC = newArray(nSeries);
sT = newArray(nSeries);
for (i = 0; i < nSeries; i++) {
	Ext.setSeries(i);
	Ext.getSeriesName(nm);
	Ext.getSizeZ(v); sZ[i] = v;
	Ext.getSizeC(v); sC[i] = v;
	Ext.getSizeT(v); sT[i] = v;
	sName[i] = nm;
}
Ext.close();
print("\\Clear");
print("File: " + inPath + "  (" + nSeries + " series)");

// --------------------------------- main loop --------------------------------
quitAll = false;
totalCells = 0;
for (i = 0; i < nSeries && !quitAll; i++) {
	key = sldBase + "|" + i;
	label = "series " + (i + 1) + "/" + nSeries + " '" + sName[i] + "'";
	if (skipDone && indexOf(doneText, "\n" + key + "\n") >= 0) {
		print("Skip " + label + ": handled in an earlier session");
		continue;
	}
	if (sZ[i] < 2 || sC[i] < 2) {
		print("Skip " + label + ": Z=" + sZ[i] + ", C=" + sC[i] + " (probably a projection)");
		continue;
	}
	if (sT[i] > 1) {
		print("Skip " + label + ": time series (T=" + sT[i] + ") not supported");
		continue;
	}

	safeSld = safeName(sldBase);
	safeSeries = safeName(sName[i]);
	stem = safeSld + "__" + safeSeries;

	// open this series only
	run("Bio-Formats Importer", "open=[" + inPath + "] color_mode=Composite view=Hyperstack stack_order=XYCZT series_" + (i + 1));
	rename("Z-stack");
	stackID = getImageID();
	getDimensions(W, H, nC, nZ, nT);

	// voxel size = the calibration Bio-Formats sets from the file's metadata
	// (physical size X/Y/Z); if that is missing/unusable you are asked.
	getVoxelSize(vw, vh, vd, unit);
	f = unitToUm(unit);
	vw = vw * f;
	vd = vd * f;
	voxSrc = "file metadata";
	if (vw <= 0 || vd <= 0) {
		Dialog.create("Voxel size not found in metadata for " + sName[i]);
		Dialog.addNumber("XY pixel size", 1.3, 4, 8, UM);
		Dialog.addNumber("Z step", 2, 4, 8, UM);
		Dialog.show();
		vw = Dialog.getNumber();
		vd = Dialog.getNumber();
		voxSrc = "typed in";
		run("Properties...", "channels=" + nC + " slices=" + nZ + " frames=1 unit=micron pixel_width=" + vw + " pixel_height=" + vw + " voxel_depth=" + vd);
	}
	xySrc = voxSrc;
	if (xyOverride > 0) {
		// wrong objective calibration in the file: set XY by hand, keep the Z step
		print("  XY pixel size: file says " + d2s(vw, 4) + ", overridden to " + xyOverride + " " + UM);
		vw = xyOverride;
		xySrc = "OVERRIDDEN";
		run("Properties...", "channels=" + nC + " slices=" + nZ + " frames=1 unit=micron pixel_width=" + vw + " pixel_height=" + vw + " voxel_depth=" + vd);
	}
	vox = d2s(vw, 3) + " x " + d2s(vw, 3) + " x " + d2s(vd, 3) + " " + UM;
	voxNote = "(XY: " + xySrc + ", Z step: " + voxSrc + ")";
	print("Open " + label + ": " + W + "x" + H + ", Z=" + nZ + ", C=" + nC + ", voxel " + vox + " " + voxNote);

	// max projection + z-stack; channel 1 cyan, channel 2 magenta
	applyLuts(stackID, nC);
	selectImage(stackID);
	run("Z Project...", "projection=[Max Intensity]");
	rename("Max projection");
	mipID = getImageID();
	applyLuts(mipID, nC);
	// display range of the SAVED cells (never touches pixel values): the same fixed
	// range for every channel, or whatever the file stores (SlideBook: per channel)
	if (fixedRange) setRangeAll(stackID, nC, rangeMin, rangeMax);
	copyDisplayRange(stackID, mipID, nC);

	// untouched copy of this series: the cells are carved from it, so balls cut out
	// of the Z-stack window below never remove data from a later, overlapping cell.
	// (saveAs renames the window, so it gets its name back)
	selectImage(stackID);
	saveAs("Tiff", srcPath);
	rename("Z-stack");
	selectImage(stackID);
	Stack.setSlice(round(nZ / 2));

	// working windows: auto contrast every channel (display only)
	if (winAuto) {
		autoContrastAll(mipID, nC);
		autoContrastAll(stackID, nC);
	}
	layoutWindows(mipID, stackID, W, H);

	// ask whether to analyze
	choice = askAnalyze(label, nZ, nC, vox, voxNote);
	if (choice == "quit") { quitAll = true; closeIfOpen(mipID); closeIfOpen(stackID); break; }
	if (choice == "skip") {
		File.append(key, progressPath);
		closeIfOpen(mipID); closeIfOpen(stackID);
		continue;
	}

	// cell loop
	setTool("elliptical");
	cellN = 0;
	seriesCells = 0;
	fontSize = maxOf(12, round(W / 50));
	while (isOpen(stackID)) {
		Dialog.createNonBlocking("Carve cells - " + sName[i]);
		Dialog.addMessage("1) Scroll the Z-STACK (middle window) to the\n" +
			"    equatorial plane of a protoplast.\n" +
			"2) Draw an ELLIPSE around it on the Z-STACK.\n" +
			"3) Pick an action and press OK.\n" +
			"A carved cell is cut out of the Z-stack (not out\n" +
			"of the max projection), so you see what is done.\n" +
			"Voxel: " + vox + "\n" + voxNote + "\n" +
			"Cells carved from this series so far: " + seriesCells);
		Dialog.addRadioButtonGroup("Action",
			newArray("Carve this cell, then draw the next one",
				"Carve this cell, then go to the next image",
				"No (more) cells here - go to the next image",
				"Quit macro"), 4, 1, "Carve this cell, then draw the next one");
		placeDialog();
		Dialog.show();
		action = Dialog.getRadioButton();
		if (startsWith(action, "Quit")) { quitAll = true; break; }
		if (startsWith(action, "No")) break;

		// ---- carve ----
		if (!isOpen(stackID)) break;
		selectImage(stackID);
		if (selectionType() == -1) {
			showMessage("No ROI", "There is no selection on the Z-stack window.\nDraw the ellipse on the Z-STACK and try again.");
			continue;
		}
		Stack.getPosition(ch, zc, fr);
		run("Set Measurements...", "centroid fit redirect=None decimal=4");
		List.setMeasurements;
		cx = List.getValue("X") / vw;
		cy = List.getValue("Y") / vw;
		semiA = List.getValue("Major") / 2 * grow;
		semiB = List.getValue("Minor") / 2 * grow;
		ang = List.getValue("Angle");
		semiZ = zStretch * sqrt(semiA * semiB);
		getSelectionCoordinates(roiX, roiY);

		// carve from the untouched copy (hidden, batch mode only for this step)
		setBatchMode(true);
		open(srcPath);
		srcID = getImageID();
		cellID = carveCell(srcID, cx, cy, semiA, semiB, ang, semiZ, zc, vw, vd, cropZ);
		if (cellID != 0) {
			// unique file name
			cellN++;
			base = stem + "__cell";
			while (File.exists(outDir + base + IJ.pad(cellN, 2) + ".tif")) cellN++;
			outName = base + IJ.pad(cellN, 2) + ".tif";
			selectImage(cellID);
			z1 = parseInt(Property.get("z_first"));
			z2 = parseInt(Property.get("z_last"));
			saveAs("Tiff", outDir + outName);
			close();
		}
		selectImage(srcID);
		close();
		setBatchMode(false);
		if (cellID == 0) { showMessage("Carve failed", "The selection is too small."); continue; }

		totalCells++;
		seriesCells++;
		File.append(sldBase + "," + i + ",\"" + sName[i] + "\"," + cellN + "," + outName + "," + d2s(cx, 1) + "," + d2s(cy, 1) + "," + zc + "," +
			d2s(semiA, 2) + "," + d2s(semiB, 2) + "," + d2s(semiZ, 2) + "," + d2s(ang, 1) + "," + vw + "," + vd + "," + z1 + "," + z2, logPath);
		print("  carved " + outName + "  (a=" + d2s(semiA, 1) + ", b=" + d2s(semiB, 1) + ", c=" + d2s(semiZ, 1) + " " + UM + ", equator z=" + zc + ")");

		// cut the ball out of the Z-stack window (display copy only; the saved cell
		// and the max projection are not affected)
		cutBall(stackID, cx, cy, semiA, semiB, ang, semiZ, zc, vw, vd);

		// mark the carved cell on both windows; the ROI is named like the file
		// (cellNN) so the overview image shows which number is which file
		cellTag = "cell" + IJ.pad(cellN, 2);
		markCell(stackID, roiX, roiY, cellTag, zc, fontSize);
		markCell(mipID, roiX, roiY, cellTag, 0, fontSize);

		if (startsWith(action, "Carve this cell, then go")) break;
	}

	if (seriesCells > 0 && isOpen(mipID)) saveOverview(mipID, outDir, stem);
	if (!quitAll) File.append(key, progressPath);
	closeIfOpen(mipID);
	closeIfOpen(stackID);
	run("Collect Garbage");
}

if (File.exists(srcPath)) File.delete(srcPath);
showMessage("Carving finished", totalCells + " protoplast(s) saved to\n" + outDir + "\n\nLog: " + LOG_FILE);


// ============================================================================
//  functions
// ============================================================================

// Carve an ellipsoid out of the hyperstack srcID. Returns the ID of the new
// (cropped, outside-zeroed) composite image, or 0 if too small.
//   cx, cy   centre in pixels      a, b    in-plane semi-axes (um, a >= b)
//   ang      major-axis angle (deg, ImageJ convention: counter-clockwise on screen)
//   c        z semi-axis (um)      zc      equatorial slice (1-based)
//   vw, vd   xy pixel size / z step (um)
function carveCell(srcID, cx, cy, a, b, ang, c, zc, vw, vd, cropZ) {
	selectImage(srcID);
	getDimensions(W, H, nC, nZ, nT);
	th = ang * PI / 180;
	aPx = a / vw;
	bPx = b / vw;
	if (aPx < 2 || bPx < 2) return 0;
	hx = sqrt(pow(aPx * cos(th), 2) + pow(bPx * sin(th), 2));
	hy = sqrt(pow(aPx * sin(th), 2) + pow(bPx * cos(th), 2));
	x0 = maxOf(0, floor(cx - hx - 1));
	y0 = maxOf(0, floor(cy - hy - 1));
	x1 = minOf(W, -floor(-(cx + hx + 1)));
	y1 = minOf(H, -floor(-(cy + hy + 1)));
	z1 = 1;
	z2 = nZ;
	if (cropZ) {
		z1 = maxOf(1, -floor(-(zc - c / vd)));
		z2 = minOf(nZ, floor(zc + c / vd));
	}
	makeRectangle(x0, y0, x1 - x0, y1 - y0);
	run("Duplicate...", "title=carved duplicate slices=" + z1 + "-" + z2);
	run("Remove Overlay");
	newID = getImageID();
	Property.set("z_first", z1);
	Property.set("z_last", z2);
	Property.set("equator_slice", zc - z1 + 1);
	Property.set("ball_semi_axes_um", "a=" + d2s(a, 2) + " b=" + d2s(b, 2) + " z=" + d2s(c, 2));

	ux = cx - x0;
	uy = cy - y0;
	dx = cos(th);
	dy = -sin(th);
	for (k = z1; k <= z2; k++) {
		kk = k - z1 + 1;
		s = 1 - pow((k - zc) * vd / c, 2);
		for (ch = 1; ch <= nC; ch++) {
			Stack.setPosition(ch, kk, 1);
			setColor(0);
			if (s <= 0 || sqrt(s) * minOf(aPx, bPx) < 0.5) {
				run("Select All");
				fill();
			} else {
				r = sqrt(s);
				A = aPx * r;
				makeEllipse(ux - A * dx, uy - A * dy, ux + A * dx, uy + A * dy, bPx / aPx);
				run("Make Inverse");
				fill();
			}
		}
	}
	run("Select None");
	Stack.setPosition(1, zc - z1 + 1, 1);
	return newID;
}

// The opposite of carveCell, on the open (visible) Z-stack: set the INSIDE of the
// same ellipsoid to 0 in all channels, in every slice the ball reaches, so the
// carved cell disappears from the stack. Same geometry as carveCell.
function cutBall(id, cx, cy, a, b, ang, c, zc, vw, vd) {
	selectImage(id);
	getDimensions(W, H, nC, nZ, nT);
	th = ang * PI / 180;
	aPx = a / vw;
	bPx = b / vw;
	dx = cos(th);
	dy = -sin(th);
	for (k = 1; k <= nZ; k++) {
		s = 1 - pow((k - zc) * vd / c, 2);
		if (s <= 0 || sqrt(s) * minOf(aPx, bPx) < 0.5) continue;
		A = aPx * sqrt(s);
		for (ch = 1; ch <= nC; ch++) {
			Stack.setPosition(ch, k, 1);
			makeEllipse(cx - A * dx, cy - A * dy, cx + A * dx, cy + A * dy, bPx / aPx);
			setColor(0);
			fill();
		}
	}
	run("Select None");
	Stack.setPosition(1, zc, 1);
}

// Dialogs go into the column reserved at the right edge of the screen
function placeDialog() {
	Dialog.setLocation(maxOf(0, screenWidth - DLG_W), 40);
}

// "Analyze this image?" (non-blocking, so you can look at the images first)
function askAnalyze(label, nZ, nC, vox, voxNote) {
	Dialog.createNonBlocking("Analyze this image?");
	Dialog.addMessage(label + "\n" + nZ + " Z-slices, " + nC + " channels\nVoxel: " + vox + "\n" + voxNote +
		"\n(Look at it first - the windows stay usable.)");
	Dialog.addRadioButtonGroup("Analyze this image?",
		newArray("Yes - carve cells", "No - skip this image", "Quit macro"), 3, 1, "Yes - carve cells");
	placeDialog();
	Dialog.show();
	c = Dialog.getRadioButton();
	if (startsWith(c, "Yes")) return "yes";
	if (startsWith(c, "No")) return "skip";
	return "quit";
}

// Add the drawn outline plus a "cellNN" text label (centred on the ROI) to the
// overlay of image id. zpos > 0 pins both to that slice (Z-stack); 0 = all (MIP).
function markCell(id, xs, ys, tag, zpos, fontSize) {
	selectImage(id);
	makeSelection("polygon", xs, ys);
	Overlay.addSelection("yellow", 1);
	if (zpos > 0) Overlay.setPosition(0, zpos, 0);
	getSelectionBounds(bx, by, bw, bh);
	run("Select None");
	setFont("SansSerif", fontSize, "bold");
	makeText(tag, bx + bw / 2 - fontSize * 1.6, by + bh / 2 - fontSize / 2);
	Overlay.addSelection("yellow");
	if (zpos > 0) Overlay.setPosition(0, zpos, 0);
	Overlay.show;
	run("Select None");
}

// channel 1 = cyan, channel 2 = magenta, composite display
function applyLuts(id, nC) {
	selectImage(id);
	Stack.setDisplayMode("composite");
	Stack.setChannel(1);
	run("Cyan");
	if (nC >= 2) {
		Stack.setChannel(2);
		run("Magenta");
	}
	Stack.setChannel(1);
}

// "Auto" of Brightness/Contrast for every channel of image id (display only; for a
// Z-stack the current slice is used, so scroll first if it looks too dark/bright)
function autoContrastAll(id, nC) {
	selectImage(id);
	for (ch = 1; ch <= nC; ch++) {
		Stack.setChannel(ch);
		run("Enhance Contrast", "saturated=0.35");
	}
	Stack.setChannel(1);
}

// Save the max projection with the numbered ROIs: an overview .tif (the ROIs stay
// editable as overlay: Image > Overlay > To ROI Manager) and a flattened .png.
// Never overwrites: a second session on the same series gets _2, _3, ...
function saveOverview(mipID, outDir, stem) {
	selectImage(mipID);
	p = outDir + stem + "__overview";
	k = 1;
	pk = p;
	while (File.exists(pk + ".tif")) {
		k++;
		pk = p + "_" + k;
	}
	saveAs("Tiff", pk + ".tif");
	run("Flatten");
	saveAs("PNG", pk + ".png");
	close();
	print("  saved overview " + pk + ".tif / .png");
}

function setRangeAll(id, nC, lo, hi) {
	selectImage(id);
	for (ch = 1; ch <= nC; ch++) {
		Stack.setChannel(ch);
		setMinAndMax(lo, hi);
	}
	Stack.setChannel(1);
}

// copy each channel's display range from one image to another (the source is not touched)
function copyDisplayRange(fromID, toID, nC) {
	for (ch = 1; ch <= nC; ch++) {
		selectImage(fromID);
		Stack.setChannel(ch);
		getMinAndMax(a, b);
		selectImage(toID);
		Stack.setChannel(ch);
		setMinAndMax(a, b);
	}
	selectImage(fromID);
	Stack.setChannel(1);
	selectImage(toID);
	Stack.setChannel(1);
}

// MIP on the left, Z-stack next to it; both are zoomed so that they fit into the
// screen WITHOUT the column (DLG_W) reserved for the dialogs on the right
function layoutWindows(mipID, stackID, W, H) {
	maxW = (screenWidth - DLG_W) / 2 - 15;
	maxH = screenHeight - 220;
	fit = minOf(maxW / W, maxH / H) * 100;
	levels = newArray(12.5, 25, 33.3, 50, 66.7, 75, 100, 150, 200, 300, 400, 600);
	zoom = 12.5;
	for (k = 0; k < levels.length; k++)
		if (levels[k] <= fit) zoom = levels[k];
	selectImage(mipID);
	run("Set... ", "zoom=" + zoom + " x=" + (W / 2) + " y=" + (H / 2));
	setLocation(5, 5);
	wait(150);
	getLocationAndSize(x, y, ww, hh);
	selectImage(stackID);
	run("Set... ", "zoom=" + zoom + " x=" + (W / 2) + " y=" + (H / 2));
	setLocation(x + ww + 5, 5);
	wait(150);
}

function closeIfOpen(id) {
	if (isOpen(id)) {
		selectImage(id);
		close();
	}
}

// factor that converts the given calibration unit to micrometres (0 = unknown)
function unitToUm(unit) {
	if (unit == "micron" || unit == "microns" || unit == "um" || unit == UM || unit == "µm" ||
		unit == fromCharCode(956) + "m") return 1;
	if (unit == "nm" || unit == "nanometer") return 0.001;
	if (unit == "mm" || unit == "millimeter") return 1000;
	return 0;
}

function safeName(s) {
	return replace(s, "[^A-Za-z0-9_.+-]+", "_");
}
