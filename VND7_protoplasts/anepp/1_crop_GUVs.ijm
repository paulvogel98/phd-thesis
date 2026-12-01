/*
 * ============================================================================
 *  1_crop_GUVs.ijm  --  Crop single protoplasts (or GUVs) out of a Leica .lif file
 * ============================================================================
 *  README
 *  ------
 *  PURPOSE
 *    Di-4-ANEPPDHQ protoplast PM pipeline, step 1 of 3 (originally written for GUVs;
 *    file names keep the "_GUV<NN>" token so that macros 2 and 3 find the crops).
 *    You pick ONE .lif file and the series (images) to process. For every series the
 *    picking view shows the max projection of C1 (ordered channel, PM; green) and the
 *    MIDDLE z-slice of the transmitted-light channel TL_CHANNEL (grey) - C2 is not
 *    shown because it carries the chloroplast autofluorescence. You draw an area
 *    selection (ellipse by default) just OUTSIDE ONE protoplast. The macro crops the bounding box of that selection plus a
 *    margin (CROP_MARGIN_PX, default 15 px, clamped to the image) from the full
 *    hyperstack (all channels, all z-slices, ALL pixels kept - nothing is blanked
 *    outside the selection) and saves it as a 16-bit hyperstack TIFF. The
 *    selection itself is saved as an ImageJ .roi in crop coordinates; macro 2
 *    uses it as the outer boundary of the GUV.
 *    Repeat for as many GUVs / series as you like.
 *
 *  INPUT
 *    - one .lif file (File.openDialog). Composition label = file name up to
 *      the first "_"  (Chol_1.lif -> "Chol").
 *
 *  OUTPUT  (folder "GUV_crops" next to the .lif; created if missing)
 *    <lifbase>_s<SS>_GUV<NN>.tif        crop, 16-bit hyperstack, C=all, Z=all, T=1,
 *                                       x/y/z calibration kept (e.g. Chol_1_s01_GUV01.tif)
 *    <lifbase>_s<SS>_GUV<NN>_outer.roi  your selection, translated so that the origin
 *                                       is the crop's top-left corner (same pixel units);
 *                                       selection type (oval, polygon, ...) is kept.
 *    <lifbase>_s<SS>_overview.png       max projection with all numbered selections
 *                                       (cyan = picked in earlier runs, yellow = this run)
 *    crop_log.csv                       one row appended per crop, columns:
 *      guv_id,composition,lif_file,series_index,series_name,x_px,y_px,w_px,h_px,
 *      n_slices,pixel_um,zstep_um,note,roi_type,roi_x_px,roi_y_px,roi_w_px,roi_h_px,
 *      crop_margin_px
 *    x_px,y_px,w_px,h_px = the CROP rectangle INCLUDING margin (source-image pixels);
 *    roi_* = bounding box of your selection (source-image pixels, may reach slightly
 *    outside the image if you drew over the edge); roi_type = oval/rectangle/polygon/
 *    freehand/traced/composite. Old rows (rectangle era, no margin) have these empty.
 *    series_index is 1-based (same number as in the file name, s01 = first series).
 *    Commas in lif_file / series_name are replaced by ";" ; the note is
 *    double-quoted (embedded quotes doubled) so it may contain commas.
 *    An existing crop_log.csv with the older, shorter header is upgraded
 *    automatically: a copy crop_log_backup_<yyyymmdd-hhmmss>.csv is written first,
 *    then the header is extended and the new columns of old rows are left empty.
 *
 *  NUMBERING
 *    GUV numbers continue from the highest existing <lifbase>_s<SS>_GUV<NN>.tif
 *    in GUV_crops, so earlier crops are never overwritten.
 *
 *  HOW TO USE (interactive)
 *    1. Run the macro, choose the .lif, tick the series you want, set the crop
 *       margin (px) in the same dialog.
 *    2. Draw a selection just OUTSIDE one protoplast on the window
 *       "<lifbase>_sSS_MAX_C1_TL" (the ellipse tool is selected automatically;
 *       polygon / freehand / traced / rectangle selections are accepted too, lines
 *       and points are not), then click OK in the "Draw a selection" box.
 *       If there is no valid selection you get a Try again / Next series / Finish dialog.
 *    3. Optionally type a note (e.g. "multilamellar"), click OK.
 *    4. Choose: Another GUV in this series / Next series / Finish.
 *    (Cancel in a dialog or Esc aborts the macro; everything already
 *     saved stays - each crop, its .roi, its log row and the overview are written
 *     before the next question is asked.)
 *
 *  PARAMETERS  see the block "PARAMETERS" below.
 *
 *  TEST_MODE (for developers)
 *    Set TEST_MODE = true: no dialogs/waitForUser; uses TEST_SERIES_LIST,
 *    TEST_SELECTIONS, TEST_NOTES below. Each test selection is one of
 *        "oval:x,y,w,h"   "rect:x,y,w,h" (or plain "x,y,w,h")   "poly:x1,y1,x2,y2,..."
 *    prefix "z:" (e.g. "z:oval:...") draws it on the z-stack instead (tests the fallback).
 *    Argument (Fiji -batch macro "<arg>"):
 *        <path to .lif>|<output folder>     (the "|<output folder>" part optional;
 *    the output folder is used AS the GUV_crops folder.)
 *    Run with:  ImageJ-win64.exe -batch 1_crop_GUVs.ijm "C:/x/Chol_1.lif|C:/tmp/out"
 *    (do not use --headless, Bio-Formats fails then.)
 * ============================================================================
 */

// ============================== PARAMETERS ==================================
var TEST_MODE        = false;          // true = no dialogs, hard-coded selections (see below)
var OUT_FOLDER_NAME  = "GUV_crops";    // output folder next to the .lif
var LOG_NAME         = "crop_log.csv"; // log file inside the output folder
var CROP_MARGIN_PX   = 15;             // margin added around the selection's bounding box (also asked in the series dialog)
var MIN_RECT_SIZE_PX = 5;              // selections whose bounding box is smaller than this (w or h) are rejected
var TL_CHANNEL       = 3;              // transmitted-light channel shown in grey in the picking view (0 = none)
var DISPLAY_SATURATED = 0.35;         // % saturated pixels for auto-contrast of the projection
var FONT_SIZE        = 14;             // size of GUV numbers in overview
var COLOR_NEW        = "yellow";       // selections picked in this run
var COLOR_OLD        = "cyan";         // selections from earlier runs (.roi files / crop_log.csv)
var LOG_HEADER = "guv_id,composition,lif_file,series_index,series_name,x_px,y_px,w_px,h_px,n_slices,pixel_um,zstep_um,note,roi_type,roi_x_px,roi_y_px,roi_w_px,roi_h_px,crop_margin_px";
var SERIES_ROWS_PER_COLUMN = 20;       // series checklist: max rows before starting a new column
// -- test inputs (only used if TEST_MODE = true) --
var TEST_SERIES_LIST = "1";            // series (1-based) to process, separated by spaces
// selections on the first test series: "oval:x,y,w,h" | "rect:x,y,w,h" (or plain "x,y,w,h") | "poly:x1,y1,x2,y2,..."
var TEST_SELECTIONS = newArray("oval:176,164,160,150", "oval:330,280,66,68");
var TEST_NOTES  = newArray("", "test note, with comma");          // one note per test selection
// ============================================================================

// ---- global state shared with functions (macro language needs 'var') ----
var lifPath = "";
var lifName = "";
var lifBase = "";
var composition = "";
var outDir = "";
var nSaved = 0;
var cropMargin = 15;                              // margin actually used (CROP_MARGIN_PX or dialog value)
var gX = 0; var gY = 0; var gW = 0; var gH = 0;   // bounding box of the selection returned by getSelection
var gType = "";                                   // selection type name returned by getSelection
var gFullID = 0;                                  // image ID of the full z-stack of the current series

// ============================== MAIN ========================================

// --- Step 1: inputs (lif path, output folder) -------------------------------
arg = getArgument();
sep = File.separator;
if (TEST_MODE) {
	setBatchMode(true);
	if (arg == "") exit("TEST_MODE: pass '<lif path>|<output folder>' as argument.");
	parts = split(arg, "|");
	lifPath = parts[0];
	if (parts.length > 1) outDir = parts[1];
} else {
	setBatchMode(false);
	lifPath = File.openDialog("Select ONE .lif file");
}
if (!File.exists(lifPath)) exit("File not found: " + lifPath);

lifName = File.getName(lifPath);
dot = lastIndexOf(lifName, ".");
if (dot > 0) lifBase = substring(lifName, 0, dot); else lifBase = lifName;
// composition label = file name up to the first "_"
us = indexOf(lifBase, "_");
if (us > 0) composition = substring(lifBase, 0, us); else composition = lifBase;

// --- Step 2: output folder next to the .lif (or given in TEST_MODE) --------
if (outDir == "") outDir = File.getParent(lifPath) + sep + OUT_FOLDER_NAME;
if (!endsWith(outDir, "/") && !endsWith(outDir, "\\")) outDir = outDir + sep;
if (!File.exists(outDir)) File.makeDirectory(outDir);
if (!File.exists(outDir)) exit("Could not create output folder: " + outDir);
upgradeLogIfNeeded();   // old-format crop_log.csv -> new header (with backup)

// --- Step 3: read the series list with Bio-Formats macro extensions --------
run("Bio-Formats Macro Extensions");
Ext.setId(lifPath);
Ext.getSeriesCount(nSeries);
seriesNames = newArray(nSeries);
seriesLabels = newArray(nSeries);
for (i = 0; i < nSeries; i++) {
	Ext.setSeries(i);
	Ext.getSeriesName(nm);
	Ext.getSizeZ(sz);
	seriesNames[i] = nm;
	nExisting = nextGUVNumber(i + 1) - 1;
	seriesLabels[i] = "s" + IJ.pad(i + 1, 2) + ":  " + nm + "   (" + sz + " z-slices, " + nExisting + " crops exist)";
}
Ext.close();
print("Composition: " + composition + " | lif: " + lifName + " | series: " + nSeries + " | output: " + outDir);

// --- Step 4: choose series (checkbox per series) ---------------------------
chosen = newArray(nSeries);
cropMargin = CROP_MARGIN_PX;
if (TEST_MODE) {
	wanted = split(TEST_SERIES_LIST, " ");
	for (i = 0; i < wanted.length; i++) {
		k = parseInt(wanted[i]) - 1;
		if (k >= 0 && k < nSeries) chosen[k] = 1;
	}
} else {
	Dialog.create("Choose series to process");
	Dialog.addMessage(lifName + "  -  " + nSeries + " series found.\nTick the series you want to crop GUVs from (numbered left to right, row by row):");
	// Grid layout so long series lists don't run off the screen.
	// addCheckboxGroup fills row by row; getCheckbox returns them in label order.
	nCols = Math.ceil(nSeries / SERIES_ROWS_PER_COLUMN);
	nRows = Math.ceil(nSeries / nCols);
	defaults = newArray(nSeries);   // all unticked: with long lists it's easier to tick the few you want
	Dialog.addCheckboxGroup(nRows, nCols, seriesLabels, defaults);
	Dialog.addCheckbox("Process ALL series (ignores the ticks above)", false);
	// margin added around the bounding box of each selection (label, default, decimals, columns, units)
	Dialog.addNumber("Crop margin around your selection:", CROP_MARGIN_PX, 0, 4, "px");
	Dialog.show();
	for (i = 0; i < nSeries; i++) chosen[i] = Dialog.getCheckbox();
	if (Dialog.getCheckbox()) Array.fill(chosen, 1);
	cropMargin = Math.round(Dialog.getNumber());
	if (isNaN(cropMargin) || cropMargin < 0) cropMargin = 0;
}
print("Crop margin: " + cropMargin + " px");

// --- Step 5: process each chosen series ------------------------------------
finishRequested = 0;
for (i = 0; i < nSeries && finishRequested == 0; i++) {
	if (chosen[i] == 1) finishRequested = processSeries(i);
}

summary = "Done. " + nSaved + " GUV crop(s) saved in:\n" + outDir;
print(summary);
if (!TEST_MODE) showMessage("1_crop_GUVs", summary);

// ============================== FUNCTIONS ===================================

// Process one series. Returns 1 if the user chose "Finish", else 0.
function processSeries(si) {
	sNum = si + 1;
	sTag = "s" + IJ.pad(sNum, 2);
	sName = seriesNames[si];
	result = 0;

	// 5a. open the full hyperstack (all channels, all z) with Bio-Formats. Images are built in batch mode;
	//     the z-stack and the picking projection are shown afterwards. All temporary images (crop, overview)
	//     stay hidden, so no window opens/closes during picking (ImageJ activates windows asynchronously,
	//     which used to switch the current image away from the projection at random).
	setBatchMode(true);
	run("Bio-Formats Importer", "open=[" + lifPath + "] autoscale color_mode=Composite view=Hyperstack stack_order=XYCZT series_" + sNum);
	fullID = getImageID();
	Stack.getDimensions(W, H, nC, nZ, nT);
	getVoxelSize(pw, ph, pd, vunit);
	print("Series " + sNum + " (" + sName + "): " + W + "x" + H + " C=" + nC + " Z=" + nZ + " T=" + nT +
		" pixel=" + num(pw) + " " + vunit + " zstep=" + num(pd) + " " + vunit + " bits=" + bitDepth());

	// 5b. picking view: max projection of C1 (ordered channel, PM; green) + transmitted light
	//     (TL_CHANNEL; grey, MIDDLE slice instead of a projection - a max projection of brightfield is useless).
	//     C2 is not shown: it carries the chloroplast autofluorescence.
	selectImage(fullID);
	run("Duplicate...", "title=tmpC1 duplicate channels=1 slices=1-" + nZ + " frames=1-" + nT);
	tmpID = getImageID();
	if (nZ > 1) {
		run("Z Project...", "projection=[Max Intensity]");
		projID = getImageID();
		if (isOpen(tmpID) && tmpID != projID) { selectImage(tmpID); close(); }
	} else {
		projID = tmpID;
	}
	nCh = 1;
	if (TL_CHANNEL > 1 && nC >= TL_CHANNEL) {
		selectImage(fullID);
		midZ = Math.max(1, Math.round(nZ / 2));
		run("Duplicate...", "title=tmpTL duplicate channels=" + TL_CHANNEL + " slices=" + midZ + " frames=1");
		tlID = getImageID();
		selectImage(projID);  rename("tmpC1max");
		selectImage(tlID);    rename("tmpTL");
		selectImage(projID); run("32-bit");          // Merge Channels needs identical types (display only)
		selectImage(tlID);   run("32-bit");
		run("Merge Channels...", "c1=tmpC1max c2=tmpTL create");
		projID = getImageID();
		nCh = 2;
	}
	selectImage(projID);
	rename(lifBase + "_" + sTag + "_MAX_C1_TL");
	projTitle = getTitle();
	if (nCh > 1) {
		Stack.setDisplayMode("composite");
		Stack.setChannel(1); run("Green");   // C1 500-580 nm, max projection
		Stack.setChannel(2); run("Grays");   // transmitted light, middle slice
	} else run("Green");
	// auto-contrast per channel (display only, data untouched)
	for (c = 1; c <= nCh; c++) {
		if (nCh > 1) Stack.setChannel(c);
		run("Enhance Contrast", "saturated=" + DISPLAY_SATURATED);
	}
	if (nCh > 1) { Stack.setActiveChannels("11"); Stack.setChannel(1); }
	Overlay.remove;
	run("Select None");

	// 5c. show GUVs picked in earlier runs (.roi files / crop_log.csv) so they are not picked twice
	nOld = drawExistingOverlay(sNum, projID);
	overviewPath = outDir + lifBase + "_" + sTag + "_overview.png";
	// show the z-stack (for browsing) and, on top, the picking projection
	gFullID = fullID;
	if (!TEST_MODE) {
		selectImage(fullID);  setBatchMode("show");
		selectImage(projID);  setBatchMode("show");
	}
	selectProjection(projID);

	// 5d. GUV loop
	nextNo = nextGUVNumber(sNum);
	tIdx = 0;
	more = 1;
	while (more == 1) {

		// --- get a selection (user or test list); stays active on the projection ---
		status = getSelection(projID, projTitle, nextNo, W, H, tIdx);
		tIdx++;
		if (status == 0) { more = 0; result = 0; break; }   // next series
		if (status == -1) { more = 0; result = 1; break; }   // finish

		// --- unique ID (never overwrite an existing crop) ---
		while (File.exists(outDir + lifBase + "_" + sTag + "_GUV" + IJ.pad(nextNo, 2) + ".tif")) nextNo++;
		guvNum = IJ.pad(nextNo, 2);
		guvID = lifBase + "_" + sTag + "_GUV" + guvNum;

		// exact backup of the validated selection (source coordinates, any type): if it is lost later it is
		// restored from this file instead of aborting
		tmpRoi = getDirectory("temp") + "crop_guv_selection_backup.roi";
		selectProjection(projID);
		saveAs("Selection", tmpRoi);

		// (the selection stays active on the projection while the note dialog is open)

		// --- optional note ---
		note = "";
		if (TEST_MODE) {
			if (tIdx - 1 < TEST_NOTES.length) note = TEST_NOTES[tIdx - 1];
		} else {
			Dialog.create("Note for " + guvID);
			Dialog.addString("Optional note (e.g. multilamellar; leave empty for none):", "", 40);
			Dialog.show();
			note = Dialog.getString();
		}

		// --- crop rectangle = bounding box of the selection + margin, clamped to the image ---
		cropX = maxOf(0, gX - cropMargin);
		cropY = maxOf(0, gY - cropMargin);
		cropW = minOf(W, gX + gW + cropMargin) - cropX;
		cropH = minOf(H, gY + gH + cropMargin) - cropY;

		// --- save the selection in crop coordinates (origin = crop top-left); type is kept ---
		// Done BEFORE the crop: in non-batch mode opening/closing the crop window makes ImageJ activate another
		// window asynchronously, which could switch the current image away from the projection (the old
		// "selection was lost" error, appearing at random).
		selectProjection(projID);
		if (selectionType() < 0) {
			print("WARNING " + guvID + ": selection missing on the projection, restored from backup " + tmpRoi);
			open(tmpRoi);                              // .roi -> selection on the active image (= projection)
			selectProjection(projID);
		}
		if (selectionType() < 0) {
			print("ERROR " + guvID + ": selection lost and could not be restored (current image: " + getTitle() + ")");
			exit("Internal error: the selection was lost before it could be saved (" + guvID + ").\nSee the Log window.");
		}
		getSelectionBounds(chkX, chkY, chkW, chkH);
		if (chkX != gX || chkY != gY || chkW != gW || chkH != gH)
			print("WARNING " + guvID + ": selection bounds changed (" + chkX + "," + chkY + "," + chkW + "," + chkH + " instead of " +
				gX + "," + gY + "," + gW + "," + gH + ") - using the current selection");
		setSelectionLocation(gX - cropX, gY - cropY);
		saveAs("Selection", outDir + guvID + "_outer.roi");
		setSelectionLocation(gX, gY);                  // back to source-image coordinates
		addSelectionOverlay(guvNum, COLOR_NEW);        // outline + number stay on the projection for later picks
		run("Select None");
		updateDisplay();

		// --- crop: all channels, all slices, ALL pixels (nothing blanked outside the selection) ---
		// in batch mode: the crop never gets a window, so no window events can change the current image
		wasBatch = is("Batch Mode");
		if (!wasBatch) setBatchMode(true);
		selectImage(fullID);
		makeRectangle(cropX, cropY, cropW, cropH);
		run("Duplicate...", "title=[" + guvID + "] duplicate channels=1-" + nC + " slices=1-" + nZ + " frames=1-" + nT);
		cropID = getImageID();
		if (bitDepth() != 16) run("16-bit");   // contract: 16-bit (values unchanged for 8-bit sources)
		Stack.getDimensions(dw, dh, dC, dZ, dT);
		saveAs("Tiff", outDir + guvID + ".tif");
		selectImage(cropID);
		close();
		selectImage(fullID);
		run("Select None");
		if (!wasBatch) setBatchMode(false);
		selectProjection(projID);

		// --- crop_log.csv row ---
		logPath = outDir + LOG_NAME;
		if (!File.exists(logPath)) File.append(LOG_HEADER, logPath);
		File.append(guvID + "," + composition + "," + csvSafe(lifName) + "," + sNum + "," + csvSafe(sName) + "," +
			cropX + "," + cropY + "," + cropW + "," + cropH + "," + dZ + "," + num(pw) + "," + num(pd) + "," + csvQuote(note) + "," +
			gType + "," + gX + "," + gY + "," + gW + "," + gH + "," + cropMargin, logPath);
		nSaved++;
		print("Saved " + guvID + ".tif  (" + dw + "x" + dh + ", C=" + dC + ", Z=" + dZ + ") + _outer.roi (" + gType + ")");

		// --- overview PNG (rewritten after every GUV, so it is never lost) ---
		saveOverview(projID, overviewPath);

		nextNo++;

		// --- what next? ---
		if (TEST_MODE) {
			if (tIdx >= TEST_SELECTIONS.length) { more = 0; result = 0; }
		} else {
			items = newArray("Another GUV in this series", "Next series", "Finish");
			Dialog.create(guvID + " saved");
			Dialog.addRadioButtonGroup("What next?", items, 3, 1, items[0]);
			Dialog.show();
			choice = Dialog.getRadioButton();
			if (choice == items[1]) { more = 0; result = 0; }
			if (choice == items[2]) { more = 0; result = 1; }
		}
	}

	// 5e. clean up all images of this series
	if (isOpen(projID)) { selectImage(projID); close(); }
	if (isOpen(fullID)) { selectImage(fullID); close(); }
	if (!TEST_MODE) setBatchMode(false);
	return result;
}

// Read the selection from the PROJECTION (explicitly, whatever window is active). Fallback: a selection drawn on
// the z-stack window by mistake (same x/y pixel grid) is moved to the projection. Returns 1 = valid selection
// on the projection (globals gX.. set, selection active there), 0 = none.
function takeSelection(projID, W, H) {
	selectProjection(projID);
	if (selectionIsValid(W, H) == 1) return 1;
	if (isOpen(gFullID)) {
		selectImage(gFullID);
		if (selectionIsValid(W, H) == 1) {
			tmpZ = getDirectory("temp") + "crop_guv_selection_from_stack.roi";
			saveAs("Selection", tmpZ);
			run("Select None");
			selectProjection(projID);
			run("Select None");
			open(tmpZ);                       // .roi -> selection on the active image (= projection)
			selectProjection(projID);
			if (selectionIsValid(W, H) == 1) {
				print("  selection was drawn on the z-stack window - moved to the projection");
				return 1;
			}
		}
	}
	selectProjection(projID);
	return 0;
}

// Make the projection the current image and CHECK it: in non-batch mode ImageJ activates windows
// asynchronously, so a late window event can switch the current image right after selectImage().
function selectProjection(projID) {
	for (k = 0; k < 20; k++) {
		selectImage(projID);
		if (getImageID() == projID) {
			if (k > 0) print("  (projection re-selected after " + k + " retries)");
			return;
		}
		wait(50);
	}
	print("WARNING: could not make the projection the current image (current: " + getTitle() + ")");
}

// Obtain one area selection on the projection. Result in globals gX,gY,gW,gH (bounding box),
// gType (type name); the selection stays active on the projection image.
// Returns 1 = selection OK, 0 = go to next series, -1 = finish.
function getSelection(projID, projTitle, nextNo, W, H, tIdx) {
	if (TEST_MODE) {
		if (tIdx >= TEST_SELECTIONS.length) return 0;
		if (isOpen(gFullID)) { selectImage(gFullID);  run("Select None"); }
		selectImage(projID);
		run("Select None");
		spec = TEST_SELECTIONS[tIdx];
		if (startsWith(spec, "z:")) { selectImage(gFullID);  spec = substring(spec, 2); }   // simulate: drawn on the z-stack
		makeTestSelection(spec);
		if (takeSelection(projID, W, H) == 0) {
			print("TEST selection invalid, skipped: " + TEST_SELECTIONS[tIdx]);
			run("Select None");
			return 0;
		}
		return 1;
	}
	status = 99;
	while (status == 99) {
		if (isOpen(gFullID)) { selectImage(gFullID);  run("Select None"); }   // no stale selection on the z-stack
		selectProjection(projID);
		run("Select None");
		setTool("elliptical");
		waitForUser("Draw a selection around protoplast " + IJ.pad(nextNo, 2),
			"Draw a selection JUST OUTSIDE ONE protoplast (its plasma membrane) on the window\n" + projTitle + "\n" +
			"(green = C1 max projection, grey = transmitted light, middle slice).\n" +
			"You can browse the z-stack window; the selection is always read from the projection\n" +
			"(if you drew it on the z-stack by mistake, it is taken from there - same x/y).\n" +
			"(the ellipse tool is active; polygon / freehand / rectangle also work).\n" +
			"The crop is the selection's bounding box + " + cropMargin + " px margin;\n" +
			"the selection itself is saved and used later as the outer boundary.\n" +
			"Then click OK.\n \n" +
			"Cyan = GUVs picked in earlier runs, yellow = picked in this run.");
		status = takeSelection(projID, W, H);
		if (status == 0) status = 99;
		if (status != 1) {
			items = newArray("Try again", "Next series", "Finish");
			Dialog.create("No valid selection");
			Dialog.addMessage("No usable selection found on '" + projTitle + "'.\n" +
				"Needed: a closed area selection (oval, polygon, freehand, traced or rectangle;\nnot a line or point), at least " + MIN_RECT_SIZE_PX + " px wide and high, on that window.");
			Dialog.addRadioButtonGroup("What now?", items, 3, 1, items[0]);
			Dialog.show();
			choice = Dialog.getRadioButton();
			if (choice == items[1]) status = 0;
			if (choice == items[2]) status = -1;
		}
	}
	return status;
}

// Check the active selection of the active image: closed area type, big enough, overlaps the image.
// On success sets gX,gY,gW,gH,gType and returns 1, else 0.
function selectionIsValid(W, H) {
	typeNames = newArray("rectangle", "oval", "polygon", "freehand", "traced", "line", "polyline", "freeline", "angle", "composite", "point");
	t = selectionType();                          // -1 = none
	if (t < 0) return 0;
	if (!((t >= 0 && t <= 4) || t == 9)) return 0; // area selections only (reject lines, angle, points)
	getSelectionBounds(x, y, w, h);
	if (w < MIN_RECT_SIZE_PX || h < MIN_RECT_SIZE_PX) return 0;
	if (x + w <= 0 || y + h <= 0 || x >= W || y >= H) return 0;
	gX = x; gY = y; gW = w; gH = h;
	gType = typeNames[t];
	return 1;
}

// TEST_MODE: create a selection on the active image from a spec string.
//   "oval:x,y,w,h"  "rect:x,y,w,h" (or "x,y,w,h")  "poly:x1,y1,x2,y2,..."
function makeTestSelection(spec) {
	kind = "rect";
	body = spec;
	c = indexOf(spec, ":");
	if (c > 0) { kind = substring(spec, 0, c); body = substring(spec, c + 1); }
	p = split(body, ",");
	if (kind == "oval") {
		makeOval(parseInt(p[0]), parseInt(p[1]), parseInt(p[2]), parseInt(p[3]));
	} else if (kind == "poly") {
		n = floor(p.length / 2);
		xs = newArray(n);
		ys = newArray(n);
		for (i = 0; i < n; i++) { xs[i] = parseInt(p[2 * i]); ys[i] = parseInt(p[2 * i + 1]); }
		makeSelection("polygon", xs, ys);
	} else {
		makeRectangle(parseInt(p[0]), parseInt(p[1]), parseInt(p[2]), parseInt(p[3]));
	}
}

// Add the active selection (outline) + GUV number to the overlay of the active image.
// The selection itself stays active.
function addSelectionOverlay(label, colour) {
	Overlay.addSelection(colour);
	getSelectionBounds(x, y, w, h);
	setFont("SansSerif", FONT_SIZE, "bold");
	setColor(colour);
	Overlay.drawString(label, maxOf(x + 2, 2), maxOf(y + FONT_SIZE, FONT_SIZE));
	Overlay.add;
	Overlay.show;
}

// Draw a rectangle + number into the overlay of the active image (old rectangle-era crops without .roi).
function addRectOverlay(x, y, w, h, label, colour) {
	setColor(colour);
	setLineWidth(1);
	Overlay.drawRect(x, y, w, h);
	Overlay.add;
	setFont("SansSerif", FONT_SIZE, "bold");
	setColor(colour);
	Overlay.drawString(label, x + 2, y + FONT_SIZE);
	Overlay.add;
}

// Draw outlines of earlier crops of this lif+series (read from crop_log.csv) on the projection.
// Uses <guv_id>_outer.roi (crop coordinates; moved back by the logged crop origin) if it exists,
// else the logged crop rectangle (old rectangle-era crops). Returns how many were drawn.
function drawExistingOverlay(sNum, projID) {
	logPath = outDir + LOG_NAME;
	n = 0;
	if (!File.exists(logPath)) return 0;
	lines = split(File.openAsString(logPath), "\n\r");
	for (i = 1; i < lines.length; i++) {
		f = split(lines[i], "(,)");            // regex split keeps empty fields
		if (f.length < 9) continue;
		if (f[2] == csvSafe(lifName) && parseInt(f[3]) == sNum) {
			k = lastIndexOf(f[0], "_GUV");
			if (k < 0) continue;
			lab = substring(f[0], k + 4);
			drawn = 0;
			roiPath = outDir + f[0] + "_outer.roi";
			if (File.exists(roiPath)) {
				selectImage(projID);
				run("Select None");
				open(roiPath);                  // .roi file -> selection on the active image
				selectImage(projID);
				if (selectionType() >= 0) {
					getSelectionBounds(bx, by, bw, bh);
					setSelectionLocation(bx + parseInt(f[5]), by + parseInt(f[6]));   // crop coords -> source coords
					addSelectionOverlay(lab, COLOR_OLD);
					run("Select None");
					drawn = 1;
				}
			}
			if (drawn == 0) {
				selectImage(projID);
				addRectOverlay(parseInt(f[5]), parseInt(f[6]), parseInt(f[7]), parseInt(f[8]), lab, COLOR_OLD);
			}
			n++;
		}
	}
	if (n > 0) { Overlay.show; updateDisplay(); }
	return n;
}

// If crop_log.csv exists with an older (shorter) header, back it up and rewrite it with the
// current header; the new columns of the old rows are left empty.
function upgradeLogIfNeeded() {
	logPath = outDir + LOG_NAME;
	if (!File.exists(logPath)) return;
	lines = split(File.openAsString(logPath), "\n\r");
	if (lines.length == 0) { File.saveString(LOG_HEADER + "\n", logPath); return; }   // empty file
	if (lines[0] == LOG_HEADER) return;                                                // already current
	newCols = split(LOG_HEADER, "(,)");
	oldCols = split(lines[0], "(,)");
	ok = oldCols.length < newCols.length;
	for (i = 0; i < oldCols.length && ok; i++) if (oldCols[i] != newCols[i]) ok = false;
	if (!ok) exit("crop_log.csv has an unrecognised header, not touching it:\n" + logPath + "\n" + lines[0]);
	getDateAndTime(year, month, dow, dom, hr, mn, sec, msec);
	stamp = "" + year + IJ.pad(month + 1, 2) + IJ.pad(dom, 2) + "-" + IJ.pad(hr, 2) + IJ.pad(mn, 2) + IJ.pad(sec, 2);
	backup = outDir + "crop_log_backup_" + stamp + ".csv";
	File.copy(logPath, backup);
	if (!File.exists(backup) || File.length(backup) != File.length(logPath))
		exit("Could not write the backup of crop_log.csv, log left unchanged:\n" + backup);
	pad = "";
	for (k = oldCols.length; k < newCols.length; k++) pad = pad + ",";
	txt = LOG_HEADER + "\n";
	for (i = 1; i < lines.length; i++) txt = txt + lines[i] + pad + "\n";
	File.saveString(txt, logPath);
	print("crop_log.csv upgraded to " + newCols.length + " columns (" + (lines.length - 1) + " old rows kept). Backup: " + backup);
}

// Flatten projection + overlay to RGB and save as PNG.
// Works on a duplicate (keeps overlay) because in batch mode Flatten can act on
// the image itself; the original projection must stay open for the next picks.
function saveOverview(projID, path) {
	wasBatch = is("Batch Mode");
	if (!wasBatch) setBatchMode(true);     // no temporary windows -> no asynchronous window activation
	selectImage(projID);
	run("Select None");
	run("Duplicate...", "title=overview_tmp duplicate");
	dupID = getImageID();
	run("Flatten");
	flatID = getImageID();          // may equal dupID (batch mode) or be a new image
	saveAs("PNG", path);
	if (isOpen(flatID)) { selectImage(flatID); close(); }
	if (isOpen(dupID)) { selectImage(dupID); close(); }
	selectImage(projID);
	if (!wasBatch) setBatchMode(false);
}

// Highest existing GUV number for this lif+series in outDir, plus 1.
function nextGUVNumber(sNum) {
	prefix = lifBase + "_s" + IJ.pad(sNum, 2) + "_GUV";
	list = getFileList(outDir);
	mx = 0;
	for (i = 0; i < list.length; i++) {
		f = list[i];
		if (startsWith(f, prefix) && endsWith(f, ".tif")) {
			n = parseInt(substring(f, lengthOf(prefix), lengthOf(f) - 4));
			if (!isNaN(n) && n > mx) mx = n;
		}
	}
	return mx + 1;
}

// Make a free-text field safe for the unquoted CSV columns.
function csvSafe(s) {
	s = replace(s, ",", ";");
	s = replace(s, "\"", "");
	s = replace(s, "\n", " ");
	s = replace(s, "\r", " ");
	return s;
}

// Quote the note field (empty note -> empty field).
function csvQuote(s) {
	s = replace(s, "\r", " ");
	s = replace(s, "\n", " ");
	s = replace(s, "\"", "\"\"");
	if (s == "") return "";
	return "\"" + s + "\"";
}

// Number -> text with '.' decimal separator, up to 6 decimals, trailing zeros trimmed.
function num(x) {
	s = d2s(x, 6);
	while (endsWith(s, "0") && !endsWith(s, ".0")) s = substring(s, 0, lengthOf(s) - 1);
	return s;
}
