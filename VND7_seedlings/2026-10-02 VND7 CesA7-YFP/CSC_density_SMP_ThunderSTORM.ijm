// =============================================================================
//  CSC density per frame: Smooth Manifold Projection + ThunderSTORM
//  Follows Xue et al. 2026, Bio-protocol 16(6): e5634 (sections C and D)
//
//  Stages (tick any combination; each stage reads what the previous ones wrote):
//    1.  Project   every XYZT series -> SMP projection per time point (batch mode, slow)
//                  Port of SMP_BATCH_GUI_SMPbasedMAX_mod.m (Schneider lab, MATLAB).
//    1b. Correct   optional drift (StackReg translation, cropped to the valid area) and
//                  bleaching (Bleach Correction, match histogram) on the projected stack
//    2.  ROI       freehand data ROIs (any number) + one blank ROI over empty background
//    3.  Detect    ThunderSTORM on every ROI; unfiltered detections inside each polygon are saved
//    4.  Count     filters + intensity floor applied to the saved tables (fast, repeatable);
//                  density = n_foci / ROI area [CSC / um^2]; every frame is one observation.
//                  Blank ROIs give the false-positive rate and propose the intensity floor
//                  (99th percentile of noise detections): run 3+4 once, set the floor, rerun 4.
//
//  Output (outDir):
//    CSC_density_per_frame.csv        pooled over the ROIs of a recording, one row per frame
//    CSC_density_per_roi_frame.csv / CSC_density_per_roi.csv / CSC_density_per_recording.csv
//    CSC_blank_per_recording.csv, CSC_blank_calibration.csv
//    <file>__s<N>_<name>/             SMP_XYT(.tif/_corrected.tif), z-maps, ROI files, foci_*.csv,
//                                     thunderstorm_raw_*.csv, ASH_*.tif, rois.txt, params.txt
//
//  Differences to the MATLAB script (all at the image border only):
//    - medfilt2 zero-pads the border (creates a dark artefact band, surface value 0);
//      here the border is replicated. In the interior the result is identical.
//    - "std(z)==0 -> take neighbouring pixel's z" in SMP_zmap_opt is not reproduced
//      (cannot occur unless a pixel window is perfectly constant).
//  ThunderSTORM needs its GUI: stages 2 and 3 run with batch mode off (Fiji windows
//  will open). Do not touch Fiji while they run.
// =============================================================================

var args = getArgument();
nl = "\n";
prevScale = call("ij.process.ImageConverter.getDoScaling");   // restored at the end
setOption("ScaleConversions", false);
run("Bio-Formats Macro Extensions");

// ---------------------------------------------------------------- parameters
if (lengthOf(args) > 0) {
    inDir = param("inDir", "");  outDir = param("outDir", "");
    doProject = pbool("project", "1");
    doROI = pbool("roi", "1");
    doDetect = pbool("detect", "1");
    roiMode = param("roiMode", "draw missing");
    direction = param("direction", "IN");
    stiff = pnum("stiffness", "30");
    filt = pnum("filterSize", "30");
    zoff = pnum("offset", "0");
    depth = pnum("depth", "3");
    baseUser = pnum("baseLevel", "0");
    p2adu = pnum("photons2adu", "1");
    wScale = pnum("waveletScale", "2");
    wOrder = pnum("waveletOrder", "3");
    fitR = pnum("fitRadius", "3");
    sig0 = pnum("initialSigma", "1.6");
    offMin = pnum("offsetMin", "1");
    uncMin = pnum("uncMin", "5");
    uncMax = pnum("uncMax", "60");
    sigMin = pnum("sigmaMin", "50");
    sigMax = pnum("sigmaMax", "500");
    intMax = pnum("intensityMax", "500000");
    overwrite = pbool("overwrite", "0");
    doDrift = pbool("drift", "0");
    doBleach = pbool("bleach", "0");
    useCorr = pbool("useCorrected", "1");
    doCount = pbool("count", "1");
    doBlank = pbool("blank", "1");
    intFloor = pnum("intensityFloor", "0");
    thrExpr = param("threshold", "std(Wave.F1)");
    doOverlay = pbool("overlay", "0");
    ovRad = pnum("overlayRadius", "3");
} else {
    Dialog.create("CSC density: SMP + ThunderSTORM");
    Dialog.addDirectory("Input folder (.sld / .tif / ...)", "");
    Dialog.addDirectory("Output folder", "");
    Dialog.addMessage("Stages");
    Dialog.addCheckbox("1. Project (SMP, slow)", true);
    Dialog.addCheckbox("2. Draw ROIs", true);
    Dialog.addCheckbox("3. Detect (ThunderSTORM, saves detection tables)", true);
    Dialog.addCheckbox("4. Count (filters + intensity floor, from the saved tables; fast, repeatable)", true);
    Dialog.addChoice("ROI mode", newArray("draw missing", "redraw all", "no ROI (whole frame)"), "draw missing");
    Dialog.addCheckbox("Overwrite existing projections", false);
    Dialog.addCheckbox("Draw a blank ROI (empty background) per recording in stage 2", true);
    Dialog.addMessage("Stage 1b: corrections on the projected stack (paper order: drift, then bleaching)");
    Dialog.addCheckbox("Correct drift (StackReg, translation only)", false);
    Dialog.addCheckbox("Correct bleaching (Bleach Correction, match histogram)", false);
    Dialog.addCheckbox("Use corrected stack in stages 2-3 when present", true);
    Dialog.addMessage("Smooth Manifold Projection (as in the MATLAB dialog)");
    Dialog.addChoice("Direction of z-stack", newArray("IN", "OUT"), "IN");
    Dialog.addNumber("Envelope stiffness [pixels]", 30);
    Dialog.addNumber("Final filter size [pixels]", 30);
    Dialog.addNumber("Offset: planes above(+)/below(-) blanket", 0);
    Dialog.addNumber("Depth: MIP into blanket [planes] (0 = plain 3-plane SMP)", 3);
    Dialog.addMessage("ThunderSTORM (paper values)");
    Dialog.addNumber("Camera base level (dark level ~480 measured; 400 avoids ThunderSTORM's warning; 0 = lowest raw value)", 400);
    Dialog.addNumber("Photoelectrons per A/D count", 1);
    Dialog.addNumber("Wavelet scale", 2);
    Dialog.addNumber("Wavelet order", 3);
    Dialog.addNumber("Fitting radius [px]", 3);
    Dialog.addNumber("Initial sigma [px]", 1.6);
    Dialog.addString("Detection threshold (ThunderSTORM expression, e.g. 1.5*std(Wave.F1))", "std(Wave.F1)", 24);
    Dialog.addMessage("Result filters");
    Dialog.addNumber("offset >", 1);
    Dialog.addNumber("localization uncertainty > [nm]", 5);
    Dialog.addNumber("localization uncertainty < [nm]", 60);
    Dialog.addNumber("sigma > [nm]", 50);
    Dialog.addNumber("sigma < [nm]", 500);
    Dialog.addNumber("intensity < [counts]", 500000);
    Dialog.addNumber("Intensity floor [counts] (0 = off; check against the blank ROIs)", 600);
    Dialog.addCheckbox("Stage 4: save an overlay of the counted foci per frame (foci_overlay.tif per recording; slower)", true);
    Dialog.addNumber("Overlay circle radius [px]", 3);
    Dialog.show();
    inDir = Dialog.getString();  outDir = Dialog.getString(); thrExpr = Dialog.getString();
    doProject = Dialog.getCheckbox(); doROI = Dialog.getCheckbox(); doDetect = Dialog.getCheckbox(); doCount = Dialog.getCheckbox();
    roiMode = Dialog.getChoice();
    overwrite = Dialog.getCheckbox();
    doBlank = Dialog.getCheckbox();
    doDrift = Dialog.getCheckbox(); doBleach = Dialog.getCheckbox(); useCorr = Dialog.getCheckbox(); doOverlay = Dialog.getCheckbox();
    direction = Dialog.getChoice();
    stiff = Dialog.getNumber(); filt = Dialog.getNumber(); zoff = Dialog.getNumber(); depth = Dialog.getNumber();
    baseUser = Dialog.getNumber(); p2adu = Dialog.getNumber(); wScale = Dialog.getNumber(); wOrder = Dialog.getNumber();
    fitR = Dialog.getNumber(); sig0 = Dialog.getNumber();
    offMin = Dialog.getNumber(); uncMin = Dialog.getNumber(); uncMax = Dialog.getNumber();
    sigMin = Dialog.getNumber(); sigMax = Dialog.getNumber(); intMax = Dialog.getNumber(); intFloor = Dialog.getNumber(); ovRad = Dialog.getNumber();
}
noRoi = 0; drawMissing = 0;
if (roiMode == "no ROI (whole frame)") noRoi = 1;
if (roiMode == "draw missing") drawMissing = 1;
inDir = fwd(inDir); outDir = fwd(outDir);
if (!endsWith(inDir, "/")) inDir = inDir + "/";
if (!endsWith(outDir, "/")) outDir = outDir + "/";
File.makeDirectory(outDir);
if (depth < 0) depth = 0;

// ---------------------------------------------------------------- job list
extList = newArray(".sld", ".tif", ".tiff", ".nd2", ".czi", ".lif", ".lsm", ".ims", ".oib", ".oif", ".vsi", ".ome.tif");
files = getFileList(inDir);
jobFile = newArray(0); jobSer = newArray(0); jobName = newArray(0); jobDir = newArray(0);
for (f = 0; f < files.length; f++) {
    ok = false;
    for (e = 0; e < extList.length; e++) if (endsWith(toLowerCase(files[f]), extList[e])) ok = true;
    if (!ok) continue;
    Ext.setId(inDir + files[f]);
    Ext.getSeriesCount(ns);
    base = fileBase(files[f]);
    for (s = 0; s < ns; s++) {
        Ext.setSeries(s);
        Ext.getSeriesName(nm);
        Ext.getSizeZ(sz);
        if (sz < 2) continue;              // e.g. SlideBook's own 'Project Maximum Z' series
        jobFile = Array.concat(jobFile, files[f]);
        jobSer = Array.concat(jobSer, s);
        jobName = Array.concat(jobName, nm);
        jobDir = Array.concat(jobDir, outDir + safe(base) + "__s" + (s + 1) + "_" + safe(nm) + "/");
    }
    Ext.close();
}
nJobs = jobFile.length;
if (nJobs == 0) exit("No z-stack series found in " + inDir);
print("\\Clear");
print("CSC density: " + nJobs + " z-stack series found");
tStart = getTime();

// ---- settings record of this run (a new settings_<date>_<time>.txt per run; stages append to it)
getDateAndTime(yr, mo, dow, dom, hr, mi, sc, ms);
sy = "" + yr; sm = pad2(mo + 1); sdd = pad2(dom); sh = pad2(hr); smi = pad2(mi); ss = pad2(sc);
stamp = sy + sm + sdd + "_" + sh + smi + ss;
gSettings = outDir + "settings_" + stamp + ".txt";
st = "CSC density macro: settings of this run\n";
st = st + "started: " + yr + "-" + pad2(mo + 1) + "-" + pad2(dom) + " " + pad2(hr) + ":" + pad2(mi) + ":" + pad2(sc) + "\n";
st = st + "macro version: CSC_density_SMP_ThunderSTORM.ijm 2026-10-29 (blank ROI, intensity floor, settings record, foci overlay)\n";
st = st + "ImageJ: " + getVersion() + ", OS: " + getInfo("os.name") + "\n";
st = st + "input folder: " + inDir + "\noutput folder: " + outDir + "\n";
st = st + "stages: 1 project=" + doProject + ", 1b drift=" + doDrift + ", 1b bleach=" + doBleach + ", 2 ROI=" + doROI + " (mode '" + roiMode + "', blank ROI=" + doBlank + "), 3 detect=" + doDetect + ", 4 count=" + doCount + "\n";
st = st + "overwrite projections: " + overwrite + ", use corrected stack in stages 2-3: " + useCorr + "\n";
st = st + "SMP (only used when stage 1 runs; otherwise see params.txt of each recording): direction " + direction + ", stiffness " + stiff + ", filter " + filt + ", offset " + zoff + ", depth " + depth + "\n";
st = st + "ThunderSTORM: base level " + baseUser + " (0 = lowest raw value; the value actually used is logged in stage 3), photoelectrons per ADU " + p2adu + ", wavelet B-spline scale " + wScale + " order " + wOrder + ", local maximum 8-neighbourhood, threshold " + thrExpr + ", PSF integrated Gaussian, fit radius " + fitR + " px, initial sigma " + sig0 + " px, weighted least squares, pixel size from the image calibration\n";
st = st + "(ThunderSTORM also writes its own protocol next to every thunderstorm_raw_<roi>.csv: thunderstorm_raw_<roi>-protocol.txt)\n";
st = st + "result filters: offset > " + offMin + ", uncertainty " + uncMin + " to " + uncMax + " nm, sigma " + sigMin + " to " + sigMax + " nm, intensity < " + intMax + ", intensity floor (>) " + intFloor + "\n";
st = st + "recordings found: " + nJobs + "\n";
File.saveString(st, gSettings);

// ---------------------------------------------------------------- stage 1: projection
if (doProject) {
    setBatchMode(true);
    for (j = 0; j < nJobs; j++) {
        d = jobDir[j];
        File.makeDirectory(d);
        have = File.exists(d + "SMP_XYT.tif");
        if (have == 1 && overwrite == 0) { print("[" + (j+1) + "/" + nJobs + "] " + jobName[j] + ": projection exists, skipped"); continue; }
        print("[" + (j+1) + "/" + nJobs + "] projecting " + jobFile[j] + " / " + jobName[j]);
        run("Bio-Formats Importer", "open=[" + inDir + jobFile[j] + "] color_mode=Default view=Hyperstack stack_order=XYCZT series_" + (jobSer[j] + 1));
        srcID = getImageID();
        getDimensions(W, H, nC, nZ, nT);
        getVoxelSize(pw, ph, pd, vunit);
        fint = Stack.getFrameInterval();
        newImage("SMP_XYT", "16-bit black", W, H, nT);
        outID = getImageID();
        newImage("surface_zmap", "16-bit black", W, H, nT);
        surfStk = getImageID();
        newImage("mip_zmap", "16-bit black", W, H, nT);
        mipStk = getImageID();
        rawMin = 1e9;
        for (t = 1; t <= nT; t++) {
            t0 = getTime();
            selectImage(srcID);
            run("Duplicate...", "title=zstack duplicate channels=1 frames=" + t + "-" + t);
            zsID = getImageID();
            getStatistics(a_, m_, vmn, vmx);
            rawMin = minOf(rawMin, vmn);
            smpFrame(zsID, direction, stiff, filt, zoff, depth);
            selectImage(zsID); close();
            putSlice(gProjID, outID, t);
            putSlice(gSurfID, surfStk, t);
            putSlice(gMipZID, mipStk, t);
            closeID(gProjID); closeID(gSurfID); closeID(gMipZID);
            print("    frame " + t + "/" + nT + "  (" + d2s((getTime() - t0) / 1000, 1) + " s)");
        }
        selectImage(srcID); close();
        stks = newArray(outID, surfStk, mipStk);
        names = newArray("SMP_XYT.tif", "surface_zmap.tif", "mip_zmap.tif");
        for (q = 0; q < 3; q++) {
            selectImage(stks[q]);
            setVoxelSize(pw, ph, 1, vunit);
            if (q == 0) resetMinAndMax();
            saveAs("Tiff", d + names[q]);
            close();
        }
        par = "source=" + jobFile[j] + nl + "series=" + jobName[j] + nl + "pixelWidth=" + pw + nl + "unit=" + vunit + nl
            + "frameInterval_s=" + fint + nl + "frames=" + nT + nl + "zSlices=" + nZ + nl + "rawMin=" + rawMin + nl
            + "direction=" + direction + nl + "stiffness=" + stiff + nl + "filterSize=" + filt + nl + "offset=" + zoff + nl + "depth=" + depth + nl;
        File.saveString(par, d + "params.txt");
        logS("stage 1: projected " + jobFile[j] + " / " + jobName[j] + " (" + nT + " frames, " + nZ + " z-planes; SMP parameters in its params.txt)");
        run("Close All");
    }
    setBatchMode(false);
}

// ---------------------------------------------------------------- stage 1b: drift + bleaching
// Works on the projected XYT stack (paper order: z-projection, drift, bleaching).
// Writes SMP_XYT_corrected.tif; the uncorrected SMP_XYT.tif is never modified.
if (doDrift || doBleach) {
    setBatchMode(true);
    for (j = 0; j < nJobs; j++) {
        d = jobDir[j];
        if (!File.exists(d + "SMP_XYT.tif")) { print("no projection for " + jobName[j] + ", run stage 1 first"); continue; }
        print("[" + (j+1) + "/" + nJobs + "] correcting " + jobFile[j] + " / " + jobName[j]);
        open(d + "SMP_XYT.tif");
        stk = getImageID();
        nF = nSlices;
        note = "";
        if (doDrift && nF > 1) {
            run("StackReg ", "transformation=Translation");
            // translation leaves a zero-filled rim; the valid area common to all frames is a rectangle -> crop to it
            run("Z Project...", "projection=[Min Intensity]");
            mnID = getImageID();
            setThreshold(1, 65535);
            run("Create Selection");
            cx = 0; cy = 0; cw = getWidth(); ch = getHeight();
            if (selectionType() != -1) getSelectionBounds(cx, cy, cw, ch);
            selectImage(mnID); close();
            selectImage(stk);
            run("Select None");
            if (cw < getWidth() || ch < getHeight()) { makeRectangle(cx, cy, cw, ch); run("Crop"); }
            note = note + "drift=StackReg translation; crop x=" + cx + " y=" + cy + " w=" + cw + " h=" + ch + nl;
            print("    drift corrected, valid area x=" + cx + " y=" + cy + " " + cw + "x" + ch);
        }
        before = newArray(nF);
        for (t = 1; t <= nF; t++) { setSlice(t); getStatistics(a_, m_); before[t-1] = m_; }
        if (doBleach && nF > 1) {
            run("Bleach Correction", "correction=[Histogram Matching]");
            if (getImageID() != stk) { newID = getImageID(); selectImage(stk); close(); stk = newID; }
            if (bitDepth() != 16) run("16-bit");
            note = note + "bleach=Histogram Matching" + nl;
        }
        tr = "frame,mean_before_bleach_correction,mean_after\n";
        for (t = 1; t <= nF; t++) {
            selectImage(stk); setSlice(t); getStatistics(a_, m_);
            tr = tr + t + "," + d2s(before[t-1], 2) + "," + d2s(m_, 2) + "\n";
        }
        File.saveString(tr, d + "intensity_trace.csv");
        File.saveString(note, d + "correction.txt");
        selectImage(stk);
        run("Select None");
        saveAs("Tiff", d + "SMP_XYT_corrected.tif");
        logS("stage 1b: " + jobFile[j] + " / " + jobName[j] + " -> SMP_XYT_corrected.tif: " + replace(note, "\n", "; "));
        run("Close All");
    }
    setBatchMode(false);
}

// ---------------------------------------------------------------- stage 2: ROIs
// Data ROIs: any number per recording (ROI.roi / ROI_corrected.roi = ROI 1, then *_2.roi, *_3.roi ...).
// Blank ROI: one per recording over empty background (*_blank.roi); used only to calibrate the intensity floor.
if (doROI && noRoi == 0) {
    setBatchMode(false);
    for (j = 0; j < nJobs; j++) {
        d = jobDir[j];
        if (!File.exists(d + "SMP_XYT.tif")) { print("no projection for " + jobName[j] + ", run stage 1 first"); continue; }
        pickStack(d, useCorr);
        nHave = countRois(d);
        bp = blankPath(d);
        haveBlank = File.exists(bp);
        needData = 1;
        if (nHave > 0 && drawMissing == 1) needData = 0;
        needBlank = 0;
        if (doBlank) { needBlank = 1; if (haveBlank == 1 && drawMissing == 1) needBlank = 0; }
        if (needData == 0 && needBlank == 0) continue;
        if (needData == 1 && drawMissing == 0) {        // 'redraw all': stale ROI files must not survive
            for (k = 1; k <= nHave; k++) { p = roiPath(d, k); dres = File.delete(p); }
        }
        if (needBlank == 1 && haveBlank == 1) dres = File.delete(bp);
        open(d + gSrc);
        stk = getImageID();
        run("Z Project...", "projection=[Average Intensity]");
        run("Enhance Contrast", "saturated=0.35");
        avg = getImageID();
        setTool("freehand");
        nR = nHave;
        if (needData == 1) {
            nR = 0; more = true;
            while (more) {
                selectImage(avg);
                run("Select None");
                drawn = false;
                maxAtt = 1; if (nR == 0) maxAtt = 2;
                for (attempt = 0; attempt < maxAtt && !drawn; attempt++) {
                    waitForUser("ROI " + (nR + 1) + ", recording " + (j+1) + "/" + nJobs + ": " + jobFile[j] + " / " + jobName[j],
                        "Outline continuous, well-lit plasma membrane with the Freehand tool\n(avoid Golgi-dominated or dark regions), then click OK.\nPrevious ROIs of this recording are shown in yellow; do not overlap them.");
                    if (selectionType() != -1) drawn = true;
                }
                more = false;
                if (drawn) {
                    nR++;
                    p = roiPath(d, nR);
                    saveAs("Selection", p);
                    Overlay.addSelection("yellow", 2);
                    run("Select None");
                    Dialog.create("ROI " + nR + " saved");
                    Dialog.addCheckbox("Draw another ROI on this recording", false);
                    Dialog.show();
                    more = Dialog.getCheckbox();
                }
            }
        } else {
            for (k = 1; k <= nHave; k++) {            // show the existing data ROIs while drawing the blank
                selectImage(avg);
                p = roiPath(d, k);
                open(p);
                Overlay.addSelection("yellow", 2);
                run("Select None");
            }
        }
        if (needBlank == 1) {
            selectImage(avg);
            run("Select None");
            drawn = false;
            for (attempt = 0; attempt < 2 && !drawn; attempt++) {
                waitForUser("BLANK ROI, recording " + (j+1) + "/" + nJobs + ": " + jobFile[j] + " / " + jobName[j],
                    "Outline an area with NO signal (outside the cell, dark background) with the Freehand tool,\nroughly as large as your data ROI, then click OK.\nIt must not overlap the yellow data ROIs.");
                if (selectionType() != -1) drawn = true;
            }
            if (drawn) saveAs("Selection", bp);
            else print("no blank ROI drawn for " + jobName[j]);
        }
        print("ROIs for " + jobName[j] + ": " + nR + " data, blank " + needBlank);
        logS("stage 2: " + jobFile[j] + " / " + jobName[j] + ": " + nR + " data ROI(s) on " + gSrc + ", blank ROI drawn now: " + needBlank);
        run("Close All");
    }
}

// ---------------------------------------------------------------- stage 3: ThunderSTORM detection
// Each ROI (data and blank) is analysed separately (ThunderSTORM crops to its bounding box).
// The unfiltered detections that fall inside the freehand polygon are saved as foci_<roi>.csv;
// stage 4 does the filtering and counting from those tables (ThunderSTORM never has to be re-run).
if (doDetect) {
    setBatchMode(false);
    // base level: user value, else lowest raw value over all selected recordings (constant across the batch)
    baseLevel = baseUser;
    if (baseLevel <= 0) {
        baseLevel = 1e9;
        for (j = 0; j < nJobs; j++) {
            if (File.exists(jobDir[j] + "params.txt")) baseLevel = minOf(baseLevel, keyNum(File.openAsString(jobDir[j] + "params.txt"), "rawMin"));
        }
        if (baseLevel > 1e8) baseLevel = 0;
        baseLevel = floor(baseLevel);
    }
    print("ThunderSTORM base level = " + baseLevel);
    logS("stage 3: ThunderSTORM base level used = " + baseLevel);
    expo = "fileformat=[CSV (comma separated)] sigma=true intensity=true chi2=false offset=true saveprotocol=true x=true y=true bkgstd=true id=false uncertainty=true frame=true";
    for (j = 0; j < nJobs; j++) {
        d = jobDir[j];
        if (!File.exists(d + "SMP_XYT.tif")) { print("no projection for " + jobName[j] + ", skipped"); continue; }
        pickStack(d, useCorr);
        nRois = 1; hasBlank = 0;
        if (noRoi == 0) { nRois = countRois(d); bpp = blankPath(d); hasBlank = File.exists(bpp); }
        if (nRois == 0) { print("no ROI for " + jobName[j] + ", skipped"); continue; }
        nTot = nRois + hasBlank;
        print("[" + (j+1) + "/" + nJobs + "] detecting " + jobFile[j] + " / " + jobName[j] + " (" + gSrc + ", " + nRois + " ROI, blank " + hasBlank + ")");
        open(d + gSrc);
        stk = getImageID();
        nF = nSlices; W = getWidth(); H = getHeight();
        getVoxelSize(pw, ph, pd, vunit);
        pxnm = pw * 1000;
        ufac = 1;
        if (vunit == "nm") { pxnm = pw; ufac = 0.001; }
        covered = newArray(W * H);
        overlapPx = 0;
        info = "stack=" + gSrc + "\n";
        for (r = 1; r <= nTot; r++) {
            isBlank = 0; if (r > nRois) isBlank = 1;
            tag = "roi" + r; if (isBlank == 1) tag = "blank";
            useROI = 1; if (noRoi == 1) useROI = 0;
            selectImage(stk);
            run("Select None");
            if (useROI == 1) {
                if (isBlank == 1) p = blankPath(d); else p = roiPath(d, r);
                open(p);
            }
            selectImage(stk);
            rx = 0; ry = 0; rw = W; rh = H;
            if (selectionType() != -1) { getSelectionBounds(rx, ry, rw, rh); }
            // snapshot of the ROI mask: counting must not depend on which window is active
            // (ThunderSTORM's ASH window can grab focus while results are being read)
            inRoi = newArray(rw * rh);
            for (yy = 0; yy < rh; yy++) {
                for (xx = 0; xx < rw; xx++) {
                    v_ = 1;
                    if (useROI == 1) v_ = selectionContains(rx + xx, ry + yy);
                    inRoi[yy * rw + xx] = v_;
                    if (v_ == 1) {
                        ci = (ry + yy) * W + rx + xx;
                        if (covered[ci] == 1) overlapPx++;
                        covered[ci] = 1;
                    }
                }
            }
            getStatistics(area);
            areaR = area * ufac * ufac;
            run("Camera setup", "readoutnoise=0.0 offset=" + baseLevel + " quantumefficiency=1.0 isemgain=false photons2adu=" + p2adu + " pixelsize=" + pxnm);
            run("Run analysis", "filter=[Wavelet filter (B-Spline)] scale=" + wScale + " order=" + wOrder
                + " detector=[Local maximum] connectivity=8-neighbourhood threshold=[" + thrExpr + "]"
                + " estimator=[PSF: Integrated Gaussian] sigma=" + sig0 + " fitradius=" + fitR + " method=[Weighted Least squares]"
                + " full_image_fitting=false mfaenabled=false renderer=[Averaged shifted histograms] magnification=1.0"
                + " colorizez=false threed=false shifts=2 repaint=50");
            rawFile = d + "thunderstorm_raw_" + tag + ".csv";
            run("Export results", "filepath=[" + rawFile + "] " + expo);
            if (isOpen("Averaged shifted histograms")) { selectWindow("Averaged shifted histograms"); saveAs("Tiff", d + "ASH_" + tag + ".tif"); }
            closeAllBut(stk);
            // keep only detections inside the polygon (coordinates converted to full-frame pixels)
            lines = split(File.openAsString(rawFile), "\n");
            outTxt = "frame,x_px,y_px,sigma_nm,intensity,offset,bkgstd,uncertainty_nm\n";
            nIn = 0;
            for (i = 1; i < lines.length; i++) {
                pp = split(lines[i], ",");
                if (pp.length < 8) continue;
                xp = parseFloat(pp[1]) / pxnm + rx;
                yp = parseFloat(pp[2]) / pxnm + ry;
                ix = floor(xp) - rx; iy = floor(yp) - ry;
                inside = false;
                if (ix >= 0 && ix < rw && iy >= 0 && iy < rh) inside = inRoi[iy * rw + ix] == 1;
                if (inside) {
                    outTxt = outTxt + floor(parseFloat(pp[0]) + 0.5) + "," + d2s(xp, 3) + "," + d2s(yp, 3) + "," + pp[3] + "," + pp[4] + "," + pp[5] + "," + pp[6] + "," + pp[7] + "\n";
                    nIn++;
                }
            }
            File.saveString(outTxt, d + "foci_" + tag + ".csv");
            info = info + tag + "," + d2s(areaR, 3) + "," + nF + "," + nIn + "\n";
        }
        File.saveString(info, d + "rois.txt");
        logS("stage 3: " + jobFile[j] + " / " + jobName[j] + " (" + gSrc + ", pixel " + d2s(pxnm, 1) + " nm): ROI table (tag,area um2,frames,detections inside polygon) " + replace(info, "\n", " | "));
        if (overlapPx > 0) print("    WARNING: ROIs overlap by " + overlapPx + " px; foci there are counted twice");
        for (k = nRois + 1; k <= nRois + 20; k++) {      // stale outputs of ROIs that no longer exist
            sf = d + "foci_roi" + k + ".csv";
            if (File.exists(sf)) { dres = File.delete(sf); dres = File.delete(d + "thunderstorm_raw_roi" + k + ".csv"); dres = File.delete(d + "ASH_roi" + k + ".tif"); }
        }
        if (hasBlank == 0) {
            sf = d + "foci_blank.csv";
            if (File.exists(sf)) { dres = File.delete(sf); dres = File.delete(d + "thunderstorm_raw_blank.csv"); dres = File.delete(d + "ASH_blank.tif"); }
        }
        run("Close All");
    }
}

// ---------------------------------------------------------------- stage 4: filters, intensity floor, counting
// Works only from the saved foci_*.csv tables, so it is fast and can be repeated with other settings.
// Per frame, the densities of all data ROIs of a recording are pooled (sum of foci / sum of areas);
// that pooled value is the per-frame replicate. Blank ROIs give the false-positive rate and the
// intensity distribution of noise detections, from which the floor is proposed.
if (doCount) {
    gFilt = newArray(offMin, uncMin, uncMax, sigMin, sigMax, intMax, intFloor);
    logS("stage 4: counting from the saved tables with the filters and intensity floor listed above; overlay of counted foci: " + doOverlay + " (circle radius " + ovRad + " px)");
    gPool = newArray(0);
    perFrame = outDir + "CSC_density_per_frame.csv";
    perRoiFrame = outDir + "CSC_density_per_roi_frame.csv";
    perRec = outDir + "CSC_density_per_recording.csv";
    perRoi = outDir + "CSC_density_per_roi.csv";
    perBlank = outDir + "CSC_blank_per_recording.csv";
    File.saveString("file,series,stack,n_rois,frame,n_foci,n_foci_no_floor,roi_area_um2,density_per_um2,intensity_floor\n", perFrame);
    File.saveString("file,series,stack,roi,frame,n_foci,roi_area_um2,density_per_um2\n", perRoiFrame);
    File.saveString("file,series,stack,n_rois,n_frames,roi_area_um2,mean_n_foci,mean_density_per_um2,sd_density,sem_density,intensity_floor\n", perRec);
    File.saveString("file,series,stack,roi,n_frames,roi_area_um2,mean_n_foci,mean_density_per_um2,sd_density\n", perRoi);
    File.saveString("file,series,stack,blank_area_um2,n_frames,mean_false_pos_per_frame_no_floor,false_pos_density_no_floor,mean_false_pos_per_frame_with_floor,false_pos_density_with_floor,intensity_floor\n", perBlank);
    for (j = 0; j < nJobs; j++) {
        d = jobDir[j];
        if (!File.exists(d + "rois.txt")) { print("no detection tables for " + jobName[j] + ", run stage 3 first"); continue; }
        tl = split(File.openAsString(d + "rois.txt"), "\n");
        stackName = substring(tl[0], 6);
        tagR = newArray(50); areaR = newArray(50); nRoiT = 0; hasBlank = 0; blankArea = 0; nF = 0;
        for (q = 1; q < tl.length; q++) {
            fl = split(tl[q], ",");
            if (fl.length < 3) continue;
            nF = parseFloat(fl[2]);
            if (fl[0] == "blank") { hasBlank = 1; blankArea = parseFloat(fl[1]); }
            else { tagR[nRoiT] = fl[0]; areaR[nRoiT] = parseFloat(fl[1]); nRoiT++; }
        }
        if (nRoiT == 0) { print("no data ROI tables for " + jobName[j]); continue; }
        cnt = newArray(nRoiT * nF); cnt0 = newArray(nRoiT * nF);
        totArea = 0;
        for (r = 0; r < nRoiT; r++) {
            cr = newArray(nF); cr0 = newArray(nF);
            countFociFile(d + "foci_" + tagR[r] + ".csv", nF, cr, cr0, 0);
            for (t = 0; t < nF; t++) { cnt[r * nF + t] = cr[t]; cnt0[r * nF + t] = cr0[t]; }
            totArea = totArea + areaR[r];
        }
        pre = "" + csv(jobFile[j]) + "," + csv(jobName[j]) + "," + stackName + ",";
        sum = 0; sum2 = 0; nsum = 0;
        for (t = 0; t < nF; t++) {
            tot = 0; tot0 = 0;
            for (r = 0; r < nRoiT; r++) {
                c = cnt[r * nF + t];
                tot = tot + c; tot0 = tot0 + cnt0[r * nF + t];
                File.append(pre + (r + 1) + "," + (t + 1) + "," + c + "," + d2s(areaR[r], 3) + "," + d2s(c / areaR[r], 4), perRoiFrame);
            }
            dens = tot / totArea;
            File.append(pre + nRoiT + "," + (t + 1) + "," + tot + "," + tot0 + "," + d2s(totArea, 3) + "," + d2s(dens, 4) + "," + intFloor, perFrame);
            sum = sum + dens; sum2 = sum2 + dens * dens; nsum = nsum + tot;
        }
        mean = sum / nF;
        sd = 0; if (nF > 1) sd = sqrt(maxOf(0, (sum2 - nF * mean * mean) / (nF - 1)));
        File.append(pre + nRoiT + "," + nF + "," + d2s(totArea, 3) + "," + d2s(nsum / nF, 2) + "," + d2s(mean, 4) + "," + d2s(sd, 4) + "," + d2s(sd / sqrt(nF), 4) + "," + intFloor, perRec);
        for (r = 0; r < nRoiT; r++) {
            s1 = 0; s2 = 0; sn = 0;
            for (t = 0; t < nF; t++) { c = cnt[r * nF + t]; dd = c / areaR[r]; s1 = s1 + dd; s2 = s2 + dd * dd; sn = sn + c; }
            m1 = s1 / nF; sd1 = 0; if (nF > 1) sd1 = sqrt(maxOf(0, (s2 - nF * m1 * m1) / (nF - 1)));
            File.append(pre + (r + 1) + "," + nF + "," + d2s(areaR[r], 3) + "," + d2s(sn / nF, 2) + "," + d2s(m1, 4) + "," + d2s(sd1, 4), perRoi);
        }
        msg = "[" + (j+1) + "/" + nJobs + "] " + jobName[j] + ": " + nRoiT + " ROI, " + d2s(totArea, 1) + " um2, mean density " + d2s(mean, 3) + " +/- " + d2s(sd, 3) + " CSC/um2";
        if (hasBlank == 1 && File.exists(d + "foci_blank.csv")) {
            bc = newArray(nF); bc0 = newArray(nF);
            countFociFile(d + "foci_blank.csv", nF, bc, bc0, 1);
            b1 = 0; b0 = 0;
            for (t = 0; t < nF; t++) { b1 = b1 + bc[t]; b0 = b0 + bc0[t]; }
            File.append(pre + d2s(blankArea, 3) + "," + nF + "," + d2s(b0 / nF, 2) + "," + d2s(b0 / nF / blankArea, 4) + "," + d2s(b1 / nF, 2) + "," + d2s(b1 / nF / blankArea, 4) + "," + intFloor, perBlank);
            msg = msg + "; blank: " + d2s(b0 / nF / blankArea, 3) + " false foci/um2 (" + d2s(b1 / nF / blankArea, 3) + " above floor)";
        }
        print(msg);
        logS("stage 4: " + msg);
        if (doOverlay) {
            // overlay of the counted foci (pass the filters and the floor) on the stack that was analysed:
            // data-ROI foci cyan, blank-ROI foci magenta, data ROI outlines yellow, blank outline orange
            if (stackName == "SMP_XYT_corrected.tif") gRoi = "ROI_corrected.roi"; else gRoi = "ROI.roi";
            if (File.exists(d + stackName)) {
                setBatchMode(true);
                open(d + stackName);
                ovID = getImageID();
                run("Remove Overlay");
                for (r = 0; r < nRoiT; r++) drawFoci(d + "foci_" + tagR[r] + ".csv", ovRad, "cyan");
                if (hasBlank == 1) drawFoci(d + "foci_blank.csv", ovRad, "magenta");
                for (r = 1; r <= nRoiT; r++) {
                    rp = roiPath(d, r);
                    if (File.exists(rp)) { selectImage(ovID); open(rp); Overlay.addSelection("yellow", 1); Overlay.setPosition(0); run("Select None"); }
                }
                if (hasBlank == 1) {
                    bp2 = blankPath(d);
                    if (File.exists(bp2)) { selectImage(ovID); open(bp2); Overlay.addSelection("orange", 1); Overlay.setPosition(0); run("Select None"); }
                }
                selectImage(ovID);
                saveAs("Tiff", d + "foci_overlay.tif");
                close();
                setBatchMode(false);
            } else print("    overlay skipped: " + d + stackName + " not found");
        }
    }
    // intensity distribution of the noise detections in the blank ROIs -> proposed floor
    nPool = gPool.length;
    if (nPool > 0) {
        Array.sort(gPool);
        pc = newArray(50, 90, 95, 99, 99.9, 100);
        ctxt = "percentile,intensity\n";
        line = "Blank-ROI noise detections (pass all filters except the floor), n=" + nPool + ": ";
        for (q = 0; q < pc.length; q++) {
            idx = floor(pc[q] / 100 * (nPool - 1));
            ctxt = ctxt + pc[q] + "," + d2s(gPool[idx], 0) + "\n";
            line = line + "p" + pc[q] + "=" + d2s(gPool[idx], 0) + "  ";
        }
        File.saveString(ctxt, outDir + "CSC_blank_calibration.csv");
        print(line);
        print("Proposed intensity floor (99th percentile of blank detections): " + d2s(gPool[floor(0.99 * (nPool - 1))], 0) + "  (current floor " + intFloor + ")");
logS(line);
logS("stage 4: proposed intensity floor (99th percentile of blank detections) = " + d2s(gPool[floor(0.99 * (nPool - 1))], 0) + "; floor used in this count = " + intFloor);
    } else {
        print("No blank-ROI detections available (draw blank ROIs in stage 2 and run stage 3).");
        logS("stage 4: no blank-ROI detections available");
    }
}

setOption("ScaleConversions", prevScale == "true");   // give Fiji its original setting back
print("Done in " + d2s((getTime() - tStart) / 60000, 1) + " min. Results in " + outDir);
logS("finished: " + d2s((getTime() - tStart) / 60000, 1) + " min");
selectWindow("Log");
saveAs("Text", outDir + "log.txt");

// ---------------------------------------------------------------- helpers
function param(key, def) {
    i = indexOf(args, key + "=");
    if (i < 0) return def;
    s = substring(args, i + lengthOf(key) + 1);
    j = indexOf(s, "|");
    if (j >= 0) s = substring(s, 0, j);
    return s;
}
function getKey(txt, key) {
    ls = split(txt, "\n");
    for (i = 0; i < ls.length; i++) if (startsWith(ls[i], key + "=")) return substring(ls[i], lengthOf(key) + 1);
    return "";
}
function fwd(p) { return replace(p, "\\", "/"); }
function safe(s) { return replace(s, "[^A-Za-z0-9_+\\-\\.]", "_"); }
function csv(s) { return replace(s, ",", ";"); }
function fileBase(n) { i = lastIndexOf(n, "."); if (i > 0) return substring(n, 0, i); return n; }
function closeID(id) { if (isOpen(id)) { selectImage(id); close(); } }
// copy a single 32-bit result image into slice t of a 16-bit stack
function putSlice(srcID, dstID, t) {
    selectImage(srcID);
    run("Duplicate...", "title=tmp16");
    run("16-bit");
    run("Copy");
    close();
    selectImage(dstID);
    setSlice(t);
    run("Paste");
}
var gSrc = "SMP_XYT.tif";
var gRoi = "ROI.roi";
// which stack/ROI pair a series uses; the corrected stack has its own coordinates (cropped), so its own ROI file
function pickStack(d, useC) {
    gSrc = "SMP_XYT.tif"; gRoi = "ROI.roi";
    if (useC == 1) {
        if (File.exists(d + "SMP_XYT_corrected.tif")) { gSrc = "SMP_XYT_corrected.tif"; gRoi = "ROI_corrected.roi"; }
    }
}
function pad2(v) { s = "" + v; if (lengthOf(s) < 2) s = "0" + s; return s; }
var gSettings = "";
// append a line to the settings record of this run
function logS(m) { if (gSettings != "") File.append(m, gSettings); }
function pnum(key, def) { s = param(key, def); return parseFloat(s); }
function pbool(key, def) { s = param(key, def); if (s == "1") return true; return false; }
function keyNum(txt, key) { s = getKey(txt, key); return parseFloat(s); }
// ROI file k of a recording: ROI 1 keeps the legacy name, further ROIs get _2, _3, ...
function roiPath(d, r) {
    b = substring(gRoi, 0, lengthOf(gRoi) - 4);
    if (r == 1) return d + b + ".roi";
    return d + b + "_" + r + ".roi";
}
function countRois(d) {
    n = 0; go = true;
    while (go) {
        p = roiPath(d, n + 1);
        if (File.exists(p)) n++; else go = false;
    }
    return n;
}
// close every image except keepID (ThunderSTORM leaves ASH windows behind)
function closeAllBut(keepID) {
    // ThunderSTORM's windows can open or close on their own while we do this, so every step is guarded
    n = nImages;
    ids = newArray(n);
    k = 0;
    for (i = 1; i <= n; i++) {
        if (i <= nImages) { selectImage(i); ids[k] = getImageID(); k++; }
    }
    for (i = 0; i < k; i++) {
        if (ids[i] != keepID) {
            if (isOpen(ids[i])) { selectImage(ids[i]); close(); }
        }
    }
    selectImage(keepID);
}
// blank (empty-background) ROI of a recording
function blankPath(d) {
    b = substring(gRoi, 0, lengthOf(gRoi) - 4);
    return d + b + "_blank.roi";
}
var gFilt = newArray(7);      // offset>, unc>, unc<, sigma>, sigma<, intensity<, intensity floor
var gPool = newArray(0);      // intensities of blank-ROI detections that pass all filters except the floor
// count filtered foci per frame in a foci_*.csv: cnt = with the intensity floor, cntNF = without
function countFociFile(path, nF, cnt, cntNF, isBlank) {
    lines = split(File.openAsString(path), "\n");
    loc = newArray(lines.length); nloc = 0;
    for (i = 1; i < lines.length; i++) {
        pp = split(lines[i], ",");
        if (pp.length < 8) continue;
        fr = floor(parseFloat(pp[0]) + 0.5);
        sg = parseFloat(pp[3]); it = parseFloat(pp[4]); ofs = parseFloat(pp[5]); un = parseFloat(pp[7]);
        ok = 0;
        if (ofs > gFilt[0] && un > gFilt[1] && un < gFilt[2] && sg > gFilt[3] && sg < gFilt[4] && it < gFilt[5]) ok = 1;
        if (ok == 1) {
            if (fr >= 1 && fr <= nF) {
                cntNF[fr - 1] = cntNF[fr - 1] + 1;
                if (it > gFilt[6]) cnt[fr - 1] = cnt[fr - 1] + 1;
                if (isBlank == 1) { loc[nloc] = it; nloc++; }
            }
        }
    }
    if (nloc > 0) gPool = Array.concat(gPool, Array.trim(loc, nloc));
}
// circles around the counted foci of one table on the overlay of the active image (pass the filters and the floor)
function drawFoci(path, rad, color) {
    lines = split(File.openAsString(path), "\n");
    nfr = nSlices;
    for (i = 1; i < lines.length; i++) {
        pp = split(lines[i], ",");
        if (pp.length < 8) continue;
        fr = floor(parseFloat(pp[0]) + 0.5);
        sg = parseFloat(pp[3]); it = parseFloat(pp[4]); ofs = parseFloat(pp[5]); un = parseFloat(pp[7]);
        ok = 0;
        if (ofs > gFilt[0] && un > gFilt[1] && un < gFilt[2] && sg > gFilt[3] && sg < gFilt[4] && it < gFilt[5]) ok = 1;
        if (ok == 1) {
            if (it > gFilt[6]) {
                if (fr >= 1 && fr <= nfr) {
                    xp = parseFloat(pp[1]); yp = parseFloat(pp[2]);   // continuous pixel coordinates, same convention as ImageJ
                    makeOval(xp - rad, yp - rad, 2 * rad, 2 * rad);
                    Overlay.addSelection(color, 1);
                    Overlay.setPosition(fr);
                }
            }
        }
    }
    run("Select None");
}
// ===== FUNCTIONS =====
// ---------------------------------------------------------------------------
//  Smooth Manifold Projection (SMP) - port of SMP_BATCH_GUI_SMPbasedMAX_mod.m
// ---------------------------------------------------------------------------
var gProjID = 0;     // result: SMP projection of the last frame (32-bit, single image)
var gSurfID = 0;     // result: smoothed surface z-map of the last frame (32-bit)
var gMipZID = 0;     // result: raw MIP z-map of the last frame (32-bit)
var ENV = newArray(1);
var gEnvID = 0;
var gKeepEnv = false;

// Equivalent of MATLAB envelope(x, np, 'peak') (upper envelope):
// spline through local maxima that are > np samples apart (highest peaks win).
// Result is written to the global array ENV (length n).
function envUpper(x, n, np) {
    ENV = newArray(n);
    locs = newArray(n);
    nl = 0;
    // local maxima, plateau -> left-most sample (MATLAB findpeaks behaviour)
    i = 1;
    while (i <= n - 2) {
        if (x[i] > x[i-1]) {
            j = i;
            while (j < n - 1) {
                if (x[j+1] == x[j]) j++; else break;
            }
            if (j < n - 1) {
                if (x[j+1] < x[j]) { locs[nl] = i; nl++; }
            }
            i = j + 1;
        } else i++;
    }
    // MinPeakDistance: visit peaks from highest to lowest (ties: left first)
    keep = newArray(maxOf(nl, 1));
    if (nl == 1) keep[0] = 1;
    if (nl > 1) {
        hmax = x[locs[0]];
        for (k = 1; k < nl; k++) hmax = maxOf(hmax, x[locs[k]]);
        keys = newArray(nl);
        for (k = 0; k < nl; k++) keys[k] = (hmax - x[locs[k]]) * 65536 + k;
        Array.sort(keys);
        blocked = newArray(n);
        for (a = 0; a < nl; a++) {
            k = keys[a] % 65536;
            p = locs[k];
            if (blocked[p] == 0) {
                keep[k] = 1;
                lo = maxOf(0, p - np); hi = minOf(n - 1, p + np);
                for (q = lo; q <= hi; q++) blocked[q] = 1;
            }
        }
    }
    px = newArray(nl + 2);
    py = newArray(nl + 2);
    nk = 0;
    for (k = 0; k < nl; k++) {
        if (keep[k] == 1) { px[nk] = locs[k]; py[nk] = x[locs[k]]; nk++; }
    }
    if (nk < 2) {   // MATLAB adds the first/last sample as knots when < 2 peaks
        if (nk == 0) {
            px[0] = 0; py[0] = x[0]; px[1] = n - 1; py[1] = x[n-1]; nk = 2;
        } else {
            px[2] = n - 1; py[2] = x[n-1];
            px[1] = px[0]; py[1] = py[0];
            px[0] = 0; py[0] = x[0];
            nk = 3;
        }
    }
    if (nk == 2) {
        sl = (py[1] - py[0]) / (px[1] - px[0]);
        for (t = 0; t < n; t++) ENV[t] = py[0] + sl * (t - px[0]);
        return;
    }
    if (nk == 3) {
        d01 = (py[1] - py[0]) / (px[1] - px[0]);
        d12 = (py[2] - py[1]) / (px[2] - px[1]);
        d012 = (d12 - d01) / (px[2] - px[0]);
        for (t = 0; t < n; t++) ENV[t] = py[0] + (t - px[0]) * (d01 + (t - px[1]) * d012);
        return;
    }
    // cubic spline, not-a-knot end conditions (MATLAB spline / interp1 'spline')
    h = newArray(nk - 1);
    dl = newArray(nk - 1);
    for (i = 0; i < nk - 1; i++) { h[i] = px[i+1] - px[i]; dl[i] = (py[i+1] - py[i]) / h[i]; }
    sa = newArray(nk); sd = newArray(nk); sc = newArray(nk); sb = newArray(nk);
    x31 = h[0] + h[1];
    xn = h[nk-3] + h[nk-2];
    sd[0] = h[1]; sc[0] = x31;
    sb[0] = ((h[0] + 2 * x31) * h[1] * dl[0] + h[0] * h[0] * dl[1]) / x31;
    for (i = 1; i < nk - 1; i++) {
        sa[i] = h[i]; sd[i] = 2 * (h[i] + h[i-1]); sc[i] = h[i-1];
        sb[i] = 3 * (h[i] * dl[i-1] + h[i-1] * dl[i]);
    }
    sa[nk-1] = xn; sd[nk-1] = h[nk-3];
    sb[nk-1] = (h[nk-2] * h[nk-2] * dl[nk-3] + (2 * xn + h[nk-2]) * h[nk-3] * dl[nk-2]) / xn;
    for (i = 1; i < nk; i++) {
        w = sa[i] / sd[i-1];
        sd[i] = sd[i] - w * sc[i-1];
        sb[i] = sb[i] - w * sb[i-1];
    }
    sl = newArray(nk);
    sl[nk-1] = sb[nk-1] / sd[nk-1];
    for (i = nk - 2; i >= 0; i--) sl[i] = (sb[i] - sc[i] * sl[i+1]) / sd[i];
    for (i = 0; i < nk - 1; i++) {
        xs = px[i]; if (i == 0) xs = 0;
        xe = px[i+1] - 1; if (i == nk - 2) xe = n - 1;
        c2 = (3 * dl[i] - 2 * sl[i] - sl[i+1]) / h[i];
        c3 = (sl[i] + sl[i+1] - 2 * dl[i]) / (h[i] * h[i]);
        for (t = xs; t <= xe; t++) {
            u = t - px[i];
            ENV[t] = py[i] + u * (sl[i] + u * (c2 + u * c3));
        }
    }
}

// result image = MATLAB ceil(medfilt2(img, [K K])) for integer-valued 32-bit img
// (even K: mean of the two middle values; image edges: replicated, see notes)
function squareMedianCeil(srcID, K) {
    selectImage(srcID);
    getStatistics(area, mean, vmin, vmax);
    n = K * K;
    r1 = floor((n + 1) / 2);
    r2 = floor(n / 2) + 1;
    T1 = n - r1;
    T2 = n - r2;
    // 1-D box kernels. ImageJ's Convolve is a correlation: tap j <-> offset j - centre.
    // MATLAB window for even K is [i-K/2+1, i+K/2]; odd K is centred.
    taps = K;
    if (K % 2 == 0) taps = K + 1;
    vk = "";   // ImageJ only accepts the kernel as a column here; rows are done by transposing
    for (j = 0; j < taps; j++) {
        val = 1;
        if (K % 2 == 0 && j == 0) val = 0;
        vk = vk + val + "\n";
    }
    // the box sums are accumulated transposed (H x W) and transposed back at the end
    newImage("m1", "32-bit black", getHeight(), getWidth(), 1);
    m1 = getImageID();
    newImage("m2", "32-bit black", getHeight(), getWidth(), 1);
    m2 = getImageID();
    for (v = vmin; v < vmax; v++) {
        selectImage(srcID);
        run("Duplicate...", "title=ind");
        run("Subtract...", "value=" + v);
        run("Min...", "value=0");
        run("Max...", "value=1");                       // 1 where value > v
        run("Convolve...", "text1=[" + vk + "]");
        run("Rotate 90 Degrees Right"); run("Flip Horizontally");   // transpose
        run("Convolve...", "text1=[" + vk + "]");       // box sum of the indicator (transposed)
        boxID = getImageID();
        run("Duplicate...", "title=t1");
        run("Subtract...", "value=" + T1);
        run("Min...", "value=0");
        run("Max...", "value=1");
        t1 = getImageID();
        imageCalculator("Add", m1, t1);
        selectImage(boxID);
        run("Duplicate...", "title=t2");
        run("Subtract...", "value=" + T2);
        run("Min...", "value=0");
        run("Max...", "value=1");
        t2 = getImageID();
        imageCalculator("Add", m2, t2);
        selectImage(t1); close();
        selectImage(t2); close();
        selectImage(boxID); close();
    }
    imageCalculator("Add", m1, m2);                     // m1 = (a1-vmin) + (a2-vmin)
    selectImage(m1);
    run("Add...", "value=" + (2 * vmin + 1));
    run("Divide...", "value=2");
    run("Macro...", "code=v=floor(v)");                 // ceil of the mean of the two middle values
    run("Rotate 90 Degrees Right"); run("Flip Horizontally");   // transpose back
    rename("surface");
    selectImage(m2); close();
    return getImageID();
}

// Process one z-stack (single time point). direction "IN"/"OUT".
// Sets gProjID (projection) and gSurfID (surface z-map), both 32-bit.
function smpFrame(stackID, direction, stiff, filt, offset, depth) {
    selectImage(stackID);
    S = nSlices; W = getWidth(); H = getHeight();
    // 1. 3x3 median per slice (medfilt2 [3 3])
    run("Duplicate...", "title=smp_raw duplicate");
    run("Median...", "radius=1 stack");
    run("32-bit");
    rawID = getImageID();
    // 2. MIP and its z-map (first slice holding the maximum)
    run("Z Project...", "projection=[Max Intensity]");
    mipID = getImageID();
    imageCalculator("Subtract create 32-bit stack", rawID, mipID);
    dID = getImageID();
    run("Abs", "stack");
    run("Max...", "value=1 stack");
    run("Multiply...", "value=1000 stack");
    for (k = 1; k <= S; k++) { setSlice(k); run("Add...", "value=" + k + " slice"); }
    run("Z Project...", "projection=[Min Intensity]");
    rename("mip_zmap");
    zmapID = getImageID();
    selectImage(dID); close();
    selectImage(mipID); close();
    // 3. envelopes along columns and rows, combined as in the .m file
    zf = newArray(W * H);
    selectImage(zmapID);
    for (y = 0; y < H; y++) for (x = 0; x < W; x++) zf[y * W + x] = getPixel(x, y);
    sgn = 1; if (direction == "IN") sgn = -1;
    e1 = newArray(W * H);
    ln = newArray(maxOf(W, H));
    for (x = 0; x < W; x++) {
        for (y = 0; y < H; y++) ln[y] = sgn * zf[y * W + x];
        envUpper(ln, H, stiff);
        for (y = 0; y < H; y++) e1[y * W + x] = floor(sgn * ENV[y] + 0.5);
    }
    newImage("env_max", "32-bit black", W, H, 1);
    envID = getImageID();
    for (y = 0; y < H; y++) {
        for (x = 0; x < W; x++) ln[x] = sgn * zf[y * W + x];
        envUpper(ln, W, stiff);
        for (x = 0; x < W; x++) {
            a = e1[y * W + x];
            b = floor(sgn * ENV[x] + 0.5);
            if (sgn > 0) v = maxOf(a, b); else v = minOf(a, b);
            if (v > S) v = S;
            if (v < 1) v = 1;
            setPixel(x, y, v);
        }
    }
    updateDisplay();
    // 4. final median filter -> smooth surface
    surfID = squareMedianCeil(envID, filt);
    gEnvID = envID;
    if (!gKeepEnv) { selectImage(envID); close(); }
    // 5. SMP: max over the planes surface-1 .. surface+1 (+offset); keep the arg-max plane
    selectImage(surfID);
    run("Duplicate...", "title=target");
    run("Add...", "value=" + offset);
    tgtID = getImageID();
    newImage("acc", "32-bit black", W, H, 1);
    accID = getImageID();
    newImage("arg", "32-bit black", W, H, 1);
    argID = getImageID();
    for (k = 1; k <= S; k++) {
        selectImage(tgtID);
        run("Duplicate...", "title=mk");
        run("Subtract...", "value=" + k);
        run("Abs");
        run("Subtract...", "value=1");
        run("Min...", "value=0");
        run("Max...", "value=1");
        run("Multiply...", "value=-1");
        run("Add...", "value=1");                       // 1 inside surface+-1 plane window
        mkID = getImageID();
        selectImage(rawID); setSlice(k);
        run("Duplicate...", "title=sk");
        skID = getImageID();
        imageCalculator("Multiply", skID, mkID);        // sk = masked plane
        selectImage(mkID); close();
        imageCalculator("Subtract create 32-bit", skID, accID);
        run("Min...", "value=0");
        run("Max...", "value=1");                       // 1 where plane k beats the running max
        gtID = getImageID();
        imageCalculator("Max", accID, skID);
        selectImage(skID); close();
        selectImage(argID);
        run("Duplicate...", "title=karg");
        run("Multiply...", "value=-1");
        run("Add...", "value=" + k);                    // k - arg
        kaID = getImageID();
        imageCalculator("Multiply", kaID, gtID);        // gt * (k - arg)
        imageCalculator("Add", argID, kaID);            // arg moves to k where plane k won
        selectImage(kaID); close();
        selectImage(gtID); close();
    }
    selectImage(tgtID); close();
    smpID = accID;
    // 6. optional SMP-based MIP (depth planes into the surface)
    gProjID = smpID;
    if (depth > 0) {
        newImage("acc2", "32-bit black", W, H, 1);
        acc2 = getImageID();
        kmax = S;
        if (direction == "IN") kmax = S - 1;
        for (k = 1; k <= kmax; k++) {
            selectImage(argID);
            run("Duplicate...", "title=dd");
            if (direction == "IN") {
                run("Multiply...", "value=-1");
                run("Add...", "value=" + k);            // k - arg
            } else {
                run("Subtract...", "value=" + k);       // arg - k
            }
            ddID = getImageID();
            run("Duplicate...", "title=neg");
            run("Multiply...", "value=-1");
            run("Min...", "value=0");
            run("Max...", "value=1");                   // 1 if d < 0
            negID = getImageID();
            selectImage(ddID);
            run("Subtract...", "value=" + depth);
            run("Min...", "value=0");
            run("Max...", "value=1");                   // 1 if d > depth
            imageCalculator("Add", ddID, negID);
            run("Multiply...", "value=-1");
            run("Add...", "value=1");                   // 1 inside window
            selectImage(negID); close();
            selectImage(rawID); setSlice(k);
            run("Duplicate...", "title=sk");
            skID = getImageID();
            imageCalculator("Multiply", skID, ddID);
            imageCalculator("Max", acc2, skID);
            selectImage(skID); close();
            selectImage(ddID); close();
        }
        selectImage(accID); close();
        gProjID = acc2;
    }
    selectImage(argID); close();
    selectImage(zmapID); gMipZID = zmapID;
    gSurfID = surfID;
    selectImage(rawID); close();
}

function closeTitleIfOpen(t) {
    if (isOpen(t)) { selectWindow(t); close(); }
}
