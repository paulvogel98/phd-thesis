/*
 * ============================================================================
 *  2_map_projection.ijm  --  Protoplast PM surface map (Lambert equal-area) and GP map
 * ============================================================================
 *  README
 *  ------
 *  PROTOPLAST VERSION (adapted from the GUV pipeline; the original is in _GUV_originals/)
 *    - ALL geometry (automatic outer limit, ring detection + contrast checks, sphere fit,
 *      per-ray membrane peak, QC montage, review projection) uses the smoothed C1 ONLY
 *      (ordered channel). C2 contains chloroplast autofluorescence and would pull the
 *      detection onto chloroplasts. I1 and I2 are both integrated at the C1-defined position.
 *    - Chloroplast autofluorescence mask (AF_MASK_ON). Membrane dye is a THIN line, blurred equally
 *      in C1 and C2; a chloroplast pressed against the PM is a THICK object bright in C2 only. For
 *      every map pixel the mean C1 and C2 in a band AF_IN_NEAR_UM..AF_IN_FAR_UM (0.8-2 um) INSIDE
 *      the membrane peak is measured (background subtracted) and divided by the mean membrane signal
 *      of the same channel:  AF_index = f2 - f1  (about 0 for clean membrane, >> 0 at chloroplasts).
 *      Pixels with AF_index > AF_INDEX_THR (0.3) are seeds; the mask grows into connected pixels with
 *      AF_index > AF_INDEX_LOW (0.15), is dilated by AF_DILATE_PX, and these pixels are NaN in
 *      <id>_GP.tif (rule 1). Rule 2 (AF_RATIO_ON) catches chloroplasts lying flat ON the PM (extra C2
 *      inside the membrane band itself, I1 about unchanged): I2/I1 AND I2/(row median of I2)
 *      > median + AF_MAD_K*MAD,
 *      median/MAD taken from the pixels that passed rule 1 (a per-cell median alone fails when
 *      chloroplasts line most of the PM). Every masked region then grows into connected I2/I1 outliers
 *      (chloroplast fringe); isolated low-GP patches away from chloroplasts are kept. Unmasked GP: <id>_GP_raw.tif; mask: <id>_AFmask.tif
 *      (255 = rule 1, 128 = rule 2, 0 = kept);
 *      intensity stack slices 4-6: I1_inside, I2_inside, AF_index; masked pixels are grey in
 *      <id>_GP.png; maps_log.csv column af_masked_fraction (masked / valid pixels, interpolated
 *      map). Check the PNGs: cells where most of the PM is masked carry little information.
 *    - File and folder names keep "GUV" (GUV_crops, GUV_maps, <lif>_sNN_GUVNN) so that
 *      existing crops stay usable; "GUV" below means "protoplast".
 *  PURPOSE
 *    Di-4-ANEPPDHQ GUV pipeline, step 2 of 3. Batch over a GUV_crops folder
 *    (output of macro 1). For every GUV z-stack the macro
 *      1. finds the membrane ring in every z-slice (ray casting + circle fit),
 *      2. fits a sphere through the rings (centre xc,yc,zc and radius R),
 *      3. measures the dye intensity of both emission channels around the
 *         membrane for 360 angles x every z-slice (radial integration),
 *      4. arranges these values in a Lambert cylindrical EQUAL-AREA map:
 *            x = longitude (angle around the GUV z-axis, 0-360 deg)
 *            y = height z along the axis      (row 0 = top = highest z)
 *         (Archimedes: a band of height h on a sphere has area 2*pi*R*h, so
 *          with a constant row height every map pixel is the same membrane area;
 *          only the first/last row can be shorter - see rows.csv),
 *      5. interpolates the map vertically (2 um z-step -> ~0.1 um rows, ~square
 *         pixels) and computes   GP = (I1 - I2) / (I1 + I2)   from the
 *         background-subtracted, radially integrated intensities.
 *    No polar caps are excluded. Invalid pixels are NaN.
 *    Channels (fixed order): C1 = 500-580 nm (I1), C2 = 620-750 nm (I2),
 *    C3 = transmitted light (not used here).
 *
 *  INPUT
 *    A GUV_crops folder (asked at start) with 3-channel z-stack TIFFs
 *    "<GUVid>.tif" (names matching *_GUV*.tif), calibrated in um (x/y/z).
 *    GUV id = file name without ".tif"; composition = text before 1st "_".
 *
 *  OUTPUT  (sibling folder "GUV_maps"; created if missing)
 *    <GUVid>_intensity.tif         32-bit stack, slices I1, I2, Sum, I1_inside, I2_inside, AF_index;
 *                                  INTERPOLATED map (this is what macro 3 uses)
 *    <GUVid>_GP.tif                32-bit image, GP of the interpolated map, NaN=invalid
 *    <GUVid>_intensity_native.tif  same, but NOT interpolated (1 row per z-slice used)
 *    <GUVid>_GP_native.tif
 *    <GUVid>_GP_raw.tif, _GP_raw_native.tif   GP WITHOUT the autofluorescence mask
 *    <GUVid>_AFmask.tif, _AFmask_native.tif   8-bit, 255 = autofluorescence-masked pixel
 *    <GUVid>_GP.png                GP map, fixed display range, Fire LUT, colour bar (AF-masked = grey)
 *    <GUVid>_rows.csv              row,z_um,latitude_deg,row_height_um,pixel_area_um2
 *                                  one line per interpolated row (row 0 = top)
 *    <GUVid>_rows_native.csv       row,slice,z_um,latitude_deg,row_height_um: one line per NATIVE row
 *    <GUVid>_QC.png                montage of all slices: detected ring points,
 *                                  fitted circles, sphere-model ring, sampled peaks
 *    maps_log.csv                  one row per GUV (see header written by the macro)
 *    manual_geometry.csv           one row per reviewed GUV: guv_id,has_outer,has_inner,
 *                                  excluded_slices ("5;13" or "none"),decision (accepted/skipped),date
 *    <GUVid>_outer.roi, _inner.roi manual outer limit / inner exclusion shapes (crop pixel
 *                                  coordinates; ImageJ .roi files), only if drawn
 *  TIFF calibration: width = N_ANGLES px; pixel width = 2*pi*R/N_ANGLES um,
 *    pixel height = row height um (interpolated: z-step/k; native: z-step), unit "micron".
 *    The intensity values are  sum over (peak +/- RADIAL_HALF_WIDTH_PX) of
 *    (I - background) * 0.5 px   (i.e. intensity x pixels, so the numbers do not
 *    depend on the sampling step), averaged over +/-ANGLE_BIN neighbouring
 *    angles (mean instead of sum: identical GP, but values keep their scale).
 *
 *  CONVENTIONS
 *    - Angle of column j: theta = j*360/N_ANGLES deg, measured from the +x axis of
 *      the crop towards +y (= clockwise as displayed on screen).
 *    - z of slice s (1-based) = (s-1) * z-step; higher slice number = higher z
 *      (=> row 0 of the map is the highest slice). zc_um in maps_log.csv is
 *      measured in this system (z = 0 at slice 1).
 *    - Pixel coordinates xc_px, yc_px: pixel index coordinates, pixel centre = integer
 *      (ImageJ getPixel convention; the first pixel is at 0,0).
 *    - rows.csv: row = 0-based map row; z_um = centre of the row relative to the GUV
 *      centre (edge rows: centre of the part inside the sphere); latitude_deg =
 *      asin(z/R); row_height_um = row height, clipped to the sphere [-R,R] for the
 *      first/last row; pixel_area_um2 = (2*pi*R/N_ANGLES) * row_height_um.
 *    - Map rows: the interpolated map spans from (highest used slice + z-step/2) down
 *      to (lowest used slice - z-step/2), clipped to the sphere [zc-R, zc+R]; rows
 *      beyond the outermost slice centres take the values of the edge slice.
 *
 *
 *  REVIEW AND MANUAL ADJUSTMENT (interactive run; TEST_MODE = false)
 *    After the automatic geometry detection of every GUV (ring per slice + sphere fit) the macro shows
 *      (a) the QC montage of all slices (enlarged; yellow dots = ring points, red = rejected points,
 *          cyan = fitted circle, magenta = sphere model, label = used / skipped + reason) and
 *      (b) the max projection of the crop with the fitted circle of the largest ring (cyan), the OUTER
 *          search limit (yellow) and the INNER exclusion (red) as overlay,
 *    and asks:  Accept  (unwrap + save)  /  Adjust  /  Skip GUV (no maps; maps_log flag skipped_by_user).
 *    Adjust (repeat until Accept or Skip):
 *      1. draw the OUTER limit on the projection (oval, ellipse, polygon or freehand = any closed area);
 *         its centroid becomes the start centre; on every ray the membrane peak is searched only inside
 *         it (the ray stops where it leaves the shape). No selection = keep the current limit.
 *      2. optionally draw an INNER exclusion shape (enclosed vesicle, debris): samples inside are ignored.
 *         It is a 2D shape applied to ALL slices, so it can hide small cap rings of the GUV - exclude those
 *         slices in step 3 instead. No selection = keep the current inner shape.
 *      3. tick slices to EXCLUDE from ring fit and map (coverslip blob, blurred pole slices ...); optional
 *         reset of the outer limit to automatic / removal of the inner shape.
 *    OUTER LIMIT PRIORITY (outer_source in maps_log.csv):
 *      1 manual_review : shape drawn in the review (GUV_maps/<id>_outer.roi, saved decision)
 *      2 crop_roi      : <GUV_crops>/<id>_outer.roi written by macro 1 (ROI drawn just outside the vesicle,
 *                        crop pixel coordinates). Used EXACTLY as drawn: no dilation, no hull, so draw it
 *                        just outside the membrane and not through it. Its centroid is the start centre.
 *      3 auto          : automatic limit (hull + dilation of the Huang particle) when neither exists
 *                        ("none" if not even a particle was found: rays then run to the crop border).
 *      "Reset outer limit" in the Adjust dialog removes (1) and falls back to (2) or (3).
 *    An outer ROI cannot exclude an enclosed vesicle (only neighbours outside it): use the inner shape
 *    or exclude slices for that.
 *    Automatic default (no manual input): on each ray the OUTERMOST strong local maximum (>=
 *    OUTERMOST_PEAK_FRACTION x ray maximum) inside the automatic limit is the membrane (PEAK_CHOICE =
 *    "outermost", start dialog; "innermost" = nearest strong ring, the old behaviour). Automatic limit =
 *    convex hull of the hole-filled Huang particle of the max projection, dilated by AUTO_LIMIT_DILATE_PX.
 *    If a neighbour touches the GUV the particle (and the limit) may include it: the robust circle fit
 *    and this review step are the safeguards - look at the montage!
 *    Decisions are saved (shapes as .roi, manual_geometry.csv) and re-used on re-runs. Start dialog:
 *    Review "all GUVs" or "only GUVs without a saved decision" (saved ones are reused silently,
 *    including a saved "skipped").
 *    maps_log.csv columns added at the END of the header: manual_outer, manual_inner (0/1),
 *    excluded_slices ("5;13" or "none"), review_decision (accepted / skipped / auto_accepted / not_reviewed), outer_source
 *    (manual_review / crop_roi / auto / none). An older maps_log.csv is upgraded automatically: a copy
 *    maps_log_backup_<yyyymmdd-hhmmss>.csv is written first, old rows get empty values in the new columns.
 *
 *  METHOD DETAILS / DECISIONS (see the commented code for each step)
 *    - Ring detection per slice: rays from the centre, outermost (default) strong local maximum
 *      of the smoothed C1 image (ordered channel ONLY, Gaussian SMOOTH_SIGMA_PX) -> Kasa circle fit
 *      with iterative outlier rejection (8, 5, 3, 3, 3 px) -> refinement passes
 *      with a narrow search window around the fitted circle. A slice is "usable"
 *      when: >= MIN_INLIER_FRACTION of the angles are inliers (<= 3 px from the circle),
 *      the ring is >= MIN_RING_CONTRAST_OUT x brighter than the surroundings and
 *      >= MIN_RING_CONTRAST_IN x brighter than the inside (rejects solid blobs such as
 *      the dye on the coverslip), and its brightness is >= MIN_REL_RING_BRIGHTNESS of the
 *      brightest ring in the stack.
 *    - Sphere fit: r_i^2 + z_i^2 = (R^2 - zc^2) + 2*zc*z_i (linear least squares).
 *      Slices whose measured radius differs by > SPHERE_REJECT_PX from the sphere model
 *      (e.g. blurred slices beyond a pole) are removed from the FIT one at a time
 *      (never below 3 slices). A slice enters the MAP when its ring was detected and
 *      the sphere model predicts a radius >= MIN_MAP_RADIUS_PX there (so a slice
 *      completely outside the sphere cannot be sampled).
 *    - Sampling: for every map slice the smoothed C1 is searched along each ray within
 *      +/- SEARCH_HALF_WIDTH_PX of the ring MEASURED in that slice (per-slice circle: centre
 *      and radius), not of the sphere-model radius (the plan's wording). Reason: in real
 *      stacks the cap slices show rings that are larger than a sphere in z predicts
 *      (axial PSF / refractive-index stretch of z); the sphere model radius would sit
 *      next to the real ring. For slices that follow the sphere both are identical.
 *      The sphere (R, zc) defines which slices lie inside the GUV, the rows' latitude/areas.
 *    - AXIAL_SCALE (default 1 = z-step from the file as-is, as in the plan). The Log prints a
 *      diagnostic for every GUV: ellipsoid fit r^2 = a + b z + c z^2 -> k = sqrt(-c); k = 1
 *      means "sphere in stack units". k clearly below 1 (test GUVs: ~0.67) means z is
 *      stretched; the sphere fit then over-estimates R (and the area) and the cap slices
 *      disagree with the sphere. Setting AXIAL_SCALE to k restores a consistent sphere.
 *    - Initial centre: max projection of the smoothed C1, Huang threshold, nearest big particle
 *      (holes included) to the crop centre; only needs to lie inside the rings.
 *    - z_top_um / z_bottom_um in maps_log.csv are relative to the GUV centre (as rows.csv z_um);
 *      zc_um is in stack coordinates (z = 0 at slice 1).
 *    - Flags in maps_log.csv: OK, poor_fit (mean radius residual > 2 px),
 *      few_slices (< 3 slices in the map), failed_no_rings (nothing written but QC.png
 *      and the log row), combinations are joined with "+".
 *
 *  PARAMETERS  see the block "PARAMETERS" below; the main ones are also in the
 *    start dialog.
 *
 *  TEST_MODE / developer hooks
 *    TEST_MODE = true: no dialogs, no review; the argument (Fiji -batch macro "<arg>") is the
 *    GUV_crops folder; existing outputs are overwritten; saved manual decisions are re-used.
 *    ImageJ-win64.exe -batch 2_map_projection.ijm "C:/x/GUV_crops"
 *    (do not use --headless). Optional hooks, appended with "|" to the folder:
 *      peak=innermost|outermost   outer=x,y,w,h  inner=x,y,w,h   excl=5;13   only=<GUV id>
 *      decision=skip   axial=<f>   uidryrun=1|2   resetouter=1 (simulates "reset outer limit")
 *    outer/inner/excl simulate the "Adjust" step (an oval outer limit, an oval inner exclusion, excluded
 *    slices) through the same code as the interactive step; uidryrun=1 builds all dialogs without showing
 *    them (checks the Dialog.* calls), uidryrun=2 additionally builds and closes the review images.
 *    Example: "C:/x/GUV_crops|outer=20,15,112,112|inner=41.8,50.6,52,52|excl=6;12"
 * ============================================================================
 */

// ============================== PARAMETERS ==================================
var TEST_MODE              = false;   // true = no dialogs (argument = GUV_crops folder)

// ---- map parameters (also in the start dialog) ----
var N_ANGLES               = 360;     // map width = number of angles
var SMOOTH_SIGMA_PX        = 1;       // Gaussian on C1 (geometry image); used for peak finding only
var RADIAL_HALF_WIDTH_PX   = 2;       // integrate I1, I2 over peak +/- this (px) along the ray
var SEARCH_HALF_WIDTH_PX   = 6;       // peak search window around the expected radius (px)
var ANGLE_BIN              = 1;       // average over +/- this many neighbouring angles (0 = off)
var MIN_SUM_INTENSITY      = 0;       // pixels with I1+I2 <= this -> NaN (0: only non-positive -> NaN)
var BG_INNER_UM            = 1.0;     // background annulus: R + BG_INNER_UM ... R + BG_OUTER_UM
var BG_OUTER_UM            = 2.0;
var INTERP_FACTOR          = 0;       // rows per z-step; 0 = auto (row height ~ pixel width)
var GP_DISPLAY_MIN         = -0.6;    // fixed GP display range of the PNG (same for all GUVs)
var GP_DISPLAY_MAX         = 0.6;
var SKIP_EXISTING          = true;    // skip GUVs already listed in maps_log.csv
var AXIAL_SCALE            = 1.0;     // z-step multiplier. 1 = use the z-step stored in the file as-is (plan: no
                                      // axial correction). Only change this if you have measured an axial scale
                                      // error (the Log prints a diagnostic estimate for every GUV).

// ---- ring detection / sphere fit (advanced, only here) ----
var RAY_STEP_PX            = 0.5;     // sampling step along rays (px)
var RING_MIN_RADIUS_PX     = 3;       // rays start here; smaller rings are not accepted
var FIRST_PEAK_FRACTION    = 0.5;     // PEAK_CHOICE "innermost": innermost local max >= this x ray maximum
var RING_REFINE_HALF_WIDTH_PX = 6;    // refinement passes: search fitted radius +/- this
var REJECT_SEQ             = newArray(8, 5, 3, 3, 3);  // circle-fit inlier distance sequence (px)
var MIN_INLIER_FRACTION    = 0.6;     // min fraction of angles that are circle inliers
var MIN_RING_CONTRAST_OUT  = 2.0;     // ring median / median outside the ring
var MIN_RING_CONTRAST_IN   = 1.3;     // ring median / median inside the ring
var DIM_SLICE_FRACTION     = 0.03;    // slices whose max < this x stack max are skipped (no ring)
var MIN_REL_RING_BRIGHTNESS = 0.05;   // ring brightness must be >= this x brightest ring
var SPHERE_REJECT_PX       = 2.5;     // sphere-fit outlier threshold (radius residual, px)
var MIN_MAP_RADIUS_PX      = 2;       // slices with modelled ring radius below this are not sampled
var POOR_FIT_RESIDUAL_PX   = 2.0;     // flag poor_fit above this mean residual (px)
var MIN_SLICES_OK          = 3;       // flag few_slices below this number of map slices
var QC_MIN_TILE_PX         = 220;     // QC montage tiles are scaled to at least this size
var QC_LEGEND_RESERVE_PX   = 90;      // screen height kept free below the review montage for the legend strip
var GP_PNG_SCALE           = 3;       // GP PNG zoom factor
var VERBOSE                = true;    // per-slice table in the Log window

// ---- chloroplast autofluorescence mask (protoplasts; also in the start dialog) ----
var AF_MASK_ON             = true;    // set suspected autofluorescence pixels to NaN in the GP map
var AF_INDEX_THR           = 0.3;     // pixel is AF if  AF_index = f2 - f1 > this  (f = inside signal / membrane signal, see afMask)
var AF_INDEX_LOW           = 0.3;     // hysteresis: the mask grows from AF_INDEX_THR seeds into connected pixels above this
                                      // (= AF_INDEX_THR: no growth; lower values also grew into the noisy cap rows in tests)
var AF_RATIO_ON            = true;    // rule 2: I2/I1 AND I2/(row median) above median + AF_MAD_K * MAD of the pixels that pass rule 1
var AF_MAD_K               = 3.0;     //         (chloroplast lying flat at the PM: additive C2 in the membrane band itself)
var AF_IN_NEAR_UM          = 0.8;     // inside band used for the AF test: from this distance inside the membrane peak ...
var AF_IN_FAR_UM           = 2.0;     // ... to this distance (um)
var AF_DILATE_PX           = 1;       // grow the mask by this many map pixels (chloroplast halo; wraps at 0/360 deg)

// ---- membrane choice, manual review (also in the start dialog where marked) ----
var PEAK_CHOICE            = "outermost"; // start dialog. On every ray take the "outermost" (default) or "innermost"
                                          // strong local maximum inside the search limit (outermost ignores the membrane
                                          // of an enclosed vesicle; innermost = old behaviour)
var REVIEW_MODE            = "all";       // start dialog. "all" = review every GUV; "new" = only GUVs without a saved
                                          // decision in manual_geometry.csv (saved ones are reused silently)
var AUTO_LIMIT_DILATE_PX   = 4;           // automatic outer limit = hole-filled Huang particle dilated by this many px
var OUTERMOST_PEAK_FRACTION = 0.25;      // "outermost": outermost local max >= this x ray maximum (low, so that a bright
                                          // enclosed vesicle does not hide a weaker outer membrane)
var REVIEW_MIN_TILE_PX     = 360;         // review montage: tiles enlarged towards this size ...
var REVIEW_MAX_W           = 1600;        // ... but the montage stays within this size (px)
var REVIEW_MAX_H           = 940;

// ---- developer hooks (set from the argument "folder|key=value|..."; see README) ----
var HK_OUTER = "";  var HK_INNER = "";  var HK_EXCL = "";  var HK_ONLY = "";  var HK_DECISION = "";
var HK_UIDRYRUN = 0;  var HK_RESETOUTER = 0;

// ---- CSV headers ----
var LOG_HEADER = "guv_id,composition,source_tif,xc_px,yc_px,zc_um,R_um,n_slices_used,first_slice,last_slice," +
	"z_top_um,z_bottom_um,lat_top_deg,lat_bottom_deg,surface_fraction_covered,mean_fit_residual_px," +
	"bg_I1_mean,bg_I2_mean,flag,manual_outer,manual_inner,excluded_slices,review_decision,outer_source,af_masked_fraction";
var MAN_HEADER = "guv_id,has_outer,has_inner,excluded_slices,decision,date";

// ============================== GLOBAL STATE ================================
// (functions in the macro language only see "var" globals)
var gW = 0;  var gH = 0;              // crop size (px)
var gSm = 0;                          // image ID: smoothed C1 stack (geometry: rings, peaks, QC)
var cosA = newArray(1);  var sinA = newArray(1);
var ptx = newArray(1);  var pty = newArray(1);  var pvv = newArray(1);  var pvd = newArray(1);
var inl = newArray(1);  var rayV = newArray(1);
var kcx = 0;  var kcy = 0;  var kr = 0;  var kN = 0;          // result of the circle fit
var dOK = 0;  var dCx = 0;  var dCy = 0;  var dR = 0;  var dN = 0;   // result of detectSlice()
var dPeak = 0;  var dCout = NaN;  var dCin = NaN;  var dReason = "";
// per-slice records
var sOK = newArray(1);  var sCx = newArray(1);  var sCy = newArray(1);  var sR = newArray(1);
var sPeak = newArray(1);  var sNin = newArray(1);  var sReason = newArray(1);
var sFit = newArray(1);  var sMap = newArray(1);  var sRexp = newArray(1);
var qcX = newArray(1);  var qcY = newArray(1);  var qcF = newArray(1);   // ray points of the final pass
var mpX = newArray(1);  var mpY = newArray(1);                         // sampled map peaks
var peakT = newArray(1);
var qa = 0;  var qb = 0;  var qc = 0;                                   // result of quadFit()
// per-GUV state: crop geometry, masks (1 = inside), manual decisions, geometry results
var gNZ = 0;  var gPxW = 0;  var gZstep = 0;  var gX0 = 0;  var gY0 = 0;
var gAuto = newArray(1);  var gAutoOn = 0;  var gAutoCx = 0;  var gAutoCy = 0;      // automatic outer limit
var gManOuter = newArray(1);  var gManOuterOn = 0;                                  // user-drawn outer shape
var gCrop = newArray(1);  var gCropOn = 0;  var gOuterSrc = "auto";                // outer ROI drawn in macro 1 (<id>_outer.roi next to the crop)
var gManInner = newArray(1);  var gManInnerOn = 0;                                  // user-drawn inner shape
var gLim = newArray(1);  var gLimOn = 0;                                            // effective outer limit
var gExc = newArray(1);  var gExcOn = 0;                                            // effective inner exclusion
var gExclS = newArray(1);                                                           // excluded slices (1-based)
var gHaveFit = 0;  var gFailMsg = "";  var gXc = 0;  var gYc = 0;  var gRpx = 0;  var gZc = 0;
var gRevQC = 0;  var gRevPrj = 0;                                                  // review images
var gMeanRes = 0;  var gNres = 0;  var gNM = 0;  var gFlag = "";  var gRMaxRing = 0;  var gMapSl = newArray(1);
var gAF = newArray(1);  var gAFi = newArray(1);  var gMemLen = 1;  var gAFfrac = NaN;  var gAFn = 0;                           // autofluorescence mask of the last map written

// ================================= MAIN =====================================
requires("1.53k");
setBatchMode(true);
run("Close All");
print("\\Clear");

// ---- 1. input folder (and developer hooks) ---------------------------------
// Argument (optional):  <GUV_crops folder>[|key=value|key=value ...]   (see "TEST_MODE / hooks" in the README)
sep = File.separator;
inDir = "";
argText = getArgument();
if (argText != "") {
	argParts = split(argText, "|");
	inDir = argParts[0];
	for (i = 1; i < argParts.length; i++) parseHook(argParts[i]);
}
if (inDir == "") inDir = getDirectory("Choose the GUV_crops folder (output of macro 1)");
inDir = replace(inDir, "\\", "/");
if (!endsWith(inDir, "/")) inDir = inDir + "/";
if (!File.isDirectory(inDir)) exit("Input folder not found:\n" + inDir);
parentDir = File.getParent(substring(inDir, 0, lengthOf(inDir) - 1));
outDir = parentDir + "/GUV_maps/";
if (!File.isDirectory(outDir)) File.makeDirectory(outDir);

// ---- 2. start dialog -------------------------------------------------------
if (HK_UIDRYRUN >= 1) dryRunDialogs(inDir, outDir);      // developer hook: builds every dialog without showing it
if (!TEST_MODE) {
	buildStartDialog(inDir, outDir);
	Dialog.show();
	readStartDialog();
} else {
	SKIP_EXISTING = false;     // test runs always recompute
}
if (N_ANGLES < 12) exit("N_ANGLES must be >= 12");

// ---- 3. precomputed ray directions ------------------------------------------
cosA = newArray(N_ANGLES);  sinA = newArray(N_ANGLES);
for (j = 0; j < N_ANGLES; j++) {
	cosA[j] = Math.cos(2 * PI * j / N_ANGLES);
	sinA[j] = Math.sin(2 * PI * j / N_ANGLES);
}
ptx = newArray(N_ANGLES);  pty = newArray(N_ANGLES);  pvv = newArray(N_ANGLES);
pvd = newArray(N_ANGLES);  inl = newArray(N_ANGLES);  peakT = newArray(N_ANGLES);

// ---- 4. list the GUV crops -------------------------------------------------
list = getFileList(inDir);
files = newArray(0);
for (i = 0; i < list.length; i++) {
	nm = list[i];
	low = toLowerCase(nm);
	if ((endsWith(low, ".tif") || endsWith(low, ".tiff")) && indexOf(nm, "_GUV") > 0)
		files = Array.concat(files, nm);
}
if (files.length == 0) exit("No *_GUV*.tif files found in\n" + inDir);
Array.sort(files);

logPath = outDir + "maps_log.csv";
upgradeLogHeader(logPath, outDir);
doneIDs = newArray(0);
if (File.exists(logPath)) {
	lt = split(File.openAsString(logPath), "\n\r");
	for (i = 1; i < lt.length; i++) {
		p = indexOf(lt[i], ",");
		if (p > 0) doneIDs = Array.concat(doneIDs, substring(lt[i], 0, p));
	}
}

// ---- 5. process every GUV ---------------------------------------------------
print("Macro 2: " + files.length + " crop(s) in " + inDir + "   (peak choice: " + PEAK_CHOICE + ")");
nDone = 0;  nSkipped = 0;  nFailed = 0;  nUser = 0;
for (f = 0; f < files.length; f++) {
	id = substring(files[f], 0, lastIndexOf(files[f], "."));
	skip = false;
	if (SKIP_EXISTING) {
		for (q = 0; q < doneIDs.length; q++) if (doneIDs[q] == id) skip = true;
	}
	if (skip) {
		print("[" + (f + 1) + "/" + files.length + "] " + id + ": already in maps_log.csv, skipped");
		nSkipped++;
	} else {
		print("[" + (f + 1) + "/" + files.length + "] " + id);
		status = processGUV(inDir, outDir, files[f], logPath);
		if (startsWith(status, "OK") || startsWith(status, "poor") || startsWith(status, "few")) nDone++;
		else if (status == "skipped_by_user") nUser++;
		else nFailed++;
	}
	run("Close All");
	if (isOpen("Results")) { selectWindow("Results"); run("Close"); }
}
print("Macro 2 finished: " + nDone + " mapped, " + nUser + " skipped by user, " + nFailed + " failed, " + nSkipped +
	" already done.");
print("Output folder: " + outDir);

// ============================================================================
//  parseHook: developer hooks passed as "key=value" after the folder in the argument.
//    peak=outermost|innermost        PEAK_CHOICE
//    outer=x,y,w,h  inner=x,y,w,h    TEST_MODE: simulated manual OUTER / INNER oval (crop pixels)
//    excl=5;13                       TEST_MODE: simulated excluded slices
//    only=<GUV id>                   TEST_MODE: apply the simulated adjust only to this GUV
//    decision=skip                   TEST_MODE: simulate "Skip GUV"
//    axial=<f>                       AXIAL_SCALE
//    review=all|new|off              REVIEW_MODE (off = automatic: no review, nothing saved to manual_geometry.csv)
//    uidryrun=1                      build all dialogs (without showing them) to test the Dialog.* calls
// ============================================================================
function parseHook(kv) {
	p = indexOf(kv, "=");
	if (p > 0) {
		k = substring(kv, 0, p);
		v = substring(kv, p + 1);
		if (k == "peak") PEAK_CHOICE = v;
		else if (k == "outer") HK_OUTER = v;
		else if (k == "inner") HK_INNER = v;
		else if (k == "excl") HK_EXCL = v;
		else if (k == "only") HK_ONLY = v;
		else if (k == "decision") HK_DECISION = v;
		else if (k == "axial") AXIAL_SCALE = parseFloat(v);
		else if (k == "review") REVIEW_MODE = v;
		else if (k == "uidryrun") HK_UIDRYRUN = parseFloat(v);
		else if (k == "resetouter") HK_RESETOUTER = parseFloat(v);
		else print("unknown hook: " + kv);
	}
}

// ============================================================================
//  Dialog builders. (Dialog.create + add* only; shown/read elsewhere. They are separate functions so that
//  the developer hook uidryrun=1 can execute exactly the same add* calls without user interaction.)
// ============================================================================
function buildStartDialog(inDir, outDir) {
	Dialog.create("Macro 2: surface map + GP");
	Dialog.addMessage("Input : " + inDir + "\nOutput: " + outDir);
	Dialog.addNumber("N_ANGLES (map width)", N_ANGLES, 0, 5, "");
	Dialog.addNumber("SMOOTH_SIGMA_PX (peak finding)", SMOOTH_SIGMA_PX, 1, 5, "px");
	Dialog.addNumber("RADIAL_HALF_WIDTH_PX (integration)", RADIAL_HALF_WIDTH_PX, 1, 5, "px");
	Dialog.addNumber("SEARCH_HALF_WIDTH_PX (peak search)", SEARCH_HALF_WIDTH_PX, 1, 5, "px");
	Dialog.addNumber("ANGLE_BIN (+/- neighbouring angles, 0 = off)", ANGLE_BIN, 0, 5, "");
	Dialog.addNumber("MIN_SUM_INTENSITY (I1+I2 below -> NaN)", MIN_SUM_INTENSITY, 1, 8, "");
	Dialog.addNumber("BG_INNER_UM (background annulus from R+)", BG_INNER_UM, 2, 5, "um");
	Dialog.addNumber("BG_OUTER_UM (background annulus to R+)", BG_OUTER_UM, 2, 5, "um");
	Dialog.addNumber("INTERP_FACTOR (rows per z-step, 0 = auto)", INTERP_FACTOR, 0, 5, "");
	Dialog.addNumber("GP_DISPLAY_MIN (PNG)", GP_DISPLAY_MIN, 2, 5, "");
	Dialog.addNumber("GP_DISPLAY_MAX (PNG)", GP_DISPLAY_MAX, 2, 5, "");
	Dialog.addNumber("AXIAL_SCALE (z-step multiplier; 1 = as stored in file)", AXIAL_SCALE, 3, 6, "");
	Dialog.addChoice("PEAK_CHOICE (membrane peak on each ray)", newArray("outermost", "innermost"), PEAK_CHOICE);
	Dialog.addCheckbox("Mask chloroplast autofluorescence in the GP map (AF_MASK_ON)", AF_MASK_ON);
	Dialog.addNumber("AF_INDEX_THR (C2 inside - C1 inside, relative to membrane)", AF_INDEX_THR, 2, 5, "");
	Dialog.addNumber("AF_INDEX_LOW (hysteresis: grow mask above)", AF_INDEX_LOW, 2, 5, "");
	Dialog.addCheckbox("AF rule 2: I2/I1 and I2 outliers (median + k*MAD of rule-1-clean pixels)", AF_RATIO_ON);
	Dialog.addNumber("AF_MAD_K (rule 2)", AF_MAD_K, 1, 5, "");
	Dialog.addNumber("AF_IN_NEAR_UM (inside band from)", AF_IN_NEAR_UM, 2, 5, "um");
	Dialog.addNumber("AF_IN_FAR_UM (inside band to)", AF_IN_FAR_UM, 2, 5, "um");
	Dialog.addNumber("AF_DILATE_PX (grow AF mask)", AF_DILATE_PX, 0, 5, "map px");
	revItems = newArray("all GUVs", "only GUVs without a saved decision (reuse saved ones silently)",
		"none - AUTOMATIC: accept every map without any check");
	revDefault = revItems[0];
	if (REVIEW_MODE == "new") revDefault = revItems[1];
	if (REVIEW_MODE == "off") revDefault = revItems[2];
	Dialog.addChoice("Review (accept / adjust / skip each GUV)", revItems, revDefault);
	Dialog.addCheckbox("Skip GUVs already listed in maps_log.csv (else: overwrite them)", SKIP_EXISTING);
}

function readStartDialog() {
	N_ANGLES = round(Dialog.getNumber());
	SMOOTH_SIGMA_PX = Dialog.getNumber();
	RADIAL_HALF_WIDTH_PX = Dialog.getNumber();
	SEARCH_HALF_WIDTH_PX = Dialog.getNumber();
	ANGLE_BIN = round(Dialog.getNumber());
	MIN_SUM_INTENSITY = Dialog.getNumber();
	BG_INNER_UM = Dialog.getNumber();
	BG_OUTER_UM = Dialog.getNumber();
	INTERP_FACTOR = round(Dialog.getNumber());
	GP_DISPLAY_MIN = Dialog.getNumber();
	GP_DISPLAY_MAX = Dialog.getNumber();
	AXIAL_SCALE = Dialog.getNumber();
	PEAK_CHOICE = Dialog.getChoice();
	AF_MASK_ON = Dialog.getCheckbox();
	AF_INDEX_THR = Dialog.getNumber();
	AF_INDEX_LOW = Dialog.getNumber();
	AF_RATIO_ON = Dialog.getCheckbox();
	AF_MAD_K = Dialog.getNumber();
	AF_IN_NEAR_UM = Dialog.getNumber();
	AF_IN_FAR_UM = Dialog.getNumber();
	AF_DILATE_PX = round(Dialog.getNumber());
	revSel = Dialog.getChoice();
	REVIEW_MODE = "all";
	if (startsWith(revSel, "only")) REVIEW_MODE = "new";
	if (startsWith(revSel, "none")) REVIEW_MODE = "off";
	SKIP_EXISTING = Dialog.getCheckbox();
}

// review dialog: Accept / Adjust / Skip (radio buttons)
function buildReviewDialog(guvID, rnd, msg) {
	Dialog.create("Review " + guvID + "  (round " + rnd + ")");
	Dialog.addMessage(msg);
	Dialog.addRadioButtonGroup("Decision", newArray("Accept", "Adjust", "Skip GUV"), 1, 3, "Accept");
}

// adjust dialog, step 3: reset buttons + one checkbox per slice (checked = EXCLUDE this slice from fit and map)
function buildAdjustDialog(guvID, nZ, hasManOuter, hasManInner) {
	Dialog.create("Adjust " + guvID + ": exclude slices");
	Dialog.addMessage("Tick the slices to EXCLUDE from ring fit and map (e.g. coverslip blob, blurred pole slices,\n" +
		"slices where an enclosed vesicle's ring cannot be separated).\n" +
		"Note: an INNER exclusion shape is 2D and applies to ALL slices; if it hides small cap rings,\n" +
		"exclude those slices here instead.");
	if (hasManOuter == 1) Dialog.addCheckbox("Reset the OUTER limit to the next priority: ROI from macro 1 if present, else automatic (discard the shape drawn here)", false);
	if (hasManInner == 1) Dialog.addCheckbox("Remove the INNER exclusion shape", false);
	cols = Math.min(nZ, 5);
	rowsN = Math.ceil(nZ / cols);
	labels = newArray(rowsN * cols);
	defs = newArray(rowsN * cols);
	for (i = 0; i < rowsN * cols; i++) {
		labels[i] = "n/a";
		defs[i] = false;
		if (i < nZ) { labels[i] = "slice " + (i + 1);  defs[i] = (gExclS[i + 1] == 1); }
	}
	Dialog.addCheckboxGroup(rowsN, cols, labels, defs);
}

// developer hook: execute the Dialog.* construction code of every dialog (never shown)
function dryRunDialogs(inDir, outDir) {
	gExclS = newArray(15);
	buildStartDialog(inDir, outDir);
	buildReviewDialog("test_GUV", 1, "message\nline 2");
	buildAdjustDialog("test_GUV", 14, 1, 1);
	buildAdjustDialog("test_GUV", 3, 0, 0);
	print("uidryrun: all dialogs built without error");
}

// ============================================================================
//  processGUV: complete pipeline for one crop. Returns the flag string.
//    1 open + calibrate     2 automatic outer limit + centre     3 ring detection per slice + sphere fit
//    (geometry, repeated after each manual "Adjust")     [review: Accept / Adjust / Skip]
//    4 background, sampling, native map, interpolated map, files, QC, log
// ============================================================================
function processGUV(inDir, outDir, fname, logPath) {
	tStart = getTime();
	guvID = substring(fname, 0, lastIndexOf(fname, "."));
	comp = guvID;
	us = indexOf(guvID, "_");
	if (us > 0) comp = substring(guvID, 0, us);

	// ---- Step 1: open the crop, read calibration, split channels -------------
	open(inDir + fname);
	rawID = getImageID();
	getDimensions(W, H, nC, nZ, nT);
	if (nC < 2 || nZ < 3) {
		print("  skipped: needs >= 2 channels and >= 3 z-slices (found C=" + nC + ", Z=" + nZ + ")");
		return "bad_input";
	}
	getVoxelSize(pxW, pxH, zstep, unit);
	if (pxW <= 0 || zstep <= 0 || unit == "pixels" || unit == "pixel") {
		print("  skipped: image is not calibrated (px=" + pxW + ", z=" + zstep + ", unit=" + unit + ")");
		return "bad_input";
	}
	zstep = zstep * AXIAL_SCALE;      // AXIAL_SCALE = 1: voxel depth of the file is used as-is (plan)
	gW = W;  gH = H;  gNZ = nZ;  gPxW = pxW;  gZstep = zstep;
	rayV = newArray(4 * (W + H) + 20);

	// C1 / C2 as separate 32-bit z-stacks
	selectImage(rawID);
	run("Duplicate...", "title=C1 duplicate channels=1");
	c1ID = getImageID();  run("32-bit");
	selectImage(rawID);
	run("Duplicate...", "title=C2 duplicate channels=2");
	c2ID = getImageID();  run("32-bit");
	// Geometry image = C1 ONLY (ordered channel, 500-580 nm), Gaussian-smoothed copy for peak finding.
	// (Protoplasts: C2 carries the chloroplast autofluorescence, which would pull rings / peaks / the
	//  automatic outer limit onto the chloroplasts. C2 is only integrated at the C1-defined membrane position.)
	selectImage(c1ID);
	run("Duplicate...", "title=C1Smooth duplicate");
	gSm = getImageID();
	run("Grays");                      // neutral LUT (the channel LUTs would tint the QC montage)
	run("Gaussian Blur...", "sigma=" + d2s(SMOOTH_SIGMA_PX, 3) + " stack");
	// remove calibration of the working images: all coordinates below are in pixels
	selectImage(gSm);  run("Set Scale...", "distance=0 known=0 unit=pixel");
	selectImage(c1ID); run("Set Scale...", "distance=0 known=0 unit=pixel");
	selectImage(c2ID); run("Set Scale...", "distance=0 known=0 unit=pixel");

	// masks and manual state of this GUV
	nPix = W * H;
	gAuto = newArray(nPix);  gManOuter = newArray(nPix);  gManInner = newArray(nPix);  gCrop = newArray(nPix);
	gLim = newArray(nPix);  gExc = newArray(nPix);
	gAutoOn = 0;  gManOuterOn = 0;  gManInnerOn = 0;  gLimOn = 0;  gExcOn = 0;  gCropOn = 0;
	gExclS = newArray(nZ + 1);

	// ---- Step 2: automatic outer limit + initial centre ------------------------
	autoLimit();

	// ---- outer ROI drawn in macro 1 (<id>_outer.roi next to the crop): used EXACTLY as drawn (no hull, no dilation) ----
	cropRoiPath = inDir + guvID + "_outer.roi";
	if (File.exists(cropRoiPath)) {
		if (maskFromRoiFile(cropRoiPath, gCrop) == 1) { gCropOn = 1;  print("  outer ROI from macro 1 found: " + cropRoiPath); }
		else print("  WARNING: outer ROI from macro 1 is not a usable area selection, ignored: " + cropRoiPath);
	}

	// ---- saved manual decision of an earlier run (shapes, excluded slices) ----------
	savedDecision = loadSavedGeometry(guvID, outDir);
	needReview = 1;
	if (TEST_MODE) needReview = 0;
	if (REVIEW_MODE == "new" && savedDecision != "") needReview = 0;
	autoMode = 0;
	if (REVIEW_MODE == "off") { needReview = 0;  autoMode = 1; }   // automatic mode: no dialogs, nothing is written to manual_geometry.csv
	if (savedDecision != "") print("  saved manual decision: " + savedDecision + ", excluded slices: " + exclPrint());
	applyLimits();

	// ---- Steps 3-4 + review loop -------------------------------------------------
	decision = "accept";
	rnd = 0;
	adjusted = 0;
	geoOK = 0;
	loopOn = 1;
	while (loopOn == 1) {
		rnd++;
		geoOK = detectGeometry();
		if (TEST_MODE && HK_UIDRYRUN == 2 && rnd == 1) {
			// developer hook: run the review display code (images, overlays, zoom, dialog construction) without the dialog
			reviewShow(guvID, rnd, geoOK);
			selectImage(gRevPrj);                          // save what the user would see (overlay burnt in)
			run("Flatten");
			run("Scale...", "x=4 y=4 interpolation=None create");
			saveAs("PNG", outDir + guvID + "_dryrun_projection.png");
			close();  close();
			selectImage(gRevQC);
			saveAs("PNG", outDir + guvID + "_dryrun_montage.png");
			rename("Review: slices");
			reviewClose();
			print("  uidryrun: review display built and closed");
		}
		if (TEST_MODE) decision = testDecision(rnd, guvID, savedDecision);
		else if (needReview == 1) decision = reviewGeometry(guvID, rnd, geoOK);
		else {
			decision = "accept";
			if (savedDecision == "skipped") decision = "skip";
		}
		if (decision == "adjust") {
			adjusted = 1;
			adjustGeometry(guvID, outDir);
			applyLimits();
		} else loopOn = 0;
	}
	manualAny = 0;
	if (gManOuterOn == 1 || gManInnerOn == 1 || exclCount() > 0 || adjusted == 1) manualAny = 1;
	decStr = "not_reviewed";
	if (!TEST_MODE || manualAny == 1) decStr = "accepted";
	if (autoMode == 1) decStr = "auto_accepted";
	if (decision == "skip") decStr = "skipped";
	if (autoMode == 0 && (!TEST_MODE || manualAny == 1 || decision == "skip")) persistManual(guvID, outDir, decStr);
	extra = "," + gManOuterOn + "," + gManInnerOn + "," + exclPrint() + "," + decStr + "," + gOuterSrc;

	if (decision == "skip") {
		print("  GUV skipped by user");
		makeQC(guvID, outDir, nZ, W, H, gHaveFit, gXc, gYc, gRpx, 0);
		row = guvID + "," + comp + "," + fname + ",,,,,0,,,,,,,,,,,skipped_by_user" + extra + ",";
		upsertCsvRow(logPath, LOG_HEADER, guvID, row);
		return "skipped_by_user";
	}
	if (geoOK == 0) {
		print("  FAILED: " + gFailMsg);
		makeQC(guvID, outDir, nZ, W, H, gHaveFit, gXc, gYc, gRpx, 0);
		row = guvID + "," + comp + "," + fname + ",,,,,0,,,,,,,,,,,failed_no_rings" + extra + ",";
		upsertCsvRow(logPath, LOG_HEADER, guvID, row);
		return "failed_no_rings";
	}
	// geometry accepted: take the results over
	xc = gXc;  yc = gYc;  Rpx = gRpx;  zc = gZc;  meanRes = gMeanRes;  nres = gNres;  nM = gNM;  flag = gFlag;
	mapSl = gMapSl;  rMaxRing = gRMaxRing;
	Rum = Rpx * pxW;
	zcUm = zc * pxW;                       // z of the centre, z = 0 at slice 1
	firstSlice = mapSl[nM - 1];            // lowest slice number in the map
	lastSlice = mapSl[0];                  // highest slice number in the map

	// ---- Step 5: background per slice and channel ---------------------------------
	// median of the pixels in the annulus R+BG_INNER_UM ... R+BG_OUTER_UM around (xc,yc), inside the crop.
	// (the annulus starts outside the sphere radius AND outside the largest measured ring)
	rin = Math.max(Rpx, rMaxRing) + BG_INNER_UM / pxW;
	rout = Math.max(Rpx, rMaxRing) + BG_OUTER_UM / pxW;
	bg1 = newArray(nZ + 1);  bg2 = newArray(nZ + 1);
	tA = newArray(W * H);  tB = newArray(W * H);
	bgSum1 = 0;  bgSum2 = 0;
	xa = Math.max(0, Math.floor(xc - rout));  xb = Math.min(W - 1, Math.ceil(xc + rout));
	ya = Math.max(0, Math.floor(yc - rout));  yb = Math.min(H - 1, Math.ceil(yc + rout));
	for (m = 0; m < nM; m++) {
		s = mapSl[m];
		na = 0;
		selectImage(c1ID);  setSlice(s);
		for (y = ya; y <= yb; y++) for (x = xa; x <= xb; x++) {
			d2 = (x - xc) * (x - xc) + (y - yc) * (y - yc);
			if (d2 >= rin * rin && d2 <= rout * rout) { tA[na] = getPixel(x, y);  na++; }
		}
		nb = 0;
		selectImage(c2ID);  setSlice(s);
		for (y = ya; y <= yb; y++) for (x = xa; x <= xb; x++) {
			d2 = (x - xc) * (x - xc) + (y - yc) * (y - yc);
			if (d2 >= rin * rin && d2 <= rout * rout) { tB[nb] = getPixel(x, y);  nb++; }
		}
		bg1[s] = 0;  bg2[s] = 0;
		if (na > 20) { bg1[s] = medianOf(tA, na);  bg2[s] = medianOf(tB, nb); }
		bgSum1 += bg1[s];  bgSum2 += bg2[s];
	}
	bgMean1 = bgSum1 / nM;  bgMean2 = bgSum2 / nM;

	// ---- Step 6: native map: one row per slice, one column per angle ----------------
	// For every slice: expected ring = the ring MEASURED in that slice (centre + radius of the slice circle fit;
	// real stacks deviate from a perfect sphere in z, so the sphere model radius would miss the ring in cap slices),
	// peak of the smoothed C1 within +/- SEARCH_HALF_WIDTH_PX (only inside the outer limit and outside the inner
	// exclusion shape), then integrate background-subtracted C1 and C2 over peak +/- RADIAL_HALF_WIDTH_PX.
	I1n = newArray(nM * N_ANGLES);  I2n = newArray(nM * N_ANGLES);
	J1n = newArray(nM * N_ANGLES);  J2n = newArray(nM * N_ANGLES);   // mean C1 / C2 just INSIDE the membrane (AF mask)
	rowTmp1 = newArray(N_ANGLES);  rowTmp2 = newArray(N_ANGLES);
	nSamp = round(2 * RADIAL_HALF_WIDTH_PX / RAY_STEP_PX) + 1;
	gMemLen = nSamp * RAY_STEP_PX;                     // integrated I / gMemLen = mean membrane intensity per px
	maskOn = 0;
	if (gLimOn == 1 || gExcOn == 1) maskOn = 1;
	for (m = 0; m < nM; m++) {
		s = mapSl[m];
		// A: peak positions (smoothed C1)
		selectImage(gSm);  setSlice(s);
		cxs = sCx[s];  cys = sCy[s];
		lo = Math.max(0, sR[s] - SEARCH_HALF_WIDTH_PX);
		hi = sR[s] + SEARCH_HALF_WIDTH_PX;
		for (j = 0; j < N_ANGLES; j++) {
			tm = rayLimit(cxs, cys, cosA[j], sinA[j]);
			t1 = Math.min(hi, tm);
			peakT[j] = NaN;
			if (t1 >= lo) {
				best = -1e30;
				nsr = Math.floor((t1 - lo) / RAY_STEP_PX) + 1;
				for (q = 0; q < nsr; q++) {
					t = lo + q * RAY_STEP_PX;
					px_ = cxs + t * cosA[j];  py_ = cys + t * sinA[j];
					allowed = 1;
					if (maskOn == 1) {
						idx = Math.round(py_) * W + Math.round(px_);
						if (gLimOn == 1) { if (gLim[idx] == 0) allowed = 0; }
						if (gExcOn == 1) { if (gExc[idx] == 1) allowed = 0; }
					}
					if (allowed == 1) {
						v = getPixel(px_, py_);
						if (v > best) { best = v;  peakT[j] = t; }
					}
				}
			}
			if (!isNaN(peakT[j])) {
				mpX[s * N_ANGLES + j] = cxs + peakT[j] * cosA[j];
				mpY[s * N_ANGLES + j] = cys + peakT[j] * sinA[j];
			}
		}
		// B / C: radial integration of C1 and C2, background subtracted
		integrateRing(c1ID, s, cxs, cys, nSamp, bg1[s], rowTmp1);
		integrateRing(c2ID, s, cxs, cys, nSamp, bg2[s], rowTmp2);
		for (j = 0; j < N_ANGLES; j++) { I1n[m * N_ANGLES + j] = rowTmp1[j];  I2n[m * N_ANGLES + j] = rowTmp2[j]; }
		// D: mean C1 and C2 in the band AF_IN_NEAR_UM .. AF_IN_FAR_UM INSIDE the membrane peak (chloroplast test)
		insideMean(c1ID, s, cxs, cys, bg1[s], pxW, rowTmp1);
		insideMean(c2ID, s, cxs, cys, bg2[s], pxW, rowTmp2);
		for (j = 0; j < N_ANGLES; j++) { J1n[m * N_ANGLES + j] = rowTmp1[j];  J2n[m * N_ANGLES + j] = rowTmp2[j]; }
	}
	// ANGLE_BIN: mean over +/- ANGLE_BIN neighbouring angles (wraps at 0/360 deg), valid values only
	if (ANGLE_BIN > 0) {
		for (m = 0; m < nM; m++) {
			for (j = 0; j < N_ANGLES; j++) { rowTmp1[j] = I1n[m * N_ANGLES + j];  rowTmp2[j] = I2n[m * N_ANGLES + j]; }
			for (j = 0; j < N_ANGLES; j++) {
				a1 = 0;  a2 = 0;  cn = 0;
				for (q = -ANGLE_BIN; q <= ANGLE_BIN; q++) {
					jj = (j + q + N_ANGLES) % N_ANGLES;
					if (!isNaN(rowTmp1[jj]) && !isNaN(rowTmp2[jj])) { a1 += rowTmp1[jj];  a2 += rowTmp2[jj];  cn++; }
				}
				if (cn > 0) { I1n[m * N_ANGLES + j] = a1 / cn;  I2n[m * N_ANGLES + j] = a2 / cn; }
				else { I1n[m * N_ANGLES + j] = NaN;  I2n[m * N_ANGLES + j] = NaN; }
			}
		}
		angleBinArray(J1n, nM);
		angleBinArray(J2n, nM);
	}

	// ---- Step 7: interpolated map ------------------------------------------------------
	pw = 2 * PI * Rum / N_ANGLES;                       // pixel width (um)
	zN = newArray(nM);                                  // z (um, absolute) of the native rows, descending
	for (m = 0; m < nM; m++) zN[m] = (mapSl[m] - 1) * zstep;
	kfac = INTERP_FACTOR;
	if (kfac < 1) kfac = Math.max(1, round(zstep / pw));
	zTopNom = zN[0] + zstep / 2;                        // nominal extent: outermost slice +/- half a z-step
	zBotNom = zN[nM - 1] - zstep / 2;
	nNom = round((zTopNom - zBotNom) / (zstep / kfac));
	rh = (zTopNom - zBotNom) / nNom;                    // row height (um)
	zcAbs = zcUm;  zSphTop = zcAbs + Rum;  zSphBot = zcAbs - Rum;
	// row geometry (clipped to the sphere); drop rows entirely outside the sphere
	rFirst = -1;  rLast = -1;
	chNom = newArray(nNom);  zCen = newArray(nNom);
	for (r = 0; r < nNom; r++) {
		et = zTopNom - r * rh;  eb = et - rh;
		ct = Math.min(et, zSphTop);  cb = Math.max(eb, zSphBot);
		chNom[r] = Math.max(0, ct - cb);
		zCen[r] = 0.5 * (ct + cb) - zcAbs;
		if (chNom[r] > 1e-9) { if (rFirst < 0) rFirst = r;  rLast = r; }
	}
	nRows = rLast - rFirst + 1;
	if (nRows < 1) {
		print("  FAILED: empty map");
		makeQC(guvID, outDir, nZ, W, H, 1, xc, yc, Rpx, 0);
		row = guvID + "," + comp + "," + fname + ",,,,,0,,,,,,,,,,,failed_no_rings" + extra + ",";
		upsertCsvRow(logPath, LOG_HEADER, guvID, row);
		return "failed_no_rings";
	}
	I1i = newArray(nRows * N_ANGLES);  I2i = newArray(nRows * N_ANGLES);
	J1i = newArray(nRows * N_ANGLES);  J2i = newArray(nRows * N_ANGLES);
	zRow = newArray(nRows);  chRow = newArray(nRows);
	for (r = 0; r < nRows; r++) {
		rr = r + rFirst;
		zRow[r] = zCen[rr];  chRow[r] = chNom[rr];
		zq = zTopNom - (rr + 0.5) * rh;                 // row centre (absolute z), used for interpolation
		// bracket in the native rows (z descending); outside -> edge slice
		m0 = 0;  m1 = 0;  fr = 0;
		if (zq >= zN[0]) { m0 = 0;  m1 = 0; }
		else if (zq <= zN[nM - 1]) { m0 = nM - 1;  m1 = nM - 1; }
		else {
			m0 = 0;
			while (!(zN[m0] >= zq && zq > zN[m0 + 1])) m0++;
			m1 = m0 + 1;
			fr = (zN[m0] - zq) / (zN[m0] - zN[m1]);
		}
		for (j = 0; j < N_ANGLES; j++) {
			if (m0 == m1) {
				I1i[r * N_ANGLES + j] = I1n[m0 * N_ANGLES + j];
				I2i[r * N_ANGLES + j] = I2n[m0 * N_ANGLES + j];
				J1i[r * N_ANGLES + j] = J1n[m0 * N_ANGLES + j];
				J2i[r * N_ANGLES + j] = J2n[m0 * N_ANGLES + j];
			} else {
				I1i[r * N_ANGLES + j] = (1 - fr) * I1n[m0 * N_ANGLES + j] + fr * I1n[m1 * N_ANGLES + j];
				I2i[r * N_ANGLES + j] = (1 - fr) * I2n[m0 * N_ANGLES + j] + fr * I2n[m1 * N_ANGLES + j];
				J1i[r * N_ANGLES + j] = (1 - fr) * J1n[m0 * N_ANGLES + j] + fr * J1n[m1 * N_ANGLES + j];
				J2i[r * N_ANGLES + j] = (1 - fr) * J2n[m0 * N_ANGLES + j] + fr * J2n[m1 * N_ANGLES + j];
			}
		}
	}
	// extent of the map relative to the GUV centre (clipped to the sphere)
	zTopRel = Math.min(zTopNom, zSphTop) - zcAbs;
	zBotRel = Math.max(zBotNom, zSphBot) - zcAbs;
	latTop = Math.asin(Math.min(1, zTopRel / Rum)) * 180 / PI;
	latBot = Math.asin(Math.max(-1, zBotRel / Rum)) * 180 / PI;
	covered = (zTopRel - zBotRel) / (2 * Rum);
	areaSum = 0;
	for (r = 0; r < nRows; r++) areaSum += N_ANGLES * pw * chRow[r];   // total membrane area covered by the map

	// ---- Step 8: write the images ---------------------------------------------------------
	writeMapImages(outDir, guvID, "_native", I1n, I2n, J1n, J2n, nM, pw, zstep, 1);
	gpStats = writeMapImages(outDir, guvID, "", I1i, I2i, J1i, J2i, nRows, pw, rh, 2);   // last call: gAF / gAFfrac = interpolated map
	// rows.csv
	rowsTxt = "row,z_um,latitude_deg,row_height_um,pixel_area_um2\n";
	for (r = 0; r < nRows; r++) {
		lat = Math.asin(Math.max(-1, Math.min(1, zRow[r] / Rum))) * 180 / PI;
		rowsTxt = rowsTxt + r + "," + d2s(zRow[r], 5) + "," + d2s(lat, 4) + "," + d2s(chRow[r], 6) + "," + d2s(pw * chRow[r], 7) + "\n";
	}
	File.saveString(rowsTxt, outDir + guvID + "_rows.csv");
	// rows_native.csv: one line per NATIVE map row (= one z-slice; slices can be missing, e.g. excluded ones)
	rowsTxt = "row,slice,z_um,latitude_deg,row_height_um\n";
	for (m = 0; m < nM; m++) {
		zr = (mapSl[m] - 1) * zstep - zcAbs;
		lat = Math.asin(Math.max(-1, Math.min(1, zr / Rum))) * 180 / PI;
		rowsTxt = rowsTxt + m + "," + mapSl[m] + "," + d2s(zr, 5) + "," + d2s(lat, 4) + "," + d2s(zstep, 6) + "\n";
	}
	File.saveString(rowsTxt, outDir + guvID + "_rows_native.csv");
	// GP PNG
	saveGPpng(outDir + guvID + "_GP.png", guvID + "_GP", nRows);

	// ---- Step 9: QC montage -----------------------------------------------------------------
	makeQC(guvID, outDir, nZ, W, H, 1, xc, yc, Rpx, 0);

	// ---- Step 10: log -----------------------------------------------------------------------------
	row = guvID + "," + comp + "," + fname + "," + d2s(xc, 2) + "," + d2s(yc, 2) + "," + d2s(zcUm, 3) + "," + d2s(Rum, 3) + "," +
		nM + "," + firstSlice + "," + lastSlice + "," + d2s(zTopRel, 3) + "," + d2s(zBotRel, 3) + "," +
		d2s(latTop, 2) + "," + d2s(latBot, 2) + "," + d2s(covered, 4) + "," + d2s(meanRes, 3) + "," +
		d2s(bgMean1, 2) + "," + d2s(bgMean2, 2) + "," + flag + extra + "," + d2s(gAFfrac, 5);
	upsertCsvRow(logPath, LOG_HEADER, guvID, row);
	print("  map: " + N_ANGLES + " x " + nRows + " px (native " + nM + " rows, k=" + kfac + ", row height " + d2s(rh, 4) +
		" um, pixel width " + d2s(pw, 4) + " um), covered=" + d2s(covered, 3) + ", area=" + d2s(areaSum, 1) +
		" um2 (2*pi*R*h = " + d2s(2 * PI * Rum * (zTopRel - zBotRel), 1) + "), " + gpStats + ", " +
		d2s((getTime() - tStart) / 1000, 1) + " s");
	return flag;
}

// ============================================================================
//  autoLimit: automatic OUTER limit + initial centre.
//  Max projection of the smoothed C1 -> Huang threshold -> particles (holes included). Take the
//  particle nearest to the crop centre among those >= 20 % of the largest one (a neighbouring GUV may
//  be partly inside the crop). Its filled shape, dilated by AUTO_LIMIT_DILATE_PX, is the automatic
//  limit (rays stop where they leave it); its centroid is the initial centre. Fallback: crop centre, no limit.
//  Sets gAuto[], gAutoOn, gAutoCx, gAutoCy.
// ============================================================================
function autoLimit() {
	W = gW;  H = gH;
	gAutoOn = 0;  gAutoCx = (W - 1) / 2;  gAutoCy = (H - 1) / 2;
	selectImage(gSm);
	run("Z Project...", "projection=[Max Intensity]");
	mipID = getImageID();
	run("Set Scale...", "distance=0 known=0 unit=pixel");
	setAutoThreshold("Huang dark");    // low threshold: the whole ring (also its dim parts) is foreground
	run("Set Measurements...", "area centroid redirect=None decimal=3");
	// "include" = interior holes belong to the particle, so a closed ring gives its centre
	run("Analyze Particles...", "size=10-Infinity pixel include show=[Count Masks] display clear");
	cmID = getImageID();               // label image: particle i (Results row i) has value i+1
	np = nResults;
	bestI = -1;
	if (np > 0) {
		amax = 0;
		for (i = 0; i < np; i++) amax = Math.max(amax, getResult("Area", i));
		bestD = 1e9;
		for (i = 0; i < np; i++) {
			if (getResult("Area", i) >= 0.2 * amax) {
				d = Math.sqrt(Math.pow(getResult("X", i) - (W - 1) / 2, 2) + Math.pow(getResult("Y", i) - (H - 1) / 2, 2));
				if (d < bestD) { bestD = d;  bestI = i; }
			}
		}
	}
	if (bestI >= 0) {
		gAutoCx = getResult("X", bestI);  gAutoCy = getResult("Y", bestI);
		selectImage(cmID);
		for (y = 0; y < H; y++) for (x = 0; x < W; x++) {
			gAuto[y * W + x] = 0;
			if (getPixel(x, y) == bestI + 1) gAuto[y * W + x] = 1;
		}
		gAutoOn = 1;
		// convex hull: closes gaps of a broken (dim) ring and fills its inside, which "include holes" cannot do
		newImage("hull", "8-bit black", W, H, 1);
		hID = getImageID();
		for (y = 0; y < H; y++) for (x = 0; x < W; x++) if (gAuto[y * W + x] == 1) setPixel(x, y, 255);
		setThreshold(255, 255);
		run("Create Selection");
		if (selectionType() >= 0) {
			run("Convex Hull");
			ok = maskFromSelection(gAuto);
		}
		selectImage(hID);  close();
		dilateMask(gAuto, AUTO_LIMIT_DILATE_PX);
	}
	selectImage(cmID);  close();
	selectImage(mipID);  close();
	if (isOpen("Results")) { selectWindow("Results"); run("Close"); }
	print("  automatic limit: " + np + " particle(s), centre " + d2s(gAutoCx, 1) + ", " + d2s(gAutoCy, 1) + " px");
}

// binary dilation (disk of radius rad px) of the 0/1 mask arr (W*H) in place, via a temporary 8-bit image
function dilateMask(arr, rad) {
	W = gW;  H = gH;
	newImage("dil", "8-bit black", W, H, 1);
	dID = getImageID();
	for (y = 0; y < H; y++) for (x = 0; x < W; x++) if (arr[y * W + x] == 1) setPixel(x, y, 255);
	if (rad > 0) run("Maximum...", "radius=" + rad);
	for (y = 0; y < H; y++) for (x = 0; x < W; x++) {
		arr[y * W + x] = 0;
		if (getPixel(x, y) > 127) arr[y * W + x] = 1;
	}
	close();
}

// effective limits for the ray casting. OUTER limit priority:
//   1 manual shape drawn in the review (GUV_maps/<id>_outer.roi)  ->  outer_source "manual_review"
//   2 ellipse/ROI drawn in macro 1 (<GUV_crops>/<id>_outer.roi)    ->  "crop_roi"  (used exactly as drawn)
//   3 automatic limit (hole-filled Huang particle, hull, dilated)  ->  "auto"
// Initial centre = centroid of the shape (automatic: centroid of the particle). INNER exclusion = manual inner shape.
function applyLimits() {
	W = gW;  H = gH;
	gLimOn = 0;  gExcOn = 0;
	gX0 = gAutoCx;  gY0 = gAutoCy;
	gOuterSrc = "none";
	if (gManOuterOn == 1) {
		gLim = Array.copy(gManOuter);
		gLimOn = 1;  gOuterSrc = "manual_review";
		maskCentroid(gManOuter);
	} else if (gCropOn == 1) {
		gLim = Array.copy(gCrop);
		gLimOn = 1;  gOuterSrc = "crop_roi";
		maskCentroid(gCrop);
	} else if (gAutoOn == 1) {
		gLim = Array.copy(gAuto);
		gLimOn = 1;  gOuterSrc = "auto";
	}
	if (gManInnerOn == 1) {
		gExc = Array.copy(gManInner);
		gExcOn = 1;
	}
}

// centroid of a 0/1 mask -> gX0, gY0 (initial centre)
function maskCentroid(arr) {
	sx = 0;  sy = 0;  cnt = 0;
	for (y = 0; y < gH; y++) for (x = 0; x < gW; x++) if (arr[y * gW + x] == 1) { sx += x;  sy += y;  cnt++; }
	if (cnt > 0) { gX0 = sx / cnt;  gY0 = sy / cnt; }
}

// discard the manual outer shape: the limit falls back to the next priority (crop ROI from macro 1, else automatic)
function resetOuter(guvID, outDir) {
	gManOuterOn = 0;
	if (File.exists(outDir + guvID + "_outer.roi")) File.delete(outDir + guvID + "_outer.roi");
}
// ============================================================================

//  detectGeometry: per-slice ring detection, sphere fit, map-slice selection (steps 3-4 of the plan).
//  Uses the manual state (limits, exclusions). Returns 1 if a sphere could be fitted and at least one
//  slice enters the map; otherwise 0 and gFailMsg. Results in the g* globals and the s* arrays.
// ============================================================================
function detectGeometry() {
	nZ = gNZ;  zstep = gZstep;  pxW = gPxW;  W = gW;  H = gH;
	x0 = gX0;  y0 = gY0;
	gHaveFit = 0;  gFailMsg = "";  gXc = 0;  gYc = 0;  gRpx = 0;  gZc = 0;  gFlag = "";  gNM = 0;
	// per-slice records (re-initialised for every pass)
	sOK = newArray(nZ + 1);  sCx = newArray(nZ + 1);  sCy = newArray(nZ + 1);
	sR = newArray(nZ + 1);  sPeak = newArray(nZ + 1);  sNin = newArray(nZ + 1);
	sReason = newArray(nZ + 1);  sFit = newArray(nZ + 1);  sMap = newArray(nZ + 1);
	sRexp = newArray(nZ + 1);
	qcX = newArray((nZ + 1) * N_ANGLES);  qcY = newArray((nZ + 1) * N_ANGLES);
	qcF = newArray((nZ + 1) * N_ANGLES);
	mpX = newArray((nZ + 1) * N_ANGLES);  mpY = newArray((nZ + 1) * N_ANGLES);
	Array.fill(mpX, NaN);  Array.fill(mpY, NaN);
	sliceMax = newArray(nZ + 1);

	// ---- Step 3: per-slice membrane detection ---------------------------------
	// Slice maxima (to skip empty slices without wasting time on ray casting)
	stackMax = 0;
	for (s = 1; s <= nZ; s++) {
		selectImage(gSm);  setSlice(s);
		getStatistics(ar, mn, mi, ma);
		sliceMax[s] = ma;
		stackMax = Math.max(stackMax, ma);
	}
	// Round 1: every slice from the initial centre. Round 2: slices without a ring
	// are retried from the median centre of the rings found in round 1 (small cap rings
	// are only found when the start point lies inside them). Slices excluded by the user are never processed.
	for (rnd = 1; rnd <= 2; rnd++) {
		doRound = 1;
		if (rnd == 2) {
			nA = 0;
			for (s = 1; s <= nZ; s++) nA += sOK[s];
			if (nA < 1) doRound = 0;     // nothing found: no point in retrying
			else {
				tmpx = newArray(nA);  tmpy = newArray(nA);  tmpw = newArray(nA);  k = 0;
				for (s = 1; s <= nZ; s++) if (sOK[s] == 1) { tmpx[k] = sCx[s]; tmpy[k] = sCy[s]; tmpw[k] = sR[s]; k++; }
				x0 = weightedMedian(tmpx, tmpw, nA);
				y0 = weightedMedian(tmpy, tmpw, nA);
			}
		}
		if (doRound == 1) {
			for (s = 1; s <= nZ; s++) {
				if (rnd == 1 || sOK[s] == 0) {
					if (gExclS[s] == 1) {
						sOK[s] = 0;  sReason[s] = "excluded";
					} else if (sliceMax[s] < DIM_SLICE_FRACTION * stackMax) {
						sOK[s] = 0;  sReason[s] = "dim";
					} else {
						detectSlice(s, x0, y0);
						sOK[s] = dOK;  sCx[s] = dCx;  sCy[s] = dCy;  sR[s] = dR;  sNin[s] = dN;
						sPeak[s] = dPeak;  sReason[s] = dReason;
						for (j = 0; j < N_ANGLES; j++) {
							qcX[s * N_ANGLES + j] = ptx[j];  qcY[s * N_ANGLES + j] = pty[j];
							qcF[s * N_ANGLES + j] = 0;
							if (pvd[j] == 1) qcF[s * N_ANGLES + j] = 2 - inl[j];   // 1 = inlier, 2 = outlier
						}
					}
				}
			}
		}
	}
	// relative brightness filter: a ring must be at least MIN_REL_RING_BRIGHTNESS of the brightest ring
	maxPeak = 0;
	for (s = 1; s <= nZ; s++) if (sOK[s] == 1) maxPeak = Math.max(maxPeak, sPeak[s]);
	nAcc = 0;
	for (s = 1; s <= nZ; s++) {
		if (sOK[s] == 1 && sPeak[s] < MIN_REL_RING_BRIGHTNESS * maxPeak) { sOK[s] = 0;  sReason[s] = "dim_ring"; }
		nAcc += sOK[s];
	}
	if (VERBOSE) {
		for (s = 1; s <= nZ; s++) {
			print("    slice " + s + ": " + sReason[s] + "  ok=" + sOK[s] + "  r=" + d2s(sR[s], 1) + " px  inliers=" + sNin[s] +
				"  peak=" + d2s(sPeak[s], 0) + "  centre=" + d2s(sCx[s], 1) + "," + d2s(sCy[s], 1));
		}
	}
	if (nAcc < 2) {
		gFailMsg = "only " + nAcc + " slice(s) with a detectable ring";
		return 0;
	}

	// ---- Step 4: sphere fit -----------------------------------------------------
	// centre xc,yc: median of the per-slice circle centres, weighted by ring radius
	tmpx = newArray(nAcc);  tmpy = newArray(nAcc);  tmpw = newArray(nAcc);  k = 0;
	for (s = 1; s <= nZ; s++) if (sOK[s] == 1) { tmpx[k] = sCx[s]; tmpy[k] = sCy[s]; tmpw[k] = sR[s]; k++; }
	xc = weightedMedian(tmpx, tmpw, nAcc);
	yc = weightedMedian(tmpy, tmpw, nAcc);
	// radius R and centre height zc: r^2 + z^2 = a + b*z  (a = R^2 - zc^2, b = 2*zc), z in px.
	for (s = 1; s <= nZ; s++) sFit[s] = sOK[s];
	zc = 0;  Rpx = 0;  fitOK = 0;
	for (iter = 0; iter < 20; iter++) {
		nf = 0;  Sz = 0;  Sy = 0;  Szz = 0;  Szy = 0;
		for (s = 1; s <= nZ; s++) {
			if (sFit[s] == 1) {
				zz = (s - 1) * zstep / pxW;
				yy = sR[s] * sR[s] + zz * zz;
				nf++;  Sz += zz;  Sy += yy;  Szz += zz * zz;  Szy += zz * yy;
			}
		}
		den = nf * Szz - Sz * Sz;
		fitOK = 0;
		if (nf >= 2 && Math.abs(den) > 1e-9) {
			b = (nf * Szy - Sz * Sy) / den;
			a = (Sy - b * Sz) / nf;
			zc = b / 2;
			R2 = a + zc * zc;
			if (R2 > 0) { Rpx = Math.sqrt(R2);  fitOK = 1; }
		}
		if (fitOK == 0) iter = 99;
		else {
			// radius residual of every fitted slice; drop the worst if it exceeds SPHERE_REJECT_PX
			worst = -1;  wres = 0;
			for (s = 1; s <= nZ; s++) {
				if (sFit[s] == 1) {
					zz = (s - 1) * zstep / pxW;
					res = Math.abs(sR[s] - Math.sqrt(Math.max(Rpx * Rpx - (zz - zc) * (zz - zc), 0)));
					if (res > wres) { wres = res;  worst = s; }
				}
			}
			if (nf > 3 && wres > SPHERE_REJECT_PX) sFit[worst] = 0;
			else iter = 99;
		}
	}
	if (fitOK == 0) {
		gFailMsg = "sphere fit not possible";
		return 0;
	}
	// mean radius residual over the slices used in the fit
	resSum = 0;  nres = 0;
	for (s = 1; s <= nZ; s++) {
		if (sFit[s] == 1) {
			zz = (s - 1) * zstep / pxW;
			resSum += Math.abs(sR[s] - Math.sqrt(Math.max(Rpx * Rpx - (zz - zc) * (zz - zc), 0)));
			nres++;
		}
	}
	meanRes = resSum / nres;
	Rum = Rpx * pxW;
	zcUm = zc * pxW;                       // z of the centre, z = 0 at slice 1
	gHaveFit = 1;  gXc = xc;  gYc = yc;  gRpx = Rpx;  gZc = zc;
	// slices that enter the map: ring detected AND sphere model radius large enough
	nM = 0;
	for (s = 1; s <= nZ; s++) {
		zz = (s - 1) * zstep / pxW;
		sRexp[s] = Math.sqrt(Math.max(Rpx * Rpx - (zz - zc) * (zz - zc), 0));
		sMap[s] = 0;
		if (sOK[s] == 1 && sRexp[s] >= MIN_MAP_RADIUS_PX) { sMap[s] = 1;  nM++; }
	}
	flag = "";
	if (meanRes > POOR_FIT_RESIDUAL_PX) flag = "poor_fit";
	if (nM < MIN_SLICES_OK) { if (flag != "") flag = flag + "+";  flag = flag + "few_slices"; }
	if (flag == "") flag = "OK";
	gMeanRes = meanRes;  gNres = nres;  gFlag = flag;
	rMaxRing = 0;
	for (s = 1; s <= nZ; s++) if (sOK[s] == 1) rMaxRing = Math.max(rMaxRing, sR[s]);
	gRMaxRing = rMaxRing;
	if (nM < 1) {
		gFailMsg = "no slice inside the fitted sphere";
		return 0;
	}
	// map slices, ordered top (highest slice number = highest z) -> bottom
	mapSl = newArray(nM);  k = 0;
	for (s = nZ; s >= 1; s--) if (sMap[s] == 1) { mapSl[k] = s;  k++; }
	gMapSl = mapSl;  gNM = nM;
	print("  sphere: xc=" + d2s(xc, 1) + " yc=" + d2s(yc, 1) + " px, zc=" + d2s(zcUm, 2) + " um, R=" + d2s(Rum, 2) +
		" um (" + d2s(Rpx, 1) + " px), fit slices=" + nres + ", map slices=" + nM + " (" + mapSl[nM - 1] + "-" + mapSl[0] +
		"), mean residual=" + d2s(meanRes, 2) + " px, flag=" + flag);
	// Diagnostic only (not used for the map): is the stack a sphere in z? Fit r^2 = a + b*z + c*z^2 to the
	// larger rings; for a sphere in true units c = -1, for an axially stretched stack (refractive-index mismatch,
	// axial PSF) -c = k^2 < 1, k = axial scale factor that would make the rings consistent with a sphere.
	nq = 0;  qz = newArray(nZ);  qy = newArray(nZ);
	for (s = 1; s <= nZ; s++) {
		if (sOK[s] == 1 && sR[s] >= 0.6 * rMaxRing) { qz[nq] = (s - 1) * zstep / pxW;  qy[nq] = sR[s] * sR[s];  nq++; }
	}
	diag = "  diagnostic: largest measured ring r=" + d2s(rMaxRing * pxW, 2) + " um";
	if (nq >= 3) {
		if (quadFit(qz, qy, nq) == 1) {
			if (qc < 0) diag = diag + "; ellipsoid fit (" + nq + " slices): axial scale k=" + d2s(Math.sqrt(-qc), 2) +
				" (1 = sphere in stack units), lateral R=" + d2s(Math.sqrt(qa - qb * qb / (4 * qc)) * pxW, 2) + " um";
		}
	}
	print(diag);
	return 1;
}

// ============================================================================
//  Manual geometry: helpers
// ============================================================================
function exclCount() {
	n = 0;
	for (s = 1; s <= gNZ; s++) if (gExclS[s] == 1) n++;
	return n;
}

// excluded slices as "5;13" ("none" if empty)
function exclPrint() {
	t = "";
	for (s = 1; s <= gNZ; s++) {
		if (gExclS[s] == 1) { if (t != "") t = t + ";";  t = t + s; }
	}
	if (t == "") t = "none";
	return t;
}

// TEST_MODE decision: round 1 = simulated "Adjust" (if hooks given, no saved decision, matching GUV), then
// accept (or skip with decision=skip)
function testDecision(rnd, guvID, savedDecision) {
	simOn = 0;
	if (HK_OUTER != "" || HK_INNER != "" || HK_EXCL != "") simOn = 1;
	if (HK_ONLY != "" && HK_ONLY != guvID) simOn = 0;
	if (savedDecision != "") simOn = 0;          // a saved decision is reused instead
	if (HK_RESETOUTER == 1 && gManOuterOn == 1) simOn = 1;   // test of "reset the outer limit" on a saved manual one
	if (rnd == 1 && simOn == 1) return "adjust";
	if (HK_DECISION == "skip") return "skip";
	if (savedDecision == "skipped") return "skip";
	return "accept";
}

// reads manual_geometry.csv for this GUV; loads outer/inner shapes (.roi) and excluded slices.
// Returns the saved decision ("accepted"/"skipped") or "" if nothing saved.
function loadSavedGeometry(guvID, outDir) {
	manPath = outDir + "manual_geometry.csv";
	mrow = readCsvRow(manPath, guvID);
	if (mrow == "") return "";
	fld = split(mrow, ",");
	if (fld.length < 5) return "";
	hasO = parseFloat(fld[1]);  hasI = parseFloat(fld[2]);  exc = fld[3];  dec = fld[4];
	if (hasO == 1) {
		rp = outDir + guvID + "_outer.roi";
		if (File.exists(rp)) {
			if (maskFromRoiFile(rp, gManOuter) == 1) gManOuterOn = 1;
		} else print("  saved outer shape missing: " + rp);
	}
	if (hasI == 1) {
		rp = outDir + guvID + "_inner.roi";
		if (File.exists(rp)) {
			if (maskFromRoiFile(rp, gManInner) == 1) gManInnerOn = 1;
		} else print("  saved inner shape missing: " + rp);
	}
	if (exc != "none") {
		ex = split(exc, ";");
		for (i = 0; i < ex.length; i++) {
			sn = parseInt(ex[i]);
			if (sn >= 1 && sn <= gNZ) gExclS[sn] = 1;
		}
	}
	return dec;
}

// .roi file -> 0/1 mask array (crop size). Uses a temporary image of the crop size. Returns 1 on success.
function maskFromRoiFile(path, arr) {
	newImage("roitmp", "8-bit black", gW, gH, 1);
	tID = getImageID();
	open(path);                              // a .roi file becomes the selection of the active image
	ok = maskFromSelection(arr);
	selectImage(tID);  close();
	return ok;
}

// current selection (area types only) of the active image -> 0/1 mask array (crop size). Returns 1 on success.
function maskFromSelection(arr) {
	st = selectionType();
	if (st < 0) return 0;
	if (!(st <= 4 || st == 9)) return 0;     // rectangle, oval, polygon, freehand, traced, composite = areas
	W = gW;  H = gH;
	cnt = 0;
	for (y = 0; y < H; y++) for (x = 0; x < W; x++) {
		arr[y * W + x] = 0;
		if (selectionContains(x, y)) { arr[y * W + x] = 1;  cnt++; }
	}
	if (cnt == 0) return 0;
	return 1;
}

// writes/updates the row of this GUV in manual_geometry.csv
function persistManual(guvID, outDir, decStr) {
	getDateAndTime(yr, mo, dw, dm, hr, mi, sc, ms);
	dt = "" + yr + "-" + IJ.pad(mo + 1, 2) + "-" + IJ.pad(dm, 2) + " " + IJ.pad(hr, 2) + ":" + IJ.pad(mi, 2);
	row = guvID + "," + gManOuterOn + "," + gManInnerOn + "," + exclPrint() + "," + decStr + "," + dt;
	upsertCsvRow(outDir + "manual_geometry.csv", MAN_HEADER, guvID, row);
}

// first line of a CSV whose first field equals key ("" if none)
function readCsvRow(path, key) {
	if (!File.exists(path)) return "";
	ln = split(File.openAsString(path), "\n\r");
	for (i = 1; i < ln.length; i++) if (startsWith(ln[i], key + ",")) return ln[i];
	return "";
}

// ============================================================================
//  Review (interactive): QC montage + projection with outlines, then Accept / Adjust / Skip.
//  Images are made in batch mode and displayed with setBatchMode("show"), then closed again.
// ============================================================================
function reviewGeometry(guvID, rnd, geoOK) {
	reviewShow(guvID, rnd, geoOK);
	Dialog.show();
	choice = Dialog.getRadioButton();
	reviewClose();
	if (choice == "Adjust") return "adjust";
	if (choice == "Skip GUV") return "skip";
	return "accept";
}

// creates + displays the two review images and builds (does not show) the review dialog
function reviewShow(guvID, rnd, geoOK) {
	gRevQC = makeQC(guvID, "", gNZ, gW, gH, gHaveFit, gXc, gYc, gRpx, 1);
	selectImage(gRevQC);
	setBatchMode("show");
	setLocation(5, 5);
	gRevPrj = makeReviewProjection();
	showProjection(gRevPrj);
	msg = "";
	if (geoOK == 1) {
		msg = "R = " + d2s(gRpx * gPxW, 2) + " um, zc = " + d2s(gZc * gPxW, 2) + " um (stack z), rings fitted in " + gNres +
			" slices, in the map: " + gNM + " slices, mean residual " + d2s(gMeanRes, 2) + " px, flag " + gFlag + ".";
	} else {
		msg = "NO GEOMETRY: " + gFailMsg + ".";
	}
	lim = "automatic";
	if (gOuterSrc == "manual_review") lim = "manual (drawn in review)";
	if (gOuterSrc == "crop_roi") lim = "ROI from macro 1";
	if (gOuterSrc == "none") lim = "none (crop border)";
	inn = "none";
	if (gManInnerOn == 1) inn = "manual";
	msg = msg + "\nPeak choice: " + PEAK_CHOICE + "   outer limit: " + lim + " (yellow)   inner exclusion: " + inn +
		" (red)   excluded slices: " + exclPrint() + "\n" +
		"Montage: yellow dots = ring points, red = rejected points, cyan = fitted circle, magenta = sphere model.\n" +
		"Projection: cyan = fitted circle of the largest ring.\n" +
		"Accept = unwrap and save.   Adjust = draw outer / inner shape, exclude slices, then re-detect.   Skip = no maps for this GUV.";
	buildReviewDialog(guvID, rnd, msg);
}

// closes the review images again (they were shown with setBatchMode("show"))
function reviewClose() {
	selectImage(gRevQC);  close();
	selectImage(gRevPrj);  close();
}

// max projection of the smoothed C1 with overlay: fitted circle of the largest ring (cyan), outer limit
// (yellow), inner exclusion (red). Returns the image ID (hidden in batch mode until shown).
function makeReviewProjection() {
	selectImage(gSm);
	run("Z Project...", "projection=[Max Intensity]");
	prjID = getImageID();
	rename("Review: projection");
	run("Set Scale...", "distance=0 known=0 unit=pixel");
	run("Grays");
	resetMinAndMax();
	Overlay.remove;
	if (gLimOn == 1) maskOutline(prjID, gLim, "yellow");
	if (gExcOn == 1) maskOutline(prjID, gExc, "red");
	// fitted circle of the largest detected ring
	bs = -1;  br = 0;
	for (s = 1; s <= gNZ; s++) if (sOK[s] == 1 && sR[s] > br) { br = sR[s];  bs = s; }
	if (bs > 0) {
		selectImage(prjID);
		makeOval(sCx[bs] + 0.5 - br, sCy[bs] + 0.5 - br, 2 * br, 2 * br);
		Overlay.addSelection("cyan", 1);
		run("Select None");
	}
	selectImage(prjID);
	Overlay.show;
	return prjID;
}

// adds the outline of the 0/1 mask arr as overlay (colour) to image targetID
function maskOutline(targetID, arr, colour) {
	newImage("outline", "8-bit black", gW, gH, 1);
	mkID = getImageID();
	for (y = 0; y < gH; y++) for (x = 0; x < gW; x++) if (arr[y * gW + x] == 1) setPixel(x, y, 255);
	setThreshold(255, 255);
	run("Create Selection");
	if (selectionType() >= 0) {
		run("Select None");                  // keeps it as "previous selection"
		selectImage(targetID);
		run("Restore Selection");
		Overlay.addSelection(colour, 2);
		run("Select None");
	}
	selectImage(mkID);  close();
	selectImage(targetID);
}

// display the (batch-mode) projection enlarged so that even a 58 px crop is clearly visible
function showProjection(prjID) {
	selectImage(prjID);
	setBatchMode("show");
	zl = newArray(1, 1.5, 2, 3, 4, 6, 8, 12, 16);     // ImageJ zoom steps
	steps = 0;
	for (i = 1; i < zl.length; i++) if (zl[i] * Math.max(gW, gH) <= 650) steps = i;
	for (i = 0; i < steps; i++) run("In [+]");
	wShown = zl[steps] * gW;
	setLocation(Math.max(5, screenWidth - wShown - 40), 60);
}

// ============================================================================
//  adjustGeometry (interactive; in TEST_MODE the same code runs with simulated shapes from the hooks):
//    1  draw the OUTER limit on the projection (any closed area selection; none = keep current)
//    2  draw an INNER exclusion shape (none = keep current)
//    3  dialog: reset buttons + slices to exclude
//  Shapes are saved as <guv>_outer.roi / <guv>_inner.roi (crop pixel coordinates).
// ============================================================================
function adjustGeometry(guvID, outDir) {
	prjID = makeReviewProjection();
	if (!TEST_MODE) showProjection(prjID);

	// ---- 1. outer limit
	selectImage(prjID);
	run("Select None");
	if (TEST_MODE) simShape(HK_OUTER);
	else {
		setTool("elliptical");
		waitForUser("Adjust " + guvID + " - step 1/3: OUTER limit",
			"Draw the OUTER limit of this GUV on the projection (oval, ellipse, polygon or freehand: any closed shape).\n" +
			"It must contain the whole GUV membrane and exclude neighbours.\n" +
			"Its centroid becomes the start centre; on every ray the membrane peak is searched only inside the shape.\n" +
			"No selection = keep the current limit. Then click OK.");
	}
	selectImage(prjID);
	if (selectionType() >= 0) {
		if (maskFromSelection(gManOuter) == 1) {
			gManOuterOn = 1;
			saveAs("selection", outDir + guvID + "_outer.roi");
			print("  manual OUTER limit stored");
		} else print("  outer: selection ignored (needs a closed area)");
	}

	// ---- 2. inner exclusion
	selectImage(prjID);
	run("Select None");
	if (TEST_MODE) simShape(HK_INNER);
	else {
		setTool("elliptical");
		waitForUser("Adjust " + guvID + " - step 2/3: INNER exclusion (optional)",
			"Optionally draw an INNER exclusion shape around an enclosed vesicle / debris inside the GUV.\n" +
			"Ring points inside this shape are ignored. NOTE: it is a 2D shape applied to ALL slices;\n" +
			"if it hides small cap rings of the GUV, exclude those slices in the next step instead.\n" +
			"No selection = keep the current inner shape (or none). Then click OK.");
	}
	selectImage(prjID);
	if (selectionType() >= 0) {
		if (maskFromSelection(gManInner) == 1) {
			gManInnerOn = 1;
			saveAs("selection", outDir + guvID + "_inner.roi");
			print("  manual INNER exclusion stored");
		} else print("  inner: selection ignored (needs a closed area)");
	}
	selectImage(prjID);
	run("Select None");
	close();                                       // projection

	// ---- 3. reset options + slices to exclude
	if (TEST_MODE) {
		if (HK_RESETOUTER == 1) resetOuter(guvID, outDir);   // same function as the dialog checkbox
		if (HK_EXCL != "") {
			for (s = 1; s <= gNZ; s++) gExclS[s] = 0;
			ex = split(HK_EXCL, ";");
			for (i = 0; i < ex.length; i++) {
				sn = parseInt(ex[i]);
				if (sn >= 1 && sn <= gNZ) gExclS[sn] = 1;
			}
		}
	} else {
		buildAdjustDialog(guvID, gNZ, gManOuterOn, gManInnerOn);
		Dialog.show();
		if (gManOuterOn == 1) {
			if (Dialog.getCheckbox()) {
				resetOuter(guvID, outDir);
			}
		}
		if (gManInnerOn == 1) {
			if (Dialog.getCheckbox()) {
				gManInnerOn = 0;
				if (File.exists(outDir + guvID + "_inner.roi")) File.delete(outDir + guvID + "_inner.roi");
			}
		}
		cols = Math.min(gNZ, 5);
		rowsN = Math.ceil(gNZ / cols);
		for (i = 0; i < rowsN * cols; i++) {
			chk = Dialog.getCheckbox();
			if (i < gNZ) gExclS[i + 1] = chk;
		}
	}
	print("  adjust: outer " + gManOuterOn + ", inner " + gManInnerOn + ", excluded slices " + exclPrint());
}

// TEST_MODE: spec "x,y,w,h" -> oval selection on the active image (no spec: no selection)
function simShape(spec) {
	if (spec != "") {
		v = split(spec, ",");
		if (v.length == 4) makeOval(parseFloat(v[0]), parseFloat(v[1]), parseFloat(v[2]), parseFloat(v[3]));
	}
}

// ============================================================================
//  rayLimit: distance (px) from (cx,cy) along direction (c,sn) to the crop border
// ============================================================================
function rayLimit(cx, cy, c, sn) {
	tm = 1e9;
	if (c > 1e-9) tm = Math.min(tm, (gW - 1 - cx) / c);
	else if (c < -1e-9) tm = Math.min(tm, (0 - cx) / c);
	if (sn > 1e-9) tm = Math.min(tm, (gH - 1 - cy) / sn);
	else if (sn < -1e-9) tm = Math.min(tm, (0 - cy) / sn);
	return tm;
}

// ============================================================================
//  castRays: peak points along N_ANGLES rays in the current slice of gSm.
//    mode 0: first pass. Rays run from the centre until they leave the OUTER limit (automatic particle or the
//            shape drawn by the user; else the crop border). Samples inside the INNER exclusion shape are
//            ignored. The peak is the OUTERMOST (PEAK_CHOICE = "outermost", default) or INNERMOST local
//            maximum (+/-3 samples) that reaches FIRST_PEAK_FRACTION of the ray maximum. Outermost avoids
//            the membrane of an enclosed vesicle; innermost prefers the nearest ring (old behaviour).
//    mode 1: refinement, maximum within r0 +/- hw only (same masks).
//  Results in ptx, pty, pvv (smoothed value), pvd (1 = valid).
// ============================================================================
function castRays(cx, cy, mode, r0, hw) {
	selectImage(gSm);
	maskOn = 0;
	if (gLimOn == 1 || gExcOn == 1) maskOn = 1;
	for (j = 0; j < N_ANGLES; j++) {
		c = cosA[j];  sn = sinA[j];
		tm = rayLimit(cx, cy, c, sn);
		t0 = RING_MIN_RADIUS_PX;  t1 = tm;
		if (mode == 1) { t0 = Math.max(t0, r0 - hw);  t1 = Math.min(tm, r0 + hw); }
		pvd[j] = 0;
		if (t1 > t0) {
			ns = Math.floor((t1 - t0) / RAY_STEP_PX) + 1;
			mx = -1e30;  kmx = 0;
			for (k = 0; k < ns; k++) {
				t = t0 + k * RAY_STEP_PX;
				x = cx + t * c;  y = cy + t * sn;
				allowed = 1;
				if (maskOn == 1) {
					idx = Math.round(y) * gW + Math.round(x);
					if (gLimOn == 1) {
						if (gLim[idx] == 0) {
							allowed = 0;
							if (mode == 0) { ns = k;  k = ns + 1; }       // the ray stops where it leaves the outer limit
						}
					}
					if (allowed == 1 && gExcOn == 1) { if (gExc[idx] == 1) allowed = 0; }
				}
				if (k <= ns - 1 || allowed == 1) {
					rayV[k] = -1e30;
					if (allowed == 1) {
						v = getPixel(x, y);
						rayV[k] = v;
						if (v > mx) { mx = v;  kmx = k; }
					}
				}
			}
			if (ns > 0 && mx > -1e29) {
				kp = kmx;
				if (mode == 0) {
					found = 0;
					if (PEAK_CHOICE == "innermost") {
						for (k = 0; k < ns && found == 0; k++) {
							if (rayV[k] >= FIRST_PEAK_FRACTION * mx) {
								lm = 1;
								for (q = -3; q <= 3; q++) {
									kq = k + q;
									if (kq >= 0 && kq < ns) { if (rayV[kq] > rayV[k]) lm = 0; }
								}
								if (lm == 1) { kp = k;  found = 1; }
							}
						}
					} else {
						for (k = ns - 1; k >= 0 && found == 0; k--) {
							if (rayV[k] >= OUTERMOST_PEAK_FRACTION * mx) {
								lm = 1;
								for (q = -3; q <= 3; q++) {
									kq = k + q;
									if (kq >= 0 && kq < ns) { if (rayV[kq] > rayV[k]) lm = 0; }
								}
								if (lm == 1) { kp = k;  found = 1; }
							}
						}
					}
				}
				t = t0 + kp * RAY_STEP_PX;
				ptx[j] = cx + t * c;  pty[j] = cy + t * sn;  pvv[j] = rayV[kp];  pvd[j] = 1;
			}
		}
	}
}

// ============================================================================
//  kasaFit: algebraic circle fit (Kasa) to the points flagged in inl[].
//    Minimises sum (x^2+y^2 + D x + E y + F)^2; solved on mean-centred coordinates.
//  Sets kcx, kcy, kr. Returns 1 on success.
// ============================================================================
function kasaFit() {
	m = 0;  mx = 0;  my = 0;
	for (i = 0; i < N_ANGLES; i++) if (inl[i] == 1) { mx += ptx[i];  my += pty[i];  m++; }
	if (m < 3) return 0;
	mx = mx / m;  my = my / m;
	Suu = 0;  Svv = 0;  Suv = 0;  Suuu = 0;  Svvv = 0;  Suvv = 0;  Svuu = 0;
	for (i = 0; i < N_ANGLES; i++) {
		if (inl[i] == 1) {
			u = ptx[i] - mx;  v = pty[i] - my;
			Suu += u * u;  Svv += v * v;  Suv += u * v;
			Suuu += u * u * u;  Svvv += v * v * v;  Suvv += u * v * v;  Svuu += v * u * u;
		}
	}
	det = Suu * Svv - Suv * Suv;
	if (Math.abs(det) < 1e-9) return 0;
	r1 = 0.5 * (Suuu + Suvv);
	r2 = 0.5 * (Svvv + Svuu);
	uc = (r1 * Svv - r2 * Suv) / det;
	vc = (Suu * r2 - Suv * r1) / det;
	rr = uc * uc + vc * vc + (Suu + Svv) / m;
	if (rr <= 0) return 0;
	kcx = mx + uc;  kcy = my + vc;  kr = Math.sqrt(rr);
	return 1;
}

// ============================================================================
//  robustCircle: Kasa fit with iterative outlier rejection on the points in
//  ptx/pty/pvd. Inlier distance sequence REJECT_SEQ (default 8, 5, 3, 3, 3 px;
//  the final criterion is the 3 px of the plan). Sets kcx,kcy,kr,kN and inl[].
// ============================================================================
function robustCircle() {
	cnt = 0;
	for (i = 0; i < N_ANGLES; i++) { inl[i] = pvd[i];  cnt += pvd[i]; }
	if (cnt < 8) return 0;
	if (kasaFit() == 0) return 0;
	for (it = 0; it < REJECT_SEQ.length; it++) {
		cnt = 0;
		for (i = 0; i < N_ANGLES; i++) {
			inl[i] = 0;
			if (pvd[i] == 1) {
				d = Math.abs(Math.sqrt((ptx[i] - kcx) * (ptx[i] - kcx) + (pty[i] - kcy) * (pty[i] - kcy)) - kr);
				if (d <= REJECT_SEQ[it]) { inl[i] = 1;  cnt++; }
			}
		}
		if (cnt < 8) return 0;
		if (kasaFit() == 0) return 0;
	}
	// final inlier set relative to the final circle
	cnt = 0;
	last = REJECT_SEQ[REJECT_SEQ.length - 1];
	for (i = 0; i < N_ANGLES; i++) {
		inl[i] = 0;
		if (pvd[i] == 1) {
			d = Math.abs(Math.sqrt((ptx[i] - kcx) * (ptx[i] - kcx) + (pty[i] - kcy) * (pty[i] - kcy)) - kr);
			if (d <= last) { inl[i] = 1;  cnt++; }
		}
	}
	kN = cnt;
	return 1;
}

// ============================================================================
//  detectSlice: ring detection in slice s starting from (cx0,cy0).
//  Sets dOK (1 = usable ring), dCx,dCy,dR,dN,dPeak,dCout,dCin,dReason; the last
//  ray points stay in ptx/pty/pvd/inl for the QC image.
// ============================================================================
function detectSlice(s, cx0, cy0) {
	selectImage(gSm);  setSlice(s);
	dOK = 0;  dReason = "";  dCx = cx0;  dCy = cy0;  dR = 0;  dN = 0;  dPeak = 0;  dCout = NaN;  dCin = NaN;
	castRays(cx0, cy0, 0, 0, 0);
	ok = robustCircle();
	if (ok == 1) {
		for (pass = 0; pass < 2 && ok == 1; pass++) {
			castRays(kcx, kcy, 1, kr, RING_REFINE_HALF_WIDTH_PX);
			ok = robustCircle();
		}
	}
	if (ok == 0) { dReason = "fit_failed";  return 0; }
	dCx = kcx;  dCy = kcy;  dR = kr;  dN = kN;
	// median ring brightness (smoothed C1) at the inlier points
	nn = 0;  tmpv = newArray(N_ANGLES);
	for (i = 0; i < N_ANGLES; i++) if (inl[i] == 1) { tmpv[nn] = pvv[i];  nn++; }
	dPeak = medianOf(tmpv, nn);
	// contrast outside (radius r+6 and r+9) and inside (0.5 r); only samples inside the crop
	nOut = 0;  nIn = 0;
	outV = newArray(2 * N_ANGLES);  inV = newArray(N_ANGLES);
	for (i = 0; i < N_ANGLES; i += 5) {
		for (q = 0; q < 2; q++) {
			rad = kr + 6 + 3 * q;
			x = kcx + rad * cosA[i];  y = kcy + rad * sinA[i];
			if (x >= 0 && x <= gW - 1 && y >= 0 && y <= gH - 1) { outV[nOut] = getPixel(x, y);  nOut++; }
		}
		rad = 0.5 * kr;
		x = kcx + rad * cosA[i];  y = kcy + rad * sinA[i];
		if (x >= 0 && x <= gW - 1 && y >= 0 && y <= gH - 1) { inV[nIn] = getPixel(x, y);  nIn++; }
	}
	if (nOut >= 10) dCout = dPeak / Math.max(medianOf(outV, nOut), 1e-6);
	if (nIn >= 10) dCin = dPeak / Math.max(medianOf(inV, nIn), 1e-6);
	// acceptance criteria
	if (dN < MIN_INLIER_FRACTION * N_ANGLES) dReason = "few_inliers";
	else if (dR < RING_MIN_RADIUS_PX) dReason = "tiny";
	else if (dCx < 0 || dCx > gW - 1 || dCy < 0 || dCy > gH - 1) dReason = "centre_outside";
	else if (!isNaN(dCout) && dCout < MIN_RING_CONTRAST_OUT) dReason = "low_contrast";
	else if (!isNaN(dCin) && dCin < MIN_RING_CONTRAST_IN) dReason = "not_hollow";
	else dOK = 1;
	if (dOK == 1) dReason = "ring";
	return dOK;
}

// ============================================================================
//  integrateRing: for every angle integrate channel image `img` (slice s) over
//  peakT[j] +/- RADIAL_HALF_WIDTH_PX (nSamp samples, step RAY_STEP_PX, bilinear),
//  subtract bg per sample. NaN if the window leaves the crop. Result in out[].
// ============================================================================
function integrateRing(img, s, cx, cy, nSamp, bg, out) {
	selectImage(img);  setSlice(s);
	for (j = 0; j < N_ANGLES; j++) {
		out[j] = NaN;
		if (!isNaN(peakT[j])) {
			acc = 0;  bad = 0;
			for (q = 0; q < nSamp; q++) {
				t = peakT[j] - RADIAL_HALF_WIDTH_PX + q * RAY_STEP_PX;
				v = getPixel(cx + t * cosA[j], cy + t * sinA[j]);
				if (isNaN(v)) bad = 1;
				acc += v - bg;
			}
			if (bad == 0) out[j] = acc * RAY_STEP_PX;
		}
	}
}

// ============================================================================
//  writeMapImages: build + save the intensity stack (I1, I2, Sum) and the GP image
//  from row-major arrays (nR rows x N_ANGLES). rhUm = row height for the calibration.
//  mode 1 (native): does not leave images open. mode 2 (interpolated): leaves the GP
//  image open with title <name>_GP for the PNG. Returns a short GP statistics string.
// ============================================================================
function writeMapImages(outDir, name, suffix, A1, A2, B1, B2, nR, pw, rhUm, mode) {
	asp = d2s(rhUm / pw, 8);
	scaleStr = "distance=1 known=" + d2s(pw, 8) + " pixel=" + asp + " unit=micron";
	newImage(name + "_intensity" + suffix, "32-bit black", N_ANGLES, nR, 6);
	intID = getImageID();
	newImage(name + "_GP" + suffix, "32-bit black", N_ANGLES, nR, 1);
	gpID = getImageID();
	newImage(name + "_GP_raw" + suffix, "32-bit black", N_ANGLES, nR, 1);
	rawGpID = getImageID();
	newImage(name + "_AFmask" + suffix, "8-bit black", N_ANGLES, nR, 1);
	afID = getImageID();
	afMask(A1, A2, B1, B2, nR);         // -> gAF (1 = autofluorescence), gAFi (index), gAFfrac, gAFn
	gsum = 0;  gn = 0;  nnan = 0;  glo = 1e9;  ghi = -1e9;
	for (r = 0; r < nR; r++) {
		for (j = 0; j < N_ANGLES; j++) {
			v1 = A1[r * N_ANGLES + j];  v2 = A2[r * N_ANGLES + j];
			sm = v1 + v2;
			gp = NaN;
			if (!isNaN(sm)) { if (sm > 0 && sm > MIN_SUM_INTENSITY) gp = (v1 - v2) / sm; }
			gpRaw = gp;
			if (gAF[r * N_ANGLES + j] > 0) gp = NaN;
			selectImage(intID);
			setSlice(1);  setPixel(j, r, v1);
			setSlice(2);  setPixel(j, r, v2);
			setSlice(3);  setPixel(j, r, sm);
			setSlice(4);  setPixel(j, r, B1[r * N_ANGLES + j]);
			setSlice(5);  setPixel(j, r, B2[r * N_ANGLES + j]);
			setSlice(6);  setPixel(j, r, gAFi[r * N_ANGLES + j]);
			selectImage(gpID);
			setPixel(j, r, gp);
			selectImage(rawGpID);
			setPixel(j, r, gpRaw);
			selectImage(afID);
			afv = 0;
			if (gAF[r * N_ANGLES + j] == 1) afv = 255;      // rule 1 (inside test)
			if (gAF[r * N_ANGLES + j] == 2) afv = 128;      // rule 2 (ratio outlier)
			setPixel(j, r, afv);
			if (isNaN(gp)) nnan++;
			else { gsum += gp;  gn++;  glo = Math.min(glo, gp);  ghi = Math.max(ghi, gp); }
		}
	}
	selectImage(rawGpID);
	run("Set Scale...", scaleStr);
	setMinAndMax(GP_DISPLAY_MIN, GP_DISPLAY_MAX);
	saveAs("Tiff", outDir + name + "_GP_raw" + suffix + ".tif");
	close();
	selectImage(afID);
	run("Set Scale...", scaleStr);
	saveAs("Tiff", outDir + name + "_AFmask" + suffix + ".tif");
	close();
	selectImage(intID);
	setSlice(1);  setMetadata("Label", "I1");
	setSlice(2);  setMetadata("Label", "I2");
	setSlice(3);  setMetadata("Label", "Sum");
	setSlice(4);  setMetadata("Label", "I1_inside");
	setSlice(5);  setMetadata("Label", "I2_inside");
	setSlice(6);  setMetadata("Label", "AF_index");
	setSlice(1);
	run("Set Scale...", scaleStr);
	resetMinAndMax();
	saveAs("Tiff", outDir + name + "_intensity" + suffix + ".tif");
	close();
	selectImage(gpID);
	run("Set Scale...", scaleStr);
	setMinAndMax(GP_DISPLAY_MIN, GP_DISPLAY_MAX);
	saveAs("Tiff", outDir + name + "_GP" + suffix + ".tif");
	rename(name + "_GP" + suffix);
	if (mode == 1) close();
	stat = "GP mean(pixel) " + d2s(gsum / Math.max(gn, 1), 3) + " [" + d2s(glo, 2) + ", " + d2s(ghi, 2) + "], NaN " + nnan + "/" + (nR * N_ANGLES) +
		", AF-masked " + gAFn + " px (" + d2s(100 * gAFfrac, 2) + " % of valid)";
	return stat;
}

// ============================================================================
//  afMask: chloroplast autofluorescence mask of a map (row-major, nR rows x N_ANGLES).
//    A1, A2 = integrated membrane I1, I2;  B1, B2 = mean C1, C2 just INSIDE the membrane
//    (AF_IN_NEAR_UM .. AF_IN_FAR_UM inward along the ray, background subtracted).
//  Idea: membrane dye gives a THIN line that is blurred equally in both channels, so the fraction of the
//  membrane signal that is still found 1-2 um inside is about the same in C1 and C2. A chloroplast pressed
//  against the PM is a thick object that is bright in C2 only, so in C2 (not in C1) the signal continues
//  inward. Per pixel:
//      f1 = B1 / (A1 / membrane length),   f2 = B2 / (A2 / membrane length)
//      AF_index = f2 - f1           -> seed if AF_index > AF_INDEX_THR; the mask then grows into
//                                      4-connected pixels with AF_index > AF_INDEX_LOW (hysteresis)
//  (no per-cell median, so it also works when chloroplasts line most of the PM, and it does not mask
//  genuinely low-GP membrane, whose C2 signal stays thin).
//  Rule 2 (AF_RATIO_ON): chloroplasts lying flat ON the PM add C2 inside the membrane band itself (I1 about
//  unchanged, I1+I2 increased) and escape rule 1. Pixels with I2/I1 > median + AF_MAD_K*MAD AND
//  I2/(row median I2) > median + AF_MAD_K*MAD are masked (I2 per row because brightness changes with depth).
//  Halo: every masked region then grows into 4-connected pixels with I2/I1 > median + AF_MAD_K*MAD (low-GP
//  fringe of a chloroplast); low-GP patches that do not touch a masked pixel are kept; median/MAD (x1.4826) over the pixels that passed rule 1. The mask is dilated by AF_DILATE_PX map pixels
//  (horizontal wrap). Sets gAF[] (0/1), gAFi[] (index, NaN where not defined), gAFn, gAFfrac.
// ============================================================================
function afMask(A1, A2, B1, B2, nR) {
	n = nR * N_ANGLES;
	gAF = newArray(n);
	gAFi = newArray(n);
	Array.fill(gAFi, NaN);
	gAFn = 0;  gAFfrac = 0;
	nValid = 0;
	core = newArray(n);
	for (i = 0; i < n; i++) {
		v1 = A1[i];  v2 = A2[i];
		if (!isNaN(v1) && !isNaN(v2) && v1 + v2 > 0) {
			nValid++;
			m1 = v1 / gMemLen;  m2 = v2 / gMemLen;
			if (m1 > 0 && m2 > 0 && !isNaN(B1[i]) && !isNaN(B2[i])) {
				gAFi[i] = B2[i] / m2 - B1[i] / m1;
				if (gAFi[i] > AF_INDEX_THR) core[i] = 1;
			} else if (m2 <= 0 && !isNaN(B2[i])) {
				// no membrane C2 at all but C2 inside: cannot be dye on the PM
				if (B2[i] > 0 && m1 > 0) { if (B2[i] / m1 > AF_INDEX_THR) core[i] = 1; }
			}
		}
	}
	if (!AF_MASK_ON) { gAFfrac = 0;  return; }
	// gAF values: 1 = rule 1 (inside test), 2 = rule 2 (ratio outlier); dilated pixels take the rule of their seed
	// hysteresis: grow from the seeds into 4-connected pixels with AF_index > AF_INDEX_LOW (chloroplast fringe)
	queue = newArray(n);  qt = 0;
	for (i = 0; i < n; i++) if (core[i] == 1) { queue[qt] = i;  qt++; }
	qh = 0;
	while (qh < qt) {
		i = queue[qh];  qh++;
		r = Math.floor(i / N_ANGLES);  j = i - r * N_ANGLES;
		for (k = 0; k < 4; k++) {
			rr = r;  jj = j;
			if (k == 0) jj = (j + 1) % N_ANGLES;
			if (k == 1) jj = (j - 1 + N_ANGLES) % N_ANGLES;
			if (k == 2) rr = r + 1;
			if (k == 3) rr = r - 1;
			if (rr >= 0 && rr < nR) {
				ii = rr * N_ANGLES + jj;
				if (core[ii] == 0) { if (gAFi[ii] > AF_INDEX_LOW) { core[ii] = 1;  queue[qt] = ii;  qt++; } }
			}
		}
	}
	// rule 2: additive C2 inside the membrane band (chloroplast lying flat on the PM). Reference = pixels that
	// passed rule 1, so that chloroplasts lining much of the PM do not shift the median.
	if (AF_RATIO_ON) {
		// I2 is normalised by the median I2 of the clean pixels of its ROW: the brightness changes strongly with
		// depth (tests: x5 from top to bottom), which would make a global I2 MAD useless. The ratio is depth-stable.
		rowMedI2 = newArray(nR);
		tmpR = newArray(N_ANGLES);
		for (r = 0; r < nR; r++) {
			c = 0;
			for (j = 0; j < N_ANGLES; j++) {
				i = r * N_ANGLES + j;
				if (core[i] == 0 && !isNaN(A1[i]) && !isNaN(A2[i]) && A1[i] + A2[i] > 0) { tmpR[c] = A2[i];  c++; }
			}
			rowMedI2[r] = NaN;
			if (c >= 20) rowMedI2[r] = medianOf(tmpR, c);
		}
		rat = newArray(n);  i2v = newArray(n);  nr = 0;  ni = 0;
		for (i = 0; i < n; i++) {
			v1 = A1[i];  v2 = A2[i];
			if (core[i] == 0 && !isNaN(v1) && !isNaN(v2) && v1 + v2 > 0) {
				rm = rowMedI2[Math.floor(i / N_ANGLES)];
				if (rm > 0) { i2v[ni] = v2 / rm;  ni++; }
				if (v1 > 0) { rat[nr] = v2 / v1;  nr++; }
			}
		}
		if (nr >= 20 && ni >= 20) {
			medR = medianOf(rat, nr);
			for (i = 0; i < nr; i++) rat[i] = Math.abs(rat[i] - medR);
			thrR = medR + AF_MAD_K * 1.4826 * medianOf(rat, nr);
			medI = medianOf(i2v, ni);
			for (i = 0; i < ni; i++) i2v[i] = Math.abs(i2v[i] - medI);
			thrI = medI + AF_MAD_K * 1.4826 * medianOf(i2v, ni);
			for (i = 0; i < n; i++) {
				v1 = A1[i];  v2 = A2[i];
				if (core[i] == 0 && !isNaN(v1) && !isNaN(v2) && v1 + v2 > 0) {
					hiR = 0;
					if (v1 <= 0) hiR = 1; else if (v2 / v1 > thrR) hiR = 1;
					rm = rowMedI2[Math.floor(i / N_ANGLES)];
					if (hiR == 1 && rm > 0) { if (v2 / rm > thrI) core[i] = 2; }
				}
			}
			// halo: grow every masked region into 4-connected ratio outliers (I2/I1 > thrR). Low-GP pixels touching
			// a chloroplast are its fringe; isolated low-GP patches away from chloroplasts are NOT touched.
			queue = newArray(n);  qt = 0;
			for (i = 0; i < n; i++) if (core[i] > 0) { queue[qt] = i;  qt++; }
			qh = 0;
			while (qh < qt) {
				i = queue[qh];  qh++;
				r = Math.floor(i / N_ANGLES);  j = i - r * N_ANGLES;
				for (k = 0; k < 4; k++) {
					rr = r;  jj = j;
					if (k == 0) jj = (j + 1) % N_ANGLES;
					if (k == 1) jj = (j - 1 + N_ANGLES) % N_ANGLES;
					if (k == 2) rr = r + 1;
					if (k == 3) rr = r - 1;
					if (rr >= 0 && rr < nR) {
						ii = rr * N_ANGLES + jj;
						if (core[ii] == 0 && !isNaN(A1[ii]) && !isNaN(A2[ii]) && A1[ii] + A2[ii] > 0) {
							hiR = 0;
							if (A1[ii] <= 0) hiR = 1; else if (A2[ii] / A1[ii] > thrR) hiR = 1;
							if (hiR == 1) { core[ii] = core[i];  queue[qt] = ii;  qt++; }
						}
					}
				}
			}
		}
	}
	d = AF_DILATE_PX;
	for (r = 0; r < nR; r++) {
		for (j = 0; j < N_ANGLES; j++) {
			if (core[r * N_ANGLES + j] > 0) {
				for (dr = -d; dr <= d; dr++) {
					rr = r + dr;
					if (rr >= 0 && rr < nR) {
						for (dj = -d; dj <= d; dj++) {
							if (dr * dr + dj * dj <= d * d) {
								ii = rr * N_ANGLES + (j + dj + N_ANGLES) % N_ANGLES;
								if (gAF[ii] == 0 || core[r * N_ANGLES + j] == 1) gAF[ii] = core[r * N_ANGLES + j];
							}
						}
					}
				}
			}
		}
	}
	for (i = 0; i < n; i++) {
		if (gAF[i] > 0) {
			v1 = A1[i];  v2 = A2[i];
			if (!isNaN(v1) && !isNaN(v2) && v1 + v2 > 0) gAFn++;
		}
	}
	gAFfrac = gAFn / Math.max(nValid, 1);
}

// ============================================================================
//  insideMean: for every angle the mean of (channel - bg) along the ray from
//  peakT - AF_IN_FAR_UM to peakT - AF_IN_NEAR_UM (i.e. inside the cell, clear of the membrane PSF).
//  The inner end is clipped at the centre; NaN if less than 2 samples remain. Result in out[].
// ============================================================================
function insideMean(img, s, cx, cy, bg, pxW, out) {
	selectImage(img);  setSlice(s);
	tNear = AF_IN_NEAR_UM / pxW;  tFar = AF_IN_FAR_UM / pxW;
	for (j = 0; j < N_ANGLES; j++) {
		out[j] = NaN;
		if (!isNaN(peakT[j])) {
			t0 = Math.max(0, peakT[j] - tFar);  t1 = peakT[j] - tNear;
			if (t1 > t0) {
				ns = Math.floor((t1 - t0) / RAY_STEP_PX) + 1;
				if (ns >= 2) {
					acc = 0;  bad = 0;
					for (q = 0; q < ns; q++) {
						t = t0 + q * RAY_STEP_PX;
						v = getPixel(cx + t * cosA[j], cy + t * sinA[j]);
						if (isNaN(v)) bad = 1;
						acc += v - bg;
					}
					if (bad == 0) out[j] = acc / ns;
				}
			}
		}
	}
}

// mean over +/- ANGLE_BIN neighbouring angles (wraps at 0/360 deg), per row, valid values only (in place)
function angleBinArray(arr, nRowsA) {
	tmpA = newArray(N_ANGLES);
	for (m = 0; m < nRowsA; m++) {
		for (j = 0; j < N_ANGLES; j++) tmpA[j] = arr[m * N_ANGLES + j];
		for (j = 0; j < N_ANGLES; j++) {
			a1 = 0;  cn = 0;
			for (q = -ANGLE_BIN; q <= ANGLE_BIN; q++) {
				jj = (j + q + N_ANGLES) % N_ANGLES;
				if (!isNaN(tmpA[jj])) { a1 += tmpA[jj];  cn++; }
			}
			if (cn > 0) arr[m * N_ANGLES + j] = a1 / cn; else arr[m * N_ANGLES + j] = NaN;
		}
	}
}

// ============================================================================
//  saveGPpng: the (open) interpolated GP image -> PNG with fixed display range,
//  Fire LUT, colour bar (NaN and values <= min are black). Closes the GP image.
// ============================================================================
function saveGPpng(path, title, nR) {
	selectImage(title);
	run("Select None");
	sc = GP_PNG_SCALE;
	run("Scale...", "x=" + sc + " y=" + sc + " interpolation=None create title=gpzoom");
	zoomID = getImageID();
	setMinAndMax(GP_DISPLAY_MIN, GP_DISPLAY_MAX);
	run("8-bit");
	run("Fire");
	run("RGB Color");
	// autofluorescence-masked pixels (gAF of this map) in grey; other NaN pixels stay black
	setColor(128, 128, 128);
	for (r = 0; r < nR; r++) for (j = 0; j < N_ANGLES; j++) if (gAF[r * N_ANGLES + j] > 0) fillRect(j * sc, r * sc, sc, sc);
	w3 = getWidth();  h3 = getHeight();
	// widen canvas on the right for the colour bar
	barW = 22;  margin = 90;
	setBackgroundColor(0, 0, 0);
	run("Canvas Size...", "width=" + (w3 + margin) + " height=" + Math.max(h3, 170) + " position=Top-Left zero");
	hC = getHeight();
	barH = Math.min(hC - 50, 256);
	xb = w3 + 14;  yb = 30;
	// bar: 8-bit ramp, rotated so that the maximum is at the top, Fire LUT
	newImage("bar", "8-bit ramp", barH, barW, 1);
	run("Rotate 90 Degrees Left");
	run("Fire");
	run("RGB Color");
	run("Copy");
	close();
	selectImage(zoomID);
	makeRectangle(xb, yb, barW, barH);
	run("Paste");
	run("Select None");
	setColor(255, 255, 255);
	setFont("SansSerif", 13);
	drawString("GP", xb, yb - 8);
	for (k = 0; k <= 4; k++) {
		v = GP_DISPLAY_MIN + k * (GP_DISPLAY_MAX - GP_DISPLAY_MIN) / 4;
		yy = yb + barH - 1 - k * (barH - 1) / 4;
		drawLine(xb + barW, yy, xb + barW + 4, yy);
		drawString(d2s(v, 2), xb + barW + 7, yy + 5);
	}
	saveAs("PNG", path);
	close();
	if (isOpen(title)) { selectImage(title); close(); }
}

// ============================================================================
//  makeQC: montage of all slices (smoothed C1, auto-contrast per slice) with
//    yellow dots = ring points (inliers), red dots = rejected points,
//    cyan circle = fitted circle of that slice, magenta circle = sphere-model ring,
//    green dots = peaks that were sampled for the map.
//  Label: slice number, status. haveFit = 1 -> xc,yc,Rpx of the sphere are given.
// ============================================================================
function makeQC(guvID, outDir, nZ, W, H, haveFit, xc, yc, Rpx, mode) {
	sc = Math.max(2, Math.ceil(QC_MIN_TILE_PX / Math.max(W, H)));
	cols = Math.ceil(Math.sqrt(nZ * 1.6));
	rowsN = Math.ceil(nZ / cols);
	if (mode == 1) {                       // review: as large as the screen allows (but at least the QC size)
		scR = Math.min(Math.ceil(REVIEW_MIN_TILE_PX / Math.max(W, H)), Math.floor(REVIEW_MAX_W / (cols * W)));
		scR = Math.min(scR, Math.floor((REVIEW_MAX_H - QC_LEGEND_RESERVE_PX) / (rowsN * H)));   // leave room for the legend strip
		sc = Math.max(sc, scR);
	}
	tw = W * sc;  th = H * sc;
	// slice status -> tile colour: 0 = used, 1 = used (map only), 2 = ring ok but not in map, 3 = skipped
	stCode = newArray(nZ + 1);
	for (s = 1; s <= nZ; s++) {
		if (haveFit == 1 && sMap[s] == 1) {
			stCode[s] = 0;
			if (sFit[s] == 0) stCode[s] = 1;
		} else if (sOK[s] == 1) stCode[s] = 2;
		else stCode[s] = 3;
	}
	stR = newArray(60, 90, 255, 255);  stG = newArray(220, 160, 170, 70);  stB = newArray(60, 255, 0, 70);
	chipNames = newArray("USED in map", "USED (map only, not in sphere fit)", "ring ok, not in map", "skipped");
	// legend strip below the tiles: colour key + list of skipped slices with their reason (wrapped to the image width)
	legFs = 15;  lineH = legFs + 8;  imgW = cols * tw;
	setFont("SansSerif", legFs, "bold");
	chipLines = 1;  lx = 8;
	for (k = 0; k < 4; k++) {
		wk = legFs + 5 + getStringWidth(chipNames[k]) + 18;
		if (lx + wk > imgW && lx > 8) { chipLines++;  lx = 8; }
		lx = lx + wk;
	}
	skipItems = newArray(0);
	for (s = 1; s <= nZ; s++) if (stCode[s] == 3) skipItems = Array.concat(skipItems, "z" + s + " " + sReason[s]);
	skipLine = newArray(nZ + 2);  nSkipLines = 0;
	cur = "Skipped: ";
	if (skipItems.length == 0) cur = "Skipped: none";
	for (i = 0; i < skipItems.length; i++) {
		piece = skipItems[i];
		if (i < skipItems.length - 1) piece = piece + ",  ";
		if (getStringWidth(cur + piece) > imgW - 12 && lengthOf(cur) > 9) { skipLine[nSkipLines] = cur;  nSkipLines++;  cur = "    "; }
		cur = cur + piece;
	}
	skipLine[nSkipLines] = cur;  nSkipLines++;
	legendH = (chipLines + nSkipLines) * lineH + 10;
	newImage("QC", "RGB black", imgW, rowsN * th + legendH, 1);
	qcID = getImageID();
	// tiles
	for (s = 1; s <= nZ; s++) {
		selectImage(gSm);  setSlice(s);
		run("Duplicate...", "title=tile");
		getStatistics(ar, mn, mi, ma);
		setMinAndMax(0, Math.max(ma, 1));
		run("8-bit");
		run("Scale...", "x=" + sc + " y=" + sc + " interpolation=None create title=tile2");
		run("RGB Color");
		run("Copy");
		close();
		selectImage("tile");  close();
		selectImage(qcID);
		cx0 = ((s - 1) % cols) * tw;  cy0 = Math.floor((s - 1) / cols) * th;
		makeRectangle(cx0, cy0, tw, th);
		run("Paste");
		run("Select None");
	}
	selectImage(qcID);
	setLineWidth(1);
	for (s = 1; s <= nZ; s++) {
		cx0 = ((s - 1) % cols) * tw;  cy0 = Math.floor((s - 1) / cols) * th;
		// sphere-model ring (magenta) for slices with a positive modelled radius
		if (haveFit == 1) {
			if (sRexp[s] >= 1) {
				setColor(255, 0, 255);
				drawCircleTile(xc, yc, sRexp[s], cx0, cy0, sc, tw, th);
			}
		}
		// per-slice fitted circle (cyan) and ray points
		if (sR[s] > 0) {
			for (j = 0; j < N_ANGLES; j++) {
				f = qcF[s * N_ANGLES + j];
				if (f > 0) {
					if (f == 1) setColor(255, 255, 0); else setColor(255, 40, 40);
					xx = cx0 + (qcX[s * N_ANGLES + j] + 0.5) * sc;
					yy = cy0 + (qcY[s * N_ANGLES + j] + 0.5) * sc;
					if (xx >= cx0 + 1 && xx < cx0 + tw - 2 && yy >= cy0 + 1 && yy < cy0 + th - 2) fillRect(xx - 1, yy - 1, 2, 2);
				}
			}
			setColor(0, 255, 255);
			drawCircleTile(sCx[s], sCy[s], sR[s], cx0, cy0, sc, tw, th);
		}
		// sampled map peaks (green)
		if (sMap[s] == 1) {
			setColor(0, 255, 0);
			for (j = 0; j < N_ANGLES; j += 3) {
				px = mpX[s * N_ANGLES + j];
				if (!isNaN(px)) {
					xx = cx0 + (px + 0.5) * sc;  yy = cy0 + (mpY[s * N_ANGLES + j] + 0.5) * sc;
					if (xx >= cx0 && xx < cx0 + tw - 1 && yy >= cy0 && yy < cy0 + th - 1) fillRect(xx, yy, 1, 1);
				}
			}
		}
		// thick frame in the status colour: readable at a glance even when the tiles are small
		c = stCode[s];
		bw = Math.max(3, Math.round(tw / 40));
		setColor(stR[c], stG[c], stB[c]);
		setLineWidth(bw);
		drawRect(cx0 + Math.floor(bw / 2), cy0 + Math.floor(bw / 2), tw - bw, th - bw);
		setLineWidth(1);
		// label: slice number on a filled box in the status colour, inside the frame; font size scales with the tile
		fs = Math.max(12, Math.min(30, Math.round(tw / 8)));
		setFont("SansSerif", fs, "bold");
		lab = "z" + s;
		lx0 = cx0 + bw;  ly0 = cy0 + bw;
		setColor(stR[c], stG[c], stB[c]);
		fillRect(lx0, ly0, getStringWidth(lab) + 10, fs + 8);
		setColor(0, 0, 0);
		drawString(lab, lx0 + 5, ly0 + fs + 3);
		if (sR[s] > 0 && sOK[s] == 1 && tw >= 150) {         // fitted radius only where the tile is big enough to read it
			fs2 = Math.max(11, fs - 4);
			setFont("SansSerif", fs2, "bold");
			setColor(0, 255, 255);
			drawString("r=" + d2s(sR[s], 1) + "px", lx0 + 5, ly0 + fs + 8 + fs2 + 4);
		}
	}
	// legend strip
	ly = rowsN * th;
	setColor(25, 25, 25);
	fillRect(0, ly, imgW, legendH);
	setFont("SansSerif", legFs, "bold");
	lx = 8;  yy = ly + lineH - 4;
	for (k = 0; k < 4; k++) {
		wk = legFs + 5 + getStringWidth(chipNames[k]) + 18;
		if (lx + wk > imgW && lx > 8) { lx = 8;  yy = yy + lineH; }
		setColor(stR[k], stG[k], stB[k]);
		fillRect(lx, yy - legFs + 2, legFs, legFs);
		setColor(255, 255, 255);
		drawString(chipNames[k], lx + legFs + 5, yy);
		lx = lx + wk;
	}
	setColor(255, 255, 255);
	for (i = 0; i < nSkipLines; i++) {
		yy = yy + lineH;
		drawString(skipLine[i], 8, yy);
	}
	if (mode == 1) { rename("Review: slices"); return qcID; }
	saveAs("PNG", outDir + guvID + "_QC.png");
	close();
}

// draw a circle (centre cx,cy and radius r in crop pixels) inside the QC tile at (tx0,ty0)
function drawCircleTile(cx, cy, r, tx0, ty0, sc, tw, th) {
	nseg = 120;
	px = NaN;  py = NaN;
	for (i = 0; i <= nseg; i++) {
		a = 2 * PI * i / nseg;
		xx = tx0 + (cx + r * Math.cos(a) + 0.5) * sc;
		yy = ty0 + (cy + r * Math.sin(a) + 0.5) * sc;
		inside = (xx >= tx0 && xx < tx0 + tw && yy >= ty0 && yy < ty0 + th);
		if (inside && !isNaN(px)) drawLine(px, py, xx, yy);
		if (inside) { px = xx;  py = yy; } else { px = NaN;  py = NaN; }
	}
}

// ============================================================================
//  small helpers
// ============================================================================
// median of the first n entries of a[] (NaN-free)
function medianOf(a, n) {
	if (n < 1) return NaN;
	b = Array.slice(a, 0, n);
	Array.sort(b);
	if (n % 2 == 1) return b[(n - 1) / 2];
	return 0.5 * (b[n / 2 - 1] + b[n / 2]);
}

// weighted median of v[] with weights w[] (first n entries)
function weightedMedian(v, w, n) {
	vv = Array.slice(v, 0, n);
	ww = Array.slice(w, 0, n);
	rk = Array.rankPositions(vv);
	tot = 0;
	for (i = 0; i < n; i++) tot += ww[i];
	cum = 0;
	for (i = 0; i < n; i++) {
		cum += ww[rk[i]];
		if (cum >= tot / 2) return vv[rk[i]];
	}
	return vv[rk[n - 1]];
}

// least-squares parabola y = qa + qb*z + qc*z^2 through n points (normal equations on centred z).
// Sets qa, qb, qc (globals). Returns 1 on success.

function quadFit(z, y, n) {
	mz = 0;
	for (i = 0; i < n; i++) mz += z[i];
	mz = mz / n;
	S2 = 0;  S3 = 0;  S4 = 0;  T0 = 0;  T1 = 0;  T2 = 0;
	for (i = 0; i < n; i++) {
		u = z[i] - mz;
		S2 += u * u;  S3 += u * u * u;  S4 += u * u * u * u;
		T0 += y[i];  T1 += u * y[i];  T2 += u * u * y[i];
	}
	// [n  0  S2] [a0]   [T0]
	// [0  S2 S3] [b0] = [T1]      (centred: S1 = 0)
	// [S2 S3 S4] [c0]   [T2]
	det = n * (S2 * S4 - S3 * S3) - 0 + S2 * (0 * S3 - S2 * S2);
	if (Math.abs(det) < 1e-9) return 0;
	a0 = (T0 * (S2 * S4 - S3 * S3) + S2 * (T1 * S3 - S2 * T2)) / det;
	b0 = (n * (T1 * S4 - S3 * T2) + T0 * S2 * S3 - S2 * S2 * T1) / det;
	c0 = (n * (S2 * T2 - T1 * S3) - 0 + T0 * (0 * S3 - S2 * S2)) / det;
	// y = a0 + b0*u + c0*u^2 with u = z - mz  ->  expand
	qc = c0;
	qb = b0 - 2 * c0 * mz;
	qa = a0 - b0 * mz + c0 * mz * mz;
	return 1;
}

// replace (or append) the CSV row whose first field equals key; creates the file with header if missing
function upsertCsvRow(path, header, key, line) {
	txt = header + "\n";
	if (File.exists(path)) {
		old = split(File.openAsString(path), "\n\r");
		for (i = 0; i < old.length; i++) {
			if (old[i] != header && !startsWith(old[i], key + ",") && lengthOf(old[i]) > 0) txt = txt + old[i] + "\n";
		}
	}
	txt = txt + line + "\n";
	File.saveString(txt, path);
}

// ============================================================================
//  upgradeLogHeader: if maps_log.csv has an older header (fewer columns), write a backup
//  maps_log_backup_<yyyymmdd-hhmmss>.csv and rewrite the file with the current header; old rows get
//  empty values for the new columns. Stops if the old header is not a prefix of the current one.
// ============================================================================
function upgradeLogHeader(logPath, outDir) {
	if (!File.exists(logPath)) return;
	txt = File.openAsString(logPath);
	ln = split(txt, "\n\r");
	if (ln.length < 1) return;
	if (ln[0] == LOG_HEADER) return;
	if (!startsWith(LOG_HEADER, ln[0] + ",")) exit("maps_log.csv has an unexpected header and cannot be upgraded:\n" + logPath +
		"\nMove or rename it and run again.");
	getDateAndTime(yr, mo, dw, dm, hr, mi, sc, ms);
	stamp = "" + yr + IJ.pad(mo + 1, 2) + IJ.pad(dm, 2) + "-" + IJ.pad(hr, 2) + IJ.pad(mi, 2) + IJ.pad(sc, 2);
	backup = outDir + "maps_log_backup_" + stamp + ".csv";
	File.saveString(txt, backup);
	nNew = lengthOf(LOG_HEADER) - lengthOf(replace(LOG_HEADER, ",", "")) + 1;
	out = LOG_HEADER + "\n";
	for (i = 1; i < ln.length; i++) {
		nf = lengthOf(ln[i]) - lengthOf(replace(ln[i], ",", "")) + 1;
		row = ln[i];
		for (k = nf; k < nNew; k++) row = row + ",";
		out = out + row + "\n";
	}
	File.saveString(out, logPath);
	print("maps_log.csv upgraded to the current header (" + (ln.length - 1) + " rows); backup: " + backup);
}
