/*
 ===========================================================================================
  MACRO 3 - Plasma-membrane GP and GP homogeneity of protoplasts (Di-4-ANEPPDHQ)
 ===========================================================================================
  README
  ------
  PURPOSE
    Step 3 of 3 of the protoplast PM pipeline (1_crop_GUVs.ijm -> 2_map_projection.ijm -> this).
    Replaces the GUV domain macro (3_domain_quantification.ijm, kept in _GUV_originals/): no GP
    threshold, no phase-separated/homogeneous call, no domain segmentation. For every cell map it
    reports the overall PM GP, how much GP varies over the surface, whether the variation is
    spatially organised (patches) or just pixel noise, and small high-/low-GP spots.

  INPUT  (folder GUV_maps/, written by macro 2; per cell ID such as -DEX_s01_GUV03)
    <ID>_GP.tif              interpolated equal-area GP map, NaN = invalid OR autofluorescence-masked
    <ID>_intensity.tif       I1, I2 (same size)                      -> GP from summed intensities
    <ID>_rows.csv            latitude + pixel area of every map row  -> areas, latitude band
    <ID>_AFmask.tif          (optional) autofluorescence mask        -> masked area in the band, PNG
    <ID>_GP_native.tif + <ID>_rows_native.csv  (one row per z-slice) -> spatial texture (ACF, Moran)
    maps_log.csv             (optional) R_um, composition, flag, review_decision, af_masked_fraction
    Only <ID>_GP.tif files are listed (not _GP_raw / _GP_native).

  LATITUDE BAND
    All statistics use only map rows with |latitude| <= LAT_LIMIT_DEG (default 60 deg): near the
    poles the PM lies flat in the optical section (axially smeared) and the bottom pole touches the
    coverslip. The whole-map values are reported too (columns *_all). The band edges are drawn on
    the PNG. Band coverage can be asymmetric (the top of tall cells is often outside the stack):
    band_lat_top_deg / band_lat_bottom_deg give the latitude range that was really analysed.

  WHAT IS MEASURED (cell_summary.csv, one row per cell; pixels weighted by their membrane area)
    GP_int            (sum I1 - sum I2)/(sum I1 + sum I2) over the valid band pixels  <- primary GP
    GP_mean, GP_median, GP_sd, GP_iqr, GP_p05, GP_p95, GP_skew, GP_kurt_excess   per-pixel GP
                      distribution (area-weighted). GP_cv = GP_sd/|GP_mean| is given but is unstable
                      when GP is near 0 - prefer GP_sd / GP_iqr.
    Per-cell histogram: <ID>_hist.csv (bin HIST_BIN, area and area fraction per bin) for pooling.
    SPATIAL TEXTURE (native map = measured z-slices only; the interpolated rows are NOT independent)
      acf_xi_um       correlation length: distance along the membrane (true arc length on the cell,
                      2*pi*R*cos(lat)/N per pixel) at which the autocorrelation of the GP residuals
                      (GP - row mean) along longitude falls below 1/e. Pure pixel noise gives a value
                      at the optical resolution / ANGLE_BIN smoothing (~0.2-0.4 um); patches give
                      larger values. Full curve: <ID>_acf.csv. acf_at_1um = autocorrelation at 1 um.
      moran_I, moran_z, moran_p   Moran's I of block means (blocks MORAN_BLOCK_UM along the membrane,
                      one row per z-slice; neighbours = adjacent blocks in the same slice (wrapping at
                      0/360 deg) and overlapping blocks in the next slice). z and p from MORAN_NPERM
                      random permutations of the block values (p = one-sided, I higher than random).
                      I ~ moran_E (= -1/(n-1)) = no spatial organisation above the block scale;
                      I > 0 with high z = GP patches of at least ~ block size.
    HOT / COLD SPOTS (interpolated map, band only)
      GP is smoothed NaN-safe (Gaussian SPOT_SIGMA_PX, wrapping at 0/360 deg). Spot pixels: smoothed
      GP > median + SPOT_K_MAD * MAD (high) or < median - SPOT_K_MAD * MAD (low), MAD x 1.4826,
      median/MAD of this cell's band. Connected pieces (4-neighbour, across the seam) with area >=
      SPOT_MIN_AREA_UM2 are spots. Per cell: number, density per 100 um2, area fraction, mean size,
      mean GP of the high / low spots and of the rest of the membrane. Per spot (spots.csv): area,
      equivalent diameter, mean GP (unsmoothed, area-weighted), GP_int, dGP to the cell median,
      longitude / latitude, touches_band_edge, adjacent_to_af (spot touches an autofluorescence-
      masked pixel: low-GP spots with adjacent_to_af = 1 may be chloroplast halo -> check / filter).
      NOTE: with a per-cell MAD threshold some spots appear in any membrane (noise); compare the
      spot numbers BETWEEN conditions, together with acf_xi_um / moran_z, not against zero.

  OUTPUT (folder GUV_GPstats/, sibling of GUV_maps/)
    cell_summary.csv   one row per cell (condition = text before the first "_" of the ID, e.g. +DEX)
    spots.csv          one row per spot
    <ID>_hist.csv      area-weighted GP histogram of the band
    <ID>_acf.csv       distance_um, acf, n_pairs
    <ID>_spots.png     GP map (Fire, same range as macro 2), AF-masked = grey, band edges = white
                       lines, high spots = cyan outline, low spots = green outline
    Rows of a cell that is analysed again replace its old rows.

  TEST_MODE
    TEST_MODE = true: no dialogs. Argument: "<GUV_maps folder>[|lat=60|k=2|minarea=0.2|block=1|skip=0]"
    ImageJ-win64.exe -batch 3_GP_quantification.ijm "C:/x/GUV_maps"
 ===========================================================================================
*/

// ------------------------------------------------------------------ USER PARAMETERS (start dialog)
var TEST_MODE          = false;
var LAT_LIMIT_DEG      = 60;      // statistics only for |latitude| <= this
var HIST_BIN           = 0.01;    // GP histogram bin width
var SPOT_SIGMA_PX      = 1.0;     // Gaussian smoothing (map px) before spot detection
var SPOT_K_MAD         = 2.0;     // spot threshold: median +/- k * MAD of the smoothed band GP
var SPOT_MIN_AREA_UM2  = 0.2;     // smaller connected pieces are not counted
var MORAN_BLOCK_UM     = 1.0;     // block length along the membrane for Moran's I
var MORAN_NPERM        = 199;     // permutations for the Moran z / p
var ACF_MAX_UM         = 3.0;     // autocorrelation computed up to this distance
var ACF_BIN_UM         = 0.05;    // distance bin of the autocorrelation curve
var SKIP_DONE          = false;   // skip cells already in cell_summary.csv
var GP_DISPLAY_MIN     = -0.6;    // PNG display range (same as macro 2)
var GP_DISPLAY_MAX     = 0.6;
var PNG_SCALE          = 3;
var RANDOM_SEED        = 12345;   // permutations are reproducible

// ------------------------------------------------------------------ GLOBAL STATE
var g_N = 0;  var g_H = 0;
var g_gp = newArray(1);  var g_i1 = newArray(1);  var g_i2 = newArray(1);  var g_valid = newArray(1);
var g_af = newArray(1);  var g_haveAF = 0;
var g_rowArea = newArray(1);  var g_rowLat = newArray(1);  var g_band = newArray(1);
var g_R = NaN;  var g_comp = "";  var g_surf = NaN;  var g_flag = "";  var g_rev = "";  var g_afMap = NaN;
// result of wStats()
var s_n = 0;  var s_area = 0;  var s_int = NaN;  var s_mean = NaN;  var s_med = NaN;  var s_sd = NaN;
var s_iqr = NaN;  var s_p05 = NaN;  var s_p95 = NaN;  var s_skew = NaN;  var s_kurt = NaN;
// texture
var t_xi = NaN;  var t_acf1 = NaN;  var t_mI = NaN;  var t_mE = NaN;  var t_mZ = NaN;  var t_mP = NaN;  var t_mN = 0;
// spots
var p_lab = newArray(1);  var p_type = newArray(1);  var p_thrLo = NaN;  var p_thrHi = NaN;  var p_rows = "";
var p_nHi = 0;  var p_nLo = 0;  var p_aHi = 0;  var p_aLo = 0;  var p_gHi = NaN;  var p_gLo = NaN;  var p_gRest = NaN;
var g_argDir = "";

var SUM_HEADER = "cell_id,condition,map_flag,review_decision,R_um,surface_fraction_covered,af_masked_fraction_map," +
	"lat_limit_deg,band_lat_top_deg,band_lat_bottom_deg,band_area_um2,band_af_masked_area_fraction," +
	"GP_int,GP_mean,GP_median,GP_sd,GP_cv,GP_iqr,GP_p05,GP_p95,GP_skew,GP_kurt_excess," +
	"all_area_um2,GP_int_all,GP_mean_all,GP_sd_all," +
	"acf_xi_um,acf_at_1um,moran_block_um,moran_n_blocks,moran_I,moran_E,moran_z,moran_p," +
	"spot_sigma_px,spot_k_mad,spot_min_area_um2,spot_thr_low,spot_thr_high,n_spots_high,n_spots_low," +
	"spots_high_per_100um2,spots_low_per_100um2,area_frac_high,area_frac_low,mean_size_high_um2,mean_size_low_um2," +
	"GP_mean_high_spots,GP_mean_low_spots,GP_mean_nonspot";
var SPOT_HEADER = "cell_id,condition,spot_type,spot_no,area_um2,eq_diameter_um,GP_mean,GP_int,dGP_to_cell_median," +
	"lon_deg,lat_deg,touches_band_edge,adjacent_to_af";

// ================================================================== MAIN
main();

function main() {
	requires("1.53k");
	parseArgs(getArgument());
	if (!TEST_MODE) print("\\Clear");
	print("=== Macro 3: PM GP + homogeneity ===");
	if (TEST_MODE) mapsDir = g_argDir;
	else mapsDir = getDirectory("Choose the GUV_maps folder (made by macro 2)");
	if (mapsDir == "") exit("No folder given.");
	mapsDir = normDir(mapsDir);
	if (!File.isDirectory(mapsDir)) exit("Folder not found:\n" + mapsDir);
	if (!TEST_MODE) {
		Dialog.create("PM GP + homogeneity");
		Dialog.addMessage("Maps: " + mapsDir);
		Dialog.addNumber("LAT_LIMIT_DEG (statistics for |latitude| <=)", LAT_LIMIT_DEG, 0, 5, "deg");
		Dialog.addNumber("HIST_BIN (GP histogram bin)", HIST_BIN, 3, 6, "");
		Dialog.addNumber("SPOT_SIGMA_PX (smoothing before spots)", SPOT_SIGMA_PX, 1, 5, "px");
		Dialog.addNumber("SPOT_K_MAD (median +/- k*MAD)", SPOT_K_MAD, 1, 5, "");
		Dialog.addNumber("SPOT_MIN_AREA_UM2", SPOT_MIN_AREA_UM2, 2, 6, "um2");
		Dialog.addNumber("MORAN_BLOCK_UM (block length)", MORAN_BLOCK_UM, 2, 5, "um");
		Dialog.addNumber("MORAN_NPERM (permutations)", MORAN_NPERM, 0, 6, "");
		Dialog.addNumber("ACF_MAX_UM (autocorrelation up to)", ACF_MAX_UM, 1, 5, "um");
		Dialog.addCheckbox("Skip cells already in cell_summary.csv", SKIP_DONE);
		Dialog.show();
		LAT_LIMIT_DEG = Dialog.getNumber();
		HIST_BIN = Dialog.getNumber();
		SPOT_SIGMA_PX = Dialog.getNumber();
		SPOT_K_MAD = Dialog.getNumber();
		SPOT_MIN_AREA_UM2 = Dialog.getNumber();
		MORAN_BLOCK_UM = Dialog.getNumber();
		MORAN_NPERM = round(Dialog.getNumber());
		ACF_MAX_UM = Dialog.getNumber();
		SKIP_DONE = Dialog.getCheckbox();
	}
	parent = File.getParent(substring(mapsDir, 0, lengthOf(mapsDir) - 1));
	outDir = normDir(parent + File.separator + "GUV_GPstats");
	if (!File.isDirectory(outDir)) File.makeDirectory(outDir);
	print("Maps  : " + mapsDir);
	print("Output: " + outDir);
	random("seed", RANDOM_SEED);

	maps = listGPMaps(mapsDir);
	if (maps.length == 0) exit("No *_GP.tif maps in\n" + mapsDir);
	done = readFirstColumn(outDir + "cell_summary.csv");
	setBatchMode(true);
	nOK = 0;
	for (f = 0; f < maps.length; f++) {
		id = replace(maps[f], "_GP.tif", "");
		skip = false;
		if (SKIP_DONE) { for (q = 0; q < done.length; q++) if (done[q] == id) skip = true; }
		if (skip) { print("[" + (f + 1) + "/" + maps.length + "] " + id + ": already done, skipped"); continue; }
		print("[" + (f + 1) + "/" + maps.length + "] " + id);
		t0 = getTime();
		if (analyseCell(id, mapsDir, outDir) == 1) nOK++;
		run("Close All");
		print("  " + d2s((getTime() - t0) / 1000, 1) + " s");
	}
	setBatchMode(false);
	print("=== finished: " + nOK + " cell(s) analysed ===");
}

// ================================================================== ONE CELL
function analyseCell(id, mapsDir, outDir) {
	if (loadMap(mapsDir, id) == 0) return 0;
	N = g_N;  H = g_H;
	// ---- latitude band
	g_band = newArray(H);
	bTop = NaN;  bBot = NaN;  bFirst = -1;  bLast = -1;
	for (r = 0; r < H; r++) {
		if (Math.abs(g_rowLat[r]) <= LAT_LIMIT_DEG) {
			g_band[r] = 1;
			if (bFirst < 0) bFirst = r;
			bLast = r;
		}
	}
	if (bFirst < 0) { print("  no map row inside |lat| <= " + LAT_LIMIT_DEG + " deg - skipped"); return 0; }
	bTop = g_rowLat[bFirst];  bBot = g_rowLat[bLast];
	// AF-masked area in the band (relative to valid + masked)
	aVal = 0;  aAF = 0;
	for (r = 0; r < H; r++) {
		if (g_band[r] == 1) {
			for (j = 0; j < N; j++) {
				i = r * N + j;
				if (g_valid[i] == 1) aVal += g_rowArea[r];
				else if (g_haveAF == 1) { if (g_af[i] == 1) aAF += g_rowArea[r]; }
			}
		}
	}
	afBand = NaN;
	if (g_haveAF == 1) afBand = aAF / Math.max(aAF + aVal, 1e-12);

	// ---- GP statistics: whole map, then band (band last: s_* used below)
	wStats(0);
	allArea = s_area;  allInt = s_int;  allMean = s_mean;  allSd = s_sd;
	wStats(1);
	if (s_n < 50) { print("  only " + s_n + " valid pixels in the band - skipped"); return 0; }
	cv = NaN;
	if (Math.abs(s_mean) > 1e-9) cv = s_sd / Math.abs(s_mean);
	bandArea = s_area;  bandMed = s_med;
	print("  band " + d2s(bBot, 1) + ".." + d2s(bTop, 1) + " deg, area " + d2s(bandArea, 1) + " um2, GP_int " + d2s(s_int, 3) +
		", mean " + d2s(s_mean, 3) + ", SD " + d2s(s_sd, 3) + ", AF-masked " + d2s(100 * afBand, 1) + " %");
	statTxt = d2s(s_int, 5) + "," + d2s(s_mean, 5) + "," + d2s(s_med, 5) + "," + d2s(s_sd, 5) + "," + d2s(cv, 4) + "," +
		d2s(s_iqr, 5) + "," + d2s(s_p05, 5) + "," + d2s(s_p95, 5) + "," + d2s(s_skew, 4) + "," + d2s(s_kurt, 4);

	// ---- histogram of the band
	writeHist(outDir + id + "_hist.csv");

	// ---- spatial texture on the native map
	texture(mapsDir, id, outDir + id + "_acf.csv");
	print("  texture: xi " + d2s(t_xi, 3) + " um, acf(1 um) " + d2s(t_acf1, 3) + ", Moran I " + d2s(t_mI, 3) + " (E " +
		d2s(t_mE, 3) + ", z " + d2s(t_mZ, 2) + ", p " + d2s(t_mP, 3) + ", " + t_mN + " blocks)");

	// ---- hot / cold spots
	spots(id, bandMed, bFirst, bLast);
	densHi = 100 * p_nHi / bandArea;  densLo = 100 * p_nLo / bandArea;
	sizeHi = NaN;  sizeLo = NaN;
	if (p_nHi > 0) sizeHi = p_aHi / p_nHi;
	if (p_nLo > 0) sizeLo = p_aLo / p_nLo;
	print("  spots: " + p_nHi + " high, " + p_nLo + " low (thr " + d2s(p_thrLo, 3) + " / " + d2s(p_thrHi, 3) + "), area " +
		d2s(100 * p_aHi / bandArea, 2) + " % / " + d2s(100 * p_aLo / bandArea, 2) + " %");
	spotPNG(mapsDir, id, outDir + id + "_spots.png", bFirst, bLast);

	// ---- tables
	row = id + "," + g_comp + "," + g_flag + "," + g_rev + "," + d2s(g_R, 4) + "," + d2s(g_surf, 4) + "," + d2s(g_afMap, 5) + "," +
		d2s(LAT_LIMIT_DEG, 1) + "," + d2s(bTop, 2) + "," + d2s(bBot, 2) + "," + d2s(bandArea, 3) + "," + d2s(afBand, 5) + "," +
		statTxt + "," + d2s(allArea, 3) + "," + d2s(allInt, 5) + "," + d2s(allMean, 5) + "," + d2s(allSd, 5) + "," +
		d2s(t_xi, 4) + "," + d2s(t_acf1, 4) + "," + d2s(MORAN_BLOCK_UM, 3) + "," + t_mN + "," + d2s(t_mI, 5) + "," + d2s(t_mE, 5) + "," +
		d2s(t_mZ, 3) + "," + d2s(t_mP, 4) + "," +
		d2s(SPOT_SIGMA_PX, 2) + "," + d2s(SPOT_K_MAD, 2) + "," + d2s(SPOT_MIN_AREA_UM2, 3) + "," + d2s(p_thrLo, 5) + "," + d2s(p_thrHi, 5) + "," +
		p_nHi + "," + p_nLo + "," + d2s(densHi, 4) + "," + d2s(densLo, 4) + "," + d2s(p_aHi / bandArea, 5) + "," + d2s(p_aLo / bandArea, 5) + "," +
		d2s(sizeHi, 4) + "," + d2s(sizeLo, 4) + "," + d2s(p_gHi, 5) + "," + d2s(p_gLo, 5) + "," + d2s(p_gRest, 5) + "\n";
	csvReplace(outDir + "cell_summary.csv", SUM_HEADER, row, id);
	csvReplace(outDir + "spots.csv", SPOT_HEADER, p_rows, id);
	return 1;
}

// ================================================================== STATISTICS
// area-weighted statistics of the per-pixel GP over the valid pixels (band = 1: band rows only). Sets s_*.
function wStats(band) {
	N = g_N;  H = g_H;
	vals = newArray(N * H);  wts = newArray(N * H);
	n = 0;  sw = 0;  swx = 0;  s1 = 0;  s2 = 0;
	for (r = 0; r < H; r++) {
		use = 1;
		if (band == 1) use = g_band[r];
		if (use == 1 && g_rowArea[r] > 0) {
			a = g_rowArea[r];
			for (j = 0; j < N; j++) {
				i = r * N + j;
				if (g_valid[i] == 1) {
					vals[n] = g_gp[i];  wts[n] = a;  n++;
					sw += a;  swx += a * g_gp[i];
					s1 += a * g_i1[i];  s2 += a * g_i2[i];
				}
			}
		}
	}
	s_n = n;  s_area = sw;
	s_int = NaN;  s_mean = NaN;  s_med = NaN;  s_sd = NaN;  s_iqr = NaN;  s_p05 = NaN;  s_p95 = NaN;  s_skew = NaN;  s_kurt = NaN;
	if (n < 2) return;
	if (s1 + s2 > 0) s_int = (s1 - s2) / (s1 + s2);
	m = swx / sw;
	m2 = 0;  m3 = 0;  m4 = 0;
	for (k = 0; k < n; k++) {
		d = vals[k] - m;
		m2 += wts[k] * d * d;  m3 += wts[k] * d * d * d;  m4 += wts[k] * d * d * d * d;
	}
	m2 /= sw;  m3 /= sw;  m4 /= sw;
	s_mean = m;  s_sd = Math.sqrt(m2);
	if (m2 > 0) { s_skew = m3 / Math.pow(m2, 1.5);  s_kurt = m4 / (m2 * m2) - 3; }
	// weighted quantiles
	v = Array.slice(vals, 0, n);  w = Array.slice(wts, 0, n);
	rk = Array.rankPositions(v);
	qs = newArray(0.05, 0.25, 0.5, 0.75, 0.95);
	qv = newArray(5);
	cum = 0;  qi = 0;
	for (k = 0; k < n && qi < 5; k++) {
		cum += w[rk[k]];
		more = 1;
		while (more == 1) {                     // (no short-circuit && in the macro language)
			more = 0;
			if (qi < 5) { if (cum >= qs[qi] * sw) { qv[qi] = v[rk[k]];  qi++;  more = 1; } }
		}
	}
	while (qi < 5) { qv[qi] = v[rk[n - 1]];  qi++; }
	s_p05 = qv[0];  s_iqr = qv[3] - qv[1];  s_med = qv[2];  s_p95 = qv[4];
}

function writeHist(path) {
	nb = round(2 / HIST_BIN);
	h = newArray(nb);
	tot = 0;
	for (r = 0; r < g_H; r++) {
		if (g_band[r] == 1) {
			for (j = 0; j < g_N; j++) {
				i = r * g_N + j;
				if (g_valid[i] == 1) {
					b = Math.floor((g_gp[i] + 1) / HIST_BIN);
					if (b < 0) b = 0;
					if (b >= nb) b = nb - 1;
					h[b] += g_rowArea[r];  tot += g_rowArea[r];
				}
			}
		}
	}
	txt = "gp_bin_centre,area_um2,area_fraction\n";
	for (b = 0; b < nb; b++) txt = txt + d2s(-1 + (b + 0.5) * HIST_BIN, 4) + "," + d2s(h[b], 5) + "," + d2s(h[b] / Math.max(tot, 1e-12), 6) + "\n";
	File.saveString(txt, path);
}

// ================================================================== TEXTURE (native map)
// Sets t_xi, t_acf1 (autocorrelation along longitude) and t_mI, t_mE, t_mZ, t_mP, t_mN (Moran's I of blocks).
function texture(mapsDir, id, acfPath) {
	t_xi = NaN;  t_acf1 = NaN;  t_mI = NaN;  t_mE = NaN;  t_mZ = NaN;  t_mP = NaN;  t_mN = 0;
	gpPath = mapsDir + id + "_GP_native.tif";  rowsPath = mapsDir + id + "_rows_native.csv";
	if (!File.exists(gpPath) || !File.exists(rowsPath)) {
		print("  texture skipped: " + id + "_GP_native.tif / _rows_native.csv missing (re-run macro 2)");
		return;
	}
	open(gpPath);
	N = getWidth();  Hn = getHeight();
	gn = readImageToArray(N, Hn);
	close();
	lines = readTextLines(rowsPath);
	hdr = split(lines[0], "(,)");
	cL = colIndex(hdr, "latitude_deg");  cS = colIndex(hdr, "slice");
	latN = newArray(Hn);  slN = newArray(Hn);
	k = 0;
	for (i = 1; i < lines.length; i++) {
		if (lines[i] == "") continue;
		f = split(lines[i], "(,)");
		if (k < Hn) { latN[k] = parseFloat(f[cL]);  slN[k] = parseFloat(f[cS]); }
		k++;
	}
	if (k != Hn) { print("  texture skipped: rows_native.csv does not match the native map"); return; }
	R = g_R;

	// ---- autocorrelation along longitude, residuals = GP - row mean, distance = true arc length
	nbin = Math.floor(ACF_MAX_UM / ACF_BIN_UM) + 1;
	sp = newArray(nbin);  cn = newArray(nbin);
	res = newArray(N * Hn);  vres = 0;  nres = 0;
	for (m = 0; m < Hn; m++) {
		if (Math.abs(latN[m]) <= LAT_LIMIT_DEG) {
			sm = 0;  c = 0;
			for (j = 0; j < N; j++) { v = gn[m * N + j];  if (!isNaN(v)) { sm += v;  c++; } }
			if (c >= 10) {
				mu = sm / c;
				for (j = 0; j < N; j++) {
					v = gn[m * N + j];
					res[m * N + j] = NaN;
					if (!isNaN(v)) { res[m * N + j] = v - mu;  vres += (v - mu) * (v - mu);  nres++; }
				}
			} else for (j = 0; j < N; j++) res[m * N + j] = NaN;
		} else for (j = 0; j < N; j++) res[m * N + j] = NaN;
	}
	if (nres > 20 && vres > 0) {
		vres /= nres;
		for (m = 0; m < Hn; m++) {
			if (Math.abs(latN[m]) <= LAT_LIMIT_DEG) {
				pwr = 2 * PI * R * Math.cos(latN[m] * PI / 180) / N;      // true arc length of one pixel in this slice
				Lmax = Math.min(Math.floor(ACF_MAX_UM / pwr), Math.floor(N / 2));
				for (L = 1; L <= Lmax; L++) {
					b = Math.round(L * pwr / ACF_BIN_UM);
					if (b < nbin) {
						for (j = 0; j < N; j++) {
							a1 = res[m * N + j];  a2 = res[m * N + (j + L) % N];
							if (!isNaN(a1)) { if (!isNaN(a2)) { sp[b] += a1 * a2;  cn[b]++; } }
						}
					}
				}
			}
		}
		txt = "distance_um,acf,n_pairs\n0,1," + nres + "\n";
		dPrev = 0;  aPrev = 1;  found = 0;
		for (b = 1; b < nbin; b++) {
			if (cn[b] >= 20) {
				ac = sp[b] / cn[b] / vres;
				d = b * ACF_BIN_UM;
				txt = txt + d2s(d, 3) + "," + d2s(ac, 5) + "," + cn[b] + "\n";
				if (found == 0 && ac < Math.exp(-1)) {
					t_xi = dPrev + (aPrev - Math.exp(-1)) / (aPrev - ac) * (d - dPrev);
					found = 1;
				}
				if (isNaN(t_acf1)) { if (d >= 1.0 - 1e-9) t_acf1 = ac; }
				dPrev = d;  aPrev = ac;
			}
		}
		File.saveString(txt, acfPath);
		if (found == 0) print("  ACF did not drop below 1/e within " + ACF_MAX_UM + " um (acf_xi_um = NaN)");
	}

	// ---- Moran's I of block means
	maxB = 0;
	nbRow = newArray(Hn);  startRow = newArray(Hn);
	for (m = 0; m < Hn; m++) {
		if (Math.abs(latN[m]) <= LAT_LIMIT_DEG) {
			circ = 2 * PI * R * Math.cos(latN[m] * PI / 180);
			nbRow[m] = Math.max(4, Math.round(circ / MORAN_BLOCK_UM));
		}
		startRow[m] = maxB;  maxB += nbRow[m];
	}
	if (maxB < 10) return;
	bv = newArray(maxB);  bOK = newArray(maxB);
	for (m = 0; m < Hn; m++) {
		nb = nbRow[m];
		if (nb > 0) {
			bs = newArray(nb);  bc = newArray(nb);  bt = newArray(nb);
			for (j = 0; j < N; j++) {
				b = Math.floor(j * nb / N);
				bt[b]++;
				v = gn[m * N + j];
				if (!isNaN(v)) { bs[b] += v;  bc[b]++; }
			}
			for (b = 0; b < nb; b++) {
				if (bc[b] >= 0.5 * bt[b] && bc[b] > 0) { bv[startRow[m] + b] = bs[b] / bc[b];  bOK[startRow[m] + b] = 1; }
			}
		}
	}
	// node list (valid blocks) and edges
	node = newArray(maxB);  nN = 0;
	for (i = 0; i < maxB; i++) { node[i] = -1;  if (bOK[i] == 1) { node[i] = nN;  nN++; } }
	if (nN < 10) return;
	x = newArray(nN);
	for (i = 0; i < maxB; i++) if (node[i] >= 0) x[node[i]] = bv[i];
	eA = newArray(8 * maxB);  eB = newArray(8 * maxB);  nE = 0;
	for (m = 0; m < Hn; m++) {
		nb = nbRow[m];
		if (nb > 0) {
			for (b = 0; b < nb; b++) {
				ia = startRow[m] + b;
				if (bOK[ia] == 1) {
					ib = startRow[m] + (b + 1) % nb;                      // same slice, next block (wraps)
					if (bOK[ib] == 1 && ib != ia) { eA[nE] = node[ia];  eB[nE] = node[ib];  nE++; }
					if (m + 1 < Hn) {                                   // next slice (only if it is the adjacent z-slice)
						nb2 = nbRow[m + 1];
						if (nb2 > 0 && Math.abs(slN[m + 1] - slN[m]) == 1) {
							for (c = 0; c < nb2; c++) {
								if (c / nb2 < (b + 1) / nb && b / nb < (c + 1) / nb2) {
									ic = startRow[m + 1] + c;
									if (bOK[ic] == 1 && nE < eA.length) { eA[nE] = node[ia];  eB[nE] = node[ic];  nE++; }
								}
							}
						}
					}
				}
			}
		}
	}
	if (nE < 5) return;
	t_mN = nN;
	t_mE = -1 / (nN - 1);
	t_mI = moranI(x, nN, eA, eB, nE);
	xs = Array.copy(x);
	ps = 0;  pss = 0;  nGE = 0;
	for (p = 0; p < MORAN_NPERM; p++) {
		for (i = nN - 1; i > 0; i--) {                              // Fisher-Yates shuffle
			k = Math.floor(random * (i + 1));
			tmp = xs[i];  xs[i] = xs[k];  xs[k] = tmp;
		}
		Ip = moranI(xs, nN, eA, eB, nE);
		ps += Ip;  pss += Ip * Ip;
		if (Ip >= t_mI) nGE++;
	}
	mp = ps / MORAN_NPERM;
	sdp = Math.sqrt(Math.max(pss / MORAN_NPERM - mp * mp, 0));
	if (sdp > 0) t_mZ = (t_mI - mp) / sdp;
	t_mP = (nGE + 1) / (MORAN_NPERM + 1);
}

function moranI(x, n, eA, eB, nE) {
	mu = 0;
	for (i = 0; i < n; i++) mu += x[i];
	mu /= n;
	den = 0;
	for (i = 0; i < n; i++) den += (x[i] - mu) * (x[i] - mu);
	if (den <= 0) return NaN;
	num = 0;
	for (e = 0; e < nE; e++) num += (x[eA[e]] - mu) * (x[eB[e]] - mu);
	// symmetric binary weights: every edge counted in both directions -> S0 = 2 nE, numerator 2 * num
	return (n / (2 * nE)) * (2 * num) / den;
}

// ================================================================== SPOTS (interpolated map, band)
function spots(id, bandMed, bFirst, bLast) {
	N = g_N;  H = g_H;
	p_rows = "";  p_nHi = 0;  p_nLo = 0;  p_aHi = 0;  p_aLo = 0;  p_gHi = NaN;  p_gLo = NaN;  p_gRest = NaN;
	// NaN-safe Gaussian smoothing with horizontal wrap: tile 3x, blur value*valid and valid, divide
	newImage("V", "32-bit black", 3 * N, H, 1);  vID = getImageID();
	newImage("Wt", "32-bit black", 3 * N, H, 1);  wID = getImageID();
	for (r = 0; r < H; r++) for (j = 0; j < N; j++) {
		i = r * N + j;
		if (g_valid[i] == 1) {
			for (t = 0; t < 3; t++) {
				selectImage(vID);  setPixel(j + t * N, r, g_gp[i]);
				selectImage(wID);  setPixel(j + t * N, r, 1);
			}
		}
	}
	if (SPOT_SIGMA_PX > 0) {
		selectImage(vID);  run("Gaussian Blur...", "sigma=" + SPOT_SIGMA_PX);
		selectImage(wID);  run("Gaussian Blur...", "sigma=" + SPOT_SIGMA_PX);
	}
	smv = newArray(N * H);
	for (r = 0; r < H; r++) for (j = 0; j < N; j++) {
		i = r * N + j;
		smv[i] = NaN;
		if (g_valid[i] == 1) {
			selectImage(wID);  wv = getPixel(j + N, r);
			selectImage(vID);  vv = getPixel(j + N, r);
			if (wv > 1e-6) smv[i] = vv / wv;
		}
	}
	selectImage(vID);  close();
	selectImage(wID);  close();
	// threshold: median +/- k*MAD of the smoothed band values
	tmp = newArray(N * H);  n = 0;
	for (r = bFirst; r <= bLast; r++) if (g_band[r] == 1) for (j = 0; j < N; j++) { v = smv[r * N + j];  if (!isNaN(v)) { tmp[n] = v;  n++; } }
	med = medianOf(tmp, n);
	for (k = 0; k < n; k++) tmp[k] = Math.abs(tmp[k] - med);
	mad = 1.4826 * medianOf(tmp, n);
	p_thrHi = med + SPOT_K_MAD * mad;  p_thrLo = med - SPOT_K_MAD * mad;
	cls = newArray(N * H);                                             // 1 = high candidate, 2 = low candidate
	for (r = 0; r < H; r++) {
		if (g_band[r] == 1) {
			for (j = 0; j < N; j++) {
				v = smv[r * N + j];
				if (!isNaN(v)) {
					if (v > p_thrHi) cls[r * N + j] = 1;
					else if (v < p_thrLo) cls[r * N + j] = 2;
				}
			}
		}
	}
	// connected components (4-neighbour, wrap at 0/360 deg), per class
	p_lab = newArray(N * H);  p_type = newArray(1);
	queue = newArray(N * H);
	nLab = 0;  spotNoHi = 0;  spotNoLo = 0;
	sAhi = 0;  sGhi = 0;  sAlo = 0;  sGlo = 0;
	inSpot = newArray(N * H);
	typeOf = newArray(N * H + 1);
	for (i0 = 0; i0 < N * H; i0++) {
		if (cls[i0] > 0 && p_lab[i0] == 0) {
			cl = cls[i0];
			nLab++;
			p_lab[i0] = nLab;
			qh = 0;  qt = 0;  queue[qt] = i0;  qt++;
			while (qh < qt) {
				i = queue[qh];  qh++;
				r = Math.floor(i / N);  j = i - r * N;
				for (d = 0; d < 4; d++) {
					rr = r;  jj = j;
					if (d == 0) jj = (j + 1) % N;
					if (d == 1) jj = (j - 1 + N) % N;
					if (d == 2) rr = r + 1;
					if (d == 3) rr = r - 1;
					if (rr >= 0 && rr < H) {
						ii = rr * N + jj;
						if (cls[ii] == cl && p_lab[ii] == 0) { p_lab[ii] = nLab;  queue[qt] = ii;  qt++; }
					}
				}
			}
			// measure this component (pixels = queue[0..qt-1])
			area = 0;  sg = 0;  s1 = 0;  s2 = 0;  sx = 0;  sy = 0;  sl = 0;  edge = 0;  adjAF = 0;
			for (q = 0; q < qt; q++) {
				i = queue[q];  r = Math.floor(i / N);  j = i - r * N;
				a = g_rowArea[r];
				area += a;  sg += a * g_gp[i];  s1 += a * g_i1[i];  s2 += a * g_i2[i];
				th = 2 * PI * (j + 0.5) / N;
				sx += a * Math.cos(th);  sy += a * Math.sin(th);  sl += a * g_rowLat[r];
				if (r == bFirst || r == bLast) edge = 1;
				if (g_haveAF == 1) {
					for (d = 0; d < 4; d++) {
						rr = r;  jj = j;
						if (d == 0) jj = (j + 1) % N;
						if (d == 1) jj = (j - 1 + N) % N;
						if (d == 2) rr = r + 1;
						if (d == 3) rr = r - 1;
						if (rr >= 0 && rr < H) { if (g_af[rr * N + jj] == 1) adjAF = 1; }
					}
				}
			}
			if (area >= SPOT_MIN_AREA_UM2) {
				gmean = sg / area;
				gint = NaN;
				if (s1 + s2 > 0) gint = (s1 - s2) / (s1 + s2);
				lon = Math.atan2(sy, sx) * 180 / PI;
				if (lon < 0) lon += 360;
				if (cl == 1) { spotNoHi++;  no = spotNoHi;  tn = "high";  sAhi += area;  sGhi += sg; }
				else { spotNoLo++;  no = spotNoLo;  tn = "low";  sAlo += area;  sGlo += sg; }
				typeOf[nLab] = cl;
				for (q = 0; q < qt; q++) inSpot[queue[q]] = 1;
				p_rows = p_rows + id + "," + g_comp + "," + tn + "," + no + "," + d2s(area, 4) + "," + d2s(2 * Math.sqrt(area / PI), 4) + "," +
					d2s(gmean, 5) + "," + d2s(gint, 5) + "," + d2s(gmean - bandMed, 5) + "," + d2s(lon, 2) + "," + d2s(sl / area, 2) + "," +
					edge + "," + adjAF + "\n";
			} else {
				typeOf[nLab] = 0;                                     // too small: not a spot
			}
		}
	}
	p_type = typeOf;
	p_nHi = spotNoHi;  p_nLo = spotNoLo;  p_aHi = sAhi;  p_aLo = sAlo;
	if (sAhi > 0) p_gHi = sGhi / sAhi;
	if (sAlo > 0) p_gLo = sGlo / sAlo;
	ar = 0;  sg = 0;
	for (r = 0; r < H; r++) if (g_band[r] == 1) for (j = 0; j < N; j++) {
		i = r * N + j;
		if (g_valid[i] == 1 && inSpot[i] == 0) { ar += g_rowArea[r];  sg += g_rowArea[r] * g_gp[i]; }
	}
	if (ar > 0) p_gRest = sg / ar;
}

// GP map PNG with AF mask (grey), band edges (white lines) and spot outlines (high = cyan, low = green)
function spotPNG(mapsDir, id, path, bFirst, bLast) {
	N = g_N;  H = g_H;  sc = PNG_SCALE;
	newImage("png", "32-bit black", N, H, 1);
	for (r = 0; r < H; r++) for (j = 0; j < N; j++) setPixel(j, r, g_gp[r * N + j]);
	run("Scale...", "x=" + sc + " y=" + sc + " interpolation=None create title=pngz");
	zID = getImageID();
	setMinAndMax(GP_DISPLAY_MIN, GP_DISPLAY_MAX);
	run("8-bit");
	run("Fire");
	run("RGB Color");
	selectImage(zID);
	if (g_haveAF == 1) {
		setColor(128, 128, 128);
		for (r = 0; r < H; r++) for (j = 0; j < N; j++) if (g_af[r * N + j] == 1) fillRect(j * sc, r * sc, sc, sc);
	}
	for (r = 0; r < H; r++) for (j = 0; j < N; j++) {
		i = r * N + j;
		L = p_lab[i];
		if (L > 0) {
			ty = p_type[L];
			if (ty > 0) {
				bnd = 0;
				if (p_lab[r * N + (j + 1) % N] != L) bnd = 1;
				if (p_lab[r * N + (j - 1 + N) % N] != L) bnd = 1;
				if (r + 1 >= H) bnd = 1; else if (p_lab[(r + 1) * N + j] != L) bnd = 1;
				if (r - 1 < 0) bnd = 1; else if (p_lab[(r - 1) * N + j] != L) bnd = 1;
				if (bnd == 1) {
					if (ty == 1) setColor(0, 255, 255); else setColor(0, 255, 0);
					fillRect(j * sc, r * sc, sc, sc);
				}
			}
		}
	}
	setColor(255, 255, 255);
	setLineWidth(1);
	drawLine(0, bFirst * sc, N * sc - 1, bFirst * sc);
	drawLine(0, (bLast + 1) * sc - 1, N * sc - 1, (bLast + 1) * sc - 1);
	saveAs("PNG", path);
	close();
	if (isOpen("png")) { selectImage("png");  close(); }
}

// ================================================================== INPUT
function loadMap(mapsDir, id) {
	gpPath = mapsDir + id + "_GP.tif";
	rowsPath = mapsDir + id + "_rows.csv";
	intPath = mapsDir + id + "_intensity.tif";
	afPath = mapsDir + id + "_AFmask.tif";
	if (!File.exists(rowsPath)) { print("  missing " + rowsPath);  return 0; }
	if (!File.exists(intPath)) { print("  missing " + intPath);  return 0; }
	open(gpPath);
	g_N = getWidth();  g_H = getHeight();
	getPixelSize(unit, pw, ph);
	g_gp = readImageToArray(g_N, g_H);
	close();
	if (loadRows(rowsPath, g_H) == 0) return 0;
	open(intPath);
	if (getWidth() != g_N || getHeight() != g_H || nSlices < 2) { print("  intensity stack does not match the GP map");  close();  return 0; }
	s1 = 1;  s2 = 2;
	for (s = 1; s <= nSlices; s++) {
		setSlice(s);
		lab = getInfo("slice.label");
		if (lab == "I1") s1 = s;
		if (lab == "I2") s2 = s;
	}
	setSlice(s1);  g_i1 = readImageToArray(g_N, g_H);
	setSlice(s2);  g_i2 = readImageToArray(g_N, g_H);
	close();
	g_valid = newArray(g_N * g_H);
	for (i = 0; i < g_N * g_H; i++) {
		if (!isNaN(g_gp[i])) { if (!isNaN(g_i1[i])) { if (!isNaN(g_i2[i])) g_valid[i] = 1; } }
	}
	g_haveAF = 0;  g_af = newArray(g_N * g_H);
	if (File.exists(afPath)) {
		open(afPath);
		if (getWidth() == g_N && getHeight() == g_H) {
			for (y = 0; y < g_H; y++) for (x = 0; x < g_N; x++) if (getPixel(x, y) > 0) g_af[y * g_N + x] = 1;
			g_haveAF = 1;
		}
		close();
	}
	// defaults, then maps_log.csv (columns looked up by name)
	g_comp = id;
	us = indexOf(id, "_");
	if (us > 0) g_comp = substring(id, 0, us);
	g_R = pw * g_N / (2 * PI);
	g_surf = NaN;  g_flag = "";  g_rev = "";  g_afMap = NaN;
	logPath = mapsDir + "maps_log.csv";
	if (File.exists(logPath)) {
		lines = readTextLines(logPath);
		hdr = split(lines[0], "(,)");
		cId = colIndex(hdr, "guv_id");  cComp = colIndex(hdr, "composition");  cR = colIndex(hdr, "R_um");
		cSf = colIndex(hdr, "surface_fraction_covered");  cF = colIndex(hdr, "flag");  cRv = colIndex(hdr, "review_decision");
		cAF = colIndex(hdr, "af_masked_fraction");
		for (i = 1; i < lines.length; i++) {
			f = split(lines[i], "(,)");
			if (cId < 0 || f.length <= cId) continue;
			if (f[cId] != id) continue;
			if (cComp >= 0 && cComp < f.length) { if (f[cComp] != "") g_comp = f[cComp]; }
			if (cR >= 0 && cR < f.length) { v = parseFloat(f[cR]);  if (!isNaN(v)) g_R = v; }
			if (cSf >= 0 && cSf < f.length) g_surf = parseFloat(f[cSf]);
			if (cF >= 0 && cF < f.length) g_flag = f[cF];
			if (cRv >= 0 && cRv < f.length) g_rev = f[cRv];
			if (cAF >= 0 && cAF < f.length) g_afMap = parseFloat(f[cAF]);
		}
	}
	return 1;
}

// rows.csv -> g_rowArea, g_rowLat (one entry per map row). 1 = ok.
function loadRows(path, nRows) {
	lines = readTextLines(path);
	if (lines.length < 2) { print("  rows.csv is empty: " + path);  return 0; }
	hdr = split(lines[0], "(,)");
	cA = colIndex(hdr, "pixel_area_um2");  cL = colIndex(hdr, "latitude_deg");
	if (cA < 0 || cL < 0) { print("  rows.csv lacks pixel_area_um2 / latitude_deg: " + path);  return 0; }
	g_rowArea = newArray(nRows);  g_rowLat = newArray(nRows);
	n = 0;
	for (i = 1; i < lines.length; i++) {
		if (lines[i] == "") continue;
		f = split(lines[i], "(,)");
		if (n < nRows) { g_rowArea[n] = Math.max(0, parseFloat(f[cA]));  g_rowLat[n] = parseFloat(f[cL]); }
		n++;
	}
	if (n != nRows) { print("  rows.csv has " + n + " rows but the map has " + nRows);  return 0; }
	return 1;
}

// ================================================================== HELPERS
function medianOf(a, n) {
	if (n < 1) return NaN;
	b = Array.slice(a, 0, n);
	Array.sort(b);
	if (n % 2 == 1) return b[(n - 1) / 2];
	return 0.5 * (b[n / 2 - 1] + b[n / 2]);
}

function colIndex(hdr, name) {
	for (i = 0; i < hdr.length; i++) if (String.trim(hdr[i]) == name) return i;
	return -1;
}

function readImageToArray(w, h) {
	a = newArray(w * h);
	for (y = 0; y < h; y++) for (x = 0; x < w; x++) a[x + y * w] = getPixel(x, y);
	return a;
}

function readTextLines(path) {
	txt = File.openAsString(path);
	txt = replace(txt, "\r", "");
	return split(txt, "\n");
}

function readFirstColumn(path) {
	ids = newArray(0);
	if (!File.exists(path)) return ids;
	lines = readTextLines(path);
	for (i = 1; i < lines.length; i++) {
		p = indexOf(lines[i], ",");
		if (p > 0) ids = Array.concat(ids, substring(lines[i], 0, p));
	}
	return ids;
}

// header + all old rows except those of key + newRows ("\n"-terminated). A file with another header is
// backed up (<name>_backup_<stamp>.csv) and rewritten with the new header (old rows kept as they are).
function csvReplace(path, header, newRows, key) {
	out = header + "\n";
	if (File.exists(path)) {
		lines = readTextLines(path);
		if (lines.length > 0) {
			if (lines[0] != header) {
				getDateAndTime(yr, mo, dw, dd, hh, mi, ss, ms);
				stamp = "" + yr + IJ.pad(mo + 1, 2) + IJ.pad(dd, 2) + "-" + IJ.pad(hh, 2) + IJ.pad(mi, 2) + IJ.pad(ss, 2);
				bak = substring(path, 0, lastIndexOf(path, ".csv")) + "_backup_" + stamp + ".csv";
				File.saveString(File.openAsString(path), bak);
				print("  header of " + File.getName(path) + " changed; backup: " + File.getName(bak));
			}
		}
		for (i = 1; i < lines.length; i++) {
			if (lines[i] == "") continue;
			if (startsWith(lines[i], key + ",")) continue;
			out = out + lines[i] + "\n";
		}
	}
	File.saveString(out + newRows, path);
}

function listGPMaps(dir) {
	all = getFileList(dir);
	maps = newArray(0);
	for (i = 0; i < all.length; i++) if (endsWith(all[i], "_GP.tif")) maps = Array.concat(maps, all[i]);
	Array.sort(maps);
	return maps;
}

function normDir(p) {
	p = replace(p, "\\", "/");
	if (!endsWith(p, "/")) p = p + "/";
	return p;
}

// "folder|key=value|..." ; a plain folder path works too
function parseArgs(a) {
	g_argDir = a;
	if (indexOf(a, "|") >= 0) {
		parts = split(a, "|");
		g_argDir = parts[0];
		for (i = 1; i < parts.length; i++) {
			e = indexOf(parts[i], "=");
			if (e < 1) continue;
			key = substring(parts[i], 0, e);
			val = parseFloat(substring(parts[i], e + 1));
			if (key == "lat") LAT_LIMIT_DEG = val;
			if (key == "k") SPOT_K_MAD = val;
			if (key == "minarea") SPOT_MIN_AREA_UM2 = val;
			if (key == "block") MORAN_BLOCK_UM = val;
			if (key == "skip") SKIP_DONE = (val == 1);
		}
	}
}
