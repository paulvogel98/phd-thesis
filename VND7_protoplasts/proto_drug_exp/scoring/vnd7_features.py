"""
vnd7_features.py - feature extraction for carved VND7 protoplast cells.

A cell file is a ZCYX uint16 TIFF written by VND7_1b_Carve_Protoplasts.ijm:
channel 1 = CFW (cell wall), channel 2 = Evans blue (EB, dead-cell dye);
everything outside the carved ellipsoid is 0; ImageJ property `equator_slice`
(1-based) marks the equatorial plane.

analyze(path) -> (features: dict, aux: dict)
   features  one number per key (NaN where not measurable)
   aux       arrays for drawing (hemisphere MIP, band skeleton ...), only if want_aux

Design notes
 * Brightness differs hugely between cells (imaging depth, amount of wall), so almost
   every feature is a ratio inside the cell or a signal-to-noise value
   (noise = robust MAD of neighbour-pixel differences, per channel and cell).
 * The camera offset (~450-550) is estimated per cell and channel (1st percentile
   of the voxels inside the ball) and subtracted.
 * Wall pattern is measured on the max projection of ONE hemisphere (front or back,
   whichever is brighter) so the near and far surfaces do not overlap.
"""
import ast
import re

import numpy as np
import tifffile
from scipy import ndimage as ndi
from scipy.signal import find_peaks, peak_widths
from skimage.feature import structure_tensor
from skimage.filters import apply_hysteresis_threshold, gaussian, sato
from skimage.morphology import remove_small_objects, skeletonize

DEFAULT_PX = 0.325          # um / px (fallback if the TIFF has no resolution)
N_SECTORS = 24
BAND_CENTRE_FRAC = 0.35     # bands are measured where dist-from-edge > this * R
                            # (radial position < 0.65 R: limits foreshortening)
PROFILE_HALF_PX = 40        # half length of the profiles across bands (13 um)
PROFILE_STEP = 0.25         # px

_NOISE_CAL = {}


# --------------------------------------------------------------------------- io
def parse_name(path):
    """condition / replicate / series / cell from the carved file name."""
    name = re.split(r"[\\/]", str(path))[-1]
    parts = name[:-4].split("__") if name.lower().endswith(".tif") else name.split("__")
    out = dict(condition="", replicate="", series="", cell="")
    if len(parts) >= 3:
        base = parts[0].replace("+DEX", "")
        m = re.match(r"^(\d+)_(.+)_(\d+)$", base)
        if m:
            out["condition"], out["replicate"] = m.group(2), m.group(3)
        else:
            out["condition"] = base
        out["series"] = parts[1]
        out["cell"] = parts[-1]
    return out


def load_cell(path):
    """-> (a[Z,C,Y,X], px_um, z_um, properties dict) or None if not a 2-channel stack"""
    with tifffile.TiffFile(path) as tf:
        a = tf.asarray()
        ij = tf.imagej_metadata or {}
        xr = tf.pages[0].tags.get("XResolution")
    props = ij.get("Properties", {})
    if isinstance(props, str):
        try:
            props = ast.literal_eval(props)
        except Exception:
            props = {}
    px = DEFAULT_PX
    if xr is not None:
        n, d = xr.value
        if n > 0 and 0.05 < d / n < 3:
            px = d / n
    try:
        zum = float(ij.get("spacing", 2.0))
    except Exception:
        zum = 2.0
    if a.ndim != 4 or a.shape[1] < 2:
        return None
    return a, px, zum, props


# ---------------------------------------------------------------------- helpers
def _masked_gauss(x, m, s):
    mf = m.astype(np.float32)
    num = gaussian(x * mf, s, mode="nearest")
    den = gaussian(mf, s, mode="nearest")
    return np.where(den > 1e-3, num / np.maximum(den, 1e-3), 0).astype(np.float32)


def _noise_sigma(x, ms):
    """robust noise sigma from horizontal neighbour differences inside the mask"""
    d = x[:, :, 1:] - x[:, :, :-1]
    m = ms[:, :, 1:] & ms[:, :, :-1]
    v = d[m]
    if v.size < 50:
        return 1.0
    return max(1.0, float(1.4826 * np.median(np.abs(v - np.median(v))) / np.sqrt(2)))


def _ridge(h_over_noise, foot):
    """band-pass + multi-scale ridge response of a noise-normalised image"""
    x = h_over_noise.astype(np.float32)
    sm = _masked_gauss(x, foot, 0.8)
    flat = (sm - _masked_gauss(x, foot, 8)) * foot
    return flat, sato(flat, sigmas=(1.2, 1.8, 2.5), black_ridges=False, mode="reflect")


def _noise_thresholds():
    """ridge-response thresholds calibrated on pure unit white noise (hysteresis lo / hi)"""
    if not _NOISE_CAL:
        rng = np.random.default_rng(0)
        foot = np.ones((200, 200), bool)
        _, r = _ridge(rng.normal(0, 1, (200, 200)), foot)
        r = r[25:-25, 25:-25]
        _NOISE_CAL["lo"] = float(np.percentile(r, 99.0))
        _NOISE_CAL["hi"] = float(np.percentile(r, 99.9))
    return _NOISE_CAL["lo"], _NOISE_CAL["hi"]


def _count_blobs(img, thr, min_area=4):
    lab, n = ndi.label(img > thr)
    if n == 0:
        return 0, np.zeros(0), lab
    areas = ndi.sum(np.ones_like(lab), lab, range(1, n + 1))
    keep = areas >= min_area
    return int(keep.sum()), areas[keep], lab


# ------------------------------------------------------------------ preparation
def prepare(path):
    r = load_cell(path)
    if r is None:
        return None
    a, px, zum, props = r
    cfw = a[:, 0].astype(np.float32)
    eb = a[:, 1].astype(np.float32)
    nz = cfw.shape[0]
    nzm = (a[:, 0] > 0) | (a[:, 1] > 0)
    ms = np.stack([ndi.binary_fill_holes(s) for s in nzm])
    areas = ms.sum((1, 2))
    try:
        eq = int(props.get("equator_slice")) - 1
        if not 0 <= eq < nz:
            raise ValueError
    except Exception:
        eq = int(np.argmax(areas))
    foot = ndi.binary_fill_holes(ms.any(0))
    C = dict(path=path, a=a, cfw=cfw, eb=eb, ms=ms, foot=foot, areas=areas, eq=eq, nz=nz,
             px=px, zum=zum)
    C["bg_c"] = float(np.percentile(cfw[ms], 1)) if ms.any() else 0.0
    C["bg_e"] = float(np.percentile(eb[ms], 1)) if ms.any() else 0.0
    C["noise_c"] = _noise_sigma(cfw, ms)
    C["noise_e"] = _noise_sigma(eb, ms)
    # better hemisphere for the wall pattern
    front = cfw[: eq + 1].max(0) - C["bg_c"]
    back = cfw[eq:].max(0) - C["bg_c"]
    score = [np.percentile(m[foot], 99) if foot.any() else 0 for m in (front, back)]
    C["hemi"] = int(np.argmax(score))
    C["mip_c"] = (front, back)[C["hemi"]]
    ebf = eb[: eq + 1].max(0) - C["bg_e"]
    ebb = eb[eq:].max(0) - C["bg_e"]
    C["mip_e"] = (ebf, ebb)[C["hemi"]]
    C["dist"] = ndi.distance_transform_edt(foot)
    C["R"] = float(C["dist"].max())
    return C


# ---------------------------------------------------------------- band measuring
def measure_bands(C, want_aux=False):
    """band width / gap / pitch from intensity profiles across the bands"""
    px = C["px"]
    foot, dist, R = C["foot"], C["dist"], C["R"]
    noise = C["noise_c"]
    h = C["mip_c"]
    cen = dist > BAND_CENTRE_FRAC * R
    res = dict(band_len_um=0.0, band_dens=0.0, band_snr=np.nan, band_orient=np.nan, band_n_prof=0,
               band_width_um=np.nan, band_gap_um=np.nan, band_pitch_um=np.nan,
               band_width_iqr=np.nan, band_pitch_iqr=np.nan, band_n_comp=0)
    aux = dict(sk=np.zeros(h.shape, bool), band=np.zeros(h.shape, bool), pts=np.zeros((0, 2)))
    if cen.sum() < 100:
        return (res, aux) if want_aux else res
    lo, hi = _noise_thresholds()
    flat, rid = _ridge(h / noise, foot)
    # noise gate (calibrated on white noise) AND a gate relative to this cell's own
    # strongest ridges, so haze in a bright cell is not mistaken for bands
    q = float(np.percentile(rid[cen], 99))
    band = apply_hysteresis_threshold(rid, max(lo, 0.12 * q), max(hi, 0.3 * q)) & cen
    band = remove_small_objects(band, 12)
    sk = skeletonize(band)
    lab, n = ndi.label(sk, structure=np.ones((3, 3)))
    if n:
        sizes = ndi.sum(sk, lab, range(1, n + 1))
        good = np.where(sizes >= 12)[0] + 1
        sk = np.isin(lab, good)
        res["band_n_comp"] = int(len(good))
    aux["sk"], aux["band"] = sk, band
    if sk.sum() < 10:
        return (res, aux) if want_aux else res
    cen_area_um2 = cen.sum() * px * px
    res["band_len_um"] = float(sk.sum() * px * 1.1)       # ~ skeleton length
    res["band_dens"] = res["band_len_um"] / cen_area_um2
    res["band_snr"] = float(np.median(rid[sk]) / lo)       # ridge strength / white-noise level

    # local orientation (normal to the band) from the structure tensor
    sm1 = gaussian(h, 1.0, mode="nearest")
    Axx, Axy, Ayy = structure_tensor(sm1, sigma=2.0, order="xy", mode="nearest")
    theta = 0.5 * np.arctan2(2 * Axy, Axx - Ayy)           # dominant gradient direction
    ys, xs = np.nonzero(sk)
    th = theta[ys, xs]
    res["band_orient"] = float(np.abs(np.mean(np.exp(2j * th))))   # 1 = all parallel
    sel = np.arange(0, len(ys), 3)
    ys, xs, th = ys[sel], xs[sel], th[sel]
    t = np.arange(-PROFILE_HALF_PX, PROFILE_HALF_PX + 1e-6, PROFILE_STEP)
    nx, ny = np.cos(th), np.sin(th)
    X = xs[:, None] + nx[:, None] * t[None, :]
    Y = ys[:, None] + ny[:, None] * t[None, :]
    prof_img = _masked_gauss(h, foot, 0.7)
    P = ndi.map_coordinates(prof_img, [Y, X], order=1, mode="nearest")
    D = ndi.map_coordinates(dist.astype(np.float32), [Y, X], order=1, mode="nearest")
    ok = D > max(2.0, 0.12 * R)
    ns_p = noise / 2.5
    c0 = len(t) // 2
    W, G, PI = [], [], []
    for i in range(len(ys)):
        okr = ok[i]
        if not okr[c0]:
            continue
        # contiguous valid segment containing the centre
        l = c0
        while l > 0 and okr[l - 1]:
            l -= 1
        r = c0
        while r < len(t) - 1 and okr[r + 1]:
            r += 1
        p = P[i, l:r + 1]
        if len(p) < 24:
            continue
        rng_ = p.max() - p.min()
        prom = max(4 * ns_p, 0.12 * rng_)
        pk, _ = find_peaks(p, prominence=prom)
        if len(pk) == 0:
            continue
        cc = c0 - l
        j = int(np.argmin(np.abs(pk - cc)))
        if abs(pk[j] - cc) > 2 / PROFILE_STEP:
            continue
        wd, _, lips, rips = peak_widths(p, pk, rel_height=0.5)
        W.append(wd[j] * PROFILE_STEP)
        if j + 1 < len(pk):
            PI.append((pk[j + 1] - pk[j]) * PROFILE_STEP)
            G.append((lips[j + 1] - rips[j]) * PROFILE_STEP)
        if j - 1 >= 0:
            PI.append((pk[j] - pk[j - 1]) * PROFILE_STEP)
            G.append((lips[j] - rips[j - 1]) * PROFILE_STEP)
    res["band_n_prof"] = len(W)
    if len(W) >= 5:
        res["band_width_um"] = float(np.median(W) * px)
        res["band_width_iqr"] = float((np.percentile(W, 75) - np.percentile(W, 25)) * px)
    if len(PI) >= 5:
        res["band_pitch_um"] = float(np.median(PI) * px)
        Gp = [g for g in G if g > 0]                     # overlapping neighbours give no gap
        if len(Gp) >= 3:
            res["band_gap_um"] = float(np.median(Gp) * px)
        res["band_pitch_iqr"] = float((np.percentile(PI, 75) - np.percentile(PI, 25)) * px)
    aux["pts"] = np.stack([xs, ys], 1)
    return (res, aux) if want_aux else res


# ------------------------------------------------------------------ main features
def _sector_means(img, mask, cx, cy):
    ys, xs = np.nonzero(mask)
    ang = (np.arctan2(ys - cy, xs - cx) + np.pi) / (2 * np.pi)
    idx = np.minimum((ang * N_SECTORS).astype(int), N_SECTORS - 1)
    s = np.bincount(idx, weights=img[ys, xs], minlength=N_SECTORS)
    c = np.bincount(idx, minlength=N_SECTORS)
    return np.where(c > 0, s / np.maximum(c, 1), 0)


def analyze(path, want_aux=False):
    C = prepare(path)
    if C is None:
        return None
    px, R, foot, dist = C["px"], C["R"], C["foot"], C["dist"]
    nz, eq, ms, areas = C["nz"], C["eq"], C["ms"], C["areas"]
    nc, ne = C["noise_c"], C["noise_e"]
    F = {}
    F["n_z"] = nz
    F["radius_um"] = float(np.sqrt(areas[eq] / np.pi) * px)
    F["hemi"] = C["hemi"]
    F["noise_c"], F["noise_e"] = nc, ne
    F["bg_c"], F["bg_e"] = C["bg_c"], C["bg_e"]

    # ---- CFW on the better-hemisphere MIP -------------------------------------
    h = C["mip_c"]
    ns = nc / 3.54                                    # noise after sigma=1 smoothing
    hs = _masked_gauss(h, foot, 1.0)
    inn = dist > max(2.0, 0.12 * R)
    v = hs[inn]
    if v.size < 50:
        v = hs[foot]
    p50, p90, p99, p995, p999 = [float(np.percentile(v, q)) for q in (50, 90, 99, 99.5, 99.9)]
    eps = ns
    F.update(c_p50_snr=p50 / ns, c_p90_snr=p90 / ns, c_p99_snr=p99 / ns, c_p999_snr=p999 / ns,
             c_r99_50=p99 / max(p50, eps), c_r995_90=p995 / max(p90, eps), c_r999_90=p999 / max(p90, eps),
             c_cv=float(v.std() / max(v.mean(), eps)))
    top = np.sort(v)[::-1]
    F["c_top1_share"] = float(top[: max(1, len(top) // 100)].sum() / max(top.sum(), eps))
    # whole-stack ratio
    vx = C["cfw"][ms] - C["bg_c"]
    F["c3_r999_50"] = float(np.percentile(vx, 99.9) / max(np.percentile(vx, 50), nc))
    F["c3_p99_snr"] = float(np.percentile(vx, 99) / nc)
    # blobs: far brighter than the typical bright wall level
    thr = max(4 * p90, 15 * ns)
    nb, areas_b, lab = _count_blobs(hs, thr)
    F["blob_n"] = nb
    F["blob_frac"] = float(areas_b.sum() / max(inn.sum(), 1)) if nb else 0.0
    F["blob_max_frac"] = float(areas_b.max() / max(inn.sum(), 1)) if nb else 0.0
    if nb:
        bm = hs > thr
        F["blob_central"] = float((bm & (dist > 0.35 * R)).sum() / max(bm.sum(), 1))
    else:
        F["blob_central"] = np.nan
    F["blob_peak_ratio"] = float(hs[inn].max() / max(p90, eps))

    # ---- wall ring + interior on slices around the equator ----------------------
    zsel = [z for z in range(nz) if areas[z] > 0.6 * areas.max()] or [eq]
    wall_c, core_c, wall_e, core_e = [], [], [], []
    for z in zsel:
        dz = ndi.distance_transform_edt(ms[z])
        Rs = dz.max()
        wall = (dz >= 1.5) & (dz <= max(0.25 * Rs, 3))
        core = dz > 0.45 * Rs
        if wall.sum() < 10 or core.sum() < 10:
            continue
        cs = _masked_gauss(C["cfw"][z] - C["bg_c"], ms[z], 1.0)
        es = _masked_gauss(C["eb"][z] - C["bg_e"], ms[z], 1.0)
        wall_c.append(cs[wall]); core_c.append(cs[core])
        wall_e.append(es[wall]); core_e.append(es[core])
    if wall_c:
        wc, cc_, we, ce = map(np.concatenate, (wall_c, core_c, wall_e, core_e))
        F["core_c_p99_snr"] = float(np.percentile(cc_, 99) / ns)
        F["core_c_over_wall"] = float(np.percentile(cc_, 99) / max(np.percentile(wc, 99), ns))
        F["core_c_frac"] = float((cc_ > max(8 * ns, 0.35 * np.percentile(wc, 99))).mean())
        nse = ne / 3.54
        F["e_core_med_snr"] = float(np.median(ce) / nse)
        F["e_core_p90_snr"] = float(np.percentile(ce, 90) / nse)
        F["e_wall_med_snr"] = float(np.median(we) / nse)
        F["e_wall_p90_snr"] = float(np.percentile(we, 90) / nse)
        F["e_wall_over_core"] = float((np.median(we) + nse) / max(np.median(ce) + nse, 0.5 * nse))
        F["e_core_cv"] = float(ce.std() / max(abs(ce.mean()), nse))
        F["e_core_frac"] = float((ce > 5 * nse).mean())
        F["e_core_p99_snr"] = float(np.percentile(ce, 99) / nse)
    else:
        for k in ("core_c_p99_snr core_c_over_wall core_c_frac e_core_med_snr e_core_p90_snr "
                  "e_wall_med_snr e_wall_p90_snr e_wall_over_core e_core_cv e_core_frac e_core_p99_snr").split():
            F[k] = np.nan
    ve = C["eb"][ms] - C["bg_e"]
    F["e3_p99_snr"] = float(np.percentile(ve, 99) / ne)
    F["e3_mean_snr"] = float(ve.mean() / ne)

    # ---- angular coverage of the wall at the equator (neighbour / patchy signal) -----
    z0, z1 = max(0, eq - 1), min(nz, eq + 2)
    eqm = ms[eq]
    dz = ndi.distance_transform_edt(eqm)
    Rs = dz.max()
    ring = (dz >= 1.5) & (dz <= max(0.25 * Rs, 3))
    if ring.sum() > 20:
        cy, cx = ndi.center_of_mass(eqm)
        for tag, arr, bg, nn in (("c", C["cfw"], C["bg_c"], nc), ("e", C["eb"], C["bg_e"], ne)):
            thick = _masked_gauss(arr[z0:z1].max(0) - bg, eqm, 1.0)
            sec = _sector_means(thick, ring, cx, cy)
            s_ns = nn / 3.54
            F[f"{tag}_rim_cov"] = float((sec > max(6 * s_ns, 0.25 * sec.max())).mean())
            F[f"{tag}_rim_cov_abs"] = float((sec > 6 * s_ns).mean())
            F[f"{tag}_rim_share"] = float(sec.max() / max(sec.sum(), 1e-6))
            F[f"{tag}_rim_cv"] = float(sec.std() / max(sec.mean(), s_ns))
    else:
        for tag in "ce":
            for k in ("rim_cov", "rim_cov_abs", "rim_share", "rim_cv"):
                F[f"{tag}_{k}"] = np.nan

    # ---- bands -----------------------------------------------------------------
    out = measure_bands(C, want_aux=want_aux)
    if want_aux:
        bres, baux = out
    else:
        bres, baux = out, None
    F.update(bres)
    if want_aux:
        aux = dict(C=C, band=baux)
        return F, aux
    return F, None


FEATURE_KEYS = None


def feature_keys():
    """ordered numeric feature names used by the classifier (computed from a dry run order)"""
    return [
        "n_z", "radius_um", "hemi", "noise_c", "noise_e",
        "c_p50_snr", "c_p90_snr", "c_p99_snr", "c_p999_snr", "c_r99_50", "c_r995_90", "c_r999_90", "c_cv",
        "c_top1_share", "c3_r999_50", "c3_p99_snr", "blob_n", "blob_frac", "blob_max_frac", "blob_central",
        "blob_peak_ratio", "core_c_p99_snr", "core_c_over_wall", "core_c_frac",
        "e_core_med_snr", "e_core_p90_snr", "e_wall_med_snr", "e_wall_p90_snr", "e_wall_over_core",
        "e_core_cv", "e_core_frac", "e_core_p99_snr", "e3_p99_snr", "e3_mean_snr",
        "c_rim_cov", "c_rim_cov_abs", "c_rim_share", "c_rim_cv",
        "e_rim_cov", "e_rim_cov_abs", "e_rim_share", "e_rim_cv",
        "band_len_um", "band_dens", "band_snr", "band_orient", "band_n_prof", "band_n_comp",
        "band_width_um", "band_gap_um", "band_pitch_um", "band_width_iqr", "band_pitch_iqr",
    ]
