"""Synthetic protoplast z-stacks to test 2_map_projection.ijm / 3_GP_quantification.ijm.

testGP0_s01_GUV01.tif   : hollow sphere, C1 == C2 everywhere  -> GP = 0
testCross_s01_GUV01.tif : same sphere, C1 = 2 x C2 inside a cross-shaped domain on the
                          -x side (longitude 180 deg in the map) -> GP = 1/3 there, 0 elsewhere
testChloro_s01_GUV01.tif: GP0 sphere + 3 round chloroplasts (4.5 um balls) pressed against the
                          inside of the membrane, C2 = 10 x C1 in the chloroplasts
                          (autofluorescence) -> should be masked by the AF mask of macro 2
Geometry/calibration copied from the real crops: 0.284369 um pixels, 2.0 um z-step, 16-bit
(12-bit values), channels C1 ordered, C2 disordered, C3 transmitted light.
"""
import numpy as np, tifffile

PX, DZ, NZ = 0.284369, 2.0, 30          # um, um, slices
R = 20.0                                # sphere radius (diameter 40 um)
NXY = 200                               # 200 px = 56.9 um field
XC = YC = (NXY - 1) / 2 * PX            # centre in um (pixel-centre convention)
ZC = (NZ - 1) / 2 * DZ                  # centre between slices 15 and 16 (z = 29 um)
SIG_XY, SIG_Z = 0.25, 0.8               # PSF sigma (um), lateral / axial
PEAK = 1000.0                           # membrane amplitude (counts)
BG = 5.0                                # constant background, identical in C1 and C2
# cross domain (projected onto the y-z plane, on the x < XC hemisphere)
ARM_L, ARM_W, EDGE = 16.0, 5.0, 0.3     # arm length, arm width, edge softness (um)
# chloroplasts: (longitude deg from +x towards +y, latitude deg), ball diameter, gap to membrane
CHLORO_POS = [(60, 0), (180, 25), (300, -20)]
CHLORO_D, CHLORO_GAP = 4.5, 0.2         # um
CHLORO_C2, CHLORO_RATIO = 2500.0, 10.0  # C2 peak counts; C2 / C1 inside the chloroplast

x = (np.arange(NXY) * PX - XC)[None, :]
y = (np.arange(NXY) * PX - YC)[:, None]
fine = np.arange(-3 * SIG_Z, 3 * SIG_Z + 1e-9, 0.1)      # axial integration offsets
wz = np.exp(-fine**2 / (2 * SIG_Z**2))
wz = wz / wz.sum()

def soft(v):  # smooth step 0->1
    return 1 / (1 + np.exp(-v / EDGE))

def cross_mask(yy, zz, xx):
    h = soft(ARM_W/2 - np.abs(zz)) * soft(ARM_L/2 - np.abs(yy))     # horizontal arm (along y)
    v = soft(ARM_W/2 - np.abs(yy)) * soft(ARM_L/2 - np.abs(zz))     # vertical arm (along z)
    return np.maximum(h, v) * soft(-xx)                             # only on the -x side

def chloro_centres():
    rc = R - CHLORO_GAP - CHLORO_D / 2
    out = []
    for lon, lat in CHLORO_POS:
        lo, la = np.radians(lon), np.radians(lat)
        out.append((rc*np.cos(la)*np.cos(lo), rc*np.cos(la)*np.sin(lo), rc*np.sin(la)))
    return out

def render(with_cross, with_chloro=False):
    c1 = np.zeros((NZ, NXY, NXY)); c2 = np.zeros_like(c1); tl = np.zeros_like(c1)
    af = np.zeros_like(c1)                           # chloroplast signal (blurred, peak ~1)
    cc = chloro_centres() if with_chloro else []
    for s in range(NZ):
        z0 = s * DZ - ZC
        for dz, w in zip(fine, wz):
            z = z0 + dz
            r = np.sqrt(x**2 + y**2 + z**2)
            shell = np.exp(-(r - R)**2 / (2 * SIG_XY**2))
            c2[s] += w * shell
            m = cross_mask(y, z, x) if with_cross else 0.0
            c1[s] += w * shell * (1 + m)             # ordered = 2 x disordered inside the cross
            for bx, by, bz in cc:                    # filled balls with soft edge
                d = np.sqrt((x - bx)**2 + (y - by)**2 + (z - bz)**2)
                af[s] += w * 1 / (1 + np.exp(-(CHLORO_D/2 - d) / SIG_XY))
        rho = np.sqrt(max(R**2 - z0**2, 0.0))        # TL: grey disc of the sphere cross-section
        disc = soft((rho - np.sqrt(x**2 + y**2)) / 1.0) if rho > 0 else 0.0
        tl[s] = 140 + 25 * disc
        for bx, by, bz in cc:                        # chloroplasts darker in TL (in-focus section)
            rb = np.sqrt(max((CHLORO_D/2)**2 - (z0 - bz)**2, 0.0))
            if rb > 0: tl[s] -= 45 * soft(rb - np.sqrt((x - bx)**2 + (y - by)**2))
    norm = PEAK / c2.max()
    c1 = c1 * norm + BG; c2 = c2 * norm + BG
    if cc:
        af = af / af.max()
        c2 += CHLORO_C2 * af; c1 += CHLORO_C2 / CHLORO_RATIO * af
    stack = np.stack([c1, c2, tl], axis=1)          # ZCYX
    return np.clip(np.rint(stack), 0, 4095).astype(np.uint16)

def lut(r, g, b):
    ramp = np.arange(256, dtype=np.uint8)
    return np.stack([ramp * r, ramp * g, ramp * b]).astype(np.uint8)

for name, cr, ch in [("testGP0_s01_GUV01.tif", False, False),
                     ("testCross_s01_GUV01.tif", True, False),
                     ("testChloro_s01_GUV01.tif", False, True)]:
    a = render(cr, ch)
    tifffile.imwrite(name, a, imagej=True, resolution=(1 / PX, 1 / PX),
                     metadata={"axes": "ZCYX", "unit": "micron", "spacing": DZ,
                               "mode": "composite", "loop": False,
                               "LUTs": [lut(0, 1, 0), lut(1, 0, 1), lut(1, 1, 1)],
                               "Ranges": (0, 1100, 0, 1100, 100, 200)})
    print(name, a.shape, "C1 max", a[:, 0].max(), "C2 max", a[:, 1].max(),
          "C1==C2 everywhere:", bool((a[:, 0] == a[:, 1]).all()))
