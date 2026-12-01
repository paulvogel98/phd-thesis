"""
vnd7_render.py - display images of one cell (numpy only, no Qt).

Runs in worker PROCESSES of the review app: reading OneDrive-backed files from threads of a
process that also runs the Qt message loop crashed on Windows (COM error 0x8001010d).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vnd7_features as vf  # noqa: E402


def render_cell(root, rel):
    """-> dict(stack[Z,H,W,3] uint8 composite, mip_c, mip_e RGB uint8, eq, nz, hemi)"""
    C = vf.prepare(os.path.join(root, rel))
    cfw = C["cfw"] - C["bg_c"]
    eb = C["eb"] - C["bg_e"]
    ms, foot = C["ms"], C["foot"]
    nc, ne = C["noise_c"], C["noise_e"]
    # per-cell display scaling; the floor (12 x noise) keeps empty cells dark instead of
    # stretching their noise into fake structure
    hi_c = max(float(np.percentile(cfw[ms], 99.8)), 12 * nc)
    hi_e = max(float(np.percentile(eb[ms], 99.8)), 12 * ne)

    def norm(x, hi):
        return np.clip(x / hi, 0, 1) ** 0.75

    ncs, nes = norm(cfw, hi_c), norm(eb, hi_e)
    stack = np.stack([nes, ncs, np.clip(ncs + nes, 0, 1)], -1)          # CFW cyan + EB magenta
    stack = (stack * 255).astype(np.uint8)
    stack[~ms] = 0
    mc = norm(C["mip_c"], max(float(np.percentile(C["mip_c"][foot], 99.8)), 12 * nc))
    mc[~foot] = 0
    mip_c = (np.stack([mc, mc, mc], -1) * 255).astype(np.uint8)
    me = norm(C["mip_e"], max(float(np.percentile(C["mip_e"][foot], 99.8)), 12 * ne))
    me[~foot] = 0
    mip_e = (np.stack([me, np.zeros_like(me), me], -1) * 255).astype(np.uint8)
    return dict(stack=stack, mip_c=mip_c, mip_e=mip_e, eq=C["eq"], nz=C["nz"], hemi=C["hemi"])


def band_overlay(root, rel):
    """-> (feature dict incl. band metrics, boolean band-axis mask on the hemisphere MIP)"""
    F, aux = vf.analyze(os.path.join(root, rel), want_aux=True)
    return F, aux["band"]["sk"]
