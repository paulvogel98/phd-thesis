"""Max-intensity projections (C1, C2, merge) of the three synthetic test stacks -> max_projections.png.
Run in macro_test/:  python make_max_projections.py"""
import sys, numpy as np, tifffile, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
d = sys.argv[1] if len(sys.argv) > 1 else "."
tests = [("testGP0", "GP0: C1 = C2"), ("testCross", "Cross: C1 = 2 × C2 in cross"), ("testChloro", "Chloro: + 3 chloroplasts")]
PX = 0.284369; VMAX = 1100
fig, axes = plt.subplots(3, 3, figsize=(7.5, 7.8))
for col, (name, title) in enumerate(tests):
    a = tifffile.imread(f"{d}/{name}_s01_GUV01.tif").astype(float)   # Z C Y X
    mp = a.max(axis=0)
    c1, c2 = np.clip(mp[0] / VMAX, 0, 1), np.clip(mp[1] / VMAX, 0, 1)
    merge = np.dstack([c2, c1, c2])
    for row, (img, lab) in enumerate([(c1, "C1 (500–580 nm)"), (c2, "C2 (620–750 nm)"), (merge, "merge")]):
        ax = axes[row, col]
        if img.ndim == 2:
            cm = "Greens_r" if row == 0 else "RdPu_r"
            rgb = np.dstack([img * 0, img, img * 0]) if row == 0 else np.dstack([img, img * 0, img])
            ax.imshow(rgb)
        else:
            ax.imshow(img)
        ax.set_xticks([]); ax.set_yticks([])
        if row == 0: ax.set_title(title, fontsize=9)
        if col == 0: ax.set_ylabel(lab, fontsize=9)
    n = mp.shape[-1]
    axes[2, col].plot([n - 15 - 10 / PX, n - 15], [n - 12, n - 12], color="w", lw=2)   # 10 um bar
axes[2, 0].text(0.97, 0.12, "10 µm", color="w", fontsize=8, ha="right", transform=axes[2, 0].transAxes)
fig.suptitle("Maximum-intensity projections of the synthetic test stacks (same display range, 0–1100)", fontsize=9)
fig.tight_layout()
fig.savefig(f"{d}/max_projections.png", dpi=150, facecolor="white")
print("saved")
