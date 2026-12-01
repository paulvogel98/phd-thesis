"""
extract_features.py - run the feature extraction on every carved cell, in parallel.

    python extract_features.py [project_dir]

Reads  <project_dir>/0*_*/*__cell*.tif   (+ test_scoring/live_*.tif as extra seed cells)
Writes <project_dir>/scoring/features.csv       (one row per cell, relative path as key)
       <project_dir>/scoring/features_errors.txt
Re-running only processes cells that are not yet in features.csv (delete the file to redo all).
"""
import csv
import glob
import os
import sys
import time
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import vnd7_features as vf  # noqa: E402

META = ["path", "folder", "condition", "replicate", "series", "cell"]


def _work(args):
    root, rel = args
    try:
        F, _ = vf.analyze(os.path.join(root, rel))
    except Exception as e:  # keep going, log
        return rel, None, repr(e)
    if F is None:
        return rel, None, "not a 2-channel Z-stack"
    return rel, F, None


def list_cells(root):
    rels = []
    for f in sorted(glob.glob(os.path.join(root, "0*_*", "*__cell*.tif"))):
        rels.append(os.path.relpath(f, root).replace("\\", "/"))
    for f in sorted(glob.glob(os.path.join(root, "test_scoring", "live_*.tif"))):
        rels.append(os.path.relpath(f, root).replace("\\", "/"))
    return rels


def main():
    root = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(HERE)
    out = os.path.join(HERE, "features.csv")
    errp = os.path.join(HERE, "features_errors.txt")
    keys = vf.feature_keys()
    done = set()
    if os.path.exists(out):
        with open(out, newline="") as fh:
            done = {r["path"] for r in csv.DictReader(fh)}
    todo = [r for r in list_cells(root) if r not in done]
    print(f"{len(done)} already done, {len(todo)} to do", flush=True)
    if not todo:
        return
    new = not os.path.exists(out)
    t0 = time.time()
    n = 0
    with open(out, "a", newline="") as fh, Pool(max(1, (os.cpu_count() or 2) - 1)) as pool:
        w = csv.writer(fh)
        if new:
            w.writerow(META + keys)
        for rel, F, err in pool.imap_unordered(_work, [(root, r) for r in todo], chunksize=8):
            n += 1
            if F is None:
                with open(errp, "a") as e:
                    e.write(f"{rel}\t{err}\n")
                continue
            meta = vf.parse_name(rel)
            row = [rel, rel.split("/")[0], meta["condition"], meta["replicate"], meta["series"], meta["cell"]]
            row += ["" if F.get(k) is None or F.get(k) != F.get(k) else f"{F[k]:.6g}" for k in keys]
            w.writerow(row)
            if n % 250 == 0:
                fh.flush()
                el = time.time() - t0
                print(f"{n}/{len(todo)}  {el:.0f}s  (~{el / n * (len(todo) - n):.0f}s left)", flush=True)
    print(f"done: {n} cells in {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
