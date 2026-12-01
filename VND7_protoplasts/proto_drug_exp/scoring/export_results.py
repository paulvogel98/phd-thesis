"""
export_results.py - turn the review labels into analysis tables (run AFTER scoring; this un-blinds).

    python export_results.py [--workdir DIR]

Writes into the workdir
    results.csv               one row per labelled cell: condition, replicate, labels, band measurements
    summary_by_condition.csv  counts and fractions per condition x replicate x viability x wall class
    band_summary.csv          band width / gap / pitch per condition x replicate (patterned cells only)
    agreement.txt             human vs model: the cells shown WITHOUT the prediction (blind check)
                              and how often the suggestion was accepted
Only human-confirmed labels are used (grid-accepted counts as confirmed). Cells without a label are
reported, never filled in from the model.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import vnd7_model as vm  # noqa: E402

KEEP = ["band_width_um", "band_gap_um", "band_pitch_um", "band_n_prof", "band_len_um", "band_dens",
        "band_orient", "band_width_iqr", "band_pitch_iqr", "radius_um", "c_p99_snr", "c_r99_50",
        "blob_n", "blob_frac", "e_core_med_snr", "e_wall_over_core"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", default=HERE)
    a = ap.parse_args()
    feat = vm.load_features()
    lab = pd.DataFrame(vm.load_labels(a.workdir).values())
    if lab.empty:
        sys.exit("no labels found in " + a.workdir)
    df = lab.merge(feat.reset_index(drop=True), on="path", how="left", suffixes=("", "_f"))
    df = df[df["folder"] != "test_scoring"].copy()
    n_all = len(feat[feat["folder"] != "test_scoring"])
    print(f"{len(df)} labelled of {n_all} cells ({n_all - len(df)} still unlabelled)")

    cols = ["path", "folder", "condition", "replicate", "series", "cell", "viability", "wall", "inside",
            "source"] + [k for k in KEEP if k in df.columns]
    df[cols].to_csv(os.path.join(a.workdir, "results.csv"), index=False)

    g = (df.groupby(["condition", "replicate", "viability", "wall"]).size().rename("n").reset_index())
    tot = df.groupby(["condition", "replicate", "viability"]).size().rename("n_group").reset_index()
    g = g.merge(tot, on=["condition", "replicate", "viability"])
    g["fraction"] = g["n"] / g["n_group"]
    g.to_csv(os.path.join(a.workdir, "summary_by_condition.csv"), index=False)

    pat = df[df["wall"].isin(["patterned", "patterned_blobs"])].copy()
    for k in ("band_width_um", "band_gap_um", "band_pitch_um"):
        pat[k] = pd.to_numeric(pat[k], errors="coerce")
    b = (pat.groupby(["condition", "replicate"])
         .agg(n_cells=("path", "size"), n_measured=("band_pitch_um", "count"),
              width_um=("band_width_um", "median"), gap_um=("band_gap_um", "median"),
              pitch_um=("band_pitch_um", "median")).reset_index())
    b.to_csv(os.path.join(a.workdir, "band_summary.csv"), index=False)

    lines = []
    hid = df[(df.get("pred_shown", "") == "0") & (df.get("pred_wall", "") != "")]
    if len(hid):
        lines.append(f"cells scored WITHOUT seeing the prediction (blind check): n = {len(hid)}")
        for t in ("viability", "wall", "inside"):
            ok = (hid[t] == hid["pred_" + t]).mean()
            lines.append(f"  agreement model vs human, {t:9s}: {100 * ok:5.1f} %")
    shown = df[df.get("pred_shown", "") == "1"]
    if len(shown):
        vc = shown["source"].value_counts()
        lines.append(f"cells scored with the prediction visible: n = {len(shown)}  " +
                     "  ".join(f"{k}: {v}" for k, v in vc.items()))
    t = pd.to_numeric(df["t_s"], errors="coerce")
    if t.notna().any():
        lines.append(f"median time per single-cell decision: {t[df['source'].isin(['manual', 'accepted', 'overridden'])].median():.1f} s")
    lines.append(f"labels by source: {df['source'].value_counts().to_dict()}")
    txt = "\n".join(lines)
    open(os.path.join(a.workdir, "agreement.txt"), "w").write(txt + "\n")
    print(txt)
    print("written: results.csv, summary_by_condition.csv, band_summary.csv, agreement.txt in", a.workdir)


if __name__ == "__main__":
    main()
