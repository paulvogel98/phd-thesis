"""
vnd7_model.py - labels, seed labels and the pre-classifier for the review app.

Three independent targets, each a RandomForest on the features of vnd7_features:
    viability  live | dead                                  (Evans blue)
    wall       patterned | patterned_blobs (= pattern + irregular) | irregular (no pattern) | diffuse | none | artefact
    inside     0 | 1      signal / blobs INSIDE the cell
"""
import csv
import datetime
import hashlib
import os
import random
from collections import Counter

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_predict

import vnd7_features as vf

HERE = os.path.dirname(os.path.abspath(__file__))
VIAB = ["live", "dead"]
# ids are stored in labels.csv - never rename them (patterned_blobs = "pattern + irregular deposits")
WALL = ["patterned", "patterned_blobs", "irregular", "diffuse", "none", "artefact"]
WALL_TEXT = {"patterned": "PATTERNED", "patterned_blobs": "PATTERN + IRREGULAR", "irregular": "IRREGULAR (NO PATTERN)",
             "diffuse": "DIFFUSE / NO PATTERN",
             "none": "NO WALL SIGNAL", "artefact": "ARTEFACT"}
WALL_SHORT = {"patterned": "PAT", "patterned_blobs": "PAT+IRR", "irregular": "IRR", "diffuse": "DIFF", "none": "NONE", "artefact": "ARTEF"}
LABEL_COLS = ["path", "viability", "wall", "inside", "source", "pred_viability", "pred_wall", "pred_inside",
              "conf_viability", "conf_wall", "conf_inside", "pred_shown", "t_s", "stamp"]
MIN_LABELS_TO_TRAIN = 60
RETRAIN_EVERY = 40
HIDDEN_FRACTION = 10          # 1 in N cells is shown with the prediction hidden

# labelled by hand in test_scoring (those files are copies of these carved cells)
SEEDS = {
    "01_Mock_1+DEX__Capture_13__cell01.tif": ("dead", "patterned_blobs", 0),
    "01_Mock_1+DEX__Capture_18__cell03.tif": ("dead", "patterned", 0),
    "01_Mock_1+DEX__Capture_13__cell12.tif": ("dead", "patterned", 0),
    "01_Mock_1+DEX__Capture_21__cell01.tif": ("dead", "patterned", 0),
    "01_Mock_1+DEX__Capture_27__cell11.tif": ("dead", "none", 1),        # signal inside only
    "01_Mock_1+DEX__Capture_23__cell19.tif": ("dead", "none", 0),
    "01_Mock_1+DEX__Capture_29__cell08.tif": ("dead", "diffuse", 0),
    "01_Mock_1+DEX__Capture_21__cell12.tif": ("dead", "artefact", 0),    # signal from neighbour
    "live_-vnd7_no-cw-signal.tif": ("live", "none", 0),
}


def load_features(path=None):
    df = pd.read_csv(path or os.path.join(HERE, "features.csv")).set_index("path", drop=False)
    return df


def feature_matrix(df):
    return df[vf.feature_keys()].astype(float).fillna(-1.0).values


def is_hidden(path):
    """deterministic ~10 % of the cells are shown WITHOUT the prediction (agreement check)"""
    return int(hashlib.md5(("vnd7" + path).encode()).hexdigest(), 16) % HIDDEN_FRACTION == 0


# --------------------------------------------------------------------- labels
def labels_path(workdir):
    return os.path.join(workdir, "labels.csv")


def load_labels(workdir):
    p = labels_path(workdir)
    out = {}
    if os.path.exists(p):
        for r in pd.read_csv(p, dtype=str).fillna("").to_dict("records"):
            out[r["path"]] = r                       # later rows win
    return out


def load_prior(workdir):
    """labels of earlier review passes (labels_archive_*.csv, written by reset_review.py).
    They keep training the model; labels of the current pass override them cell by cell."""
    out = {}
    for name in sorted(os.listdir(workdir)):
        if name.startswith("labels_archive_") and name.endswith(".csv"):
            for r in pd.read_csv(os.path.join(workdir, name), dtype=str).fillna("").to_dict("records"):
                out[r["path"]] = r                   # later archive / later row wins
    return out


def append_label(workdir, row):
    p = labels_path(workdir)
    new = not os.path.exists(p)
    with open(p, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=LABEL_COLS)
        if new:
            w.writeheader()
        w.writerow({k: row.get(k, "") for k in LABEL_COLS})


def ensure_seeds(workdir, paths, labels):
    names = {os.path.basename(p): p for p in paths}
    for base, (v, w, i) in SEEDS.items():
        p = names.get(base)
        if p and p not in labels:
            row = dict(path=p, viability=v, wall=w, inside=str(i), source="seed",
                       stamp=datetime.datetime.now().isoformat(timespec="seconds"))
            append_label(workdir, row)
            labels[p] = row


def get_order(workdir, paths):
    """fixed random review order, saved so that sessions resume in the same order"""
    p = os.path.join(workdir, "review_order.csv")
    order = []
    if os.path.exists(p):
        have = set(paths)
        order = [x.strip() for x in open(p).read().splitlines() if x.strip() in have]
    seen = set(order)
    new = [x for x in paths if x not in seen]
    if new:
        random.Random().shuffle(new)
        order += new
        with open(p, "w") as fh:
            fh.write("\n".join(order) + "\n")
    return order


# ---------------------------------------------------------------------- model
def _rf(n=300):
    return RandomForestClassifier(n_estimators=n, class_weight="balanced_subsample", min_samples_leaf=1,
                                  n_jobs=-1, random_state=0)


def train(feat, labels):
    """-> (models, info, predictions) ; predictions is a dict of arrays aligned with feat.index"""
    X = feature_matrix(feat)
    idx = {p: i for i, p in enumerate(feat.index)}
    rows = [(idx[p], r) for p, r in labels.items() if p in idx]
    models, info = {}, {}
    ii = np.array([i for i, _ in rows])
    for target, classes in (("viability", VIAB), ("wall", WALL), ("inside", ["0", "1"])):
        y = np.array([r.get(target, "") for _, r in rows])
        ok = np.isin(y, classes)
        yy, XX = y[ok], X[ii[ok]]
        counts = Counter(yy)
        if len(counts) < 2 or ok.sum() < 8:
            models[target] = None
            info[target] = dict(n=int(ok.sum()), acc=None, counts=dict(counts))
            continue
        clf = _rf().fit(XX, yy)
        # cross-validated accuracy; classes with a single example cannot be split, leave them out
        cv_ok = np.array([counts[v] >= 2 for v in yy])
        acc = None
        if cv_ok.sum() >= 8 and len(set(yy[cv_ok])) >= 2:
            k = min(5, min(Counter(yy[cv_ok]).values()))
            pr = cross_val_predict(_rf(100), XX[cv_ok], yy[cv_ok],
                                   cv=StratifiedKFold(k, shuffle=True, random_state=0))
            acc = float((pr == yy[cv_ok]).mean())
        models[target] = clf
        info[target] = dict(n=int(ok.sum()), acc=acc, counts=dict(counts))
    return models, info, predict(models, X)


def predict(models, X):
    n = len(X)
    out = {}
    for target in ("viability", "wall", "inside"):
        clf = models.get(target)
        if clf is None:
            out[target] = np.array([""] * n, dtype=object)
            out["conf_" + target] = np.zeros(n)
            continue
        pr = clf.predict_proba(X)
        out[target] = clf.classes_[pr.argmax(1)].astype(object)
        out["conf_" + target] = pr.max(1)
    return out
