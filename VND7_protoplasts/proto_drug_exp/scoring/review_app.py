"""
review_app.py - fast, blind, classifier-assisted review of carved VND7 protoplasts.

    python review_app.py [--workdir DIR] [--cols 5 --rows 4]

Two modes
  SINGLE   one cell: CFW max projection of the better hemisphere | composite Z-stack (wheel to scroll)
           | Evans-blue projection.  The window outline is coloured by the (predicted) wall class.
  GRID     one page of cells that the model put in the same group (wall class + viability + signal inside).
           Click a tile that does NOT belong: class checkboxes (wall 1-6, live/dead, inside) open on it - tick the
           correct ones (or hover it and press 1-6 / L / D).  Enter accepts the unmarked tiles and saves the corrected
           ones; a rejected tile without a class goes to the single-cell queue.
           Right-click a tile (or press I over it) flips its SIGNAL INSIDE flag.

Keys (SINGLE)
  Enter / Space   accept what is shown          1-6   wall class (commits)
  L / D           live / dead                   I     toggle "signal inside the cell"
  B               band overlay + measurements   Wheel scroll Z
  Backspace       back one cell (re-label)      S     skip (to the end of the queue)
  U               queue order: random <-> least certain first
  Tab / G         grid mode                     T     retrain now          Esc  quit
Keys (GRID)
  Enter           accept page (unmarked tiles)  click mark / unmark a tile
  Tab / Shift+Tab next / previous group         O     order: most <-> least confident first
  G / Esc         back to single mode

The condition (Mock / drug ...) is never shown. About 10 % of the cells are shown WITHOUT the
prediction; they measure how much you agree with the model on your own.
"""
import argparse
import os
import sys
import time
import datetime
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from PyQt5.QtCore import Qt, QRectF, QTimer
from PyQt5.QtGui import QColor, QFont, QImage, QPainter, QPen, QBrush
from PyQt5.QtWidgets import QApplication, QWidget

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import vnd7_render as vr  # noqa: E402
import vnd7_model as vm  # noqa: E402

WALL_COL = {"patterned": "#009E73", "patterned_blobs": "#E69F00", "irregular": "#F0E442",
            "diffuse": "#56B4E9", "none": "#CC79A7", "artefact": "#9a9a9a"}
VIAB_COL = {"live": "#0072B2", "dead": "#D55E00"}
INSIDE_COL = "#F5A3C7"          # "signal inside" flag (pink, distinct from every wall / viability colour)
BG = QColor("#1b1b1b")
FG = QColor("#e8e8e8")
DIM = QColor("#8a8a8a")


def _excepthook(etype, value, tb):
    """PyQt5 aborts the whole process on an unhandled exception in a slot/paint event;
    print + log it instead so a bug never costs the session (labels are saved immediately)"""
    import traceback
    msg = "".join(traceback.format_exception(etype, value, tb))
    sys.stderr.write(msg)
    try:
        with open(os.path.join(HERE, "review_errors.log"), "a") as fh:
            fh.write(f"--- {datetime.datetime.now().isoformat(timespec='seconds')}\n{msg}")
    except Exception:
        pass


sys.excepthook = _excepthook


def text_on(col):
    c = QColor(col)
    return QColor("#000000") if (0.299 * c.red() + 0.587 * c.green() + 0.114 * c.blue()) > 140 else QColor("#ffffff")


def to_qimage(arr):
    arr = np.ascontiguousarray(arr)
    h, w = arr.shape[:2]
    q = QImage(arr.data, w, h, 3 * w, QImage.Format_RGB888)
    q._buf = arr                       # keep the numpy buffer alive
    return q


# --------------------------------------------------------------------- widget
class Review(QWidget):
    def __init__(self, root, workdir, cols, rows):
        super().__init__()
        self.root, self.workdir, self.gcols, self.grows = root, workdir, cols, rows
        os.makedirs(workdir, exist_ok=True)
        self.setWindowTitle("VND7 review")
        self.setFocusPolicy(Qt.StrongFocus)
        self.setMouseTracking(True)
        # file reading + rendering in worker PROCESSES (see vnd7_render.py), training in another one
        self.pool = ProcessPoolExecutor(max_workers=3)
        self.proc = None
        self.cache, self.futs, self.qcache = {}, {}, {}
        self.band_cache, self.band_futs = {}, {}
        self.feat = vm.load_features()
        self.paths = list(self.feat.index)
        self.labels = vm.load_labels(workdir)
        self.prior = vm.load_prior(workdir)    # earlier pass (archived): trains the model, is not re-shown as done
        if not self.prior:
            vm.ensure_seeds(workdir, self.paths, self.labels)
        self.order = vm.get_order(workdir, self.paths)
        self.pred = None
        self.models, self.info = {}, {}
        self.trained_at = 0
        self.train_fut = None
        self.sent_single = []          # cells sent from the grid to single review (reviewed first)
        self.sort_uncertain = False
        self.show_help = False
        self.gpred = {}
        self.ginside = {}
        self.gfix = {}
        self.hover = (-1, -1)
        self.hits = []                 # (QRectF, action) of the clickable buttons drawn last
        self.mode = "single"
        self.hist = []
        self.msg, self.msg_t = "", 0
        self.z = 0
        self.show_band = False
        self.carry_viab = None
        self.cur = None
        self.st = {}
        # grid
        self.groups, self.gidx, self.gpaths, self.gmarks = [], 0, [], set()
        self.g_desc = True
        self.g_t0 = time.time()
        self.t_show = time.time()
        self.timer = QTimer(self)
        self.timer.timeout.connect(self.tick)
        self.timer.start(60)
        self.start_training()
        self.goto_next()

    # ----------------------------------------------------------------- data
    def n_labelled(self):
        return len(self.labels)

    def queue(self):
        done = set(self.labels)
        q = [p for p in self.sent_single if p not in done]
        qs = set(q)
        rest = [p for p in self.order if p not in done and p not in qs]
        if self.sort_uncertain and self.pred is not None:
            rest.sort(key=lambda p: self.pred_of(p)["conf_wall"])
        return q + rest

    def pred_of(self, p):
        if self.pred is None:
            return None
        i = self.feat.index.get_loc(p)
        P = self.pred
        return dict(viability=P["viability"][i], wall=P["wall"][i], inside=P["inside"][i],
                    conf_viability=float(P["conf_viability"][i]), conf_wall=float(P["conf_wall"][i]),
                    conf_inside=float(P["conf_inside"][i]))

    def shown_pred(self, p):
        """the prediction as the user sees it (None for hidden cells or without model)"""
        pr = self.pred_of(p)
        if pr is None or not pr["wall"] or not pr["viability"] or vm.is_hidden(p):
            return None
        return pr

    def say(self, text):
        self.msg, self.msg_t = text, time.time()

    # ------------------------------------------------------------- training
    def start_training(self):
        labels = {**self.prior, **self.labels}         # this pass overrides the archived earlier pass
        if self.train_fut is not None or len(labels) < vm.MIN_LABELS_TO_TRAIN:
            return
        self.trained_n = self.n_labelled()             # retrain counter counts labels of THIS pass
        if self.proc is None:
            # training runs in its own process: scikit-learn's native thread libraries
            # crash when they share a process with PyQt5 on Windows
            self.proc = ProcessPoolExecutor(max_workers=1)
        self.train_fut = self.proc.submit(vm.train, self.feat, labels)
        self.say(f"training on {len(labels)} labels" + (f" ({len(self.prior)} from the earlier pass)" if self.prior else "") + " ...")

    def poll_training(self):
        f = self.train_fut
        if f is not None and f.done():
            self.train_fut = None
            try:
                self.models, self.info, self.pred = f.result()
                self.trained_at = self.trained_n
                a = self.info
                fmt = lambda k: "-" if a[k]["acc"] is None else f"{a[k]['acc']:.2f}"
                self.say(f"model updated (CV: viability {fmt('viability')}, wall {fmt('wall')}, inside {fmt('inside')})")
                if self.mode == "single" and self.cur and self.cur not in self.labels:
                    self.load_state(self.cur)
            except Exception as e:  # noqa
                self.say(f"training failed: {e!r}")

    # ------------------------------------------------------------ rendering
    def get_render(self, p):
        if p in self.cache:
            return self.cache[p]
        f = self.futs.get(p)
        if f is None:
            self.futs[p] = self.pool.submit(vr.render_cell, self.root, p)
        elif f.done():
            try:
                self.cache[p] = f.result()
            except Exception as e:  # noqa
                self.cache[p] = dict(error=repr(e))
            del self.futs[p]
            if len(self.cache) > 320:
                for k in list(self.cache)[:60]:
                    self.cache.pop(k, None)
                    for kk in [x for x in self.qcache if x[0] == k]:
                        self.qcache.pop(kk, None)
            return self.cache[p]
        return None

    def qimg(self, p, kind, z=0):
        d = self.get_render(p)
        if d is None or "error" in d:
            return None
        key = (p, kind, z)
        q = self.qcache.get(key)
        if q is None:
            arr = d["stack"][z] if kind == "stack" else d[kind]
            q = self.qcache[key] = to_qimage(arr)
        return q

    def prefetch(self, ps):
        for p in ps:
            self.get_render(p)

    def tick(self):
        self.poll_training()
        self.update()

    # ------------------------------------------------------------- single mode
    def goto_next(self):
        q = self.queue()
        if not q:
            self.cur = None
            self.update()
            return
        self.cur = q[0]
        self.load_state(self.cur)
        self.prefetch(q[:6])

    def load_state(self, p):
        self.t_show = time.time()
        self.z = None
        self.show_band = False
        lab = self.labels.get(p)
        pr = self.shown_pred(p)
        if lab:
            self.st = dict(viab=lab["viability"], wall=lab["wall"], inside=lab.get("inside") == "1", conf=None, pred=False)
        elif pr:
            self.st = dict(viab=pr["viability"], wall=pr["wall"], inside=pr["inside"] == "1", conf=pr["conf_wall"], pred=True)
        else:
            self.st = dict(viab=self.carry_viab, wall=None, inside=False, conf=None, pred=False)

    def commit(self, p, viab, wall, inside, t_s, force_source=None):
        pr = self.pred_of(p)
        shown = self.shown_pred(p)
        if force_source:
            src = force_source
        elif shown is None:
            src = "manual"
        else:
            same = shown["viability"] == viab and shown["wall"] == wall and (shown["inside"] == "1") == bool(inside)
            src = "accepted" if same else "overridden"
        row = dict(path=p, viability=viab, wall=wall, inside="1" if inside else "0", source=src,
                   pred_shown="1" if shown else "0", t_s=f"{t_s:.2f}",
                   stamp=datetime.datetime.now().isoformat(timespec="seconds"))
        if pr:
            row.update(pred_viability=pr["viability"], pred_wall=pr["wall"], pred_inside=pr["inside"],
                       conf_viability=f"{pr['conf_viability']:.3f}", conf_wall=f"{pr['conf_wall']:.3f}",
                       conf_inside=f"{pr['conf_inside']:.3f}")
        vm.append_label(self.workdir, row)
        self.labels[p] = row
        self.carry_viab = viab
        n = self.n_labelled()
        if self.train_fut is None and n - self.trained_at >= vm.RETRAIN_EVERY:
            self.start_training()

    def single_commit(self, wall=None):
        st = self.st
        if wall:
            st["wall"] = wall
        if not self.cur or not st.get("wall"):
            self.say("choose a wall class first (1-6)")
            return
        if not st.get("viab"):
            self.say("choose L (live) or D (dead) first")
            return
        self.commit(self.cur, st["viab"], st["wall"], st["inside"], time.time() - self.t_show)
        if not self.hist or self.hist[-1] != self.cur:
            self.hist.append(self.cur)
        self.goto_next()

    # ---------------------------------------------------------------- grid mode
    def build_groups(self):
        self.groups = []
        if self.pred is None:
            return
        done = set(self.labels)
        sent = set(self.sent_single)
        buckets = {}
        for p in self.paths:
            if p in done or p in sent or vm.is_hidden(p):
                continue
            pr = self.pred_of(p)
            if not pr["wall"] or not pr["viability"]:
                continue
            buckets.setdefault((pr["wall"], pr["viability"], pr["inside"] == "1"), []).append((pr["conf_wall"], p))
        self.groups = sorted(buckets.items(), key=lambda kv: -len(kv[1]))
        self.gidx = min(self.gidx, max(0, len(self.groups) - 1))

    def enter_grid(self):
        if self.pred is None:
            self.say(f"no model yet - label {vm.MIN_LABELS_TO_TRAIN} cells first ({self.n_labelled()} so far)")
            return
        self.mode = "grid"
        self.build_groups()
        self.refresh_page()

    def refresh_page(self):
        self.gmarks = set()
        self.gfix = {}                 # rejected tiles: path -> dict(viab, wall, inside) chosen on the tile
        self.ginside = {}              # right-click overrides of the inside flag: path -> bool
        self.g_t0 = time.time()
        if not self.groups:
            self.gpaths = []
            return
        (wall, viab, inside), items = self.groups[self.gidx]
        items = sorted(items, reverse=self.g_desc)
        n = self.gcols * self.grows
        self.gpaths = [p for _, p in items[:n]]
        self.gconf = {p: c for c, p in items[:n]}
        # freeze the predictions of this page: a model update must not change tiles under the cursor
        self.gpred = {p: self.pred_of(p) for p in self.gpaths}
        self.prefetch([p for _, p in items[:n * 2]])

    def grid_accept(self):
        if not self.gpaths:
            return
        dt = (time.time() - self.g_t0) / max(1, len(self.gpaths))
        acc = 0
        fixed = single = 0
        for p in self.gpaths:
            if p in self.gmarks:
                fx = self.gfix.get(p)
                if fx and fx["wall"] and fx["viab"]:       # rejected AND classified on the tile
                    self.commit(p, fx["viab"], fx["wall"], fx["inside"], dt, force_source="corrected_grid")
                    fixed += 1
                else:                                       # rejected, no class chosen -> single view
                    self.sent_single.append(p)
                    single += 1
                continue
            pr = self.gpred[p]
            self.commit(p, pr["viability"], pr["wall"], self.tile_inside(p), dt, force_source="accepted_grid")
            acc += 1
        self.say(f"accepted {acc}, corrected {fixed}" + (f", {single} rejected without a class -> single view" if single else ""))
        self.build_groups()
        self.refresh_page()

    # rejecting a tile opens class checkboxes on it (gfix[path] = the corrected viability / wall / inside)
    def mark_tile(self, p):
        if p in self.gmarks:
            return
        self.gmarks.add(p)
        pr = self.gpred.get(p) or self.pred_of(p)
        self.gfix[p] = dict(viab=pr["viability"], wall=None, inside=self.tile_inside(p))

    def unmark_tile(self, p):
        self.gmarks.discard(p)
        self.gfix.pop(p, None)

    def gfix_set(self, p, field, value=None):
        if field == "unmark":
            self.unmark_tile(p)
            return
        self.mark_tile(p)
        fx = self.gfix[p]
        if field == "inside":
            fx["inside"] = not fx["inside"]
        else:
            fx[field] = value

    def tile_inside(self, p):
        """inside flag a grid tile will get on ACCEPT PAGE: your override, else the model's guess"""
        if p in self.ginside:
            return self.ginside[p]
        pr = self.gpred.get(p) or self.pred_of(p)
        return bool(pr) and pr["inside"] == "1"

    def toggle_tile_inside(self, p):
        if p in self.gmarks:                       # rejected tile: the checkbox row owns the flag
            self.gfix_set(p, "inside")
            return
        self.ginside[p] = not self.tile_inside(p)
        if self.ginside[p] == ((self.gpred.get(p) or self.pred_of(p))["inside"] == "1"):
            del self.ginside[p]        # back to the model's value = no override

    def tile_at(self, x, y):
        for r, p in zip(self.tile_rects(), self.gpaths):
            if r.contains(x, y):
                return p
        return None

    def tile_rects(self):
        W, H = self.width(), self.height()
        top, bottom, m = 56, 40, 10
        gw = (W - 2 * m) / self.gcols
        gh = (H - top - bottom - m) / self.grows
        return [QRectF(m + c * gw + 3, top + r * gh + 3, gw - 6, gh - 6)
                for r in range(self.grows) for c in range(self.gcols)]

    # -------------------------------------------------------------------- input
    def closeEvent(self, e):
        if self.proc is not None:
            self.proc.shutdown(wait=False, cancel_futures=True)
        self.pool.shutdown(wait=False, cancel_futures=True)
        super().closeEvent(e)

    def keyPressEvent(self, e):
        k, txt = e.key(), e.text().lower()
        if txt == "h" or (self.show_help and k == Qt.Key_Escape):
            self.do(("help",))
            return
        if self.show_help:
            self.show_help = False
            return
        if k == Qt.Key_Escape:
            self.do(("single",) if self.mode == "grid" else ("quit",))
            return
        enter = k in (Qt.Key_Return, Qt.Key_Enter, Qt.Key_Space)
        if self.mode == "grid":
            if enter:
                self.do(("accept_page",))
            elif k == Qt.Key_Tab:
                self.do(("group", 1))
            elif k == Qt.Key_Backtab:
                self.do(("group", -1))
            elif txt == "o":
                self.do(("order",))
            elif txt == "i":                           # I while hovering a tile = same as right-click
                p = self.tile_at(*self.hover)
                if p:
                    self.toggle_tile_inside(p)
            elif txt and (txt in "123456" or txt in "ld"):     # hover a tile + key = reject it AND classify it
                p = self.tile_at(*self.hover)
                if p:
                    if txt in "123456":
                        self.gfix_set(p, "wall", vm.WALL[int(txt) - 1])
                    else:
                        self.gfix_set(p, "viab", "live" if txt == "l" else "dead")
            elif txt == "g":
                self.do(("single",))
            elif txt == "t":
                self.do(("train",))
            return
        if enter:
            self.do(("accept",))
        elif txt and txt in "123456":
            self.do(("wall", vm.WALL[int(txt) - 1]))
        elif txt == "l":
            self.do(("viab", "live"))
        elif txt == "d":
            self.do(("viab", "dead"))
        elif txt == "i":
            self.do(("inside",))
        elif txt == "b":
            self.do(("band",))
        elif k == Qt.Key_Backspace:
            self.do(("back",))
        elif txt == "s":
            self.do(("skip",))
        elif txt == "u":
            self.do(("uncertain",))
        elif txt == "t":
            self.do(("train",))
        elif txt == "g" or k == Qt.Key_Tab:
            self.do(("grid",))

    def do(self, a):
        """every action, whether it comes from a key or from a button"""
        kind = a[0]
        if kind == "help":
            self.show_help = not self.show_help
        elif kind == "quit":
            self.close()
        elif kind == "train":
            self.start_training()
        elif kind == "single":
            self.mode = "single"
            self.goto_next()
        elif kind == "grid":
            self.enter_grid()
        elif kind == "accept_page":
            self.grid_accept()
        elif kind == "group":
            if self.groups:
                self.gidx = (self.gidx + a[1]) % len(self.groups)
                self.refresh_page()
        elif kind == "order":
            self.g_desc = not self.g_desc
            self.refresh_page()
        elif kind == "gfix":                       # a checkbox on a rejected grid tile: (gfix, path, field, value)
            if self.mode == "grid" and a[1] in self.gpaths:
                self.gfix_set(a[1], a[2], a[3] if len(a) > 3 else None)
        elif self.mode != "single":
            return
        elif kind == "accept":
            self.single_commit()
        elif kind == "wall":
            self.single_commit(a[1])
        elif kind == "viab":
            self.st["viab"] = a[1]
        elif kind == "inside":
            self.st["inside"] = not self.st.get("inside")
        elif kind == "band" and self.cur:
            self.show_band = not self.show_band
            if self.show_band and self.cur not in self.band_cache and self.cur not in self.band_futs:
                self.band_futs[self.cur] = self.pool.submit(vr.band_overlay, self.root, self.cur)
        elif kind == "back" and self.hist:
            p = self.hist.pop()
            self.cur = p
            self.load_state(p)
        elif kind == "skip" and self.cur:
            self.order = [x for x in self.order if x != self.cur] + [self.cur]
            self.sent_single = [x for x in self.sent_single if x != self.cur]
            self.goto_next()
        elif kind == "uncertain":
            self.sort_uncertain = not self.sort_uncertain
            self.say("queue: least certain first" if self.sort_uncertain else "queue: random order")
            self.goto_next()

    def wheelEvent(self, e):
        if self.mode == "single" and self.cur:
            d = self.get_render(self.cur)
            if d and "stack" in d:
                step = 1 if e.angleDelta().y() < 0 else -1
                z = self.z if self.z is not None else d["eq"]
                self.z = int(np.clip(z + step, 0, d["nz"] - 1))

    def mousePressEvent(self, e):
        x, y = e.pos().x(), e.pos().y()
        if self.show_help:
            self.show_help = False
            return
        if e.button() == Qt.RightButton:               # grid: right-click a tile = flip "signal inside"
            if self.mode == "grid":
                p = self.tile_at(x, y)
                if p:
                    self.toggle_tile_inside(p)
            return
        if e.button() != Qt.LeftButton:
            return
        for r, act in self.hits:
            if r.contains(x, y):
                self.do(act)
                return
        if self.mode == "grid":
            p = self.tile_at(x, y)
            if p:
                if p in self.gmarks:
                    self.unmark_tile(p)
                else:
                    self.mark_tile(p)

    def mouseMoveEvent(self, e):
        x, y = e.pos().x(), e.pos().y()
        self.hover = (x, y)
        over = any(r.contains(x, y) for r, _ in self.hits)
        if not over and self.mode == "grid":
            over = any(r.contains(x, y) for r in self.tile_rects()[:len(self.gpaths)])
        self.setCursor(Qt.PointingHandCursor if over else Qt.ArrowCursor)

    # ------------------------------------------------------------------ painting
    def paintEvent(self, ev):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.fillRect(self.rect(), BG)
        self.hits = []
        if self.mode == "grid":
            self.paint_grid(p)
        else:
            self.paint_single(p)
        self.paint_footer(p)
        if self.show_help:
            self.paint_help(p)
        p.end()

    def font(self, p, size, bold=False):
        f = QFont("Segoe UI", size)
        f.setBold(bold)
        p.setFont(f)

    def pill(self, p, x, y, text, bg, fg=None, h=26, size=10, bold=True, action=None):
        self.font(p, size, bold)
        w = p.fontMetrics().horizontalAdvance(text) + 18
        if action is not None:
            self.hits.append((QRectF(x, y, w, h), action))
        p.setPen(Qt.NoPen)
        p.setBrush(QBrush(QColor(bg)))
        p.drawRoundedRect(QRectF(x, y, w, h), 6, 6)
        p.setPen(QColor(fg) if fg is not None else text_on(bg))
        p.drawText(QRectF(x, y, w, h), Qt.AlignCenter, text)
        return w + 6

    def chip_row(self, p, items, x0, y0, maxw, size=10, h=28):
        """items = (text, bg, fg, gap_before, action); wraps to a new row; returns the y below the last row"""
        self.font(p, size, True)
        fm = p.fontMetrics()
        x, y = x0, y0
        for text, bg, fg, gap, action in items:
            w = fm.horizontalAdvance(text) + 18
            x += gap
            if x + w > x0 + maxw and x > x0:
                x, y = x0, y + h + 6
            self.pill(p, x, y, text, bg, fg, h, size, True, action)
            x += w + 6
        return y + h

    def paint_help(self, p):
        W, H = self.width(), self.height()
        p.fillRect(self.rect(), QColor(0, 0, 0, 215))
        lines = [
            ("CLASSES", None),
            ("PATTERNED", "clear banded secondary-wall pattern on the wall"),
            ("PATTERN + IRREGULAR", "pattern plus excess / irregular wall deposits (far brighter blobs, spots, patches)"),
            ("IRREGULAR (NO PATTERN)", "blobs / irregular deposits but no VND7 band pattern"),
            ("DIFFUSE / NO PATTERN", "CFW on the wall, but weak / patchy / smooth - no clear bands"),
            ("NO WALL SIGNAL", "CFW at noise level on the wall"),
            ("ARTEFACT", "signal belongs to a neighbour / bad cut / cannot be scored"),
            ("SIGNAL INSIDE", "extra CFW signal or blobs INSIDE the cell (independent flag, any class)"),
            ("VIABILITY", "LIVE = Evans blue excluded (ring from outside) ; DEAD = dye inside the cell"),
            ("", None),
            ("KEYS", None),
            ("Enter / Space", "accept what is shown (model suggestion or your edits)"),
            ("1-6", "set wall class AND commit   (L / D set viability, I toggles inside - press these first)"),
            ("B", "band overlay + width / gap / pitch      Wheel: scroll Z"),
            ("Backspace", "go back one cell      S: skip      U: random / least-certain-first      T: retrain"),
            ("G / Tab", "grid of cells the model put in the same group: click wrong ones, Enter accepts the rest"),
            ("Mouse", "every button is clickable. Grid: click a tile = reject it, tick its right class on the tile"),
            ("", "Grid: hover + key 1-6 / L / D = reject + classify; right-click or I = flip INSIDE"),
            ("H", "this help      Esc: quit (everything is saved immediately)"),
        ]
        self.font(p, 12)
        y = 40
        for a, b in lines:
            if b is None:
                self.font(p, 13, True)
                p.setPen(QColor("#ffd166"))
                p.drawText(QRectF(60, y, W - 120, 26), Qt.AlignVCenter, a)
                y += 30
                self.font(p, 12)
                continue
            p.setPen(QColor("#ffffff"))
            self.font(p, 12, True)
            p.drawText(QRectF(60, y, 300, 24), Qt.AlignVCenter, a)
            self.font(p, 12)
            p.setPen(FG)
            p.drawText(QRectF(370, y, W - 420, 24), Qt.AlignVCenter, b)
            y += 26

    def draw_fit(self, p, q, rect):
        if q is None:
            p.setPen(DIM)
            self.font(p, 10)
            p.drawText(rect, Qt.AlignCenter, "loading ...")
            return
        s = min(rect.width() / q.width(), rect.height() / q.height())
        w, h = q.width() * s, q.height() * s
        r = QRectF(rect.x() + (rect.width() - w) / 2, rect.y() + (rect.height() - h) / 2, w, h)
        p.setRenderHint(QPainter.SmoothPixmapTransform, True)
        p.drawImage(r, q)

    def frame(self, p, rect, wall, dashed, width):
        col = QColor(WALL_COL.get(wall, "#ffffff"))
        pen = QPen(col, width)
        pen.setStyle(Qt.DashLine if dashed or not wall else Qt.SolidLine)
        p.setPen(pen)
        p.setBrush(Qt.NoBrush)
        p.drawRect(rect.adjusted(width / 2, width / 2, -width / 2, -width / 2))

    def paint_single(self, p):
        W, H = self.width(), self.height()
        if not self.cur:
            self.font(p, 18)
            p.setPen(FG)
            p.drawText(self.rect(), Qt.AlignCenter, "All cells are labelled.  Run export_results.py")
            return
        st = self.st
        low = st.get("pred") and (st.get("conf") or 0) < 0.6
        self.frame(p, QRectF(0, 0, W, H - 40), st.get("wall"), low, 12)
        d = self.get_render(self.cur)
        top, m = 58, 22
        panel_h = H - 40 - top - 22 - 190
        pw = (W - 2 * m - 20) / 3
        if d and "stack" in d:
            if self.z is None:
                self.z = d["eq"]
            z = int(np.clip(self.z, 0, d["nz"] - 1))
            imgs = [self.qimg(self.cur, "mip_c"), self.qimg(self.cur, "stack", z), self.qimg(self.cur, "mip_e")]
            if self.show_band:
                res = self.band_cache.get(self.cur)
                f = self.band_futs.get(self.cur)
                if res is None and f is not None and f.done():
                    try:
                        res = self.band_cache[self.cur] = f.result()
                    except Exception:
                        res = self.band_cache[self.cur] = (None, None)
                if res and res[1] is not None:
                    arr = d["mip_c"].copy()
                    arr[res[1]] = (255, 40, 40)
                    imgs[0] = to_qimage(arr)
        else:
            z, imgs = 0, [None, None, None]
        titles = ["CFW  (max projection, better half)", None, "Evans blue  (max projection)"]
        for i in range(3):
            r = QRectF(m + i * (pw + 10), top + 22, pw, panel_h)
            p.setPen(DIM)
            self.font(p, 9)
            t = titles[i] or (f"composite  CFW cyan / EB magenta   z {z + 1}/{d['nz']}  (wheel)" if d and "nz" in d else "composite")
            p.drawText(QRectF(r.x(), top, pw, 20), Qt.AlignLeft | Qt.AlignVCenter, t)
            self.draw_fit(p, imgs[i], r)
        # band numbers
        if self.show_band:
            res = self.band_cache.get(self.cur)
            self.font(p, 10)
            p.setPen(QColor("#ff6b6b"))
            if res and res[0]:
                F = res[0]
                f2 = lambda k: "n/a" if F[k] != F[k] else f"{F[k]:.2f}"
                p.drawText(QRectF(m, top + 22 + panel_h + 2, W - 2 * m, 20), Qt.AlignLeft,
                           f"bands: width {f2('band_width_um')} um   gap {f2('band_gap_um')} um   pitch {f2('band_pitch_um')} um   "
                           f"(n={int(F['band_n_prof'])} profiles, red = band axes)")
            else:
                p.drawText(QRectF(m, top + 22 + panel_h + 2, W - 2 * m, 20), Qt.AlignLeft, "bands: measuring ...")
        # state chips (wrap onto a second row in a narrow window)
        items = []
        for key, name in (("live", "[L] LIVE"), ("dead", "[D] DEAD")):
            sel = st.get("viab") == key
            items.append((name, VIAB_COL[key] if sel else "#3a3a3a", "#ffffff" if sel else DIM, 0, ("viab", key)))
        for i, w in enumerate(vm.WALL):
            sel = st.get("wall") == w
            items.append((f"[{i + 1}] {vm.WALL_TEXT[w]}", WALL_COL[w] if sel else "#3a3a3a",
                          text_on(WALL_COL[w]) if sel else DIM, 18 if i == 0 else 0, ("wall", w)))
        sel = st.get("inside")
        items.append(("[I] SIGNAL INSIDE" + ("  ✓" if sel else ""), "#e8e8e8" if sel else "#3a3a3a",
                      QColor("#000000") if sel else DIM, 18, ("inside",)))
        y = self.chip_row(p, items, m, top + 22 + panel_h + 30, W - 2 * m) + 10
        # prediction banner
        self.font(p, 11)
        p.setPen(FG)
        if st.get("pred"):
            msg = f"model suggests: {st['viab'].upper()} · {vm.WALL_TEXT[st['wall']]}" + ("  · INSIDE" if st['inside'] else "") + f"    confidence {st['conf']:.2f}" + ("   (low - look closely)" if low else "")
        elif self.pred is None:
            msg = f"no model yet - label {vm.MIN_LABELS_TO_TRAIN} cells ({self.n_labelled()} so far); press 1-6 to label (L / D first when the viability changes)"
        else:
            msg = "no suggestion for this cell"
        p.drawText(QRectF(m, y, W - 2 * m, 24), Qt.AlignLeft | Qt.AlignVCenter, msg)
        # action buttons
        ready = bool(st.get("wall") and st.get("viab"))
        grey, band_on = "#3a3a3a", self.show_band
        btns = [("ACCEPT & NEXT   [Enter]", "#2e7d32" if ready else grey, "#ffffff" if ready else DIM, 0, ("accept",)),
                ("< BACK", grey, FG, 22, ("back",)),
                ("SKIP >", grey, FG, 0, ("skip",)),
                ("BANDS", "#b03a3a" if band_on else grey, "#ffffff" if band_on else FG, 22, ("band",)),
                ("GRID", grey, FG, 0, ("grid",)),
                ("HELP", grey, FG, 0, ("help",))]
        self.chip_row(p, btns, m, y + 32, W - 2 * m, size=11, h=36)

    def paint_grid(self, p):
        W, H = self.width(), self.height()
        if not self.groups:
            self.font(p, 16)
            p.setPen(FG)
            p.drawText(self.rect(), Qt.AlignCenter, "No predicted groups left (everything is labelled or hidden/sent to single review).  G = back")
            return
        (wall, viab, g_inside), items = self.groups[self.gidx]
        x = 14
        x += self.pill(p, x, 14, f"{viab.upper()}", VIAB_COL[viab], "#fff", 30, 12)
        x += self.pill(p, x, 14, vm.WALL_TEXT[wall], WALL_COL[wall], None, 30, 12)
        if g_inside:
            x += self.pill(p, x, 14, "SIGNAL INSIDE", INSIDE_COL, "#000000", 30, 12)
        gb = [("ACCEPT PAGE  [Enter]", "#2e7d32", "#ffffff", ("accept_page",)),
              ("< GROUP", "#3a3a3a", FG, ("group", -1)), ("GROUP >", "#3a3a3a", FG, ("group", 1)),
              ("ORDER: " + ("HIGH" if self.g_desc else "LOW") + " CONF", "#3a3a3a", FG, ("order",)),
              ("SINGLE VIEW", "#3a3a3a", FG, ("single",))]
        self.font(p, 10, True)
        fm = p.fontMetrics()
        total = sum(fm.horizontalAdvance(t) + 24 for t, _, _, _ in gb)
        bx = W - 14 - total
        for t, bg, fg, act in gb:
            bx += self.pill(p, bx, 14, t, bg, fg, 30, 10, True, act)
        self.font(p, 11)
        p.setPen(FG)
        p.drawText(QRectF(x + 8, 14, max(50, bx - x - 20), 30), Qt.AlignVCenter | Qt.AlignLeft,
                   f"group {self.gidx + 1}/{len(self.groups)} · {len(items)} left")
        for r, pth in zip(self.tile_rects(), self.gpaths):
            conf = self.gconf.get(pth, 0)
            self.frame(p, r, wall, conf < 0.6, 6)
            inner = r.adjusted(8, 8, -8, -8)
            half = inner.width() / 2
            self.draw_fit(p, self.qimg(pth, "mip_c"), QRectF(inner.x(), inner.y(), half - 2, inner.height()))
            d = self.get_render(pth)
            if d and "stack" in d:
                self.draw_fit(p, self.qimg(pth, "stack", d["eq"]), QRectF(inner.x() + half + 2, inner.y(), half - 2, inner.height()))
            else:
                self.draw_fit(p, None, QRectF(inner.x() + half + 2, inner.y(), half - 2, inner.height()))
            if pth in self.gmarks:
                self.paint_tile_fix(p, r, pth)
                continue
            self.pill(p, r.x() + 10, r.bottom() - 30, f"{conf:.2f}", "#000000", "#ffffff", 20, 8, False)
            ins = self.tile_inside(pth)
            if ins:
                self.pill(p, r.x() + 62, r.bottom() - 30, "INSIDE" + (" (you)" if pth in self.ginside else ""),
                          INSIDE_COL, "#000000", 20, 8, True)
            elif pth in self.ginside:                  # you removed the model's inside flag
                self.pill(p, r.x() + 62, r.bottom() - 30, "not inside (you)", "#000000", INSIDE_COL, 20, 8, True)

    def paint_tile_fix(self, p, r, pth):
        """a rejected tile: dimmed, red frame until a wall class is chosen, class checkboxes along the bottom"""
        fx = self.gfix.get(pth) or dict(viab=None, wall=None, inside=False)
        p.fillRect(r, QColor(0, 0, 0, 105))
        if fx["wall"]:
            self.frame(p, r, fx["wall"], False, 6)
        else:
            p.setPen(QPen(QColor("#ff3b30"), 6))
            p.setBrush(Qt.NoBrush)
            p.drawRect(r.adjusted(3, 3, -3, -3))

        def chip(rect, text, bg, fg, action):
            self.hits.append((rect, action))
            p.setPen(Qt.NoPen)
            p.setBrush(QBrush(QColor(bg)))
            p.drawRoundedRect(rect, 4, 4)
            self.font(p, 7, True)
            p.setPen(QColor(fg) if not isinstance(fg, QColor) else fg)
            p.drawText(rect, Qt.AlignCenter, text)

        m, g, h = 9, 3, 19
        short = {"patterned": "1 PATTERN", "patterned_blobs": "2 PAT+IRR", "irregular": "3 IRREG",
                 "diffuse": "4 DIFFUSE", "none": "5 NONE", "artefact": "6 ARTEFACT"}
        off = "#3a3a3a"
        y3 = r.bottom() - m - h                       # live | dead | inside | undo
        y2 = y3 - g - h                               # wall classes 4-6
        y1 = y2 - g - h                               # wall classes 1-3
        w1 = (r.width() - 2 * m - 2 * g) / 3
        for i, w in enumerate(vm.WALL):
            sel = fx["wall"] == w
            chip(QRectF(r.x() + m + (i % 3) * (w1 + g), y1 if i < 3 else y2, w1, h), short[w],
                 WALL_COL[w] if sel else off, text_on(WALL_COL[w]) if sel else WALL_COL[w], ("gfix", pth, "wall", w))
        y2 = y3
        w2 = (r.width() - 2 * m - 3 * g) / 4
        x = r.x() + m
        for v, label in (("live", "LIVE"), ("dead", "DEAD")):
            sel = fx["viab"] == v
            chip(QRectF(x, y2, w2, h), label, VIAB_COL[v] if sel else off, "#ffffff" if sel else "#9a9a9a",
                 ("gfix", pth, "viab", v))
            x += w2 + g
        chip(QRectF(x, y2, w2, h), "INSIDE", INSIDE_COL if fx["inside"] else off,
             QColor("#000000") if fx["inside"] else QColor("#9a9a9a"), ("gfix", pth, "inside"))
        x += w2 + g
        chip(QRectF(x, y2, w2, h), "UNDO", "#5a2a2a", "#ffffff", ("gfix", pth, "unmark"))
        if not fx["wall"]:
            self.font(p, 9, True)
            p.setPen(QColor("#ff6b60"))
            p.drawText(QRectF(r.x() + m, r.y() + 8, r.width() - 2 * m, 18), Qt.AlignLeft | Qt.AlignVCenter,
                       "REJECTED - pick class")

    def paint_footer(self, p):
        W, H = self.width(), self.height()
        p.fillRect(QRectF(0, H - 40, W, 40), QColor("#111111"))
        n, tot = self.n_labelled(), len(self.paths)
        p.setPen(FG)
        self.font(p, 10)
        left = f"labelled {n} / {tot}  ({100 * n / tot:.1f}%)"
        if self.info:
            a = self.info
            fmt = lambda k: "-" if a[k]["acc"] is None else f"{a[k]['acc']:.2f}"
            left += f"    model acc (CV): viability {fmt('viability')}  wall {fmt('wall')}"
        p.drawText(QRectF(12, H - 40, W * 0.55, 40), Qt.AlignVCenter | Qt.AlignLeft, left)
        if self.msg and time.time() - self.msg_t < 8:
            p.setPen(QColor("#ffd166"))
            p.drawText(QRectF(W * 0.45, H - 40, W * 0.54, 40), Qt.AlignVCenter | Qt.AlignRight, self.msg)
        elif self.mode == "single":
            p.setPen(DIM)
            p.drawText(QRectF(W * 0.45, H - 40, W * 0.54, 40), Qt.AlignVCenter | Qt.AlignRight,
                       "click the buttons, or: Enter accept · 1-6 wall · L/D · I inside · B bands · Bksp back · S skip · G grid · H help")
        else:
            p.setPen(DIM)
            p.drawText(QRectF(W * 0.45, H - 40, W * 0.54, 40), Qt.AlignVCenter | Qt.AlignRight,
                       "click a tile = reject it, pick its class on the tile (or hover + 1-6) · right-click = INSIDE · Enter = accept page")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", default=HERE)
    ap.add_argument("--root", default=os.path.dirname(HERE), help="folder that holds the cell folders")
    ap.add_argument("--cols", type=int, default=5)
    ap.add_argument("--rows", type=int, default=4)
    a = ap.parse_args()
    app = QApplication(sys.argv[:1])
    w = Review(a.root, a.workdir, a.cols, a.rows)
    w.showMaximized()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
