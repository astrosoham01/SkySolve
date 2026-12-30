"""SkySolve window and command line."""
import argparse
import csv
import json
import os
import sys
import threading
import traceback

import numpy as np
from PIL import UnidentifiedImageError
from PySide6.QtCore import QObject, QPointF, QRectF, Qt, QTimer, Signal
from PySide6.QtGui import QAction, QColor, QIcon, QImage, QKeySequence, QPainter, QPixmap
from PySide6.QtWidgets import (QAbstractItemView, QApplication, QCheckBox, QComboBox, QFileDialog, QGraphicsPixmapItem,
                               QGraphicsScene, QGraphicsView, QGridLayout, QHBoxLayout, QHeaderView, QLabel, QLineEdit,
                               QMainWindow, QMessageBox, QProgressBar, QPushButton, QSlider, QSplitter, QTabWidget,
                               QTreeWidget, QTreeWidgetItem, QVBoxLayout, QWidget)

from . import __version__
from .images import ALL_EXT, detect_stars, load_image
from .index import data_path
from .overlay import KIND_COLOR, Overlay, Sky, draw, fmt_angle, fmt_dec, fmt_ra, wcs_header
from .solver import Cancelled, Solver, vec_to_radec

FIELDS = [("Any field of view", (0.2, 180)), ("Phone or wide lens (over 40\u00b0)", (40, 180)),
          ("Standard lens (12\u00b0 to 60\u00b0)", (12, 60)), ("Telephoto (3\u00b0 to 15\u00b0)", (3, 15)),
          ("Telescope (under 4\u00b0)", (0.2, 4))]
LAYERS = [("lines", "Constellation lines", True), ("names", "Constellation names", True), ("dso", "Deep-sky objects", True),
          ("stars", "Star names", True), ("borders", "Constellation borders", False), ("grid", "Coordinate grid", False)]

STYLE = """
* { font-family: 'Segoe UI'; font-size: 13px; color: #D5DCE6; }
QMainWindow, QWidget { background: #11151C; }
QGraphicsView { background: #090C11; border: none; }
QPushButton { background: #1E2530; border: 1px solid #2D3745; border-radius: 6px; padding: 7px 14px; }
QPushButton:hover { background: #28313F; }
QPushButton:focus, QComboBox:focus, QLineEdit:focus { border-color: #7DB7F0; }
QPushButton:disabled { color: #5D6878; background: #161B23; border-color: #222A35; }
QPushButton#primary { background: #2F6DA8; border-color: #2F6DA8; color: #FFFFFF; font-weight: 600; }
QPushButton#primary:hover { background: #3A7DBD; }
QPushButton#primary:disabled { background: #1C2D3F; border-color: #1C2D3F; color: #6F8296; }
QComboBox, QLineEdit { background: #181E27; border: 1px solid #2D3745; border-radius: 6px; padding: 6px 10px; }
QComboBox QAbstractItemView { background: #181E27; selection-background-color: #2F6DA8; }
QTreeWidget { background: #141921; border: none; alternate-background-color: #171D26; outline: none; }
QTreeWidget::item { padding: 4px 2px; }
QTreeWidget::item:selected { background: #24425F; }
QHeaderView::section { background: #141921; color: #8C98A8; border: none; border-bottom: 1px solid #2D3745; padding: 6px 4px; }
QTabWidget::pane { border: none; }
QTabBar::tab { background: transparent; color: #8C98A8; padding: 8px 12px; border-bottom: 2px solid transparent; }
QTabBar::tab:selected { color: #FFFFFF; border-bottom-color: #7DB7F0; }
QLabel#title { font-size: 20px; font-weight: 600; color: #FFFFFF; }
QLabel#dim { color: #8C98A8; }
QProgressBar { background: #181E27; border: none; border-radius: 3px; max-height: 6px; }
QProgressBar::chunk { background: #7DB7F0; border-radius: 3px; }
QCheckBox { spacing: 8px; }
QCheckBox::indicator { width: 14px; height: 14px; border: 1px solid #5D6B7E; border-radius: 3px; background: #181E27; }
QCheckBox::indicator:checked { background: #7DB7F0; border-color: #7DB7F0; image: url(TICK); }
QCheckBox::indicator:focus { border-color: #FFFFFF; }
QSlider::groove:horizontal { height: 4px; background: #2D3745; border-radius: 2px; }
QSlider::sub-page:horizontal { background: #4F7FAE; border-radius: 2px; }
QSlider::handle:horizontal { width: 14px; margin: -5px 0; border-radius: 7px; background: #D5DCE6; }
QScrollBar:vertical { background: transparent; width: 10px; }
QScrollBar::handle:vertical { background: #37424F; border-radius: 4px; min-height: 30px; margin: 1px; }
QScrollBar::add-line, QScrollBar::sub-line { height: 0; width: 0; }
QScrollBar::add-page, QScrollBar::sub-page { background: transparent; }
QSplitter::handle { background: #1E2530; }
"""


def rgb_to_qimage(rgb):
    h, w = rgb.shape[:2]
    return QImage(rgb.data, w, h, 3 * w, QImage.Format_RGB888).copy()


def render(image, ov, layers, detail=0.0, selected=None):
    """Full-size picture with the overlay drawn in."""
    out = image.convertToFormat(QImage.Format_RGB888)
    p = QPainter(out)
    p.setRenderHints(QPainter.Antialiasing | QPainter.TextAntialiasing)
    draw(p, ov, 1.0, 0.0, 0.0, QRectF(0, 0, out.width(), out.height()), max(.6, max(out.width(), out.height()) / 1500),
         layers, detail, selected)
    p.end()
    return out


def result_dict(path, sol, ov):
    i = sol.info
    keep = ("name", "cat", "common", "type", "con", "ra", "dec", "mag", "maj", "min", "x", "y")
    return dict(file=os.path.basename(path), ra=i["ra"], dec=i["dec"], width_deg=i["width"], height_deg=i["height"],
                arcsec_per_pixel=i["scale"], up_angle=i["up_angle"], mirrored=i["mirrored"], matched_stars=sol.matched,
                rms_pixels=sol.rms, score=sol.score, seconds=sol.seconds, constellation=ov.centre,
                constellations=[c[0] for c in ov.constellations],
                objects=[{k: d[k] for k in keep} for d in ov.dsos],
                stars=[{k: s[k] for k in ("name", "con", "ra", "dec", "mag", "x", "y")} for s in ov.stars])


class Engine(QObject):
    """Loads and solves pictures on a worker thread."""
    loaded = Signal(int, str, object)
    progress = Signal(int, float, str)
    solved = Signal(int, object, object)
    failed = Signal(int, str)

    def __init__(self):
        super().__init__()
        self.job = 0
        self._lock = threading.Lock()
        self._solver = self._sky = None
        threading.Thread(target=self._warm, daemon=True).start()

    def _warm(self):
        try:
            with self._lock:
                self._ready()
        except Exception:
            traceback.print_exc()  # start() meets the same error and reports it in the window

    def _ready(self):
        if self._sky is None:
            self._sky = Sky()
        if self._solver is None:
            self._solver = Solver()

    def start(self, path, fov, picture=None):
        self.job += 1
        threading.Thread(target=self._run, args=(self.job, path, fov, picture), daemon=True).start()
        return self.job

    def cancel(self):
        self.job += 1

    def _run(self, job, path, fov, picture):
        try:
            if picture is None:
                self.progress.emit(job, 0, "Opening picture")
                picture = load_image(path)
                self.loaded.emit(job, path, picture)
            with self._lock:
                if job != self.job:
                    return
                self._ready()
                self.progress.emit(job, .02, "Finding stars")
                lum = picture[1]
                det = detect_stars(lum)
                if len(det) < 6:
                    self.failed.emit(job, f"Only {len(det)} stars were found. SkySolve needs at least 8 clear stars. "
                                          "Try a longer exposure or a picture with more open sky.")
                    return
                h, w = lum.shape
                iw, ih = picture[0].shape[1], picture[0].shape[0]
                sol = self._solver.solve(det, w, h, fov, lambda f, s: self.progress.emit(job, .05 + .95 * f, s),
                                         lambda: job != self.job)
                if not sol:
                    self.failed.emit(job, f"Found {len(det)} stars but could not match them to the sky. "
                                          "Star trails, heavy cropping or very few stars can cause this. "
                                          "If you know roughly how wide the picture is, choose it above and try again.")
                    return
                assert (iw, ih) == (w, h)
                self.solved.emit(job, sol, Overlay(self._sky, sol.cam, sol.info))
        except Cancelled:
            pass
        except MemoryError:
            self.failed.emit(job, "This picture is too large for the available memory. Try a smaller copy.")
        except UnidentifiedImageError:
            self.failed.emit(job, "This is not a picture SkySolve can read. It opens JPEG, PNG, TIFF, WebP, BMP, FITS "
                                  "and camera raw files.")
        except Exception as e:
            traceback.print_exc()
            self.failed.emit(job, f"This picture could not be processed: {e}")


class View(QGraphicsView):
    dropped = Signal(str)
    moved = Signal(object)
    picked = Signal(object)

    def __init__(self):
        super().__init__()
        self.setScene(QGraphicsScene(self))
        self.item = QGraphicsPixmapItem()
        self.item.setTransformationMode(Qt.SmoothTransformation)
        self.scene().addItem(self.item)
        self.setDragMode(QGraphicsView.ScrollHandDrag)
        self.setTransformationAnchor(QGraphicsView.AnchorUnderMouse)
        self.setViewportUpdateMode(QGraphicsView.FullViewportUpdate)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.setMouseTracking(True)
        self.setAcceptDrops(True)
        self.overlay = self.selected = None
        self.layers, self.detail, self.fitted = {}, 0.0, True
        self._press = None

    def set_image(self, img):
        self.item.setPixmap(QPixmap.fromImage(img))
        self.scene().setSceneRect(self.item.boundingRect())
        self.overlay = self.selected = None
        self.fit()

    def fit(self):
        self.fitted = True
        if not self.item.pixmap().isNull():
            self.fitInView(self.item, Qt.KeepAspectRatio)

    def resizeEvent(self, e):
        super().resizeEvent(e)
        if self.fitted:
            self.fit()

    def zoom(self, k):
        now = self.transform().m11()
        k = max(.02, min(24, now * k)) / now
        self.fitted = False
        self.scale(k, k)

    def wheelEvent(self, e):
        if not self.item.pixmap().isNull():
            self.zoom(1.0015 ** e.angleDelta().y())

    def focus_on(self, d):
        self.selected = d
        pix = self.item.pixmap()
        size = max(d.get("a", 0) * 2, max(pix.width(), pix.height()) * .04)
        want = min(self.viewport().width(), self.viewport().height()) * .35 / size
        s = self.transform().m11()
        if want > s:
            self.fitted = False
            self.scale(min(want, 8) / s, min(want, 8) / s)
        self.centerOn(QPointF(d["x"], d["y"]))
        self.viewport().update()

    def drawForeground(self, p, rect):
        if not self.overlay:
            return
        p.save()
        t = self.viewportTransform()
        p.resetTransform()
        p.setRenderHints(QPainter.Antialiasing | QPainter.TextAntialiasing)
        s = t.m11()
        edge = QRectF(0, 0, self.item.pixmap().width() * s, self.item.pixmap().height() * s).translated(t.dx(), t.dy())
        draw(p, self.overlay, s, t.dx() + .5 * s, t.dy() + .5 * s, QRectF(self.viewport().rect()).intersected(edge), 1.0,
             self.layers, self.detail, self.selected)
        p.restore()

    def mousePressEvent(self, e):
        self._press = e.position()
        super().mousePressEvent(e)

    def mouseReleaseEvent(self, e):
        super().mouseReleaseEvent(e)
        if self.overlay and self._press and (e.position() - self._press).manhattanLength() < 4:
            q, s = self.mapToScene(e.position().toPoint()), self.transform().m11()
            best = None
            for d in self.overlay.dsos + self.overlay.stars:
                gap = np.hypot(d["x"] - q.x(), d["y"] - q.y())
                if gap < 12 / s and (best is None or gap < best[0]):
                    best = (gap, d)
            self.picked.emit(best[1] if best else None)

    def mouseMoveEvent(self, e):
        super().mouseMoveEvent(e)
        self.moved.emit(self.mapToScene(e.position().toPoint()))

    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    dragMoveEvent = dragEnterEvent

    def dropEvent(self, e):
        for u in e.mimeData().urls():
            if u.isLocalFile():
                self.dropped.emit(u.toLocalFile())
                break


class SortItem(QTreeWidgetItem):
    def __lt__(self, other):
        c = self.treeWidget().sortColumn()
        a, b = self.data(c, Qt.UserRole + 1), other.data(c, Qt.UserRole + 1)
        return a < b if a is not None and b is not None else self.text(c).lower() < other.text(c).lower()


class Window(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("SkySolve")
        self.resize(1360, 840)
        self.path = self.picture = self.image = self.sol = self.ov = None
        self.job = 0
        self.engine = Engine()
        self.engine.loaded.connect(self.on_loaded)
        self.engine.progress.connect(self.on_progress)
        self.engine.solved.connect(self.on_solved)
        self.engine.failed.connect(self.on_failed)

        self.view = View()
        self.view.dropped.connect(self.open_path)
        self.view.moved.connect(self.on_move)
        self.view.picked.connect(self.select)
        self.hint = QLabel("Drop a night-sky photo here, or choose Open photo", self.view)
        self.hint.setObjectName("dim")
        self.hint.setAlignment(Qt.AlignCenter)
        self.hint.setAttribute(Qt.WA_TransparentForMouseEvents)
        self.hint.setStyleSheet("background: transparent; font-size: 16px;")

        self.b_open = QPushButton("Open photo")
        self.b_open.setObjectName("primary")
        self.b_open.clicked.connect(self.open_dialog)
        self.fov = QComboBox()
        self.fov.addItems([n for n, _ in FIELDS])
        self.fov.setToolTip("Optional. Telling SkySolve roughly how wide the picture is makes it faster.")
        self.b_solve = QPushButton("Solve again")
        self.b_solve.clicked.connect(self.solve_or_stop)
        self.b_fit = QPushButton("Fit to window")
        self.b_fit.clicked.connect(self.view.fit)
        self.b_save = QPushButton("Save picture")
        self.b_save.clicked.connect(self.save_picture)
        self.b_data = QPushButton("Save data")
        self.b_data.clicked.connect(self.save_data)
        b_about = QPushButton("About")
        b_about.clicked.connect(self.about)
        top = QHBoxLayout()
        top.setContentsMargins(12, 10, 12, 10)
        top.setSpacing(8)
        for b in (self.b_open, self.fov, self.b_solve, self.b_fit):
            top.addWidget(b)
        top.addStretch()
        for b in (self.b_save, self.b_data, b_about):
            top.addWidget(b)

        self.title = QLabel("No photo open")
        self.title.setObjectName("title")
        self.title.setWordWrap(True)
        self.detail = QLabel("Open a photo of the night sky. SkySolve recognises the star pattern and works out where it points.")
        self.detail.setObjectName("dim")
        self.detail.setWordWrap(True)
        self.detail.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.bar = QProgressBar()
        self.bar.setRange(0, 1000)
        self.bar.setTextVisible(False)
        self.bar.hide()

        self.search = QLineEdit()
        self.search.setPlaceholderText("Filter by name or type")
        self.search.textChanged.connect(self.filter)
        self.tabs = QTabWidget()
        self.t_dso = self._tree(["Object", "Type", "Mag", "Size"], [172, 104, 44, 52])
        self.t_con = self._tree(["Constellation", "In picture"], [230, 90])
        self.t_star = self._tree(["Star", "Constellation", "Mag"], [150, 140, 48])
        self.tabs.addTab(self.t_dso, "Deep sky")
        self.tabs.addTab(self.t_con, "Constellations")
        self.tabs.addTab(self.t_star, "Stars")

        grid = QGridLayout()
        grid.setHorizontalSpacing(16)
        self.checks = {}
        for i, (k, label, on) in enumerate(LAYERS):
            c = QCheckBox(label)
            c.setChecked(on)
            c.toggled.connect(self.refresh)
            self.checks[k] = c
            grid.addWidget(c, i // 2, i % 2)
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setRange(-40, 60)
        self.slider.valueChanged.connect(self.refresh)
        self.slider.setAccessibleName("Label detail")
        det = QHBoxLayout()
        det.addWidget(QLabel("Fewer labels"))
        det.addWidget(self.slider, 1)
        det.addWidget(QLabel("More labels"))

        side = QWidget()
        s = QVBoxLayout(side)
        s.setContentsMargins(16, 14, 16, 12)
        s.setSpacing(10)
        for x in (self.title, self.detail, self.bar):
            s.addWidget(x)
        s.addSpacing(4)
        s.addLayout(grid)
        s.addLayout(det)
        s.addWidget(self.search)
        s.addWidget(self.tabs, 1)
        side.setMinimumWidth(380)

        split = QSplitter()
        split.addWidget(self.view)
        split.addWidget(side)
        split.setStretchFactor(0, 1)
        split.setSizes([950, 410])
        split.setChildrenCollapsible(False)
        root = QWidget()
        v = QVBoxLayout(root)
        v.setContentsMargins(0, 0, 0, 0)
        v.setSpacing(0)
        v.addLayout(top)
        v.addWidget(split, 1)
        self.coord = QLabel("")
        self.coord.setObjectName("dim")
        self.coord.setContentsMargins(12, 5, 12, 6)
        v.addWidget(self.coord)
        self.setCentralWidget(root)
        for key, fn in ((QKeySequence.Open, self.open_dialog), (QKeySequence.Save, self.save_picture),
                        (QKeySequence("F"), self.view.fit), (QKeySequence.ZoomIn, lambda: self.view.zoom(1.25)),
                        (QKeySequence.ZoomOut, lambda: self.view.zoom(.8))):
            a = QAction(self)
            a.setShortcut(key)
            a.triggered.connect(fn)
            self.addAction(a)
        self.refresh()
        self.buttons()

    def _tree(self, heads, widths):
        t = QTreeWidget()
        t.setHeaderLabels(heads)
        t.setRootIsDecorated(False)
        t.setAlternatingRowColors(True)
        t.setUniformRowHeights(True)
        t.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        t.setSelectionMode(QAbstractItemView.SingleSelection)
        t.header().setSectionResizeMode(QHeaderView.Interactive)
        t.header().setStretchLastSection(True)
        for i, w in enumerate(widths):
            t.setColumnWidth(i, w)
        t.itemClicked.connect(lambda it, _: self.focus(it))
        t.itemActivated.connect(lambda it, _: self.focus(it))
        return t

    def resizeEvent(self, e):
        super().resizeEvent(e)
        QTimer.singleShot(0, lambda: self.hint.setGeometry(self.view.rect()))

    def showEvent(self, e):
        super().showEvent(e)
        QTimer.singleShot(0, lambda: self.hint.setGeometry(self.view.rect()))

    # -- actions ----------------------------------------------------------
    @property
    def busy(self):
        return self.bar.isVisible()

    def buttons(self):
        self.b_solve.setText("Stop" if self.busy else "Solve again" if self.sol else "Solve")
        self.b_solve.setEnabled(self.busy or self.picture is not None)
        self.b_fit.setEnabled(self.image is not None)
        self.b_save.setEnabled(self.ov is not None)
        self.b_data.setEnabled(self.ov is not None)

    def open_dialog(self):
        pat = " ".join("*" + e for e in ALL_EXT)
        path, _ = QFileDialog.getOpenFileName(self, "Open photo", "", f"Pictures ({pat});;All files (*)")
        if path:
            self.open_path(path)

    def open_path(self, path):
        self.clear()
        self.path, self.picture, self.image = path, None, None
        self.setWindowTitle(f"{os.path.basename(path)} - SkySolve")
        self.job = self.engine.start(path, FIELDS[self.fov.currentIndex()][1])
        self.title.setText("Opening photo")
        self.detail.setText(os.path.basename(path))
        self.begin()

    def begin(self):
        self.bar.setValue(0)
        self.bar.show()
        self.buttons()

    def clear(self):
        self.sol = self.ov = self.view.overlay = self.view.selected = None
        for t in (self.t_dso, self.t_con, self.t_star):
            t.clear()
        for i, n in enumerate(("Deep sky", "Constellations", "Stars")):
            self.tabs.setTabText(i, n)
        self.view.viewport().update()

    def solve_or_stop(self):
        if self.busy:
            self.engine.cancel()
            self.job = 0
            self.bar.hide()
            self.title.setText("Stopped")
            self.detail.setText("Choose Solve to try this photo again.")
            self.buttons()
        elif self.picture is not None:
            self.clear()
            self.job = self.engine.start(self.path, FIELDS[self.fov.currentIndex()][1], self.picture)
            self.title.setText("Solving")
            self.begin()

    def on_loaded(self, job, path, picture):
        if job != self.job:
            return
        self.picture = picture
        self.image = rgb_to_qimage(picture[0])
        self.hint.hide()
        self.view.set_image(self.image)
        self.title.setText("Solving")

    def on_progress(self, job, f, msg):
        if job == self.job:
            self.bar.setValue(int(f * 1000))
            self.detail.setText(msg)

    def on_failed(self, job, msg):
        if job == self.job:
            self.bar.hide()
            self.title.setText("No match found" if self.picture is not None else "Could not open this file")
            self.detail.setText(msg)
            self.buttons()

    def on_solved(self, job, sol, ov):
        if job != self.job:
            return
        self.sol, self.ov = sol, ov
        self.bar.hide()
        i = sol.info
        self.title.setText(ov.centre or "Solved")
        self.detail.setText(
            f"Centre  {fmt_ra(i['ra'])}   {fmt_dec(i['dec'])}\n"
            f"Field  {fmt_angle(i['width'])} \u00d7 {fmt_angle(i['height'])}   Scale  {i['scale']:.2f}\u2033 per pixel\n"
            f"Up is {i['up_angle']:.1f}\u00b0 east of north{', mirrored' if i['mirrored'] else ''}\n"
            f"{sol.matched} stars matched, average error {sol.rms:.1f} px, {sol.seconds:.1f} s")
        self.fill()
        self.view.overlay = ov
        self.refresh()
        self.buttons()

    def fill(self):
        def add(tree, cols, keys, obj, color=None):
            it = SortItem([str(c) for c in cols])
            it.setData(0, Qt.UserRole, obj)
            for c, k in enumerate(keys):
                it.setData(c, Qt.UserRole + 1, k)
            if color:
                it.setForeground(0, QColor(color))
            it.setToolTip(0, str(cols[0]))
            tree.addTopLevelItem(it)
        for t in (self.t_dso, self.t_con, self.t_star):
            t.setSortingEnabled(False)
            t.clear()
        for d in self.ov.dsos:
            size = f"{d['maj']:g}\u2032" if d["maj"] else ""
            add(self.t_dso, [d["name"] + (f"  {d['common']}" if d["common"] else ""), d["type"],
                             "" if d["mag"] is None else f"{d['mag']:.1f}", size],
                [d["rank"], None, 99.0 if d["mag"] is None else d["mag"], d["maj"] or 0.0], d, KIND_COLOR[d["kind"]])
        for n, part, x, y in self.ov.constellations:
            add(self.t_con, [n, "Centre" if n == self.ov.centre and part < .02 else f"{part * 100:.0f}%"], [None, part],
                dict(name=n, x=x, y=y))
        for s in self.ov.stars:
            add(self.t_star, [s["name"], s["con"], f"{s['mag']:.1f}"], [None, None, s["mag"]], s)
        for t, col, order in ((self.t_dso, 0, Qt.AscendingOrder), (self.t_con, 1, Qt.DescendingOrder),
                              (self.t_star, 2, Qt.AscendingOrder)):
            t.setSortingEnabled(True)
            t.sortByColumn(col, order)
        self.tabs.setTabText(0, f"Deep sky ({len(self.ov.dsos)})")
        self.tabs.setTabText(1, f"Constellations ({len(self.ov.constellations)})")
        self.tabs.setTabText(2, f"Stars ({len(self.ov.stars)})")
        self.filter(self.search.text())

    def filter(self, s):
        s = s.lower().strip()
        for t in (self.t_dso, self.t_con, self.t_star):
            for i in range(t.topLevelItemCount()):
                it = t.topLevelItem(i)
                hay = (it.text(0) + " " + it.text(1)).lower()
                it.setHidden(bool(s) and s not in hay and s.replace(" ", "") not in hay.replace(" ", ""))

    def focus(self, it):
        d = it.data(0, Qt.UserRole)
        if "ra" in d:
            self.view.focus_on(d)
            self.describe(d)
        else:
            self.view.selected = None
            self.view.fit()
            self.view.viewport().update()

    def select(self, d):
        self.view.selected = d
        self.view.viewport().update()
        if d:
            self.describe(d)

    def describe(self, d):
        bits = [d["name"] + (f" ({d['common']})" if d.get("common") else "")]
        if d.get("cat") and d["cat"] != d["name"]:
            bits.append(d["cat"])
        bits += [d.get("type") or f"Star, spectral type {d.get('spec') or 'unknown'}", f"in {d['con']}"]
        if d["mag"] is not None:
            bits.append(f"magnitude {d['mag']:.1f}")
        if d.get("maj"):
            bits.append(f"{d['maj']:g}\u2032 across")
        self.coord.setText("   ".join(bits + [fmt_ra(d["ra"]), fmt_dec(d["dec"])]))

    def on_move(self, q):
        if self.ov and self.image and 0 <= q.x() < self.image.width() and 0 <= q.y() < self.image.height():
            ra, dec = vec_to_radec(self.ov.cam.unproject(np.array([q.x() - .5, q.y() - .5])))
            self.coord.setText(f"RA {fmt_ra(float(ra))}   Dec {fmt_dec(float(dec))}")

    def refresh(self, *_):
        self.view.layers = {k: c.isChecked() for k, c in self.checks.items()}
        self.view.detail = self.slider.value() / 10
        self.view.viewport().update()

    def _target(self, title, suffix, pat):
        stem = os.path.splitext(self.path)[0]
        return QFileDialog.getSaveFileName(self, title, stem + suffix, pat)[0]

    def _write(self, path, fn):
        try:
            fn(path)
            self.coord.setText(f"Saved {path}")
        except OSError as e:
            QMessageBox.warning(self, "SkySolve", f"The file could not be saved.\n{e}")

    def save_picture(self):
        if not self.ov:
            return
        path = self._target("Save picture", "_annotated.png", "PNG (*.png);;JPEG (*.jpg)")
        if path:
            def go(p):
                if not render(self.image, self.ov, self.view.layers, self.view.detail).save(p, quality=94):
                    raise OSError("Check the folder and file type.")
            self._write(path, go)

    def save_data(self):
        if not self.ov:
            return
        path = self._target("Save data", "_objects.csv",
                            "Object list (*.csv);;Full result (*.json);;Coordinates for astronomy software (*.wcs)")
        if path:
            self._write(path, lambda p: write_data(p, self.path, self.sol, self.ov))

    def about(self):
        QMessageBox.information(self, "About SkySolve", ABOUT)

    def closeEvent(self, e):
        self.engine.cancel()
        super().closeEvent(e)


ABOUT = f"""SkySolve {__version__}

Finds where a night-sky photo points by matching its star pattern, then labels constellations and deep-sky objects. \
Works offline. The method follows the published Astrometry.net approach; the code is independent of that project.

Data
Star positions: ESA Gaia DR3 (CC BY-SA 3.0 IGO)
Bright stars and names: HYG Database (CC BY-SA 4.0)
Deep-sky objects: OpenNGC by Mattia Verga (CC BY-SA 4.0)
Constellation figures and borders: d3-celestial by Olaf Frohn (BSD 3-Clause)

Built with Python, NumPy, SciPy, Pillow, tifffile, LibRaw (rawpy) and Qt for Python (LGPL 3)."""


def write_data(path, source, sol, ov):
    ext = os.path.splitext(path)[1].lower()
    if ext == ".json":
        with open(path, "w", encoding="utf-8") as f:
            json.dump(result_dict(source, sol, ov), f, indent=1, ensure_ascii=False)
    elif ext == ".wcs":
        with open(path, "w", encoding="ascii", newline="") as f:
            f.write(wcs_header(sol.cam))
    else:
        with open(path, "w", encoding="utf-8-sig", newline="") as f:
            w = csv.writer(f)
            w.writerow(["Name", "Catalogue", "Common name", "Type", "Constellation", "RA (deg)", "Dec (deg)", "Magnitude",
                        "Major axis (arcmin)", "Minor axis (arcmin)", "Pixel x", "Pixel y"])
            for d in ov.dsos:
                w.writerow([d["name"], d["cat"], d["common"], d["type"], d["con"], d["ra"], d["dec"], d["mag"], d["maj"],
                            d["min"], round(d["x"], 1), round(d["y"], 1)])
            for s in ov.stars:
                w.writerow([s["name"], "", "", "Star", s["con"], s["ra"], s["dec"], s["mag"], "", "",
                            round(s["x"], 1), round(s["y"], 1)])


def headless(a):
    """Solves one picture without a window. Exit code 0 means solved."""
    log = open(a.log, "w", encoding="utf-8") if a.log else sys.stdout
    say = lambda *x: print(*x, file=log, flush=True) if log else None  # noqa: E731
    app = QApplication(sys.argv[:1])  # noqa: F841 - needed for fonts
    rgb, lum = load_image(a.picture)
    det = detect_stars(lum)
    sol = Solver().solve(det, lum.shape[1], lum.shape[0], tuple(a.field or (0.2, 180)), timeout=a.timeout)
    if not sol:
        say(f"not solved ({len(det)} stars found)")
        return 1
    ov = Overlay(Sky(), sol.cam, sol.info)
    i = sol.info
    say(f"solved: {ov.centre}, RA {i['ra']:.4f} Dec {i['dec']:.4f}, field {i['width']:.2f} x {i['height']:.2f} deg, "
        f"{sol.matched} stars, rms {sol.rms:.2f} px, {sol.seconds:.1f} s, {len(ov.dsos)} deep-sky objects")
    if a.out:
        if not render(rgb_to_qimage(rgb), ov, {k: on for k, _, on in LAYERS}, a.detail).save(a.out, quality=94):
            say(f"could not write {a.out}")
            return 2
    if a.data:
        write_data(a.data, a.picture, sol, ov)
    return 0


def main():
    ap = argparse.ArgumentParser("SkySolve", description="Identify the sky in a photo.")
    ap.add_argument("picture", nargs="?")
    ap.add_argument("--out", help="solve without a window and save the labelled picture here")
    ap.add_argument("--data", help="solve without a window and save results here (.csv, .json or .wcs)")
    ap.add_argument("--field", nargs=2, type=float, metavar=("MIN", "MAX"), help="diagonal field of view range in degrees")
    ap.add_argument("--detail", type=float, default=0.0)
    ap.add_argument("--timeout", type=float, default=120)
    ap.add_argument("--log", help="write messages to this file")
    ap.add_argument("--screenshot", help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.out or a.data:
        if not a.picture:
            ap.error("a picture is needed")
        try:
            return headless(a)
        except Exception:
            if a.log:
                with open(a.log, "a", encoding="utf-8") as f:
                    traceback.print_exc(file=f)
            else:
                traceback.print_exc()
            return 3
    app = QApplication(sys.argv[:1])
    app.setStyle("Fusion")
    app.setStyleSheet(STYLE.replace("TICK", data_path("tick.png").replace("\\", "/")))
    app.setWindowIcon(QIcon(data_path("icon.png")))
    w = Window()
    w.show()
    if a.picture:
        QTimer.singleShot(50, lambda: w.open_path(os.path.abspath(a.picture)))
    if a.screenshot:  # used by the build check
        def snap():
            if w.busy or w.job == 0:
                return
            t.stop()
            QTimer.singleShot(400, lambda: (w.grab().save(a.screenshot), app.quit()))
        t = QTimer()
        t.timeout.connect(snap)
        QTimer.singleShot(1500, lambda: t.start(200))
    return app.exec()
