"""Drives the real window: load, jump, zoom, layers, stop, switch photo mid-solve, save, bad file."""
import os
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from PySide6.QtCore import QPoint, Qt  # noqa: E402
from PySide6.QtTest import QTest  # noqa: E402
from PySide6.QtWidgets import QApplication  # noqa: E402

from skysolve.app import Window, write_data  # noqa: E402

app = QApplication([])
w = Window()
w.show()
photo = lambda n: os.path.join(ROOT, "testphotos", n + ".jpg")  # noqa: E731


def wait(cond, sec=50):
    t = time.time()
    while not cond() and time.time() - t < sec:
        app.processEvents()
        time.sleep(.01)
    assert cond(), "timed out"


w.open_path(photo("pleiades"))
wait(lambda: w.picture is not None)
w.open_path(photo("scorpius"))                      # switch while the first is still solving
wait(lambda: w.ov is not None)
assert w.title.text() == "Scorpius", w.title.text()
print("switch mid-solve: ok")
it = next(w.t_dso.topLevelItem(i) for i in range(w.t_dso.topLevelItemCount()) if w.t_dso.topLevelItem(i).text(0).startswith("M 4"))
before = w.view.transform().m11()
w.focus(it)
assert w.view.transform().m11() > before and "M 4" in w.coord.text()
d = w.view.selected
at = w.view.mapFromScene(d["x"], d["y"])
assert w.view.viewport().rect().contains(at)
w.view.selected = None
QTest.mouseClick(w.view.viewport(), Qt.LeftButton, Qt.NoModifier, QPoint(at.x(), at.y()))
assert w.view.selected == d
print("jump and click:", w.coord.text())
for c in w.checks.values():
    c.toggle()
    app.processEvents()
    w.grab()
    c.setChecked(True)
w.slider.setValue(60)
w.view.zoom(8)
w.grab()
w.view.fit()
w.focus(it)
w.grab().save(sys.argv[1]) if len(sys.argv) > 1 else None
w.search.setText("m7")
assert sum(not w.t_dso.topLevelItem(i).isHidden() for i in range(w.t_dso.topLevelItemCount())) >= 1
w.search.setText("")
print("layers, zoom, filter: ok")
with tempfile.TemporaryDirectory() as tmp:
    for ext in ("csv", "json", "wcs"):
        write_data(os.path.join(tmp, "a." + ext), w.path, w.sol, w.ov)
        assert os.path.getsize(os.path.join(tmp, "a." + ext)) > 500
    bad = os.path.join(tmp, "bad.jpg")
    with open(bad, "w") as f:
        f.write("nope")
    w.solve_or_stop()
    assert w.busy
    w.solve_or_stop()
    assert not w.busy and w.title.text() == "Stopped"
    app.processEvents()
    w.solve_or_stop()
    wait(lambda: w.ov is not None)
    print("stop and solve again: ok")
    w.open_path(bad)
    wait(lambda: not w.busy)
    assert w.title.text() == "Could not open this file" and not w.b_save.isEnabled()
    print("bad file:", w.detail.text()[:90])
print("window test passed")
sys.stdout.flush()
os._exit(0)
