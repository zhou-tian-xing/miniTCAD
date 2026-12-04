"""让 ``pytest`` 在未执行 ``pip install -e .`` 时也能导入 ``minitcad``（src 布局）。"""

from __future__ import annotations

import pathlib
import sys

_SRC = pathlib.Path(__file__).resolve().parents[1] / "src"
if str(_SRC) not in sys.path:
    sys.path.insert(0, str(_SRC))


import os
import time
import pytest


@pytest.fixture(scope="session")
def qapp():
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication
    app = QApplication.instance() or QApplication([])
    app.setQuitOnLastWindowClosed(False)
    return app


@pytest.fixture
def qt_wait(qapp):
    def wait(predicate, timeout=30):
        deadline = time.monotonic() + timeout
        while not predicate():
            qapp.processEvents()
            if time.monotonic() >= deadline:
                pytest.fail("Qt condition timed out")
            time.sleep(.005)
        qapp.processEvents()
    return wait
