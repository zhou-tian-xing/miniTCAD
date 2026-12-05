import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

pytest.importorskip("PySide6")
from minitcad.gui.main_window import MainWindow

ROOT = Path(__file__).resolve().parents[1]


def test_desktop_entry_smoke_from_arbitrary_directory(tmp_path):
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"), QT_QPA_PLATFORM="offscreen")
    marker = tmp_path / "smoke.json"
    completed = subprocess.run([sys.executable, "-m", "minitcad.gui.app", "--smoke-test", str(marker)],
                               env=env, cwd=tmp_path, capture_output=True, text=True, timeout=30)
    assert completed.returncode == 0, completed.stderr
    assert json.loads(marker.read_text())["visible"] is True


def test_entry_point_exits_cleanly_when_repeated(tmp_path):
    """B 的回归：A 的首版在 main() 里让 QApplication 先于窗口销毁。

    实测同一命令 12 次有 8 次 abort（0xC0000409 / `Fatal Python error: Aborted`），
    但只在 `main()` 的帧里发生；模块级同代码不复现。修复是 `app.exec()` 之后先
    `window.deleteLater(); app.processEvents()`。单次运行检不出这个概率性崩溃，
    所以这里连跑 6 次。
    """
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"), QT_QPA_PLATFORM="offscreen")
    for index in range(6):
        marker = tmp_path / f"smoke_{index}.json"
        completed = subprocess.run(
            [sys.executable, "-m", "minitcad.gui.app", "--smoke-test", str(marker)],
            env=env, cwd=tmp_path, capture_output=True, text=True, timeout=60)
        assert completed.returncode == 0, f"launch {index}: {completed.stderr}"
        assert json.loads(marker.read_text())["visible"] is True


def test_invalid_input_blocks_run_and_keeps_editor_text(qapp):
    window = MainWindow()
    assert not window.btn_run.isEnabled()
    window.load_baseline()
    assert window.btn_run.isEnabled()
    raw = window.editor.toPlainText().replace("temperature_K: 300.0", "temperature_K: -10")
    window.load_text(raw)
    assert window.state == "INVALID_CONFIG"
    assert not window.btn_run.isEnabled()
    assert window.editor.toPlainText() == raw
    window.start_simulation()
    assert window.worker is None
    window.close()


def test_parameter_edit_updates_yaml_and_rejects_invalid_numbers(qapp):
    window = MainWindow()
    window.load_baseline()
    window._form_edit(("regions", 0, "acceptor_cm3"), "2e16", float)
    assert window.model.config.regions[0].acceptor_cm3 == 2e16
    window._form_edit(("sweep", "step_V"), "nonsense", float)
    assert not window.btn_run.isEnabled()
    assert "nonsense" in window.editor.toPlainText()
    window.close()


def test_core_import_never_requires_qt(tmp_path):
    env = dict(os.environ, PYTHONPATH=str(ROOT / "src"))
    code = """
import sys
class BlockQt:
    def find_spec(self, fullname, *args):
        if fullname.startswith(('PySide6', 'PyQt')):
            raise ImportError('Qt deliberately unavailable')
sys.meta_path.insert(0, BlockQt())
import minitcad
from minitcad.cli import main
assert main(['validate', sys.argv[1]]) == 0
"""
    result = subprocess.run([sys.executable, "-c", code, str(ROOT / "examples/pn_baseline_0_to_030.yaml")],
                            env=env, cwd=tmp_path, capture_output=True, text=True, timeout=30)
    assert result.returncode == 0, result.stderr
