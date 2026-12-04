"""Stop and close via real UI controls, synchronized at a real bias boundary."""
from pathlib import Path
from threading import Event
import sys

import pytest

pytest.importorskip("PySide6")
import minitcad
from minitcad.gui.main_window import MainWindow
from minitcad.gui.worker import SimulationWorker
from PySide6.QtCore import Qt

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.accept_outputs import accept


@pytest.mark.parametrize("close", [False, True])
def test_stop_or_close_preserves_real_accepted_point(monkeypatch, qapp, qt_wait, tmp_path, close):
    original = minitcad.run
    release = Event()

    def gated(config, progress, should_stop):
        def callback(bias, status):
            progress(bias, status)
            if bias == 0:
                if not release.wait(10):
                    raise RuntimeError("Test did not release bias boundary")
        return original(config, progress=callback, should_stop=should_stop)

    monkeypatch.setattr(minitcad, "run", gated)
    window = MainWindow(output_root=tmp_path)
    window.load_baseline()
    window.show()
    window.btn_run.click()
    try:
        qt_wait(lambda: "Attempted 0 V" in window.log.toPlainText())
        assert window.state == "RUNNING"
        assert not window.input_tabs.isEnabled()
        if close:
            window.close()
            assert window.isVisible()  # close ignored while the worker is alive
        else:
            window.btn_stop.click()
        assert window.state == "STOP_REQUESTED"
        assert not window.btn_stop.isEnabled()
        release.set()
        qt_wait(lambda: window.worker is None)
        assert window.result.failure_reason == "CANCELLED"
        assert window.state == "REJECTED"
        assert len(window.result.successful) == 1
        assert window.table.rowCount() == 1
        assert len(window.plots.iv_ax.lines[0].get_xdata()) == 1
        assert "CANCELLED" in window.report.toPlainText()
        audit = accept(Path(window.paths[0]).parent, expected_decision="REJECTED")
        assert audit.ok, audit.failures
        if close:
            assert not window.isVisible()
    finally:
        release.set()
        if window.worker:
            window.worker.request_stop()
            window.worker.wait(30000)
            qapp.processEvents()
        window.close()


def test_cancel_before_first_attempt_still_writes_three_files(qapp, qt_wait, tmp_path):
    config = minitcad.load_config(ROOT / "examples/pn_baseline_0_to_030.yaml")
    worker = SimulationWorker(config, tmp_path)
    results, paths, errors = [], [], []
    worker.run_ready.connect(results.append)
    worker.output_ready.connect(paths.append)
    worker.failed.connect(errors.append)
    worker.request_stop()
    worker.start()
    qt_wait(lambda: not worker.isRunning())
    worker.wait()
    assert not errors
    assert results[0].cancelled
    assert not results[0].attempts
    assert len(paths[0]) == 3
    assert accept(tmp_path, expected_decision="REJECTED").ok


def test_stop_at_final_bias_respects_accepted_decision(qapp, qt_wait, tmp_path):
    window = MainWindow(output_root=tmp_path)
    window.load_baseline()
    window._form_edit(("sweep", "stop_V"), "0", float)
    window.start_simulation()
    worker = window.worker
    worker.progressed.connect(lambda *_: worker.request_stop(), Qt.ConnectionType.DirectConnection)
    qt_wait(lambda: window.worker is None)
    assert window.result.accepted
    assert window.state == "ACCEPTED"
    window.close()


def test_build_failure_is_reported_without_outputs(qapp, qt_wait, tmp_path):
    window = MainWindow(output_root=tmp_path)
    window.load_baseline()
    # Valid schema; junction placement is checked when the device is built.
    window.model.apply_changes({("mesh",): {
        "type": "segmented", "breakpoints": [0, 1e-3], "per_segment_nodes": [201]}})
    window.load_text(window.model.yaml_text())
    window.start_simulation()
    qt_wait(lambda: window.worker is None)
    assert window.state == "ERROR"
    assert "junction" in window.error
    assert window.result is None and not window.paths
    window.close()
