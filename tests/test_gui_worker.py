from pathlib import Path
from threading import get_ident

import pytest

pytest.importorskip("PySide6")
from minitcad.gui.worker import SimulationWorker
import minitcad

BASELINE = Path(__file__).resolve().parents[1] / "examples/pn_baseline_0_to_030.yaml"


def run_worker(worker, qt_wait):
    seen, results, outputs, errors = [], [], [], []
    worker.progressed.connect(lambda bias, status: seen.append((bias, status)))
    worker.run_ready.connect(results.append)
    worker.output_ready.connect(outputs.append)
    worker.failed.connect(errors.append)
    worker.start()
    try:
        qt_wait(lambda: not worker.isRunning())
        worker.wait()
    finally:
        worker.request_stop()
        worker.wait(30000)
    return seen, results, outputs, errors


def test_real_worker_baseline_progress_and_outputs(qapp, qt_wait, tmp_path):
    worker = SimulationWorker(minitcad.load_config(BASELINE), tmp_path / "result")
    seen, results, outputs, errors = run_worker(worker, qt_wait)
    assert not errors
    result = results[0]
    assert result.accepted
    assert seen == [(a.bias_V, a.status) for a in result.attempts]
    assert len(outputs[0]) == 3
    assert all(Path(p).is_file() for p in outputs[0])


def test_worker_runs_on_background_thread_and_keeps_result_on_writer_error(monkeypatch, qapp, qt_wait, tmp_path):
    ui_thread = get_ident()
    actual_run = minitcad.run
    thread_ids = []

    def run(*args, **kwargs):
        thread_ids.append(get_ident())
        return actual_run(*args, **kwargs)

    monkeypatch.setattr(minitcad, "run", run)
    folder = tmp_path / "collision"
    folder.mkdir()
    (folder / "comparison.csv").write_text("preserve me")
    worker = SimulationWorker(minitcad.load_config(BASELINE), folder)
    _, results, outputs, errors = run_worker(worker, qt_wait)
    assert thread_ids[0] != ui_thread
    assert results[0].accepted
    assert not outputs
    assert "FileExistsError" in errors[0]
    assert (folder / "comparison.csv").read_text() == "preserve me"


def test_worker_solver_exception_becomes_error_signal(monkeypatch, qapp, qt_wait, tmp_path):
    def fail(*args, **kwargs):
        raise ValueError("bad mesh")
    monkeypatch.setattr(minitcad, "run", fail)
    worker = SimulationWorker(minitcad.load_config(BASELINE), tmp_path)
    _, results, outputs, errors = run_worker(worker, qt_wait)
    assert not results and not outputs
    assert "bad mesh" in errors[0]


def test_window_retains_computed_result_and_shows_output_error(monkeypatch, qapp, qt_wait, tmp_path):
    from minitcad.gui.main_window import MainWindow

    def fail(*args, **kwargs):
        raise PermissionError("output directory is read-only")

    monkeypatch.setattr(minitcad, "write_required_outputs", fail)
    window = MainWindow(output_root=tmp_path)
    window.load_baseline()
    window.start_simulation()
    qt_wait(lambda: window.worker is None)
    assert window.state == "ERROR"
    assert window.result.accepted  # Scientific result survives the separate export error.
    assert window.table.rowCount() == len(window.result.attempts)
    assert "PermissionError" in window.report.toPlainText()
    assert not window.btn_open.isEnabled()
    window.close()
