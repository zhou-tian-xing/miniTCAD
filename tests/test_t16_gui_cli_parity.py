"""Actual Qt window/worker vs CLI subprocess, including output schema and units."""
import csv
from pathlib import Path
import os
import subprocess
import sys

import pytest
import yaml

pytest.importorskip("PySide6")
from minitcad.gui.main_window import MainWindow

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.accept_outputs import accept


def normalized_csv(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    for row in rows:
        row["run_id"] = ""
        if row["quantity"] == "runtime_s":
            row["numeric_value"] = ""
    return rows


@pytest.mark.parametrize("case", ["baseline", "si", "refined", "newton_adaptive", "newton_failure"])
def test_same_yaml_has_identical_gui_and_cli_results(case, qapp, qt_wait, tmp_path):
    source = ROOT / "examples" / (
        "pn_left_p_right_n_si.yaml" if case == "si" else
        "pn_newton_adaptive_0_to_030.yaml" if case == "newton_adaptive" else
        "pn_baseline_0_to_030.yaml")
    raw = yaml.safe_load(source.read_text(encoding="utf-8"))
    if case == "refined":
        raw["mesh"] = {"type": "refined", "nodes": 201, "refine": 20}
    if case == "newton_failure":
        raw["solver"]["method"] = "newton"
    config_path = tmp_path / "input.yaml"
    config_path.write_text(yaml.safe_dump(raw), encoding="utf-8")
    window = MainWindow(output_root=tmp_path / "gui")
    window.load_path(config_path)
    window.show()
    window.btn_run.click()
    try:
        qt_wait(lambda: window.worker is None, timeout=60)
        assert window.error is None
        assert window.result is not None
        assert window.state == window.result.decision
        gui_directory = Path(window.paths[0]).parent
        assert accept(gui_directory).ok
        cli_directory = tmp_path / "cli"
        completed = subprocess.run(
            [sys.executable, "-m", "minitcad.cli", "solve", str(config_path), "--out", str(cli_directory)],
            env=dict(os.environ, PYTHONPATH=str(ROOT / "src")), cwd=ROOT,
            capture_output=True, text=True, timeout=60)
        assert completed.returncode == (0 if window.result.accepted else 2), completed.stderr
        assert accept(cli_directory).ok
        # Includes SHA, bias sequence, status, all physical fields and I_A.
        assert normalized_csv(gui_directory / "comparison.csv") == normalized_csv(cli_directory / "comparison.csv")
        assert window.result.config_sha256 in window.result_label.text()
        assert f"**{window.result.decision}**" in window.report.toPlainText()
        assert window.table.rowCount() == len(window.result.attempts)
        assert window.btn_open.isEnabled()
        if case == "newton_adaptive":
            assert window.result.accepted
            assert any(a.status == "FAIL" for a in window.result.attempts)
        if case == "newton_failure":
            assert window.result.decision == "REJECTED"
        window.editor.insertPlainText("\n")
        assert "Previous run" in window.result_label.text()
    finally:
        if window.worker:
            window.worker.request_stop()
            window.worker.wait(30000)
            qapp.processEvents()
        window.close()
