"""Optional executable integration. A build-host PASS is not a clean-machine PASS."""
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.skipif(sys.platform != "win32" or not os.environ.get("MINITCAD_EXE"),
                    reason="Set MINITCAD_EXE to an actual Windows onedir executable")
def test_windows_executable_loads_and_solves_from_arbitrary_directory(tmp_path):
    executable = Path(os.environ["MINITCAD_EXE"]).resolve()
    env = {key: value for key, value in os.environ.items()
           if not key.startswith(("PYTHON", "QT_", "QML"))}
    windows = Path(env.get("SystemRoot", r"C:\Windows"))
    env["PATH"] = os.pathsep.join([str(windows / "System32"), str(windows)])
    marker = tmp_path / "smoke.json"
    process = subprocess.run([str(executable), "--smoke-test", str(marker)],
                             env=env, cwd=tmp_path, timeout=90)
    assert process.returncode == 0
    assert json.loads(marker.read_text())["visible"]
    audit_file = tmp_path / "audit.json"
    process = subprocess.run([
        str(executable), "--config", str(ROOT / "examples/pn_baseline_0_to_030.yaml"),
        "--out", str(tmp_path / "output"), "--run", "--quit-after-run",
        "--result-json", str(audit_file)], env=env, cwd=tmp_path, timeout=180, capture_output=True)
    assert process.returncode == 0, (process.stdout + process.stderr).decode(errors="replace")
    audit = json.loads(audit_file.read_text())
    assert audit["decision"] == "ACCEPTED"
    assert audit["biases_V"][-1] == pytest.approx(.3)
    sys.path.insert(0, str(ROOT))
    from scripts.accept_outputs import accept
    assert accept(Path(audit["paths"][0]).parent).ok

    # Invalid input must exit without launching a solver or presenting a modal error dialog.
    bad_config = tmp_path / "invalid.yaml"
    bad_config.write_text("units: {system: invalid}", encoding="utf-8")
    process = subprocess.run([str(executable), "--config", str(bad_config), "--out",
                              str(tmp_path / "invalid-output"), "--run", "--quit-after-run"],
                             env=env, cwd=tmp_path, timeout=90)
    assert process.returncode == 2
    assert not (tmp_path / "invalid-output").exists()
