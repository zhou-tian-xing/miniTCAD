"""B 的结构性复核：GUI 只能是冻结 API 的壳，不能自带一套数值。

`docs/gui_api_contract.md` 的三条硬约束，这里逐条钉住：

1. 配置层（`form_model`）不依赖 Qt —— 否则无 Qt 环境里无法做 T16 的机器验收；
2. GUI 不 import 求解器/离散化/物理模块 —— 否则它可以绕开 `run()` 自己算；
3. GUI 不自己构造 `DeviceConfig` —— 否则绕过 `parse_config_dict` 的全部校验。
"""

from __future__ import annotations

import ast
import os
import pathlib
import subprocess
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
GUI_DIR = ROOT / "src" / "minitcad" / "gui"

FORBIDDEN_MODULES = (
    "minitcad.solvers",
    "minitcad.discretization",
    "minitcad.physics",
    "minitcad.simulation.dc",
    "minitcad.simulation.sweep",
    "minitcad.simulation.equilibrium",
)
FORBIDDEN_NAMES = ("DeviceConfig", "build_device", "solve_gummel", "solve_newton", "residual_qf")


def _imported_modules(tree: ast.AST) -> set[str]:
    modules: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            modules.update(alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom) and node.module:
            modules.add(node.module)
            modules.update(f"{node.module}.{alias.name}" for alias in node.names)
    return modules


def test_gui_does_not_import_the_solver_stack():
    offenders: list[str] = []
    for path in sorted(GUI_DIR.glob("*.py")):
        modules = _imported_modules(ast.parse(path.read_text(encoding="utf-8")))
        for module in modules:
            if module.startswith(FORBIDDEN_MODULES):
                offenders.append(f"{path.name}: imports {module}")
    assert offenders == [], "GUI must go through minitcad.run(): " + "; ".join(offenders)


def test_gui_never_builds_a_device_config():
    """`DeviceConfig` 的字段校验在 `parse_config_dict` 里，GUI 直接构造等于绕过它。"""
    offenders: list[str] = []
    for path in sorted(GUI_DIR.glob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Name) and node.id in FORBIDDEN_NAMES:
                offenders.append(f"{path.name}:{node.lineno}: uses {node.id}")
            elif isinstance(node, ast.Attribute) and node.attr in FORBIDDEN_NAMES:
                offenders.append(f"{path.name}:{node.lineno}: uses .{node.attr}")
    assert offenders == [], "GUI must not construct device/solver objects: " + "; ".join(offenders)


def test_config_layer_imports_without_qt(tmp_path):
    """无 Qt 也要能导入配置层，否则 T16 只能退化成截图验收。"""
    code = """
import sys
class BlockQt:
    def find_spec(self, fullname, *args):
        if fullname.startswith(('PySide6', 'PyQt')):
            raise ImportError('Qt deliberately unavailable')
sys.meta_path.insert(0, BlockQt())
from minitcad.gui.form_model import FormModel
model = FormModel.from_file(sys.argv[1])
assert model.config.length_cm > 0
print('ok')
"""
    completed = subprocess.run(
        [sys.executable, "-c", code, str(ROOT / "examples/pn_baseline_0_to_030.yaml")],
        cwd=tmp_path, capture_output=True, text=True, timeout=120,
        env=dict(os.environ, PYTHONPATH=str(ROOT / "src")),
    )
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "ok"


def test_plot_module_reads_diagnostics_not_csv():
    """图表数据必须来自 `fields_for_attempt`，不是读回 CSV 再画。"""
    source = (GUI_DIR / "plots.py").read_text(encoding="utf-8")
    assert "fields_for_attempt" in source
    assert "comparison.csv" not in source
