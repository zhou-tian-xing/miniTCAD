"""B 的 GUI/CLI 同源对照（W8-B1）：两个**独立进程**跑同一份 YAML，逐项比对。

与 `tests/test_t16_gui_cli_parity.py` 的区别：那个测试在 pytest 里直接构造
`MainWindow`（进程内），本脚本走真正的入口 `python -m minitcad.gui.app`，
因此额外覆盖“打包/启动路径”，也便于在发布审计里单独留档。

```bash
python scripts/compare_gui_cli.py                          # 五个场景
python scripts/compare_gui_cli.py --config examples/pn_baseline_0_to_030.yaml
python scripts/compare_gui_cli.py --workdir runs/parity    # 保留中间产物
```

退出码：0 = 全部一致，1 = 有不一致（逐项打印）。
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import pathlib
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src"))

from scripts.accept_outputs import accept  # noqa: E402

CASES = {
    "baseline": "examples/pn_baseline_0_to_030.yaml",
    "si": "examples/pn_left_p_right_n_si.yaml",
    "newton_adaptive": "examples/pn_newton_adaptive_0_to_030.yaml",
    "refined": "examples/pn_baseline_0_to_030.yaml",
    "newton_failure": "examples/pn_baseline_0_to_030.yaml",
}

VARIANTS = {
    "refined": lambda raw: raw.update({"mesh": {"type": "refined", "nodes": 201, "refine": 20}}),
    "newton_failure": lambda raw: raw["solver"].update({"method": "newton"}),
}


def _environment() -> dict:
    env = dict(os.environ)
    env["PYTHONPATH"] = os.pathsep.join([str(ROOT / "src"), env.get("PYTHONPATH", "")]).rstrip(
        os.pathsep
    )
    env.setdefault("QT_QPA_PLATFORM", "offscreen")
    return env


def _rows(path: pathlib.Path) -> list[dict]:
    """读 CSV 并抹掉每次运行必然不同的两列，其余逐字段比较。"""
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    for row in rows:
        row["run_id"] = ""
        if row["quantity"] == "runtime_s":
            row["numeric_value"] = ""
    return rows


def _run_gui(config: pathlib.Path, workdir: pathlib.Path, env: dict) -> dict:
    audit = workdir / "gui_audit.json"
    completed = subprocess.run(
        [sys.executable, "-m", "minitcad.gui.app", "--config", str(config),
         "--out", str(workdir / "gui"), "--run", "--quit-after-run",
         "--result-json", str(audit)],
        cwd=workdir, env=env, capture_output=True, text=True, timeout=900,
    )
    if completed.returncode not in (0, 1):
        raise RuntimeError(f"GUI exited {completed.returncode}: {completed.stderr[-800:]}")
    return json.loads(audit.read_text(encoding="utf-8"))


def _run_cli(config: pathlib.Path, workdir: pathlib.Path, env: dict) -> dict:
    directory = workdir / "cli"
    completed = subprocess.run(
        [sys.executable, "-m", "minitcad.cli", "solve", str(config), "--out", str(directory)],
        cwd=workdir, env=env, capture_output=True, text=True, timeout=900,
    )
    if completed.returncode not in (0, 2):
        raise RuntimeError(f"CLI exited {completed.returncode}: {completed.stderr[-800:]}")
    return {"out": str(directory), "returncode": completed.returncode}


def _compare(case: str, gui: dict, cli: dict, workdir: pathlib.Path) -> list[str]:
    problems: list[str] = []
    gui_dir = pathlib.Path(gui["paths"][0]).parent
    cli_dir = pathlib.Path(cli["out"])

    for label, directory in (("gui", gui_dir), ("cli", cli_dir)):
        result = accept(directory)
        failed = result.failures
        if failed:
            problems.append(f"{label} acceptor rejected: {[f.code for f in failed]}")

    if gui["decision"] != ("ACCEPTED" if cli["returncode"] == 0 else "REJECTED"):
        problems.append(f"decision {gui['decision']} vs cli exit {cli['returncode']}")

    gui_rows, cli_rows = _rows(gui_dir / "comparison.csv"), _rows(cli_dir / "comparison.csv")
    if gui_rows != cli_rows:
        differing = [
            index for index, (a, b) in enumerate(zip(gui_rows, cli_rows)) if a != b
        ]
        problems.append(
            f"CSV differs at {len(differing)} row(s) of {len(gui_rows)} "
            f"(first index {differing[0] if differing else 'n/a'})"
        )

    report = (gui_dir / "convergence.md").read_text(encoding="utf-8-sig")
    if gui["config_sha256"] and gui["config_sha256"] not in report:
        problems.append("config_sha256 from RunResult is not in the GUI report")
    csv_biases = [
        float(row["numeric_value"])
        for row in gui_rows
        if row["record_type"] == "sweep" and row["quantity"] == "applied_voltage_V"
    ]
    if not _same_floats(gui["biases_V"], csv_biases):
        problems.append(
            f"result-json bias list {gui['biases_V']} disagrees with CSV {csv_biases}"
        )
    return problems


def _same_floats(left: list[float], right: list[float]) -> bool:
    """CSV 用 repr 写全精度，所以等长且逐位相等即可。"""
    return len(left) == len(right) and all(
        float(a) == float(b) for a, b in zip(left, right)
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Compare the GUI entry point against the CLI on identical YAML."
    )
    parser.add_argument("--config", action="append", default=None,
                        help="YAML file (repeatable); default runs the five built-in cases")
    parser.add_argument("--workdir", default=None,
                        help="keep intermediate outputs here (default: temporary directory)")
    args = parser.parse_args(argv)

    env = _environment()
    cases: list[tuple[str, pathlib.Path]] = []
    if args.config:
        for item in args.config:
            cases.append((pathlib.Path(item).stem, pathlib.Path(item).resolve()))
    else:
        import yaml

        for name, relative in CASES.items():
            cases.append((name, (ROOT / relative).resolve()))

    root = pathlib.Path(args.workdir).resolve() if args.workdir else None
    if root:
        root.mkdir(parents=True, exist_ok=True)
    failures = 0
    print(f"{'case':16s} {'decision':10s} {'biases':7s} {'I(term) [A]':>16s}  result")
    print("-" * 72)
    for name, source in cases:
        workdir = pathlib.Path(tempfile.mkdtemp(prefix=f"parity_{name}_")) if root is None \
            else root / name
        workdir.mkdir(parents=True, exist_ok=True)
        config = source
        if name in VARIANTS:
            import yaml

            raw = yaml.safe_load(source.read_text(encoding="utf-8"))
            VARIANTS[name](raw)
            config = workdir / "input.yaml"
            config.write_text(yaml.safe_dump(raw), encoding="utf-8")
        gui = _run_gui(config, workdir, env)
        cli = _run_cli(config, workdir, env)
        problems = _compare(name, gui, cli, workdir)
        failures += bool(problems)
        terminal = gui["currents_A"][-1] if gui["currents_A"] else float("nan")
        print(f"{name:16s} {gui['decision']:10s} {len(gui['biases_V']):<7d} "
              f"{terminal:>16.9e}  {'OK' if not problems else 'MISMATCH'}")
        for problem in problems:
            print(f"    - {problem}")
    print("-" * 72)
    print("PASS" if not failures else f"REJECTED: {failures} case(s) differ")
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
