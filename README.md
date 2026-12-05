# miniTCAD

一维硅 PN 结漂移-扩散模拟器（课程作业，8 周，A/B 两人协作）。
内核为**无量纲**有限体积离散：Scharfetter–Gummel 边通量 + 中能级 SRH + 唯一残差 `F(X)`；
求解器内部使用**准费米能级**变量 `(u, eta_n, eta_p)`（A 的 `b195ce5` 精度重构），
对外仍是物理状态 `State(u, n, p)`。

规范与任务清单见 `目的与规划.md`；B 的后续计划见 `docs/B_roadmap.md`。

## 目录结构

```text
src/minitcad/
  core/            B：网格 Mesh1D、分段掺杂、cm-first 材料、接触、State/QFState、NormalizedDevice
  io/              B：YAML 配置校验、cm↔SI 适配、comparison.csv/PNG/收敛报告 writer
  physics/         A：热电压、归一化尺度、中能级 SRH（+ B 的 cm 尺度装配）
  discretization/  A：Bernoulli、Poisson、SG、continuity、唯一残差 evaluate_qf/residual_qf
  solvers/         A：Gummel、Newton、Jacobian + B 的共用收敛判据
  simulation/      B：dc 单点编排、sweep 固定步进/自适应回滚、diagnostics 物理量展开；A：equilibrium 初值
  verification/    B：T10 独立 FD Jacobian oracle（不 import solvers）、T12 网格参考
  api.py           B：run() / write_required_outputs()（GUI 与 CLI 的唯一入口）
  cli.py           B：minitcad validate / solve
  gui/             W8：PySide6 桌面、完整 YAML/表单、后台求解/取消、真实图表与报告
tests/             B 的独立 oracle（T01–T10）、API/CLI/writer 契约、T13 回滚与取消契约、基准快照
scripts/           B：accept_outputs（§12.4 验收器）、run_mesh_convergence（T12 表）、
                   compare_newton_port、diagnose_newton_step、compare_gui_cli（W8 进程级对照）；
                   A：build_windows.bat、run_gui.bat、pyinstaller_hooks/
examples/          cm / SI 同器件 YAML、W4/W5 基准配置与数据快照、SI MMS 验证器
docs/              数学契约、接口会审、数值约定、Gummel/Newton 数学说明、API/用户/GUI 契约、B 路线图
reports/           W2–W8 验收记录（W8 分别记录源码与 Windows EXE 状态）
```

`C2_v1/`（A 在 W2–W5 之间交付代码用的参考树）已于 2026-11-18 移出仓库：它是代码传递副本，
不是本包的组成部分，其中的验收规范已被根目录 `目的与规划.md` 取代。本仓库里凡是
`C2_v1/...` 的路径都指那份快照，可在 `git show b95cb99:C2_v1/...` 或更早的历史里找到。

## 运行

```bash
python -m pytest -q                              # 全量；Qt/EXE 条件与现测结果见 W8 报告
python -m pytest tests/test_week04_gate1.py -q   # T08/T09
python -m pytest tests/test_t10_jacobian.py tests/test_t13_rollback.py -q   # T10/T13

PYTHONPATH=src python -m minitcad.cli validate examples/pn_baseline_0_to_030.yaml
PYTHONPATH=src python -m minitcad.cli solve examples/pn_baseline_0_to_030.yaml \
    --out runs/pn_baseline_0_to_030
# decision: ACCEPTED；写出 comparison.csv / comparison.png / convergence.md
PYTHONPATH=src python -m minitcad.cli solve examples/pn_newton_adaptive_0_to_030.yaml \
    --out runs/pn_newton_adaptive_0_to_030
# Newton + 自适应继续法：中途回滚 2–4 次，仍到达 0.30 V
PYTHONPATH=src python -m minitcad.cli validate runs/pn_baseline_0_to_030/comparison.csv

PYTHONPATH=src python -m examples.verify_poisson   # SI MMS + 正弦加密误差比
```

若未 `pip install -e .`，用 `PYTHONPATH=src` 或依赖 `tests/conftest.py` 的路径注入。
PNG 需要 matplotlib（`pyproject.toml` 的 `dev` extras 已包含）。

## W8 桌面入口

```powershell
python -m pip install -e ".[gui]"
python -m minitcad.gui.app
# 或 minitcad-gui；窗口内 Load baseline / Import YAML 后 Run
python -m minitcad.gui.app --config examples/pn_baseline_0_to_030.yaml
# Windows 已有依赖、无需安装本项目：scripts\run_gui.bat
```

支持工程表单与完整 YAML、后台求解/停止、安全关窗、I-V/物理剖面和固定三文件。
使用说明见 `docs/GUI_USER_GUIDE.md`，打包见 `docs/WINDOWS_BUILD.md`，
现测与剩余发布条件见 `reports/week08_gate3.md`。

同源对照（两个独立进程跑同一份 YAML，逐行比文件）：

```bash
python scripts/compare_gui_cli.py                       # 五个场景
python scripts/compare_gui_cli.py --config path/to.yaml # 单个配置
```

## 当前进度（B 侧）

| 周 | B 的交付 | 状态 | 证据 |
|---|---|---|---|
| W1 | 包骨架、`pyproject.toml`、示例 YAML、`.vscode`、convergence 模板 | 完成 | `pyproject.toml`、`docs/convergence_template.md` |
| W2 | `Mesh1D`、分段掺杂 `C̄`、材料/温度策略、接触、`State`、`NormalizedDevice`、cm↔SI、接口会审、公共 API 冻结 | 完成 | `reports/week02_acceptance.md`、`tests/test_public_api.py` |
| W3 | T01–T07 独立 oracle、反向 PN、`RunResult`+CLI 骨架、22 列 CSV schema、QF 口径核对 | 完成 | `reports/week03_acceptance.md` |
| W4 | T08/T09、基准配置+快照、固定步进扫描、`run()`/CLI 接线、三文件 writer 初版 | 完成（Gate 1 = PASS） | `reports/week04_gate1.md` |
| W5 | FD Jacobian oracle（T10）、自适应扫压与回滚（T13）、取消契约冻结、Newton 并入根包 | 完成 | `reports/week05_acceptance.md` |
| W6 | T11 双求解器正式对照、`run_gates.py` 一键回归 | 完成（Gate 2 = PASS） | `reports/week06_gate2.md` |
| W7 | refine 网格、T12/T14/T15、三文件验收器、API/YAML/CLI 与 GUI 契约冻结、CI | 完成（`w07-core-freeze`） | `reports/week07_core_freeze.md` |
| W8 | PySide6 GUI、GUI/CLI 一致性、T16/T17、Windows onedir 与 T18 测试；B 复核并修复 GUI 退出崩溃与自动化挂死 | 源码 GUI 与构建机 EXE 通过；干净目标机 `NOT_VERIFIED` | `reports/week08_gate3.md` §8–§10 |

**单位契约**：输入 `cm` 或 `si`（适配层换算成 cm）→ 内核无量纲 → writer 按 `output.unit_system` 输出。
**方向契约**：`P(left, x=0) -> N(right, x=L)`，`V_app = V_left - V_right`，`+V` 为正向，右端 0 V。

## 与 A 的同步状态

- 远端 `origin/main` 已包含 A 的 `d53871e`（W3 物理/离散）、`b195ce5`（准费米能级重构）
  与 `e6c8a5f`（Newton + 反向扫压）；B 已同步到 `e6c8a5f`。A 的参考树当时是
  `215 passed`（见 `reports/week07_core_freeze.md`），该副本已按上节说明移出仓库。
- 待 A 处理：Newton 在 0.10–0.15 V 失败（原因未查清）、
  `reverse_sweep.py` 的归口、`area_cm2` 可空与 `normalization.py` 命名分叉
  （见 `docs/a_b_interface_week02.md` §5、`reports/week05_acceptance.md` §8）。
