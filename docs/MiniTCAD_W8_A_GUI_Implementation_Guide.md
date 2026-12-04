# MiniTCAD 第八周：A 负责人 PySide6 GUI 开发与联调实施指导（新版仓库适配）

> **文档版本**：W8-A v1.0 · 2026-11-23
> **实现基准**：用户上传的 `miniTCAD-main.zip`（内部根目录 `miniTCAD-main/`）
> **辅助参考**：`MiniTCAD_1D_PN_8周实施验收规范_cm工程单位版_VSCode.md`（旧版任务与 Gate 定义）
> **目标读者**：A（GUI 开发与数值结果展示 Owner）、B（公共 API/独立验收/Windows 发布 Owner）
> **使用方式**：本文件可直接作为仓库 `docs/WEEK08_A_GUI_IMPLEMENTATION_GUIDE.md`。文中“已存在”表示新版 ZIP 中核实的代码；“建议新增”是本指南提出的实现方案，不表示项目已有。

---

## 0. 先读结论：这周到底交付什么

**A 的 W8 工作不是重新开发 Poisson、SG、SRH 或 Newton，而是把当前 `minitcad` 计算核心包装为可靠的桌面入口。** 最低交付：

1. 可启动的 PySide6 主窗口：明确 **P(left) → N(right)**、`V_app = V_left - V_right`、`+V` 正向、右端接地。
2. 导入 YAML、修改工程参数、编辑高级 YAML、校验并保存；参数不丢失（尤其 `regions`、`mesh.refined/segmented` 和 adaptive sweep）。
3. 使用工作线程调用 **现有** `minitcad.run()`；真实进度、协作式停止、不阻塞 GUI。
4. 通过 `RunResult` 展示实际 `I–V`、电势、载流子、电场、电子/空穴/总电流与失败偏压。
5. 每次求解经 `minitcad.write_required_outputs()` 写出恰好 **`comparison.csv`、`comparison.png`、`convergence.md`**；GUI 判决与报告一致。
6. 源码 GUI 启动/配置/运行/取消测试、用户手册；与 B 共同完成 GUI/CLI 对照，协助 Windows EXE 验收。

**W8 完成标准**不是“能弹出窗口、能画图”，而是：相同 YAML → GUI 与 CLI 使用同一算法入口 → 可审计的相同物理结果与失败语义 → 三文件验收通过。

### 0.1 本指南的优先级

| 级别 | 必需交付 | 可以暂缓 |
|---|---|---|
| P0（必须） | 启动、YAML 校验、真实 `run()`、线程、取消、已接受点 I–V、失败表、三文件与报告判决 | 主题切换、动画、实时计算中曲线、任意自定义输出 |
| P1（本周完成） | 参数面板、高级 YAML、物理剖面多图、配置/错误说明、T16/T17 自动测试和用户手册 | 复杂数据筛选器、曲线样式编辑器 |
| B 主责 | Windows onedir 打包、EXE 目标机器测试、独立端到端验收、T01–T15 回归 | A 不应独自承诺打包已经通过 |

---

## 1. 新版 ZIP 的真实状态与旧 `.md` 的差异

### 1.1 已确认的文件与事实

| 新版仓库证据 | 事实 | W8 对策 |
|---|---|---|
| `docs/gui_api_contract.md` | 明确规定 GUI 的公共 API、线程、取消、三文件和结果字段 | 以该文档为调用契约 |
| `docs/api_reference.md`、`tests/test_w07_freeze.py` | 包级导出 **6 个函数**，字段和签名已冻结 | GUI 不重命名接口；尽量不直构 `DeviceConfig` |
| `src/minitcad/api.py` | `run(config, progress, should_stop)` 是同步函数；writer 返回固定三个绝对路径 | 在工作线程中调用二者 |
| `src/minitcad/simulation/run_result.py` | `RunResult` 包含 `attempts/successful/decision/failure_reason/run_id/config_sha256` | 区分尝试失败、总体判决和用户取消 |
| `src/minitcad/simulation/diagnostics.py` | `fields_for_attempt()` 返回物理单位的 `NodeFields/EdgeFields/BiasFields` | GUI 绘图读取此层，不复制数值计算 |
| `src/minitcad/io/config.py` | `parse_config_dict()` 校验字典；`save_config()` 统一保存为 cm YAML | 表单与 YAML 统一走已有解析器 |
| `core/device.py`、`examples/*.yaml` | 真实扫描字段是 `step_V`，也支持 `adaptive`；网格有 `uniform/segmented/refined` | 不仅做旧文档里的单个 `initial_step_V` 控件 |
| `reports/week07_core_freeze.md`、`reports/week06_gate2.md` | 记录 W7 冻结与补做的 Gate 2；Newton 部分工况有历史失败记录 | GUI 不能把已知算法回滚显示成绘图错误 |
| ZIP 文件清单 | **不存在** `src/minitcad/gui/`、`apps/minitcad_gui.py`、`scripts/build_windows.bat`、GUI 测试 | 这些是 W8 新建项，不能当成既有功能 |

**本次复核**：在解压的新版仓库中运行了 `tests/test_w07_freeze.py`、`tests/test_cancel_contract.py`、`tests/test_io_writer.py`、`tests/test_public_api.py`、`tests/test_t14_output.py`，结果为 **56 passed（2026-11-23 环境）**。该结果只覆盖所列测试，不等于 GUI、Windows T18 或全套科学 Gate 已重新验收。W7 报告所述 `385 passed` 是仓库的历史记录，不在本次复核中冒充现测。

### 1.2 必须认清的“版本坑”

1. **内部求解器已有准费米（QF）表示**：`src/minitcad/core/state.py` 里有 `QFState`；但对外 `SolveResult.state` 仍给出可使用的 `State(u,n,p)`。GUI 不访问/修改 QF 迭代变量，也不自行重建 `F(X)`。
2. **终端电流取最右侧网格边**：当前 `BiasFields.terminal_current_density_A_cm2()` 返回 `edge.jtotal_A_cm2[-1]`，与旧 `.md` 中“左端第一边”不一致。W8 图表、对照均统一使用 **当前代码中的 `BiasFields.terminal_current_A()`**，差异作为 A/B 文档待确认事项登记，不擅自改物理核心。
3. **取消不是立刻强杀**：`should_stop()` 只在两次偏压尝试之间检查；`RunResult.decision == "REJECTED"`，`failure_reason == "CANCELLED"`。取消前的成功点应保留，仍可输出三文件。
4. **自适应中的 `FAIL` 不等于整个运行失败**：失败尝试可能回滚，最后仍到达 `stop_V`，此时总体 `decision` 可以为 `ACCEPTED`。不要因 `attempts` 中出现 FAIL 就覆盖 `RunResult.decision`。
5. **SI 配置保存归一化为 cm**：`save_config()` 固定输出 `units.system: cm`。SI 输入保存后物理值等价，但 `input_unit_system` 和 `config_sha256` 可能变化。不能把“保存前后指纹不变”作为 SI 模式的断言。
6. **旧规范 `initial_step_V` 与现有配置不同**：当前首选字段 `sweep.step_V`；解析器也兼容 `initial_step_V`，但 `save_config()` 写成 `step_V`。GUI 统一只编辑 `step_V`。
7. **三文件 writer 逐个写，不保证整组三文件的原子事务**：GUI 应默认每次创建**全新且唯一的输出子目录**，`overwrite=False`。只有用户明确确认覆盖时才覆盖；不要声称已有 writer 实现了三文件原子替换。
8. **T18 尚未发生**：仅有 Linux/macOS 源码 GUI/离屏 Qt 测试不足以证明 Windows EXE 通过。

### 1.3 主持 A/B 交接时需确认的事项

- 当前源内核由 B 的冻结接口供 GUI 使用；A 不改 `RunResult` 字段、writer schema、`State` 定义或电流规则。
- `parse_config_dict()` 对配置字典做大量验证，但一些**建网格阶段**错误可能只在 `build_device()`/`run()` 时出现。GUI 必须把这种错误显示为“配置/器件构建失败”，不能吞掉；若要增加纯预检公共函数，先和 B 评审契约，不在 GUI 偷写第二套检查器。
- `output.unit_system` 只决定 writer 的 cm/SI 文件；`fields_for_attempt()` 当前恢复的是 **cm 物理数据**。W8 GUI 图轴可固定明确标 `cm` 系单位；即使导出选择 SI，也不能把 cm 数值误标为 SI。

---

## 2. 推荐代码结构（与现有 `src/` 包布局直接兼容）

**只添加 GUI 层；不复制 core/physics/solvers。**

```text
miniTCAD-main/
├── src/minitcad/
│   ├── api.py                           # 已有：B 提供的 run / writer
│   ├── simulation/diagnostics.py        # 已有：物理量恢复
│   ├── io/config.py                     # 已有：YAML 校验与保存
│   └── gui/                             # W8 A 新增
│       ├── __init__.py
│       ├── app.py                       # QApplication、启动选项、--smoke-test
│       ├── main_window.py               # 主窗口、状态机、按钮和结果分页
│       ├── form_model.py                # YAML 字典 ↔ 表单，合并数据，调用配置校验
│       ├── worker.py                    # QThread 与进度/取消/写文件
│       └── plots.py                     # FigureCanvas、绘图数据转换/渲染
├── apps/
│   └── minitcad_gui.py                  # W8 A 新增：桌面/打包入口
├── tests/
│   ├── test_gui_qt_smoke.py              # W8 A 新增
│   ├── test_gui_config.py                # W8 A 新增
│   ├── test_gui_worker.py                # W8 A 新增
│   └── test_gui_plots.py                 # W8 A 可选；建议做最小真实数据断言
├── docs/
│   ├── gui_api_contract.md              # 已有：只读依赖
│   ├── WEEK08_A_GUI_IMPLEMENTATION_GUIDE.md  # 本文
│   └── GUI_USER_GUIDE.md                 # W8 A 新增：最终用户说明
├── scripts/
│   └── build_windows.bat                # W8 B 主责新增
└── runs/gui/                             # 每次运行新建子目录；不纳入源码交付
```

**模块职责（防止彼此重复）：**

| 模块 | 允许做 | 禁止做 |
|---|---|---|
| `app.py` | 创建 QApplication、启动窗口、烟雾测试入口 | 求解偏压、生成物理数据 |
| `main_window.py` | Qt 界面、按钮、状态切换、线程生命周期 | 直接调用 Poisson/SG/Newton、主线程执行 `run()` |
| `form_model.py` | 组合/解析 YAML、应用表单改动、传递异常 | 自己推测单位、跳过 schema 校验、丢弃未展示字段 |
| `worker.py` | 同步 `run()` 的后台运行、发信号、取消、writer | 直接操作界面控件、强杀求解线程 |
| `plots.py` | 从真实 `RunResult` / `BiasFields` 画图 | 重新计算电流/理论值、画假“理想”曲线 |
| `GUI_USER_GUIDE.md` | 运行步骤、输入解释、结果和失败码 | 把未实测 Windows 发布写作已通过 |

### 2.1 单向数据流

```text
YAML 原文 ──yaml.safe_load──> 可编辑 dict ──表单修改/高级 YAML──>
                                             minitcad.parse_config_dict
                                                       │ DeviceConfig
                            ┌──────────────────────────┘
                            ▼
                      SimulationWorker [QThread]
                            │ minitcad.run(config, progress, should_stop)
                            ▼
                         RunResult
                     ┌────────┴─────────────────────┐
                     ▼                              ▼
       主线程：状态与结果页                 工作线程：write_required_outputs
       RunResult.successful                 唯一输出目录下固定三文件
       fields_for_attempt(...)                       │
                     └──────────────┬────────────────┘
                                    ▼
                        三文件路径、打开目录、最终判决
```

主线程只负责控件与图形；计算线程通过 Qt signals 传递轻量事件和最终对象，**不要从工作线程直接改 QLabel/QTableWidget/Matplotlib 画布**。

---

## 3. 建议的界面布局和交互规格

### 3.1 1200–1440 px 桌面宽度的主窗口

建议窗口初始约 `1280×800`，最小约 `1080×680`，中央用 `QSplitter(Qt.Horizontal)` 分成左侧参数（约 35%）与右侧结果（约 65%）。左侧 `QScrollArea` 防小屏溢出，右侧结果使用 `QTabWidget`，底部日志/状态可折叠。

```text
┌────────────────────────────────────────────────────────────────────────────────────┐
│ MiniTCAD | 1D Silicon PN                              READY / RUNNING / ...       │
│ P(left) → N(right) | V_app = V_left − V_right | +V forward | right = 0 V            │
│ [Import YAML] [Save YAML] [Validate] [Run] [Stop] [Open Output Folder]             │
├────────────────────────────────┬───────────────────────────────────────────────────┤
│ DEVICE SETTINGS                │ [I–V & Sweep] [Profiles] [Convergence & Report]   │
│  Input unit: cm  (SI 可导入)    │                                                   │
│  Temperature (K)               │   [真实 I–V 曲线]                                 │
│  Length (cm) / Area (cm²)      │                                                   │
│  Junction / Regions           │   [偏压尝试表：V、PASS/FAIL、iteration、原因]       │
│  NA(left) / ND(right)          │                                                   │
│                                │  Profiles: φ(x), n/p(x), E(x), Jn/Jp/Jtotal       │
│ MESH                           │  Reports: Final decision + failure reason        │
│  Uniform / Refined / Segmented │                                                   │
│  Nodes, refine                │                                                   │
│                                │                                                   │
│ SOLVER & SWEEP                 │                                                   │
│  Gummel / Newton               │                                                   │
│  start / stop / step / adaptive│                                                   │
│  tolerances (advanced)         │                                                   │
│                                │                                                   │
│ [Advanced YAML editor]         │                                                   │
├────────────────────────────────┴───────────────────────────────────────────────────┤
│ Bias attempt: 0.20 V PASS | Saved: .../runs/gui/run_... | Final: ACCEPTED / ...    │
└────────────────────────────────────────────────────────────────────────────────────┘
```

### 3.2 主要组件和交互规则

| 位置 | 推荐 Qt 类 | 规则 |
|---|---|---|
| 顶部方向条 | `QLabel` | 长期可见，不随 Tab 消失；左 P 右 N、偏压定义、右端 0 V |
| 工具栏 | `QPushButton` / `QAction` | Import、Save、Validate、Run、Stop、Open Folder；运行中禁用会改配置的操作 |
| 工程参数 | `QLineEdit` + `QDoubleValidator` 或自写安全数字解析 | 科学计数法直接支持；非数字明确报错；单位在字段标签体现 |
| 网格/solver | `QComboBox`、`QSpinBox`、`QCheckBox` | 支持已有三类 mesh、Gummel/Newton、adaptive |
| 高级 YAML | `QPlainTextEdit` | 适用完整 schema、保留未放入表单的字段；编辑后重新调用 `parse_config_dict` |
| 结果 | `QTabWidget` + Matplotlib `FigureCanvasQTAgg` | 数据全部来自返回结果；失败点在表中可见 |
| 运行状态 | `QLabel`、不定进度 `QProgressBar`、`QPlainTextEdit` 日志 | 自适应没有确定总尝试数，**不显示伪造百分比** |
| 输出 | `QDesktopServices.openUrl(QUrl.fromLocalFile(...))` | 只有实际写出路径才启用 Open Folder |

推荐界面语言：操作说明可以中文，**图形标题/坐标/图例统一英文**，如 `Voltage (V)`、`Current (A)`、`Position (cm)`、`Potential (V)`、`J (A/cm²)`。输入字段应尽量显示清晰的工程单位。

### 3.3 UI 状态机（不要只用布尔量拼凑）

| 状态 | 触发 | Run | Stop | 编辑输入 | 结果 |
|---|---|---:|---:|---:|---|
| `READY` | 启动/已加载合法配置 | 可用 | 禁用 | 可用 | 上次结果可保留但需标“旧运行” |
| `INVALID_CONFIG` | 配置解析错误 | 禁用 | 禁用 | 可用 | 给出字段级错误 |
| `RUNNING` | Worker.start | 禁用 | 可用 | 禁用 | 显示真实偏压尝试，不推测最终成功 |
| `STOP_REQUESTED` | 点击停止 | 禁用 | 禁用 | 禁用 | 提示“将在当前偏压尝试结束后取消” |
| `ACCEPTED` | `RunResult.decision == ACCEPTED` | 可用 | 禁用 | 可用 | 展示全部通过点与三文件 |
| `REJECTED` | `RunResult.decision == REJECTED` | 可用 | 禁用 | 可用 | 失败原因、回滚/已接受点、三文件 |
| `ERROR` | 异常/写文件失败 | 可用（排错后） | 禁用 | 可用 | 保留已产生的 RunResult；清楚标记文件状态 |

**切换配置但尚未运行**时应把结果页显示为“Previous run · SHA xxxx”，不要让旧曲线冒充新配置结果。

### 3.4 Day 1 可直接复制的窗口骨架（后续逐步替换占位内容）

下面这个 `main_window.py` **是新代码建议**，在安装 `PySide6` 后能构造窗口；其中“配置摘要、图形、报告”最初是占位区，Day 2–4 再接真实数据，不是宣称已经完成 GUI。

```python
# src/minitcad/gui/main_window.py（Day 1 窗口骨架）
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QMainWindow, QWidget, QLabel, QPushButton, QSplitter, QScrollArea,
    QVBoxLayout, QHBoxLayout, QFormLayout, QTabWidget, QPlainTextEdit,
)


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.worker = None
        self.setWindowTitle("MiniTCAD | 1D Silicon PN Junction")
        self.resize(1280, 800)
        self.setMinimumSize(1080, 680)

        root = QWidget(self)
        main = QVBoxLayout(root)
        self.setCentralWidget(root)

        title = QLabel("MiniTCAD  /  1D PN Junction Simulator")
        title.setStyleSheet("font-size: 19px; font-weight: 600;")
        main.addWidget(title)
        orientation = QLabel(
            "P(left) → N(right)    |    V_app = V_left − V_right"
            "    |    +V = forward    |    right = 0 V"
        )
        main.addWidget(orientation)

        toolbar = QHBoxLayout()
        self.btn_import = QPushButton("Import YAML")
        self.btn_save = QPushButton("Save YAML")
        self.btn_validate = QPushButton("Validate")
        self.btn_run = QPushButton("Run")
        self.btn_stop = QPushButton("Stop")
        self.btn_open = QPushButton("Open Output Folder")
        self.btn_run.setEnabled(False)   # 未通过配置校验，禁止启动
        self.btn_stop.setEnabled(False)
        self.btn_open.setEnabled(False)
        for button in (
            self.btn_import, self.btn_save, self.btn_validate,
            self.btn_run, self.btn_stop, self.btn_open,
        ):
            toolbar.addWidget(button)
        main.addLayout(toolbar)

        splitter = QSplitter(Qt.Orientation.Horizontal)
        main.addWidget(splitter, stretch=1)

        # 左侧可滚动参数面板
        left_scroll = QScrollArea()
        left_scroll.setWidgetResizable(True)
        left_content = QWidget()
        left_layout = QVBoxLayout(left_content)
        left_form = QFormLayout()
        self.lbl_temperature = QLabel("—")
        self.lbl_length = QLabel("—")
        self.lbl_mesh = QLabel("—")
        self.lbl_solver = QLabel("—")
        self.lbl_sweep = QLabel("—")
        left_form.addRow("Temperature", self.lbl_temperature)
        left_form.addRow("Length", self.lbl_length)
        left_form.addRow("Mesh", self.lbl_mesh)
        left_form.addRow("Solver", self.lbl_solver)
        left_form.addRow("Sweep", self.lbl_sweep)
        left_layout.addLayout(left_form)
        left_layout.addWidget(QLabel("Advanced YAML"))
        self.yaml_editor = QPlainTextEdit()
        self.yaml_editor.setPlaceholderText("Import a YAML file first")
        left_layout.addWidget(self.yaml_editor, stretch=1)
        left_scroll.setWidget(left_content)
        splitter.addWidget(left_scroll)

        # 右侧分页：后续替换为 FigureCanvas 与真正的报表控件
        self.tabs = QTabWidget()
        self.tabs.addTab(QLabel("I–V figure and bias attempts (Day 4)"), "I–V & Sweep")
        self.tabs.addTab(QLabel("Potential / carriers / field / currents"), "Profiles")
        self.tabs.addTab(QLabel("Convergence and final decision"), "Report")
        splitter.addWidget(self.tabs)
        splitter.setSizes([430, 850])

        self.status_label = QLabel("READY | Import a YAML configuration")
        main.addWidget(self.status_label)
```

新增的应用入口 `app.py` 可以这样实现：

```python
# src/minitcad/gui/app.py（Day 1 启动与 smoke-test）
from __future__ import annotations
import argparse
import sys
from pathlib import Path
from PySide6.QtCore import QTimer
from PySide6.QtWidgets import QApplication
from minitcad.gui.main_window import MainWindow


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="MiniTCAD desktop GUI")
    parser.add_argument("--smoke-test", metavar="PATH")
    args = parser.parse_args(argv)

    app = QApplication(sys.argv[:1])
    window = MainWindow()
    window.show()

    if args.smoke_test:
        def finish_smoke():
            target = Path(args.smoke_test)
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(
                f"visible={window.isVisible()}\n", encoding="utf-8"
            )
            app.quit()
        QTimer.singleShot(100, finish_smoke)

    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
```

再创建空的 `src/minitcad/gui/__init__.py`，以及 `apps/minitcad_gui.py`（代码见 §7.1），即可尝试 `python -m minitcad.gui.app --smoke-test runs/qt_smoke.txt`。这份 smoke 标记只是开发演示：真正自动测试应写在 `tmp_path`，**不要**放进正式求解结果目录。

---

## 4. 配置表单如何正确使用新版 YAML

### 4.1 初始 YAML 与控件映射（实际字段）

首个基线：`examples/pn_baseline_0_to_030.yaml`；Newton 压力/取消：`examples/pn_newton_adaptive_0_to_030.yaml`；SI 输入：`examples/pn_left_p_right_n_si.yaml`。

| UI 标签 | YAML 键 | 注意 |
|---|---|---|
| Input units | `units.system` | `cm` 或 `si`；不同模式字段后缀不同 |
| Device length | `device.length_cm` 或 `length_m` | 正数；标签应动态跟随单位 |
| Device area | `device.area_cm2` 或 `area_m2` | 当前 `DeviceConfig` 要求正面积 |
| Temperature | `device.temperature_K` | 严格正；不能默认为任意温度都沿用 300 K 材料参数 |
| Intrinsic density | `material.intrinsic_density_cm3` 或 `_m3` | 与当前声明单位一致 |
| Electron/hole mobility | `material.mobility_n_cm2_per_Vs` 等 | SI 对应 `_m2_per_Vs` |
| Lifetime | `material.lifetime_n_s/p_s` | 生命周期值不随 cm/SI 换算 |
| P/N doping | `regions[*].acceptor_cm3/donor_cm3` 等 | 不要仅保留两段：对任意 region 列表保真 |
| Mesh type | `mesh.type` | `uniform` / `refined` / `segmented` |
| Mesh nodes | `mesh.nodes` | 对 uniform/refined 有效 |
| Junction refine | `mesh.refine` | refined 使用，`>=1`；推荐基准 `20`，非普适最佳 |
| Segmented mesh | `mesh.breakpoints` + `mesh.per_segment_nodes` | 在高级 YAML 中完整编辑即可，面板可只提供只读摘要 |
| Reference scale | `normalization.reference_diffusivity_cm2_s` 或 `reference_mobility...` | 二者**恰选一个**；默认示例 D0=10 cm²/s |
| Solver | `solver.method` | `gummel` / `newton` |
| Solver accuracy | `solver.tol_residual`、`tol_update`、`max_iter` | 优先留在高级项，不默默调低阈值 |
| Bias sweep | `sweep.start_V`、`stop_V`、`step_V` | 当前新版实际字段：`step_V` |
| Adaptive | `sweep.adaptive`、`min_step_V`、`max_step_V`、`grow_factor`、`shrink_factor` | 自适应时步长应落区间内 |
| Output format | `output.unit_system` | 只改变三文件 writer 的单位，不改变核心状态 |
| Output directory | `output.directory` | 可显示为建议路径；GUI 默认另建每次运行的唯一目录 |

`contacts` 固定左 P、右 N、右 0 V、`bias_definition: left_minus_right`。普通表单不提供“把方向反过来”的选项；高级 YAML 若改错则通过解析器拒绝。

### 4.2 推荐的“一份配置来源”实现方法

**不要**在表单中构造一份只包含 10 个字段的新 YAML，导致 `regions`、非均匀 mesh、material 特性和自适应设置被丢弃。

- 加载：`raw = yaml.safe_load(path.read_text(encoding="utf-8"))` 作为可编辑全量字典，随后 `config = minitcad.load_config(path)` 用公共 API 验证；保留原文件路径与是否已修改。
- 基本表单：只修改 `copy.deepcopy(raw)` 的**对应嵌套键**，其他键原样保留。修改后调用 `minitcad.parse_config_dict(updated)`，验证成功才提交本次编辑。
- 高级 YAML：由 `QPlainTextEdit` 文本 `yaml.safe_load(...)` 得到字典，再调用 `parse_config_dict`；成功后更新摘要/表单。失败时保留用户文本、显示错误、禁用 Run。
- 保存：**总是**先由 `parse_config_dict` 得到 `DeviceConfig`，再调用 `minitcad.save_config(config, path)`；它会规范化格式/移除原始注释，UI 必须明确提示这一点。
- 使用 SI 文件：保留 `units.system: si` 的原始单位后缀和原值用于显示/编辑；保存前提示“将按 cm 规范化写出，物理器件不变但配置 SHA 会变”。若不能在 Day 2 做完 SI 表单，最小方案是 SI 只开放高级 YAML，基本表单只读并说明原因，而不是静默当成 cm。

**技术注意**：`QDoubleSpinBox` 不总是适合展示 `1e-16` 至 `1e+16` 的科学计数精度；工程数值字段优先用 `QLineEdit`，转换时 `float(text)` 并检查 `math.isfinite`，不要吞掉无效数字。布尔值（`adaptive`）用 `QCheckBox`，节点数用 `QSpinBox`。真正的业务校验仍交给 `parse_config_dict()`。

### 4.3 一个可复制的 `form_model.py` 核心思路

```python
# 建议新增 src/minitcad/gui/form_model.py（关键逻辑示例，不是完整 UI）
from copy import deepcopy
import yaml
import minitcad

class FormModel:
    def __init__(self, raw: dict):
        self.raw = deepcopy(raw)
        self.config = minitcad.parse_config_dict(self.raw)

    def apply_changes(self, patches: dict[tuple[str, ...], object]):
        candidate = deepcopy(self.raw)
        for path, value in patches.items():
            target = candidate
            for key in path[:-1]:
                target = target[key]
            target[path[-1]] = value
        validated = minitcad.parse_config_dict(candidate)
        self.raw, self.config = candidate, validated  # 验证后才提交
        return validated

    def replace_advanced_yaml(self, text: str):
        data = yaml.safe_load(text)
        validated = minitcad.parse_config_dict(data)
        self.raw, self.config = deepcopy(data), validated
        return validated

    def save(self, path):
        return minitcad.save_config(self.config, path)
```

该最小示例的 `patches` 适合 `device/solver/sweep` 这种字典路径；`regions` 列表编辑应另实现表格模型，或在本周保留高级 YAML 编辑，**不使用这个示例对列表下标做错误索引**。读取/保存 YAML 文字时应统一以 UTF-8 编码。

---

## 5. 真实计算：工作线程、进度和协作式停止

### 5.1 先写出不经过 GUI 的最小 API 验证

在项目根目录执行：

```bash
python -m pip install -e ".[gui,dev]"
python -m pytest -q tests/test_w07_freeze.py tests/test_cancel_contract.py
python -m minitcad.cli solve examples/pn_baseline_0_to_030.yaml --out runs/w8_cli_baseline
python scripts/accept_outputs.py runs/w8_cli_baseline
```

若验收脚本或核心测试失败，**先记录现有基线问题并通知 B**；不要靠 GUI 对数值结果进行修饰以“通过”。

### 5.2 建议的 `worker.py` 骨架

```python
# 建议新增 src/minitcad/gui/worker.py
from __future__ import annotations
from pathlib import Path
from threading import Event
from PySide6.QtCore import QThread, Signal
import minitcad

class SimulationWorker(QThread):
    progressed = Signal(float, str)   # 偏压（V）、PASS/FAIL；不是百分比
    run_ready = Signal(object)        # RunResult，成功/拒绝/取消都走它
    output_ready = Signal(object)     # tuple[str, str, str]
    failed = Signal(str)              # 未捕获异常或文件写入异常

    def __init__(self, config, output_dir: Path, parent=None):
        super().__init__(parent)
        self.config = config
        self.output_dir = Path(output_dir)
        self._stop_event = Event()

    def request_stop(self):
        self._stop_event.set()

    def run(self):
        try:
            result = minitcad.run(
                self.config,
                progress=lambda bias, status: self.progressed.emit(float(bias), status),
                should_stop=self._stop_event.is_set,
            )
        except Exception as exc:
            self.failed.emit(f"Run exception: {type(exc).__name__}: {exc}")
            return

        # 即使 result.decision == REJECTED（包括 CANCELLED），也保留结果与文件。
        self.run_ready.emit(result)
        try:
            paths = minitcad.write_required_outputs(
                result, str(self.output_dir), overwrite=False
            )
        except Exception as exc:
            self.failed.emit(f"Output exception: {type(exc).__name__}: {exc}")
            return
        self.output_ready.emit(paths)
```

**为什么这么写**：`Event` 比跨线程共享普通布尔值的语义更清晰；`progressed` 只传递已尝试的 `(bias,status)`；`run_ready` 和 `output_ready` 分开发送，这样**即使写文件失败也不会丢掉已经计算出的 RunResult**。如在 UI 使用多次 Run，保留 `self.worker` 强引用，收到 `QThread.finished` 后再允许下一次启动。

### 5.3 主窗口连接 Worker 的推荐方式

```python
# main_window.py 的方法示意；btn_*、update_* 等由 UI 初始化创建
from datetime import datetime
from pathlib import Path
from uuid import uuid4
from PySide6.QtCore import Qt


def start_simulation(self):
    config = self.form_model.config  # 已通过 parse_config_dict()
    folder = f"run_{datetime.now():%Y%m%d_%H%M%S}_{uuid4().hex[:6]}"
    out_dir = Path("runs/gui") / folder
    self.worker = SimulationWorker(config, out_dir, self)
    self.worker.progressed.connect(self.on_progress)
    self.worker.run_ready.connect(self.on_run_ready)
    self.worker.output_ready.connect(self.on_output_ready)
    self.worker.failed.connect(self.on_worker_error)
    self.worker.finished.connect(self.on_worker_finished)
    self.set_ui_state("RUNNING")
    self.worker.start()


def stop_simulation(self):
    if self.worker is not None and self.worker.isRunning():
        self.worker.request_stop()
        self.set_ui_state("STOP_REQUESTED")
```

`QThread.finished` 表示**线程退出**，不代表科学判决 `ACCEPTED`。在 `on_run_ready(result)` 中应使用 `result.decision` 设置最终运行结论；写文件还未完成时先显示“计算完成，正在写三文件”，等 `on_output_ready` 才开放 Open Folder。`on_worker_error` 显示异常时要保留已经收到的 `RunResult`，不得将其默默改写成 `ACCEPTED`。

**关闭窗口注意**：正在计算时点击关闭，弹出“请求取消并在当前偏压结束后关闭”；调用 `request_stop()`，本次 `closeEvent` 先 `ignore()`，等 `finished` 信号再关闭。不可在仍运行时销毁 QThread 或调用 `terminate()`。

### 5.4 真实进度如何展示

- 固定扫压可显示计划偏压数（`len(config.sweep.biases())`），但进度记录仍应来自 `progress` 而非 UI 推测。
- 自适应扫压因失败缩步/回滚，尝试数量不固定：进度条用 busy/indeterminate (`setRange(0,0)`)，旁边显示 `Attempted 0.15 V · FAIL · rollback` 等真实日志。
- 取消不打断当前单点：停止按钮在用户点击后禁用，文字变为 `Stopping after current bias...`。**边界情形**：如果用户点击 Stop 时最后一个终点偏压已经开始且此后不再检查 `should_stop()`，运行仍可能正常到达 `stop_V` 并返回 `ACCEPTED`；界面必须尊重实际 `RunResult`，不能凭“点过停止”强改为 CANCELLED。
- 不在 `progress` 回调中调用任何 QWidget 方法；只通过 Signal 改主线程 GUI。

---

## 6. 结果页：真实数据、位置单位与判决

### 6.1 数据源不是 CSV，也不是手工理论公式

```python
from minitcad.simulation.diagnostics import fields_for_attempt

# run_result 是 minitcad.run(...) 的返回对象
for attempt in run_result.successful:   # 只画 PASS 状态
    fields = fields_for_attempt(run_result.config, run_result.device, attempt)
    if fields is None:
        continue
    voltage_v = fields.bias_V
    current_a = fields.terminal_current_A(run_result.config.area_cm2)
```

`fields_for_attempt()` 是**读取已接受求解结果并恢复物理量**的现有模块，它不是新求解器；符合“GUI 不造第二套物理”的要求。

| 图形/字段 | 数据来源 | 默认图轴 |
|---|---|---|
| I–V | `fields.bias_V`、`fields.terminal_current_A(config.area_cm2)` | `Voltage (V)` / `Current (A)` |
| 电势 | `device.mesh.x_nodes_cm`、`fields.node.phi_V` | `Position (cm)` / `Potential (V)` |
| 载流子 | `fields.node.n_cm3`、`p_cm3` | `Position (cm)` / `Density (cm^-3)`；y 轴 `semilogy` |
| 掺杂（可选） | `fields.node.nd_cm3`、`na_cm3` | `Position (cm)` / `Doping (cm^-3)` |
| 电场 | `fields.edge.position_cm`、`fields.edge.E_V_cm` | `Position (cm)` / `Electric Field (V/cm)` |
| 电流分量 | `fields.edge.jn_A_cm2`、`jp_A_cm2`、`jtotal_A_cm2` | `Position (cm)` / `Current Density (A/cm^2)` |
| 收敛 | `attempt.result.iterations`、`residual_norm`、`update_norm`、`reason` | 表格/文本，包含失败点 |
| 最终判决 | `run_result.decision`、`failure_reason`、`accepted` | `ACCEPTED/REJECTED`，不要由图像形状推断 |

**重要**：`node` 数组长度为 `M`；`edge` 数组长度为 `M−1`。电场和 J 必须用边中点 `edge.position_cm`，不能在没有说明的情况下当成节点位置。`fields_for_attempt` 给出的所有位置、浓度、电场、电流密度是 cm 工程单位；若输出文件设置 `si`，GUI 图仍标 cm，不得只改轴标却不改数据。将来做 SI 显示需经明确审查的显示适配，W8 不作为 P0。

### 6.2 一个最小可扩展的 I–V 绘制函数

```python
# 建议新增 src/minitcad/gui/plots.py 的一部分
from minitcad.simulation.diagnostics import fields_for_attempt


def draw_iv(ax, run_result):
    ax.clear()
    xs, ys = [], []
    for attempt in run_result.successful:
        fields = fields_for_attempt(run_result.config, run_result.device, attempt)
        if fields is not None:
            xs.append(fields.bias_V)
            ys.append(fields.terminal_current_A(run_result.config.area_cm2))
    if xs:
        ax.plot(xs, ys, marker="o", linewidth=1.5, label="Accepted biases")
        ax.legend()
    else:
        ax.text(0.5, 0.5, "No accepted bias points", ha="center",
                va="center", transform=ax.transAxes)
    ax.set_xlabel("Voltage (V)")
    ax.set_ylabel("Current (A)")
    ax.set_title("I-V — P(left) to N(right)")
    ax.grid(True, alpha=0.25)
    ax.figure.canvas.draw_idle()
```

在 PySide6 中使用 Matplotlib `FigureCanvasQTAgg`（建议导入 `from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg`）。先创建固定 Canvas，之后用 `ax.clear()` 和 `draw_idle()` 更新；不要每次偏压尝试都新建一批 Figure 导致内存累积。`FigureCanvas` 和绘图操作只在主线程进行。

### 6.3 右侧 Tab 建议

**Tab A — I–V & Sweep（默认）**：上方全扫压 I–V，下方 `QTableWidget`：`# | Bias (V) | Status | Iterations | Residual | Runtime (s) | Solver reason | Sweep note`。表格按 `run_result.attempts` 的真实顺序，**失败与回滚点也要列出**。选中已通过偏压后联动 Profiles。

**Tab B — Profiles**：同一偏压的 `φ(x)`、`n/p(x)`、`E(x)`、`Jn/Jp/Jtotal(x)` 四面板；浓度 `semilogy`；状态无解时展示 `No converged state for selected attempt`，不画伪图。

**Tab C — Convergence & Report**：醒目展示 `RunResult.decision`、`failure_reason`、`run_id`、`config_sha256`；每偏压迭代数及收敛情况；三文件生成后用 `QPlainTextEdit`/只读预览展示 `convergence.md` 的内容。**报告中的 Final decision 和 UI 必须相同**。

**Tab D（非必须） — Files**：打开输出目录、打开 CSV/PNG/MD；不要把导出的 `comparison.png` 与 GUI 自己画的图混为“完全像素一致”，验收要求数据与科学语义一致。

### 6.4 三类运行结果的展示原则

| 场景 | GUI 状态 | 偏压表 | 图与文件 |
|---|---|---|---|
| 全部目标到达 | `ACCEPTED` | 所有实际尝试，可含自适应回滚 FAIL | 只画成功点；写三文件 |
| 固定步进某点失败 | `REJECTED` + `FAIL at ...` | 保留已成功点、最后失败及原因 | 只画已成功点；写带失败证据的三文件 |
| 用户取消 | `REJECTED` + `CANCELLED` | 保留取消前已尝试点 | 已接受状态仍画；写三文件，即使全无成功点也如实处理 |

`attempt.status` 是单点，`RunResult.decision` 是总体；**二者不能互相替换**。

---

## 7. 入口、安装、烟雾测试与 VS Code 工作流

### 7.1 建议的最小启动入口

`src/minitcad/gui/app.py` 对外暴露 `main(argv=None)`，`apps/minitcad_gui.py` 只调用它：

```python
# apps/minitcad_gui.py
from minitcad.gui.app import main

if __name__ == "__main__":
    raise SystemExit(main())
```

`app.py` 的建议流程（伪代码）：创建 `QApplication` → `MainWindow` → `show()` → 普通模式 `app.exec()`；若出现 `--smoke-test PATH` 则 `QTimer.singleShot` 在事件循环启动后写入一个简短标记（包括 Qt 版本、`window.isVisible()`）并 `app.quit()`。**烟雾测试只证明 Qt 可构造窗口，不证明仿真通过**。测试标记写到测试临时目录，不能进入求解输出的三文件目录。

### 7.2 环境初始化

Windows PowerShell（建议用 Python 3.11 x64）：

```powershell
py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -e ".[gui,dev]"
.\.venv\Scripts\python.exe -m minitcad.gui.app
.\.venv\Scripts\python.exe -m pytest -q tests/test_gui_qt_smoke.py
```

macOS/Linux（可验证源码 GUI，但不代表 Windows T18）：

```bash
python3 -m venv .venv
./.venv/bin/python -m pip install -e '.[gui,dev]'
./.venv/bin/python -m minitcad.gui.app
./.venv/bin/python -m pytest -q tests/test_gui_qt_smoke.py
```

由于 `pyproject.toml` 现有 `[project.optional-dependencies] gui=["PySide6>=6.5"]`、`dev=["pytest>=7.0", "matplotlib>=3.7"]`，上面的 `.[gui,dev]` 与现有工程一致。**没有 PySide6 时普通数值 CLI 仍应正常使用**；不要在 `minitcad/__init__.py` 顶层无条件导入 GUI。

### 7.3 VS Code 使用顺序

1. 打开解压出的 `miniTCAD-main/` 而非压缩包；选择 `.venv` Python 解释器。
2. 先运行 `python -m pytest -q tests/test_w07_freeze.py tests/test_cancel_contract.py`，记录基线。
3. Day 1 增加 GUI 入口后运行 `python -m minitcad.gui.app --smoke-test <临时文件路径>`。
4. Day 3 用基线 YAML 做一次真正 GUI 扫压；输出目录由 GUI 自行生成 `runs/gui/run_<timestamp>_<suffix>/`。
5. Day 4 对同样 YAML 跑 CLI，执行 `python scripts/accept_outputs.py <GUI输出目录>`；B 比对结果。
6. Day 5 全量回归 `python -m pytest -q`，并保存测试日志（仓库 `reports/` 中，不放 solve 目录）。

---

## 8. 五天落地排期：每天做什么、何时算完成

### Day 1 — 入口 + 窗口骨架 + YAML 加载

**新增**：`gui/__init__.py`、`gui/app.py`、`gui/main_window.py`、`apps/minitcad_gui.py`、`tests/test_gui_qt_smoke.py`。

执行：安装依赖；建立 `QApplication`、主窗口与左右 `QSplitter`；顶部方向条、按钮、`QTabWidget`、状态栏；默认加载 `examples/pn_baseline_0_to_030.yaml` 或用户选择文件。显示温度、长度、面积、solver、mesh、sweep 的**只读摘要**即可，不必第一天实现编辑。

**当日 Gate**：窗口真实弹出；导入合法 YAML 显示正确；非法/不存在路径有错误提示；`--smoke-test` 在可用 Qt 环境下退出码为 0 且标记文件存在；未导入配置时 Run 禁用。

### Day 2 — 表单 + 高级 YAML + 校验保存

**新增**：`gui/form_model.py`、`tests/test_gui_config.py`。

执行：设计字段映射；读入原 YAML 字典，支持更改参数并校验；高级 YAML 可编辑；Save 使用 `minitcad.save_config()`；对 SI 导入明确告知规范化行为。确保 `mesh.refined` 的 `refine` 和 `segmented` 的数组不会因面板没展示而丢失。

**当日 Gate**：T16 关键路径能演示（cm 合法往返，SI 物理等价，非法 `temperature_K` / `units.system` / PN 方向阻止启动；高级 YAML 保留完整配置）。

### Day 3 — 真求解 + 工作线程 + 停止

**新增**：`gui/worker.py`、`tests/test_gui_worker.py`。

执行：把 `minitcad.run()` 放入 QThread；三个回调/信号：偏压完成、RunResult 就绪、文件就绪；`Event` 协作取消；严格的状态机；生成唯一输出路径；工作线程异常显示且不崩溃。先验证普通 Gummel，再验证 Newton adaptive，再验证点击 Stop。

**当日 Gate**：窗口在求解期间可拖动/切 Tab；每个 progress 与 `RunResult.attempts` 一一对应；Stop 在当前尝试之后返回 `REJECTED/CANCELLED`；已通过点仍存在；三文件可读。

### Day 4 — 科学绘图 + 报告 + B 同配置对照

**新增**：`gui/plots.py`；完成结果三个 Tab。

执行：用 `fields_for_attempt()` 展示 I–V、φ、n/p、E、J；失败尝试独立列表；“报表页”读取已经生成的 `convergence.md`，显示最终判决。和 B 确认对照逻辑：同一 YAML 的 `config_sha256`、attempts、偏压、电流与三文件 schema，不比较变化中的 `run_id`、`runtime_s`。

**当日 Gate**：T17 核心演示；GUI 结果与 CLI 对照一致；`scripts/accept_outputs.py` 验收 GUI 输出通过；错误/取消时三文件仍在；误差/理论曲线不被 UI 擅自编造。

### Day 5 — 回归、故障处理、用户手册、Windows 配合

**新增**：`docs/GUI_USER_GUIDE.md`，内部验收记录建议 `reports/week08_gate3.md`（B 整理，A 填 GUI 证据）。

执行：GUI 负例、取消前/中/后、写文件路径碰撞、无成功点、SI 输入、refined 网格；自动测试；配合 B 实机 Windows onedir 构建和 T18；清理临时代码，确认包核心在无 GUI 环境仍可被 CLI 导入。

**当日 Gate**：A 的 GUI 源码和 T16/T17 交付；B 记录 Windows T18 真实结果、EXE 路径和缺陷；对未通过项明确 `FAIL`/`NOT_VERIFIED`，不能靠截图宣布完成。

---

## 9. 可操作的 T16/T17/T18 验收矩阵

### 9.1 T16：GUI 配置（A 编写测试，B 独立复验）

| ID | 测试场景 | 预期 |
|---|---|---|
| C01 | 打开 `pn_baseline_0_to_030.yaml` | 基线值与方向正确 |
| C02 | 改长度、温度、N_A、solver、sweep 后保存再加载 | 新参数生效；cm 配置指纹往返一致 |
| C03 | 改 `temperature_K=-10` / `units.system=foo` | 报错，不调用求解器 |
| C04 | 把 P/N 方向反转或 `contacts.right_voltage_V != 0` | 校验失败，提示原因 |
| C05 | 打开 SI YAML，保存规范化 YAML | cm 物理值等价、`units.system` 变 cm、SHA 可变化 |
| C06 | 打开 refined/segmented YAML 后只改 solver | `mesh.refine` 或分段数组不丢失 |
| C07 | 高级 YAML 写错未知字段如 `adaptiv` | 解析器拒绝，不静默忽略 |
| C08 | 归一化 D0 与 μ0 同时填写或均未填写 | 配置拒绝 |

### 9.2 T17：真实运行、进度与取消

| ID | 测试场景 | 预期 |
|---|---|---|
| R01 | Gummel `pn_baseline_0_to_030.yaml` | GUI 不冻结；到达 0.30 V；正确展示结果 |
| R02 | Newton `pn_newton_adaptive_0_to_030.yaml` | 中途 FAIL/回滚作为尝试显示；最终结论取 RunResult |
| R03 | 点击 Stop | 协作停止；`REJECTED/CANCELLED`；已有点不消失 |
| R04 | 开始前触发取消（测试层注入 `should_stop=lambda:True`） | attempts 可为空，UI 安全处理并写固定三文件（若 writer 可完成） |
| R05 | 单个偏压不收敛 | 失败原因真实；不把失败态当作下一步初值；三文件仍写出 |
| R06 | 同一配置从 GUI 和 CLI 运行 | 规范化配置 SHA、物理量、尝试逻辑一致；run_id/runtime 不要求一样 |
| R07 | 复用已有输出文件名 | 默认不覆盖；生成唯一目录或清晰询问 |
| R08 | UI 图表与 CSV/报告核对 | I–V 只含接受点；最终判决、单位和三文件一致 |
| R09 | 运行中关窗口 | 不销毁仍运行的 QThread；取消完成后安全关闭 |

### 9.3 T18：Windows 桌面发布（B 负责最终判定）

- 真实 Windows 10/11 x64 环境，用有 Python 的构建机执行 PyInstaller **onedir**；随后在“干净环境”测试整个 `dist/MiniTCAD/` 目录（非只拷贝 EXE）。
- EXE 能启动，Qt 插件/Matplotlib 依赖随包可用；打开基线 YAML，0 → 0.30 V 求解成功，三文件及 `scripts/accept_outputs.py` 等价的审计检查完成；也测试非法输入和停止。
- 记录 Windows 版本、Python/PyInstaller/PySide6 版本、依赖、Git SHA、配置 SHA、测试命令、日志、结果目录。若未真机测试，T18=`NOT_VERIFIED`，**不得**写 PASS。

### 9.4 自动化测试建议实现顺序

1. `test_gui_qt_smoke.py`：离屏 `QT_QPA_PLATFORM=offscreen` 下启动 `--smoke-test`，运行后检查标记文件；另在真实桌面打开一次。
2. `test_gui_config.py`：不启动窗口，直接测试 `FormModel` 与 `minitcad.parse_config_dict()` 的保真和非法输入，成本最低。
3. `test_gui_worker.py`：用 monkeypatch 替换 Worker 调用的 `minitcad.run`（人工模拟 progress、慢操作、异常、取消），验证发射的事件和状态；另留**至少一次真实基线集成测试**，避免全部都是 mock。
4. `test_gui_plots.py`：构造真实 `RunResult`，断言绘制的 I–V 点个数等于 `len(run_result.successful)`，失败点未被画入；检查位置长度和轴单位。
5. B 运行 `python -m pytest -q` 和 `python scripts/accept_outputs.py <GUI输出目录>`，再做人工 GUI/CLI 同配置对照。

测试允许用 `pytest.importorskip("PySide6")` 方便无 GUI 的 CI 环境；但 **SKIPPED 不算 T16/T17 PASS**，W8 发布必须提供在实际 Qt 环境运行通过的记录。

---

## 10. Windows 打包对接（B 主责，A 负责入口可打包）

新版 ZIP 的 `scripts/` **还没有** `build_windows.bat`。下述是建议的初版脚本思路，**不是项目已经通过的构建证据**：

```bat
@echo off
setlocal
set "PY=.venv\Scripts\python.exe"
"%PY%" -m pip install pyinstaller
"%PY%" -m PyInstaller --noconfirm --clean --onedir --windowed ^
  --name MiniTCAD --paths src --collect-all matplotlib ^
  apps\minitcad_gui.py
if errorlevel 1 exit /b 1
endlocal
```

脚本须在 Windows 项目根目录运行。Qt 平台插件通常由 PyInstaller 的 PySide6 hooks 处理；若缺失，B 应检查打包日志与实际依赖并据证据修复，不要为了“启动”把整个项目核心拆改。优先 onedir（易排查），不要把 onefile 当作 W8 先行指标。`--windowed` 会隐藏控制台；开发调试阶段可去掉以观察 traceback。

A 必须保证：`apps/minitcad_gui.py` 能在 `python apps/minitcad_gui.py` 的可编辑安装环境下运行；app 不依赖仓库当前工作目录去寻找内置文件；默认示例的相对路径有 fallback/显式文件选择；写文件目录由用户可写路径决定。B 应检查打包后的 CSV/PNG/MD 与 CLI schema 对齐。

---

## 11. 常见问题与定位顺序

| 现象 | 优先检查 | 正确处理 |
|---|---|---|
| 点击 Run 后窗口卡死 | 是否直接在槽函数调用 `minitcad.run` | 放 QThread，只有 signal 回主线程 |
| 点 Stop 没立刻结束 | `should_stop` 只在偏压点之间检查 | 显示 `STOP_REQUESTED`，不强杀线程 |
| 图中多出失败偏压 | 是否直接遍历 `attempts` 画 I–V | 画图只遍历 `successful` |
| GUI 与 CLI 电流不同 | 是否自行取左侧边/从 CSV 重算 | 使用 `fields.terminal_current_A()`；固定同一 config |
| `IndexError` 或曲线横坐标长度不同 | 边量 M−1、节点量 M 混用 | E/J 用 `edge.position_cm`；φ/n/p 用 `mesh.x_nodes_cm` |
| SI 输入保存后 SHA 变了 | `save_config` 规范化为 cm | 比较器件物理值等价，提示指纹变化 |
| 修改表单后丢失 `mesh.refine`/regions | 用面板字段重建了半份 YAML | 从完整原始 dict 做局部更新 |
| Newton 途中出现 FAIL | 当前算法收敛/自适应回滚，未必是界面错 | 展示 `attempt.result.reason` 与 `attempt.note`，查 W6 报告 |
| 只有 CSV 没 PNG/MD | writer 中途异常或路径/权限问题 | 报告写文件失败；每次使用唯一输出目录；B 核查 writer |
| `ModuleNotFoundError: PySide6` | 未装可选依赖/选错解释器 | `python -m pip install -e ".[gui,dev]"` 并检查 VS Code interpreter |
| macOS/Linux Qt 离屏失败 | Qt 平台插件/显示环境 | 使用真实桌面或离屏 smoke 单测；不宣称 Windows T18 |
| EXE 只有一台电脑能用 | 只复制 EXE、缺 Qt plugins/动态库 | 发布整个 onedir，B 在干净 Windows 测试 |

**排障顺序**：先复现 YAML → CLI 是否一样 → `RunResult` 与 `fields_for_attempt()` 是否存在 → GUI signal 与数据类型 → writer 三文件 → Qt/Windows 环境。任何无法确认的数值异常，保留配置、偏压、异常栈、迭代/回滚原因交 B 核验，不在 GUI 造一套“修复公式”。

---

## 12. A/B 交付、PR 审核与版本冻结

### 12.1 A 交给 B 的最小材料

- `src/minitcad/gui/*.py`、`apps/minitcad_gui.py`，可在干净虚拟环境安装并启动。
- `tests/test_gui_qt_smoke.py`、`tests/test_gui_config.py`、`tests/test_gui_worker.py` 的实际运行记录；至少一个真实 GUI 基线运行证据。
- `docs/GUI_USER_GUIDE.md`：启动命令、导入、表单/YAML、运行/停止、结果解释、三文件和失败处理。
- GUI 输出目录的 `comparison.csv/png/convergence.md`，带有 `run_id`、`config_sha256`、结果判决。
- GUI/CLI 对比记录：同一 YAML 的设置、偏压列表、最终电流/容差、失败点、accept_outputs 结果；外加 SI、取消、非法配置的截图或日志。
- 列出未完成项与复现步骤；不在 solve 输出目录附加任意第四份交付报告。

### 12.2 B 要配合 A 的任务

| B 负责 | A 需要确认 |
|---|---|
| 校验 schema / `run()`/writer 契约有疑问时给出明确口径 | GUI 不自行补造验证/输出分支 |
| T16/T17 独立验收与 GUI/CLI 对照 | 修复 UI/适配、线程、图像和失败状态的缺陷 |
| T01–T15 核心回归、三文件独立验收 | 避免 GUI 变更破坏数值模块；对核心阻塞问题提供复现 |
| Windows build 脚本、onedir、T18 真机验证 | GUI 入口、依赖、资源路径在打包后可运行 |
| `reports/week08_gate3.md`、release tag、最终科学/发布判决 | 提供 GUI 证据与 A 的签核项 |

如需改动 `minitcad.__all__`、`RunResult`、配置字段、终端电流定义或 CSV 22 列 schema：**先提变更申请，引用冻结契约与失败复现，经 A/B review 后才能修改**，不能为了适配 GUI 擅自破坏 W7 冻结。

### 12.3 推荐 PR 顺序

1. `feat/gui-shell`：文件结构、入口、窗口、smoke（Day 1）。
2. `feat/gui-config`：表单、高级 YAML、校验/保存、T16（Day 2）。
3. `feat/gui-runner`：线程、停止、结果/文件就绪、T17 基础（Day 3）。
4. `feat/gui-results`：真实图形、偏压表、报告与联调（Day 4）。
5. `test/gui-gate3`：回归、文档、Windows 缺陷修复与签核（Day 5）。

每个 PR 至少附：改动范围、基线 YAML、测试命令及结果、正常/失败/取消路径证据、已知限制。窗口截图只能作辅助，不能替代数值检查。

---

## 13. 最终可勾选检查表

### A：源码 GUI 与交互

- [ ] `python -m minitcad.gui.app` 能真实打开窗口；`--smoke-test` 在 Qt 环境返回成功。
- [ ] 顶部清楚展示左 P 右 N、右 0 V、正向 `V_app>0`。
- [ ] YAML 导入、修改、校验、保存可用；高级 YAML 不丢未展示字段。
- [ ] cm 和 SI 输入模式有明确标签/提示；SI 保存物理值等价且告知 SHA 变化。
- [ ] uniform/refined/segmented 与 adaptive 配置均可保真处理。
- [ ] `run()` 只在 QThread 中调用；主线程流畅。
- [ ] 进度基于真实尝试；自适应模式不虚构百分比。
- [ ] Stop 协作取消，保留已成功点；关闭窗口不销毁正在运行的线程。
- [ ] I–V 只画 `successful`，Profiles 使用物理数组和正确 node/edge 坐标。
- [ ] `RunResult.decision` 与报告一致；FAIL/回滚/CANCELLED 不会被伪装成功。
- [ ] 正常/失败/取消后均尝试写固定三文件，并提供打开输出目录。
- [ ] 输出默认不静默覆盖；每个求解目录中只有三件求解产物。
- [ ] GUI 用户手册和 T16/T17 自动化证据齐全。

### 与 B 共同签核

- [ ] 同一 YAML 的 GUI/CLI `config_sha256`、物理量与尝试记录在声明容差内一致。
- [ ] `python scripts/accept_outputs.py <GUI输出目录>` 通过。
- [ ] 原有核心回归测试没有被 GUI 破坏。
- [ ] Windows T18 是真实机器验收；若缺则标 `NOT_VERIFIED`。
- [ ] `reports/week08_gate3.md` 明确区分 **数值核心**、**GUI 源码功能**、**Windows EXE** 的实际 PASS/FAIL/NOT_VERIFIED。

---

## 14. 第一小时应该动手做的四件事

1. 在新版解压仓库执行 `python -m pip install -e ".[gui,dev]"`，随后跑 W7 接口/取消的指定测试。
2. 创建 `src/minitcad/gui/__init__.py`、`app.py`、`main_window.py`，只做方向条、按钮空位、`QSplitter` 和 `QTabWidget`。
3. 用 `minitcad.load_config("examples/pn_baseline_0_to_030.yaml")` 把 `temperature_k`、`mesh.kind`、`solver.method`、`sweep` 展示出来；暂不运行大扫压。
4. 跑 `python -m minitcad.gui.app` 和 smoke 测试；把第一张成功启动截图与测试输出记入 Day 1 PR。

这样 Day 1 就有可检查成果，Day 2 再补编辑，Day 3 接计算，Day 4 做科学展示，Day 5 验收发布，不会在第一天就陷入改 Newton 或做动画的低优先级工作。

---

## 参考来源与可追溯性

**新版 ZIP 内直接核对**：`pyproject.toml`、`src/minitcad/__init__.py`、`api.py`、`io/config.py`、`core/device.py`、`core/state.py`、`simulation/run_result.py`、`simulation/diagnostics.py`、`io/plot.py`、`docs/gui_api_contract.md`、`docs/api_reference.md`、`reports/week07_core_freeze.md`、`reports/week06_gate2.md`、`tests/test_w07_freeze.py`、`tests/test_cancel_contract.py`、`examples/pn_baseline_0_to_030.yaml`、`examples/pn_newton_adaptive_0_to_030.yaml`。

**旧 `.md` 仅作为目标参考**：§10 的 GUI Owner / 目录提案，§11 的 T16–T18 科学验收，§12 的固定三文件契约，§14.8/§14.9 的 W8 五日安排与 Windows 发布；与新版 ZIP 的 API、字段名或实现冲突时，本文明确采用**新版可检验代码**，并把差异放在 §1.2。

**边界声明**：本指南是实现计划、接口说明和示例代码骨架，不等同于 GUI 已经实现；Qt 主窗口、GUI 新测试和 Windows 构建脚本仍需按上述文件清单创建、运行与验收。
