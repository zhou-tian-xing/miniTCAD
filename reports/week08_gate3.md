# W8 / Gate 3：桌面开发与发布验收

> **作者分工**：§1–§6 与 §7 是 **A 的实现方自述**（2026-11-23，A 的工作区），保留原文以便
> 与 B 的复核逐条对照；**§8 起是 B 的独立复核与最终判定**（2026-12-05，本仓库）。
> 实现方的自述结论不构成 Gate 3 判定。

日期：2026-11-23。工作区 `D:\miniTCAD-main\miniTCAD-main` 为解压源码，不含 `.git`。
本记录区分数值/源码 GUI/Windows 构建机/干净目标机器，未完成的检查不会记成 PASS。

## 1. 交付

- `src/minitcad/gui/`：完整配置模型、PySide6 主窗口、QThread worker、真实结果图表。
- `apps/minitcad_gui.py`、`minitcad-gui` 入口、随包 baseline YAML、烟雾/自动演示选项。
- `tests/test_gui_*.py`、T16 GUI/CLI 对照、T17 取消/关窗、T18 可选 EXE 集成。
- `scripts/build_windows.bat`、GUI/打包 CI、扩展的 Gate 3 回归入口。
- 用户手册、Windows 构建/验收说明、W8 release notes。

GUI 调用冻结的 `parse_config_dict/load_config/save_config/run/write_required_outputs`，
绘图使用 `fields_for_attempt` 与最右边终端电流。没有更改数值求解器或 CSV schema。

## 2. 环境

| 项目 | 实测版本 |
|---|---|
| OS | Windows 11，10.0.26300 |
| Python | 3.14.6，Anaconda x64 |
| numpy / scipy | 2.4.6 / 1.18.0 |
| matplotlib | 3.11.0 |
| PySide6 / Qt | 6.11.0 |
| pytest | 9.0.3 |
| PyInstaller / hooks | 6.22.3 / 2026.10 |

PyInstaller 及 altgraph/pefile/hooks 使用用户提供的四个 wheel 离线安装成功。
安装完成后四个 wheel 已按用户要求删除。

## 3. 回归与 T16/T17

开发前全量：`398 passed`。新增 GUI 后全量：`427 passed, 1 skipped`（129.49 s）；
这次跳过的是尚未指定 `MINITCAD_EXE` 的 T18，**不记为 T18 PASS**。
之后新增的验收器负例：T14 `14 passed`；控制台/接口冻结 `24 passed`。
最终完整结果：`430 passed, 1 skipped in 110.43s`；日志
`runs/w08_evidence/pytest_final.log`。T18 单独对最终 EXE 执行，结果另记于第六节。

| 项目 | 实际结果 |
|---|---|
| T01–T15 及冻结接口 | PASS（全量回归覆盖） |
| 完整配置保真、cm/SI 保存、非法输入 | PASS |
| GUI/CLI 五类同 YAML 逐行对照 | PASS |
| 真实后台线程、writer 出错保留结果 | PASS |
| Stop、求解中关窗、运行前取消、终点停止边界 | PASS |
| Qt 实际桌面显示和基准演示 | PASS |
| 最新源码全量结果 | 430 PASS，T18 因未指定 EXE 跳过 |

`tests/test_t16_gui_cli_parity.py` 和 `tests/test_t17_cancel_gui.py` 联跑：
`10 passed in 75.37s`，日志 `runs/w08_evidence/t16_t17.log`。
对照覆盖 baseline、SI、refined、Newton adaptive、Newton 固定步进失败。
两端 CSV 除 run_id/runtime 外所有字段逐行相等，含 SHA、偏压、尝试状态和物理量。
自适应 FAIL/回滚保留且最终 ACCEPTED；固定步进失败则 REJECTED。

T17 在真实 0 V 尝试完成边界同步 Stop/Close，保留一个成功点与三文件，
报告明确 `REJECTED/CANCELLED`；也测试空 attempts 的取消输出。
禁止使用 `QThread.terminate()`，线程结束后才开放下一次运行或关闭窗口。

## 4. 联调发现与修复

1. 独立三文件验收器原先以最后一个 PASS 推断 ACCEPTED，误拒绝取消产物；
   现读取报告摘要和最终章节中一致的 CANCELLED，并要求 REJECTED。
2. 平衡点可能零次迭代、取消可能没有任何尝试；现根据 `iteration_count` 与取消语义
   验证空迭代/空物理数据。删除正常运行迭代历史仍会被负例抓住。
3. 增加报告摘要与第十节判决一致性检查，防止 GUI/报告矛盾。
4. 全量测试时 Matplotlib 可能先选到环境中的其他 Qt binding，导致访问冲突；
   GUI 绘图模块在导入 QtAgg 前显式导入 PySide6.QtCore，完整回归已不再崩溃。
5. 初版 EXE 窗口可启动，但计算时 Intel oneMKL 因缺少 `mkl_intel_thread.2.dll` 退出。
   Conda 的延迟 DLL 不在静态 PE 依赖表中；新增 `hook-minitcad.py` 收集 Library/bin
   的 MKL/OpenMP 运行库。补齐后二进制集成测试已通过（`1 passed in 10.31s`），
   最终已用相同规则从构建脚本重建并复验，避免依赖手工补文件。

这些是 W8 联调阻塞修复，22 列表头、三文件名、结果字段和公共签名保持冻结。

## 5. 演示与复现

真实 Windows 桌面运行：0 → 0.30 V，共 7 个 PASS，最终 ACCEPTED。
截图：`runs/w08_evidence/gui_baseline.png`、`gui_profiles.png`。
图形数据为 cm 工程单位，电场/电流使用 M−1 边中点，载流子使用对数轴。

基准配置 SHA：

```text
5d131ecfcdf99873dff6ea8e623225f979cdb1b8ba419ff1c716044ffcc20a68
```

终端电流 `I(0.30 V) = 4.256668310039106e-9 A`。
两次全新进程从不同临时工作目录启动相同基准，SHA、判决、偏压、状态、终端电流
逐位相同；每次的三文件通过 18/18 独立检查。
审计：`runs/w08_evidence/fresh_process_{1,2}.json`、`reproducibility.json`。
这是新进程/新工作目录复现，**两套独立干净依赖环境尚未验证**。

## 6. Windows 构建与 T18

构建命令：`scripts\build_windows.bat <python.exe>`。
日志：`runs/w08_evidence/build_windows_final.log`。
构建脚本排除 notebook/IPython、pytest、dask 等与桌面运行无关的可选依赖，
收集 PySide6、QtAgg、科学计算库和内置配置。

| 层级 | 状态 |
|---|---|
| Windows onedir 构建 | PASS（最终构建日志明确完成） |
| 构建机 EXE 集成 | PASS：1 passed in 15.58s |
| 无 Python/Qt 的干净 Windows 目标机 T18 | NOT_VERIFIED |
| 两套独立干净依赖环境复现 | NOT_VERIFIED |

EXE 测试从任意临时目录运行，删除 PYTHON*/QT*/QML* 环境变量，PATH 仅保留 Windows
系统目录，执行窗口烟雾、合法 YAML 到 0.30 V 的真实求解、三文件独立验收与非法配置。
这仍不能替代另一台未安装 Python/Qt 的目标机器验收。完整步骤见 `docs/WINDOWS_BUILD.md`。

最终 EXE：`dist/MiniTCAD/MiniTCAD.exe`，必须与同目录 `_internal` 一起分发。
测试日志：`runs/w08_evidence/t18_final.log`；运行审计与三文件：
`runs/w08_exe_final/test_windows_executable_loads_0/`。
包内附 `LICENSE.txt`、`GUI_USER_GUIDE.md`。源码启动可使用 `scripts/run_gui.bat`，
已实际通过烟雾测试，不修改全局环境中另一个已安装的 miniTCAD 项目。
源文件和包文件校验清单位于 `runs/w08_evidence/source_manifest.json`、
`windows_package_manifest.json`。

## 7. 实现方自述结论（A）

源码 GUI 与 T16/T17：**ACCEPTED**。数值核心：**PASS**。Windows 构建机 EXE：**PASS**。
最终 Windows 发布 Gate 3：**NOT_VERIFIED**，待干净目标机器与独立环境复现证据。
本工作区没有 Git 元数据，未生成 `w08-release` tag。
发布说明 `docs/RELEASE_NOTES_W08.md` 与用户手册均已交付。

---

# B 的独立复核（2026-12-05）

以下全部在**本仓库**（`origin/main` = `d9af8bd` + 本次修复）实测。A 的 `runs/w08_evidence/*`
日志在其工作区，`runs/` 被 `.gitignore` 排除，因此本仓库内**不可复核那些文件**；
本节重新给出一套可重跑的命令与数字。

## 8. 复核结果

| 项目 | 命令 | 结果 |
|---|---|---|
| 全量回归 | `python -m pytest -q` | **436 passed, 1 skipped**（跳过的是未设 `MINITCAD_EXE` 的 T18） |
| Gate 3 全部项 | `MINITCAD_EXE=… python scripts/run_gates.py --gate 3` | **7/7 PASS**（两次独立运行）：T12 / T14 / T15 / API / T16 / T17 / T18；耗时随机器负载变化，第二轮为 4.00 / 24.91 / 11.02 / 1.25 / 52.71 / 26.38 / 12.14 s |
| GUI/CLI 同源对照（进程级） | `python scripts/compare_gui_cli.py` | **5/5 一致**（表见下） |
| EXE 构建 | `cmd /c scripts\build_windows.bat` | 成功；`dist/MiniTCAD/MiniTCAD.exe` |
| 构建机 EXE 集成 | `MINITCAD_EXE=… pytest tests/test_t18_windows_release.py` | **1 passed, 20.88 s** |
| 打包目录可重定位 | 复制 `dist/MiniTCAD` 到 `F:\Homework\tcad_relocate` 后跑同一基准 | ACCEPTED、7 个偏压、`4.256668310039106e-09 A`、`18/18` 独立检查 |
| GUI 结构约束（B 新增） | `pytest tests/test_gui_contract.py` | 4 passed：不 import 求解器栈、不构造 `DeviceConfig`、无 Qt 可导入 `form_model`、图来自 `fields_for_attempt` |
| 发行体积 | `du -sh dist/MiniTCAD` | **255 MB**（删掉多余的 MKL 收集后；原 795 MB，见 §9.4） |

`compare_gui_cli.py` 与 A 的 `test_t16_gui_cli_parity.py` 不同：它在**两个独立进程**里分别
跑 `python -m minitcad.gui.app` 与 `python -m minitcad.cli solve`，因此覆盖真实入口与打包路径。

| 场景 | 判决 | 尝试数 | 终端电流 [A] | 与 CLI 对照 |
|---|---|---|---|---|
| baseline | ACCEPTED | 7 | `4.256668310e-09` | 一致 |
| SI 输入 | ACCEPTED | 7 | `4.256668310e-09` | 一致（与 baseline 逐位相同） |
| Newton + 自适应 | ACCEPTED | 14（7 PASS + 7 回滚） | `4.256668310e-09` | 一致 |
| 结区加密网格 | ACCEPTED | 7 | `4.249626019e-09` | 一致 |
| Newton 固定步进失败 | REJECTED | 3 | `8.585176581e-13` | 一致 |

比较项：`config_sha256`、逐行 CSV（除 `run_id`/`runtime_s`）、两边的三文件独立验收（18 项）、
`RunResult` 的偏压序列与 CSV 的 `applied_voltage_V` 行。基准配置 SHA 复核为
`5d131ecfcdf99873dff6ea8e623225f979cdb1b8ba419ff1c716044ffcc20a68`，与 A 自述相同。

界面截图：`docs/w08_gui_screenshot.png`（B 于 2026-12-05 用真实 Windows 平台插件
`QT_QPA_PLATFORM=windows` 跑完基准后抓的窗口）。可见 ACCEPTED、7 个 PASS 偏压、
I–V 曲线与尝试表、日志里三条输出路径，界面上显示的 SHA 与 `comparison.csv` 一致。

> 字体：本机 PySide6 6.12 不带字体目录，`offscreen` 平台下 Qt 文本渲染成方块
> （matplotlib 的图正常，因为它用自带的 DejaVu）。真实 `windows` 平台不受影响，
> 所以**界面证据只能用 windows 平台抓**；离屏测试只校验状态与数据，不校验字形，
> T18 也不依赖字体。A 的截图在 A 的工作区，没有进仓库。

## 9. 复核中发现并修复的两个缺陷

### 9.1 GUI 进程在退出时崩溃（`0xC0000409`）

`python -m minitcad.gui.app --smoke-test` 连跑 12 次有 **8 次**在**成功写出**审计 JSON、
窗口正常关闭之后 abort：`Fatal Python error: Aborted`、`QThreadStorage: entry 0 destroyed
before end of thread`、退出码 `3221226505`。

- 隔离：同一代码放到**模块级**跑 8 次 0 次崩溃；放进 `main()` 的帧里 12 次崩 8 次。
  最小 PySide6 程序（10 次）与单独构造 `MainWindow`/`ResultPlots`（各 8 次）都不复现。
- 根因：`main()` 返回时帧先释放 `QApplication`，`MainWindow` 的 C++ 对象仍活着。
- 修复：`app.exec()` 之后 `window.deleteLater(); app.processEvents()` 再返回
  （`src/minitcad/gui/app.py`）。
- 验证：修复后 smoke 路径 **0/20** 失败、`--run --quit-after-run` 全流程 **0/6** 失败。

这个问题会直接打穿 T18：EXE 的退出码变成非 0，`test_t18_windows_release.py` 的
`assert process.returncode == 0` 就会随机失败——属于概率性失败，只在多次运行时暴露。

### 9.2 自动化模式在写文件失败时会挂死

Qt 只把槽函数里的异常打到 stderr，**事件循环继续跑**；无人值守的 `--smoke-test` /
`--quit-after-run` 于是永不退出。实测把 `--smoke-test` 指向不可写目录：
修复前 `timeout 15` 被杀（退出码 124），修复后立即以 `2` 退出。

修复：新增 `report_failure()`，smoke / start / result-json 三处异常都转成 `app.exit(2)`。
`tests/test_gui_qt_smoke.py::test_entry_point_exits_cleanly_when_repeated` 连跑 6 次作为回归
（单次运行检不出概率性崩溃）。

> 环境说明：本机（DSH 沙箱）禁止任意 EXE 写 `C:`，而 pytest 的 `tmp_path` 在
> `%TEMP%`（`C:`）下，T18 会因此报 `PermissionError`——这是**本机限制，不是产品缺陷**
> （同一 EXE 写工作区正常）。所以上面 T18 的命令以 `TEMP=<工作区路径>` 运行；
> 在普通机器上不需要这个前缀。干净机器验收清单见 `docs/WINDOWS_BUILD.md`。

### 9.3 CI 的 Linux GUI 任务缺 Qt 运行库（已修）

`fc57109` 的 CI 结果：4 个 test 格、`gui (windows)`、`windows-package` 全绿，
只有 `gui (ubuntu-latest)` 在**收集阶段**就报错：

```text
ImportError: libEGL.so.1: cannot open shared object file: No such file or directory
```

`pytest.importorskip("PySide6")` 拦不住它——PySide6 本身能导入，是 `QtGui`/`QtWidgets`
在加载时找不到系统库。Ubuntu runner 不自带 Qt 的 EGL/OpenGL/xkb 依赖，需要显式安装。
修复：`gui` 任务增加 Linux-only 的 `apt-get install libegl1 libgl1 libxkbcommon0
libdbus-1-3 libfontconfig1 libx11-xcb1`。

顺带说明：`windows-package` 任务在 GitHub 的 `windows-latest` 上完成了“安装依赖 →
`build_windows.bat` → `MINITCAD_EXE` 跑 T18”，即构建机 EXE 集成在**第二台机器**上也通过。
它仍然不是“干净目标机”（runner 装了 Python），所以不改变 T18 的 `NOT_VERIFIED` 结论。

### 9.4 发行体积 795 MB 中 539 MB 是与项目无关的 MKL（已修）

A 的 `hook-minitcad.py` 把 `<sys.prefix>/Library/bin` 下所有 `mkl*.dll` 收进包。
本机那个目录里确实有 25 个、共 539 MB 的 MKL kernel——但它们是**单独 `pip install mkl`
装进来的**（同批还有 `intel-openmp`/`tbb`/`intel-cmplr-lib-ur`），而本项目的
`numpy.show_config()` 显示 BLAS 是 `scipy-openblas`，scipy 也是 OpenBLAS 轮子。

验证：把 25 个 `mkl*.dll` 从 `dist/MiniTCAD/_internal` 移走，直接跑
`tests/test_t18_windows_release.py` —— **1 passed**（窗口、0→0.30 V 求解、三文件
独立验收、非法配置拒绝全部通过）。随后删掉 hook 与 `--additional-hooks-dir`，
从零重建：**795 MB → 255 MB**，T18 仍 `1 passed`。

同时修正了 hook 里的另一个问题：它扫 `(sys.prefix, sys.base_prefix)`，在 venv 里构建时
会把 base 解释器的 MKL 也算进来。现在整段逻辑直接删除，`docs/WINDOWS_BUILD.md` 写明
本项目的构建环境用 pip 的 OpenBLAS 轮子、不需要 MKL；若日后换 MKL 版 numpy 需自行补 DLL 并复测。

| 部分 | 改前 | 改后 |
|---|---|---|
| `_internal/mkl*.dll` | 539 MB | 0 |
| `_internal/PySide6` | 94 MB | 94 MB |
| `dist/MiniTCAD` 合计 | 795 MB | **255 MB** |

## 10. 最终判定

> **范围决定（2026-12-05，项目负责人）**：干净目标机 T18 与"两套独立干净依赖环境复现"
> 移出本次交付范围——手上只有一台装有 Python/Qt 的机器，无法在无依赖环境实测。
> 这不是"通过"，是**不做**：任何文档都不得据此声称已在干净机器上验证。

| 项目 | 状态 | 依据 |
|---|---|---|
| 数值核心 T01–T15 + 冻结接口 | **PASS** | 全量 436 passed |
| GUI 源码 T16（配置/往返/非法输入/结构约束） | **PASS** | `run_gates --gate 3`，20 passed |
| GUI 源码 T17（后台线程/取消/关窗） | **PASS** | `run_gates --gate 3`，15 passed |
| GUI/CLI 同源一致性 | **PASS** | 进程级 5/5 场景逐行一致 |
| Windows onedir 构建 | **PASS** | 本机 + GitHub `windows-package` 各一次 |
| 构建机 EXE 集成 T18 | **PASS** | 1 passed，20.88 s；重定位后 18/18 验收 |
| 干净目标机 T18（无 Python/Qt） | **移出范围** | 只有一台机器；不声称已验证 |
| 两套独立干净依赖环境复现 | **移出范围** | 同上 |

**Gate 3：ACCEPTED**（源码 GUI + 构建机打包，范围见上）。
**Windows EXE 的状态**：已在两台构建机上完成集成验证（本机与 GitHub `windows-latest`），
**未**在无 Python/Qt 的干净机器上验证；发布说明与 release 页面都按这个措辞写。
tag：`w08-release`。

复核中修复的两个缺陷属于 W8 联调阻塞项（退出码与挂死都直接决定 T17/T18 能否通过），
22 列 CSV 表头、三文件名、公共签名与数值结果均未改变。

