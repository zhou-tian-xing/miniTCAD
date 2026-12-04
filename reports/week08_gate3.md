# W8 / Gate 3：桌面开发与发布验收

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

## 7. 结论与发布状态

源码 GUI 与 T16/T17：**ACCEPTED**。数值核心：**PASS**。Windows 构建机 EXE：**PASS**。
最终 Windows 发布 Gate 3：**NOT_VERIFIED**，待干净目标机器与独立环境复现证据。
本工作区没有 Git 元数据，未生成 `w08-release` tag。
发布说明 `docs/RELEASE_NOTES_W08.md` 与用户手册均已交付。
