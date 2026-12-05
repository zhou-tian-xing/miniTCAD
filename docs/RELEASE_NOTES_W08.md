# W8 发布说明（`w08-release`）

## 下载

- **`MiniTCAD-w08-windows-x64.zip`**（111,796,253 字节）：Windows x64 onedir 包。
  解压后运行 `MiniTCAD\MiniTCAD.exe`；**必须整目录保留 `_internal`**，不能只拷 EXE。
  该包由 `scripts/build_windows.bat` 构建，本机 T18 通过（任意目录启动、0→0.30 V、
  三文件 18/18 独立验收、非法配置拒绝）。
- 源码：本 tag 的 Source code (zip / tar.gz)。

## 新增

PySide6 桌面入口：`minitcad-gui`、`python -m minitcad.gui.app`、`scripts\run_gui.bat`。
支持完整 YAML 与工程表单互相编辑、cm/SI 导入并按 cm 保存、三种网格、
Gummel/Newton 与自适应扫压。工作线程调用冻结 API，支持协作停止与安全关窗。

结果页：真实 I-V、物理剖面（电势/载流子/电场/Jn·Jp·Jtotal）、全部尝试与回滚表、
`convergence.md` 正文、配置 SHA 与 `run_id`。每次运行创建独立 `run_<时间>_<随机>` 子目录，
仍只写 `comparison.csv` / `comparison.png` / `convergence.md` 三个文件。

## 不变

数值求解器、22 列 CSV schema、三文件名、`RunResult` 与公共 API 全部沿用 W7 冻结版本。
GUI 只调用 `parse_config_dict` / `load_config` / `save_config` / `run` /
`write_required_outputs`，不 import 求解器栈，不自行构造 `DeviceConfig`。

## 验收（本仓库实测）

| 项目 | 结果 |
|---|---|
| 全量回归 | 436 passed, 1 skipped |
| `run_gates.py --gate 1/2/3` | 全部通过（T16 = 20 passed，T17 = 15 passed） |
| GUI/CLI 进程级对照 | 5/5 场景逐行一致 |
| Windows onedir 构建 | 本机与 GitHub `windows-package` 各一次成功 |
| 构建机 EXE 集成（T18） | 通过：EXE 从任意目录启动、跑完 0→0.30 V、三文件通过独立验收、非法配置被拒绝 |

详见 `reports/week08_gate3.md`。

## Windows EXE 的适用范围（重要）

EXE 已在**两台构建机**上完成集成验证，但**没有**在未安装 Python/Qt 的干净机器上实测——
该项由项目负责人移出本次交付范围（手上只有一台机器）。因此：

- 可以声称：EXE 能启动、能加载 YAML、能算完基准并写出合格三文件；
- **不可以**声称：已在干净 Windows 上验证过。

包体 255 MB（onedir，必须整目录分发，含 `_internal`）。构建步骤与干净机器验收清单见
`docs/WINDOWS_BUILD.md`；使用者文档见 `docs/GUI_USER_GUIDE.md`。

## 已知限制

- Newton 在 0.10–0.15 V 的单步失败未修复，用自适应继续法绕过（见
  `reports/week05_acceptance.md` §4）。
- 峰值电场随网格加密非单调，不作为收敛判据。
