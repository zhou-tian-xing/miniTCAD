# Windows onedir 构建与 T18

## 构建

推荐 Windows x64 + Python 3.12 的专用环境，避免打包其他项目的库。
项目根目录执行：

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -e ".[gui,dev,build]"
.\scripts\build_windows.bat
# 或指定已安装依赖的解释器：
.\scripts\build_windows.bat C:\path\to\python.exe
```

脚本检查依赖，采用 PyInstaller onedir/windowed，收集 QtAgg 后端和内置基准 YAML。
核心模块不导入 Qt；桌面程序通过 `apps/minitcad_gui.py` 启动。
发布时必须复制整个 `dist/MiniTCAD/`，包含 `_internal`，不能单独复制 EXE。
GUI 不依赖当前目录查找内置基准；输出选择用户可写目录。

**不要再用自定义 hook 收集 `<prefix>\Library\bin` 下的 `mkl*.dll`。** 曾经的
`scripts/pyinstaller_hooks/hook-minitcad.py` 就是这么做的，把 25 个、共 539 MB 的
MKL kernel 塞进了包里；而本项目的 numpy/scipy 是 OpenBLAS 轮子（`scipy-openblas`），
运行期根本不加载 MKL。把那些 DLL 从 `_internal` 移走后 T18 仍然通过，包体从
795 MB 降到 255 MB。

如果日后改用 MKL 版 numpy 构建，需要自己补 `Library\bin` 的 MKL/OpenMP DLL，
并在目标机器上复测；`docs/WINDOWS_BUILD.md` 只对 pip 的 OpenBLAS 轮子负责。

## 体积

| 部分 | 大小 |
|---|---|
| `_internal/PySide6` | 94 MB |
| `_internal/scipy` + `scipy.libs` | 67 MB |
| `_internal/numpy.libs` | 21 MB |
| `_internal/matplotlib` | 15 MB |
| `dist/MiniTCAD` 合计 | **255 MB** |

发行时建议整目录压缩后分发（zip 后约 100 MB）。若还要更小，先看 `_internal` 里
哪些顶层项异常大，再决定要不要 `--exclude-module`；删除前必须重跑 T18。

## 构建机验证

```powershell
$env:MINITCAD_EXE = (Resolve-Path dist/MiniTCAD/MiniTCAD.exe).Path
python -m pytest tests/test_t18_windows_release.py -q
```

该检查从临时目录启动 EXE，移除 PYTHON*/QT*/QML* 环境变量，验证可见窗口、
打开基准、真实工作线程扫到 0.30 V、三文件的独立验收。未设置环境变量时测试
SKIPPED，不算 PASS。CI 的构建与此项测试同样只证明构建机集成。

## 干净机器验收清单

在未安装 Python/Qt 的 Windows 10/11 x64 机器或干净虚拟机复制完整 onedir：

1. 启动 MiniTCAD.exe，记录 Windows 版本和包 SHA256，确认方向条。
2. Load baseline，或 Import YAML；执行 0 → 0.30 V 基准，检查 ACCEPTED 与三文件。
3. 编辑非法温度，确认 Run 被禁用且错误可读；修复后重新求解。
4. 扫压中 Stop；确认 CANCELLED、已完成点、三文件及关窗安全。
5. 从带空格路径启动，输出至可写目录，检查 Profiles 和报告单位。
6. 将三文件带回验证环境，用 `scripts/accept_outputs.py` 独立验收。

记录解释器、PyInstaller、PySide6、numpy/scipy/matplotlib 版本、源码版本或文件清单
哈希、配置 SHA、命令、日志、结果目录、测试机器环境及执行人。
仅构建成功或源码离屏 Qt 通过，不能宣布干净机器 T18=PASS。
没有相应实测证据时，`reports/week08_gate3.md` 中保持 `NOT_VERIFIED`。

## 常见构建故障

- 依赖不齐：先安装 `.[gui,build]`；离线环境还需 altgraph、pefile、
  pyinstaller-hooks-contrib、packaging、setuptools、pywin32-ctypes 及科学计算/Qt 依赖。
- Qt 平台插件缺失：保留完整 `_internal/PySide6`，检查 PyInstaller hooks 日志。
- 无窗口或静默退出：临时移除脚本的 `--windowed`，用终端捕获 traceback 后修复。
- 写文件失败：指定用户有写权限的输出根目录；不要向安装目录写入。

## 自动化模式的退出码

`--smoke-test`、`--run --quit-after-run` 用于无人值守验收，必须看退出码：

| 退出码 | 含义 |
|---|---|
| 0 | smoke 通过 / 运行 ACCEPTED |
| 1 | 运行 REJECTED（求解失败，三文件仍写出） |
| 2 | 配置非法、启动失败，或输出/审计 JSON 写不进去 |

槽函数里抛异常时 Qt 只打印 traceback 而**不会停止事件循环**，所以 `app.py` 显式把这类
异常转成 `app.exit(2)`；若看到进程挂着不退，先检查 `--out` / `--result-json` 的目标目录
是否可写（无控制台的 windowed EXE 表现为静默卡住而不是报错）。

窗口销毁顺序也会影响退出码：`main()` 里必须先让窗口销毁、再销毁 `QApplication`
（`app.py` 已在 `app.exec()` 之后调用 `window.deleteLater(); app.processEvents()`）。
反过来的顺序会让进程在**成功结束之后**以 `0xC0000409` 中止，只在多次运行时暴露，
是 T18 概率性失败的典型来源。
