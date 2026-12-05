# MiniTCAD 桌面使用说明（W8）

在项目根目录执行：

```powershell
python -m pip install -e ".[gui]"
python -m minitcad.gui.app
# 或安装后的 minitcad-gui
```

GUI 是可选组件；只使用数值 CLI 无需安装 Qt。窗口固定显示左 P、右 N、
`V_app = V_left - V_right`、正电压为正向以及右端接地。

Windows 已有依赖时也可直接运行 `scripts\run_gui.bat`，它临时指定当前源码目录，
不会覆盖全局环境中其他位置安装的同名项目。独立 EXE 位于
`dist\MiniTCAD\MiniTCAD.exe`（须保留同目录 `_internal`）。

## 配置

1. 点击 **Load baseline** 加载随包提供的基准，或 **Import YAML** 打开自己的配置。
2. Parameters 可编辑温度、长度、面积、每一段的受主/施主掺杂、网格、求解器、
   容差、扫描和输出选项。数值支持科学计数法。输入和输出单位分别显示。
3. **Advanced YAML** 提供完整 schema，包括区域端点、材料参数、归一化尺度和
   segmented 网格数组。它与表单共用同一份配置；改 solver 不会清掉其他参数。
4. 输入错误会显示 `INVALID_CONFIG`，Run/Save 禁用。Advanced YAML 的错误原文保留；
   可以直接修正后点击 Validate。建网格时才发现的错误会在运行时显示 `ERROR`。
5. **Save YAML (cm)** 调用公共保存接口，统一写成 cm 并去掉注释。SI 配置的物理值
   保持等价，保存后输入单位和配置 SHA 会变化。文件选择框负责覆盖确认。

长度改变后应同时在 Advanced YAML 调整区域端点；分段网格必须列出结区位置。
从其他网格切换到 segmented 时，需要在 Advanced YAML 提供合法的 `breakpoints`
和 `per_segment_nodes`；界面不会猜测这些数组。温度变化仍须满足内核材料参数策略。

## 求解与停止

点击 **Run** 后配置被锁定。工作线程通过同一 `minitcad.run()` 扫压，日志记录实际
完成的偏压和 PASS/FAIL，不使用模拟进度百分比。窗口可继续移动和切换结果页。

**Stop** 请求在当前偏压尝试结束后停止。正常取消返回 `REJECTED` 和 `CANCELLED`，
已完成的点保留并写出结果。若终点已开始求解，停止请求可能来不及生效，界面尊重
内核返回的最终判决。运行中关闭窗口也会请求停止，待线程结束和文件写出后关闭。

## 结果与文件

- **I-V & Sweep**：只用成功点画电流，表格保留全部尝试、失败原因与自适应回滚说明。
  自适应扫描中途 FAIL 后仍可能最终 ACCEPTED。
- **Profiles · cm units**：选中表格行，显示电势、n/p、电场、Jn/Jp/Jtotal。失败行显示
  无收敛状态。位置/浓度/电场/电流密度始终标 cm 工程单位，即使文件选择 SI。
- **Convergence & Report**：直接显示已写出的 `convergence.md`。判决与界面一致，
  SHA 和 run_id 可追溯。改变配置后旧图明确标为 Previous run。

每次在 `output.directory` 下创建全新的 `run_<时间>_<随机值>` 子目录，恰好写出
`comparison.csv`、`comparison.png`、`convergence.md`。Open output folder 只在写完后启用。
若路径不可写或 writer 失败，界面显示 ERROR 并保留已得到的计算结果；部分文件可能存在，
应排查日志后重新运行。不要把文件写出失败当成科学计算 ACCEPTED。

```powershell
python scripts/accept_outputs.py <运行输出子目录>
python -m minitcad.gui.app --config examples/pn_baseline_0_to_030.yaml
```

自动演示也使用真实窗口、工作线程和 writer：

```powershell
python -m minitcad.gui.app --config examples/pn_baseline_0_to_030.yaml --out runs/demo --run --quit-after-run --result-json runs/demo_audit.json
```

`--smoke-test <JSON>` 只验证窗口能构造与显示。EXE 与干净机器验收见
[WINDOWS_BUILD.md](WINDOWS_BUILD.md)。

无人值守时看退出码：`0` = smoke 通过或运行 ACCEPTED，`1` = 运行 REJECTED（三文件仍写出），
`2` = 配置非法、启动失败，或输出/审计 JSON 写不进去（例如 `--out` 指到不可写目录）。
写文件失败时进程会以 `2` 退出而不是卡住。
