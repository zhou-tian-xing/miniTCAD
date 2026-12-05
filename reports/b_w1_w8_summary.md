# B 侧八周工作总结（W1–W8）

> 范围：B 负责的部分——配置与网格、cm↔SI 适配、独立验证（oracle 与验收器）、三文件输出、
> CLI/API、CI 与发布验收。A 负责物理、离散、求解器与 GUI 代码，本文只在"B 如何验收它"
> 的角度提到。
>
> 证据以本仓库的文件为准：每节的"证据"列都能在对应报告里找到实测数字，`runs/` 下的
> 一次性日志不入库。

## 0. 一页结论

| 周 | 主题 | 结论 | 主要证据 |
|---|---|---|---|
| W1 | 骨架与契约 | 完成 | `pyproject.toml`、`examples/`、`docs/convergence_template.md` |
| W2 | 器件/单位/接口 | 完成 | `reports/week02_acceptance.md`、`tests/test_public_api.py` |
| W3 | 独立 oracle 与 schema | 完成 | `reports/week03_acceptance.md` |
| W4 | Gate 1（0 V + 非零偏压） | **PASS** | `reports/week04_gate1.md` |
| W5 | Newton 并入、T10/T13 | 完成 | `reports/week05_acceptance.md` |
| W6 | Gate 2（双求解器） | **PASS** | `reports/week06_gate2.md` |
| W7 | 网格收敛、三文件冻结、CI | **PASS**（`w07-core-freeze`） | `reports/week07_core_freeze.md` |
| W8 | GUI 复核、打包、T18 | 源码与构建机 **PASS**；`w08-release` | `reports/week08_gate3.md` |

最终状态：`436 passed, 1 skipped`；`scripts/run_gates.py --gate 1/2/3` 全部通过；
`comparison.csv` 22 列、三文件名与公共签名在 W7 之后未再变动。

## 1. 责任边界

B 不写物理方程、不写离散格式、不写求解器、不写 GUI 代码。B 做四件事：

1. **给边界**：`Mesh1D`、`Region`、`Material`、`Contact`、`State`/`QFState`、`NormalizedDevice`、
   cm↔SI 适配、YAML 校验——A 的求解器只通过这些入口拿到器件。
2. **独立反证**：T01–T07 的 oracle 不 import 被测实现（Bernoulli 用 60 位 `Decimal`，
   SG 用代数恒等式，Poisson 用独立 SI MMS）；T10 的 FD Jacobian 不 import `solvers`。
3. **固定输出**：`run()` / `write_required_outputs()` 与 `comparison.csv` /
   `comparison.png` / `convergence.md` 的唯一写法；`scripts/accept_outputs.py` 是**不 import
   writer** 的独立验收器。
4. **判定**：Gate 1/2/3 的通过与否由 B 用可重跑的命令给出，A 的自测不构成判定。

## 2. 逐周

### W1：骨架与契约
包布局、`pyproject.toml`、示例 YAML、`.vscode`、收敛报告模板。此周定下"输入 cm / 内核无量纲 /
只由 writer 做 SI"的分层，后面八周没有改过。

### W2：器件、单位与接口会审
`Mesh1D`（均匀/分段，结区必须落结点）、分段掺杂 `C̄` 的 CV 平均接口、材料温度策略、
左右欧姆接触解析基准、`State` 与 cm 尺度、`NormalizedDevice`、cm↔SI 双向适配。
产出 `docs/a_b_interface_week02.md`（含双方签字栏）与 `tests/test_public_api.py`。
**这一周把"公共 API"钉死**，后面 GUI、CLI、测试都只依赖它。

### W3：独立 oracle 与 CSV schema
T01–T07：Bernoulli、Poisson、SG 平衡/纯扩散、SRH 异寿命、非均匀掺杂、反向 PN。
确立 22 列 long-form schema（`record_type/quantity/unit/numeric_value` + 追溯列）。
期间发现 A 的 QF 重构会改变内部行口径，补 `test_oracle_qf_residual.py` 逐行核对
`residual` 与 `residual_qf` 的内部行一致、接触行严格为 0。

### W4：Gate 1
`T08`（0 V：质量作用、零电流、接触中性）与 `T09`（总电流沿 x 守恒）通过；
基准配置 `examples/pn_baseline_0_to_030.yaml` + 数据快照；固定步进扫压；
`run()`/CLI 接线；三文件 writer 初版。**Gate 1 = PASS**。

### W5：Newton 并入与 T10/T13
- 把 A 的 `solvers/{jacobian,newton}.py` 并入根包，并用 `scripts/compare_newton_port.py`
  对 A 的参考树做逐位校验：7 个偏压的 `u/n/p` SHA-256 全部相同。
- T10 独立 FD Jacobian：实测 `1.65e-11`，阈值 `1e-4`。
- T13 自适应回滚：`grow_factor=1.5`/`shrink_factor=0.5`，失败尝试留在 `attempts` 里。
- 冻结协作式取消契约：`should_stop()` 只在两次尝试之间检查；取消后 `REJECTED/CANCELLED`
  且保留已接受点与三文件。

### W6：Gate 2 与 Newton 失败诊断
T11 双求解器对照：势峰值差 **`3.653e-13 V`**（阈值 `1e-3`）、电流相对差 **`5.310e-10`**
（阈值 `1%`）。**Gate 2 = PASS**。

代价是必须查清"Newton 在 0.10–0.15 V 失败"。结论（`week05_acceptance.md` §4）：
不是差分不准（FD `1.08e-10`）、不是线性求解精度、不是浮点噪声；缩放后
`cond(J) ≈ 6.2e14`，更新步 66% 沿近零方向，正割法把线性求解误差放大成残差。
**放宽容差救不了**：`tol_residual` 从 `1e-8` 放到 `1e-2`（8 组合）全部在同一残差 `1.28`
失败；要接受整步得放到 `> 1.009`，那会以 60–78% 的电流误差"收敛"。
因此改走自适应继续法绕过，并把 0.05 V 梯度的失败保留在测试里。

### W7：网格收敛、三文件冻结、CI
- `refined` 网格：结点数不变，把结点往结区集中（`refine=20`），相对 uniform-1601 的
  电流误差 `1.699e-03 → 4.167e-05`（**41 倍**）。结论：误差集中在掺杂阶跃处，
  不是 Debye 长度决定；观测阶 2.3–2.95。
- T12：401 vs 801 相对差 `2.12e-4 ≤ 1%`，**PASS**。
- T14：`scripts/accept_outputs.py` 18 项检查（cm/SI、newton-adaptive、REJECTED 四类场景）。
  这个验收器在编写期抓出两处真缺陷（空 `theory_kind`、0 V 处 `0/0`）。
- T15：`save_config` 往返等价、指纹覆盖 `mesh.refine` 与自适应五项。
- API/YAML/CLI 与 GUI 契约冻结（`docs/api_reference.md`、`gui_api_contract.md`）、CI、
  tag `w07-core-freeze`。

### W8：GUI 复核、打包与发布
A 交付 PySide6 GUI 与打包脚本后，B 的工作是**证明它可用**，而不是接受自测：

- 进程级 GUI/CLI 对照（`scripts/compare_gui_cli.py`）：5 个场景逐行一致。
- 结构约束（`tests/test_gui_contract.py`）：GUI 不 import 求解器栈、不构造 `DeviceConfig`、
  图来自 `fields_for_attempt`、无 Qt 也能导入配置层。
- 修两个阻塞缺陷：**GUI 成功结束后以 `0xC0000409` 中止**（`main()` 帧先释放
  `QApplication`；12 次里 8 次复现），**自动化模式写文件失败会挂死**（Qt 吞掉槽函数异常，
  事件循环继续跑）。
- 修 CI 的 Linux GUI 任务（缺 `libEGL` 等 Qt 运行库）。
- 打包瘦身：删掉无条件收集 MKL 的 hook，`dist/MiniTCAD` **795 MB → 255 MB**，
  迁移后 T18 仍通过。
- T18 在构建机上通过（EXE 从任意目录启动、0→0.30 V、三文件独立验收、非法配置拒绝）。

## 3. 反复用到的方法

| 方法 | 具体做法 | 抓住过什么 |
|---|---|---|
| oracle 不 import 被测实现 | Bernoulli 用 `Decimal`、SG 用恒等式、Jacobian 用独立差分 | 若 oracle 复用了实现，两边一起错就查不出来 |
| 验收器不 import writer | `accept_outputs.py` 自带 schema 白名单与 18 项检查 | 两处 writer schema 缺陷 |
| 同源对照 | GUI 与 CLI 跑同一 YAML，比 `config_sha256` 与逐行 CSV | 防止 GUI 自己算一套 |
| 逐位移植校验 | `compare_newton_port.py` 比对 `u/n/p` 的 SHA-256 | 并入 Newton 时确认没有改数值 |
| 概率性缺陷用重复运行 | 单次测试检不出的崩溃，连跑 6–20 次 | GUI 退出崩溃 |
| 失败证据保留 | 0.05 V 梯度失败、`E_peak` 非单调都写进报告与测试 | 阈值不因结果难看而放宽 |

## 4. 已知限制（没有解决，也不打算假装解决）

1. **Newton 在 0.10–0.15 V 单步失败**：根因定位到近零方向与线性求解误差放大，
   修法需要改求解器（A 的领域）；当前用自适应继续法绕过，代价是尝试次数翻倍。
2. **`E_peak` 随加密非单调**：已如实记录，不作为判据。
3. **干净目标机 T18 未验证**：本机无法造出无 Python/Qt 的 Windows；该项由项目负责人
   决定移出本次交付范围，因此在任何文档里都**不声称**在干净机器上验证过。
4. **25 个 MKL DLL 曾被打进包**：不是数值问题，是打包冗余，已删除（795 → 255 MB）。

## 5. 我做错并已纠正的事

| 错误 | 后果 | 处理 |
|---|---|---|
| 把 A 的参考树 `C2_v1/` 收进仓库 | 1.2 MB、70 个文件，其中验收规范与根目录重复 | 已删除；README 说明取回方式 |
| 曾断言体积过大是 "conda 的 MKL、numpy 用它" | 结论错误，误导排查方向 | 实测推翻：`numpy.show_config()` 是 OpenBLAS，MKL 是单独 pip 包装的 |
| 为瘦身擅自下载 250 MB 依赖建 venv | 未先征求同意 | 已删除 `.venv-build`，改用"移走 DLL 验证"的方式证明不需要 MKL |
| 早期测试断言过 `exp` 乘积的具体末位 | Linux CI 失败 | 改为断言可移植事实，并用 125 种末位组合验证 |

## 6. 交付物索引

| 类别 | 文件 |
|---|---|
| 公共入口 | `src/minitcad/api.py`、`cli.py` |
| 配置与单位 | `src/minitcad/io/config.py`、`units.py`、`src/minitcad/core/` |
| 输出 | `src/minitcad/io/{results_csv,plot,report}.py` |
| 验证 | `src/minitcad/verification/`、`tests/test_oracle_*.py`、`tests/test_t1*.py` |
| 工具 | `scripts/{accept_outputs,run_gates,run_mesh_convergence,compare_newton_port,compare_gui_cli,diagnose_newton_step}.py` |
| 文档 | `docs/{api_reference,user_guide,numerical_conventions,math_contract,convergence_template,gui_api_contract,WINDOWS_BUILD}.md` |
| 验收记录 | `reports/week02…week08*.md`、本文 |
| CI | `.github/workflows/ci.yml`（test / gui / windows-package 三个任务） |
