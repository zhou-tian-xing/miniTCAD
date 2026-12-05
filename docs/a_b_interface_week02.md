# W2 → W3 接口会审记录（A/B 签字）

> **状态**：B 已按 A 的 `b195ce5`（2026-10-23）准费米能级（QF）重构复核并同步；
> A 待签。冻结后 W3 起不得在无通知的情况下改字段名或 QF 变量定义。
> **2026-11-03 复核**：B 重跑双方测试并收紧三处 W2 校验（分段网格结区落结点、整数结点数、
> 右端 0 V），新增 `ref_n/ref_p` 平移不变性断言；单位/符号/容差契约另见
> `docs/numerical_conventions.md`（§14.7 要求与本文件配套）。
> **2026-11-04 W4**：`solvers/` 并入根包（`gummel.py`、`convergence.py`），
> `C2_v1` 的 4 个旧签名测试已修好、`solvers/convergence.py` 补全，`RunResult` 增加
> `run_id/config_sha256`；`run()`/`write_required_outputs()` 与三文件 writer 初版落地。
> **2026-11-10 W5**：同步 A 的 `e6c8a5f`（Newton + 反向扫压），`solvers/{jacobian,newton}.py`
> 并入根包并与 A 的实现逐位一致；`Attempt` 增加 `note`、`SweepConfig` 增加自适应五项；
> `convergence.py` 抽出 `residual_scales_qf`、`scaled_update` 改名 `scaled_update_physical`
> （旧名保留）。**CSV 的 22 列未变。**
> **2026-11-18 W7**：核心冻结。新增公共函数 `save_config` 与包级导出
> `load_config/parse_config_dict/config_fingerprint`；`config_payload` 补全 `mesh.refine` 与
> 自适应五项，**所有旧 `config_sha256` 失效**（基准快照已重算）；`MeshSpec` 增
> `kind="refined"`。CSV 列序仍未变，但两处取值规则收紧：`theory_kind` 缺省写 `none`、
> 理论值为 0 时 `theory_rel_error` 留空。详见 `reports/week07_core_freeze.md`。
> **依据**：`目的与规划.md` §14.7、§10.3；A 的 `C2_v1/src/minitcad/discretization/residual.py`
> 头注释与 `C2_v1/tests/test_qf_state.py`、`test_qf_stability.py`。
> **Owner**：B 维护本表，A 校核。

## 1. 版本与签字

| 项 | 值 |
|---|---|
| 接口版本 | `w5/qf-newton-v1`（在 `w2-w4/qf-v1` 上增加 Newton 入口与自适应扫压参数；不改已冻结字段名，`Attempt` 只在末尾追加 `note`） |
| 批准人 A / B | 待签 / B（2026-10-25 复核 `b195ce5`；2026-11-03 加固复核；2026-11-10 W5 复核 `e6c8a5f`） |
| 变更日期 | 2026-10-25（初版）、2026-11-03（加固）、2026-11-04（W4 运行入口）、2026-11-10（W5 Newton） |
| 对应 git commit | A：`b195ce5`、`e6c8a5f`；B：`98ff013`、`be4a1ee` + W4/W5 提交（根 `src/minitcad`） |
| 配套契约文件 | `docs/numerical_conventions.md`（单位/符号/容差/非法状态）、`docs/convergence_template.md`（§12.3）、`docs/numerics_gummel.md`、`docs/numerics_newton.md` |

## 2. 会审项（QF 版）

| 字段 | 正式生产版本（B 定义、A 校核） | 教学 SI 验证版本（A） | 核对方式 | 结论 |
|---|---|---|---|---|
| 网格 | `x_nodes_cm[M]`、`x_nodes_nd[M]`、`h_edges_nd[M-1]`、`w_interior_nd[M-2]`；`w_i=(h_{i-1}+h_i)/2` 在构造时校验 | `x_m[M]`，`h=diff(x)`（仅 SI 教学/适配） | `tests/test_core_mesh.py` | 已核对 |
| **结区与网格** | `segmented` 必须把每个结区坐标列为断点且落在结点上（相对容差 `1e-12`）；`uniform` 允许结区落在控制体内部，由 `cbar_nd` 吸收 | 同 B | `tests/test_core_device.py`、`test_io_config.py` | 已核对（2026-11-03 新增） |
| **右端参考** | `right_voltage_V` 必须为 `0.0`（`V_app = V_left - V_right`，偏压只加在左端） | 同 B | `tests/test_core_device.py`、`test_io_config.py` | 已核对（2026-11-03 新增） |
| 公开势 | `State.u[M]` 无量纲 | `phi_V[M]`、`phi_L/R_V` | `phi = V_T * u` | 已核对 |
| **内部 QF 状态** | `QFState(u, eta_n, eta_p, ref_n, ref_p)`，`n=exp(u+ref_n+eta_n)`、`p=exp(-u-ref_p-eta_p)`，数组只读、M≥3、3M 交错 | 不进入教学 SI 验证器 | `tests/test_core_qf_state.py`：往返/只读/3M 布局 | 已核对（新增） |
| 载流子与掺杂 | 物理输入 `*_cm3`，内核 `n_nd,p_nd,Cbar_nd` | `n,p,N_D,N_A` 用 `m^-3` | A 核对符号，B 核对 cm↔SI 适配 | 已核对 |
| 介电常数 | `epsilon_f_per_cm > 0`，仅用于 `L0_cm` | `epsilon_f_per_m > 0` | B 核对 F/cm↔F/m | 已核对 |
| 公开状态布局 | `X=[u0,n0,p0,...]` 长度 `3M`（`State.pack()`） | 仅供布局练习 | `tests/test_core_state.py` | 已核对 |
| **QF 状态布局** | `Z=[u0,eta_n0,eta_p0,...]` 长度 `3M`（`QFState.pack_qf()`） | — | `tests/test_core_qf_state.py` | 已核对（新增） |
| **接触边界** | 物理：`(u_L,n_L,p_L,u_R,n_R,p_R)`；QF：`(u_L,eta_nL,eta_pL,u_R,eta_nR,eta_pR)`，左端 `eta_n=eta_p=-v`、右端 `0` | 物理边界 V | `tests/test_core_contact.py`、`test_core_qf_state.py` | 已核对（新增 QF） |
| **唯一残差** | `evaluate_qf(QFState, device, bias_V)` / `residual_qf(...)`，结点交错 `(Fu,Fn,Fp)`，6 行 Dirichlet 在 `eta_n/eta_p` 上 | 教学 `residual` 不参与耦合 | `tests/test_oracle_qf_residual.py`：内部行与旧 `residual` 一致、边界行严格为 0 | 已核对（新增） |
| **结果诊断** | `SolveResult.physics: PhysicsDiagnostics(fluxes, recombination_nd, residual_qf_nd)`，仅 `converged=True` 时出现 | — | `tests/test_core_qf_state.py`、`test_run_result.py` | 已核对（新增） |
| Poisson 行 | 内部 `F_u^nd` 全部无量纲 | 内部 `C/m^3`，边界 `V` | `tests/test_oracle_poisson.py` 非均匀二次 MMS | 已核对 |
| 非法状态 | 非正 `n/p`、非有限数据、QF 形状/参考值非法均拒绝 | 负 ε、非法 mesh/ρ/边界拒绝 | 双方交换反例 | 已核对 |

## 3. 已落地的契约（W2/W3 交付证据）

| 契约 | 实现位置 | 证据 |
|---|---|---|
| `Mesh1D` + `uniform`/`segmented` | `src/minitcad/core/mesh.py` | `tests/test_core_mesh.py` |
| 分段掺杂与 `Cbar_i` 控制体平均 | `src/minitcad/core/region.py` | `tests/test_core_region.py` |
| cm-first 材料与温度策略 | `src/minitcad/core/material.py` | `tests/test_core_material.py` |
| 接触目标与方向校验（物理 + QF） | `src/minitcad/core/contact.py` | `tests/test_core_contact.py`、`test_core_qf_state.py` |
| `State`/`QFState`/`Fluxes`/`PhysicsDiagnostics`/`SolveResult` | `src/minitcad/core/state.py` | `tests/test_core_state.py`、`test_core_qf_state.py` |
| `NormalizedDevice` 与 cm 基准尺度 | `src/minitcad/core/device.py` | `tests/test_core_device.py` |
| cm↔SI 双向适配与字段后缀契约 | `src/minitcad/io/units.py` | `tests/test_io_units.py` |
| YAML 校验与 cm/SI 同器件一致性 | `src/minitcad/io/config.py` | `tests/test_io_config.py` |
| Bernoulli（T01） | `src/minitcad/discretization/bernoulli.py`（A，已并入根包） | `tests/test_oracle_bernoulli.py` |
| SRH（T02，异寿命 `19/47`） | `src/minitcad/physics/recombination.py`（A） | `tests/test_oracle_srh.py` |
| SG 边通量（T06/T07 + QF 零电流） | `src/minitcad/discretization/sg.py`（A） | `tests/test_oracle_sg.py` |
| Poisson 非均匀（T05） | `src/minitcad/discretization/poisson.py`（A） | `tests/test_oracle_poisson.py` |
| QF 残差集成 | `src/minitcad/discretization/residual.py`（A） | `tests/test_oracle_qf_residual.py` |
| 平衡标量初值 | `src/minitcad/simulation/equilibrium.py`（A） | `tests/test_oracle_qf_residual.py` |
| `RunResult` / CLI / 22 列 CSV schema | `src/minitcad/simulation/run_result.py`、`cli.py`、`io/results_csv.py` | `tests/test_run_result.py`、`test_cli.py`、`test_results_csv.py` |
| 公共 API 冻结（包级 `__all__`、函数参数名、dataclass 字段、CSV 列序） | `src/minitcad/core/__init__.py`、`io/__init__.py`、`discretization/__init__.py` | `tests/test_public_api.py`（9 项） |
| **运行入口** | `run(config, progress, should_stop) -> RunResult`、`write_required_outputs(run, path, overwrite) -> (csv, png, md)` | `src/minitcad/api.py`、`simulation/{dc,sweep,diagnostics}.py` | `tests/test_api_run.py`、`test_week04_gate1.py` |
| **求解器接口** | `solve_gummel(device, bias_V, initial_state, *, tol_residual, tol_update, max_iter, alpha_min, n_floor, diagnostics)`；收敛判据 `scaled_residual_qf`/`residual_scales_qf`/`scaled_update_physical`/`is_converged`（`scaled_update` 是旧名薄封装，保留） | `src/minitcad/solvers/` | `tests/test_week04_gate1.py`、`C2_v1/tests/test_qf_stability.py` |
| **三文件 writer（初版）** | `comparison.csv` 22 列、`comparison.png` 6 面板、`convergence.md` 十节；`run_id`/`config_sha256` 三者一致 | `io/results_csv.py`、`io/plot.py`、`io/report.py` | `tests/test_io_writer.py`（11 项） |
| **Newton 求解器** | `solve_newton(device, bias_V, initial_state, *, tol_residual, tol_update, max_iter, alpha_min, n_floor, diagnostics)`；与 `solve_gummel` 逐参数同名同默认值 | `src/minitcad/solvers/newton.py` | `tests/test_newton_adapter.py`（14 项） |
| **Jacobian** | `jacobian_qf(state, device, bias_V, *, rel_step=1e-5) -> csc_matrix`，九色稀疏中心差分，`(3M,3M)` | `src/minitcad/solvers/jacobian.py` | `tests/test_t10_jacobian.py`（7 项） |
| **自适应扫压** | `run_adaptive_sweep(device, sweep, initial_state, solver, *, progress, should_stop, solve)`；`SweepOutcome` 增加 `successful`/`reached_V` | `src/minitcad/simulation/sweep.py` | `tests/test_t13_rollback.py`（5 项） |
| **扫描层说明字段** | `Attempt.note: str \| None`（回滚原因），与 `result.reason`（求解器原因）分工，合并写入 CSV 的 `notes` 列 | `src/minitcad/simulation/run_result.py`、`io/results_csv.py` | `tests/test_public_api.py`、`test_cancel_contract.py` |
| **自适应扫压参数** | `SweepConfig.adaptive/min_step_V/max_step_V/grow_factor/shrink_factor`，YAML `sweep` 块同名 | `src/minitcad/core/device.py`、`io/config.py` | `tests/test_io_config.py` |

## 4. QF 重构对 W2/W3 的影响（B 的处理）

1. **公开 API 不变**：`State(u,n,p)` 仍是求解器输入/输出与 writer 的唯一物理状态；
   `contact_targets` 仍返回物理六元组。已有 W2 测试无需改写。
2. **新增内部表示**：`QFState` 与 `PhysicsDiagnostics` 进入 `core/state.py`；
   `SolveResult.physics` 为可选字段，默认 `None`，不破坏旧的位置参数调用。
3. **W3 的 A 模块并入根包**：`discretization/`、`physics/recombination.py`、
   `simulation/equilibrium.py` 从 `C2_v1/src/minitcad` 同步到 `src/minitcad`，
   保持单一包（§10.1“不可形成两套独立 Mesh/State/Residual”）。
   `C2_v1/` 保留为 A 的参考实现与对照，不再作为导入源（该副本已于 2026-11-18 移出
   仓库，见 `README.md` 目录结构一节）。
4. **B 的 oracle 改为 QF 口径**：T06 增加“常数 `eta_n/eta_p` ⇒ 严格零电流”，
   并保留 T07 纯扩散与物理 SG 的交叉核对；新增 QF 残差与旧 `residual` 内部行的一致性测试。
5. **精度证据**：`tests/test_oracle_qf_residual.py::test_qf_srh_avoids_cancellation_near_equilibrium`
   在 `u=40`、`eta_n=1e-16` 时物理 `np-1` 只剩 1 ulp 的噪声（`0` 或 `-1.1e-16`，取决于
   libm），而 QF 的 `expm1` 仍给出正速率。该测试只断言“信号已丢失”，不断言具体位型。
6. **参考量契约可执行**：`test_internal_rows_are_invariant_to_the_qf_reference_shift` 对同一物理状态
   取 `(0,0)`、`(2.3,-1.7)`、`(-5,4)` 三组 `ref_n/ref_p`，内部行必须完全一致、接触行严格为 0；
   `test_core_qf_state.py::test_contact_targets_qf_honours_a_nonzero_reference` 固定
   “`contact_targets_qf` 必须还原同一组物理接触浓度”。这样 §5 第 1 项不再依赖口头约定。
   注：理想欧姆接触下 A 的右端锚定实际给出 `ref_n=ref_p=0`（因 `n_R=e^{a(C_R)}`、`u_R=a(C_R)`），
   所以 B 的默认值 0 与 A 的锚定**在这套边界条件下等价**。

## 5. 待 A 确认的开放项

1. ~~`ref_n/ref_p` 的冻结定义~~ **已按代码实际口径记录（2026-11-04）**：
   A 的 `solve_gummel` 用 `ref_n = log(n_R) - u_R`（右端电子）与 `ref_p = -log(p_L) - u_L`
   （左端空穴）——两端各取一侧，使对应接触的 `eta` 为 0。
   `tests/test_oracle_qf_residual.py::test_internal_rows_are_invariant_to_the_qf_reference_shift`
   已证明残差对该选择不变，因此混合锚定不影响结果；**签名必须保留 `ref_n/ref_p`**，
   且一次求解内不得改变（`_interpolate_qf` 会显式检查）。
2. ~~**`C2_v1` 遗留重复定义**~~ **已解决（W4）**：`C2_v1/.../solvers/gummel.py` 里被三引号
   注释掉的旧版 `solve_gummel`（约 419 行）已删除，只保留 QF 版；数值逐位未变。
3. ~~**A 的测试与实现不一致**~~ **已解决（W4）**：`C2_v1/tests/test_qf_stability.py` 的
   4 个失败用例已改用 `QFState` + `evaluate_qf`；`C2_v1` 现为 `215 passed`。
4. **归一化模块分叉**：`C2_v1/.../physics/normalization.py` 把 `e0_v_per_cm`
   改名为 `e0_v_cm`、删除 `qr0_a_cm3`、增加 `normalize_cm/denormalize_cm`；
   根包仍用 B 的 W1 版本。需确认哪一版是 A 的正式交付（根包 W2 测试当前依赖 B 版）。
5. **`io/units.py` 分叉**：A 的 `C2_v1` 版本只有 `convert_units`，删除了
   `UnitError`、`require_suffixed_field` 与 cm/SI 后缀校验；这会违反 W2-B4。
   根包明确保留 B 版，**不得**把 A 的简化版合并进来；A 的求解器不依赖单位层。
6. **`device/mesh` 的 A 版校验增强**（`area_cm2` 可空、右端必须 0 V、
   `segmented` 必须含结区断点）：根包尚未合并；需 A 确认是否作为正式契约，
   其中“右端 0 V”与 `contact_targets` 的右端参考一致，建议 W4 前合并。
7. **（W5 新增）Newton 在 0.10–0.15 V 失败，原因未查清**：在 0.05 V 的等差梯子上，
   Newton 在 0.10、0.15 V `LINE_SEARCH_FAILED`，在 0.05、0.20、0.25、0.30 V 正常收敛。
   失败现场可测：接触投影把左端 `η_n` 一次抬 `Δv = 1.93`，内部结点仍是旧值，边 0–1 的
   SG 通量跳到 `1e9` 量级，该行尺度由这条通量自己算出，于是 `|f| == scale`、
   scaled 残差读出 `1.0`。
   **三个假设都已被实测证伪**（`reports/week05_acceptance.md` §4.1）：
   ① "台阶即原因"——`0 V → 0.05 V` 有相同签名却收敛；② "`Δv` 太大"——同一 `Δv = 1.93`
   在 0.10 失败、在 0.20 通过；③ "初始边界层通量是判据"——六个偏压投影后 `max|jp|`
   都是 `1.96e9`。
   B 不再按单一根因提修法，请 A 一起定性。候选方向：(a) 投影后对内部结点做线性外推整流；
   (b) 线搜索 merit 用求解开始时冻结的尺度（B 已实测 (b) 单独使用**无效**）。
   **2026-11-18 复核结论：这是"完整 Newton 步过冲"，按约定改用自适应绕过，不再改求解器。**
   已排除的：①FD oracle 在失败状态上 `rel = 1.08e-10`（不是求导）；②稀疏/稠密两种线性
   解法给出同一结论（merit `32.69274` vs `32.69294`，不是线性解精度）；③沿零方向挪
   `1e-12` 只让 merit 变 `0.004%`（不是数值噪声）；④消去接触未知量后 cond 只从
   `6.2e14` 降到 `3.1e14`（不是接触规范自由度）。
   剩下的可测事实：`α=1` 之后 P 区相邻两条边的 `jp` 由"同为 `1.84e-3`"变成 `2.90e-3`
   与 `2.54e-2`，落差 `2.2e-2` 除以 `w = 1.2e-3` 得该行残差 `18`，merit 因此 ×17，
   `[1e-6, 1]` 内再没有 `α` 能减小 merit。
   处理：`sweep.adaptive` 把 `ΔV` 限制在可用范围（0.02 V 内全部收敛），
   不调判据、不改阈值。`w08-release` 之前 A 若要复核，从
   `python scripts/diagnose_newton_step.py` 的 `[6]` 段开始。
   复现：`python scripts/diagnose_newton_step.py`；详见 `reports/week05_acceptance.md`
   §4.1 与 §8。
   **对 Gate 2 的影响**：T11 要求"相同器件/网格/偏压/容差"下两法一致，而在这份登记基准
   （0.05 V 梯子）上 7 个偏压里有 2 个 Newton 不收敛，导致 T11 无法按原样签核。
8. **（W5 新增）A 的 `reverse_sweep.py` 未并入根包**：`C2_v1/src/minitcad/simulation/reverse_sweep.py`
   （`solve_reverse_sweep`、`ReversePoint`、`ReverseSweep`）属于 A 的 W5 反向扫压探索，
   根包的 `run()` 仍只按正向偏压表走。若 W6 要覆盖反向偏压，需要先定义它的
   `RunResult` 映射（当前 `Attempt` 语义是“正向扫压的一次尝试”），再并入。
9. **（W5 新增）`Attempt.note` 是 dataclass 末尾追加的字段**：位置参数调用
   `Attempt(bias_V, status, runtime_s, result)` 不受影响，但字段表变长，
   已同步 `tests/test_public_api.py::test_run_result_contract` 与 §3 的表格。

## 6. 签字

A：**已认可**（2026-11-18 认可 Newton 失败机制的诊断与「用自适应继续法规避」的处理；
§5 其余各项待逐条签署）

B：**已签**（2026-10-25 复核 commit `b195ce5`；2026-11-03 加固复核 + 公共 API 冻结；
2026-11-10 同步 `e6c8a5f`；2026-11-18 W7 冻结 + Gate 2 补做，根包 = 392 passed；
A 的参考树当时 215 passed，该副本已于同日移出仓库；2026-12-05 W8 复核 `d9af8bd`，
公共 API / `RunResult` / 三文件 schema 未被 GUI 改动，补 `scripts/compare_gui_cli.py`
进程级对照与 `tests/test_gui_contract.py` 结构约束，见 `reports/week08_gate3.md` §8–§10）
