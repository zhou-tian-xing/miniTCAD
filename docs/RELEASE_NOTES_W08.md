# W8 发布说明

新增可选 PySide6 桌面入口 `minitcad-gui` / `python -m minitcad.gui.app`。
支持完整 YAML 和工程表单互相编辑、cm/SI 导入及 canonical cm 保存、三种网格、
Gummel/Newton 和自适应扫压。工作线程调用冻结 API，支持协作停止与安全关窗。

新增真实 I-V、物理剖面、全部尝试/回滚表、收敛报告、配置 SHA 和 run_id。
每次运行创建独立目录，沿用固定三文件 schema。补齐验收器对取消与零迭代的处理，
检查报告摘要与最终判决一致；数值算法和核心公共接口保持 W7 冻结。

新增 T16/T17 源码 Qt 测试、Windows onedir 构建脚本、EXE 集成测试和 CI。
科学/源码/Windows 发布各自的现测结果见 `reports/week08_gate3.md`。
T18 干净机器未验收前不能宣布完整 Windows 发布通过。

本工作区为解压源码，不含 `.git`；没有生成或宣称已有 `w08-release` Git tag。
恢复版本库后由发布负责人根据验收记录创建该 tag。
