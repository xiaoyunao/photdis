# 导师问题整合实验

本轮在科学基线 `2400006758277ef47a36bec2314f77d89c538be4` 的共同 DR11 系统上执行。采用作者提供的 `Photdis_Codex_Advisor_Integrated_20261201.md`，原文件 SHA-256 为 `ab9bdbeb66087c0358c34c45952ba1cca7da8b11d106c92b9bc50edd61fd4654`。配置文件登记了角色、抽样、评分、覆盖和扩展条件。[科学结果](scientific_summary.md) · [GPT Pro 交接稿](author_handoff.md) · [两幅候选图与底表](../../figures/advisor_comparison_20261201/README.md)。候选实验限定于共同观测 (r<21)。[登记配置](../../configs/advisor_comparison_20261201.json) · [投稿前小表](../publication_closeout_20261201/README.md) · [当前生产目录](../../publication_closeout_unified/README.md)

## 样本与评分复现

[角色名册回执](../../manifests/advisor_comparison_20261201/roster_receipt.json)绑定实际训练、开发、固定留出复核和代表样本。引用的参考目录仍按 Gaia 几何优先、其后 SpecDis、SPDist 取逐星主参考。相同身份的全部有效通道另存。口径沿用原共同距模偏移和抽样权重。普通矮星、贫金属矮星、金属丰度未定矮星、中间重力、巨星及未知类保留现有定义；K 巨星评价条件继承历史 4,200–5,000 K 温度范围。[星族定义](../../scripts/unified_sample_population.py) · [历史 K 巨星范围](../giant_information_decision_v1.md)

三种光学输入的全局分数取共同支持身份。在每个 chosen 参考、半球、星族、星等单元内进行加权成对分析，统一对达到 32 源的单元等权平均。各空间块将其计数同步用于两臂的 384 次重抽。输出保留实际相交的支持、天区块数和删块范围。CME、Q12 和可能的扩展各自登记请求与相同源 PDF 的分母。Gaia 带符号视差评分使用原生观测空间的完整直方图积分，包含负视差。

训练扰动使用四次固定身份和拟合种子，对原生测光和逐源参考独立抽样。北天保留逐源转换协方差，固定共享参数。联合输入与 (M_g) 使用同一个 (g_0) 实现。应用继续使用 128 个联合光学实现，以同一 (g_0) 转换到距模。WISE 添入独立通量扰动，(z) 和 W1 的共现颜色从同一实现产生。[误差来源表](../../manifests/advisor_comparison_20261201/uncertainty_inventory.csv)

## 数据与运行

NERSC 实验根目录为 `/pscratch/sd/y/yunao/photdis_pipeline/data/advisor_comparison_20261201/`。其中 `roster` 保存固定快照，`models` 保存候选及拟合数值摘要，`predictions/<role>` 存同身份的预测、支持标记和完整的实验距模直方图，`scores` 存逐源卷积分数与先验敏感性诊断，`statistics` 存计数、对比和报告。正式生产 PDF 仍来自冻结 `unified_sample_20261127`。

在 NERSC 已分配的计算节点上，用回执绑定的工作树和同一配置运行以下阶段：

```bash
cd /pscratch/sd/y/yunao/photdis_publication_20261201_code
runner=scripts/photdis_advisor_perlmutter.sh
bash "$runner" roster
bash "$runner" development C M CM CME W-C W-C1 W-C12
bash "$runner" score decision
bash "$runner" development C-K1 CM-K1 C-K2 CM-K2 C-K3 CM-K3 C-K4 CM-K4
```

若有扩展，依 `decision.json` 的 `additional_models` 运行 `bash "$runner" extensions <models>`。然后运行：

```bash
bash "$runner" score freeze
bash "$runner" review <models from review_freeze.json>
bash "$runner" score delivery
```

每一阶段登记身份和模型哈希。选择程序只评价开发角色。固定复核首次评分时需要完整开发冻结记录及所有拟合回执。


## 独立验收与文件映射

[科学验收](../../manifests/advisor_comparison_20261201/scientific_verification.json)逐项核对 38 个模型与角色表、1,777,346 行固定评估候选 PDF、32 个统计产物记录及两幅图。验证命令在相同计算环境中为 `python scripts/photdis_advisor_verify.py "$PHOTDIS_DATA_ROOT/advisor_comparison_20261201"`。18 项本地测试覆盖新增特征、同一次测光实现、百分数边界、CDF、参考得分、成对空间块和存量兼容性。

[紧凑统计](../../manifests/advisor_comparison_20261201)省去 NERSC `statistics/` 前缀。冻结共同支持 NPZ、逐源 PDF、候选模型及全分层压缩数据从实际 NERSC 路径读取。图件发布回执按 [图件目录](../../figures/advisor_comparison_20261201/README.md)记录压缩底表与其对应的原字节哈希。[作业记录](../../manifests/advisor_comparison_20261201/nersc_jobs.txt) · [19 个拟合回执](../../manifests/advisor_comparison_20261201/models)
