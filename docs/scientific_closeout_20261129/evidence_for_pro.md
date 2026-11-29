# 给 GPT Pro 的逐节科学证据

这是改稿核对表。数字与定性判断使用下列各表中的对象、分母和误差定义。各节主张的强度以独立数据所支持的信息为准。

| 论文位置 | 可核对主张 | 正文图和数据 |
| --- | --- | --- |
| 科学问题与前人 | 此工作量化 LS 原生三带的距离信息、条件光度分支及其向距离层的迁移。BJ 使用 Gaia 视差与光度先验。StarHorse 和 CFIS 利用不同的观测信息。photoD 和 HSC MSTO 体现深测光、星族先验及前向建模对物理解释的作用。 | [BJ 产品](https://bailer-jones.www3.mpia.de/gedr3_distances.html) · [StarHorse](https://doi.org/10.1051/0004-6361/202142369) · [CFIS](https://arxiv.org/html/1910.03076v2) · [Rubin photoD](https://arxiv.org/html/2512.24109v1) · [HSC 晕 MSTO](https://arxiv.org/html/2604.10280v1) |
| 数据及共同定义 | 以观测准入定义单一 S。各图以同一 S 或其外部匹配交集为分母。20–23 等保留。点源形态与是否为恒星的知识来自不同测量。 | Fig. 1、A1 · [统一选择](../unified_sample_20261127/README.md) · [已审计的全量清单](../../manifests/unified_sample_20261127/delivery/complete.json) |
| 模型与不确定度 | 共同 QRF 是参考人口条件下的概率模型。已有训练规模对比、主标签来源及占据格验证。随机观测项、跨源标尺、条件光度和参考噪声分别解释。 | Fig. 1、A2 · [主标签](../../manifests/unified_sample_20261127/training/complete.json) · [两规模选择](../../manifests/unified_sample_20261127/model/freeze.json) · [共同参考尺度](../../manifests/unified_sample_20261127/training/scales.json) |
| 同星验证与暗端 | 共同参考尺度和 IPW 口径优先。方法差值配对并保留实际天区块与有效 N。说明 BJ 和 Gaia 可能共享数据及旧约 10% 精度的具体参考条件。 | Fig. 2、3 · [加权统计](../../manifests/scientific_closeout_20261129/references/weighted_distances.csv) · [配对区间](../../manifests/scientific_closeout_20261129/references/paired_block_intervals.csv) · [历史条件交集](../../manifests/scientific_closeout_20261129/legacy/historical_benchmark_intersection.csv) |
| 距离 PDF | 分别报告参考中心、参考误差积分、卷积评分和观测空间 PIT。暗端弱视差的功效只能解释为指定集体位移在现有噪声、抽样和共同零点条件下的辨识能力。 | Fig. 3 · [概率统计](../../manifests/scientific_closeout_20261129/references/probability_validation.csv) · [固定位移](../../manifests/scientific_closeout_20261129/references/faint_parallax_power.csv) |
| 星族和共距误差 | 原始外部成员选择上的低主序共距比较，以及低光度近邻尾部的身份和训练支持。M5 保留开发角色。整团标尺项跨成员共同。 | Fig. 1、4 · [外部成员变化](../../manifests/scientific_closeout_20261129/systems/cluster_membership_recovery.csv) · [下主序统计](../../manifests/scientific_closeout_20261129/systems/cluster_sequence_statistics.csv) · [47 源核查](../../manifests/scientific_closeout_20261129/seam/gaia_low_luminosity_audit.csv) |
| LF 和距离层 | 明确给出 R(b∣a,c) 与 P(a,c∣b) 的分母、各有四种硬/软定义、三种固定人口情景及真实覆盖。比较经验情景的矮星／巨星差异、情景范围和天区区间。 | Fig. 5 · [权重作用及截断](../../manifests/scientific_closeout_20261129/population/weights_and_clipping.csv) · [层支持](../../manifests/scientific_closeout_20261129/population/reference_layer_support.csv) · [响应](../../manifests/scientific_closeout_20261129/population/responses.csv) |
| 外部暗端 | HSC 测光、条件 MIST 距离和深形态使用各自有效域。候选尺度受选择 profile 与留出有符号视差共同约束。写明 u 进入额外颜色、原尺度差在亮端已经出现。 | Fig. 6、A2 · [暗端分母](../../manifests/scientific_closeout_20261129/deep/morphology_domains.csv) · [候选尺度检验](../../manifests/scientific_closeout_20261129/deep/scale_decisions.csv) · [接缝分层](../../manifests/scientific_closeout_20261129/seam/seam_strata.csv) |
| 银河系结构和结论 | 对 GD-1 thin、cocoon 分别用完整 PDF 统计宽层与窄窗。体积、成像分母和真实人口比例的额外限制单列。 | Fig. 7、A1 · [完整 PDF 回收](../../manifests/scientific_closeout_20261129/systems/gd1_distance_windows.csv) · [科学判断](assessment.md) |

需要新数据或外部信息的量包括 21–23 等同星绝对距离覆盖、全成像 S 的恒星身份与分支选择率、同一颜色内的年龄与金属差异、前景消光的逐源深度，以及真实细流的视线距离剖面。术语、色标、形态与 No PDF 的实际含义在图注中给出。[英文图注及旧图去向](figures.md)
