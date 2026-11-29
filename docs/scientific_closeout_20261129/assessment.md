# 冻结目录后的科学判断

## 样本和统计问题

统一主样本 S 有 293,399,980 个 LS DR11 PSF 点源，其中 204,254,605 个在 20–23 等。观测边界为共同南天等效 r<23，保留所有银纬，消光门槛为 0≤E(B−V)ₛꜰᴅ<0.1。271,296,776 个对象有完整距离 PDF，22,103,204 个对象保留无模型支持状态。PDF 表达共同 QRF 在恒星模型和参考人口条件下的距离分配。成像点源的真实恒星数另需恒星身份概率与观测选择。23,720.20 平方度为低消光掩码几何面积。[原全量审计](../../manifests/unified_sample_20261127/delivery/complete.json)

最终参考统计以 inverse inclusion probability 恢复合格参考框。等权统计保留为原分层名册的结果。参考框由 Gaia、光谱选择和独立天区共同定义，成像 S 与参考框的物理人群比例涉及额外选择信息。方法差值使用同一 PSF 点源、同一参考和同一预测支持。95% 区间以原最终天空块作成对重采样。所有联合条件表保留真实 N、有效 N、估计参考数、支持缺失和天区数。[加权距离和覆盖](../../manifests/scientific_closeout_20261129/references/weighted_distances.csv) · [配对差值](../../manifests/scientific_closeout_20261129/references/paired_block_intervals.csv)

共同参考口径在已发布模数上给 SpecDis、SPDist 分别加 −0.09349、−0.10818 mag。原校准块的 16%–84% 区间分别为 [−0.09750, −0.08885] 与 [−0.12109, −0.09622] mag。比较统一用共同尺度，逐表保留原发布尺度。训练候选 3,503,399，采用 291,181 条，Gaia、SpecDis、SPDist 各 126,603、120,147、44,431。训练权重贯穿分裂和叶概率。原 100 万对照的综合损失 0.63273，代表性名册为 0.63161，两者 M5 低主序偏差均约 +0.58 mag。该测试约束同类参考人口内的规模敏感性。[参考尺度](../../manifests/unified_sample_20261127/training/scales.json) · [训练登记](../../manifests/unified_sample_20261127/training/complete.json) · [模型冻结](../../manifests/unified_sample_20261127/model/freeze.json)

| 参考 | 原始条目或身份请求 | 质量或位置阶段 | 进入冻结代表性训练 |
| --- | ---: | --- | ---: |
| Gaia DR3 | 147,687,528 个 S 中待核对的关联身份 | 确认 147,679,603 个，107,989,533 个带符号视差合格，3,225,457 个几何距离合格 | 126,603 |
| SpecDis | 4,140,838 | 源表有 3,473,634 个质量合格项，与 S 有 2,542,547 个唯一位置关联 | 120,147 |
| SPDist | 6,272,510 | 源表有 3,709,488 个质量合格项，与 S 有 3,023,780 个唯一位置关联，另有 864 个位置缺失项经核实的 Gaia 身份关联 | 44,431 |

光谱质量门槛、位置关联、物理源去重、天区角色与主标签优先级共同决定训练入口。位置关联数包含后来不满足距离质量的对象。Gaia 优先，其次 SpecDis、SPDist，之后再按固定概率抽样。南北候选参考数差异来自实际覆盖及可用参考人口。[Gaia 参考](../../manifests/unified_sample_20261127/references/gaia_census.json) · [光谱源表](../../manifests/unified_sample_20261127/references/spectra_sources.json) · [位置关联](../../manifests/unified_sample_20261127/references/spectra_matches.json)

## 距离误差和可识别来源

| 成分 | 本轮可量化的证据 | 含义 |
| --- | --- | --- |
| 原生测光 | 固定原生 grz 通量扰动、共享 g 与两颜色协方差 | 逐源测量噪声沿实际非线性模型传播 |
| 北转南 | 三带同星局部散布约 0.010–0.016 mag，共同系数协方差 | 局部散布与跨源共同量同时保留 |
| 参考标签 | 经验叶分布含选定标签和标签误差 | 条件真实光度散布与参考噪声混合 |
| 光谱尺度 | 校准块上的两个共同模数平移和区间 | 来源关联项，在同一来源所有点上共同作用 |
| 全柱消光 | d<1 kpc、0.06≤E(B−V)<0.1 的半柱敏感性约 −0.18 至 −0.19 mag | 固定假设变化造成的响应 |
| 物理光度分支 | 共距序列、可分类同星和 LF 迁移 | 给出不同光度分支的偏差方向和距离层转移 |
| 训练有限性 | 291,181／1,000,000 的冻结规模试验 | 当前同类参考池的规模敏感性 |

参考中心包含率、参考误差落在预测区间内的积分质量、参考卷积评分、观测带符号视差的预测 PIT 分别衡量不同量。跨源共同尺度项按天区或来源传播。单星区间能否覆盖真实距离依赖外部距离及其误差模型。[概率统计](../../manifests/scientific_closeout_20261129/references/probability_validation.csv) · [消光敏感性](../../manifests/unified_sample_20261127/validation/foreground_full_column_response.csv)

## 同星基准与暗端距离信息

公开 BJ 光度几何产品按 Gaia 身份查询 85,693 个已登记留出源，85,119 个有公开产品记录，其中 3,199 个复用历史查询。有效的 BJ 中位数与区间另外判定。A 中共同支持指当前 QRF、同标签颜色格、BJ 和相同合格参考。历史原生 QRF 比较使用自己的共同名册。BJ 使用 Gaia 数据，与 Gaia 几何参考共享信息。[BJ 实际查询回执](../../manifests/scientific_closeout_20261129/references/bailer_jones.json) · [同星比较与天区区间](../../manifests/scientific_closeout_20261129/references/paired_block_intervals.csv) · [BJ 产品](https://bailer-jones.www3.mpia.de/gedr3_distances.html)

- **18–20 等。** 共同尺度与加权口径下，在 SpecDis 的 16,821 源上，QRF 相对距离 NMAD 为 13.38%。相对颜色格改善 0.67 个百分点（95%：0.27–1.00），相对 BJ 改善 2.49 个百分点（1.60–3.26）。SPDist 的 16,750 源为 15.30%，相对颜色格和 BJ 分别改善 0.79、1.70 个百分点，两项区间均排除零。同一 Gaia 几何参考中 QRF 比颜色格改善 2.46 个百分点，却比共享 Gaia 数据的 BJ 多 16.17 个百分点的散布。
- **20–21 等。** SpecDis 的 2,434 个公共基准共同源，QRF 相对 NMAD 33.66%，绝对模数残差超过 1 mag 的比例 22.27%，68% 区间包含参考中心的比例 51.07%。SPDist 的 1,603 个共同源分别为 30.79%、14.29%、41.73%。与颜色格的 NMAD 差值区间跨零。SPDist 下 QRF 的大误差尾比颜色格高 1.87 个百分点（0.98–2.88）。相对 BJ 的光谱基准改善包含这个特定参考和测距输入信息条件。
- **21–23 等。** 21–22 等的 QRF 距离参考仅有 Gaia 几何 5、SpecDis 29、SPDist 17 个。22–23 等仅有一个共同模型支持的 SpecDis 参考，Gaia 几何为零。保留全部暗端观测点源。精度论证主要来自独立测光、共距交集、同星接缝与带符号视差的集体尺度敏感性。

旧约 10% 精度由旧参考角色下 18–20 等、光谱 2–5 kpc、弱 Gaia 几何矮星构成。历史参考组为 SpecDis 9,355、SPDist 8,927。原方案重放得到 QRF 9.77%／10.38% 与 BJ 13.27%／14.06%。新 S 保留原全部对象。重施共同 18–20 等和冻结 QRF 支持后余 9,338／8,910 源，与本轮最终留出名册再相交的对应交集仅各 57 源。旧角色上的回放用来溯源，独立新口径使用当前留出表。[旧发表数字的口径](../v3_final_result.md) · [旧样本的逐阶段交集](../../manifests/scientific_closeout_20261129/legacy/historical_benchmark_intersection.csv)

带符号 Gaia 的三档留出名册有 5,694、2,889、90 个获模型支持的对象。22–23 等中央 95% 之外的参考实际只有 1 个。有限模拟在这些对象的缓存 PDF 和正式视差误差上注入统一模数位移，保留抽样权重及每空间块的共同零点。对于最暗档，±0.3 mag 的条件检验功效约 80%–82%，±0.5 mag 约 99%–100%。该组预测视差中位约 4.66 mas，视差测量标准差中位约 1.25 mas，是特定近端条件样本。实际带符号视差评分中，+0.3 mag 相对名义的平均变化 −0.0171，块区间 [−0.0778,+0.0415]。−0.3 mag 及 ±0.5 mag 均降低评分。这是当前对象的集体尺度约束。21–23 等整个 S 的绝对标尺和逐星 68% 或 95% 真距离覆盖仍缺少独立锚点。[模拟功效及实际配对评分](../../manifests/scientific_closeout_20261129/references/faint_parallax_power.csv)

## 暗端接缝与极低光度分支

22–23 等的 522 对已支持同星，北减南模数中位差为 +0.092 mag，NMAD 0.408 mag。它们来自块 78 和 148，块中位值 +0.129、+0.061 mag。整个接缝检验覆盖三个最终天空块。两侧任一共同 r 距准入边界不足 0.2 mag 的 62 对中位差是 +0.228 mag，远离边界的 460 对仍为 +0.082 mag。用颜色相近的较亮双侧测量和实际暗端两侧通量误差复放四次，重施三带 S/N 和共同 r 准入后，NMAD 达 0.314–0.372 mag，中位差为 −0.020 至 +0.033 mag。受控噪声解释了相当部分散布。实际暗端的共同偏移仍可能涉及分支、边界和空间人口。该结果限定在观察到的重叠区域和复放支持，未引入新的全场平移。[南北详细分层](../../manifests/scientific_closeout_20261129/seam/seam_strata.csv) · [配对噪声复放](../../manifests/scientific_closeout_20261129/seam/seam_noise_replay.csv)

20–21 等共同支持的 47 个几何参考（北 38、南 9）中，Gaia 几何绝对 G 中位为 14.87 mag，LS 去消光绝对 g 中位为 15.37 mag。几何参考良好（Gaia RUWE 中位 1.002）。共同 QRF 距离与几何距离的比值中位为 52.28，真值 ±0.5 mag 周围的预测质量中位约 0.0022。个别对象有大得多的近分支质量。对照的 14 个较近颜色和 r 的参考源，该质量中位为 0.686。目标源的 128 个训练颜色邻居中，落在该源真实绝对 g ±0.5 mag 的个数中位为 1，对照为 92。冻结森林在名义颜色上的叶 PDF 中，这段真实光度范围的质量中位约为 0.0018，对照为 0.6893。LS 入表位置与 Gaia 坐标相同，这些位置可能继承 Gaia 测量，因而同位结果只能核对目录身份。自行和光度诊断支持低光度分支错误，物理类别仍按实际外部证据命名。[47 源及对照](../../manifests/scientific_closeout_20261129/seam/gaia_low_luminosity_audit.csv)

## 共距序列和 GD-1

从 Vasiliev–Baumgardt 的原发布 Gaia 名单按既定成员概率 >0.9 与冻结 S 精确相交，M5、M13、M30、M92、NGC 6362 获 15,394、17,202、4,350、6,252、6,241 个源。全部 9,455 个原列表中的星团 S 对象均重获，增加 39,984 个独立光度准入对象。恢复的五团成员无共同 QRF 训练身份重叠，M5 继续作为模型选择系统。扩展名单及配对变化以各团真实覆盖解释。逐源预测读取已生产状态文件，整团距离误差在抽样中作为共享尺度项。[成员恢复](../../manifests/scientific_closeout_20261129/systems/cluster_membership_recovery.csv) · [序列统计](../../manifests/scientific_closeout_20261129/systems/cluster_sequence_statistics.csv)

20–21 等重新相交后，NGC 6362、M13、M30、M92 的下主序有 PDF 量为 1,451、5,246、1,102、2,137。共距模数中位残差分别为 +0.586、+1.048、+0.923、+1.073 mag。多个系统均出现向更远距离迁移。不同星团的分支、共用距离尺度和观测准入不同。HACKS 另外得到的自行相符暗成员仍保留为补充验证。[下主序条件统计](../../manifests/scientific_closeout_20261129/systems/cluster_sequence_statistics.csv) · [HACKS 控制](../../manifests/unified_sample_20261127/systems/hacks/new_member_distance_summary.csv)

GD-1 由 Jarvis 外部成员概率恢复 152 个 thin 和 110 个 cocoon，全部有已审计 PDF。thin 的 5–10 kpc 层回收 83 个硬中位数、73.90 个 PDF 等效源，轨迹 ±10% 内为 31 与 28.29。cocoon 对应宽层 67 与 57.91，窄层 30 与 23.48。宽层可用于比较统计响应。薄流窄距离剖面面临显著迁移。cocoon 相对细流轨迹的深度同时涉及真实结构。Jarvis 轨迹采用经验序列节点，发布表没有节点协方差。记录的窄窗是恢复定义。[沿流窗宽统计](../../manifests/scientific_closeout_20261129/systems/gd1_distance_windows.csv) · [Jarvis 等](https://arxiv.org/html/2604.20958v1)

## LF 与双向迁移

令 D 为日心距离，R、z 为对应银心柱坐标。经验情景使用逆纳入权重。两个人口情景的相对权重是三个因子的乘积。

- 空间项采用 `[(1−f)ρ_disk+fρ_halo]/[0.5(ρ_disk+ρ_halo)]`。盘项为薄盘 `exp[−(R−8)/2.6−|z|/0.3]` 加 0.12 倍厚盘 `exp[−(R−8)/3.6−|z|/0.9]`。晕项以 `s²=R²+(z/0.64)²`，采用 `(s/8)^−2.8 exp[−(s/100)²]`。长度单位为 kpc，太阳高 0.025 kpc。盘丰富、晕丰富的 f 为 0.15、0.70。权重是与等系数的空间混合基准比较，距离体积因子相消。
- 光度项只用于巨星，采用 `10^[α clip(M_r,−4,3)]`。盘丰富与晕丰富的 α 为 0.27、0.32。M_r 由共同去消光 r 与匹配参考模数求得。
- 有效 Fe/H 的对数权重采用两项高斯指数之差，参考均值和宽度为 −1.0、0.70 dex。盘丰富目标为 −0.72、0.22，晕丰富为 −1.46、0.30。对数比限制为 [−3.5, 2.5]。金属丰度缺失或误差超条件时此项为 1。

三个因子的乘积截到 [0.02, 40]，随后与逆纳入权重相乘，归一到各光谱参考框的经验总权重。参数来自既有固定敏感性实现，描述所选参考人口上可承担的对比。共同 QRF 已学到其参考人口先验。软迁移积为 `Σᵢ wᵢ P_ref(a) P_phot(b)`，两个边缘项因子化。参照尺度、通带及消光误差可以相关，保留硬参考与软参考的边界敏感性。[情景实现](../../scripts/final_catalogue_population.py) · [权重、截断和 ESS](../../manifests/scientific_closeout_20261129/population/weights_and_clipping.csv) · [加权绝对星等分布](../../manifests/scientific_closeout_20261129/population/weighted_luminosity.csv)

双积分经验情景中，参考 5–10 kpc 的巨星迁移到预测 2 kpc 内的质量，SpecDis 为 **40.95%**（95% 天区区间 36.34%–45.08%），SPDist 为 **38.40%**（34.56%–42.39%）。同定义普通已知金属矮星为 2.32%（1.79%–2.97%）和 1.84%（1.25%–2.66%）。盘丰富／晕丰富的巨星结果为 SpecDis 47.06%／26.22%，SPDist 51.47%／25.31%。情景幅度与各情景内抽样区间分别解释。[正向迁移区间](../../manifests/scientific_closeout_20261129/population/responses.csv)

反向条件化以后，在三种情景内，被分给预测 5–10 kpc 的质量中，参考 <5 kpc 的份额为 SpecDis 25.21%–34.87%、SPDist 24.27%–33.42%，参考 >10 kpc 的份额为 18.45%–22.81%、11.36%–18.77%。两参考框在可观测格中覆盖 S 的约 64%。SpecDis 巨星的有效 N 从经验情景 2,681 下降到盘丰富 712。距离迁移和预测层成分可在这些参考框内估计。S 的真实巨矮组成还需要成像与外部靶选函数。[双向四定义数组](../../manifests/scientific_closeout_20261129/population/migration_conditionals.npz) · [源域覆盖](../../manifests/unified_sample_20261127/population/support.csv)

## 20–23 等的独立深场证据

ELAIS-N1 和 E-COSMOS 原有微天空分块保持冻结。将共同尺度 profile 一次扩大到 [−2,+2] mag 后，候选值分别为 +0.71（块 16%–84% 为 +0.55 至 +0.86）和 +1.18（+0.90 至 +1.43）mag。两者的最优点与抽样区间在新范围内。用完整 HSC 条件混合概率在留出块评估，ELAIS-N1 的平均有符号视差 log score 提高 +0.0522（95% 区间 +0.0336 至 +0.0698），E-COSMOS 提高 +0.0143（−0.0084 至 +0.0357）。两场实际的高质量 Gaia 几何锚点均为零。ELAIS-N1 支持此条件模型上的集体位移。E-COSMOS 的留出证据仍不足。原始 HSC 条件距离和候选平移均保留，未改写 Photdis。[profile](../../manifests/scientific_closeout_20261129/deep/fixed_scale_profile.csv) · [留出尺度判断](../../manifests/scientific_closeout_20261129/deep/scale_decisions.csv)

Photdis 减原 HSC 模数在 18–20 等为约 +0.97、+0.98 mag，22–23 等为 +1.197、+1.199 mag。固定盘丰富先验将末档降到 +0.728、+0.720，晕丰富给 +1.319、+1.301 mag。深场距离用 HSC grizy 的 PSF 流量与 MIST 主序，CLAUDS u 参与额外颜色诊断。独立光谱距离交集在各场各通道有 47–59 条，r≥20 各组为 3–6 条。证据约束两个条件模型的相依尺度、星族先验敏感性及暗端观测误差。暗端逐星绝对尺度仍需要独立距离。[先验及颜色敏感性](../../manifests/scientific_closeout_20261129/deep/prior_sensitivity.csv) · [独立距离交集](../../manifests/scientific_closeout_20261129/deep/external_distance_overlap.csv)

在 22–23 等，ELAIS-N1 的 17,142 对匹配中有 1,827 对缺有效 i 形态、3,927 对缺全局分类。E-COSMOS 对应 17,667、1,597、5,135。有效 i 区需要 PSF、cModel 和测光状态可信。全局分类还要求五带形态及两类模板信息。发布表的坏测光／clean 位提供汇总诊断。形态标签的误分类和深场选择限制了对全样本污染的推断。[深场分母](../../manifests/scientific_closeout_20261129/deep/morphology_domains.csv) · [Desprez 等表 6](https://arxiv.org/html/2301.13750)
