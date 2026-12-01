# Photdis 统一观测样本与距离标尺

这一轮以 [11 月 27 日任务稿](author_scope.txt) 和 [工作主线梳理](chatgpt-conversation://6b0844ab-9080-83ea-b56f-205670644c37) 的最终决定为准。历史基线是 `118d0067`。优先继承[选择独立的同星比较](../final_catalogue.md)、[科学交付](../science_closeout_20261120/report.md)、[南北同星实验](../v3_11_result.md)、[原光度函数试验](../v3_7_result.md)及[历史 v9 发布回执](../../publication_closeout_v9/README.md)。该发布回执的公开托管仍由作者决定。Pro 对 v10 的检查提供论文背景，当前本地仓库与附件均没有 v10 源文件。

## 观测定义

使用 NERSC 上南、北原生 DR11.0 sweep 足迹，全部银纬。固定半开边界 `0 ≤ E(B−V)_SFD < 0.1` 和南天等效观测 `r < 23`。三带实际 `TYPE=PSF`、有限正通量、正逆方差、正 `MW_TRANSMISSION`、`NOBS ≥ 1`、`S/N ≥ 5`、`FRACMASKED < 0.4`、`FRACIN > 0.7`、`FRACFLUX < 0.5`。固定 `MASKBITS` 位 2–7、10，含三带饱和、三带全遮掩以及 BAILOUT。所有条件对两侧一致。每个原始文件保存可加和的首次排除计数。未核实形态排除并计数。原始提取无星等预裁剪，直到 DR11 北转南关系冻结才应用共同边界。

消光校正先作用于原生测量。以 `m0 = 22.5 − 2.5 log10(flux / MW_TRANSMISSION)` 建立共同去消光星等。北天的共同观测 `r` 为变换后的 `r0` 加回原生 `−2.5 log10(MW_TRANSMISSION_R)`。南天直接使用观测 `r`。原生系统、原始通量、逆方差、传输率和图像质量指标随源保留。[DR11 目录](https://www.legacysurvey.org/dr11/catalogs/) · [掩码定义](https://www.legacysurvey.org/dr11/bitmasks/) · [DESI 通带变换](https://desitarget.readthedocs.io/en/latest/_modules/desitarget/cuts.html)

按已用的南北归属规则和唯一物理身份处理重叠。保留两次测量供配对校准，主表保留一行。模型支持单列，全部通过观测规则的物理源进入主表。冻结源、天空块、星团角色后，按同一个参考质量和主标签政策贯通两侧。历史训练、校准和验证身份同时登记。

## 当前实测范围

原生 DR11.0 清单有 2,126 个 sweep。全部 3,967,618,454 条原始记录均有筛选归宿，419,207,109 条通过原生观测要求。共同星等、归属和 Gaia 别名处理后，S 有 293,399,980 个唯一源。其中 20–21、21–22、22–23 等分别有 49,518,649、65,542,009、89,193,947 个，20–23 等合计占 69.62%。在独立随机点上，低消光 grz 观测几何面积为 23,749.52 平方度，掩码后的面积为 23,720.20 平方度。源级的形态及去混叠选择另有各自计数。[主样本回执](../../manifests/unified_sample_20261127/sample/complete.json) · [南天面积](../../manifests/unified_sample_20261127/area/south/area_total.csv) · [北天面积](../../manifests/unified_sample_20261127/area/north/area_total.csv)

全量生产覆盖 S 的 1,730 个原生分片。271,296,776 个源有完整距离 PDF，占 92.47%，其中 262,519,720 个为有界状态，8,777,056 个达到多峰判据。其余 22,103,204 个源保留无模型支持状态。全量审核核对了物理源唯一性、原生身份及 PSF 类型、PDF 归一化与硬层和概率层守恒。[全量审计](../../manifests/unified_sample_20261127/delivery/complete.json) · [分片索引](../../manifests/unified_sample_20261127/delivery/partition_index.csv) · [全天分布](figures.md)

原生扫表按首次排除原因统计，1,745,801,480 行为非 PSF，0 行缺少可核实的形态，816,077,584 行超过消光准入，100,629,479 行有无效测量，800,388,088 行不满足三带信噪比，84,385,596 行因像质比例排除，1,129,118 行因成像位标志排除。全部阶段和通过量之和等于原始行数。[扫表回执](../../manifests/unified_sample_20261127/scan_000.json)

共同通带基于 2,332,160 个唯一同星对中的 200,926 个高信噪比校准对象。去消光星等下，北转南变换以 `g−r` 为 g 波段横坐标，以 `r−z` 为 r、z 波段横坐标。三带的南等效减北原生截距依次为 +0.00904、+0.00322、+0.00217 mag，系数为 −0.06493、−0.02560、+0.00784。扣除两侧随机测量方差后，稳健核心的逐带局部散布约 0.01314、0.01033、0.01553 mag。六参数的共同协方差与局部散布矩阵同时保留。独立测距接缝使用冻结共同 QRF 后的留出块。[通带回执](../../manifests/unified_sample_20261127/calibration/fit/complete.json) · [拟合与协方差](../../manifests/unified_sample_20261127/calibration/fit/transform.npz) · [开发天空残差](../../manifests/unified_sample_20261127/calibration/fit/development_residuals.csv)

147,679,603 个 S 源匹配到 Gaia DR3。3,225,457 个通过几何距离资格，107,989,533 个有合格带符号视差，其中 17,053,784 个校正视差为负。位置关联得到 2,542,547 个唯一 SpecDis 和 3,023,780 个唯一 SPDist 记录，SPDist 另有 864 个位置缺失记录通过唯一、经核对的 Gaia 身份关联，其中 133 个通过距离资格。各参考重叠，不能相加作为唯一源总数。[Gaia 回执](../../manifests/unified_sample_20261127/references/gaia_census.json) · [谱距关联](../../manifests/unified_sample_20261127/references/spectra_matches.json) · [位置缺失回执](../../manifests/unified_sample_20261127/references/positionless_gaia.json)

同一源的参考优先级为 Gaia 几何、SpecDis、SPDist。后两者在与 Gaia 匹配的独立校准块上分别减去 0.09349、0.10818 mag。两个固定训练规模为 291,181 和 1,000,000，后者从 3,503,399 个合格训练源按固定光度与人口分层压缩。模型选择区有 39,458 个参考源，38,731 个获得两种预测。预定综合损失为 0.63161 与 0.63273。共同模型采用 291,181 源方案。代表性生产路径实际通过 16,384 行验收，并逐元素复现其中既有 4,096 行串行状态与完整直方图。[训练登记](../../manifests/unified_sample_20261127/training/complete.json) · [参考尺度](../../manifests/unified_sample_20261127/training/scales.json) · [模型冻结](../../manifests/unified_sample_20261127/model/freeze.json) · [生产回放](../../manifests/unified_sample_20261127/production/representative_parallel/complete_000.json)

ELAIS-N1、E-COSMOS 分别获得 47,893 和 48,434 对唯一 CLAUDS×HSC 位置匹配。22–23 等内，两侧均有可用 grz 的匹配分别为 14,162 和 13,781。条件单星主序 HSC `grizy` 反演分别有 4,183 和 5,070 个对象通过形状支持。两场没有落在该支持内的高质量几何锚点，独立带符号视差检验的零点调整也未获支持。多色距离以模型条件一致性解释。当前主序参考的绝对尺度仍主要由共距系统检验。历史 GD-1 名单有 262 个源进入 S。[ELAIS-N1](../../manifests/unified_sample_20261127/deep/ELAIS-N1/coverage.csv) · [E-COSMOS](../../manifests/unified_sample_20261127/deep/E-COSMOS/coverage.csv) · [共距成员与流覆盖](../../manifests/unified_sample_20261127/systems/member_coverage.csv)

HACKS 提供两团 927 个唯一位置匹配。在 NGC 6362 增加 14 个 20–21 等、2 个 21–22 等自行相符的源，22–23 等仍无共距锚点。CFIS 公开表 44,506 行中的 30,773 个进入 S。其中 20–21 等只有 2 个，21–23 等为零。两种训练名册各与 CFIS 重合 377 和 1,089 个源。CFIS 表缺少自身训练测试角色和 Gaia 身份列，适用范围以实际交集为准。[HACKS](../../manifests/unified_sample_20261127/systems/hacks/same_sample_faint_coverage.csv) · [CFIS](../../manifests/unified_sample_20261127/systems/cfis/coverage.csv)

## 验收台账

| 阶段 | 必须核对的证据 | 状态 |
| --- | --- | --- |
| 0 数据与历史 | GitHub/NERSC 基线、原始 FITS 定义、历史结果、指定历史对话、任务稿和样式锁 | 已核对基线、对话和四文件行数 |
| S 提取与归属 | 逐 sweep FITS 行数守恒、PSF 排除数、共同 r 边界、跨系统对应和别名、主表唯一性、各星等和天空份额 | 已完成，S 为 293,399,980 个唯一源 |
| A1 共同通带 | 独立空间和物理源配对、逐带残差、扣除双侧观测误差后的散布、共有系数不确定度、同模型接缝 | 2,332,160 对，独立测距有 3,491 对双侧 PDF。16–22 等各档中位接缝绝对值小于 0.01 mag，22–23 等为 +0.092 mag |
| A2 共同参考 | 全部可用 VAC/几何参照的关联、冲突和质量账、同源唯一训练标签、漏泄审计、标尺相关性 | 已注册 147,679,737 个源，其中 3,503,399 个具备训练角色和唯一主标签 |
| A3 训练冻结 | 固定模型家族，比较两个规模、叶概率权重和代表性、选择区表现、独立验收和最终模型哈希 | 已选 291,181 源方案，开发区比较与生产回放均完成 |
| B1 条件误差 | 相同目标的旧模型、简单基线、新 QRF，偏差/NMAD/尾部、区间宽度、参考中心和观测空间校准，暗端各格参考覆盖 | 已完成，85,693 个独立参考源，三方法共同支持与暗端缺失均有底表 |
| B2 测量与标尺 | 原生扰动/北转南传播验证、前景全柱消光响应、金属丰度和演化依赖，剩余混杂 | 同星终检、前景三带半柱扰动和有标签的条件残差均已完成 |
| B3 迁移与 LF | 实际硬/PDF 距离层、未分类和无支持计数、光谱框架比较、三种固定人口情景、共同支持和 ESS | 已完成经验、盘丰富和晕丰富的四种硬／PDF响应矩阵 |
| C1 深场 | CLAUDS×HSC 两场，候选匹配与误差、深形态、独立曝光与额外波段，已验证的多色距离实际覆盖 | 两场完成测光、形态、额外波段和条件多色比较，22–23 等绝对标尺仍无锚点 |
| C2 结构 | 现成已知成员重新与 S 相交，星团整系统距离项、必要 HACKS 交集、GD-1 距离层和沿流概率质量 | 9,717 名已知成员和独立 HACKS 补充试验已完成，GD-1 的 262 人全部获得 PDF |
| C3 过渡 | 公开 CFIS 样本范围、实际独立性和适用覆盖 | 已核实与 S 的 30,773 个唯一匹配和实际训练重合 |
| D 生产与交付 | 一次冻结模型全量生产，主表、状态和完整 PDF 数守恒，面积分母，6–8 组英文论文图和复现程序，中文综合判断、论文修改依据和同步回执 | 48 批、1,730 个分片全量审核通过。独立结构预测与生产回放一致。F01–F08 均已重绘、目检并核对文件哈希。[运行清单](../../manifests/unified_sample_20261127/production/jobs.json) · [图件目录](figures.md) |

## 运行

[距离目录路径、分片和列说明](catalogue_quickstart.md)

[当前统一目录的发布准备、字段与样例](../../publication_closeout_unified/README.md)。数据与运行回执在 NERSC 的 `/pscratch/sd/y/yunao/photdis_pipeline/data/unified_sample_20261127/`。在分配的 CPU 上用 `bash scripts/run_unified_sample.sh <stage>` 复现。正式生产代码为 `6008e366`，模型版本和权重见冻结回执。[模型冻结](../../manifests/unified_sample_20261127/model/freeze.json)

`sample/partitions.json` 指向原生观测主表。`production/production/<native_partition>/states.npz` 按同样的行序包含状态、五个模数分位数、硬距离层、各层概率与参考角色，并保留原生 `ls_id`、`TYPE` 与 Gaia 身份。状态 0 没有模型支持，1 有有界 PDF，2 有达到固定判据的多峰 PDF。`histograms.npz` 保存状态 1 和 2 的 `row`、`ls_id`、`TYPE`、归一化质量 `mass`、左端模数 `mu_left` 及通用模数箱宽 `bin_width`。每行网格边界为 `mu_left + bin_width * arange(n_bins + 1)`。CDF 可直接按箱进行分段线性插值。`delivery/catalogue_sky.npz` 保存全量聚合，`systems/` 保存全量结构回放。

[中文科学判断](assessment.md) · [论文修改依据](manuscript_evidence.md) · [论文图目录](figures.md)
