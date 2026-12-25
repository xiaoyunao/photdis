# Photdis · AJ 改稿交接 | 2026-12-25

请以作者最近修订稿为底稿，若无更新则使用 12 月 11 日的 v4。先读[本轮科学结论与复现说明](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/docs/aj25/README.md)，再核对下列图表，完成一版可交导师审阅的英文 AJ 稿。科学结果已冻结，保留作者信息、文献和已有科学定义。请交付 PDF、可编译 LaTeX 源包和简短中文修改说明。若手边没有作者稿，请先向作者索取。公开仓库仅含科学资料。

**文章要回答的问题**是读者能用 DR11 测光获得怎样的距离约束，参考星族如何影响这些距离，以及按距离或不确定度选样时会遗漏谁、混入谁。请把选择造成的星族差异写进摘要和结论。避免按计算版本或实验先后组织全文。

## 1　摘要、样本和方法

保留低消光、共同观测 r < 23 的 293,399,980 个 PSF 点源，覆盖 23,720.20 平方度。其中 266,101,366 份有效距离 PDF，83,095,757 份使用合格的 3.4 μm 颜色。无支持者仍在母表中。Gaia DR3、SpecDis 和 SPDist 共同标定颜色条件下的绝对星等分布。视星等用于转换距模。简述把视星等加入训练时的参考选样依赖，主线保留经验颜色模型。物理通量后验用来解释星族效应，不替换目录 PDF。

[目录总数](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/docs/aj25/release/complete.json) · [分片、字段及选择函数](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/docs/aj25/release/README.md) · [距层积分和中位数计数](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/docs/aj25/release/distance_layers.csv) · [原图及数据对应关系](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/final_catalogue_20261208/source_correspondence.csv)

## 2　场星验证后、星团之前新增一张紧凑表

保留[原始分渠道验证](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/replay.csv)，另写一小节说明仅用公开字段可实施的选择。要求 TYPE=PSF、HAS_PDF、18 ≤ R_COMMON < 20、(d84−d16)/(2d50) ≤ 0.20。R_COMMON 为共同系统观测星等。这个星等档有 60,542,266 个点源，其中 59,660,064 个有 PDF，42,026,834 个通过选择，占有 PDF 者的 70.44%。人数来自全部 1,730 片 FITS。不要以此替换全文母样本，也不要称为四千多万颗已验证的高精度恒星。

使用已有的 85,693 个唯一参考对象，完整空间块分为 42 个开发块、43 个保留块。规则预先登记，锁定后仅复核一次。既有评价样本有历史使用，不能称为全新盲测。同源跨渠道同组。保留设计权重，区间由 384 次空间块重抽得到。表中人数为原始筛后数量，保留率、偏差、散布和尾率均为加权结果。相对偏差为 d50/dref−1 的中位数，稳健散布为 1.4826 倍加权中位绝对偏差。后三列为绝对距模误差超过 1 mag 的百分比。两个对照在各渠道和星等档内匹配加权保留率。

|参考|N|保留 %|中位偏差及 95% 区间，%|散布 %|宽度筛选|最亮|三带最低信噪比最高|
|---|---:|---:|---|---:|---:|---:|---:|
|Gaia|2,653|76.1|+4.29 [2.85,6.04]|12.96|2.41|2.23|3.15|
|SpecDis|6,358|74.8|+0.23 [−0.79,1.27]|10.98|1.51|3.16|4.08|
|SPDist|5,030|69.5|+4.09 [3.03,5.38]|11.72|1.42|4.58|5.77|

相对亮度对照，两光谱渠道的严重误差率分别降低 1.65 和 3.16 个百分点。Gaia 的两项差异区间均含零。强推荐要求稳健散布 ≤15%、绝对偏差 ≤5%、严重尾率 ≤5%，且各适用渠道 95% 区间支持、无严重星族失效。点估计过线，但 SPDist 与 Gaia 偏差区间跨过 5%。仅限与验证人口相近、矮星主导的统计应用。区分几何参考与共享上游信息的光谱距离一致性，不能合并三个分母。散布包含参考误差，不能当作逐星误差。区分参考中心覆盖与卷积参考误差后的覆盖。

[预设协议](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/docs/aj25/protocol.md) · [锁定划分](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/lock.json) · [精确人数](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/exact.csv) · [分层结果及区间](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/review.csv) · [配对差值](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/paired.csv) · [视差检验](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/parallax.csv) · [可运行选样代码](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/docs/aj25/release/read_sweep.py)

## 3　讨论中写清代价与适用范围

- 在 SpecDis、SPDist 中分别移除 71%、80% 的严重偏离，同时损失 23%、28% 的非严重偏离对象。保留约 80%、78% 的普通矮星，但只有 37%、30% 的贫金属矮星。筛后巨星各有 53/90、91/101 严重偏离。窄 PDF 仍可能集中在错误光度分支。
- 在有筛后光谱参照的保留天区块内，候选仅占概率抽样估计总权重的约 5.56%。该比例衡量这次保留块的天区重叠。不要将其写成可靠源占比或验证完备性。[覆盖表](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/coverage.csv) · [观测条件分布](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/distributions.csv)
- 20–21 等没有满足预设标准的开发规则。沿用相同宽度，光谱散布仍为 25.7% 和 22.0%。21–23 等占有效 PDF 的 48.95%，21–22 等筛后保留区仅 2、1、1 个参考，22–23 等为零。HSC 和 CLAUDS 只约束测光和源类型。分开报告可用形态分母与紧致源模板分母。[深场统计](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/deep.csv)
- 星团保留为正文外部共距检验，GD-1 留在附录。跨星等仅施加宽度条件时，四团 20–21 等下主序保留 1.43%–29.98%，距离仍偏远。GD-1 已知成员中有 33/262 通过，32/33 的中位距离在 5–10 kpc，但仅 10/33 在轨迹距离 ±10% 内。不能据此声称可盲搜子结构。[星团](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/clusters.csv) · [GD-1](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/gd1.csv)

## 4　替换四图并重写图注

请使用下列 PDF，按 v4 正文内容和原 TeX 标签匹配，原 A_Fig04_colour_clusters 实际为正文图 3，保留。其余图见[原图目录](https://github.com/xiaoyunao/photdis/tree/1e271969ed1bcdd00a23bed7f4b7417806cb128a/figures/final_catalogue_20261208)。新图的公开目录提供 PDF 和 PNG。[四图](https://github.com/xiaoyunao/photdis/tree/1e271969ed1bcdd00a23bed7f4b7417806cb128a/figures/aj25) · [绘图代码](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/scripts/aj25/plots.py)

1. [图 4](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/figures/aj25/Fig04.pdf) 同星配对比较距模偏差、严重尾率和整份 PDF 的对数评分差。正评分差支持物理模型。物理模型改善部分贫金属矮星和老年星团下主序，但 5–10 kpc 巨星尾率由约 76% 升至 93%。中位数改善与评分改善要分别判断。[配对统计](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/final_catalogue_20261208/manuscript_physical_pairs.csv)
2. [图 5](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/figures/aj25/Fig05.pdf) 固定通量似然，1,024 个概率抽样对象，有效量约 104。跨三种情景，距模中位数变化绝对值达到 0.5 mag 或 5 kpc 以远概率变化绝对值达到 0.20，联合加权比例 43.3% [33.9%,54.3%]。不可直接相加。放宽年龄和丰度时主导重力分支改变仅 0.81%。两个例子展示分支内部重分配和分支交换。敏感性不能解释为准确度增益。[联合事件](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/final_catalogue_20261208/prior_overall_and_faint.csv) · [分支变化](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/final_catalogue_20261208/prior_branch_changes.csv) · [边际事件](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/marginals.csv) · [实例](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/final_catalogue_20261208/prior_examples.csv)
3. [图 6](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/figures/aj25/Fig06.pdf) 横轴参考层，纵轴指派层。SpecDis 各列含无支持行且和为一。近端普通和贫金属矮星向 5–10 kpc 迁移为 0.55%、4.62%，5–10 kpc 巨星向 2 kpc 内迁移为 36.44%。下方为反向条件组成。全历史参考下两光谱渠道的贫金属与普通矮星向外迁移比为 8.39、5.93。限制参考中位距离小于 2 kpc 并在共同星等、颜色格匹配后降至 1.79 [0.93,3.38]、2.22 [1.39,3.56]。共同覆盖有限，亮档宽度子样本的保留块无合格匹配格。不要作金属丰度因果解释或换算全天污染率。[条件迁移](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/final_catalogue_20261208/distance_selection_response.csv) · [同块重抽和匹配](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/migration.csv)
4. [图 A1](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/figures/aj25/FigA1.pdf) 银心居中、银经向左，Mollweide 等面积投影。按 ICRS NESTED NSIDE=64 掩码有效面积归一。母样本独立色标，三层为每平方度的 PDF 积分质量。对数显示范围分别为 4,200–100,000 和 400–23,000，范围外饱和。零估计面积像素中 222 个点源只在地图省略。没有平滑或扣背景。[天空图核算](https://github.com/xiaoyunao/photdis/blob/1e271969ed1bcdd00a23bed7f4b7417806cb128a/manifests/aj25/sky.csv)

## 5　合稿后检查

请核对摘要、主表、图注、结论和附录中每个数字的分母及适用范围。以原目录和外部验证为主，选样体现实际用途，物理模型解释光度简并。保留负结果，删除内部代码代号和流程叙述。不要把已公开的代码、图和统计表说成已发布完整星表。全量 FITS、NPZ 的长期托管及 DOI 待确认。请将仍需作者决定的事项单列，除非发现足以改变核心结论的具体错误，否则不再追加计算。
