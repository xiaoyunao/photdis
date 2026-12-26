AJ27_V9C_REVIEW_READY

# 给 GPT Pro 的 v9c 交接

请在作者现稿中处理文字和图片。**保留经验颜色距离与原发布规则，结束这一轮分析。** 只有能改变核心结论的具体错误才需要重新计算。

## 论文应改的三处

1. **Figure 2 换全评价样本。** 用 [field_all_grids.npz](../../manifests/aj27/field_all_grids.npz) 的 direct 与 residual，按 [轴定义](README.md) 绘制。三个渠道 18,417 / 37,126 / 38,783 对，来自 85 个评价区内 64,129 个唯一点源。用第一阶段权重，保留交叉渠道重复和越界统计。[Table 1 核验](../../manifests/aj27/field_qa.csv) 通过，Table 5 仍用原 15,000 个源中的配对。切勿用旧光学模型图或把三组称为独立样本。
2. **在可靠性讨论中区分点源身份、模型支持和距离宽度。** 18–20 等的有 PDF 样本，在 DESI 有可用类别且颜色可判的对象内，宽光学轨迹可排掉 50/134 个 QSO、7/91 个星系，也损失 27/6,014 颗星。再限定到窄距离分布 W 后，轨迹只排掉 1/12 个 QSO、0/21 个星系，却损失 12/3,838 颗星。后一个分母的恒星占比仅由 99.15% 到 99.17%。试验区 48,879 个 W 中有 44,946 个没有可采用的 DESI 分类，已分类者另有 62 个颜色不可判。目标分布偏向银河系恒星，比例不能推广到全目录。[分类与损失](stellar_content.md) · [分层表](../../manifests/aj27/grz_classes.csv) · [距离参考复核](../../manifests/aj27/grz_retention.csv)

   不推荐再加硬颜色切割。W 用于收窄经验距离分布，不提供恒星纯度保证。两处深场均无可判的 i 扩展源被排掉。发布标志与原式分别为 307 对 161、572 对 388，同一批源有 146、184 个单向分歧。请分别写明形态、五带紧致条件下模板偏好及缺测分母。ACS 只提供一小片有效形态，点状不排除 QSO。[深场底表](../../manifests/aj27/deep_labels.csv)
3. **增加受限的已发表距离比较，适合附录短表。** West 光谱 M 星到 r≈20.89，18–20 的 6,372 对，Photdis 相对偏差中位 −5.1%，稳健散布 15.4%。LaTE-MoVeRS 非重叠晚型高自行候选在 21–22 有 279 对，中位 +16.5%（块区间 +13.6% 至 +18.4%），散布 15.9%，22–23 仅 13 对。均为跨目录一致性，含外部测光距离误差和选择影响。不能写成普通暗星绝对精度。无需强加 Figure 8，原 HSC 测光差可留作输入检验。[外部距离证据](external_sources.md) · [统计量](../../manifests/aj27/external_metrics.csv) · [选样流量](../../manifests/aj27/external_flow.csv)

## 原始文献与论断范围

- [Jurić 等 2008 §§2.3.4–5](https://faculty.washington.edu/ivezic/Publications/tomographyI.pdf) 在 SDSS 恒星计数中利用颜色轨迹处理测光散布，再用 u 信息讨论类星体。单看两个光学颜色不能沿用该样本的类星体评估。
- [Speagle 等 2024 §§2.1、2.6、4](https://doi.org/10.3847/1538-4357/ad2b62) 将 PS1 点源与孔径测光差用于形态筛选，另有拟合质量和参数网格边界标志。它们检验的是不同问题。
- [Palaversa 等 2026 §§2.3–2.6](https://arxiv.org/abs/2512.24109) 在 Rubin DP1 区分成像形态、五维颜色一致性和主序示踪群，再估计距离。不可把其标准直接移植到 grz。
- [Suzuki 等 2026 §2.2、图 2 及 §2.3](https://doi.org/10.1093/pasj/psag149) 对 HSC 点源按亮度与 HST 分类核对，随后选取银晕转折星。点源识别率和特定示踪群的纯度不能互换。
- [IRSA ACS 定义](https://irsa.ipac.caltech.edu/data/COSMOS/gator_docs/cosmos_acs_colDescriptions.html) 规定 mu_class 的 1、2、3 分别为星系、点状及伪源。[Robin 等 2007 §2.1](https://arxiv.org/abs/astro-ph/0612349) 讨论 ACS 形态与亮端饱和。[Liu 等 2025 §2.1](https://escholarship.org/content/qt3x24f1sq/qt3x24f1sq.pdf) 用 COSMOS 的 HST 标签研究 LS 形态。这里没有重新训练分类器，也不借用其他巡天的纯度。

## 状态

- 已完成全评价网格、颜色支持复现、指定轨迹、43 区复核、两深场和两套外部距离对照。[复现与 QA](README.md) · [只读检查](../../scripts/aj27/verify.py)
- 有条件完成 DESI 单例光谱分类、ACS 内区及定向 sweep 的红矮星匹配。不能从缺失标签倒推全天污染率。深场旧关联的东移对照仅有原候选边。West 与 LaTE 的标定和人群不同。
- 未取得两深场通用逐星距离表或可索引 Augustus 小表。CFIS 旧子集不支持 21–23 等。保留普通暗端的验证边界。不新增模型、先验或其他实验。
