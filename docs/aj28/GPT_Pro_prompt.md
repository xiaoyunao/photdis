# Photdis AJ v11 · 暗端距离验证

请结合手头的 AJ v11 作者稿，先阅读[完整科学交接](https://github.com/xiaoyunao/photdis/blob/47c4b0065711c6075c257c94f1d3207596acd2e4/docs/aj28/GPT_handoff.md)和[方法及数据来源](https://github.com/xiaoyunao/photdis/blob/47c4b0065711c6075c257c94f1d3207596acd2e4/docs/aj28/README.md)，实际查看 [Figure 8 三栏预览](https://github.com/xiaoyunao/photdis/blob/47c4b0065711c6075c257c94f1d3207596acd2e4/docs/aj28/Figure8_preview.pdf)（[PNG](https://github.com/xiaoyunao/photdis/blob/47c4b0065711c6075c257c94f1d3207596acd2e4/docs/aj28/Figure8_preview.png)），再判断本轮新增证据对稿件的影响。

请重点回答一个问题。此次检验能否扩展普通暗场星的距离验证范围，还是主要揭示高光度变星候选的距离偏差？

原图的 West 9,119 个和去重后 LaTE-MoVeRS 949 个对象已逐格复现。后者在观测 22 ≤ r < 23 只有 13 个，全部 949 个的发表距离均小于 0.312 kpc。另在 40 个定向选择的南天分片新增 696 个有有效 Photdis 距离的 DES Y6 RRab 候选。按 DR11 观测 r 分档，22–23 有 114 个双向唯一匹配，排除 22 个标定区对象后，92 个中有 79 个获得有效 PDF，分布在 30 个天区块。最暗 r = 22.877，按发表距模换算的距离为 179.47–302.00 kpc。没有新增覆盖这个星等档几 kpc 处的普通场星。

这 79 个候选的 Δμ = 5 log₁₀(d50/dref) 中位数为 −3.273 mag，384 次天区块重抽的 95% 区间为 [−3.564, −3.099] mag。距离比中位数 0.221，75/79 的 |Δμ| > 1 mag。7.30% 是围绕强烈负偏差的稳健相对散布。请区分选区内的统计区间和分类、模板金属丰度、光变相位、共享成像与消光带来的系统不确定性。候选身份和发表距离未经逐源独立确认。21–22 的 192 个对象中 127 个有关联系统标记，集中在两个天区块，请同时检查其余 65 个。四团 HUGS 未新增 r ≥ 21 匹配。Sun 和 Rubin 两项均未取得开放逐星距离表，交集未知。

请先给出采用、移入附录或省略 RRab 比较的理由。我的倾向是保留 Figure 8 的近邻红矮星比较，单独讨论 RRab。固定网格的横轴会截去最暗档 31 个对象，另有 20 个较亮对象的距模残差低于 −5 mag。三栏预览已扩展显示范围，各栏轴限不同。请避免把不同星族合报为一个精度，也不要把定向选区推广到全目录。

请根据判断给出可以直接用于作者稿的英文修改，包括外部验证、图注、讨论与结论。仅在确实影响核心结论时调整摘要。保留已冻结的经验颜色测距方法与全量目录。论文请按科学问题组织，省略开发版本、作业流程和内部代号。

核查底表请用[原图复核](https://github.com/xiaoyunao/photdis/blob/47c4b0065711c6075c257c94f1d3207596acd2e4/manifests/aj28/regression.csv)、[匹配与排除](https://github.com/xiaoyunao/photdis/blob/47c4b0065711c6075c257c94f1d3207596acd2e4/manifests/aj28/flow.csv)、[分层覆盖](https://github.com/xiaoyunao/photdis/blob/47c4b0065711c6075c257c94f1d3207596acd2e4/manifests/aj28/cells.csv)、[统计与置信区间](https://github.com/xiaoyunao/photdis/blob/47c4b0065711c6075c257c94f1d3207596acd2e4/manifests/aj28/metrics.csv)、[图框越界](https://github.com/xiaoyunao/photdis/blob/47c4b0065711c6075c257c94f1d3207596acd2e4/manifests/aj28/grid_qa.csv)、[原星团成员](https://github.com/xiaoyunao/photdis/blob/47c4b0065711c6075c257c94f1d3207596acd2e4/manifests/aj28/heldout.csv)及 [HUGS 匹配](https://github.com/xiaoyunao/photdis/blob/47c4b0065711c6075c257c94f1d3207596acd2e4/manifests/aj28/hugs_flow.csv)。外部参照见 [Stringer 等 2021](https://doi.org/10.3847/1538-4357/abe873)和[公开表](https://doi.org/10.26093/cds/vizier.19110109)。
