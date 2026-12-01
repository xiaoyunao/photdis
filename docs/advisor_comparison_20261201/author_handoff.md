# 给 GPT Pro 的 Photdis 科学交接

请用我附上的 Supervisor Draft v3 对照这轮证据。工作仍围绕统一低消光 DR11 (grz) PSF 样本、条件距离能力，以及距离误差如何改变光度族群进入距离层的比例。请根据本交接决定正文怎么使用实验证据和两幅候选图。作者负责论文、编号、图注和投稿安排。

[本轮科学结果](scientific_summary.md) · [固定协议和复现命令](README.md) · [现生产目录与字段字典](../../publication_closeout_unified/README.md)

## 请优先判断的四项科学问题

| 问题 | 这轮的证据 | 作者需要决定的写作取舍 |
| --- | --- | --- |
| 视星等作为预测条件 | CM 的固定留出全局增益 +0.0346 nat，在 20–21 等和四个共距系统上减少了名义偏差。四次训练扰动后固定复核增益回到约 −0.00006 至 +0.00360 nat，全部 95% 区间跨零。 | 建议以现生产 C 为主线，考虑将 G1 和四团序列的 0.19–0.25 mag 改善作为灵敏度结果。请判断文章是否应同时报告普通矮星评分轻微下降，以及名义改善对训练误差的依赖。 |
| 形式误差作为特征 | CME 相对 CM 的全局评分降低 −0.1280 nat，5–10 kpc 巨星的尾率升约 19 个百分点。应用联合通量蒙特卡罗继续传播实际测量误差。 | 请分别描述对应用观测误差的传播、训练观测扰动和形式误差特征的增量。多团 20–21 等仍留有 +0.39–0.83 mag 偏差，下一阶段如推进，可限定在有独立共距成员的生成模型上。 |
| WISE 的附加信息 | Q12 内 W1 相对纯光学增益 +0.0303 nat，再加 W2 相对 W1 为 −0.0126 nat。只合格 W1 的对象在开发区和固定留出评分方向不同，冻结路由在这一域用 C。Q12 代表覆盖 47.02%，20–21 等只有 27.18%。 | 请决定 G2 是作为正文候选或附录证据。W1 的推荐范围是 Q12 同星观测条件。K 巨星的概率分数虽升，尾率仍约 90%。星等与 W1 合并结果未同时满足暗端代价和共同增益。 |
| 固定空间先验 | 晕情景使 5–10 kpc 参考巨星的近指派从 36.49% 降至 5.09%，同时使参考 <2 kpc 对象进入 ≥5 kpc 的份额从 0.63% 升至 13.99%。盘和晕的全局评分均低于 C。 | 先验可用于说明错分如何随空间假设迁移。现有生产模型可继续作为主线。请决定是否把双向迁移的数表加入已有 LF 讨论。 |

[光学比较](../../manifests/advisor_comparison_20261201/fixed_review_fields/feature_comparison.csv) · [星团统计](../../manifests/advisor_comparison_20261201/fixed_review_clusters/cluster_comparison.csv) · [WISE 比较](../../manifests/advisor_comparison_20261201/fixed_review_fields/wise_comparison.csv) · [迁移](../../manifests/advisor_comparison_20261201/fixed_review_fields/migration.csv)

## 投稿前的小结果

- 远距 HUGS 成员概率应按百分数解读。修正后 NGC 5466、5053、5024 分别保留 955、826、891 个唯一 S 匹配。原 29 个 (rge21) 的 PDF 对象全部保留，独立无混叠、合资格的暗端 PDF 仍为零。请用实际覆盖描述三团的远距验证边界。按原定成员门槛，本轮无远距团序列图更新。[HUGS 逐箱、角色和身份变化](../publication_closeout_20261201/README.md)
- ELAIS-N1 的 20–21 等保留固定共同平移 +0.71 mag 的集体证据，392 源、31 块，配对分数 +0.02138 nat/源，95% 区间 [+0.01113,+0.03098]。E-COSMOS 同箱为 −0.00103 [−0.01792,+0.01857]，234 源、35 块。两场在两个 (rge21) 箱各有零个合资格带符号视差留出对象，22–23 等却有 764 和 906 个同星模型 PDF 对。请保留深场同星模型比较，并明确标出带符号视差的实际星等范围和覆盖。[HSC 同星分箱和留出名单](../publication_closeout_20261201/README.md)
- 正式结果使用 293,399,980 个统一 PSF、271,296,776 个距离 PDF。FITS 摘要按 1,730 个原生 sweep 组织，约 58.71 GB。完整 NPZ 和图层产品约 530.42 GB。34 源的实际读取示例含三种支持状态。目录处理意见可引用当前字段说明和验证域表，正式托管、数据许可证和永久标识仍由作者决定。[目录使用说明与验证表](../../publication_closeout_unified/README.md)

## 图件对应

用内容和文件名对照作者版本。GitHub 的 GD-1 图对应作者 Fig05，人口迁移对应作者 Fig06，HSC 对应作者 Fig07。原有科学图和附录 A1 的全天 Aitoff 均有冻结版本。本轮的新增图是候选证据，适合在确定论文论证密度后决定纳入正文、附录或作为交接图。


- [G1 星团序列和正确距离附近 PDF 质量](../../figures/advisor_comparison_20261201/G1_cluster_magnitude.pdf) · [绘图趋势](../../figures/advisor_comparison_20261201/G1_cluster_trends.csv) · [逐成员底表](../../figures/advisor_comparison_20261201/G1_cluster_members.csv.gz)
- [G2 Q12 比较与残差](../../figures/advisor_comparison_20261201/G2_WISE_distance_comparison.pdf) · [同星底表](../../figures/advisor_comparison_20261201/G2_WISE_common_sources.csv.gz)
