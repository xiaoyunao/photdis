# 科学图与底表

## P1 · 同星的经验距离与通量物理后验

经验颜色与物理通量后验在三个场星群体以及四团 20–21 等下主序的同星比较。场星按唯一主距离参考，其中 Gaia 使用经过几何选择条件化的带符号视差，光谱渠道使用参考距模误差。浅灰行是四套独立共距成员表。每行括号为有效同星数。左上为距模残差加权中位数，右上为 |Δμ|>1 mag 比例，左下为物理减经验的逐源参考观测对数预测密度，右下为卷积参考观测后落在中央 68% 预测范围内的比例。区间来自同一空间块重抽。星团的中心和尾率区间传播一个全团共用的距离尺度扰动。全部作图统计均在相应轴范围内。

[PDF](../../figures/science_closeout_20261208/P1_physical_distance_validation.pdf) · [PNG](../../figures/science_closeout_20261208/P1_physical_distance_validation.png) · [逐群体、逐参考渠道底表](../../manifests/science_closeout_20261208/physical_paired.csv)

## P2 · 固定通量似然下的距离先验响应

左图颜色为概率样本加权的敏感对象比例，格内数字为未加权源数。敏感阈值为任一指定情景使中位距模变化至少 0.5 mag 或 ≥5 kpc 的概率变化至少 0.20。灰格为空或未达有效样本数 20、至少三个天空块的要求。21–23 等横条合并所有颜色，描述这一星等段总体比例。右侧两例在 g−r=0.8 的两侧各取低重力分支概率变化最大的敏感源。同源的四条曲线共享通量似然。两例均未出现在冻结外部距离参考名册中。机制示例用于显示分支移动，PDF 水平范围至少包含每条曲线 0.1% 至 99.9% 的质量。

[PDF](../../figures/science_closeout_20261208/P2_distance_prior_sensitivity.pdf) · [PNG](../../figures/science_closeout_20261208/P2_distance_prior_sensitivity.png) · [概率对象、权重与分支](../../manifests/science_closeout_20261208/prior_source_response.csv.gz) · [分箱及样本量](../../manifests/science_closeout_20261208/prior_strata.csv) · [右侧 PDF](../../manifests/science_closeout_20261208/prior_examples.npz)

## 更新后的经验距离选样图

左侧四个面板是 SpecDis 经验参考权重下的正向迁移，横轴对参考误差积分，纵轴使用最终经验预测的距离概率。每个有数据的横轴距离层在九种结局上归一，其中顶行计入缺失 PDF。右侧计算所有被指派至 5–10 kpc 的质量中，参考也处于该层的份额。符号区分两个光谱参考，三行对应三个总体权重。区间传播空间块及渠道共同距离零点。两侧的分母由观测及参考框定义。

[PDF](../../figures/science_closeout_20261208/Final_A_distance_selection.pdf) · [PNG](../../figures/science_closeout_20261208/Final_A_distance_selection.png) · [迁移矩阵](../../manifests/science_closeout_20261208/distance_selection_matrices.npz) · [分母、概率与区间](../../manifests/science_closeout_20261208/distance_selection_response.csv)

原作者版式的场星和星团检验继续使用已经按冻结经验模型生成的 [图 2](../../figures/three_results_20261203/A_Fig02_colour_distances.pdf) 与 [图 4](../../figures/three_results_20261203/A_Fig04_colour_clusters.pdf)。这两个图的展示裁剪及越界数保存在[原绘图回执](../../manifests/three_results_20261203/figure_ranges.json)中。
