# 论文科学图

所示计数、位置与 photometric distances 均从统一样本 S 派生。图件沿用 [v3.8 共同样式锁](../../configs/v3_10_figure_style.json)。v3.8 原始 F02/F03 采用相同模板重绘并逐像素核对。复现入口是 NERSC 分配资源内的 `scripts/run_unified_sample.sh figures`。[像素回归](../../manifests/unified_sample_20261127/style_regression/complete.json)

| 图 | 证据和读法 | 文件 |
| --- | --- | --- |
| F01 全天样本及距离层 | 掩码观测面积上的真实源和概率加权密度。所有层共用 S 和同一个掩码几何分母。 | [PDF](../../figures/unified_sample_20261127/F01_unified_sky.pdf) · [PNG](../../figures/unified_sample_20261127/F01_unified_sky.png) · [数组](../../figures/unified_sample_20261127/F01_unified_sky.npz) |
| F02 南北同星接缝 | 留出块的共同通带残差和同模型南北距离模数差。绿色带是 0.05 mag 工作目标。 | [PDF](../../figures/unified_sample_20261127/F02_native_seam.pdf) · [PNG](../../figures/unified_sample_20261127/F02_native_seam.png) · [底表](../../figures/unified_sample_20261127/F02_native_seam.csv) |
| F03 独立参考距离 | Gaia、SpecDis 和 SPDist 的同星距离及残差。各参考采用各自有效分母，三方法的共同支持指标另见距离统计表。底表保留超出绘图区间的计数。 | [PDF](../../figures/unified_sample_20261127/F03_same_star_distances.pdf) · [PNG](../../figures/unified_sample_20261127/F03_same_star_distances.png) · [数组](../../figures/unified_sample_20261127/F03_same_star_distances.npz) |
| F04 星等与概率校准 | 上排以中位相对残差和相邻的 NMAD 带表示误差。下排按星等给出有符号视差或参考中心的概率积分变换，极小样本在对应横坐标标出。 | [PDF](../../figures/unified_sample_20261127/F04_error_and_pdf_calibration.pdf) · [PNG](../../figures/unified_sample_20261127/F04_error_and_pdf_calibration.png) · [底表](../../figures/unified_sample_20261127/F04_error_and_pdf_calibration.csv) |
| F05 绝对星等训练覆盖与共距序列 | 北／南覆盖使用实际所选训练名册。共距序列显示各团测距误差，尺度不确定度在各团成员间共用。 | [PDF](../../figures/unified_sample_20261127/F05_cluster_sequences.pdf) · [PNG](../../figures/unified_sample_20261127/F05_cluster_sequences.png) · [底表](../../figures/unified_sample_20261127/F05_cluster_sequences.csv) |
| F06 光度函数与人口迁移 | 矩阵对参考测量误差与预测 PDF 积分。每列使用同一参考距离层为分母，保留无 PDF 质量。图面 (N) 为实际参考行数。 | [PDF](../../figures/unified_sample_20261127/F06_population_response.pdf) · [PNG](../../figures/unified_sample_20261127/F06_population_response.png) · [底表](../../figures/unified_sample_20261127/F06_population_response.csv) |
| F07 深场 | 两个 CLAUDS×HSC 场给出恒星样本测光残差、深形态标签在可用交集中的份额及独立测光模型间的条件距离一致性。 | [PDF](../../figures/unified_sample_20261127/F07_deep_field_comparison.pdf) · [PNG](../../figures/unified_sample_20261127/F07_deep_field_comparison.png) · [底表](../../figures/unified_sample_20261127/F07_deep_field_comparison.csv) |
| F08 GD-1 | 同一 S 的现有已知成员，距离中位数及分别积分到 5–10 kpc、独立成员曲线附近的概率质量。紧凑表提供连续流经度。 | [PDF](../../figures/unified_sample_20261127/F08_gd1_distance_layer.pdf) · [PNG](../../figures/unified_sample_20261127/F08_gd1_distance_layer.png) · [底表](../../figures/unified_sample_20261127/F08_gd1_distance_layer.csv) |
