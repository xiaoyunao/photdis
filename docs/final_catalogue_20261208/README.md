# Photdis 最终经验目录与论文图包

最终距离 PDF 使用 Gaia、SpecDis、SPDist 混合参考的经验颜色—光度关系。合格的原生 3.4 μm 测光加入红外颜色。薄盘、厚盘和银晕人口的通量模型承担先验与光度简并分析。星团检验外部共同距离尺度，GD-1 附录记录已知成员在固定距离窗口的结果。[科学验证和结果](https://github.com/xiaoyunao/photdis/blob/884cf0b0e9a163d17ba5f3555eb2373599267209/docs/science_closeout_20261208/README.md)

## 最终全量数字

| 指标 | 验收值 |
| --- | ---: |
| 冻结 sweep | 1,730 |
| DR11 PSF 点源 | 293,399,980 |
| 有有效距离 PDF | 266,101,366（90.6958%） |
| 无有效距离 PDF | 27,298,614 |
| 光学颜色模型生成的 PDF | 183,005,609 |
| 原生 3.4 μm 测光合格 | 89,527,735 |
| 使用 3.4 μm 颜色生成的 PDF | 83,095,757 |
| 3.4 μm 测光合格而模型无支持 | 6,431,978 |
| 低消光掩码面积 | 23,720.20 deg² |

全量支持率与此前概率样本标准化估计 90.46% 相差 0.24 个百分点，位于原估计的 95% 区间 89.54%–91.57% 内。摘要及目录说明使用全量精确数字。[精确人数](../../manifests/final_catalogue_20261208/catalogue_facts.json) · [八个距离层](../../manifests/final_catalogue_20261208/distance_layers.csv) · [南北和星等分层](../../manifests/final_catalogue_20261208/magnitude_counts.csv) · [概率样本对照](../../manifests/final_catalogue_20261208/coverage_estimate_crosscheck.json)

## NERSC 数据入口

工作路径为 `/pscratch/sd/y/yunao/photdis_pipeline/data/final_a_catalogue_20261208/`。

| 路径 | 内容 |
| --- | --- |
| `pdf/*.npz` | 每个原 sweep 的身份、路由及完整条件距离 PDF |
| `fits/*.fits` | 每个 sweep 的完整 PSF 母表摘要，含位置、测光、路由、距离和概率 |
| `reports/partition_index.csv` | 每片原身份摘要、FITS 和 NPZ 路径、SHA-256、来源、路由人数及 I/O |
| `reports/complete.json` | 完成审计后的精确人数、距离层及模型绑定 |
| `reports/field_dictionary.json` | 下载和分析用的字典、单位、缺失定义 |
| `paper_package/READY.json` | 正式图表包的文件摘要及目录审计绑定 |
| `paper_package/tables/` | 精确数字、LaTeX 小表、逐图来源和现有科学验证表 |
| `paper_package/figures/` | 正文及附录保留图的 PDF、300 dpi PNG、绘图输入 |

图表包和目录已通过验收。全部 64 个推断任务、全量 SHA 审计和图包作业均以 `COMPLETED 0:0` 结束。每个 sweep 的 FITS 和 PDF 共占约 539.4 GB。[全量审计](../../manifests/final_catalogue_20261208/complete.json) · [分片索引](../../manifests/final_catalogue_20261208/partition_index.csv) · [字段字典](../../manifests/final_catalogue_20261208/field_dictionary.json) · [运行回执](../../manifests/final_catalogue_20261208/slurm_terminal_status.psv)

## FITS 读取

一个文件对应一个冻结成像 sweep，FITS 和 NPZ 的相对路径写在 FITS 的 `PDFREL`。每行保留 Legacy ID、Gaia 匹配 ID（若有）、RA、DEC、Galactic `L,B`、GRZ 原生 flux/ivar/MW_TRANSMISSION 与共系消光改正星等、各带质量、SFD E(B−V)、原观测/共系观测 r、MASKBITS、原生 W1 通量和质量。目录模型不使用 Gaia ID 作为预测特征。它给测光误差实现提供可重复的源身份。

`HAS_PDF` 为有效 PDF 的独立逻辑列。路由 0、1 为光学模型的无支持和有支持状态，2、3 为红外合格模型的无支持和有支持状态。合格且模型有支持时 `W1_USED` 为真。`MULTIMODAL` 沿用冻结 PDF 判据，由最终保存的概率质量计算。无支持源的距离、距模分位数和层概率为 NaN，`PDF_ROW` 和 `HARD_LAYER` 为 −1。旧的 `REJECTED_FLUX_DRAWS` 诊断从此字段表撤去。

`DIST_KPC` 是 PDF 的距离中位数，`DIST_ERR_LO_KPC=d50−d16`、`DIST_ERR_HI_KPC=d84−d50`。这两个量描述中央 68% 区间的非对称宽度。`DIST_ERR_KPC=(d84−d16)/2` 是对应的对称摘要。另有 2.5%、16%、50%、84%、97.5% 的距模和距离分位数。`LAYER_PROB` 的顺序由 0、0.5、1、2、5、10、20、50、∞ kpc 定义，`HARD_LAYER` 使用中位距模对应距离层。积分 PDF 表和硬分层人数分别提供。

使用 [quickstart.py](quickstart.py) 从 FITS 的零基行号读取完整 PDF。

~~~bash
python quickstart.py "$catalogue/fits/north_sweep-290p045-295p050.fits" 100
~~~

## 图表交接

目录数字用审计后的精确结果。原 275,757 源概率样本继续用于形状、区间宽度及采样不确定性估计。图 2 沿用 15,000 固定场样本，外部距离统计表使用 85,693 参考框。星团图继续使用其外部团距计算 CMD 纵坐标。正文新排版和稿件编译由作者侧完成。[GPT Pro 改稿交接](GPT_Pro_handoff.md) · [图注与定义](captions.md) · [冻结目录科学基础](https://github.com/xiaoyunao/photdis/blob/884cf0b0e9a163d17ba5f3555eb2373599267209/docs/science_closeout_20261208/paper_updates.md)


| 图件 | 正式 PDF | 绘图输入 |
| --- | --- | --- |
| 观测域、支持及参考覆盖 | [PDF](../../figures/final_catalogue_20261208/Fig01_information_domain.pdf) | [Fig01_information_domain.npz](../../manifests/final_catalogue_20261208/Fig01_information_domain.npz) |
| 场星距离验证 | [PDF](../../figures/final_catalogue_20261208/A_Fig02_colour_distances.pdf) | [field_figure_inputs.npz](../../manifests/final_catalogue_20261208/field_figure_inputs.npz) |
| 星团外部共距验证 | [PDF](../../figures/final_catalogue_20261208/A_Fig04_colour_clusters.pdf) | [cluster_figure_inputs.npz](../../manifests/final_catalogue_20261208/cluster_figure_inputs.npz) |
| 条件距离迁移 | [PDF](../../figures/final_catalogue_20261208/Final_A_distance_selection.pdf) | [distance_selection_matrices.npz](../../manifests/final_catalogue_20261208/distance_selection_matrices.npz) |
| 物理后验同星验证 | [PDF](../../figures/final_catalogue_20261208/P1_physical_distance_validation.pdf) | [physical_paired.csv](../../manifests/final_catalogue_20261208/physical_paired.csv) |
| 物理先验敏感性 | [PDF](../../figures/final_catalogue_20261208/P2_distance_prior_sensitivity.pdf) | [prior_source_response.csv.gz](../../manifests/final_catalogue_20261208/prior_source_response.csv.gz) |
| HSC 与 CLAUDS 深场 | [PDF](../../figures/final_catalogue_20261208/HSC_independent_photometry.pdf) | [HSC_independent_photometry.npz](../../manifests/final_catalogue_20261208/HSC_independent_photometry.npz) |
| 附录全天距离层 | [PDF](../../figures/final_catalogue_20261208/FigA1_sky_footprint.pdf) | [FigA1_sky_footprint.npz](../../manifests/final_catalogue_20261208/FigA1_sky_footprint.npz) |
| 附录南北测光接缝 | [PDF](../../figures/final_catalogue_20261208/FigA2_photometric_seam.pdf) | [FigA2_photometric_seam.npz](../../manifests/final_catalogue_20261208/FigA2_photometric_seam.npz) |

[外部准确度表](../../manifests/final_catalogue_20261208/manuscript_external_accuracy.csv) · [GD-1 附录表](../../manifests/final_catalogue_20261208/manuscript_gd1.csv) · [HSC 留出光度表](../../manifests/final_catalogue_20261208/manuscript_hsc_holdout.csv) · [数值 LaTeX 表](../../manifests/final_catalogue_20261208/catalogue_numbers.tex) · [来源对应表](../../manifests/final_catalogue_20261208/source_correspondence.csv) · [图包验收回执](../../manifests/final_catalogue_20261208/package_READY.json)

## 已完成的物理机制与外部图件

宽年龄和初始金属丰度情景下，低重力分支概率变化至少 0.20 的加权比例为 **1.12%**。任意重力分支达到这一阈值为 **1.22%**，主导重力分支更换为 **0.81%**。作为同一分支内的例子，LS_ID 12105725374373772 的高重力分支概率从 **99.99% 降到 99.45%**，该分支条件中位距模从 **13.105 降到 12.221 mag**。保留的蓝色红外源展示明显的分支交换，两例与固定外部距模名册无重叠。[更新 P2](../../figures/final_catalogue_20261208/P2_distance_prior_sensitivity.pdf) · [逐例底表](../../manifests/final_catalogue_20261208/prior_examples.csv) · [加权分支表](../../manifests/final_catalogue_20261208/prior_branch_changes.csv)

[HSC 独立测光图](../../figures/final_catalogue_20261208/HSC_independent_photometry.pdf) · [最终同星南北接缝图](../../figures/final_catalogue_20261208/FigA2_photometric_seam.pdf)
