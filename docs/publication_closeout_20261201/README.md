# 统一目录的投稿前复核

## HUGS 远距系统

HUGS 配表的成员概率为 0–100，准入为严格大于 90、且不超过 100。Vasiliev–Baumgardt 成员表保留 0–1 概率和 0.9 门槛。重新执行了原来的运动传播、0.30″ 唯一匹配和 1″ 邻源混叠规则。原始文件和统一目录的输入哈希见[选择回执](../../manifests/publication_closeout_20261201/hugs/anchor_selection.json)。[HUGS 原始目录](https://archive.stsci.edu/prepds/hugs/)

| 系统 | 唯一 S 匹配 | 有 PDF | (rge21) PDF | (rge21) 无混叠 PDF | (rge21) 独立 PDF |
| --- | ---: | ---: | ---: | ---: | ---: |
| NGC 5466 | 955 | 952 | 13 | 11 | 0 |
| NGC 5053 | 826 | 826 | 14 | 14 | 0 |
| NGC 5024 | 891 | 888 | 2 | 1 | 0 |

重新唯一匹配保留 2,672 源，旧配表有 51 源因概率门槛退出。原 29 个暗端对象全部留在同一身份和角色。它们在 (21.005le rle21.413)，其中 13 个开发区、16 个训练区，暗端实际拟合交集为零。NGC 5053 全星等唯一交集有 2 个实际拟合对象。三个系统均未达到 50 个独立暗端 PDF 和单个半星等箱至少 20 个的门槛。[逐箱覆盖](../../manifests/publication_closeout_20261201/hugs/anchor_coverage.csv) · [F606W 母表](../../manifests/publication_closeout_20261201/hugs/anchor_f606w_coverage.csv) · [29 源复核](../../manifests/publication_closeout_20261201/hugs/anchor_original_faint29.csv) · [身份差分](../../manifests/publication_closeout_20261201/hugs/anchor_match_changes.csv)

## HSC 固定尺度平移

按 64 位 Legacy 源键连接已冻结的 HSC 混合模型、Photdis 同星预测与原带符号视差留出表。主评分使用混合 PDF 与视差测量误差卷积。校准所用的 Student-t 视差矩损失是独立的统计量。

| 深场与共同观测 r | 带符号 Gaia 留出数 | 块数 | 固定平移的配对分数增益，nat/源 |
| --- | ---: | ---: | --- |
| ELAIS-N1，全部 | 1,029 | 32 | +0.05221，[+0.03360, +0.06975] |
| ELAIS-N1，20–21 | 392 | 31 | +0.02138，[+0.01113, +0.03098] |
| E-COSMOS，全部 | 826 | 37 | +0.01431，[−0.00842, +0.03567] |
| E-COSMOS，20–21 | 234 | 35 | −0.00103，[−0.01792, +0.01857] |

ELAIS-N1 的 20–21 等交集通过原条件，删去任一块的增益为 +0.01895 至 +0.02326 nat/源。两场在 21–22 和 22–23 各箱的带符号视差留出数均为零，未触发整场视差零点敏感性复算。22–23 等仍有 764 和 906 个 Photdis–HSC PDF 对，支持条件模型之间的比较。作者稿的 HSC 科学图可保留既有同星分布，并在尺度面板或配套表标出各星等箱的带符号视差覆盖。[分箱](../../manifests/publication_closeout_20261201/hsc/hsc_magnitude_bins.csv) · [星表](../../manifests/publication_closeout_20261201/hsc/hsc_heldout_identities.csv) · [块表](../../manifests/publication_closeout_20261201/hsc/hsc_block_counts.csv)

冻结的 Photdis 22–23 等带符号视差模拟使用另一个 90 源交集，预测视差中位数为 4.657 mas，主要代表较近参考对象。该交集的模拟功效和本轮 HSC 模型的暗端覆盖应分别引用。[原 Photdis 视差功效表](../../manifests/scientific_closeout_20261129/references/faint_parallax_power.csv)

## 读取与发布准备

[统一目录读者入口](../../publication_closeout_unified/README.md)含实际样例、字段说明、文件索引路径和有来源的验证口径。NERSC 作业 62363487 执行 HUGS 和 HSC。作业 62363591 执行目录文件盘点和读回复核。
