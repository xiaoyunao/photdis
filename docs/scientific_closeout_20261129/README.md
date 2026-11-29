# Photdis 冻结目录后的科学收尾

本轮从提交 `270f69dd` 和 [Pro 最新审查](chatgpt-conversation://6b0844ab-9080-83ea-b56f-205670644c37) 出发，执行 [11 月 29 日任务稿](author_scope.txt)。论文图使用唯一 S、同一北转南通带与冻结 QRF。原始目录的 293,399,980 个 PSF 点源、271,296,776 个完整 PDF 和 22,103,204 个无支持状态均作为输入。主稿写作由 GPT Pro 处理。[目录交付](../unified_sample_20261127/README.md)

- [中文科学判断](assessment.md)
- [七组正文图、两组附录图、英文图注及新旧对应](figures.md)
- [交给 GPT Pro 的逐节证据](evidence_for_pro.md)

| 工作包 | 证据 |
| --- | --- |
| A 加权误差和公开基准 | [参考结果和输入回执](../../manifests/scientific_closeout_20261129/references/complete.json) · [历史精度口径的实际新 S 交集](../../manifests/scientific_closeout_20261129/legacy/historical_benchmark_intersection.csv) |
| B 深场、共距、极端尾和南北接缝 | [深场回执](../../manifests/scientific_closeout_20261129/deep/complete.json) · [系统回执](../../manifests/scientific_closeout_20261129/systems/complete.json) · [接缝与尾部回执](../../manifests/scientific_closeout_20261129/seam/complete.json) |
| C 人口与距离层 | [正反向、四定义及区间](../../manifests/scientific_closeout_20261129/population/complete.json) |
| D 图件 | [取样核验](../../manifests/scientific_closeout_20261129/coverage/complete.json) · [图件源数据和哈希](../../figures/scientific_closeout_20261129/complete.json) · [验收与作业回执](../../manifests/scientific_closeout_20261129/verification.json) |

NERSC 工作目录为 `/pscratch/sd/y/yunao/photdis_pipeline/data/scientific_closeout_20261129/`，逐源数据使用各阶段独立输出目录。由已分配的 CPU 执行 `bash scripts/run_photdis_closeout.sh <stage>`。阶段为 `references`、`legacy`、`population`、`deep`、`systems`、`seam`、`coverage` 和 `figures`。图件阶段读取有实际内容及哈希绑定的结果，并用同一个入口生成所有论文图。分析取样、块区间和固定检验参数见登记。[冻结参数](../../configs/scientific_closeout_20261129.json)
