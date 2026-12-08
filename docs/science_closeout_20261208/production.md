# 冻结经验模型的全量更新计划

本轮完成小批回放。下列命令留待批准的全量更新时在 Perlmutter 执行。

## 输入、组织和回放

读取 `unified_sample_20261127/sample/partitions.json` 登记的 1,730 个非空 sweep，合计 293,399,980 行，最大 sweep 为 1,780,463 行。位置、质量、消光、共同 r 及原始测光继续来自冻结样本。W1 资格来自源对应的原生 sweep 行，先用两种身份与掩码对齐。模型、南北变换和 128 次误差传播保持固定。后续每个输入 sweep 在新目录生成一个同名 NPZ 和 JSON 回执。大分片每 122,880 行预测一次并在单个分片内使用临时磁盘数组，限制同时驻留内存。同一源保持独立的固定随机身份。

| 输出字段 | 含义 |
| --- | --- |
| `ls_id`, `TYPE` | 含全部冻结母样本行的唯一 Legacy 标识和 PSF 类型，顺序与该 sweep 的原样本一致 |
| `route` | 每源状态，0 为仅光学缺支持，1 为仅光学 PDF，2 为红外合格但缺支持，3 为含 3.4 μm 的颜色 PDF |
| `row` | 有 PDF 源在本 sweep 全体行中的零基索引 |
| `mu` | 5 个距模分位数，依次为 2.5%、16%、50%、84%、97.5%，单位 mag |
| `mu_left`, `mu_step`, `mass` | 有支持行的最左距模边界、共同格距和按格归一的概率质量，宽度对齐时尾部填零 |
| 分片 JSON | 输入和输出 SHA-256、源身份摘要、四个状态的行数及距离层 PDF 质量。目录完成时生成汇总标记 |

基准回放在 256 个冻结参考对象上复核身份、通道、分位数及完整 PDF，再通过三个完整小 sweep 的生产入口处理 47,898 源。输出状态 0/1/2/3 分别有 3,129／29,646／1,114／14,009 行。三分片样本输入 9.31 MB，输出 69.38 MB，生产段采用 22 个预测 worker。整次回放（含 256 源检查和加载模型）墙钟 119.4 秒，最大单进程 RSS 约 2.54 GiB。Linux 计数器读盘实际只记录 4.21 MB，源表和部分原生 FITS 已受节点页缓存影响。读盘数用于描述此次暖缓存。内存容量随分片、批尺寸及进程布局变化，按核分配保留装载和序列化余量。[三分片基准](../../manifests/science_closeout_20261208/production_benchmark.json) · [磁盘分块回放](../../manifests/science_closeout_20261208/streaming_check.json)

| 指标 | 每百万源的实测量或换算 | 全量规模估计 |
| --- | ---: | ---: |
| 工作进程 CPU 时间 | 8.78 CPU 小时 | 约 2,577 实用 CPU 核时 |
| 24 逻辑核配额、22 worker 的墙钟 | 35.7 分钟 | 串行 175 小时。四路并行理想 44 小时，另加排队和负载差 |
| 分配资源 | 14.28 逻辑核时 | 约 4,190 分配核时 |
| 已登记输入 NPZ／暖缓存直接读盘 | 194／88 MB | 57／26 GB，完整原生 FITS 的冷缓存和索引访问另外计入 |
| 完整 PDF 与状态输出 | 1.45 GB | 约 425 GB，预留至少 0.6 TB 可写空间及配额 |

最大数组批按 64 路交错分配实际含约 672 万源，按最慢小分片速率估计 4.61 小时，初始限时 06:00:00，只启动四路。最终单独检查 1,730 个文件的 SHA、唯一分片、质量和人数闭合，并合计八个距离层。读入文件的审计仍使用 compute 资源。估计成本涵盖经验模型。1,024 源物理积分保存在本轮目录。

## 计划命令

~~~bash
sshproxy -u yunao
ssh yunao@perlmutter.nersc.gov
~~~

登录后从已同步的代码目录提交。

~~~bash
cd /pscratch/sd/y/yunao/photdis_closeout_dec8_code
catalogue=/pscratch/sd/y/yunao/photdis_pipeline/data/final_a_catalogue_20261208
test ! -e "$catalogue" || exit 1
mkdir -p "$catalogue/logs"

array_id=$(sbatch --parsable -A desi -C cpu -q shared -n 1 -c 24 --mem=40G \
  -t 06:00:00 --array=0-63%4 --job-name=photdis-final-a \
  --output="$catalogue/logs/array-%A_%a.log" production_batch.sh "$catalogue")
array_id=${array_id%%;*}
sbatch -A desi -C cpu -q shared -n 1 -c 4 --mem=12G -t 02:00:00 \
  --dependency="afterok:$array_id" --job-name=photdis-final-a-verify \
  --output="$catalogue/logs/verify-%j.log" production_batch.sh "$catalogue"
~~~

有个别数组任务失败时，用原 64 路索引重提对应任务。启动时验证先前完成分片的源和输出哈希，继续处理缺回执的分片。全部数组完成后用上面验证命令生成 `complete.json`。目录 PDF 精确总数取其 `pdfs`，八个距离层质量取 `layer_total`。

[NERSC 作业示例](https://docs.nersc.gov/jobs/examples/) · [NERSC 运行建议](https://docs.nersc.gov/jobs/best-practices/) · [所有科学小批回执](../../manifests/science_closeout_20261208/)
