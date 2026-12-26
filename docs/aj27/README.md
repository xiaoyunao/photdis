# Photdis AJ v9c · 2026-12-26

[编辑交接](GPT_handoff.md) · [恒星分类](stellar_content.md) · [外部距离与资料核查](external_sources.md) · [冻结规则](protocol.md) · [程序](../../scripts/aj27) · [底表](../../manifests/aj27)

基线 6d5276d73a4c943588ba5d384ca2e26bc803ab02。只重组现有评价数据、检验光学颜色和直接匹配已发表距离。未改模型、发布选择、论文或图件。未使用旧深场距离、未推断新距离。

## 文件约定

- [field_all_grids](../../manifests/aj27/field_all_grids.npz) 和 [field_qa](../../manifests/aj27/field_qa.csv) 覆盖 85 个历史评价区，85,693 个已验 PSF，84,310 个有预测。按 LS_ID 去重后有参考且有预测的源为 64,129，跨渠道共 94,326 对。channels 顺序为 Gaia、SpecDis、SPDist。direct、residual 为原始第一阶段权重和，后缀 _n 为未加权配对数量。x 为 log10(d参考/kpc)，直接图 y 为 log10(d50/kpc)，残差图 y 为 μ50−μ参考（mag）。参考距模分别加 0、−0.09348774、−0.10818148 mag。按归档精度复现 Table 1，画图时参考先升为双精度再加偏移。x 越界先记，y 越界只统计 x 在界内者。末箱含右端。所有平面 **x 在前**，绘制时转置一次。无平滑、截尾或单位归一化。旧 15,000 行仅用于同源核验与原 Table 5。
- [grz_grids](../../manifests/aj27/grz_grids.npz) 按 plane 取 raw 或 weighted，x=(g−r)₀、y=(r−z)₀，单位 mag。共享边、轨迹及分段方差已存。训练与抽样权重、画框外数量见 [grz_planes](../../manifests/aj27/grz_planes.csv)。未加权集的两个平面相同，禁止用总量比较不同样本的全天占比。
- [grz_coverage](../../manifests/aj27/grz_coverage.csv) 中 parent 的 infrared 是路由合格，S 和 W 中为实际使用。[grz_classes](../../manifests/aj27/grz_classes.csv) 各 stratum 独立读，base、secure_n、unknown 在各类别行重复。secure 表示该资料可用的标签，模板、形态均不担保光谱类别。缺标签数为 base−secure_n，unknown 为全基线 L 不可判数，indeterminate 为本类不可判数。before、after、share_rejected 以有标签且可判者及相应通过、拒绝者为分母。未出现的标签为零计数。各分层互有重叠，不能相加。
- [grz_retention](../../manifests/aj27/grz_retention.csv) 的 original 含不可判，before 限可判，after 限通过，change 为同次抽样的后减前。loss 为可判者内部的加权损失。mix 为各状态下的类占比。bias_frac 为距离比减一的中位，scatter 为其 1.4826 MAD，tail 为 |Δμ| >1 mag 比例。
- [external_grids](../../manifests/aj27/external_grids.npz) 形式为 目录_样本_亮度_direct 或 residual，轴同 field，原始计数。外部距离 pc 转 kpc，未作零点调整。primary 含所有合格且有 PDF 的非重叠对象，W 单独给出其窄分布亮端，shared 仅 LaTE。匹配数、偏差、分位数和越界见 [external_metrics](../../manifests/aj27/external_metrics.csv)。West 的 subtype_or_K 为 M 亚型编号，LaTE 为 K。median_ref_fracerr 为外部相对误差中位数，West 只有文献典型值。标志、历元、匹配和数据缺口见[资料页](external_sources.md)。
- 比例均为 0–1，非百分数。有效数为权重和平方除以平方和，未加权时等于 N。按原 NESTED 8 天区块有放回抽样 384 次，种子 20261225，同次抽样比较变化。lo/hi 为 2.5 和 97.5 百分位，rep 为有效次数。少于 350 次不报区间，分类和距离统计不足 30 有效对象或 5 块标稀疏并抑制区间。零事件的重抽样零宽不构成上限。只表示所取天区的条件抽样波动。

## 校验和复现

在仓库根目录运行。离线只依赖 NumPy 和 pandas。

```sh
python scripts/aj27/verify.py
shasum -a 256 -c manifests/aj27/SHA256SUMS
```

[输入摘要和本地版本](../../manifests/aj27/inputs.json) 记录本次字节，在线表头含查询时间。完整复现须有私有 AJ25 根 P、AJ26 补充缓存 D、AJ27 私有目录 J 和先前三组结果的 两份输入 NPZ（representative 与 fixed_review_fields，置于 J/three_results_20261203/inputs）。不要覆盖原结果。新生成时使用干净的输出目录并保留基线底表。以下命令给出执行顺序，非公开下载包。

```sh
export PYTHONPATH=src:scripts/aj25:scripts/aj26:scripts/aj27
mkdir -p manifests/aj27
python scripts/aj27/field.py
python -c 'import selection as s; s.out=s.D=s.Path(s.os.environ["J"]);s.main()'
python scripts/aj27/inputs.py fetch
python scripts/aj27/prepare.py
python scripts/aj27/locus.py
```

将私有 queries.npz 和 project.py 放在 NERSC 项目 reports/aj27，已分配的 2 CPU 共享节点内执行。输入使用 [sweep 索引](../../manifests/final_catalogue_20261208/partition_index.csv) 与注册表哈希。G3 历元抽检只取排序后首个入选北片和南天 015p000–020p005 原 DR11 11.0 sweep 的前 160000 字节，保存为 north.head 与 south.head。读取短头时 Astropy 预期提示文件不完整。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -u reports/aj27/project.py data reports/aj27 phot spec cosmos
```

将上述投影文件带回 J。仍在本地原环境完成汇总。

```sh
python scripts/aj27/inputs.py
python scripts/aj27/measure.py
python scripts/aj27/classify.py
```

[校验清单](../../manifests/aj27/SHA256SUMS) 固定本次代码和结果字节。脚本不会发起新的模型训练或调用推断服务。
