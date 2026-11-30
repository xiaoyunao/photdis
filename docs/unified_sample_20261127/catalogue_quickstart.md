# Photdis 距离目录读取说明

需要直接读取距离、误差和测光合并表时，请用 [2026-11-30 逐 sweep FITS 导出](distance_fits_20261130.md)。

## NERSC 位置与分片

Final v2 使用冻结的统一 DR11 距离产品。Perlmutter 根目录为 `/pscratch/sd/y/yunao/photdis_pipeline/data/unified_sample_20261127/`。

逐源目录按 **南、北原生成像系统 × DR11.0 sweep 的赤经赤纬矩形**分为 1,730 个非空分片（北 434、南 1,296），例如 `north_sweep-090p060-095p065`。总计 293,399,980 个 PSF 点源，271,296,776 个有距离 PDF。其余 22,103,204 个仍保留在主表中。 [DR11 sweep 定义](https://www.legacysurvey.org/dr11/files/) · [全量审计](../../manifests/unified_sample_20261127/delivery/complete.json)

| 根目录下的路径 | 内容 |
| --- | --- |
| `delivery/partition_index.csv` | 生产分片索引，含分片名、总行数、有 PDF 行数、南北标记、分片回执 SHA-256 和运行用时。 |
| `sample/partitions.json` | 观测表的实际路径和分片计数。 |
| `sample/partitions/<分片>/sources.npz` | 坐标、测光、身份和观测质量。 |
| `production/production/<分片>/states.npz` | 同片所有源的距离摘要，与 `sources.npz` 行序一致，合并时可核对 `ls_id`。 |
| `production/production/<分片>/histograms.npz` | 有 PDF 的源及其完整距模概率质量。 |
| `delivery/catalogue_sky.npz` | 全天聚合，采用赤道坐标 NESTED HEALPix `NSIDE=64`。含南北各自的状态计数、星等层计数和距离层 PDF 等效人数。 |

## 距离摘要 • states.npz

| 列 | 含义 |
| --- | --- |
| `ls_id` | 64 位整数源键，编码为 `(RELEASE << 40) \| (BRICKID << 20) \| OBJID`。 |
| `TYPE` | Legacy Surveys 形态，固定为 `b"PSF"`。 |
| `source_id` | 原生匹配的 Gaia DR3 源 ID，`0` 表示没有该匹配。 |
| `state` | `0` 无模型支持，`1` 有 PDF，`2` 有 PDF 且达到多峰判据。 |
| `mu_quantiles` | `(N, 5)`，按 2.5%、16%、50%、84%、97.5% 排列的距离模数，单位 mag。中位数在 Python 下标 `2`。 |
| `hard_layer` | 距离中位数所在的 0–7 号层，无 PDF 为 `-1`。 |
| `layer_probs` | `(N, 8)`，每个距离层的 PDF 积分概率。有 PDF 时每行和为 1。无 PDF 时此列和 `mu_quantiles` 均为 NaN。 |
| `rejected_flux_draws` | 在 128 次测光误差抽样中因任一带扰动后的通量非正而丢弃的次数，适用于有 PDF 的行。 |
| `reference_role` | 0 校准、1 训练、2 模型选择、3 最终验证、4 已知外部星团／结构／深场保留。编码记录角色分配，实际参考资格还取决于相应的质量筛选。 |

距离层边界为 `[0, 0.5, 1, 2, 5, 10, 20, 50, ∞] kpc`，例如 `layer_probs[:, 4]` 给出 5–10 kpc 的概率。距模转距离用 `d_kpc = 10 ** ((mu - 10) / 5)`。

## 完整 PDF • histograms.npz

| 列 | 含义 |
| --- | --- |
| `row` | 对应 `states.npz` 和 `sources.npz` 的零起始行号。 |
| `ls_id`、`TYPE` | 与该主表行一致的源键和 PSF 形态。 |
| `mass` | 每源 410 个距模箱的概率质量，逐行归一到 1。除以箱宽可得箱内概率密度，单位 mag⁻¹。 |
| `mu_left` | 每个源的第一个距模箱左边界，单位 mag。 |
| `bin_width`、`n_bins` | 分片标量，分别为 0.1 mag 和 410。 |

第 `j` 个 PDF 的边界是 `mu_left[j] + bin_width * np.arange(n_bins + 1)`。积分时可在箱内做线性 CDF 插值。

## 观测主表 • sources.npz

| 列 | 含义 |
| --- | --- |
| `ls_id`、`source_id`、`TYPE` | 同距离摘要表。 |
| `RA`、`DEC` | 赤经、赤纬，J2000，单位度。 |
| `l`、`b` | 银经、银纬，单位度。 |
| `EBV`、`MASKBITS` | SFD 的 E(B−V) 和原生 DR11 图像遮罩位。 |
| `row` | 在原始 DR11 sweep FITS 表内的零起始行号。 |
| `north`、`geometric_north` | 前者为实际保留的成像系统，真表示北系统；后者为几何北天判据（DEC≥32.375° 且 b>0）。 |
| `sky_block`、`sky_role` | 校准和验证分组使用的赤道坐标 NESTED HEALPix `NSIDE=8` 区块及其初始角色，编码 0–3 同上。 |
| `flux`、`flux_ivar` | 原生观测通量（nanomaggy）及其逆方差（nanomaggy⁻²）。 |
| `mw_transmission` | 银河系尘埃透过率，原生去消光通量为 `flux / mw_transmission`。 |
| `nobs`、`psfdepth` | 中心像元贡献的观测次数及点源深度逆方差（nanomaggy⁻²）。5σ 通量极限为 `5 / sqrt(psfdepth)`。 |
| `fracmasked`、`fracin`、`fracflux` | 分别为轮廓加权遮罩比例、拟合区域内的源通量比例、邻源贡献的加权比例。 |
| `common_mag0` | 已去消光、换到共同南天系统的 AB 星等。 |
| `native_observed_r`、`common_observed_r` | 原生观测 r 星等、共同系统去消光 r 星等加回原生 r 带消光。样本以后一列做 `r < 23` 筛选。 |

三带数组的列序统一为 `g, r, z`。 [DR11 原始测光列定义](https://www.legacysurvey.org/dr11/files/)

## 读取一个分片

```python
from pathlib import Path

import numpy as np

root = Path("/pscratch/sd/y/yunao/photdis_pipeline/data/unified_sample_20261127")
part = "north_sweep-090p060-095p065"
photo = root / "sample/partitions" / part / "sources.npz"
states = root / "production/production" / part / "states.npz"

with np.load(photo) as s, np.load(states) as z:
    np.testing.assert_array_equal(s["ls_id"], z["ls_id"])
    good = z["state"] > 0
    ra, dec = s["RA"][good], s["DEC"][good]
    d50_kpc = 10.0 ** ((z["mu_quantiles"][good, 2] - 10.0) / 5.0)
    p_5_10 = z["layer_probs"][good, 4]
```

按片读取即可取到坐标和距离摘要。批量读取完整 PDF 或扫描整个目录时，请在分配的计算节点上运行。
