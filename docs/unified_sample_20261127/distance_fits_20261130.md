# Photdis 逐源距离 FITS

NERSC Perlmutter 目录为 `/pscratch/sd/y/yunao/photdis_pipeline/data/20261130/`。每个文件对应一个 DR11 原生 sweep，文件名如 `north_sweep-090p060-095p065.fits`。北、南前缀区分成像系统。全量 1,730 个文件、293,399,980 行，其中 271,296,776 行有距离。 [导出回执](../../manifests/unified_sample_20261127/export_20261130/complete.json)扩展名 `PHOTDIS`，也可按 HDU 1 读取。

## 距离与误差

把冻结预测的 16%、50%、84% 距模分位点转换成距离 `d16、d50、d84`，转换式为 `d_kpc = 10 ** ((mu - 10) / 5)`。

| 列 | 含义 |
| --- | --- |
| `DIST_KPC` | `d50`，距离中位数 |
| `DIST_ERR_KPC` | `(d84 - d16) / 2`，中央 68% 区间的对称误差摘要 |
| `DIST_ERR_LO_KPC`、`DIST_ERR_HI_KPC` | `d50 - d16`、`d84 - d50`，上下误差的正值 |
| `DIST_STATE` | 0 无模型支持，1 有 PDF，2 有多峰 PDF |
| `REJECTED_FLUX_DRAWS` | 扰动后任一波段通量非正的抽样次数，有 PDF 时有效 |

四列距离及误差均以 kpc 为单位。无模型支持的源距离和误差填 `NaN`。多峰 PDF 的误差列描述中央分位区间，区间可能跨过峰之间的低概率区域。

## 观测列

| 列 | 含义 |
| --- | --- |
| `LS_ID`、`SOURCE_ID`、`TYPE` | Legacy 唯一源键、Gaia DR3 ID（0 为无匹配）、DR11 PSF 形态 |
| `RA`、`DEC`、`L`、`B` | 赤经、赤纬、银经、银纬，单位度 |
| `EBV`、`MW_TRANSMISSION_{G,R,Z}` | SFD 的 E(B−V) 和三带尘埃透过率 |
| `MAG0_{G,R,Z}` | 共同南天系统的去消光 AB 星等 |
| `FLUX_{G,R,Z}`、`FLUX_IVAR_{G,R,Z}` | 原生成像通量（nanomaggy）和逆方差（nanomaggy⁻²） |
| `R_NATIVE`、`R_COMMON` | 原生观测 r、共同系统加回原生消光后的观测 r |
| `MASKBITS`、`NOBS_{G,R,Z}` | 原生遮罩位、三带观测次数 |
| `FRACMASKED_{G,R,Z}`、`FRACIN_{G,R,Z}`、`FRACFLUX_{G,R,Z}` | 遮罩比例、拟合区域内通量比例、邻源通量贡献比例 |
| `PSFDEPTH_{G,R,Z}` | 点源深度逆方差，对应 5σ 通量极限 `5 / sqrt(PSFDEPTH)` |

## 读取一个分片

```python
from pathlib import Path

import fitsio

root = Path("/pscratch/sd/y/yunao/photdis_pipeline/data/20261130")
path = root / "north_sweep-090p060-095p065.fits"
columns = ["LS_ID", "RA", "DEC", "DIST_KPC", "DIST_ERR_KPC", "DIST_STATE"]
stars = fitsio.read(str(path), ext="PHOTDIS", columns=columns)
stars = stars[stars["DIST_STATE"] > 0]
```

导出索引和全量校验回执在同级目录 `/pscratch/sd/y/yunao/photdis_pipeline/data/20261130_export/`。输入和 PDF 原始格式见[冻结距模目录说明](catalogue_quickstart.md)。
