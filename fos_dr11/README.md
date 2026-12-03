# DR11 Field of Streams

三张图取自同一张 ICRS、RING 排序、NSIDE=512 的全天 HEALPix RGB 图。全天图使用银道坐标 Aitoff，银心居中、银经向左增加。两个圆形图使用银道坐标正射投影，各自只显示一个银道半球，圆心分别在北银极 b=+90° 和南银极 b=−90°，圆周为银道赤道 b=0°。全天图标出银经、银纬及稀疏经纬网。极图用圆周刻度标记银经，纬圈标记 |b|=30°、60°；圆框上方的 N 或 S 对应北、南银极。三图共用颜色标度。北银极图的 l=0° 朝下、l=180° 朝上，南银极图相反。两张极图均为 l=90° 朝左、l=270° 朝右。按作者要求，银道面、麦哲伦云及零散覆盖区域保留 DR11 自身的响应；空白表示没有本次成图使用的 DR11 覆盖证据。亮白也可出现在三通道都饱和的已覆盖像素，精确边界见像素掩膜。

| 投影 | PNG | PDF |
| --- | --- | --- |
| 银河全天 | [Aitoff](aitoff.png) | [Aitoff](aitoff.pdf) |
| 北银极，b = +90° | [北银极](north.png) | [北银极](north.pdf) |
| 南银极，b = −90° | [南银极](south.png) | [南银极](south.pdf) |

## 本次计数

共读取 2,126 个原生 sweep、3,967,618,454 行。质量和 g₀ 入口后保留 395,785,053 条，至少命中一个模板位置的有 53,224,934 条。南、北原生成像分别贡献 47,403,243 和 5,821,691 条命中记录。独立 randoms 给出的有效成像面积约为 29,386.6 平方度，显示的 2,288,297 个像素包含边缘的部分覆盖，对应整像素面积 30,008.6 平方度。红通道最后有响应的位置为 μ = 19.5（79.4 kpc）。

NERSC 作业 62463214 完成源筛选与计数，退出码 0。62463985 从同一份整数计数按原生成像系统分别拉伸。南北各一个真实 sweep 的 184,620 条入选记录经 CFITSIO 独立读回，逐行复算的星等、颜色与 HEALPix 编号一致。每侧再取 5,000 个真实源按 51 节点与 Matplotlib 多边形逐一比对。[真实分片复算](checks.json)

## 匹配滤波

每个合格源都用同一条 12 Gyr、Z=0.0001 的 MIST 等龄线，在其原生去消光的 g 对 g−r 上试验 51 个模板位置。距模从 15.0 到 20.0 mag，步长 0.1 mag。重复入选多个位置的源会对多个通道有贡献。整个流程只读原始成像测量和成像几何，不读取逐源距离、视差、距离质量状态或 PDF。[Ferguson & Shipp 2025，§II.1 和图 1](https://arxiv.org/html/2506.05469v1#S2.SS1)

| 通道 | 模板标称距离 | 距模节点 | 节点数 |
| --- | --- | --- | ---: |
| 蓝 | 10–15 kpc | 15.0–15.8 | 9 |
| 绿 | 15–26 kpc | 15.9–17.0 | 12 |
| 红 | 26–100 kpc | 17.1–20.0 | 30 |

原作制图仓库发布了已合成的 DECaLS DR10 和 DES Y6 图层。这里从 DR11 重新计数，采用论文给出的物理分界，对各节点的每像素计数取算术平均。逐源多边形采用 Shipp 的配套实现。南天读取项目中已归档的 DECam 模板，北天用同年龄和金属丰度的 Pan-STARRS1 模板，按配套代码的三次颜色关系转换到 BASS，使用 BASS_DR9 的误差曲线。两个成像系统共用 DECaLS 的 23.5 等入口。北天属于对原论文天区的扩展。[制图仓库](https://github.com/psferguson/decam_fos/tree/1b0c1391fca7c9cc3e218304cec81ac29e7181a2) · [多边形与 BASS 转换](https://github.com/norashipp/stream_search/blob/f663c6271e8a98fe497043602f7c35264ffe2bb0/code/filter_data.py) · [各系统误差曲线](https://github.com/norashipp/stream_search/blob/f663c6271e8a98fe497043602f7c35264ffe2bb0/code/surveys.py) · [等龄线发布包](https://github.com/DarkEnergySurvey/ugali/releases/tag/v1.9.0)

- 原始南北 sweep 逐片检查原生发布编号、分片边界及主成像区域。Dec ≥ 32.375° 且银纬为正的区域用北天成像，其余用南天。缺失、空白和非 PSF 形态分别审查，只有已确认的 PSF 写入中间源表，并在计数前重查。
- g、r 分别要求正且有限的通量、通量逆方差和银河消光透过率，NOBS > 0，S/N ≥ 5，ANYMASK = 0，FRACFLUX < 0.05。去消光星等为 22.5 − 2.5 log10(FLUX / MW_TRANSMISSION)。无 z 波段、低消光、高银纬或共同曝光深度的逐源门槛。
- 配套代码先取 16 < g₀ < 23.5、0 < (g−r)₀ < 1。每个试验距模 μ 要求 g₀ > μ+3.4。多边形两侧采用配套的中位 g 误差模型，在模板 g+μ±0.25 处取值，乘 2，再向蓝侧加宽 0.05、向红侧加宽 0.10 mag。
- 保留配套代码的默认多边形裁剪：模板 M_g > 1、0 < g−r < 1、M_g+μ < 23。与 g₀ > μ+3.4 同用时，μ ≥ 19.6 的节点没有响应；红色的 100 kpc 是模板网格上限，有效深度更浅。各节点实际计数在 [counts.json](counts.json)。[配套星表及亮端筛选](https://github.com/norashipp/stream_search/blob/f663c6271e8a98fe497043602f7c35264ffe2bb0/code/make_hpxcube.py)

## 显示与数据限制

从项目已核验的 DR11 g/r randoms 恢复有效成像面积和两个波段的 PSF 深度。显示覆盖取有效 randoms 和有合格 PSF 的像素并集。由此保留小块观测和有覆盖但零命中的像素。覆盖像素按整个 HEALPix 足迹显示，像素面积和实际有效成像面积在 [display.json](display.json) 中分别记录。

论文给出了按深度加性调平的原则，发布仓库只提供调平后的图层。这里在南北成像系统内各自计算。以成片覆盖、|b| ≥ 20° 且远离麦哲伦云的像素估计两带深度中位数，两个波段均达到各自中位数的像素作为深组。对深组各通道加上浅组与深组的平均计数差，按 randoms 面积加权。用 0.2° 高斯标准差在球面平滑计数和覆盖面积，再相除，换算为每个完整像素的平均节点计数。周围面积低于 10% 的孤立像素显示原始节点平均。低银纬和星云周围可受拥挤、消光和深度变化影响，图像亮度用于显示结构。

按原作者做法，各原生成像系统分别对每通道做 0.2 / 93 百分位线性裁剪，再组合图层。百分位在该系统 |b| ≥ 20° 且远离麦哲伦云的有覆盖区域估计，随后应用于该系统的全部有覆盖像素。跨成像接缝的像素按平滑覆盖权重混合。投影后按作者代码逐通道做直径 10 像素、8 邻接的形态学闭运算，然后恢复原始空白掩膜。Aitoff 的像幅为 4001 × 2001 像素，两个圆盘各为 2001 × 2001 像素。PNG 和单页 PDF 以 600 dpi 导出，PDF 的坐标和文字为矢量。PNG 尺寸为全天图 6180 × 3390、圆图 3960 × 3990。三个投影直接采样同一份完成拉伸的全天 RGB。北银极图上仍可辨认 BASS 与 DECam 的成像接缝，两套系统的滤波响应和深度存在差异，该边界不能作为恒星结构解释。科学计数和显示变换各自保存。[显示算法](https://github.com/psferguson/decam_fos/blob/1b0c1391fca7c9cc3e218304cec81ac29e7181a2/code/fos_preparation.py) · [配套平滑设置](https://github.com/norashipp/stream_search/blob/f663c6271e8a98fe497043602f7c35264ffe2bb0/code/prepare_data.py)

## 重现

NERSC 项目子目录为 `/pscratch/sd/y/yunao/photdis_pipeline/fos_dr11/`。下列命令从该目录在已申请的 CPU 分配中执行。扫描从已登记的原始 DR11 sweep 读取；同一输入上的扫描可从逐片完成标记续跑。

```bash
export SLURM_SUBMIT_DIR="$PWD"
bash run.sh scan
bash run.sh match
python render.py work/display.npz
```

`match` 完成多边形计数和深度处理。绘图需要 NumPy、healpy、Matplotlib 和 scikit-image。也可将 `work/display.npz` 复制到本地后单独运行最后一条命令。NERSC 的 `work/channel_counts.npz` 保存南北原生系统、BGR 顺序的整数命中总和、每个距模的总数和合格源计数。`work/density.npz` 保存拉伸前地图、randoms 覆盖面积比例和显示掩膜。`work/display.npz` 保存用于三个投影的 RGB 字节和同一掩膜。[逐源及节点统计](counts.json) · [面积、深度校正与拉伸](display.json) · [成图校验和](figures.json)
