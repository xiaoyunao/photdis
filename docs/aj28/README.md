# AJ28 · 已发表距离在 DR11 暗端的覆盖

[交接结论](GPT_handoff.md) · [预先固定的条件](protocol.md) · [预览](Figure8_preview.png) · [数据表](../../manifests/aj28/) · [程序](../../scripts/aj28/)

## 来源与取样

2026-12-26 核对。基线 9bfcdd90556c8f842a9dbedd3ee6d6d2105f0e6f。输入文件、请求 URL、SHA256、分片摘要哈希和环境见 [inputs.json](../../manifests/aj28/inputs.json)。只存可得文件的哈希，未发布的目录没有数据哈希。

1. [Sun, Chen & Liu 2025](https://doi.org/10.1088/1674-4527/adb55b) §4.1 及表 3。主要位于 |b| > 22°，KiDS DR4 × VIKING DR4，九带误差 <0.1 mag、CLASS_STAR >0.9，共 820,055 颗。论文的列 24 为巨星 1、矮星 0，27–28 为金属丰度和误差（dex），29–30 是绝对 g 星等和其误差（mag），31 是日心 d（kpc），35 是银心 R（kpc）。不把 e_Mg 当距离误差。Gaia EDR3 和 Bailer-Jones 2021 提供距离标尺，光谱信息包括 LAMOST、SEGUE、APOGEE、GALAH 和极贫金属样本。使用 SFD 和 Kuijken 等系数。可能与本项目共享 Gaia 或光谱校准信息。[NADC r101527](https://nadc.china-vo.org/res/r101527/) 可打开元数据，但标为未正式发布。仅核对到论文定义，无法确认实表列、单位、缺失编码、训练重合或交集。
2. [Rubin 发布政策](https://rubinobservatory.org/for-scientists/data-products/recent-data-releases)将真实 DP1、DP2 数据列为发布后两年内受限。检查 [Palaversa 等](https://arxiv.org/abs/2512.24109)及更新的实测产品，未定位到另行开放的带坐标逐星距离表。没有查询受限数据。未用模拟、密度曲线或单纯测光充当距离。前两项均属未测。
3. 唯一替代样本为 [Stringer 等 2021](https://doi.org/10.3847/1538-4357/abe873) 的 [DES Y6 Table 1](https://doi.org/10.26093/cds/vizier.19110109)，南天约 5,000 平方度。VizieR 完整投影 6,971 个唯一 ID 和不同位置，位置及 μ 均有限。去掉 11 个 ACc 标记，保留 6,960 个 RRab 候选。使用 grizY 多历元模板给出的 μ（mag），d/kpc = 10^((μ−10)/5)，不再消光校正或施加零点修正。表中没有逐星距模误差、可用自行或普通巨矮类别。Sys 仅表示作者关联，GaiaDR2 是已知变量星交集标识。DES 坐标按 Gaia DR2 标定，测光采用 FGCM，消光使用 SFD、Schlafly & Finkbeiner 和 Fitzpatrick。共享仪器和可能重叠的曝光会带来相关误差。作者在 Stripe 82 发现 μ 在 20–22 的候选存在明显 QSO 污染，不能直接迁移其比例。模板假设的晕星金属丰度也可能造成系统差。
4. [HUGS](https://archive.stsci.edu/prepds/hugs/) v1 Method 1，四团都能取到。第 33 列为百分数，−1 缺测，第 34、35 列为历元 2015.0 的 J2000 坐标。用已核验的系统自行近似移到 2016.0，无法校正内部速度。按固定方案只接收 (90,100]、0.30″ 双向唯一、有效 F606W 且 1″ 内无比目标暗不超过 2.5 等或更亮邻居的对象。匹配时把其他所有 HST 行纳入歧义检查。系统距模和误差直接取冻结成员表。有效 742 个中 684 个已在旧表，58 个新增，严格要求 1″ 内无任何邻居仅新增 3 个。东移对照在拥挤区仍有 186 个匹配（隔离前），不可将新增视作可靠独立标尺。按团给出各阶段径向范围和共同误差，见 [hugs.csv](../../manifests/aj28/hugs.csv) 与 [anchors.csv](../../manifests/aj28/anchors.csv)。

## 数据表读法

- 预注册 03d2eaca，先锁定覆盖 e51d2410 后查看差值。40 个指定南天分片共读 1,716,733,440 字节摘要，另取 5 片覆盖四团。交互资源只提取 7″ 局部窗口与团中心 0.14° 邻域，核验 45 个文件完整哈希。未覆盖天区和未命中源的掩码情况未知。所选几何内 1,580 个，合格 1,576 个，153 个无邻居，歧义 0，唯一 1,423 个，1,416 个在 0.30″ 内，东移对照 4 个。DES 只有 J2000 分点，无逐源参考历元，静态匹配。以 200 km/s、180 kpc 为例，三年位移约 0.0007″，近星或错分对象可能大得多。
- footprint.csv 取向与几何计数。sky.csv 按 DES 平均 rmag0 + Ar 列示外表分母，含 12 个缺测及 8 个 ≥23 者。flow.csv 只用匹配到的观测 R_COMMON，不可将两个 r 分档逐行相除。保留 DR11 生产 PSF 及质量掩码，使用存储的共同颜色和观测 r。42,412 个窗口行中缺 TYPE 和非 PSF 各 0。总共扣除训练 7 个、标定区 650 个，余 766 个，696 个有 PDF 和正的有限中位距离。没有按宽度、光学颜色或残差筛选。若强求正 Gaia 标识只剩 503 个，最暗格归零。若强求 DES 表内自行则无一可用。
- cells.csv 含真实分档的去重总数、颜色、距离、最近角距、混合、东移控制和有效块。all、ge2、ge5 互相覆盖，本次三个距离集合相同。quantitative 由样本量、空间块、匹配和控制条件决定。metrics.csv 每星等权，μ 残差和 d₅₀/dref − 1 的 p16、p84 描述星间变化，nmad 是 1.4826 × 中位绝对偏差，tail 为 |Δμ| > 1 mag 比例。每格对实际占用的 NESTED 8 块等概率有放回抽取，保留块内全部同星配对，种子 20261225，384 次均有效，lo、hi 为第 2.5、97.5 百分位。关联群体和大块可主导结果。30 个通过的表行中有重叠，不能看成 30 次独立实验。
- external_grids.npz 为未平滑的 [x,y] 计数，键名 des_星等档_direct 或 residual。x 为发表 log10 kpc，y 为 Photdis log10 kpc 或 5 log10(d₅₀/dref)。距离边界 −1.4 至 2.4，95 格，残差 −5 至 5，40 格。先记 x 越界，再在 x 范围内记各列 y 的 low、high。31 个 x 超上限，另 20 个残差低于下限，直接图 665、残差图 645。grid_qa.csv 与逐 x 边缘数组闭合。为完整呈现关键格，另作展示用 display.npz，将距离边界扩至 2.6、残差下限扩至 −14，步长不变。与预案仅用原轴预览的条件有差异。预览分栏调整可见范围，六个面板保留全部对象，橙虚线表示相等或零，颜色是每格计数。禁止用预览轴替代指定统计网格。

## 复核

在交接包根目录运行 `python scripts/aj28/verify.py`，只需 NumPy 和 pandas。它核对哈希、AJ27 计数及边缘分布、各阶段计数、门槛、重抽次数、残差越界与四团账目。未包含逐源数据，无法从汇总表重估抽样区间。

授权环境中使用原始仓库、AJ25 私有目录 P、AJ27 私有目录 J 和本轮私有目录 X。设置 `PYTHONPATH=src:scripts/aj25:scripts/aj26:scripts/aj27`。依次运行 scripts/aj28 下的 footprint.py、history.py，用既有的 window.npz 或在交互计算资源内运行 window.py（参数为生产目录和含 lookup.npz 的私有工作目录），随后 overlap.py、clusters.py、score.py、preview.py --extend、receipt.py。preview.py 不带参数时只从两套汇总网格绘图。输出如有更新需另存哈希，原始凭据保留。没有提交批作业或更新发布产品。
