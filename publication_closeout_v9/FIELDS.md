# 实际字段与统计用法

生产文件是 NERSC 原路径中的 NPZ 分片，核心层另有 FITS。机器字典见 schema.json，最终逐文件清单、分片清单及抽取样本的 schema 见 checks/。分片 ID 对应 pdf_partitions.csv 的固定顺序。源键是 LS_ID（原生 NPZ 为 ls_id），连接时保留 TYPE=PSF 核验。RA、DEC 为 ICRS 度。Galactic 全天图把这些位置转为银经银纬，源表坐标保持 ICRS。

核心 FITS 的 HDU 为 PHOTDIS_CORE。实际列为 LS_ID、TYPE、RA、DEC、GAIA_SOURCE_ID、EBV、OBSERVED_R、DERED_G_R、D_KPC、DIST_BIN_MASS、SCIENCE_TIER、REGION、GAIA_STATE、PARTITION_ID、PDF_ROW、PHOTO_ROW、GRZ_ROW_STATE、NOMINAL_NUMERICAL_FLAG、W1_STATE、SELECTION_SCORE。D_KPC 五列对应 0.025、0.16、0.5、0.84、0.975。距离单位 kpc，EBV 和星等以 mag 表示。REGION=0/1/2/3 对应 south_v35/south_faint/south_low/north。SCIENCE_TIER=1 是 1,115,077 个亮红近端源，2 是 1,165,946 个 2–5 kpc 矮星增强源。5–10 kpc 研究层共 106,196 个，保存于原工作选样索引，核心 FITS 只含前两层。

原生光度表包含 ls_id、TYPE、RA、DEC、source_id、EBV、观测 r、去消光 g0/r0/z0 及行质量。南天冻结亮端使用 observed_r、dereddened_g_r 等历史字段。测距使用各原生系统的去消光 grz，消光校正来自目录的 MW_TRANSMISSION 全柱值。北天 BASS/MzLS 和南天 DECam 的测光系统和原生归属分开记录。少量接缝修正由 ownership_overrides.npz 及 scripts/v3_9_unified.py::owner_rows 定义，先应用归属再求独立源总数。

原始状态表 state=0 为测光排除，1 为低信噪比未抽样，2 为已尝试但超出模型支持，3 为有完整 PDF。GRZ_ROW_STATE=7 为原生严格 grz 质量通过。它和 PDF 的 state 属于不同定义。工作选样表 state=4 才表示全部工作条件通过，不能将它直接用于生产状态表。GAIA_STATE 的 0–8、W1 等可用性、数值标记及校准侧表口径由 schema.json 保存。缺 Gaia、超出模型颜色支持、无 PDF 各自有状态，不能填入零距离替代。核心 FITS 已经通过明确的选样；它的多数状态列因此只有有限取值。

生产 NPZ 的 PDF 列为 qrf_mu_edges、qrf_mu_mass、qrf_quantiles_kpc 和 qrf_bins。qrf_mu_edges 是逐源递增距离模数网格，mu=10+5 log10(d/kpc)。qrf_mu_mass 保存相邻模数区间的概率质量，逐源求和为 1。每一格内按模数均匀解释，概率密度为质量除以格宽。转换为每 kpc 的密度需再乘 5/(ln(10)*d)。CDF 在格边界为累积概率，格内线性插值。有限光度直方图决定尾部边界，保留到边缘的质量；未为有限支持外另补高斯尾。

qrf_bins 的六项对应 [0,2)、[2,5)、[5,10)、[10,20)、[20,50)、[50,∞) kpc。任意区间概率为对应两个模数的 CDF 差。距离分位数通过单调变换得到。原来生产采用绝对 g 星等直方图的逆 CDF 再反转到模数；空概率平台的逆函数端点可能与直接在模数轴反演略有不同。示例同时读取生产分位数和重建分位数，报告实际最大差与固定 0.1 mag 网格的关系，科学引用优先使用归档分位数。

PARTITION_ID 指向完整 pdf_partitions.csv 的行标识。PDF_ROW、PHOTO_ROW 均从零开始，指原分片应用归属掩膜之前的行。扩展 PDF 的 photo_row 指向本分片光度行，南天冻结亮端光度/PDF 共用行。不能在归属筛选后重排数组而沿用旧行号。每次查找需同时验证文件哈希、源 ID 和 TYPE。

核心近端存在按颜色/W1 条件校准的宽度伴随文件，schema.json 列出路径、标记及规则；原 PDF 和伴随 PDF 分开取用。生产 PDF 不是环境试验的 Bayestar 最终 PDF。九视场消光试验和全天 CMD 图均有各自的母样本。

定量目录无遮掩 grz 随机点面积为 9,686.99 deg²。南天高纬亮、暗共享面积，按源区域相加会重复。密度图采用 NSIDE=128、有效像元面积至少 10% 的显示掩膜。示例携带 NSIDE=16 NEST 面积索引及其真实像元值，只演示连接，精细密度图使用原 NSIDE=128 数据。面积是成像选择下的有效覆盖，源的颜色、测光与距离选择还影响完备度。

全天固定 CMD 展示的原生 gr 面积为 29,386.5984 deg²，母源 493,314,135 个，144,211,360 个进入至少一个 CMD 节点。每颗星可进多个距离节点。RGB 总览 B/G/R=5–10/10–20/20–100 kpc；宽 bin 内三通道按等模数划分。背景用既定 5° 尺度，有符号残差保留正负，RGB 残差取正部。实际地图用原先的伸缩、通道增益和掩膜。完整细节在 figures/SOURCE_PROVENANCE_V9.md 及论文附录图注。
