# 统一观测样本与距离标尺的科学判断

## 样本和南北标尺

统一定义得到 **293,399,980 个原生 DR11 PSF**，分布在 23,720.20 平方度的低消光掩码几何面积内。204,254,605 个源在 (20leq r<23)，占 69.62%。三带均达到原生五倍噪声 23 等的足迹约 21,594.11 平方度。几何面积、实际探测深度和源级质量掩码会共同改变可观察人口。这个面积分母可用于样本面密度，不能单独校正去混叠、形态选择或极限附近的完备度。[样本](../../manifests/unified_sample_20261127/sample/complete.json) · [面积南](../../manifests/unified_sample_20261127/area/south/area_total.csv) · [面积北](../../manifests/unified_sample_20261127/area/north/area_total.csv)

北转南的共同通带来自真实同星的双侧测光。七个校准块、200,926 个三带高信噪比星提供拟合。几何预检发现初始 NSIDE=4 只有两个可用校准块，于拟合前改用最粗满足门槛的 NSIDE=8，保留几何预检和原配对。通带换算中扣除了双侧原生测量方差，然后把剩余的局部核心散布及六参数共同协方差加入原生通量传播。局部三带散布约 0.010–0.016 mag。它表示同星通带转换余项，距模预测接缝还会受到 QRF 条件光度分支的反应影响。[通带拟合](../../manifests/unified_sample_20261127/calibration/fit/complete.json) · [参数与协方差](../../manifests/unified_sample_20261127/calibration/fit/transform.npz)

最终三个独立接缝块有 121,462 个双侧可用、归属到 S 的位置匹配。预取的 3,856 个独立测距配对中，有 3,491 个可用双侧 PDF。16–22 等各档的南北距离模数中位差绝对值低于 0.01 mag。到 22–23 等，522 对的北减南模数中位差升至 +0.092 mag，NMAD 为 0.408 mag，超过 0.05 mag 工作目标。最亮的 (r<16) 只有 16 对且信号跨不同亮端对象，模数中位差为 +0.078 mag。[最终通带](../../manifests/unified_sample_20261127/calibration/validation/final_photometric_residuals.csv) · [测距接缝](../../manifests/unified_sample_20261127/validation/independent_distance_seam.csv)

## 参考人口和模型

先按天空块和物理源拆分校准、训练、模型选择和最终验证，整团及两深场另保留为结构和深场验证。历史模型训练或校准身份有记录。训练主标签依次选高质量 Gaia 几何距离、同尺度的 SpecDis、SPDist。校准块中，SpecDis 和 SPDist 到 Gaia 的校准配对各有 10,430 和 6,064 个，来源模数分别减去 0.09349 和 0.10818 mag。扣除平移后的配对 NMAD 分别为 0.167 和 0.220 mag。光谱方法和共享观测会带来参考相关性，三列距离可用于一致性核对。[参考标尺](../../manifests/unified_sample_20261127/training/scales.json)

两个固定名册分别使用 291,181 和 1,000,000 个源，在相同的 3,503,399 个合格训练源上分层。对多维占据的 5,064 个光度与人口格，两种设计都恢复相同的分层计数，代表性名册严格嵌套在大样本内。使用同一族 QRF，在参考、开发星团 M5 和开发接缝上作一次选择。38,731 个源有两种开发预测且比较可用，预定综合损失分别为 0.63161 和 0.63273，取较小方案。M5 的 397 个开发低主序源，两方案都有约 +0.58 mag 的中位模数残差。增加这里的参考数量未消除该响应。[训练登记](../../manifests/unified_sample_20261127/training/complete.json) · [模型选择](../../manifests/unified_sample_20261127/model/freeze.json)

共同 QRF 估计所选参考人口的条件绝对星等分布。分层逆概率权重参与树分裂和叶直方图。逐源 128 个固定扰动传播原生通量的测量误差、去消光和通带变换、北天局部项及跨源相关的系数项。该概率分布含训练标签噪声、参考选择、有限颜色信息和物理分支重叠。单源 PDF 的宽度和参考区间验证不能分离这些成分。

## 统一误差和 PDF

独立参考样本有 85,693 个源，84,526 个获共同 QRF PDF。历史原生模型支持 81,882 个。按每组实际参考和三种方法共同支持比较，18–20 等 SpecDis 南／北的 QRF 相对距离 NMAD 为 17.28%／16.94%，简单颜色格为 18.30%／17.77%，历史原生模型为 19.38%／18.06%。Gaia 同一亮段上共同 QRF 超过历史南天模型的散布表现，北天略逊。20–21 等两个谱距通道的共同 QRF 相对 NMAD 约 28%–33%，在对应共同格中高于历史模型。三种方法的适用范围在暗端不同，同一对象比较保留共同分母。[匹配距离统计](../../manifests/unified_sample_20261127/validation/matched_distance_statistics.csv)

在 22–23 等，最终几何参照为零。18 个符合 SpecDis 源侧资格的参考中有一个获得共同模型 PDF。带符号 Gaia 预测 PIT 在 20–21、21–22、22–23 等分别有 5,694、2,889、90 个，落在中央 95% 之外的分数为 6.81%、6.78%、1.11%。最后一档只有一个尾部对象。光谱距离中心包含率、把参考误差折入区间的质量和观测空间 PIT 回答不同的问题。亮端得到约束的多数参考格不能推及整个暗端 S。[PDF 统计](../../manifests/unified_sample_20261127/validation/pdf_calibration.csv)

近于 1 kpc 的 Gaia 匹配锚点在固定三带半柱消光扰动下，(0.06leq E(B-V)<0.1) 的模数中位变化在北天为 −0.191、南天为 −0.184 mag。北天的名义中位残差由 +0.184 变为 +0.011 mag，南天由 +0.082 变为 −0.088 mag。这个配对结果量化了遮蔽对颜色和绝对星等条件分布的共同响应，并界定全柱敏感性；它不能给出逐源的真实尘埃比例。[前景半柱扰动](../../manifests/unified_sample_20261127/validation/foreground_full_column_response.csv)

## 深场和暗端

两场联合深测光提供约 9.63 GB 冻结的已发表 CLAUDS×HSC 输入。ELAIS-N1、E-COSMOS 分别有 47,893 和 48,434 个唯一配对。22–23 等分别有 14,162、13,781 个两侧 grz 可用配对。HSC 五带 MIST 主序形状匹配分别产生 4,183、5,070 个条件距离。两场几何锚点为零，独立带符号视差试验也未支持对条件 MIST 距离进行全场零点调整。亮恒星拟合 HSC 到原生 LS 的光度残差关系，在不同微天空块验证。深巡天形态与恒星模板标签提供紧致非恒星混入的可观测证据，有效分母限于深场实际交集。[ELAIS-N1](../../manifests/unified_sample_20261127/deep/ELAIS-N1/complete.json) · [E-COSMOS](../../manifests/unified_sample_20261127/deep/E-COSMOS/complete.json) · [Desprez et al.](https://doi.org/10.1051/0004-6361/202243363)

HACKS 自行在现有名单外，给 NGC 6362 补充 14 个 20–21 等、2 个 21–22 等相符成员。两团 22–23 等没有共距成员。CFIS 的已发布训练/测试表与 S 重合 30,773 个源，20–21 等只有两个，21–23 等没有。其训练/测试行角色未在发布表逐源标明。可检测的深场光度和形态到达了暗端，与逐源绝对距离的证据深度不同。[HACKS 交集](../../manifests/unified_sample_20261127/systems/hacks/same_sample_faint_coverage.csv) · [CFIS 交集](../../manifests/unified_sample_20261127/systems/cfis/coverage.csv)
