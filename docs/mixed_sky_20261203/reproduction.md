# 复现与数据粒度

科学基线为 `d7125fb37b20c2b790be66a37081230bb0fcdc42`。本轮工作树与生产目录独立。下列路径位于 Perlmutter。

| 位置 | 内容 |
|---|---|
| `/pscratch/sd/y/yunao/photdis_pipeline/data/mixed_sky_20261203` | 本轮训练、预测、树叶、身份及统计 |
| `/pscratch/sd/y/yunao/photdis_mixed_sky_20261203_code` | 本轮程序、计算节点运行入口及 Slurm 日志 |
| `/pscratch/sd/y/yunao/photdis_pipeline/data/gaia_only_comparison_20261203` | 输入 Gaia 全池与开发、固定复核、暗端及深场名册 |
| `/pscratch/sd/y/yunao/photdis_gaia_20261203_code/base_beb84e21` | 冻结的光谱标尺、测光变换、评分及物理模型程序 |

在计算节点运行。新目录的 `rosters/training.npz` 前 6,493,337 行与 Gaia10 训练名册同序，包括 LS/Gaia 身份、共同测光、距模标签及其误差。随后追加合格光谱独有源。来源 0/1/2 分别指 Gaia、SpecDis、SPDist。各源单位权重。每个模型的 JSON 回执绑定训练身份和目标数组；其余完整资格、误差和排除条件见名册回执。训练采用中心测光及标签。应用在原始通量空间作 128 次 Sobol 抽样，同一次实现决定输入和距模换算。参考误差在计算观测评分时卷积一次。经验模型的方向作为固定输入传入每次测光抽样，使用对应父模型的测光支持判据。

`predictions/<role>/<model>.npz` 保存完整 LS ID 名单和布尔支持标记；`row` 给出有距离分布的名册行。`mu` 为五个距模分位数，`mu_edges` 和 `mass` 为逐源距模边界和每格概率质量。方向模型与各自父模型的 `row` 逐一比对。GD-1 的 262 名成员保留 thin/cocoon、流经度及轨迹参考距模。原训练排除全部已知成员；另按是否整个空间块留出提供流的检验。星团已有整团排除。开发系统先评估；固定场星、固定星团已在前期工作中使用。

`leaf_members/<model>-tree*.npz` 保存每个目标的叶节点、按叶分组的行号、起点和人数。训练行号指向原 Gaia 名册。每个成员在一棵树中的权重为 1/(128 × 该叶人数)。同一训练星可在多棵树中贡献。成员重构采用中心测光，与最终边缘化的距离 PDF 分别交付。64 个近邻来自该模型在训练集上标准化的特征空间。诊断对象由已知结果选出，适用于归因；总体比例由固定场和已知团成员的独立分母给出。

`*_pairs.npz` 保存每一对照的名册行号、公用权重和天区块。场星的主评分在共同源数至少 32 的参考渠道 × 南北 × 星族 × 星等单元间等权平均。对象设计权重和 Gaia 条件视差评分独立列出。成对空间块重抽 384 次。光度人口与视星等交互作用使用四个实验模型的同一交集计算。相对稳健散布为 1.4826 倍加权 MAD，严重错误为逐源距模中位数偏离外部参考超过 1 mag。团距误差对团内成员共同抽取。GD-1 使用轨迹距模 ±0.5 mag 的窗口；其轨迹没有逐源高斯尺度误差，因此交付窗口概率和点估计恢复比例。

同一方向以三维单位向量表示。角距离诊断采用目标到第十颗训练星的球面距离，与训练内确定性抽样的 32,768 颗星的第十颗其他近邻比较。受支持的评价名单由测光确定；角距离超出训练第 99 百分位的源另有标记。接缝检验固定测光和纬度，通过同一组 256 个或更少的已支持对象做成对预测，报告跨越各经线的距角与名义 PDF 总变差。整数 `max_features=1` 使三个新增方向特征也改变了可供每次树分裂选择的特征比例。

算子依次为 `prepare.py`、`mechanism.py`、`evaluation.py cache`、`base_bundle.sh`、`sky_bundle.sh`、`validate.py`。固定模型与预测带内容哈希，成功步骤可复用。各角色评估、已知系统分析、绘图底表和方向覆盖在同一套运行环境内执行。源码见[本轮程序](../../scripts/mixed_sky_20261203)。本地从紧凑底表运行 `lineage.py`、`compact.py` 和 `plates.py`。科学图沿用既有字体、颜色、PDF 与 300 dpi PNG 导出规范。

补充生产和物理对照分别运行 `evaluation.py auxiliary development_fields`、`evaluation.py auxiliary fixed_review_fields`。两套源身份和权重可由 `delivery.py <本实验 NERSC 数据目录或含两份 auxiliary_*_pairs.npz 的本地目录>` 对照评分底表重新验算。四个拟合、八个评价角色的 32 份预测共有 97,130 条受支持的源–模型–角色记录，逐条核验非负、归一、身份顺序、分位数顺序及内容哈希。[模型和 PDF 验证](../../manifests/mixed_sky_20261203/validation.json) · [分角色哈希](../../manifests/mixed_sky_20261203/prediction_manifest.csv)

三个实际计算作业均为 COMPLETED 0:0，另有三次排队申请在占用资源前撤回。共分配 23.772 逻辑核时，实际 CPU 6.121 小时，利用率 25.75%；上轮分别为 41.255、5.626 小时。父作业只计算一次，步骤和单程序的内存及 I/O 单列。62500 MiB 级内存需求集中于方向阶段；实际值见逐步账目。[父作业](../../manifests/mixed_sky_20261203/resource_usage.csv) · [Slurm 步骤](../../manifests/mixed_sky_20261203/resource_steps.csv) · [分命令耗时和 RSS](../../manifests/mixed_sky_20261203/execution_stages.csv)
