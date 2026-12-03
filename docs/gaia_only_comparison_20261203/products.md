# 数据与复现入口

名册冻结分配 62465458 于北京时间 2026-12-03 10:18:58 结束。每次拟合使用该回执的 SHA-256。成对身份登记先于新评分。

本轮 NERSC 输出位于 `/pscratch/sd/y/yunao/photdis_pipeline/data/gaia_only_comparison_20261203`。实验代码工作目录为 `/pscratch/sd/y/yunao/photdis_gaia_20261203_code`，其中 `base_beb84e21` 取自科学基线的 git archive。进程从指定 checkout 导入旧的颜色、视差与评分函数。光学输入、旧经验 PDF 和物理网格保持各自的来源回执。

| 位置 | 内容和粒度 |
|---|---|
| `gaia_index.npz`、`sweeps/` | 带资格或位置异常的 Gaia 键索引；逐原生 sweep 的光学、W1/W2 和身份投影 |
| `positions.npz` | 旧 1.5″ 位置异常逐源记录，含两端历元、自行和传播前后角距 |
| `rosters/training.npz` | 完整 10σ 训练角色；20σ 与可靠 W1 子池可由相应列直接取出 |
| `rosters/<role>.npz` | 固定角色身份、抽样权重、观测量及重算的 Gaia 几何资格 |
| `gaia_labels/<role>.npz` | 按冻结行序写出 LS/Gaia 身份、10σ/20σ 几何资格和有效视差误差（mas） |
| `models/<model>.joblib`、同名 JSON | 森林、训练身份、光度直方图、支持域与哈希 |
| `predictions/<role>/<model>.npz` | 完整父名册的 `ls_id`、`TYPE`、`asked`、`supported` 等状态；`row` 将有效的 `mu`、`mu_edges`、`mass` 对回名册 |
| `pairs/` | 每一成对比较的源行、身份和权重哈希、合格评分单元 |
| `bright/<ls_id>.npz` | G、星团人口配银河空间测度和 K 的阶段×光度×距模联合质量，稀疏索引对应文件中的轴定义 |
| `footprint_support.npz` | 全足迹概率样本的光学与 W1 资格、路由及设计权重 |
| `tables/` | 按角色分开的统计、紧凑绘图数据和验收回执 |
| `accounting/`、代码目录中 `*.log` | 原始 Slurm 账目、逐作业 CPU、内存与输入输出记录 |

新经验 PDF 的 `mu` 单位为 mag，五列依次为 2.5%、16%、50%、84%、97.5% 分位。`mass` 是每个箱内的概率质量，与每源 `mu_edges` 配对。几何参考身份使用 int64 Gaia DR3 source_id，观测身份使用 int64 LS ls_id。大整数 ID 应以整数或字符串读取。距模转为 kpc 使用 `10**((mu-10)/5)`。

按 `project_tiles.py`、`sweeps.py`、`freeze.py` 的顺序建名册。各个 `model_job.sh` 先拟合一个模型，随后使用其已保存的模型预测各角色。`pairs.py` 在打开新评分前固定成对样本。`paired_evaluation.py`、`census.py`、`footprint.py` 和 `bright.py` 分别处理参考比较、训练覆盖、全足迹路由及 M30 阶段。`delivery.py` 核对同一训练池的身份和标签哈希，核对实际评分单元并合并底表。`plates.py` 接收底表目录和图件输出目录。计算在 Slurm 分配的 CPU 节点上运行。

对四团已保存的 C10、CM10 和历史 CM 运行 `cluster_luminosity.py`，可重建同成员的有效绝对星等与近距概率。用 `coverage_standardization.py <底表目录>` 将南北及星等分布还原到已知母样本。原始 Slurm 导出位于 `accounting/experiment.psv`，可用 `resource_usage.py <原始PSV> <底表目录> --logs <代码工作目录>` 重建资源表。W1 分配 62466502 中的模型与 census 均由逐文件回执验证；该父作业的非零退出来源见[资源审计](resource_audit.md)。
