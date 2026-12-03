# 冻结输入与复现

Git 科学起点为 ea1699c821e1a1db6ae17a6389ab07d6b966299d。原 Fig02、Fig04 的渲染器来自 2400006758277ef47a36bec2314f77d89c538be4；本轮直接导入项目的 figures 函数以沿用 178 mm 面宽、STIX 字体、直方图、空间块区间、CMD 等密度线、面板及色条。规则、绘图表和新图均以独立版本保存。

NERSC 原样本、全量 PDF 和训练名册在 `/pscratch/sd/y/yunao/photdis_pipeline/data`。本轮完整逐源候选概率、成对身份和作业表在 `final_method_decision_20261203` 子目录；程序运行目录为 `/pscratch/sd/y/yunao/photdis_decision_20261203_code`。新产物依赖已冻结的 advisor、physical_priors、gaia_only 和 mixed_sky 四套缓存。仓库图表保留聚合数组和绘图用逐源量。完整数值预测在计算节点按照下列次序获得。

1. `./run.sh field_final.py development_fields` 与 `./run.sh field_final.py fixed_review_fields`。以 original_row 重排旧 W-C1 和旧 CM 的完整 PDF，逐对象核对 LS ID，使路由使用原 Q12；参考误差只卷积一次。范围内通过 W-C1 的源可能给原无支持对象增加 PDF。比较直接使用各自的交集。
2. `./clusters.sh`。由原成员表、独立成员概率、统一 S 和双身份排除恢复四团。逐星核对全部旧 r<21 验证源，并原样复用 C、旧 CM 和 W-C1；回收前次 cap 的预测。新经验量只在未缓存的 r<21 成员上计算，物理量只在未缓存的已知成员计算。物理批次使用原模板、校准和积分网格，384 人一批，可按 SHA-256 回执恢复。完整物理条件层使用原判据和各团外部信息。
3. `./run.sh boundary.py` 在冻结的观测域概率样本上测试阈值两侧；每箱按固定身份哈希抽至多 384 源，保留原抽样权重并校正本次抽取率。下侧验证 W-C1 的实际支持与原 coverage 缓存相同；上侧按发布规则回退。表中的变化为同一星在路由和原 C 之间的配对差。跨界两侧为不同实测样本，不能据此把所有天区的源数变化归因于路由。
4. `./run.sh audit_inputs.py`、`./run.sh denominators.py`、`./run.sh verify_predictions.py`。验证原模型参数、名册哈希、旧子名单的支持与原生完整 PDF、路由分支及全团概率归一。原始身份文件保存于 NERSC，每个直接比较配有设计权重和哈希。
5. 将紧凑 tables 同步至仓库的 manifests/final_method_decision_20261203。利用现有 Python 科学环境并将 src、scripts 加入 PYTHONPATH，运行 `terminal_tables.py`、`cap_replay.py`、`plates.py` 和 `overview.py`。两图集导出相同数据和坐标的 PDF 与 300 dpi PNG。full 视图保留各参考或系统实测的极值。位于中央显示范围之外的数量及趋势真实数值均可查到。
6. [运行与交付回执](../../manifests/final_method_decision_20261203/provenance.json) 把生成代码、紧凑数据、图片与作业账目绑定；阶段日志含每个计算任务的用时、CPU、峰值内存和 I/O。CPU 只按父作业计费一次。

固定空间复核用于本次重审。历史宽域与当前名册有交集，比较的有效层、配对分母和抽样权重随任务而变。原生 supported、实际路由、同时支持、具有有效参考及选定参考分别统计。支持数可以超过有参考数，某一渠道合格的源也可能在另一渠道出现。
