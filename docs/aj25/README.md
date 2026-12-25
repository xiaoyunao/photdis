# Photdis • AJ 最终验证，2026-12-25

[一页结论](selection_summary.pdf) · [GPT Pro 改稿说明及固定版本图表链接](GPT_Pro_handoff.md)

科学基准为 5e1d2972b71169014a78dacaa7ff71fbe785ac51。训练、模型、分片及原九幅图冻结。[事前协议](protocol.md) 在 8be94e20 登记，[开发后锁定](../../manifests/aj25/lock.json) 在 ae585a91，后续只格式化了早期脚本。空间留出使用既往看过的评价框，只评价本次规则的区域迁移。没有重新训练或预测。以下表均在 [manifests/aj25](../../manifests/aj25)。[英文目录说明和示例代码](release/README.md) 为待发布版本。

## 采用范围

限定用途。要求 DR11 PSF、有 PDF、18 ≤ R_COMMON < 20、中央 68% 半宽 ≤ 0.20 倍中位距离。exact.csv 的 both 行给出 60,542,266 → 59,660,064 → 42,026,834。最后一组有 28,286,999 份采用红外颜色，排除多峰不再减少。只对类似、有足够参考的矮星主导人群报告统计表现。

|保留区参考|筛后 N|中位相对偏差及 95% 区间 (%)|稳健散布 (%)|严重尾率 (%)|同保留率亮度 / 信噪比尾率 (%)|
|---|---:|---|---:|---:|---:|
|SpecDis|6358|+0.23 [−0.79,1.27]|10.98|1.51|3.16 / 4.08|
|SPDist|5030|+4.09 [3.03,5.38]|11.72|1.42|4.58 / 5.77|
|Gaia|2653|+4.29 [2.85,6.04]|12.96|2.41|2.23 / 3.15|

三个渠道点估计达到预定条件。两个偏差区间跨过 5%。相同加权保留率下光谱两渠道的严重尾率相对亮度分别下降 1.65 和 3.16 个百分点，95% 区间为 1.12–2.12 和 2.65–3.67。相对信噪比分别下降 2.57 和 4.36 个百分点。Gaia 两种差异都不确定。保留约八成普通矮星，贫金属矮星仅三到四成。筛后巨星仍有 53/90 与 91/101 严重偏离。两光谱参考和 Gaia 可能共享对象或校准信息，禁止合并人数或误当独立真值。

20–21 等开发规则均未过线，固定宽度仍有约 22–26% 散布。21–23 等有 130,258,981 份 PDF，占 48.95%。21–22 等保留区的 SpecDis、SPDist、Gaia 有效参照分别 13、9、1，宽度筛后 2、1、1。22–23 等三者均无。不能用窄 PDF、深场形态或外推填补验证。亮档候选在粗颜色、星等、南北和红外联合格有较多光谱对照，但在有筛后光谱参照的保留天区块中仅约 5.56% 的设计权重。块内同一对象和同一联合格不能据此保证。

## 证据与统计定义

* replay.csv 重现 v4 验证六行。85,693 唯一源中 84,310 有支持，按 42/43 整块拆分，同源跨参考同组。训练与画图的用途见原 source_correspondence.csv。15,000 个固定场源只供既有展示和配对分析。34,045 名成员与 262 个 GD-1 成员独立于选规则。所有进入本轮的科学名册均有明确 PSF，未发现非 PSF 或缺失类型，出现即终止。development.csv 保存七种简单规则与基线。
* review.csv 的 all 表示参照中有 PDF，w20 表示宽度筛选，rejected 为其补集。bright、sn 在每个渠道及星等内按加权入选总量截取，边界可为部分权重。paired.csv 为同一组天区重抽下的差，方向为宽度减对照。保留率分母是相同组内有支持者，tail_n 和 n 是原始人数，tail 是加权比例。bad_rejected 和 good_lost 分别条件于原来距模误差绝对值大于 1 和不超过 1 mag。bias_d 是相对残差中位数，scatter 是 1.4826 倍加权中位绝对偏差。ESS 为权重和平方除以权重平方和。区间按整块重抽 384 次，固定已选阈值、对照和权重，至少 350 个有限重抽值才报告。sparse 标记有效量低于 30 或不足 5 块。空白为证据不足。
* center68/95 衡量参考中心落在区间内的比例。predictive68/95 衡量卷积参考误差后概率积分变换的中心覆盖。parallax.csv 包含有符号视差和精度选择结果。coverage.csv、distributions.csv 分开衡量颜色等可观测条件、天区及交集。目标分母来自 275,757 源的概率框，至少五名参照才计入有支持的联合格。estimated.csv 的 18–20 等估算 39.494 百万 [35.750,42.517]，最终引用全量 FITS 汇总。crosscheck.csv 检查缓存与发布字段，两个框共 361,450 行的判定完全一致。
* clusters.csv、gd1.csv、deep.csv 中宽度单项仅供迁移压力测试，不强加 18–20 等窗口。下主序仅保留 1.43%–29.98%，正偏仍在。GD-1 宽度筛后 33/262，32 个中位数落在 5–10 kpc，10 个在轨迹 ±10% 内。深场按可用形态及紧致源模板分别计分母。
* migration.csv 含全历史与保留块，full 含无支持对象，width 和 width18_20 分开。采用原参考概率与权重，固定零点和匹配权重，在同次空间重抽直接求比。历史近端贫金属与普通矮星向 5–10 kpc 迁移的比为 8.39 和 5.93。限制参考中位数小于 2 kpc，再以 0.5 等亮度和 0.2 等颜色格匹配，每格两类各至少五人，以较小的加权近距质量为共同权重。比值降至 1.79 [0.93,3.38] 和 2.22 [1.39,3.56]。贫金属近距权重仅保留 38% 和 64%，普通矮星重叠更低。亮档宽度子样本贫金属近端 ESS 约 10，保留块无合格匹配格。其大比值不足以支持推断。以上均不测量全天污染率或金属丰度因果作用。

## 图及复核

原始底表均在 manifests/final_catalogue_20261208。图 4 使用 manuscript_physical_pairs.csv 中同源比较及空间或成员区间，覆盖率保留在表内。图 5 使用 prior_source_response.csv.gz 和 prior_examples.csv/npz，marginals.csv 给出单项超阈值率。跨情景联合事件逐源取并集，43.3% 和宽星族下主导重力分支交换 0.81% 属于不同事件。图 6 使用 distance_selection_matrices.npz 和 distance_selection_response.csv，逐列含无支持行，反向组成另算。A1 使用 FigA1_sky_footprint.npz 和 distance_layers.csv。sky.csv 核对面积、饱和、零面积遗漏及积分。三层共色标便于比较，母样本另列以判断成像足迹。保留四图。原星团图文件名中的 Fig04 仍对应正文图 3。

在完整仓库根目录执行下列命令。需要 Python 3、NumPy、SciPy、pandas、Astropy、healpy、Matplotlib、Pillow 和 PyMuPDF。第一条只核对紧凑结果与原始 70 项交付摘要。其余为重新渲染，在独立副本中执行。

~~~sh
python scripts/aj25/validate.py
python scripts/aj25/plots.py
python scripts/aj25/compare.py .
python scripts/aj25/release.py
~~~

内部复现使用既有授权数据。P 指向包含 data 和 reports 的项目镜像，两个真实示例放在单独的示例根目录。先在共享计算资源中用 12 月 8 日的运行环境，将 cache.py 和 scan.py 放到项目 reports/aj25 下，以 science_closeout_20261208 脚本目录加入 PYTHONPATH。cache.py 读取预测和选择函数，不预测。scan.py 在锁定及概率估算后才运行，逐片核对 FITS SHA 和对应 NPZ 尺寸，用同一冻结布局，抽核两片标准读取。只保存汇总及已有名册的匹配。以下为历史执行顺序，禁止用复现结果调参。

~~~sh
export P=/path/to/authorized/mirror
python scripts/aj25/check.py /path/to/two-examples
python scripts/aj25/p0.py
python scripts/aj25/count.py
python scripts/aj25/review.py
python scripts/aj25/migration.py
# After the allocated scan, synchronize counts.npy and joined.npy into reports/aj25
python scripts/aj25/external.py
~~~

实际回读 15,236 行、13,611 份 PDF，四种路由均覆盖。readback.csv 保存最大误差。全量 NPZ 本次沿用原始审计，仅两对示例再次验证内容摘要。release/SHA256SUMS 的相对路径以正式目录为根。现阶段只完成内部验收，尚无公开存档或 DOI。
