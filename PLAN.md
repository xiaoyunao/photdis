# PLAN

## 2026-12-26 — AJ v11 暗端检验

[交接 prompt](docs/aj28/GPT_Pro_prompt.md)和[结果](docs/aj28/GPT_handoff.md)已就绪。科学提交 47c4b006 已在独立分支公开，取代此前仅限本地审阅的交付状态。保留原红矮星范围，单独评估变星候选的适用性。未发布逐源目录，暂无后续计算。

## 2026-12-26 — AJ v8 定向核查

[AJ v8 交接](docs/aj26/GPT_handoff.md)和[公开 QA](docs/aj26/README.md)已就绪。基准 719e7999 不变。区域复核、先验、RVS、六组深场网格和两场分母已复现。ELAIS-N1 单带标记与公式有差异，E-COSMOS 原始拟合复算未完成。预算内结束，无在途任务。由作者和 GPT Pro 判断候选 Figure 8 并处理稿件。无自动续算、清理或发布星表。

## 2026-12-25 — AJ 科学验收

[交接和图表入口](docs/aj25/GPT_Pro_handoff.md)。1e271969 科学资料已同步到独立 GitHub 分支，完整星表仍未发布。

已完成两地只读盘点、空间复核、迁移与外部检验、精确计数、四图重绘、目录读回和独立样张打包。[科学判断与复现](docs/aj25/README.md)。冻结规则和结果，仅限定用途。作者与 GPT Pro 合稿，核实长期备份和公开存档授权后再更新可用性声明。无在途科学作业。禁止自动重跑、清理、上传或投稿。

## 2026-12-12 — NERSC 存储清理已结束

项目实际释放 566.796 GB。最终目录、模型、论文图表及逐源复现依赖通过前后核验。旧版全量 PDF 和 11 月 30 日 FITS 已退役，保留旧回执及两个示例。清理记录在 NERSC `reports/storage_cleanup_20261212/`，科学工作继续沿用已验收的最终目录。

## 2026-12-11 — 最终经验目录和论文图包已验收

1,730 对 FITS/NPZ 完成。293,399,980 个 PSF 点源，266,101,366 个有 PDF，83,095,757 个 PDF 使用合格 3.4 μm 颜色。八个距离层、南北及观测星等支持、字段与来源对照均由最终目录审计给出。九幅论文图渲染复核并发布，下一步由 GPT Pro 使用最终证据正式改稿。[最终目录与图表](docs/final_catalogue_20261208/README.md)

### 已闭合的执行计划

- 以 884cf0b0 为科学基准和新工作树。用已保存的三个 sweep 核验 FITS 路由、分位数、多峰定义、层概率、原生 W1 和缺失语义，再生产 1,730 个冻结 sweep，每片保留完整 NPZ 和带原行索引的 FITS。
- 每片同时生成精确星等和颜色格支持、八层积分与硬分层、原 NSIDE=64 天图。独立依赖作业核验全部分片的 SHA、归属、人数、PDF 与分层概率闭合。
- 整理既有验证、HSC、迁移和 P1，按指定同分支机制更新 P2。最终出图使用实际全量天图及精确支持格。交付正式 PDF/PNG、底表、LaTeX 数值表、来源和资源回执，交作者侧完成论文。


## 2026-12-08 — 最终科学收尾

- 冻结经验颜色主线，完成 85,693 独立参考框、275,757 应用概率样本、接缝、262 名 GD-1 已知成员和距离层迁移。物理比较复用固定场及四团；1,024 源联合核量化固定似然的四情景响应。
- P1/P2、最终 A 迁移图、论文科学替换清单及两种距离预测的适用范围已交付。以四团外部共距结果支撑尺度，GD-1 作为附录距离窗口检验。
- 现有全量目录仍对应旧光学模型。本轮小批生产回放和磁盘分批等价检查完成。下一科学里程碑是按用户指示单独执行 1,730 个 sweep 的最终 A 更新并填入精确总量。[科学报告](docs/science_closeout_20261208/README.md) · [全量更新计划](docs/science_closeout_20261208/production.md)


## 2026-12-03 — 三组距离结果和六张科学图

1. 恢复 15,000 固定场和 34,045 四团成员。重新核对混合代表名册 grz 信噪比、历史 IPW、Gaia 全池名册、统一 W1 资格和双身份独立性。
2. A 只拟合必要的颜色森林，C 复用两套全 Gaia 森林；B 采用同版 MIST WISE 通量、冻结先验及开发锚点，验证四通带数值与原三带结果。
3. 完成冻结验证预测、同星统计与六张独立科学图。按实际距离分布检查场星、星团与覆盖，更新简短科学交接和资源账目。

已完成六张独立科学图、四团和固定场逐源 PDF、同星统计与选型。广域距离优先 A；B 用于检验星族先验影响。固定场上的 B 和 C 低于 A；四团中 B 的下主序偏差及团距窗口均改善。后续由作者评议论文表述。[三组结果与六图](docs/three_results_20261203/README.md)

六图已按作者指定的固定距离窗口与残差范围重绘。星团 CMD 共用色标并采用 6.5 mag 的纵轴跨度，下排仍显示完整团成员残差。图注明确展示截取和统计分母。

## 2026-12-03 — 统一参考人口与方向检验

- 以 d7125fb 为起点，依次完成缓存比较与叶成员机制、统一混合池与四格对照，随后检验天球方向、空间外推与独立已知系统。沿用母样本、支持定义和采用条件。验证针对实际身份、全 PDF、冻结名单、误差及资源台账。
- 四项拟合、八角色的完整 PDF、方向外推和接缝、六项附加缓存对照、三组科学图和资源核验均已交付。保留生产颜色模型；由作者决定论文如何呈现参考选择与方向失效。见[科学交接](docs/mixed_sky_20261203/README.md)。


## 2026-12-03 Gaia-only 光度标尺比较（完成）

依据 `beb84e21` 和 12 月 3 日 GPT Pro 任务稿，保留原生产目录。以下六项里程碑已验收。

1. 导出 Slurm 14 天父/步骤账目，按 WorkDir 归属；实测少核吞吐，记录内存与失败成本。
2. 由完整 Gaia tile 视差和母样本原生测光重建 10/15/20σ、独立 W1 资格及空间角色。核对 1,114 个位置异常、两种 ID、系统和预留身份；汇总颜色–光度分布及历史分母。
3. 在读取新误差前冻结评价名册、概率、合格单元定义、训练支持判据和补充规则。六个全池单位权重森林共用规定的配对身份，沿用联合 128 次测光抽样。
4. 在同星域完成八项对照、Gaia 几何及有符号检验、独立光谱渠道、四个评价团、两个深场、真实暗端及 W1 回退。以 384 次配对重抽、删一天区和重点层门槛决定采用范围。
5. 对 M30 亮端恢复演化阶段与光度、距模的联合分布，复算边缘并与冻结分布核对。
6. 交付三组科学图和底表、科学评估、采用决定和资源审计；核验后同步 GitHub。大文件存 NERSC，论文由 GPT Pro 撰写。

名册已完成双身份排重和冻结。固定评价满足 10–20σ 样本门槛。六个全池模型均已完成；同源对照、四团、真实 21–23 等暗端、图件与资源审计见[科学交接](docs/gaia_only_comparison_20261203/README.md)。保留生产目录，作者决定论文中如何呈现参考人口选择及应用域。

## 显式物理先验与真实暗端 · 2026-12-02 完成

c7b6675a 的物理先验复核完成。通用 G 未通过场星升级条件，H 的远巨星收益伴随普通近星的远指派。四团 K 均达到相对 CM 的预定目标，6,000 个真实暗端源的加权情景敏感份额为 19.3%。两个深场的额外通量预测和三幅科学图已交付。适用范围与采用决定交作者。详细数字、剩余距离锚点限制及源数据入口见 [科学交接](docs/physical_priors_20261202/README.md)。

## 冻结候选对生产距离的比较 · 2026-12-02 完成

开发和已打开的固定评价上，CM、Q12 W-C1 与两条 WISE 路由分别相对生产通过全局主分数和两个重点层判据。五模型同星比较中 W-C1 对 CM 未通过 20–21 等的尾率代价。作者可优先审议保留全部既有回退支持的 R_prod，以及改善暗端、星团偏差的 CM。适用范围为观测 r<21；目录版本和稿件由作者决定。[科学结论与复现](docs/advisor_production_comparison_20261201/README.md) · [分层决策](manifests/advisor_production_comparison_20261201/decision.json)

## 导师问题整合实验与投稿前收尾 · 2026-12-01 完成

[科学结论](docs/advisor_comparison_20261201/scientific_summary.md) · [作者交接](docs/advisor_comparison_20261201/author_handoff.md) · [两幅图与底表](figures/advisor_comparison_20261201/README.md) · [纯科学验收](manifests/advisor_comparison_20261201/scientific_verification.json)。19 个固定拟合、两项开发区触发的扩展、固定留出场星和四个星团比较全部完成。18 项本地测试及 NERSC 的 38 个角色×模型产品、1,777,346 行 PDF、32 项统计产物和两幅图校验通过。

建议继续以 C 为生产基准。名义 CM 改善了暗端与星团的偏差，四次配对的训练观测扰动削弱它的增量。Q12 中的 W1 适合作为独立候选，W1-only 证据在开发区和固定复核间有分歧。固定盘、晕的结果用于说明双向迁移。HUGS 修正、HSC 暗端分箱和 293,399,980 源的真实目录读回已交付。作者决定下一次稿件的图件位置、实验解释及数据托管安排。

## 生产距离 FITS 逐 sweep 导出 · 2026-11-30 完成

从 Final v2 使用的冻结 DR11 主表和距离摘要生成独立 FITS 目录。逐片核对观测与预测身份、按距模分位点换算 \(d_{16}, d_{50}, d_{84}\)，保留 0/1/2 状态。验收条件为 1,730 个直接可读的 FITS、293,399,980 行、271,296,776 行有距离、每片校验通过、各状态计数与生产回执一致。NERSC 作业 62283098 完成 0:0。成品直接位于 data/20261130，共 58.7 GB。[读取与列说明](docs/unified_sample_20261127/distance_fits_20261130.md)

## Final v2 科学与图件修订 · 2026-11-29 完成

[科学结果](docs/photdis_final_v2/README.md) · [七组正文图及两组附录图](figures/photdis_final_v2/README.md) · [证据回执](manifests/photdis_final_v2/README.md)。统一参考尺度和条件 LF，核验 3 团远距锚点及低光度难例，重绘并编译 Final v2。保持冻结合并模型和全量目录。候选重训进入条件未通过，三团未达到暗端续图门槛。交付完成后由作者处理投稿元数据及科学表述定稿。

## 冻结目录后的科学收尾 · 2026-11-29 完成

以 `270f69dd`、Pro 最新审查和[任务稿](docs/scientific_closeout_20261129/author_scope.txt)为准。保持 S、北转南标定、共同 QRF 和逐源产品冻结。科学统计与论文图在独立目录交付。

1. A 复用最终盲名册，补齐加权条件误差、两种参考尺度、公开同星基准、天空块区间及暗端视差灵敏度。
2. B 用原深场角色检验较宽尺度范围及形态分母，复核极低光度尾、共距原始成员、GD-1 分组与南北暗端接缝。
3. C 对原三种 LF 情景计算按族群的双向迁移、四种定义、区间、权重作用和实际支持。
4. D 用审计通过的底表统一绘制七组正文图和最多三组附录图，提供英文图注、中文科学判断和交给 Pro 的逐节证据。

验收覆盖冻结哈希、参考同星分母、块数、稳健性、178 mm PDF 目检和 GitHub/NERSC 同步。已建立[科学收尾交付入口](docs/scientific_closeout_20261129/README.md)，包括中文判断、九组图和 Pro 改稿证据。保留 HSC 两场的不同留出结论、暗端接缝、低光度分支偏差和 GD-1 窄窗恢复限制。论文正文由 GPT Pro 处理。

## 统一观测样本与距离标尺 · 2026-11-29 完成

[当前科学入口、冻结观测定义与验收台账](docs/unified_sample_20261127/README.md) · [作者任务稿](docs/unified_sample_20261127/author_scope.txt)。目标是同一全天低消光 DR11 `grz` PSF 样本、同一南北标尺和完整的条件误差、深场、人口响应及结构验证。

1. 原生两侧提取和真实数据试跑，验证发布编号、行数守恒、北南归属和共同观测星等边界。
2. 同星校准、共同参考资格与空间角色，比较两个固定训练规模，冻结单一 QRF 和传播实现。
3. 统一误差/PDF、三个 LF 人口情景、两个 CLAUDS×HSC 深场、共距序列和 GD-1。
4. 一次冻结生产，核对每个 S 对象的推断状态及 PDF，提供样式锁定图件、紧凑证据、综合结论及论文修改依据。

全量生产和验收完成。48 批、1,730 个原生分片保存 293,399,980 个唯一源和 271,296,776 个完整 PDF。交付作业 `62134868` 的全量目录审核和结构复放通过。原绘图步骤的坐标数组形状已修复，`62201548` 在原审计产物上重绘 F01–F08，通过单页英文、300 dpi、样式和底表哈希核验。交付包含[中文综合判断](docs/unified_sample_20261127/assessment.md)、[论文修改依据](docs/unified_sample_20261127/manuscript_evidence.md)及[最终运行清单](manifests/unified_sample_20261127/production/jobs.json)。

保留 22–23 等接缝超过工作目标、两深场缺乏绝对距离锚点、低光度近邻分支失败、巨星向近层迁移及 GD-1 窄轨迹质量低的实际结果。论文正文的统一修改由作者决定。

## Publication v9 — handoff complete 2026-11-25

The review package is publication_closeout_v9/README.md. Existing NERSC 3-final.1 core FITS and full NPZ files have actual byte/row/path inventories and frozen checksums. Real 70-source example and area linkage pass. All 11 v9 PDF sources and scientific inputs are traced; five exact v8 portable display-composition scripts remain unavailable and are explicitly recorded, with original PDFs and recovered science arrays retained.

Next author decisions are public hosting/account/space (roughly 227 GB source tree), license, final release identifier and manuscript availability URL/DOI. At upload, verify content checksums and repeat a real public download/lookup. No external deposit was authorized. Further deep/chemical/high-dust/population inference remains separately scoped scientific work.

## Scientific closeout 2026-11-20 — integrated WP-A through WP-E

The Pro work package is closed at the evidence level. The catalogue, 2.28M core and CMD display have separate source and area definitions. Retain the frozen production QRF. In the primary reference group at 18–20 mag and 2–5 kpc, Photdis has measured same-star scatter gains. The magnitude trend of old lower-MS offsets is present in the routed training luminosities and same-label empirical control. The signed Gaia samples constrain global shifts in individual 20–22 mag fields and have heterogeneous responses. The common-support nine-field extinction analysis preserves reversals, map coverage and sample losses. GD-1 members show direct broad-bin leakage and poor recovery in a narrow distance window even with a nearly unbiased overall median scale.

[Science report](docs/science_closeout_20261120/report.md), [ten figure groups](docs/science_closeout_20261120/figures.md), [scope](manifests/science_closeout_20261120/science_scope.csv) and [decisions](manifests/science_closeout_20261120/science_decisions.csv) define the handoff. Prioritize the catalogue and its validated applications in the manuscript. Public data access, field definitions and version references are manuscript-release work. Any broader population or deep/high-dust calibration needs independently anchored data with usable phase and environmental coverage. No new model or full catalogue run follows.

## Cluster CMD depth 2026-11-20 — scientific experiment complete

Review a3ab0832 on the immutable faint-signed roster. Recovered 20,875 native PSFs and exact archived QRF statistics, and fit same-star fixed external MIST and M5/M30 ridge comparisons. NGC 6362 and M55 bright/faint lower-sequence offsets differ by 0.17–0.18 mag. Outer low-crowding medians remain +0.62/+0.84 mag. Their lower-sequence bias also persists on common CMD cells. The strict optical compound arm contains 1/5 stars and no common cells, so its preregistered threshold is unsupported. NGC 6723 is secondary. The independent CMD relation improves paired scale and CRPS and retains interval undercoverage in some strata.

Next science is a training-population support and branch-mass audit in the overlapping lower sequence. The production distance model is retained. Compact results in manifests/cluster_depth_20261120, methods in docs/cluster_depth_20261120.

## Faint signed Gaia 2026-11-20 — scientific experiment completed

Review 3beaa71f at fcd59ee9. Two fields and 12,727 frozen PSFs scored with the same weak selection and signed parallax likelihood. Null rates pass, while ±0.10 mag power is insufficient in both magnitude bins. The registered gate leaves all nine-field expansions closed. The 3,054 archived bright stars have only partial covariate overlap and no independent phase labels. L224, L240 and M249 retain dust-response differences in the shared cells.

NGC 6362, NGC 6723 and M55 all passed the fixed native-member gate. On the adopted independent W1 RR Lyrae scale, 2,780 faint lower-sequence proxies across the three systems have positive group median biases of +0.61 to +0.89 mag. This group result is retained across the declared zero-point sensitivity. Future work would diagnose luminosity/phase and photometric support in these fixed systems. No production calibration is supported. Science report and compact tables in manifests/faint_signed_20261120, methods in docs/faint_signed_20261120.

## Independent extinction transfer 2026-11-20 — scientific experiment completed

Review ca01b642 and base 6c5cc2c7. Three registered apertures, immutable pre-outcome roster of 1,500 TYPE=PSF, paired A/B/C and Gaia-input diagnosis, archived L219 replay, nine-aperture faint inventory. 1,363 objects scored at shared map support. Allocation 61624582 was returned after completion. L224 and mid-latitude M249 pass. L032 worsens. The study-level two-low-latitude transfer criterion fails. The beneficial signal is strongest in bright 0.5–2 kpc conservative dwarf proxies. L219 has 198/500 converged, 188 common, with separate initial mass, color support, updated mass and step-limit causes.

Deliverables in manifests/environment_transfer_20261120 and docs/environment_transfer_20261120/methods.md. No production change follows. Candidate next science is signed-Gaia forward scoring at 20≤r<22 with frozen selection, paired observable-space predictions and effective spatial uncertainty. 22≤r<23 and independent 5–10 kpc distances remain unsupported in these apertures. Joint distance–dust fitting requires an independent way to distinguish dust from luminosity-branch errors.

## Environment feasibility 2026-11-20 — completed

Follow the complete review 613e204c. Six fixed native DECam fields from existing imaging coverage, frozen QRF and working selection. Count parent, precision, support and reference losses. Score actual Gaia and spectroscopic subsets separately, compare overlapping populations and run same-source 2D/Bayestar19 sensitivities with equal distance support plus reference-free iteration. Assess 0.10 mag resolution with spatial bootstrap. Preserve V8, production, RGB and unopened cluster candidates. Deliver reproducible tables, style-locked plots and bounded scope.

Actual outcome and scope in manifests/environment_20261120/README.md. Two low-latitude fields exhibit reproducible scale shifts and partial 3D dust repair. Extreme dust, crowding, r>=20 and 5–10 kpc lack a reliable generalization. Three Pal5 plots and all compact tables verified. Science evidence bd8c6820 verified on local, GitHub and canonical NERSC. Allocation 61621590 completed 0:0 and was returned with no queue entry.

## Native luminosity2026-11-19 — completed

Full v8prompt/reviewb790c69f executed in native_luminosity_20261119. One E gray
mapping only;933PSFs,525M5calibration members,2folds and771actual point/refits.
M5 CV lowerMS/TO biases+0.058/-0.006mag pass the registered point target;
M30+0.176/-0.252 and M13+0.121/-0.157 fail both-phase transfer. Gains versus
originalE retained, QRF still better on turnoff full-distribution metrics.
Two-parameter hypothesis is insufficient for universal old-population calibration.
M5gate passes, both external gates fail; two real candidate inventories delivered,
no new system residual opened. Three fixed QRF tails retained after evidence audit.
See manifests/native_luminosity_20261119/{README,science_decisions,methods,figures}.md.

Five English Pal5/v3.8 PNG/PDF plates in threegroups,933source states/3147forecast
rows, full private PDFs and shareddraws preserved.42actual-source numerical checks,
5math tests in both runtimes, oldv3.8pixels,77bound outputs and16source files,
5exact native-runtime portable redraws and all5PDFpages visually checked.
Production87069408, old fivecontrols/score tables and allskyproducts unchanged;
no manuscript or agents. Science evidence830f6632matches local/GitHub/canonical;
133incomingfiles,77boundoutputs and16sourcefiles verify after checkout.98owned
server exports safely archived; unrelated files preserved. Own61574693returned
COMPLETED0:0 after53:07, no queue row. No remaining science/sync/resource work.
Next science needs a new scope; do not add parameters,
per-system zero points, prospective evaluation, production rerun or sky changes.


## Sequence mechanisms2026-11-19 — completed

Full v7 prompt/review2561be88 completed with five fixed A–E controls, all933
parent PSFs/statuses, exact original-v5/QRF/zero replay, shared-score intervals,
continuous phase/color diagnostics and11fixed-rule full-PDF cases. See
manifests/sequence_mechanisms_20261119/{README,science_decisions,figures}.md.
Locus/early-branch gains are system-dependent; IMF-only effect is small.
All six common-cohort E lower-MS/TO groups miss the0.10mag raw-scale target;
no production replacement or new calibration adopted. Production87069408 and
all previous sky images/style sources preserved, no manuscript/agents.

Five English Pal5-style PNG/PDF plates,51source-bound outputs, complete private
PDFs and draws, exact native-runtime portable pixel replay and originalv3.8
F02/F03 pixel baselines pass. All5PDF pages visually/Poppler checked; local
cross-runtime pixel differences recorded honestly. Initial reference-height/
inset exports and all numerical trials remain archived. Mathematical/half-grid
precision and36legacy score replays pass. Final science evidence7f483a2b synchronized local/origin/canonical; all77science
packet files,51bound outputs and12source files reconciled.66owned server exports
archived safely before ff; own allocation61568731 returned, no active queue row.
Final compute/replay/sync steps pass; shell exit130 from an earlier deliberate
interrupt is preserved in accounting and does not alter final scientific status.
No automatic next fit, sky change, prospective opening or production rerun.

## Full-sky display and sequence shape2026-11-19 — completed

Execute v6 prompt and complete latest reviewcbad66cc, archived under docs/v6_inputs.
Goal registered before development. Baseline6538df76; production87069408 frozen.

1. First: all locally available south/north native sweeps and gr random geometry,
   without latitude/EBV ceiling/common23-depth filters. PSF, native ownership,
   positive gr flux/ivar/transmission, SNR>=5, fixed pixel/FRACMASKED/FRACIN and
   g0/r0<23 only. Strict imaging companions, raw/valid/CMD counts, dust/depth,
   same-display old-domain control and identities explicit. User steering adds b=0/±20/±30 lines, actual galstreams Sgr/Pal5 tracks, known structures, and fixed-source band-origin/dust-depth controls.
2. A small actual input/count/coordinate/area check then full accumulation,
   independent of any target recovery. Deliver overview and five internal RGBs,
   coverage companion, physical/signed arrays, stretch/masks and independent replay
   immediately after actual figure QA, before the sequence experiment finishes.
   User steering: Pal5 dashed; restore exact previous V5 brightness. Compare
   original channels with0–5/5–10/10–100,0–3/3–15/15–100 and0–10/10–30/30–100.
   Extend template responses below6.3kpc from cached native PSF photometry;
   finite near edge10pc is explicit. Preserve original maps. Compare fixed V5
   channel gains and V5 percentile balance on one fixed old-domain reference,
   so partition changes can be distinguished from display normalization.
   Final user decision supersedes those main-display choices: B5–10/G10–20/
   R20–100kpc. Reuse completed responses exactly; original/near trials are controls.
   Preview only: background Gaussian sigma2/5/10deg, fixed0.3deg density and
   identical main stretch. Keep final main PNG/data unchanged and prove its hash.
3. Native M13/M5 ridge in two colors plus M30; all available members and unsupported
   rows visible. Freeze few literature-matched MIST1.2 models plus same-version
   control and original FOS. Shared distances/extinction sensitivity and binary
   reference track. No broad model search or binary fraction fit.
4. Same-member original/centered scale, scatter, PDF widths, reference-center and
   shared-reference/calibration-convolved diagnostics. Inherit v5 conditioning.
5. Scientific decisions, compact evidence and Pal5/v3.8-style PNG/PDFs; one adequate
   source/count/area/coordinate check and full independent redraw. Sync milestones
   through GitHub/canonical NERSC and release this allocation. No manuscript edits,
   production replacement, agents or automatic next work.

Science milestones are complete. See manifests/sky_sequence_20261119/{README,
science_decisions,figures}.md, sequence_phase_summary.csv and delivery/ records.
35science plates replay exactly;37English PNG/PDF pairs checked. Production87069408
and originalv3.8templates remain unchanged. Local/GitHub/canonical science evidence
68ea1e84 synchronized; allocated-node audit passes243release-packet hashes.
Only own allocation61562374 was returned after all work. No remaining execution,
new fit, production replacement, timer, agent or additional scientific scan belongs
to this goal. Next step is to use the scientific package in the separate paper
analysis; a new phase/population correction requires its own scientific scope.

## Stream response2026-11-19 — completed

Full v5 prompt/reviewfc961495 delivered in manifests/stream_response_20261119
and figures/stream_response_20261119. Read README, science_decisions.md,
figures.md and delivery/{public_checks,visual_review}.json before resuming.

Completed: original61-node RGB and scalar companions; fixed Pal5/Sgr raw
imaging/independent areas and phase/angle/modulus controls; corrected pure-gr
pixel admission; common-error-curve cross-system replay; conditional full
1339-sweep accumulation; native multivalued sequence and one M13lower-MS
zero point with shared member/reference draws; same-support conditioning
with point/bootstrap refits, reference-luminosity and signed-Gaia anchors.
All negative controls and conservative-mask imaging trial are preserved.

Final image parent74,913,378unique PSFs;25,423,822MS/TO-CMD-union sources;
502,901,006node acceptances;14,155.7044deg2 independent imaging area.
These are CMD-response images, not a new distance catalog. Production
87069408 and prior evidence884ea87b remain intact; no manuscript edits.

Validation:8targeted scientific tests,16source-bound checks,197published
hashes, originalv3.8F02/F03 exact pixels,36English PNG/PDF pairs, visual
and Poppler checks, and independent redraw of all36from compact evidence.
All heavy computation used allocated NERSC61555882; large data stay there.

Scientific limits: broad stream template responses do not establish precise
stream distances/purity. Northern template transfer remains inherited.
The lower-MS zero point transfers in informative known-system groups;
turnoff and ordinary-population support do not justify universal replacement.
Conditioning contrasts remain reference-selected and teacher-dependent;
removing reference distance is not a physical metallicity coefficient.

Next recommended step: use this package in the separate paper analysis.
A new population-matched age/FeH/alpha and binary-sequence experiment needs
a new explicit scope. No automatic fitting, expansion, monitoring, manuscript
editing or agents remain. GitHub/local/canonical NERSC evidence synchronized
at ec2f50c0; portable hashes verified on the allocated node. Allocation
61555882 returned after all work completed. No outstanding execution steps.

## Halo response 2026-11-18 — completed

The complete v4 prompt/review718e2850 is delivered in
manifests/halo_response_20261118 and figures/halo_response_20261118.
Read its README, science_decisions, figures and execution records before
resuming. Production remains87069408; prior evidence remains7f9fcc78.

Completed: full strict-imaging parent recovery and ownership audit;
independent Nside512 native areas;61-node CMD cube;15 map sets with
same-source QRF, score, depth, background and residual controls; real
known-system geometry; fixed sequence/grid/QRF same-star tests; complete
native/Gaia role links; continuous balance with refitted sky uncertainty;
paired/max-error and imaging-donor noise controls; corrected branch power;
foreground Hess/available-blank scans; frozen seam decomposition and
shared common-reference-scale sensitivity.34science plates are complete.

Validation:18source-bound stages, source/node/PDF/area conservation,
actual PDF/PNG and exact v3.8F02/F03 pixels;15targeted scientific tests.
Public compressed grids reproduce physical panel data; raw cube remains
NERSC with axes, units and checksum in redraw/private_cube.json.

Scientific limits: no universal old-sequence replacement; only a limited
overlap population identifies the continuous chemical contrast; SpecDis
5–10kpc balance fails0.1SMD; four available blank targets/segment do not
calibrate a full-sky search; deep maps are not uniformly complete to23.
Northern physical template uses a measured supported native transform.
The score preferentially loses metal-poor stars. Preserve all negative
results and prior products.

Next recommended step: review this scientific package with the paper
analysis task. New population-specific calibration/additional information
requires a new scientific scope. No automatic new fitting, production,
expansion, timer, manuscript editing or agents remain in this goal.


## Science validation 2026-11-18 — completed

Use the complete GPT review a05e3c54 and supplied science-improvement
prompt. Freeze the release at 87069408 and prior evidence at f4dc28f5.
Run experiments in `data/science_validation_20261118` on allocated CPUs.

1. P0 repair the matched-filter observable selection, replay the old
   distance scan, and test self recovery and empirical injections before
   accepting a real-system scale or expanding any spatial search.
2. P0 define Gaia modulus 95% halfwidth and one-sigma separately, audit
   downstream uses, and reconcile working 2–5 versus 5–10 kpc selections.
3. P1 audit all fit/calibration/development identities and sky relations,
   replay original and expanded benchmark masks, and compare a fixed simple
   same-training empirical color–luminosity baseline with QRF and BJ.
4. P1 measure metal-poor offsets with rematched sky uncertainty and
   alternative references, trace each selection cut and radial PDF mass,
   and check known systems, real faint stars and noise-only controls.
5. P1 evaluate observation-space scores, coverage and sensitivity to
   scale and branch errors. Use these results to decide the small P2
   same-star north/south and class-oracle controls.
6. Deliver locked-style figures, numerical sidecars, configurations,
   provenance, decisions and validation. Keep manuscript work separate.

Registered parameters and thresholds are in
`configs/science_validation_20261118.json`. Failed and low-information
experiments retain numerical results and determine the next decision.

All stages have measured outputs. Delivery 61516883 verifies the final source
receipts, finite filter profiles, original counts, rematching anchors, PDF/PNG
exports and style lock. Pixel regression 61516786 reproduces the two original
v3.8 PNGs. The local suite passes 485 tests. Ten plates have physical-width
visual checks and compact numerical sidecars.

The same-label control leaves a 0.45/0.49 pp QRF NMAD improvement. The
metal-poor matched offset persists after additional calibration exclusions.
Real faint members and the class oracle expose population-dependent distance
and support failures. The filter fails the fixed real-background and system
recovery criteria. The next scientific priorities and present data limits are
in [science decisions](manifests/science_validation_20261118/science_decisions.md).
Code and selected scientific evidence are versioned together for GitHub/NERSC
synchronization. Future experiments follow the stated remaining science limits.

## Paper v2 scientific evidence — completed

Use GPT review ac05ae45 and the supplied v2 science-and-figures instructions.
Lock the DR11 photometry, survey ownership, models and release PDFs at
87069408. Reuse the v1 F15 pairing as the narrow benchmark.

- P0-A. Scan the owned parent and full PDFs, attach signed Gaia and each
  spectroscopic reference on the frozen positional and quality rules,
  reproduce F15, and deliver counts, distance statistics and figures.
- P0-B. Reconcile exact hard and soft 0–1, 1–10 and outside layers against
  independent random-based area. Apply the separately frozen native CMD
  filter gate to M5 and GD-1 before rendering any matched-filter layer.
- P1. Use observed spectra to measure reference-distance migration with
  separate unsupported and working-selection stages. Check matched
  native photometry cells and reuse the archived cluster/stream controls.
- Deliver data, figures and audit receipts. Scientific baselines and
  manuscript sources stay outside this change.

All 48 scan tasks closed. Final reference, figures, filter and sky receipts
are linked from the [science handoff](manifests/paper_v2/README.md).
Neither matched-filter control passed the fixed criterion. Eight figures
and the AAS size preview are available in the [figure index](figures/paper_v2/README.md).
The next handoff is the separate manuscript revision.

## Manuscript v1 scientific evidence — completed

Use frozen scientific commit 87069408 and the supplied v1 analysis prompt.
The manuscript belongs to the writing task. Derive coverage and calibration
from exact archived sources, and import the pinned figures for a build
check in an independent directory.

- P0-A close the native observable census and exact benchmark overlap,
  with finite-support reweighting and a per-core-source sidecar.
- P0-B audit training, quality-state sensitivity, reference boundary
  selection, and distribution calibration including signed Gaia.
- P1 resolve the luminosity-branch residual morphology and conditional
  rare-count diagnostics. Keep already reported migration and LF evidence.
- P0-C prepare 6–8 article figure candidates and matrix provenance.
- P2 verify access and deliver science evidence for the writing revision.

Final QA 61469684 passed. See [scientific handoff](docs/paper_v1_evidence.md),
[figure candidates](docs/paper_v1_figures.md) and [data access](docs/paper_v1_data_access.md).
The manuscript and public hosting remain with the writing and release stages.

## Photdis v3 science closeout — completed

Use the complete GPT Pro review linked to c530007c and the user's request
for true Aitoff surface-density panels with a colorbar. Preserve the frozen
model, catalogue, Pal 5 rendering lock and morphology admission.

- P0. Reproduce F15 exactly, add paired HEALPix block intervals for NMAD,
  severe residuals and distance zero point, and bound the ordinary and
  metal-poor stellar strata by native footprint and color.
- P1. Compare preselection spectral populations, class retention and
  actual distance migration into 2–5 kpc, and retain the conditional LF
  results. Close the full-PDF map census with fine independent random areas,
  show native samples and reference populations, and verify the figures.
- P2. Build and verify the versioned core FITS and portable full-PDF
  download/ownership indices, including lookup checks from all components.
  Deliver the result and figure index before the separate manuscript phase.

Delivery 61465856 completed. The distance scatter result is reproducible in
the weak-Gaia, 18–20 mag, 2–5 kpc dwarf reference cohort. The verified density
atlas and FITS are ready. Public hosting and the AJ draft are the next phase.
See [results](docs/v3_final_result.md), [figures](docs/v3_final_figures.md)
and [data release](docs/v3_final_release.md).

## Final Catalogue and Independent Validation — completed

Follow the complete GPT Pro review f179b8a7 on e3abf916. Keep the original
PSF inputs, selection recipes, QRF estimates, spectra and the locked Pal 5
style in place.

- P0a. Split frozen sweep exclusions into latitude, dust and magnitude,
  retain the southern legacy branch, verify all cuts against native rows,
  and close the owned census. Accumulate full-release sky histograms and
  compare complete PDFs and science projections with the random footprint.
- P0b. Use native held-out spectra selected by apparent magnitude,
  photometric quality, morphology and sky. Query exact published Gaia
  IDs. Compare same-star distance and coverage with reference-distance
  slices, before the Photdis class and median-distance cuts.
- P1. Transfer the empirical selection response under fixed luminosity,
  metallicity and disk/halo alternatives. Check predictive class counts
  on independent reference sky cells and keep the model sensitivity limited
  to the reference selection.

Report results and interpretation in docs/final_catalogue.md, with
frozen inputs and numeric receipts. Deliver both P0 products even if the
conditional P1 class validation identifies population-transfer failure.

The 2,126 sweeps, 28,917 release partitions, 43,347,612 PDFs and the
random footprint close. On weak-Gaia spectroscopic dwarfs selected by
observables, SpecDis and SPDist NMAD are 9.77% and 10.38%, versus 13.27%
and 14.06% for BJ photogeometric. The empirical selection response
passes within the qualified spectral frame. Two fixed LF alternatives
fail the cross-domain criterion, so population fractions remain
conditional. See [final results](docs/final_catalogue.md).

## Release Readiness / Paper Decision — completed

Follow the complete review 6c0ffd81 on ef329cc6. Freeze the Final Science
Analysis identities. Query Gaia source IDs against Bailer-Jones EDR3,
Gaia DR3 GSP-Phot and StarHorse 2022. Report availability in the eligible
working index and test matched distances on held-out SpecDis and SPDist
stars, with pairwise and all-method intersections.

Reuse the v3.10 classifier, PDF indices and held-out spectroscopic evidence.
Measure retention from the supported parent and migrations before limiting
the predicted distance. Describe observed reference composition separately
from catalog purity. Bind the original and near-width-companion product
schemas, effective areas, versioned provenance, and working access examples.
Use the locked Pal 5 styles. Complete the release/readiness report and
publication decision before drafting any paper.

The search covered all 1,150,705 input Gaia identities. Bailer-Jones
geometric distances cover 99.7%. No usable median appears in the four
published estimates for 3,094 sources. On common faint spectroscopic dwarfs,
Photdis has 7.5–7.6% NMAD versus 10.85%–11.04% for BJ photogeometric. The
selection and its metallicity and intermediate-gravity limits define the
AJ catalog paper scope. The release access smoke test covers all four
original domains and the near companion PDF. See the
[readiness report](docs/release_readiness.md).

## Final Science Analysis — completed

The target is the frozen v3.9 owned native DR11 PSF catalog and its original
distance PDFs, following GPT Pro review d5ea5ae0 on fa9d9b2f. Read the whole
release index once, close the census against owned counts, and use native
random catalogs for geometric, unmasked and depth-conditioned areas.

- A. Publish replayable near and dwarf-enhanced 2–5 kpc selections and
  separate research tiers. Count reliable Gaia geometry, confirmed Gaia below
  the geometry requirement, and unresolved links. Compare held-out Gaia,
  SpecDis and SPDist by reference distance and stellar population. Measure
  performance in the spectroscopic subset with weak Gaia explicitly.
- B. Reuse the fixed Pal 5 plates for context. Plot the final selection
  with direct references, individual sky coordinates and heliocentric
  distances. Compare median bins and full PDF weights on common-depth
  areas while retaining the magnitude and classification selection.
- C. Summarize the scientific increment, supported applications, limits,
  independent tests and publication scope in docs/final_science.md.
  Freeze existing models and predictions. Run the NERSC validation and
  bind the released tables, figures and original positive and negative evidence.

The owned catalog and 43,347,612 PDFs close to the frozen release totals.
The 2–5 kpc working index has 1,165,946 objects. Of these, 1,150,705 have a
confirmed Gaia counterpart below the geometric-distance requirement. Their
2–5 kpc PDF mass is 997,824. Held-out spectroscopic dwarfs in that subgroup
have roughly 8–9% scatter. The metal-poor subset shows positive bias.
Native deep-area controls show how selection changes the latitude contrast.
See [the final report](docs/final_science.md) for the use and publication
decision.

## v3.18 — completed GD-1 member and passband tests

Follow the full GPT Pro review bb077256. Use verified DR11 PSF and frozen
north QRF distance PDFs on DESI thin-stream members. Keep cocoon separate.
Check phase, reference track, selection, and same-geometry member-versus-field
peaks. Measure BASS/MzLS minus DECam on previously held-out native PSF pairs
and test fixed two-sided perturbations on the DESI ridge and M13/M92 CMDs.

The confirmed members do not reproduce the far signed field peak. Their
scatter and branch-specific biases still limit individual use. Native CMD
supports a local distance at −32.5°, with meaningful template sensitivity.
Retain the thin-stream detection and the reference-validated dwarf work.
Future gradient work needs more independent distance nodes and a faint
native-system main sequence. See [v3.18 results](docs/v3_18_gd1.md).

## v3.17 — GD-1 member recovery and main-sequence detection

Follow review e58fa40a on the six frozen v3.16 segments. Use the corrected
Jarvis Table 3 and high-precision DESI members, alongside Gaia DR3/PS1
candidate memberships. Audit native PSF and local imaging before applying
the frozen photometry and QRF support definitions. Compare Hess diagrams
against near and distant foreground ribbons, retaining independent blank
ribbons in the new geometry. Apply the fixed published main-sequence window.

The gate passed in three native segments and two QRF-supported segments.
Of the two reserved validation segments, only −32.5° yielded a reliable
CMD distance. The frozen QRF distance is biased high; the other segment's
free distance search does not beat its controls. Keep the local CMD result
and the original forecasts. The evidence supports longer-gradient work
only after independent coverage and stronger CMD distances are available.
See [v3.17 results](docs/v3_17_gd1.md).

## v3.16 — completed GD-1 photometric distance and gradient validation

Review bd5e53c0 starts a fixed BASS/MzLS test on six GD-1 segments
between −40° and −10°. Use native clean-low-extinction PSFs, common archived
QRF support, eight displaced ribbons and three independent magnitude tiers.
Footprint and cuts are fixed in `configs/v3_16_gd1.json`. Fit all three
methods (fixed QRF, classical M13 CMD, deeper M92 CMD) with the same
objects and exposure. Keep CFHT distance measurements in the scoring
stage, separate from coordinates and inference. Use common spatial
resamples within each segment and independent weights across segments.

[Results](docs/v3_16_gd1.md). All six segments have adequate coverage to r=22.
At that limit, QRF passes the background test on four segments and misses
the 10% CFHT scale target on all four. Both CMD templates pass both tests
on the same single segment. No method resolves the CFHT gradient and the
matched depth increments have no reliable distance gain. Use independent
member data to check the accessible faint main sequence and the foreground
controls before attempting a fainter stream. Preserve the frozen catalog.

## v3.15 — completed matched CMD transfer and native-band tests

[Results](docs/v3_15_result.md). Review 333c2df5 at 11543c5 defined the two
experiments. Keep the existing production models and previous tests.

- The common 99-star M30 template gives peaks of 6.591 kpc for M5 and
  10.327 kpc for M68. The scale difference persists across 512 paired
  template resamples. Population-dependent transfer needs independent tests.
- Matched grz, grzi and grzW1W2 comparisons retain strong intermediate-star
  distance bias at 5–10 kpc. Known-branch distances make far fewer severe
  errors. Keep the metal-poor dwarf QRF baseline and the full posteriors.
- Future validation should freeze a sparse, low-crowding halo segment and
  its independent distance track, controls, and same-source comparisons
  before scoring. Keep this separate from catalog production.

## v3.14 — completed native cluster audit and population comparisons

[Results](docs/v3_14_result.md). The luminosity residual signs persist in
off-mask, low-crowding cases. A true-branch diagnostic largely resolves
the intermediate-gravity scale error, while the grz mixture has poor
branch discrimination. M68 passes the preregistered distance criterion
with the fixed DECam M30 CMD; the frozen QRF PDF sum misses it.
Keep the catalog and current field model. A narrow group-distance
application requires wider independent confirmation.

Use Pro review 60197eff-a3d2-4cab-8471-c27207fd9094 at 8af5739.
Preserve all published production and independent-test artifacts.

- Rejoin frozen M92/M13/M30/M5 native PSFs against DR11 sweeps. Audit
  CLUSTER, forced PSF, Gaia provenance, crowding, radius and depth.
  Compare supported member residuals inside and outside the mask with
  explicit magnitude/color/error and CMD strata. A nearest-neighbor
  measure among admitted rows is a crowding proxy.
- Based on these strata, compare the empirical relation, frozen QRF,
  physical population diagnostics and a grz-only marginalized relation
  using fixed independent field reference identities.
- Register M68 coverage and membership before applying the known
  distance. Compare locked M30 DECam template and QRF on the same
  low-crowding, outside-mask rows if enough exist. Keep field validation
  and any special-processing overlap explicit. Test the 10% scale target.

### Fixed follow-on comparisons

M13 masked and unmasked low-crowding members retain the same residual signs.
Run the four physical branch diagnostics on the v3.11 fixed field roles,
excluding the audited cluster fields and M68. Build the empirical luminosity
mixture from local two-color neighborhoods and leave catalog priors uncalibrated.

M68 (189.86658°, −26.74406°) is the registered DECam structure for the
single final transfer. Use the external 10.404 kpc distance only for scoring.
Fix M30 native DECam as the template. Use the same CMD and signed
target-minus-background treatment as v3.13. Before admitting the strict
comparison require 30 low-crowding off-mask member matches in the target
and template, and at least 30 common rows in each annulus. Use nominal
3-sigma reference-window evidence and ≤10% peak error. Report the
all-admitted profile separately as a special-processing diagnostic.

## v3.13 — completed cluster luminosity, depth and independent CMD tests

[Results and adoption decision](docs/v3_13_result.md).
Cluster member residuals vary strongly with location in the CMD. The
20–21 mag QRF profiles shift farther than the bright profiles. Swapping
Gaia and SpecDis targets at fixed identities shifts the field-star
luminosity relation. The M5 CMD template comparison improved absolute
peak bias and remained outside the 10% criterion. Keep the full research
outputs and retain the frozen production distance scale.

Use the full Pro review 9a8fddbc-3c22-4101-9715-ae0c58d79a27 at d4a27fa.
Preserve v3.9–v3.12 production, identities, fits and validation records.

1. Use the same cluster and control annuli in M92, M13 and M30. Pass native
   DR11 PSF, quality masks and per-band 0.1-mag precision requirements.
   Apply frozen QRF and native color forecasts in four observed r tiers
   through 23. Keep the sightline-specific extinctions and role-4 M92 mask.
   Record morphology exclusions, depth-dependent footprint and Gaia coverage.
2. Measure individual absolute-r residuals against external distances,
   stratified by both optical colors, r and coarse empirical CMD boxes.
   Keep individual residuals, blind population distance peaks and
   reference-conditioned phase-specific curves distinct. Require a
   significant reference-window excess and peak within 10% to identify a
   promising distance range.
3. Swap Gaia and SpecDis distance targets at exactly the same fit
   identities. Compare mixed and source-only fits with disjoint test roles.
   Report reference-conditioned weight reliability and the mix of classes
   by color, magnitude and distance. Do not use external cluster
   distances to fit or correct the measured validation fields.
4. Evaluate A/B evidence before authorizing C within the experiment.
   Any phase correction or CMD likelihood that is tested for adoption
   requires a pre-registered independent cluster and a frozen method.

### v3.13 independent CMD comparison

The M92 and M13 depth outcomes triggered an independent comparison because
fatter QRF samples still shift away from the reference distance. Register
M5 (NGC 5904, RA 229.638°, Dec +2.081°, 7.48 kpc) as the sole test field.
Use the DECam M30 astrometric-member CMD as the fixed empirical template.
Use the native PSF, 0.1 mag per-band error and E(B−V)<0.08 requirements,
and the same angular annuli as M30. Forecast M5 with the frozen QRF after
excluding its training IDs. Score both methods on common color–apparent-r
support and use the control-footprint subtraction. A fixed weighted linear
amplitude fit ranks CMD templates from 5 to 14 kpc. M5 membership and
reference distance are read for scoring and reporting after predictions.
The measured peak must be within 10% for scale acceptance. Score amplitude
with the background-conditioned variance in the on/off counts. Do not tune
on M5 or use this as a calibration of age or metallicity differences.

## v3.12 — completed matched distance and structure comparison

[Results and adoption decision](docs/v3_12_result.md).
The native color relation improves 5–10 kpc distance residuals for reliable
blue dwarfs on fixed reference PSFs. Blue intermediate-gravity stars still show
large distance errors. Soft weights preserve structure in M92, M13 and the
reserved M30 field, with distance peaks outside the preset tolerance.
Keep the frozen catalog and the v3.12 empirical relation as a reference baseline.
The available evidence supports no population, depth or extinction expansion.

Use the project review eeb2ea1b-cac1-412e-bc89-543dce1bed55 at baseline
1d8c4f4. Preserve production, training, full QRF PDFs and all prior outcomes.

1. Compare native color–absolute-magnitude and frozen QRF distances on the
   same reference PSFs. Report independent source scales, observable and
   physical strata, distance migration, and raw and effective retention.
   Refit the same revised-label classifier excluding the M30 field and
   compare removal of observed brightness and available sky features at
   the original giant and intermediate calibration budgets.
2. Compare the support-only, hard and soft PDF curves and the color
   relation in the fixed M92 and M13 apertures. Register M30 (325.092°,
   −23.180°, 8.49 kpc) before any new predictions. Exclude its 2° region
   from all new fits and calibration. Check the frozen southern QRF
   training identities. Use the published Gaia EDR3 membership catalogue
   for matched members and an independently known physical distance
   for the structural acceptance. The M30 sightline allows E(B−V) below
   0.08 with the original masks and optical precision. Treat M92/M13 as seen.
3. Check 5–10 kpc blue-dwarf retention ≥50%, absolute bias <10%,
   NMAD ≤20% and severe residuals <10%, and compare with the frozen
   preselection population and common leakage budgets. Assess the
   independent structure peak over 1–20 kpc and require clear excess
   at the known distance and peak bias within 10%. Report bounds and
   preserve the 2–5 kpc hard-selection benchmark separately.
4. Use the first comparisons to decide whether a dedicated
   population/band calibration is warranted. Preserve the native PSF
   scope, locked v3.8 plots, and the previous faint/low-latitude results.

## v3.11 — completed selection, luminosity branches and survey distance-scale tests

See the [result](docs/v3_11_result.md) and [delivery](manifests/v3_11/delivery.json).
The label revision improves distant blue-dwarf recall and keeps the 2–5 kpc
SpecDis dwarf precision. The M92 and M13 peaks and the nonstellar comparison
do not support a production change. The matched-training seam comparison
supports a dependence on training composition in the bright overlap.
Faint luminosity branches, faint seam corrections, and high-extinction
catalog extension remain research questions. The v3.10 working view
continues to use its original distances and gates.

Use the full review in ChatGPT conversation `6afb1930-5bf8-83e9-81cc-688638e52d83`,
assistant message `88c0d1e2-aa8e-5e9b-8e86-fe5c815e7258`, against `cc910e2`.

1. Compare the original and revised RVS labels with the same native features,
   estimator, sky roles and frozen QRF PDFs. Reserve ambiguous gravity and hot
   stars from the new hard-label fit. Match both giant and intermediate
   acceptance budgets in calibration, then evaluate each gate on the fixed
   role-4 set. Target median absolute bias ≤5% and NMAD ≤10% for 2–5 kpc
   reference dwarfs. Test whether far-blue dwarf recall improves and the 5–10
   kpc residuals approach those before selection. Use full M92 target-minus-
   background curves and an independent structure if selection changes.
2. Measure selected populations and distance migration in actual predicted
   0–2, 2–5 and 5–10 kpc layers, using hard medians and full posterior mass.
   Publish coverage and reference-specific denominators, reference-error
   convolution and signed Gaia comparisons where supported.
3. Compare correct and alternative luminosity branch template support,
   integrated photometric evidence and prior odds on fixed held-out white
   dwarf, blue dwarf and ordinary dwarf cohorts. Evaluate paired optional
   native i and WISE fluxes when measured and quality stratification within
   magnitude, color and class. Keep independent ordinary-dwarf controls.
4. Compare production and matched-training native north/south forecasts on
   identical overlap objects, including residuals to external distances.
   Keep low-extinction windows and report existing sightline-level dust
   evidence for significant extinction.
5. Deliver validated native PSF outputs and compact evidence from NERSC,
   retain negative results and freeze the v3.8 presentation. Manuscript
   edits are deferred. Update the README entry and record adoption decisions.

## v3.10 — completed dwarf-sample and luminosity-branch validation

The [results](docs/v3_10_result.md) and [protocol](docs/v3_10_protocol.md)
record the completed physical experiments, the 1,272,142-source working
sample and the acceptance of the v3.8-style redraws. NERSC delivery
61403150 completed. Preserve the frozen v3.9 forecasts and the candidate
class scores and PDFs. The bright working selection improves 2–5 kpc
known dwarf residuals. It loses most 5–10 kpc reference dwarfs, and
the M92 control loses the cluster excess. The luminosity candidate
failed to restore reliable faint distances. Keep the far selections,
new branch PDFs and low-latitude dust experiments as research products.

### Work package and baseline

Use the full v3.9 Pro review, assistant message
`864e677e-b124-5d26-ae9e-9b58f02d4dc1`, and baseline `a4b2bcb`.
Require native verified PSFs. Gaia and spectroscopy supply reference evidence.

1. Reuse the existing sky roles and original production scores. Join
   qualified RVS and Redrock evidence. Compare one additional fit of the
   same classifier family and limited SED treatment on fixed held-out rows.
   Quantify class retention, leakage, accuracy and interval performance.
   Use paired SpecDis and SPDist and analyze intermediate classes physically.
2. Recover the 2,003 faint Gaia cases and the faint distant dwarf sample.
   Test the low-luminosity branch, class likelihood and LF sensitivity on
   disjoint held-out cases. Export normalized full PDFs and document the
   adoption decision based on the controls.
3. Join both actual production PDFs and availability states for all
   verified seam pairs. Report paired distance, width, modes and shell
   changes conditional on magnitude, color and sky position.
4. Resolve dust-map and DECam coefficient units from the source references,
   replay the same 311 PSFs, then test a few genuinely lower-latitude
   fields with independent fixture, map support and crowding measurements.
5. Publish an auditable working sample, observed selection function and one
   controlled structure/system demonstration if supported by the evidence.

The v3.8 figure recipe at `c935235` is the style authority. Share its figure
functions, verify their checked-in checksums before rendering, and check
the published baseline pixels. Regenerate the affected v3.9 views and use
the same plate templates for all v3.10 figures. Keep the data and code
receipts, technical scope and scientific validation in Git. Drafting the
paper remains paused.

## v3.9 — completed native survey catalog expansion

The [results](docs/v3_9_result.md), [catalog protocol](docs/v3_9_protocol.md)
and [validation atlas](docs/v3_9_figure_index.md) complete this work
package. The unified NERSC index resolves survey ownership and links
43,347,612 full distance PDFs across the frozen and new domains.
Delivery job 61395046 and the restart audit completed.

Use direct reference evidence to delimit the bright near sample and
interpret the 2–10 kpc results by survey and reference source. Preserve
the faint predictions, lower-S/N controls, 3D dust pilot and distant
gate replay for research. The branch comparison supports retaining
the frozen default. The prior calibrated bright-red view is available
as a separate full-PDF product. There are no remaining v3.9 jobs.


## v3.8 — completed direct paper figures and science validation

The [v3.8 results](docs/v3_8_result.md) complete the five work packages from the
Pro review of afd25ff. The eight [paper figure groups](docs/v3_8_paper_figures.md)
include direct distance and CMD comparisons, high-resolution source-coordinate
Aitoff maps and all three heliocentric projections.

The 0.65/0.90 gates remain a research candidate. Its own weak Gaia, LF,
reference and Redrock comparisons support the decision to keep the existing
production selection. The evaluated and unresolved identities have separate
flags in the NERSC membership index. Held-sky interval calibration supports a
width adjustment in the directly validated bright red near domain. The fixed
low-luminosity patch increases the nearby branch mass but leaves severe errors.

The native BASS/MzLS pilot trained, calibrated and tested on separate overlap
sky; the paired north–south median distance shift is −5.07%. Further
production needs broader population and seam validation. The v3.8 jobs ended,
101 product and science-integrity checks passed, and 472 tests passed.
Formal AAS editing follows the user's separate confirmation.

## v3.7 — completed photo-only selection and paper evidence

The [v3.7 results](docs/v3_7_result.md) complete the November 16 Pro work
package. The published QRF PDFs, primary/strict flags and v3.5 release
remain the production baseline. The registered 0.65/0.90 contrast is the
preferred 5–10 kpc research comparison. It improves dwarf retention and
distance bias in the historical spectral references, with greater measured
foreground and giant leakage. The [catalog use rules](docs/v3_7_catalog_use.md)
define the directly supported bright red near sample and the narrower uses
for other observed regions.

Delivered the same-star reference comparison, classifier ablation, blue
neighborhoods, full weak Gaia census, LF odds and branch tests, six new
English paper plates, and [paper evidence materials](docs/v3_7_paper_material.md).
The final validator passed 35,177 checks and the local suite passed 472 tests.
All v3.7 Slurm work has ended. A formal AAS manuscript follows the user's
separate confirmation.

## v3.6 — completed reference recovery, failure diagnosis and paper figures

Use the frozen v3.5 delivery at `17e37d4` and the [latest Pro review](chatgpt-conversation://6af9bbfe-5288-83ea-9e15-f09b45daea62)
with the 2026-11-15 task brief. Keep the full v3.5 catalog and model bytes.

1. Reconcile the full supported catalog with archived and external reference
   inventories. Keep source-specific classes, distances and uncertainties,
   training and exposure roles, unmatched rows, and the native exclusion
   ledger. Trace references by distance, photometry, class and each selection.
2. Compare the frozen expanded_A and current QRF on matched eligible stars.
   Reproduce the 116 and 189 fixed blue cohorts by identity, investigate
   luminosity branches and matching quality, and retain the full error tails.
3. Measure SED/QRF disagreement, the cost of strict selection, weak signed
   Gaia predictions, and population leakage. Produce the F01–F10 atlas,
   with Pal 5 New Step 5 styling, figure inputs and paper candidates.
4. Measure contamination and distance-shell sensitivity on a representative
   subset under stated luminosity-function and population assumptions.
   Reuse the SED likelihood and propagate sky-block uncertainty.

The supported-row index is complete and recovers 511,687 v3.0 and
511,704 v1.4 reference-parent rows. These cohorts overlap. The raw source
inventories, original anomaly rosters, native exclusion ledger, and VAC
flow audit are verified. The full SpecDis/SPDist matches are complete
and summarized in [the selection evidence](docs/v3_6_selection_tradeoffs.md).
Use the audit distance and joint tables
to reconcile each cut with its raw denominator. Finish with joined tables, figure index,
usable-area summary and source-conditioned conclusions for each distance range.
Keep the DESI MWS/RVS class roster independent of VAC distance availability,
and retain external continuous spectroscopy with source-specific quality.
F04 maps Gaia reference support and bias across the frozen magnitude and
color cells. Full F04 conditional tables and the F05 reference CMDs reuse
a single native-photometry pass over the source union. The completed archived expanded_A cache comparison reuses v2.0 forecasts
on 95,344 common stars. Report individual and joint support separately. The two-model
replay on current native grz is also completed and documented in F02.
The original blue cohorts are reproduced and documented in
[the blue distance evidence](docs/v3_6_blue_distance_evidence.md). F06 now
shows survey imaging coverage, depth, full-catalog reference coverage and
both-cut shell counts from the frozen random area.

For the luminosity-function analysis, reuse native SED component likelihoods
and replace the empirical giant absolute-magnitude and metallicity weights
within measured support. Compare an empirical baseline to a $10^{0.32 M_r}$
RGB luminosity function and disk/halo prior variations. The RGB slope is from
[Xue et al. (2014), §3.2](https://arxiv.org/abs/1211.0549). The disk/halo
geometry and the halo metallicity scenario use [Jurić et al. (2008)](https://arxiv.org/abs/astro-ph/0510520)
and [Ivezić et al. (2008)](https://arxiv.org/abs/0804.3850).
Record support and keep the faint stellar branch separate. Evaluate the
scenarios on the same magnitude, color, sky and band-availability sample,
using the signed Gaia subcohort for forward scores and sky blocks for count
uncertainty. The conditional population projections accompany direct reference
comparisons.

All 48 frozen group projections, published probability summaries and Gaia
associations are verified. The paired-cache comparison feeds the
shared-photometry replay.
The blue replay has its own native PDF, color and coadd plate. Its fit
residuals have been compared with Gaia stars matched in observed magnitude
and color. The F06 shell and depth views already use the
full delivered posterior masses and random area. The supported and selected
catalog densities and source-specific reference maps are published in both
coordinates.
All 11,246,209 supported PSFs are counted in the six-shell catalog census.
The F07 hard/PDF and probability comparisons and F10 bright-red Cartesian
counts are published. Dedicated-node Gaia 61350850 completed and its
geometry counts are published. The joined evidence and Gaia controls use
the completed census. Regular CPU job 61350851 completed five LF forecasts
on 12,755 native PSFs. The F09 scenario counts, migration and spatial
intervals are published. The signed Gaia comparison, direct distance migration,
and all-catalog Gaia and spectroscopic coverage are published using the joined
evidence. The F01 source admission and deduplicated CMD are published.
F04 and F05 completed on the common native photometry pass, with all
source tables and display files verified. See the [science result](docs/v3_6_result.md)
and [atlas index](docs/v3_6_figure_index.md) for the evidence and its scope.
The production models and all v3.5 predictions remain frozen.

## v3.5 — completed DECam application, distant dwarf validation and a spatial measurement

The [Pro review](chatgpt-conversation://6aeebe6f-8abc-83e9-aeed-c0107222fa1a)
reply `2c2e2405` uses delivery `6f04aba` as the baseline. Widen the
observable catalog and use evidence to determine how far the dwarf sample
can be used. Preserve completed v3.4 partitions for exact reuse.

1. Inventory the complete south DR11.0 sweep and survey random inputs.
   Reuse the native DECam PSF, high-latitude, low-extinction, grz quality
   and r<20 criteria. Establish unique Legacy source ownership and record
   Gaia aliases separately. Pilot separated and adjacent sweeps against
   both frozen cuts. Apply the unchanged QRF and nominal selection with
   restartable Slurm partitions. Deliver support and evidence flags, full
   PDF, rejected rows and random-based area accounting. Four pilots
   completed with 100,671 supported PSFs and 13,097 predictions.
   Randoms give 6,616.12 deg² of mask-cleared imaging within the survey
   envelope. Production freeze 61332033 binds 48 independent groups.
   Full-sweep replay 61332035 completed on a sweep with prior deliveries.
   Array 61332090 uses four 32-CPU steps per group. The concurrency cap
   began at 12 and was raised to 16 when Slurm reported JobArrayTaskLimit.
   Delivery/sky job 61332091 and joint validation
   61332092 are dependent on successful production. The [catalog
   guide](docs/v3_5_catalog.md) documents identity, spectra association,
   posterior and evidence fields. Written-partition audit 61332366
   checked the first 13 available sweeps. The full delivery repeats the
   posterior and native parent-row checks on every frozen sweep.
   All 48 production tasks completed and their 1,074 receipts reconcile
   to the frozen inventory. Job 61332091 verified all 17,454 prediction
   parts and produced the area-normalized full survey maps and tables.
   Joint external validation 61332092 completed after the catalog audit.
2. Validate magnitude, color and distance together. Prioritize r=18–20,
   dereddened g−r=0.5–0.8, and 2–5 and 5–10 kpc. Inventory the overlap
   of Gaia quality and zero-point availability prior to reserving a sample.
   Use matched spectra for physical class and distance with historical
   exposure and missingness recorded. Quantify observational constraints
   on distant giant leakage and the usefulness of weak Gaia measurements.
   The pilot found 76 primary high-S/N Gaia references at 2–5 kpc with
   −17.8% median relative residual, and none at 2–10 kpc in the joint
   faint/blue cells. Keep the corresponding research flags.
   Early evidence job 61333096 uses regular production group 1, which
   reached 21/23 completed sweeps while group 0 was still queued. It uses
   the full validation rules and identifies its restricted footprint
   and duplicate-alias scope. This validation completed on all 23
   group-1 sweeps and found 98 primary geometric references at 2–5 kpc
   and none at 5–10 kpc. See the group evidence in the result report.
   NERSC comparison 61334449 verified identical frozen draws, weights
   and spectral matches on 114 sweeps after speeding up catalog reads
   and spectral ID lookup for the pending full validation.
   The catalog delivers the 13 archived field rectangles with source
   digests. Full validation reports the v3.4 observable analogs inside
   and outside those rectangles separately from identity reuse and
   prior reference exposure. Replay 61334884 verified both labels.
   Full validation scored 274,819 qualified Gaia matches and evaluated
   331 targeted spectral candidates. Use the result tables to bound the
   supported scope. Bright-red 0–2 kpc transfers to new sky with narrow
   intervals. The 2–5 kpc evidence is selective, and faint/blue and 5–10 kpc
   predictions retain research status. Distant giants are present under
   both cuts. The spectra and Gaia bounds leave their population rate unresolved.
3. Compare posterior-weighted surface distributions under both cuts in
   0–2, 2–5 and 5–10 kpc using the same coverage measure. Report depth,
   class leakage and selection sensitivity, and which measurements remain
   defensible. Provide a catalog guide, compact evidence and English plots.
   The frozen randoms were replayed for the r-band limiting magnitude
   with identical area in every sweep and pixel. Full delivery compares
   shallower and deeper halves of adequately covered pixels by area.
   Replay 61334779 verified the comparison on 91 completed sweeps.
   The full measured-area comparison retains 78.7%, 28.2%, and 10.4%
   under the strict cut across the three distance shells. Retain the
   selection-sensitive far maps with the reference limits.

Reuse all frozen model files and the v3.4 product. Exclude north BASS/MzLS.
Paper work is paused. The final catalog stays on NERSC with checked
partitions, a coverage denominator and an explicit validated scope.

## v3.4 — completed magnitude-limited near-dwarf candidate delivery

The latest [Pro review](chatgpt-conversation://6aeebe6f-8abc-83e9-aeed-c0107222fa1a),
reply `039da124`, narrows the paper's first catalog to a mainly dwarf sample
inside 10 kpc. Baseline `8aba505` preserves the v3.3 research products.

See [development results and external validation design](docs/v3_4_result.md).

1. Start with the archived DECam DR11 PSF photometric envelope from all 13
   existing fields. Census the whole envelope by field, observed r,
   dereddened g−r and usable W1 state. Draw a reproducible
   photometry-only sample with inverse inclusion weights. Add exact
   opened reference matches as a separate development cohort. Compare
   the frozen QRF, nominal SED and v3.3 on the same measured rows.
   Census 61328600 found 1,183,990 objects in 821 nonempty cells,
   17,787 sampled objects and zero exact opened-development overlaps.
   Apply the same observational eligibility to a separate opened
   reference cohort and retain zero application weights on those rows.
   Keep any application contamination claim tied to its own evidence.
   Matched comparison 61328789 completed on 24,376 identities. Historical Gaia and
   spectroscopy products can support separate diagnostic checks. The
   historical 3,250-source reserve yielded zero qualifying references.
   Inventory prospective alternatives against the actual selected
   photometric domain before any new outcome access. Use native DR11
   Gaia DR3 source IDs as a distinct join key from archived model identity.
   Inventory DR20 MINESweeper metadata and genuinely new DR19 Astra
   lineage in the exact application frame with the values still closed.
   Job 61328957 found 288 LCO and six Astra metadata matches, only
   one outside prior evidence. It also found 86,359 uniquely linked
   Gaia identities outside prior evidence. Preserve that same-frame
   Gaia pool and link it to the 17,787-source probability draw.
   The application probability draw intersects 884 unused Gaia identities.
   The APO subset adds 218 targeted matches, all with historical exposure.
   Spectrum counts and Gaia-link counts precede scientific qualification.
2. Select an observable working point and a stricter sensitivity contrast
   using opened development evidence. The common-cut comparison chose the
   frozen QRF for external confirmation. Register both cuts with the frozen
   grz dwarf score and nominal SED near probability. The stricter cut
   substantially shifts the distance composition. Lock the model, selection,
   validation rules and independent evidence before opening any new
   outcomes. Quantify dwarf distance errors, nearby giant inclusion,
   distant giant leakage into the near sample and unresolved evidence.
   Trace matching and representativeness before interpreting contamination
   as a parent rate. Compare distance distributions under the two working
   points and the contamination bounds. Deliver a small set of English
   astronomical figures and distinguish a magnitude-limited result from
   a volume census.
   The closed validation roster contains 23,976 unique strict PSFs,
   including 6,039 new Gaia sources. Roster job 61329405 completed.
   Forecast 61329975 replays the application sample before scoring.
   Evidence job 61329976 binds the evaluator and scores only after
   forecast completion. Figure job 61330275 produced four PNG/PDF sets.
   The unused Gaia cohort has zero rows satisfying both strict astrometry
   and zero-point support. Archived external Gaia evidence supports
   QRF most clearly at r=16–18 with weak-Gaia limits. Check native
   aliases in prior class references against the actual application
   draw before deciding scope.
3. Process all eligible DR11 PSFs in the verified photometric and sky
   domain. Freeze source coverage and retain identity, distance summaries,
   available posterior, near probability, support and flags. Verify
   partition completeness, identity uniqueness and the exclusion ledger.
   Joint support job 61330427 favors a candidate release at r=[16,18),
   dereddened g−r=[0.8,1.4), and W1 states 2 and 4 in the 13 fields.
   Retain both registered cuts and the far QRF posterior. Report weak
   parallax limitations and reference-conditional class composition.
   Use [catalog schema and reading guide](docs/v3_4_catalog.md).
   NERSC field groups 61330683, 61330685 and 61330694 feed catalog
   reconciliation and frozen replay in job 61330696. All four completed.
   Final output has 117,127 primary sources in 37 partitions, including
   96,824 strict selections. Exclusions and duplicate checks reconcile
   all 1,183,990 original qualified PSFs. Replay verifies all 17,787
   application rows and retained 119 numerical flags. Four PNG/PDF
   figures and the release scope are recorded in the result report.

The first configuration only defines census bins and the development
sample, with the final published cuts left to the evidence. The first
inventory is `scripts/run_v3_4_near_development_inputs.sh`.
Near-giant model development and additional structure work are outside
this stage. Paper drafting follows a separate approval in the review chat.

## v3.3 — completed research delivery

The [latest Pro review](chatgpt-conversation://6aeebe6f-8abc-83e9-aeed-c0107222fa1a)
of `f81c9db` is the starting point (reply `51045e85`). The primary
development metric is giant distance recovery given reference class.
The production distance posterior marginalizes class and keeps the far tail.
See [main results, evidence limits and five figures](docs/v3_3_result.md).

1. Inventory the existing PSF reference split, then refit class-specific
   kernels within the projected empirical SED family. Preserve reference
   distance and photometric errors. Use a common reference prior for the
   first paired contrasts. Keep class training quotas independent of target
   prior probabilities. Compare matched development objects to frozen nominal
   and QRF predictions. Iterate within the family and freeze once before
   opening any new outcomes.
2. Export a complete joint posterior catalog for a bounded representative
   footprint. Verify PSF identity, probability conservation, near and far
   branches, support and numerical status. Deliver the principal paired
   distance, reliability, interval and color-space figures.
3. Run one end-to-end structure application with comparable full and
   summarized likelihoods and an independent scoring target. Document
   measured benefit and the evidence-supported scope.

Use allocated NERSC CPUs for fits. The
[reference census](manifests/v3_3/reference_support/by_class_source.csv)
found 5,887 labeled giants among 277,897 eligible training references.
SpecDis supplies 5,654 of those giants. Start with 128 kernels split
64 dwarf, 32 giant and 32 other, using all eligible giants within the
existing 32,768-source budget. Sample the other two partitions by
stable identity rank and retain their inclusion probabilities. Keep
the nominal class mixture outside the training allocation and use the
same reference distance prior for the first paired development test.
The first fit is configured in `configs/v3_3_sed.json`. Its class
samples contain 20,000 dwarfs, 5,887 giants and 6,881 other-class
references. `scripts/run_v3_3_sed.sh` runs preparation, the three fit
partitions and assembly in dependency order. The assembly restores the
frozen nominal class probabilities for the first paired evaluation.
Preparation job `61318404` completed. Fit array `61318405` and
assembly `61318406` completed with all three fits converged. The
[assembly receipt](manifests/v3_3/fit_initial/complete.json) binds 32,768
PSF training sources and the frozen class frequencies. `scripts/run_v3_3_development.sh` compares the
assembled model, nominal SED and frozen grz QRF on opened development
identities. It keeps all admitted labeled giants and stable subsamples
of the other labels. The first decision uses source-error-aware scores,
conditional giant residuals and intervals, and marginal branch behavior.
Development job `61318811` and matched report `61321265` completed.
The report uses the same saved predictions for 3,830 native PSFs.
The candidate's all-object marginalized Gaia gain is −0.0631 nat per
star (95% sky-block interval −0.1736 to −0.0155). On 1,266 labeled
giants it is +0.1358 nat. The candidate remains a research product,
and the catalog retains the nominal and QRF controls. Run the registered giant-conditional
endpoint independently of the unfinished dwarf fit (61321700).
The [paired result](manifests/v3_3/giant_conditional/distance.csv)
has 1,248 primary distance pairs. Median bias improves −5.00% to
−0.32% and severe residuals improve 19.71% to 16.11%. On 302
metal-poor giants, 68% agreement drops 48.34% to 45.70%.
At 20–50 kpc (770 pairs), median bias improves −6.06% to −2.02%.
At 5–10 kpc (53 pairs), median bias worsens +100.28% to +124.50%.
The signed Gaia contrast on 1,266 pairs is +0.0195 nat per star
(95% sky-block interval −0.0017 to +0.0878).
The assembled model reproduces the corresponding giant-conditional result.

The bounded catalog uses one integer-aligned 1° × 1° window in each
of DECam fields 00, 04 and 06, with observed 16 ≤ r < 20.
Within each field choose the tile with the most photometry-only
admissions, with ties ordered by RA then Dec. The first hand-specified
field 00 window had no qualifying rows (job 61319196).
The corrected preparation, job 61320161, completed with 5,341 PSF
identities (2,419 / 1,418 / 1,504). Six have legal weak W1.
The [catalog roster receipt](manifests/v3_3/catalog_inputs.json)
binds the window boundaries and input hashes.
`configs/v3_3_catalog.json` sets the footprint and grid. Prepare the
complete photometry-only roster from the audited v3.0 candidate input
envelope before inference. Keep every admitted identity and the original
optional-band states. The envelope and validation support are distinct.
The prospective intake uses a fixed list of southern DR11 sweeps and
checks older evaluation and fit identities, historical sky blocks, field
configurations and known structure regions. Freeze predictions against
the resulting previously unused Gaia-linked PSFs before signed-parallax
outcomes. The first intake 61320554 failed on a history filename key.
The corrected job 61321873 found zero admissions under the
strict unused-cell requirement. The follow-up keeps the exact
identity, native photometry and footprint guards and records a distinct
source-new role for unused objects in previously examined cells.
Job 61322134 authenticated 1,536 unused identities across four
previously examined 10° sky blocks. No strictly unused block was available
in this search. The [prospective roster receipt](manifests/v3_3/prospective_inputs.json)
binds the closed photometry and the native admission waterfall.
Verified zero historical Legacy aliases in the allocated preflight
job 61322638. Its three NGC288 objects exercise the native and
Gaussian response and the two selection scrambles without Gaia
outcome access. The existing DR19 request has zero native admissions, so it
cannot supply a fresh spectroscopic score. Reuse previously opened
spectroscopic comparisons only with their documented role.

The structure application uses the existing 512-PSF NGC288 cohort.
Fit the common distance using a broad uniform-in-modulus 2–50 kpc prior
and compare it to the published dynamical scale after computing the
response. The full native likelihood and prior-withdrawn per-class
moment Gaussian use identical spatial, background and selection models.
Compare native grid, posterior grid and entry-scramble variants.

Use `scripts/v3_3_reference_scatter.py` to quantify the distance-node
uncertainty carried by the training clouds in color and reference-source
strata. The RMS from reference nodes, propagated flux/dust RMS and
between-source center NMAD are distinct quantities. Job 61321560
completed. The main giant color bin (0.4 ≤ g−r < 0.8, 4,786 PSFs)
has 1.129 mag reference-node RMS and 0.0124 mag g flux/dust RMS.
The reference-node RMS includes the calibrated broad-outlier component.
Use `scripts/v3_3_freeze.py` after reviewing the opened comparison and
the prospective roster. Bind that decision to model bytes, both roster
receipts, development scores, training configuration and analysis code.
The forecast job writes and hashes each prediction before the outcome
job reads Gaia. The submitted chain is freeze 61323428, forecasts 61323429,
Gaia opening and score 61323430, catalog 61323431, structure 61323432,
and saved-product audit 61323433. The freeze, forecast, Gaia score and
catalog are complete. Job 61323989 independently authenticated all nine
arrays, the complete 5,341-object roster and joint probability closure.
The score sensitivity check
61323907 found −0.04975 versus −0.04921 nat at the two grid levels.
Job 61324097 refined eight pairs above 0.02 nat in a separate
sidecar using the frozen model and recorded outcomes. The refined
contrast is −0.04994 nat and leaves the interpretation unchanged.
NGC288 61323432 completed in 6 min 35 s. The full-likelihood
distance is 10.0565 kpc versus 10.2609 kpc for Gaussian summaries.
The held-out dynamical log-score gain is +0.5293 nat. Both estimates
retain a positive distance-scale offset over 1 kpc. Audit 61323433
completed in 14 s and authenticated the catalog, all eight structure
scores, and the prospective prediction and outcome chain. The
[verification record](manifests/v3_3/delivery/complete.json) binds the saved
products. The v3.3 research delivery has no remaining science jobs.

Historical flags are retained. Response expansion, the full simulation
matrix, all-sky reruns and deployment stay outside this stage.

## v3.2 — completed research delivery

The Pro review of 7699299 and the frozen protocol define the work.
See `docs/v3_2_result.md`, `docs/v3_2_requirements_result.md` and the
11-plate `docs/v3_2_atlas.md`. The giant-odds adjustment remains a
research result. The external validation supports zero calibrated
release domains and leaves independent parent contamination unmeasured.

All 288 radial recovery catalogs and the 32-state, 512-PSF NGC288
joint computation are complete. Both likelihoods pass all 14
posterior comparisons. The combined numerical verdict retains 4,732
input failures. The common scale remains conditional on the registered
prior and the previously opened system.

Verify the compact delivery with
`PYTHONPATH=src:scripts:.deps python3 scripts/v3_2_delivery.py`.
The audit recomputes the opened and factorial contrasts and the radial
report tables, checks the external freeze and reference support, and
reconciles the joint outputs and all 11 English PNG/PDF figure pairs.
Preserve the frozen source receipts, failed and refined numerics,
historical versions and deployed v1. Further modeling or validation
requires a new explicit scope.

### Execution record

- Frozen score path, absolute classification tables and reliability complete
  in `docs/v3_2_opened_result.md`, including the frozen QRF distance comparison.
  Recompute compact paired and class evidence with
  `PYTHONPATH=src:scripts:.deps python3 scripts/v3_2_opened_audit.py`.
  The eight rendered plates pass
  `python3 scripts/v3_2_figure_delivery.py --completed-only`.
- Repeat `python3 scripts/v3_2_preservation_check.py` before final delivery.
  The current audit verifies 8,773 protected paths against 7699299 in the
  commit, index and worktree. Check data source digests with the run receipts.
- Fit the population by SED tilt comparison with matched selection. The
  full set of 32 initial shards is complete and verified.
  The compact receipt audit independently counts 26000 broad PSFs and
  3540 candidate PSFs.
  Remaining input shards checkpoint completed row integrals and reuse only
  authenticated rows. Assembly checks the archived shard 00 receipt.
  Independent complete audit verifies all 731 reviewed contexts pass.
  Fitting verifies each check's identity, admission and quadrature recipe.
  Run `PYTHONPATH=src:scripts:.deps python3 scripts/v3_2_tilt_input_audit.py --complete`
  before final input sign-off.
  Array 61259727 uses aftercorr on
  61259514 so each completed input shard can enter refinement. It
  checkpoints the exact flagged (row, identity, admission) contexts.
  Raised the input array throttle from 4 to 5 after all eight pending
  slots reported JobArrayTaskLimit with no running slots. The scheduler
  cleared that reason and retained both downstream dependencies.
  Shards 24 and 25 moved to debug QoS with their existing 30-minute limits,
  within the two-running-job QoS cap. Refinement dependencies still apply.
  Four matched fits (61259811), predictions (61259969), and the paired
  report (61259977) run in dependency order. Broad zero completed in
  75 seconds and its sampler passed. Its 64 source receipts and both
  sensitivity tables are verified.
  Candidate zero completed in debug QoS and passed sampling.
  Broad/free completed in 12m08s in regular QoS and passed sampling.
  Its low entry alternative changes a posterior expected basis count
  by up to 0.650 objects. Candidate/free moved to debug QoS with a
  30-minute limit and completed in 1m51s with passing sampler diagnostics.
  Its low entry alternative shifts expected radial-basis counts by up to
  0.701 objects. Predictions cleared their fit dependency.
  Run `PYTHONPATH=src:scripts:.deps python3 scripts/v3_2_tilt_fit_audit.py --complete`
  after collecting all four compact fit receipts and sensitivity tables.
  All four arms passed ancestry and sidecar verification.
  Prediction 61259969 completed all 526 opened objects and its compact
  output matches all four fit receipts. Paired report 61259977 completed
  in 23s after moving to debug. See `docs/v3_2_factorial_result.md`.
  The fit also records
  fitted-draw entry transfer for both alternative quadrature levels.
  The paired report tracks their distance-bin counts and external scores,
  and decomposes the historical regression with an exact same-object sum.
  Numerical summaries retain flags for each available score channel.
  The opened-sky factorial PNG was rendered and visually checked.
  The remaining zero-tilt population contrast changes size and admission
  together. Register one broad sample of 3,540 PSFs and fit both tilt
  modes with the original broad normalization. See
  `docs/v3_2_tilt_size_protocol.md` for the draw and opened-only scoring.
  Fit jobs 61274143/61274144, forecast 61274145 and paired
  scoring 61274146 completed. Both sample exports agree exactly.
  See the equal-size contrasts in `docs/v3_2_factorial_result.md`.
- Decompose giant branch availability, suppression and class-conditional
  distance error using the registered strata. Frozen class probe job
  61260227 completed on 519 opened PSFs. See
  `docs/v3_2_opened_probe_and_count_result.md`. Registered one posterior
  giant allocation adjustment in `docs/v3_2_branch_protocol.md`.
  Opened development job 61273353 completed on 526 PSFs with zero
  numerical flags and verified class-conditional distance invariance.
  Apply the same fixed transform on independently evaluated grids via
  `scripts/run_v3_2_branch_forecast.sh`. The registered decision binds
  the development completion, four-arm source, candidate/free fit,
  and the new forecast implementation.
  Candidate forecasts are 61273481 for common scales and 61273482 for
  DR20. The common-scale candidate finished with 92 numerical passes
  among 103 PSFs. Final freeze and scoring 61273526 completed. The HST
  comparison retains the positive candidate distance bias in both systems.
  DR20 candidate 61273482 completed with 1,025 numerical passes among
  1,117 PSFs. Four-view freeze and scoring 61273704 completed. See
  `docs/v3_2_external_result.md` for matched gains, calibration failures
  and support limits. Retain the frozen comparisons and all flags.
  The atlas links the source-bound, visually reviewed Gaia and HST plate.
  Reproduce the compact freeze and score reconciliation with
  `python3 scripts/v3_2_external_audit.py`. The two assembled forecast
  receipts are archived alongside their native admission records.
  The factorial report includes same-object class-score contrasts with
  the four frozen photometric probes.
- Run scoped narrow-structure and numerical diagnostics. Registered 288
  catalogs in `docs/v3_2_radial_protocol.md`; design job 61260010 complete.
  The atlas shows all 288 realized after-selection member fractions.
  All three original direct pilots in 61260177 timed out. Direct 000
  follows as 61260934; empirical 128 (61260935) and prior-predictive
  256 (61261884) use completed repeat-00 cache 61260465.
  Catalog 128 completed with both numerical verdicts passing. Its true
  width of 0.08 mag falls outside the local 95% interval [0.096, 0.998] mag.
  Direct 000 completed in 29m35s. The local sampler fails Rhat and ESS
  despite passing all entry and count checks. Keep the first matched
  model/empirical comparison in the fitted subset.
  Prior-predictive 256 completed. Its local sampler also fails Rhat
  and ESS, with all entry and count checks passing.
  Exact direct/cache verification 61261765 completed and passed on both
  pilot arrays of 128 contexts. Cache array 61266329 (repeats 01–31,
  max five concurrent) has cleared that dependency. The throttle was raised
  from four after all 16 queued children showed JobArrayTaskLimit with no
  active child. Slurm cleared that reason and preserved the recovery
  dependency. Repeats 16 and 17 moved to debug QoS with 30-minute limits.
  Both completed in debug with the existing afterok dependency intact.
  Repeat 18 completed in regular QoS. Repeat 19 completed in debug,
  retaining its original array membership.
  Cached recovery 61266369 covers 285 nonpilot catalogs with at most
  eight concurrent tasks. All 285 tasks have cleared their authenticated
  cache dependencies.
  Recovery catalog 1 (61274913) completed with an 8 GiB request and
  peaked at 1,986,216 KiB. Both fits are archived. The local sampler
  fails Rhat and ESS. The remaining pending recovery tasks now request
  8 GiB in place of inherited full-node memory.
  All three pilots completed. Report 61266374 waits for the recovery array.
  Workers retain authenticated completed rows across allocation limits.
  All 32 cache receipts and 4,096 integration contexts pass
  `python3 scripts/v3_2_radial_cache_audit.py --complete`.
  Repeats 22–31 completed in debug. Catalog 002 moved to the
  vacant debug queue and started with its 8 GiB request.
  All 288 catalogs have verified compact outputs. The 32 fixed-truth
  strata and 32 prior-predictive catalogs are complete.
  Catalogs
  004–008, 011, 016, 020–022, 031–034 and 039–042 pass in both arms. Local fits in 009,
  010, 012–015, 017–019 and 023–030 fail sampling and pass integration.
  The broad fit in 112 has one divergence and passes integration.
  Catalog 032 completed in CPU shared QoS in 5m38s with eight CPUs
  and 8 GiB allocated. Catalogs 035–038, 045–076 and 079–127 were moved to
  the same QoS within the original array. Catalogs 035 and 036
  finished there with both fits passing. The debug results for
  043 and 044 also pass. Catalogs 077 and 078 moved to debug.
  Slurm canceled 037 and 046 before either result directory was created.
  Retry array 61278909 uses the original recovery script and cached inputs.
  Both retry tasks completed in debug, and both fits passed in each.
  Slurm later canceled 096 and 098 before writing their result directories.
  Both tasks in debug retry array 61280724 completed with the same
  cached inputs. Both fits pass in each archived catalog.
  Seven empirical-SED tasks (130, 131, 133, 135, 137, 140, 143)
  were canceled before an output directory was created. Debug QoS
  rejected the seven-task submission under its submission limit.
  Debug retry 61282072 completed and both catalogs are archived.
  Catalog 131 retains its local sampling failure. Retry 61282256
  completed for 133 and 135. Retry 61282714 completed for 137 and 140.
  All four results are archived. Slurm canceled 165 after 19 seconds
  before writing any result. Retry 61283254 covers 165.
  Both retries, 61283177 (143) and 61283254 (165), completed and are
  archived. After the original array finished, report 61266374
  ran in debug and completed in 22 seconds. Its compact outputs
  and both visually reviewed coverage plates are archived.
  Final reporting pairs broad and local count error by catalog and
  retains missing or excluded catalogs in the coverage bounds.
  Collect per-catalog receipts and numerical and recovery CSVs plus
  the final report. Use `python3 scripts/v3_2_collect_radial_results.py
  CATALOG ...` for batches of completed per-catalog outputs.
  Use its `--completed` mode to fetch up to 32 new successful Slurm
  tasks and reconcile each raw job ID with the output receipt.
  Run `PYTHONPATH=src:scripts:.deps python3
  scripts/v3_2_radial_report_audit.py` to reproduce all seven
  derived tables with the frozen design and individual results. This
  audit also requires the exact source inventory and checks fitted-arm
  declarations against the per-catalog tables.
  Render the fixed-truth and prior-predictive coverage plates with
  `python3 scripts/v3_2_radial_recovery_figure.py` after the full report.
- Prepare the DR19 Astra identity inventory following
  `docs/v3_2_reference_intake.md`. Archive acquisition 61260678 completed.
  Initial index 61260891 exposed a release-column mismatch. The corrected
  census 61264018 recovered 39,505 exact-identity requests. Native match
  61260892 found 100 exact primary rows and admitted zero because all
  failed photometric entry. Job 61267191 verified that all 100 fail the
  grz mask, grz fraction quality and low-reddening conditions. Assess a
  separate outcome-closed acquisition route for the same science domain.
  The empty DR19 comparator 61261381 was canceled before execution.
  DR20 BOSS MINESweeper acquisition 61267444 completed. The LCO identity
  census and source limitations are in `docs/v3_2_minesweeper_intake.md`.
  Census 61267684 completed with 7,297 native match requests. Native job
  61267848 found 7,292 primary PSFs and admitted 1,117.
  DR20 comparator 61271028 hit NODE_FAIL. Replacement 61272013 completed
  in 8m02s on a different node. The receipt binds all 1,117 PSFs and 1,107
  candidate admissions. Old target has one numerical flag. Nominal and
  QRF have none. Job 61268949 failed on the
  nonuniform input grid and its log is retained. The corrected wrapper uses
  uniform likelihood grids and inserts reporting boundaries during integration.
  Photometry audit 61269472 verifies 53 sky cells and confirms that all
  1,117 objects have r0 < 18. There are no weak-W1 rows.
  Freeze model, rules and new reference roles before
  scoring the new validation outcomes. DR19 receipt/evidence scripts bind
  all four complete forecasts and verify the exact reference row pointers.
  The paired evaluator covers signed Gaia, class and teacher distance/entry.
  Reliability bins and expected versus observed counts use the same
  qualified reference rows in each view.
  The frozen nominal, historical target and QRF forecasts for DR20
  follow nonempty native admission and freeze the exact photometric candidate gate
  for all native PSFs. Report paired and absolute metrics inside the
  candidate gate and across the complete native reference cohort.
  Candidate forecast awaits the mechanism decision.
  After the forecasts are assembled, the final evaluation Slurm entry
  point runs freeze, evidence access and scoring in that order.
  The opened-label coverage and requirements for a parent-matched
  contamination measurement are in `docs/v3_2_contamination_support.md`.
  Job 61275998 checks exact reference identity coverage against the
  frozen 3,540-object application frame and 3,003 high-q subset.
  This audit only reads native identity payloads and archived selection.
  Moved the queued audit to the vacant debug allocation after the cache
  array finished. It completed 0:0 in 16 seconds. All three cohorts
  have zero exact overlaps with the parent and its high-q subset.
- Inventory new common-distance HST methods. Job 61262297 admits 77 PSFs
  in 47 Tuc and 26 in NGC362. Frozen comparator job 61269026 completed.
  Each of the three controls passes its forecast numerical checks on
  103 objects, and 80 pass the frozen candidate photometric gate.
  The allocated final
  runner binds all four forecasts before evaluating both HST scales.
  Keep the existing v3.1 system as an opened control.
- Trace the 33 frozen conditional count failures with a statewise weight
  versus response audit (61260338 complete, all 33 weight-only at the
  worst bin). NGC288 odds test 61259650 completed at fixed distance order
  64. Both branches pass 512 to 1024 and retain failures at 256 to 512.
  Added-distance pilot 61260630 passed all 15 checks, with exact native
  closure at the old nodes. Full 32-state integration uses the registered
  levels with per-state checkpoints (61263907). State 00 completed and
  passed 2,560 context checks, including closure on archived nodes.
  State 01 also closed on archived nodes. Two of its 512 Gaussian
  native log-response checks exceeded 0.02 nat and remain flagged.
  State 02 passed all 2,560 checks.
  State 03 closed on archived nodes. One Gaussian grid check and all
  512 independent-entry-seed absolute checks fail. Retain them for
  the entry-axis comparison across states.
  State 04 passed all 2,560 checks.
  State 05 passed all 2,560 checks in 1h25m40s.
  State 06 passed both native grids, the independent seed and archived
  entry closure. The previous entry level exceeded its absolute
  0.0005 tolerance in 424 of 512 contexts. Keep the flags in the joint run.
  States 07 and 08 each passed all 2,560 checks. Ten states have
  verified receipts.
  Slurm showed one running state and 22 pending states with
  JobArrayTaskLimit. Raising the cap from four to five cleared
  that reason. The joint report still depends on the full original array.
  State 09 (61275388) completed in 1h25m25s under 32 GiB and a
  3-hour limit. Its batch peak was 10.95 GiB. Retain its one
  Gaussian native flag (0.0404 nat absolute). Applied the tested
  memory and walltime to the 22 pending states, with the original
  array and the joint report dependency verified in Slurm.
  States 10–14 started in CPU shared QoS. All remaining states
  15–31 are queued in shared within the original array with
  32 GiB and a 3-hour limit. The joint dependency is intact.
  State 10 completed in 2h16m12s. Eleven states are archived.
  State 10 retains one Gaussian native flag and 512 independent-entry
  seed flags. All archived-node closure checks pass for that state.
  State 11 passed all 2,560 context checks. Twelve states are archived.
  State 31 started in the slot released by state 10.
  States 12 and 14 completed. Each retains one Gaussian native flag
  and passes the other context checks. Fourteen states are archived.
  State 13 passed all 2,560 context checks. Fifteen states are archived.
  After radial recovery finished, increased the NGC288 array cap from
  five to seven. Slurm cleared JobArrayTaskLimit for the pending states.
  Each pending state retains 32 CPUs, 32 GiB and a three-hour limit.
  States 19 and 20 started in the two added slots. The array has
  seven running states and ten pending at that checkpoint.
  After all seven slots filled, Slurm reported JobArrayTaskLimit again.
  Raised the cap to nine and verified the joint job dependency.
  States 21 and 22 started. With nine running and eight pending at
  JobArrayTaskLimit, raised the cap to 12. The pending limit cleared
  and the original full-array success dependency remains in place.
  States 24 and 25 started, filling the 12 slots. Raised the cap to
  17 for all remaining states; the joint success dependency is intact.
  Slurm started states 26–30, so all remaining states are now running.
  State 15 completed and retained 206 independent entry-seed flags.
  Both native comparisons and archived entry closure pass. Sixteen
  states now have verified receipts.
  State 31 completed and retained 508 previous-entry-level flags.
  Both native comparisons, the independent entry seed and archived
  entry closure pass. Seventeen states have verified receipts.
  State 16 then passed all 2,560 checks, bringing the verified total
  to 18 states.
  States 17 and 18 also completed, bringing the verified total to 20.
  State 18 passed every check. State 17 retained 512 independent
  entry-seed and 512 previous-entry-level flags.
  State 19 passed every check, bringing the verified total to 21.
  State 20 completed with 512 flags each for the independent entry
  seed and previous entry level. Twenty-two receipts are verified.
  States 21 and 22 bring the verified total to 24. State 21 retains
  512 previous-entry-level flags. State 22 passed every check.
  States 24 and 26 passed all 5,120 checks. Twenty-six receipts are
  verified, including state 31.
  States 23, 25 and 27–30 completed. All 32 receipts are verified.
  Slurm cleared the dependency for job 61263908 and queued it for
  priority. Collect the joint report after successful execution.
  The two-axis evaluator 61263908 completed in 1h13m35s after all 32
  states passed Slurm execution. Use
  `python3 scripts/v3_2_structure_distance_audit.py --collect-completed`
  to collect each successful state's `complete.json`, `checks.csv`
  and checkpoint `inputs.json` against the Slurm raw job ID, then run
  `python3 scripts/v3_2_structure_distance_audit.py --complete` for final
  receipt and per-context verdict reconciliation.
  Production receipts also reconcile the source code hashes and the
  three large input hashes against the frozen native-response receipts.
  The joint evaluator exports the final PSF membership pairs and
  conditional, shared and total count covariance as compact CSV tables.
  The report collector archives the joint receipt, five CSV tables
  and branch comparison JSON. Run
  `python3 scripts/v3_2_structure_joint_audit.py` after the
  32 input receipts and joint tables are available. The joint audit
  reports input failures by check, early distance-transition failures
  and the final integration verdict separately.
  Render the paired membership and covariance comparison with
  `python3 scripts/v3_2_structure_joint_figure.py`.

## v3.1 — completed research delivery

Current objective: preserve the completed v3.1 deliverable; final source-bound
delivery gate passed. The final commit is synchronized before goal closure. All authorized science
computations, nine result reports and22visually reviewed plates are complete.
Scientific rejection remains: no adopted correction/calibrated domain, no measured
independent fullcandidate contamination, no new independent NGC288 scale recovery.

### Current execution snapshot

- All102transfer states,64response probes,176radial catalogs/352arms and once-opened
  external validation complete. Finalscore audit432132checks;183tests pass.
- All32structure states assembled oncompute; originalnative490/entry11052flags
  retained,0unresolvedpreparatorycontexts. Both joint quadratures fail; both65536
  shared-countdraws pass but cannot override posterior rejection. Finaldomain
  join3540PSF/fixed3003highq/75cells/30occupied establishes0calibrated cells.
- All22English plates visually reviewed and319unifiedfigure checks pass.
- All21requirements and current narrative authenticated; actual full delivery
  gate passed. Finalcommit/sync is checked after freezing this record, before
  closing the goal. No sciencejob remains. Do not submit newmodel/refinement/
  catalog/deployment/timer/agents.
- Future science requires a newly authorized frozen scope. Evidence gaps and
  failure causes are described in docs/v3_1_result.md, not deferred as hidden jobs.

The historical execution notes below are preserved for recovery; this snapshot
supersedes their pending-job and partial-delivery statements.

### Milestones and current evidence
- Resource execution: all4exactresponse groups61229862 completed; full64state
  report61221949completed6m49; fullresponse scientificresult/2plates accepted
  asartifacts, notscientificcalibration (newESS1.023628, original/pooledfailed). Structure-native replacement61231239 (max7pairs, unchanged
  32workers,max2nodes) submittedafter56zero-runtime cancellationproofs;8prior
  completehashes retained. Twoactual-product structure figure scripts prepared;
  full32state application/render/visualreview stillrequired.
- [x] Read latest full Pro review/related chats (noDOCX), register goal/roles/ledger.
- [x] WP1 implementation and scientific interpretation complete; correction NOT
  accepted. Source-backed docs/v3_1_mechanism_result.md,76checks/28sources;
  all11882stratified contrasts retained. Same1542development stars/17386views and
  pairedclass/FeH/band/prior contrasts complete. Response12 targetprior worsens
  evolved reference performance. Six-parameter luminosity correction has32shared
  sky bootstraps;96numerical/15heldout guards pass but evolved scatter is weakly
  constrained. Full latent2589views plus failure pairing complete: low-negative
  evolved297primary references still87.6635%severe |dmu|>1; negative-flux outliers
  alone do not explain giant failure. Rare unknown/W2 support flags retained.
- [x] WP2 target/systematic comparisons complete; full radial experiment/report
  complete. All176catalogs/352arms retained: broad163/local105pass,97bothpass.
  Originaltimeouts andterminalfailures retained. Correctedreport61229960
  COMPLETED45s; exact SharedCounts normalization comparison replaces raw-weight
  comparison only (old61228930FAILED22s retained). Correlatedsummary61228931
  COMPLETED16s/29304rows. All21empirical-source scenarios collapse toone source
  block; no source interval. ThreeEnglishplates/10panels visuallychecked,
  1823artifactchecks; fullscience/limitations in docs/v3_1_radial_result.md.
  Narrow4kpc/.08all8numericalpass butlocation3/8,width0/8coverage despite
  countL1 38.08%→24.66%; notscientificacceptance.
  Native target26000rows across34corrections complete,258fineaudits allpass.
  Direct entry all16shards complete:26000objects/29540envelopes allpass;
  initial61222996/61222997 resourcegroups bothTIMEOUT; exactresumes61223947
  (6–9)/61223978(10–13), unstarted14–15group replaced61223886. Alloriginals
  preserved. Assembly61219399 COMPLETED28m10/allpass; jointrepack61222999 passes.
  Candidatezero61224010 COMPLETED1m49:512countMCfailure retained,
  2048retained passesallsampler/bridge/count/numericalgates. Remaining101states
  running/queued61225864; skipbatchindex34 preservespilot. Ensemblejobs broad
  61225883/candidate61225884/holdout61225886 waitforexactgroups0–8/8–16/17–25.
  All34candidate states pass2048; ensemble61225884 completes18s. MainESS21.17325,
  maxstateweight.07015244; acceptedFalse because seed absolute logZdelta.248538
  exceeds.05. Probability/count/weight sensitivity gates pass; do not replace
  mainwithcut orrelax evidence gate. All34broad conditionalstates nowpass:
  33at2048 andstate23at8192. Original512/2048failures retained; group61225864_5
  TIMEOUT30m12 duringjointcounts preserved. Exactcount-onlyresume61232648
  COMPLETED25m13, allthreecachedfits reused andfinal8192sampler/bridge/countpass.
  Broadensemble61225883 COMPLETED24s/authenticatesall34payloads; mainESS30.97863
  andmaxweight.0379785 butabsolute logZseed+.600975/previouslevel−6.637352 fail
  .05gate. Zero/point/main rejected; cutpasses butnotreplacement. 229actual
  compactchecks pass; candidatecompact also229checks passafterretrieving25
  missinglocalmarkers againstensemblehashes (no rerun). Floatingweight/count roundoff andinitialcheckerfailure
  preserved separately, productiondata/scientificgates unchanged.
  All34 holdout statescomplete:33at2048/state1at8192; originalfailures retained.
  Lastgroup25 COMPLETED8m00; ensemble61225886 COMPLETED25s. MainESS30.91517,
  maxweight.0462794; absolute logZseed+.464854/level−5.016593 fail.05gate.
  All229compactchecks pass, cutnotreplacement. All102conditionalpopulation
  fits/threeensembles complete; full102state predictive transfer remains.
  Fullensemble andfixed3003-ID highq61226224 complete6m17, inheritedmainflag;
  expectedfar8.00304=.266502%, notmeasuredcontamination; MCprecision retained.
  Heldoutfields12/4/6 frozen;
  Pendingtransfergroups5/17 containing8192states now2h (4x17–18min estimate
  exceedsold1h). Guarded12-state2048resourcepilot61237364 COMPLETED18m39:
  all12states/96conditionalchecks pass; singlechild1.485GiB/batch19.42GiB,
  all57originalsources rechecked. Pilotzero-runtimecancelsonlygroups3/4/6.
  Measuredsameexecutor rollout61238249array0–4%2 nowqueuedfor60states after220
  sourcehashes and15zero-runtime cancellations (old7–16/19–23). Report61231678
  nowwaitsretainedoriginal5/17/24/25 +replacementarray+holdoutensemble, no
  canceledparent/children; max2packednodes, originalarraythrottle2 retained.
  Firstrollout61238249_0(raw61238416) COMPLETED18m31:12executionsverified,
  90/96numericchecks pass;6candidate0–5 broad-entry_level countchanges
  .60561–.66554>.5 retained. Broad28–33pass. Heldout28–31also COMPLETE17m34/32numericchecks pass. Secondpack61238249_1 COMPLETE17m41, candidate6–17eachretainonecountgatefailure;
  holdout32–33 COMPLETE17m21/16checks pass. Thirdpack61238249_2 COMPLETE18m45/85of96checks pass, candidate20passes
  all; other11retainbroadentry_levelcountfailures. Total70/102transferoutcomes,
  1401reproduciblecompactchecks pass,29originalnumericfailures retained.
  Firstsixcandidate in-sampleunitjointESS1–1.015broad versus848.225–996.181
  candidate;12/24basejointsupportdiagnosticspass, notindependentvalidation.
  Existinginitialentrypilot61239060 promoteddebug30 after101sourcehashes and
  >18actualsingle-state timings; combinedruntime unmeasured/no wideradoption.
  Existingresume61239061 promoteddebug30after414loggedstructurecompletions
  andfreshcap; actualcacheverification oncompute, no duplicatewriter.
  Lasttwoholdoutstates task25 andwholeholdoutensemble arealreadycomplete.
  Firsttrueholdoutgroup18 completed17m56/states4–7,32numericchecks pass butall
  16basejoint supportgatesfailESS; unitESS5.147–10.017(broad)/2.458–10.558(candidate).
  Populationfitexcludesfields4/6/12; complete102state mixturestillrequired.
  Entry12/13completed13m21/13m07 with12/512originalflags retained.
  Initialentrypilot61239060 nowqueuedfor30/31 (same32workersperstate);
  101smallsourcehashes authenticated,4payloadhashes checkedoncompute. First
  proposed13/14abort leftthosewriters intact;30/31 bothcancelledzero-runtime.
  Controller31expiry recoveredvia fullparentarrayaccounting. Originalentry
  arraythrottle is4; originaltransferarraythrottle2. Actualpilotmeasurement
  stillrequired beforewiderpacking. Entry9original512failures retained; existing
  pendingentry10/11/refinement2 promoteddebug afterfreshcap check.
  shared whole-field predictive/count transfer andreport drivers nowready, with
  proper joint-state integration and explicit out-of-sample/support flags.
  Independently regenerated32SED refits nowcomplete: exactgroup7resume
  61227619_7 COMPLETED14m07, allfourconverged at25/26/21/18iterations. Original
  timeout/checkpoints retained; all64probe/refinement/report outcomes nowcomplete.
  New32numericpass butESS1.023628; original/pooled blockedbyone response9target
  nativefailure. Fullresponse result and2visuallyacceptedplates delivered.
  Matched64-response fixed-prior probes frozen128target/256seen-development,
  pilot old12/new1004 completed61220906 and both pass; remaining62probes submitted
  with individual refit dependencies. Development numericalsidecar driver now
  preserves originalfailures andrequiresall64inventories before finalreport;
  response0all3originalfailures pass.005sidecars, all256objects retained.
  These are not26kpopulation-marginal evidence.
- [x] WP3 frozen final evaluation and evidence-gap audit complete; scientific
  validation fails, no calibrated-distance claim. Roles frozen:170strictnewsky+356source-new
  seen-sky field and3032NGC1261common-scale PSF objects. Only9precisedistances in
  strictnewsky; no new far-field precision evidence. All3558reference-prior
  numerical sidecars pass:field526at.01;common2998at.01/26at.005/8at.0025.
  Originalflags retained. Allpredictionfreeze61226412 COMPLETED5m33/53725artifacts; fieldreference
  association61226762 openedreference at14:50:09UTC afterimmutablefreeze;
  associationcomplete15m37:494signedGaia/40negative,126wholecohortprecise
  distances;0MWSmatches. Final target-prior
  identity computed withretained numericalflag. Both8-ID targetprediction pilots
  numericalpass; fullfield61226370 completes4m28, all526numericalpass; fullcommon
  61226371 completes23m53, all3032numericalpass; originalensembleflagretained.
  Sharedfield checkpointreuse verified. Oldtargetfield61222759 completes526objects/allpass;
  common61224421 completes22m43, all3032pass. Finalfreeze/evidence/nine-view score drivers andprotocol
  nowimplemented with exactidentity/hash closure and actual saved-resolution tail
  checks. Dependency-gated evidence61226762/64,score61226763/70,report61226775,
  domainavailability61226776/relativescreens61226777 submitted; dependentexecutionpending. Shared-scale/sky aggregate report nowimplemented; strict
  candidate admission/primary versusoutside-domain report protocol added, exact
  application3540mask reproduced by61224943(20s). Field519/526 andcommon1732/3032
  in samecandidate domain; others retained outside-domain. Same-ID MWS/VAC channel
  association/scoring implemented; bothassociationscomplete (common2419signedGaia/996negative; oneHSTscale).
  Fieldscore61226763 complete4m37:all4734scorenumerics pass,1578inheritedflags; commonscore61226770complete5m00:27288rows/72scorenumericalfailures
  on38objects, allretained; mainperobjectscorenumerics pass. Report61226775
  COMPLETED6m05; bothcohorts/nineviews retained. Newsky Gaia main-oldtarget
  -0.8143nat[ -0.9342,-0.6137 ]on166stars/9cells; NGC1261candidate1732median
  distancebias-49.05%, onecommon scale. Exhaustiveaudit61228029passes432132
  artifactchecks; all72newscorefailuresareGaia. No scientificacceptance. Fullsource-qualified
  report v3_1_final_validation_result.md documentszero5–10kpcnewskyreferences,
  no precise distancesfor77poornewskygiants, andhighqreference-selection gaps.
- [ ] WP4 product-matched evaluation/high-q counts/domain/structure example.
  Exact main candidate mode decomposition is complete: all 8 shards / 3540
  objects / fixed 3003 high-q; report 61227828 completed 6m15. All per-object
  gates pass, inherited main evidence failure remains. Multimodal 2241 / 2013;
  overlapping class/binary/parent responsibilities are not physical labels.
  One English plate / four panels inspected; 3613 actual checks pass. Original
  pilot roundoff failure and exact retry preserved; full results and modes stay
  source-linked in docs/v3_1_candidate_modes_result.md.
  True-distance Gaussian correction integral and shared count/numerical-transfer
  foundations implemented/tested. Joint response61220368 all26000rows pass.
  SeenNGC288512photo-only reference-ensemble structure protocol registered,
  analytical baseline withdrawal/entry/math foundation tested; preparation61221747
  complete61221747. Nativepilot7/512initialfailures allpass.005sidecars61222475;
  all32native/refinement states nowcomplete, originalfailures retained. Entrypilot all6branch-context gates
  pass aftersame-integrand2^23extension61222758. Originalfailure preserved.
  All32state entry61223167/refinement61223172 underway; queuedrefinementindices
  extendedto3h. Originalrefinement0 TIMEOUT30m27; terminal/absence/sourcehashverified,
  unstartedresume61225943replaced byresource-only32workerpilot61228245debug30min
  afterterminal/absence/hashchecks. PilotCOMPLETED26m06:all512contexts/1024
  branchrows pass,original512failures retained; maxchildRSS3.967GiB. Prepare
  same32workerexecution nowarray61229422for30states2–31 aftercorr61223167;
  originalstate1nowcomplete1h58m16/all512pass; refined3complete2m28/all512pass
  with24originalfailures retained; refined4complete8m54/all512pass with124originalflags; refined7complete6m35
  with81originalflags,0unresolved. Pendingstates2–31 now1h
  (>2x exact32-worker pilot), max3nodes; native/refinedall32complete,490original
  nativefailures retained and32/32refined markerpass. Fullpayloadcheckinassembly.
  Complete-state chain submitted: assemble61232760 -> infer61232761 ->
  report61232762. Assembly nowrequires explicitunfinishedentry14–29, pilot61239060,
  refinement2resume61239061 andallunfinishedrefinement5/6/8–31 children;
  completednative/entry/refinedstates authenticated. Canceledparent andtimedout
  child excludedonlyafter source/accountingproof. Refinement2TIMEOUT30m04
  retained; sameadapter resumesonlyunfinished per-context/per-seed checkpoints
  under1h allocation. Ref30/31 dependonpilot beforeassembly. Allstates/numerical gates mandatory. Pendingentry1–31limits now30min basedon
  13m37pilot; pendingrefinements now1h (>2x exact32-worker pilot). Pending
  populationgroups restored2h afterbroad23timeout; originalcheckpoints/seeds/scientificschedules unchanged. Separate shared realizedcount/seen-Gaia
  comparison report nowimplemented/tested, notrun; originalpriors/likelihoods unchanged.
  Photometry-only75-cell grid andpost-freeze domain evidence/support drivers now
  implemented/tested; photometry-onlypreparation61225647 completes8s/allPSF,
  no outcomes read. Post-freeze evidence 61226776 completed 5m03: 30 occupied
  candidate cells; 2810/3540 candidates lack precise new-sky references in their
  cell. Mean unsupported model distance mass 79.5834%; complement not validated.
  Two English plates / 12 panels inspected; 1309 actual checks. All 600 joint
  count groups conserve objects; nine precise new-sky AstroNN references occupy
  five photometric cells. Source dependence and inherited main failure remain.
  Relative screens complete; final scientific adjudication requires remaining
  population/transfer and structure results. See v3_1_domain_evidence_result.md.
- [ ] Final reproducible reports/ledger/README/AGENTS/visual QA and safe sync.
  Integrated methods nowin docs/v3_1_methods.md, source-linked to protocols, status, ledger and the completed external report;
  equations/product identities cross-checked against code. This isnotfinalacceptance.

### Validation and next actions
- Source-level review now coversall21 ledger requirements/68evidence bindings;
  E3/E4/F1/F2/F3 remainpending. D2/E2 explicitlyretain unavailableindependent
  calibration/contamination evidence andscope limits. Finaldelivery additionally
  requiresfinal_requirements_review.json with exactcurrent IDs/text, authority
  hashes, findings/limitations andactualevidence. Partialreview cannotclosegoal.
  Syntax/currentmissing-full-review guard pass; fullsuccess stillawaitsproducts.
- Current baseline guard verifies6976 tracked baseline files in worktree AND index,
  and rejects additions outside v3.1 namespaces. Final delivery repeats it live.
  Four temporary-repository regressions pass; full183tests pass7.58s/164source
  hashes. Previous179-test evidence retained. Current missing-input guard passes;
  complete structure/domain products stillrequired for a successful final gate.
- Full102transferreport61231678 COMPLETED1m15,625actualreportchecks/96countgroups;
  allmain inheritedevidence failures and4mixed-sensitivity failures retained.
  HoldoutunitjointESS103.872broadpasses/21.669candidatefails; broad→candidate
  ESS388.104buthalfdelta.8532fails. TwoEnglishplates/12panels visuallyaccepted,
  158source/formatchecks; now19/22plates. Committedreview provenanceaudit
  nowpasses270checks over19plates; final22guard remains.
  Existingstructure24andnew25promoteddebug30 afterfreshcap; no newjobs/science.
- Finaldelivery gate scripts/v3_1_delivery.py prepared: requiresactual102transfer,
  all32structure/assembly/posterior/counts, ninewrittenreports,22visuallyreviewed
  figures, freshunitrecord andcompletehash-boundnarrativereview. Syntaxandactual
  missing-input rejection pass; no finaldelivery marker exists oracceptanceclaimed.
  Freshscientific tests106v3.1pass; completev3+v3.1suite179pass6.62s/162sourcehashes.
  Collected52missingnative/refined-native markers (now32each), PSF/state/source
  andoriginal-markerhashlinks checked; largepayloads remainallocatedassembly.
- Unifiedfigure checker scripts/v3_1_figure_delivery_check.py defaults toall22
  namedplates; latestaggregate verifies19plates/270checks. Earlier17plate/240
  snapshot andmissing5guard retained. Renderandvisuallyreview structure2/domain1,
  commitacceptance provenance, thenrunfull22check; scientificacceptance separate.
- PredictiveESS isweight concentration1/sum(w²), notautocorrelation-adjusted;
  interleaved4chain parity compares0/2versus1/3. Report/figure wording clarified,
  productionvalues/frozen thresholds unchanged. Reauthenticate19figureprovenance
  afterlabel-only visualreviewcommiteca7352:270checks pass, originalrowsunchanged.
  Finaldelivery gate additionallyrequiresall16384structurestatus rows,512sameIDs,
  fixedroworder, explicitflags andper-state original/refined marker reconciliation.
  Syntax/currentmissing-input rejection pass; fullsuccess awaitsactualmatrices.
- All102/102conditionaltransfers authenticate2042compactchecks;33original
  numericflags (candidateexcept20) retained. Fullcandidate34 conditionalbase
  support passesonlysamecandidateenvelope; all30collectedheldout conditional
  supportgatesfail. Original5COMPLETED17m34/all4pass, broad34complete; onlyholdout0–3
  fromoriginal17 werepending; nowCOMPLETED17m33/raw61235900/all4pass.
  Existingreport61231678 promoteddebug30 after108sourcehashes/zero-runtime/
  dependency-null/freshcapacityproof; no newsubmission, fullmixturenowcomplete625checks/2plates.
  Same2048/8192workload measuredparallel, sodebug30
  fororiginal17 afterpending24returnedregular30. InternalQOSregular_1failed;
  publicregularsucceeded, originalerrorpreserved. No mixtureacceptance.
  Refined11/23 complete10m36/2m06/all512pass, original134/3flags/10checks each;
  refined21also complete8m32/all512pass, original103flags/10checks retained.
  Refined9/22complete25m51/10m38, original512/133flags retained.
  Refined19complete11m01/original153flags;13/26complete21m50/10m53,
  original512/149flags. Refined14/20also complete19m17/17m06, original268/233
  flags retained. Newarray17/raw61247266 COMPLETED21m29/all512pass,512oldflags.
  Newarray18/raw61247267all512pass,397oldflags; Python1052.386s.
  Newarray15/raw61246950 COMPLETED21m24/all512pass,512oldflags; Python1273.713s.
  Total32/32refinements authenticate702groupedchecks withnewreproducible
  refinementcompactchecker;11052originalfailedcontexts/0unresolved preserved.
  Missing32stateguard passedwithoutoutput. Localmissingresourceaudits3/4/7
  retrievedagainstunchangedmarkerhashes; no scientificrerun.
- One64-worker pilot13 submitted61244889 aftersource/zero-runtimeproof,
  heldsubmission/dependencyrepair/release. 320GiBguard, unchangedoriginal
  function/seed/inputs. Pilotcompleted21m50/Python1293.38s/all512pass; batch
  199.7GiB/maxchild<4.1GiB. Preparedsameexecutorarrayforpending15–18/25/27–31,
  Array61246935nowholdsremaining15–18/25/27–31, max3newnodes plusoriginal
  sparse14/20/24<=6. All10oldwritersprovedCANCELLED/zeroelapsed/noAllocTRES
  andqueueabsent; oneheldsubmission, repairedassemblydependencies before
  release.40receiptchecks/19sourcehashes pass. Last31controllerexpiry and
  twofailedrecoveryguards preserved; no repeatcancel/duplicatewriter.
  Subsequentdebug15/16queueadjustment returned successfully, bothpromoted.
  Collectedhash-verifiedjournal/complete; earlierlivecommand not repeated.
  Disjointnewchildren17/18 promoteddebug30 underfreshcapacity, reserving space
  for15/16 andlastheldoutgroup; no duplicatewriters/newsubmissions. Lastheldout
  original17nowcomplete; originalstructure14/20complete,24retainedregular30.
  Originaltransfer5complete;17promoteddebug30afteractualmatchedworkload.
  Sparse24temporarilyreturnedregular30toprioritizefull102report; no cancellation.
- Thirdtransferpack complete18m45:70/102states,1401compactchecks,29original
  numericfailures; candidate20passesall, other11newstates failbroadcountgate.
  Refined8 complete34m58/all512pass/10checks, original512flags retained.
  Existingregularsparse11/14/19/20/21/22/24/26 now30min(max297flags), noQOS
  orintegrandchanges; actualfull512timings34m21–34m58, proportionalestimate
  notguaranteed. No runningjobshortened. State11nowrunning.
- All32originalentry statescomplete;448groupedcompactchecks/32768branchrows
  authenticate11052originalfailedcontexts over16384state-contextpairs, same512
  PSFidentities. Actualmissing29guard anddraw00missinglocaltablerecovery retained.
  48-workerpilot10 COMPLETE25m36/all512pass, original500flags/12checks retained;
  batch159.083GiB. Onlyunstartedstate9 replaced61242565(debug30) after12source
  hashes/zero-runtimecancel/dependencyrepair; no broaderrollout. Existingref23
  (3flags) promoteddebug30; allotheroriginalfailure/remainingjobs preserved.
- Refined6 COMPLETE34m21/all512pass/10compactchecks,original512flags retained;
  initial27complete/512flags. Existing32-workerrefinementarraythrottle now6
  basedonactualfull512state34m41/34m21timings;1hlimits unchanged. Parentupdate
  returnedfinishedchild6error butread-only13/14/31 confirmeffective6; original
  failure/poststate receiptsretained, norepeatupdate or48-workerrollout.
- Refined5 COMPLETE34m41/all512pass,original512flags/10compactchecks retained.
  Initial25/26 flags512/149; two-stateinitialpilot61239060 COMPLETE16m13,
  original30/31 flags512/420,20compactchecks pass,batch49.612GiB. Remaining
  refinements/fullposterior stillrequired; initial32nowcomplete; transferpack2running.
- Integrated docs/v3_1_result.md now synthesizes completed workpackages with
  explicitpendingtransfer/structure/domain/fiveplates. Sourcehashes and14local
  links recorded; notfinalacceptance. Replacependingsectionsonlywithactualresults.
- Latest full suite: 179 tests pass (6.06 s). Seventeen English plates have
  actual visual acceptance: paired 62, calibration 32, latent 1574, candidate
  138, photometry 165, external 104, radial 1823, response 636, candidate modes
  3613 and domain evidence 1309 artifact/source checks; response compact 351.
- Reproducible scripts/v3_1_transfer_compact_check.py validates94states with
  1881checks, preserves33failures; default102guardrejectspartialinventory.
  Standalone48-worker exactrefinementadapter prepared (288GiBplanningbound,
  sameoriginalcontextfunction); replacementpilot10/61240361running after
  zero-runtimecancellation/sourceproof/dependencyrepair; nowCOMPLETE25m36/all512pass.
  Resume2/61239061 COMPLETE5m40 andrefined12 COMPLETE2m15:512pass each,
  original512/12failures retained;10compactchecks eachpass. Entry21–24 complete
  with103/133/3/297originalflags. Remainingtransferpacks2–4 promoteddebug30
  frommeasured17m41/18m31, max2packednodes unchanged. Originaltransferarray
  throttle2→4 afterprovingonly5/17liveandzerorunning;actualmaxwriters2, no
  resubmission. Schedulerrootcauseunconfirmed; receiptsretained.
- Prepared scripts/v3_1_remaining_figure_check.py forfivependingplates: exact
  source/panelcoverage andPNG300dpi/EnglishPDF. Onlyparse/import/missing-input
  guards tested; actualfigureintegrityandvisualreview remainrequired.
- Candidate mode decomposition/report complete; preserve all grid levels,
  basin responsibilities and inherited evidence failure. No mode rerun needed.
- External report, source evidence maps and relative screens complete. Finish
  scientific domain adjudication using remaining actual transfer/structure
  outcomes. Do not reopen/reselect or regenerate predictions. Retain all 72
  common-cohort score failures and all inherited ensemble flags.
- Pending short response stages replaced by4sequential groups61229862 after
  all60oldpending stages provedcancelled/unstarted;68complete stages retained.
  Originalall64report61221949 nowcomplete; all4resourcegroups complete.
- All 32 independent SED refits are complete (last exact resume 61227619_7).
  Registered old/new probes/refinements/report complete. Preserve all64inventories,
  original/pooledfailed normalization andnewESS1.023628; no addedresponse search.
- All102conditionalpopulationstates andallthreeensembles complete; allmain
  evidence gatesfail, threecompactchecks each229pass. Finishfrozen sky-transfer
  61238249 plusretained61231554_5/_17/_24/_25 andreport61231678.
  Firsttransfergroup61231554_0 complete17m47/fourbroad states,6000/935PSF;
  88compactchecks. CandidatecutjointESS4.57–25.95 fails support despite conditional
  numericpass; these arein-sample, notheldoutfitresults. Twoactual-source
  transferplates prepared; notrendered/accepted.
  Historicalcompleteddependencies repaired with52actualstate hashes; preserve
  initialrejectedreportdependencyjournal. Native/joint/entry matrices,
  all candidate states and fixed-high-q joint counts are already complete.
- Radial implementation, all176/352outcomes, correlatedsummaries andthree
  visuallycheckedplates complete. Preserve failedscience andalloriginals;
  sourceblocksmostlysingleton andentrylocal-dust approximation remain explicit.
  No additional radialrun is required by the current protocol.
- Finish all 32 structure native/entry/refinement states, including exact entry
  refinement draw0 nowcomplete61228245/all512pass. Replacementarray61229422
  handlesstates2–31 withvalidated32workeradapter, originaldraw1completedall512pass.
  Pendingrefinementlimits1h/max3nodes basedon1548.72s exactpilot; native/refined
  all32complete,490originalfailures/0refinedunresolved. Entrystate3 has24initialfailures. Existingdependentchain61232760/61/62 nowqueued
  foractualshared-posterior/count inference andfairprior-withdrawn baseline;
  initialsubmissionreceipts alone are notscientificcompletion.
- Apply existing probability <.003, count-mean <.5, sampler/bridge/importance
  support and evidence gates; preserve failures rather than changing thresholds.
  Main finite-ensemble evidence remains failed despite stable per-object scores.
- Complete-evidence domainjoin61233366 submittedafterok61231678/61232762;
  one6-panel status/ambiguity figure prepared. Writtenreportgenerator
  scripts/v3_1_domain_result.py nowrequiresall12actualsource markers, per-object
  mode/identity closure andactualtransfer/structurewrittenreports; missingjoin
  failsbeforeanyoutput. Onlyparse/import/missing-input guard tested; actual
  scientificinterpretation/figureacceptance stillpending. Actualexecution requiresfull102
  transfer andfull32structure reports; writtenreview/visualinspection stillpending. No new
  gates/model/labels; failedmain cannotbe promotedby stablemode sidecars.
- Complete scientific use-domain adjudication, source tables, English figures,
  visual QA, result/ledger/README/AGENTS and safe milestone sync. No deployment,
  million-object rerun, timers or subagents; large scientific products stay NERSC.

## Completed v3.0 research delivery

Full authorized review: docs/pro_review_b59e18b.md (14,327 characters).
Results: docs/v3_0_result.md;42-plate atlas:docs/v3_0_atlas.md;
actual final acceptance:manifests/v3_0/delivery.json.

- [x] A — native PSF/exact identities/roles; full reference sources, independent
  eligibility and retained non-1 SpecDis flags/missing labels.
- [x] B — continuous empirical native-flux SED likelihood and multiple branches,
  weak/negative/missing/censored bands, constrained binary/dust/discrepancy channels.
- [x] C — source calibration,32full reference refits, selection-aware shared target
  posterior, reweightable joint products and correlated int64 counts.
- [x] D — same-identity QRF/band/probe comparisons, continuous recovery and migration,
  distance/class/PDF/Gaia/count diagnostics with scientific failures preserved.
- [x] E — once-only post-freeze reservation/new-sky/independent-scale validation,
  matched-response prior comparisons and NGC288 marginalization example.
- [x] F — all1183990qualified candidates exported; shared fullcatalog counts,
  coverage/masks/prior sensitivity,42inspectedEnglish figures and final audit.

Final job61163478 COMPLETED47s andpasses1309actual-array/artifact checks.
73focused tests,363A–D production checks and336figure checks are separate evidence.
All7original conditional numerical flags remain:6reference/1MC. Same-model
refinement sidecars for sixreference flags converge; originals are not replaced.
One prospective MCflag andone original nominal-reference flag also remain explicit.
Shared counts are conditional transfers from26000targets; effective responseESS1
and real/scenario calibration failures preclude universal accuracy claims.
Near expectation1109714.6; selected qnear>.95 count1013855; expected leakage
0.27361% is model-based, not independent population contamination.

No outstanding authorized production or scientific deliverables. Preserve the
frozen outputs and deployed v1. Next scientific changes require a new user scope;
do not create timers, agents, new models, reruns or deployment replacements.
Final git synchronization is checked before closing the chat goal.

## Completed v2.6 observed-catalog inference
Full requirements: docs/pro_review_39e6e4f.md; results docs/v2_6_result.md.
- [x] A: same192catalog per-star joint probabilities and correlated latent counts.
- [x] B: known/same/transfer controls, interval endpoints and numerical reachability.
- [x] C: nested256/768/2048sources; finite-noise checks and evidence-weighted response uncertainty.
- [x] D: cal-only source-conditioned signed-Gaia luminosity offset/scatter; same-identity latent grz transfer. Initial/fine grids preserved.
- [x]1648actual checks,16focused tests; nineEnglish figure sets and requirement ledger.
Final validation61130114COMPLETED0:0. No active science jobs or timers.
Results improve observed counts but response-transfer/coverage and source-dependent
calibration limitations remain; no adoption or calibrated-real-population claim.
3250prospective outcomes stay closed. Next scope requires new user/Pro direction;
no automatic W1, model family search, full-catalog expansion or deployment.

## Completed v2.5 target-population inference
Review docs/pro_review_de4904b.md; frozen scope docs/v2_5_protocol.md.
- [x] Outcome-blind red controls, signed-Gaia original metal pairs, class band gains.
- [x] Independent-template selection-normalized four-parameter response prototype.
- [x] Same-catalog point/PDF/population recovery and uncertainty/support audits; numeric-only2^18/2^17refinement completed.
- [x] Keep3250prospective outcomes closed pending model/selection acceptance.
- [x]4tests,1966allocatedcomputechecks,8inspectedEnglishfigures,80deliverychecks and report complete; final safe sync recorded inWORKLOG.

Final61127630 COMPLETED0:0; allstagejobs ended. Distance-fraction mean recovery
improves, but2–5kpcinterval undercoverage and physicalcomposition errors reject
use as calibrated population counts. Models/deployment unchanged;3250outcomes
stillclosed. Numerical-only refinement preserved catalogs and QRF bytes. Further
scientific development follows user/Pro review; no automatic next model or timer.

## Completed v2.4 frozen-model scientific-use audit

Review: docs/pro_review_0f9c412.md. Results: docs/v2_4_result.md;
English figures: docs/v2_4_atlas.md; requirement/limit ledger: docs/v2_4_requirements_result.md.
- [x] Same711/147anomaly audit;196SPDist intersections including60lowPIT, source conflict retained; source-separated2055pairs and repeated-control/sky uncertainty.
- [x]3545observable/2589near application objects, exact frozen joint counts and reference coverage; fitted identities separated in Gaia diagnostics.
- [x] Same33251development IDs, cal-only global/r/coarse-sky priors, matched population stress, band gains, reliability and clustered uncertainty.
- [x]224held-out empiricalSED templates/4480rows;4fixed populations, point/PDF/joint counts, teacher and noise-support limits. Population-count recovery remains unreliable under tested shifts.
- [x]3250new identities across13existing fields reserved with nativePSF and no historical overlap; reference outcomes/predictions unopened.
- [x]1898compute checks,4focused tests,167delivery checks;11English PNG300dpi/PDF/CSV/JSON figure sets visually reviewed.

All task jobs ended. Final validation61125423 COMPLETED0:0; first full validation61123659 and reservation61124175 also completed. Earlier writer failure and deliberate I/O migration preserved in execution/jobs.json and WORKLOG.
No new model, deployment, full-catalog prediction, automation or agents.
Scientific limits remain: source disagreement, independent metal-poor scale,
true application composition, bright-template noise/selection extrapolation,
new-sky/system independence and faint-population evidence. Prospective IDs are
NOT a completed final validation. Next scientific scope follows user/Pro review.

## v2.3.1 correction completed

Review docs/pro_review_569d6ff.md; frozen amendment docs/v2_3_1_protocol.md.
- [x] Correct shared-g sign; independent known-SED and non-diagonal band-space mixture tests,10focused tests total.
- [x] Preserve fitted179EM XD/QRF files and all QRF outputs; archive1336old candidate/derived files; candidate version/hash invalidation; recompute original guards.
- [x]61081256 COMPLETED0:0;8124production checks. Corrected candidate still fails full-Gaia/near-contamination guards; no adoption.
- [x] Replay42076reserved IDs and distance qualification exactly; no unexplained clean/unknown use.3502upper20/94untruncated eligible Gaia. Supplemental raw/conditional scores at32quadrature; forward simulation uses equal-object tails.
- [x]61081737 COMPLETED0:0;3316correction checks. Far full-PDF mass, SPDist evidence, original2055pairs and split-pair counts, dev-only/cal+dev coverage.
- [x]16English plots/report completed and visually reviewed; final source/format validation and three-endpoint synchronization recorded in WORKLOG.
No new blind claim, refit/search/deployment, timer or full-catalog run. Near
PIT low tail persists after specified selection correction; independent source
scales and representative target population remain unresolved. Preserve original
cal rules separately from supplemental selection analysis.

## Previous v2.3 delivery — candidate inference superseded by sign correction

Full review: docs/pro_review_83e1fe8.md; immutable protocol: docs/v2_3_protocol.md.
Results: docs/v2_3_result.md; nine-plate atlas: docs/v2_3_atlas.md;
requirements and remaining scientific limits: docs/v2_3_requirements_result.md.

- [x] Cache-only noise baseline correction and outcome-blind inventory:173chosen,2952weak/644SNR>=5Gaia,42076reserved IDs.
- [x] Fixed near scope and original-owner266774PSF distance support,43914unlabeled;7math/scoring tests.
- [x] Fit/freeze one XD32 candidate and same-identity QRF before reserved outcomes;179iterations. Numerical tail/grid migrations preserve fitted model files.
- [x] Selected-distance, source-convolved likelihood, full signed Gaia, matched poor-metal, far branch/reference and weighted target-coverage diagnostics.
- [x] Final61079683/61079765 COMPLETED0:0;8123actual artifact checks,9English PNG/PDF/CSV/JSON plates and visual QA.
- [x] Fixed cal rejects candidate: full-Gaia score and near-contamination guards fail. Existing deployment unchanged.

No active scientific jobs, full catalog, monitoring or subagents. Scientific
validation remains incomplete: r<20 reserve has only1broad-error chosen
reference; independent poor-metal scale, far-giant membership and faint/noWISE
population evidence remain unresolved. Next work requires new user/Pro scope;
do not search additional models or reinterpret reference contamination as the
application population rate. Final delivery validation and sync are recorded
in WORKLOG and manifests/v2_3.


## Completed objective: v2.2 selected-distance and actual-application audit

Latest review: docs/pro_review_fbb8ea0.md; frozen protocol: docs/v2_2_protocol.md.
Results docs/v2_2_result.md; seven-plate atlas docs/v2_2_atlas.md;
full evidence/limits ledger docs/v2_2_requirements_result.md.

- [x] Endpoint repair: actual max1+4.44e-16; all1280 reliability denominators conserved; chosen308cal/379dev restored, thresholds unchanged.
- [x] Same expanded_A and actual baseline_v1 ABC routes on26000PSF application objects;204full-PDF chunks, native grids retained; max catalog-mu error9.54e-7mag.
- [x] Selected distance/FeH/quality/sky, full weak/negative Gaia, population shift, unused-identity versus new-sky audit.
- [x]256unfitted development templates,759matched targets,4shared-noise repeats plus clean control; full Sobol128 PDFs, paired source-cluster uncertainty.
- [x] Far10–20/20–50 per-reference shapes, conditional class frequencies, training/app selection, missing-label luminosity support and retained Gaia extremes.
- [x]3559actual compute checks,6targeted tests;7EnglishPNG/PDF plates inspected; 107compact/format/link checks and final three-endpoint sync.

Successful jobs61070873/61071273/61072326/61071274/61071628.
Earlier writer failures61071166(native grid),61071786(sky field) explicitly
migrated with hashes; predictions reused. No active jobs, timers or agents.

Scientific gaps remain: high-q application53.25%weight has<20references per
observable cell; high-q nearby metal-poor dwarfs remain biased.Corrected in v2.3:42076unused
identities have173chosen distance-evaluation labels (3596signed-parallax
eligible, not all weak); only5buffered-sky identities, membership/scale checks pending.
No independent final-validation claim, new candidate, calibration, deployment
or full-catalog rerun. Next work follows user/Pro review and new target evidence.

## Completed objective: v2.1 near-selection and joint-reference probability audit

Corrected Pro review from「评估发表进展」on2026-11-10 archived in
pro_review_602727c_near_probability.md. Result: docs/v2_1_result.md;
six-group/eight-plate atlas: docs/v2_1_atlas.md; full acceptance ledger:
docs/v2_1_requirements_result.md. Frozen protocol remains unchanged.

- [x] A: strict PSF independent qualifications, full near/far/boundary statistics,
  weighted actual baseline_v1 application sample (13 DECam fields).
- [x] B: exact frozen leaf class/source contributions,97650 full PDFs/763chunks,
  shared-g Sobol128, original marginal/quantile and hash reproduction.
- [x] C: matched+broad classification probes, covariance neighborhoods, target-noise,
  weak signed flux, near reliability/full probability, FeH/sky/nonstellar controls.
- [x] D: one prespecified same-PSF-identity W1 class-partition candidate, cal rejects;
  no second candidate or deployment. Report full development harms as well as gains.
- [x]6511 compute artifact checks,12926 compact/figure/link checks,7 focused tests;
  all eight PNGs visually reviewed and representative PDF rendered/inspected.

Final candidate61069324 COMPLETED0:0; final extreme-tail quadrature/artifact
validator61069709 COMPLETED0:0. No active jobs or timers. Final milestone source
sync verifies local/origin/NERSC equality. Keep all large caches on NERSC.

Outstanding SCIENTIFIC evidence: independent final validation is NOT achieved.
Reservation leaves5 unused IDs/2tiles, pending system/cluster membership and
independent-reference audit. Faint/no-WISE evolved, nearby metal-poor dwarfs,
far giants and representative PSF nonstellar/application contamination require
new evidence. Current development test never becomes a final test by relabeling.
Next: user/Pro review of these results; no automatic further modeling/application.

## Completed objective: replace five distance comparison plates

Job60947091 COMPLETED0:0 in29s,nid006606. Five existing PNG/PDF/CSV/JSON
sets replaced at their original main/appendix paths. Main + attached4:1
residual (-100 to100 percent) + central histogram; obsolete full panels removed.
Each population/reference comparison has its own one-pass x/y distance3sigma
mask,shared by its three panels. Final user clarification is authoritative.
Real all counts: Gaia3207→3123,SpecDis47335→45892,SPDist37317→35820.
Three focused tests,source hashes,per-comparison mask/count checks,formats and
all five visual reviews pass. Layout-only compact-bin re-render fixed sparse
colorbar tick overlap without changing any CSV byte. Atlas still1050 figures,
now3673 panel/selection conservation checks. Current delivery hashes updated.
Original scientific scores and49-object anomaly audit remain unchanged.
Next: user/group review; no new scientific computation or monitoring scheduled.

## Completed objective: v2.0 revised atlas and Gaia anomaly audit

Latest Pro review of6ee0df1: docs/pro_review_6ee0df1.md.
Result: docs/v2_0_revision_result.md. All1050 figure sets embedded in27
volumes via docs/v2_0_revision_atlas.md. English-only transparent figures.

- [x] Terminology/methods,975 band combinations,55 refreshed existing figures,
  15 temperature/Kiel views,one parallel reference/application flow,4 anomaly figures.
- [x] Job60941065 COMPLETED0:0 in24:06 on nid004940; source39ddedb.
  Previous60940195 unsigned missing-fill failure diagnosed and regression tested.
- [x] Counts47756/3207/1163/49,3687 panel conservation checks,frozen inputs retained.
- [x] All1050 PNG/PDF format checks;270 contact-sheet visual reviews plus detailed
  primary views. Local compact-only flow polish shows parallel application outputs.
- [x] Complete linked CSV/JSON/PNG/PDF delivery and updated result/protocol/memory.
  Final milestone synchronization uses scripts/sync.py push and endpoint SHA checks.

49 anomalies support a low-luminosity/WD candidate explanation,not confirmed
classifications. Gaia/native position agreement is not independent matching
validation. Equal-width residual bins show no marked zero-centered hole.
Original frozen references/models/predictions and16 historical nonPSF exceptions
remain intact. No new training,full-catalog prediction,monitoring or subagents.
Next: group-review discussion; further scientific work needs new scope.

## Completed objective: Photdis v2.0 stage freeze

Scope/methods/status/atlas and docs/v2_0_requirements.md cover the long Pro
review. Four base statistics table families,19 normalized views,55 figures
with per-figure CSV and metadata. Full TYPE and PSF audit complete; percentage
metrics recomputed per star.391 actual checks; focused metrics test and
synthetic/compact figure smoke pass. All55 PNGs reviewed, PDFs parsed and
representative PDF pages rendered. Next step is group-review discussion.

## Completed objective: fixed weak WISE flux contrast

Result: docs/baseline_v1_6_wise_result.md. Exact native signed flux, 122217
shared templates and 97705 matched cal/test rows. Three real-weak primary
contrasts show net losses; 28 evolved stars with valid W1 and weak W2 remain
severe failures. Weighted either-band measurement coverage is 50.41%. Close
this prototype with its negative evidence and three inspected figures.

## Completed objective: expanded A apparent-magnitude contrast

Result: docs/baseline_v1_5_r0_result.md. One fixed QRF contrast, 317003 train and
97705 aligned cal/test objects. Refined signed Gaia and paired spatial analyses
complete. Evolved severe tails 96.56% to 89.85%; dwarf 1.95% to 2.16%.
Metal-poor dwarf bias persists. Coverage uses actual class and distance
eligibility and separates reference types. Five reviewed figures use Pal 5 New
Step 5 styling. Current development evidence does not support adoption.
Further work requires a separate authorized experiment and independent test.

## Completed objective: v1.4 scientific diagnostics (2026-11-05)

Authorized latest Pro review: docs/pro_review_46cb68a.md. Protocol:
docs/baseline_v1_4_diagnostics_protocol.md. Freeze all models and primary scores.

- [x] Identity-safe per-star joins and refined Gaia reconciliation.
- [x] Distance, CMD, color and spatial scientific figures, then spectral/PDF diagnostics.
- [x] Paired gain/loss with sky-cell bootstrap; parent support and joint WISE cuts.
- [x]1943 actual checks,4 focused tests,29 figures and scientific interpretation.
- [x] Report and delivery manifest prepared for safe three-endpoint synchronization.

Result: docs/baseline_v1_4_science_result.md; complete atlas:
docs/baseline_v1_4_science_atlas.md. Delivery metadata records final rendering
and inspected figure hashes. Source sync verifies local/origin/NERSC equality.
Evolved distance failures persist inside support and across populated cells;
metal-poor dwarf distances are biased high. Overall paired gains are small and
limited to9 test cells; WISE quality/depth losses strongly overlap.
Next scientific scope should target branch allocation and metal-poor dwarf
residuals with an independent final test. Do not automatically train, change
deployment, rerun completed stages or create timers; await new authorization.

## Completed objective: v1.4 broader references and native i experiment

Scope: docs/pro_review_5cf8f6d.md and docs/baseline_v1_4_protocol.md.
Result: docs/baseline_v1_4_result.md; delivery: manifests/baseline_v1_4_delivery.json.

- [x] Full MWS/SpecDis/SPDist and1600 southern sweeps; original extraction hashes retained.
- [x] Exact IDs, zero IDs, duplicates/conflicts, VAC-only and targeted epoch-aware matching.
- [x] Independent class/distance/weak-parallax eligibility; new geometry and historical identity isolation.
- [x] Original26000 parent i/WISE coverage with original weights and raw flux provenance.
- [x] Frozen v1/v1.3 ABC scores on genuinely new sky before any new fit.
- [x] One fixed-algorithm historical-plus-new-data ABC comparison, same evaluation identities.
- [x] Same-ID grz/griz class and distance experiments with shared4D Sobol128 errors.
- [x] Convergence-controlled full signed Gaia scores in separate immutable sidecars.
- [x]3331 actual artifact checks,26 focused tests and5 visually inspected scientific figures.
- [x] Scientific interpretation, persistent memory and final milestone prepared for safe three-endpoint sync.

Controls60799511 COMPLETED0:0 in34:36; final execution/validation manifest records
all job outcomes. Local/GitHub/NERSC commit equality is checked by scripts/sync.py
at delivery. Large catalogs, models and predictions remain on NERSC.

New train138080 class labels and153403 distance objects; new test42964 class
labels. New data gives modest/mixed gains. Matched i improves AP0.2729 to0.2823
and overall tails9.71% to9.57%, but evolved distance tails remain96.52% on1064
same objects.18–20/no-W1 AP worsens; broad22–25 validation remains absent.
Retain deployed v1. No model family search, candidate retuning, full-parent rerun,
subagents or automatic deployment. Both automations remain deleted.

Next scientific step: review these fixed results and authorize a new scope if
needed; do not automatically extend experiments or resubmit completed jobs.

## Completed objective: v1.3 independent label entry and fixed evolved candidate

Source:docs/pro_review_ebf37f8.md; protocol:docs/baseline_v1_3_protocol.md.
- [x] Version independent eligibility; A adds6287 training labels,395 evolved.
- [x]135-cell owned-parent/reference coverage; no22–25 cal/test class evidence.
- [x] Six fixed forests on expanded labels; matched train/evaluation identities.
- [x] Frozen predicted-evolved B/forest candidate, contaminants and Gaia reuse.
- [x] Job60775835 COMPLETED0:0;93 actual checks,18 tests,3 inspected figures.
- [x] Report and memory ready for final scripts/sync.py push endpoint verification.

Result:docs/baseline_v1_3_result.md. Model change is small/mixed. Candidate
chosen-risk59.18% vs same-star wide49.66%; no replacement. Large files remain
on NERSC data/baseline_v1_3; no distance refit/full-catalog prediction rerun.
Next: acquire labels in identified faint/no-WISE/large-error cells, retaining
new unseen sky for validation. Existing-field label release does not fill that
observational gap. End this fixed candidate attempt; no threshold retuning.


## Completed objective: baseline v1.2 color separability and distance decisions

Source:docs/pro_review_dbeac65.md; protocol:docs/baseline_v1_2_protocol.md.
- [x] Recover frozen protocol, classifiers, cal workpoints and same-training controls.
- [x] Fixed-parent coverage and full observed-parallax checks completed.
- [x] Job60731324 COMPLETED0:0;2364 actual checks pass;16 focused tests rerun.
- [x] Inspect ten figures, publish compact evidence and final result.
- [x] Final checkpoint prepared; scripts/sync.py push verifies identical local/GitHub/NERSC
  hashes before the continuation Goal closes.

Resumed2026-11-03 in chat01a1a092-2ca6-7512-922b-ac73315e6657.
Old chat01a18087-3d26-7e63-824a-fb325571b692 archived/interrupted; old Goal paused.
Recovered clean three-endpoint1de42a4. No new training/scoring/full-catalog run.
Preserve v1 deployment. C evolved recall35–46%, known-reference precision39–42%
at cal2% dwarf budget. Complete Gaia evidence disfavors hard main-branch distances.
Cal-passing single groups are not uniformly reliable: A/evidence evolved failure
is100%; B/forest has9.52% evolved failures on63 selected test references.
Outstanding scientific limits: reference composition and real faint/no-WISE
validation; no Gaia r>=22 objects. Do not launch additional experiments.


## Completed objective: baseline v1.1 fallback and learned weights

Source:docs/pro_review_97c2775.md; protocol:docs/baseline_v1_1_protocol.md.
Result:docs/baseline_v1_1_result.md; detailed risk and actual validation in manifests.
- [x] Recover97c2775, archive complete review and establish detailed Goal.
- [x] Fixed same-fallback oracle decomposition on existing references.
- [x] Training-only spatial cross-fit evidence and one jointly supervised gate.
- [x] Cal-only adoption and same-source/same-training development scorecards.
- [x] Prediction-state risk/retention and observed-parallax validation.
- [x] 470 actual checks,11 focused tests,8 inspected figures and final report.
- [x] Final milestone prepared for scripts/sync.py push; verify identical three
  endpoint hashes before completing Goal.

All six gates fail; retain deployed wide v1. C evolved oracle tail13.91% becomes
15.04% with full fallback; new gate98.87% versus wide80.08%. A fixed high-weight,
narrow-width prediction group does not improve on the old model's same sources.
Preserve v0/v1 catalogs and Sobol128. No full-catalog rerun occurred.

Training60727000, sampling60727153, acceptance/render60727969 and final
report-only render60728246 completed. Fixed samples:26,000 parent/7,672 Gaia,
including1,800 negative parallaxes. No Gaia validation at r>=22. Reference-risk
and weighted sampling coverage do not establish the unlabeled parent purity.
Reproduction audit60727875 bounds CDF rounding below4.02e-7; wide is exact.
Next global priorities below remain unstarted; do not launch another local audit.


## Completed objective: baseline v1 branch, numerical and depth comparison

Full review: docs/pro_review_494b12c.md; fixed protocol: docs/baseline_v1_protocol.md.
- [x] Recover clean494b12c, read full review, create detailed Goal and protocol.
- [x] Stratified convergence sample and analytical error-propagation correction.
  3000 sources; Sobol128 improves tails but fails strict layer tolerances; flags retained.
- [x] Whole-reference branch-mass audit, conditional/oracle/photometric models.
- [x] Cal-only selection, same-training comparisons, fixed flux-depth experiment.
- [x] One full-parent application,321 actual checks,8 reviewed figures and report.
- [x] Final milestone prepared for three-endpoint sync; verify hashes before Goal completion.

Preserve v0 and use data/baseline_v1; no cluster or algorithm-family search.
Six branch families, reference evaluations and fixed flux-depth experiment complete.
Cal retains wide QRF and B/C upgrades; no all-class quality cut passes. One full
application60721565 produced9,390,518 rows; validation/report60721672 passed321
checks. Result:docs/baseline_v1_result.md. All eight final figures inspected.
Preserve numerical-convergence and research-quality failures as actual findings.
Final delivery uses scripts/sync.py push with identical endpoint hashes.

## Completed objective: unified multi-population baseline v0

Full review: docs/pro_review_60f65d5.md; execution: docs/baseline_v0_protocol.md.
- [x] Recover endpoints, read complete review, detailed Goal and protocol.
- [x] Unified optical parent, broad labels and identity-safe spatial split.
  9,390,518 unique parents; training A/B/C163600/149743/136078.
- [x] Fixed QRF A/B/C plus same-training controls; cal-only routing/intervals.
- [x] Whole-test validation and full existing-field internal predictions.
- [x] Nine figures, final scorecard,3 mathematical tests and206 artifact checks.
- [x] Final milestone prepared for scripts/sync.py push; endpoint hashes verified
  by that delivery command before completing the Goal.

Result: docs/baseline_v0_result.md; schema/runbook: docs/baseline_v0_catalog.md.
8,899,334 DECam internal predictions;491,184 north rows marked no-native-model.
Matched Gaia NMAD A/B/C=.266/.242/.218mag; W1/W1W2 coverage31.7%/17.8%.
Recommended Gaia relative NMAD10.4% is dwarf-dominated. Low-gravity SPECDIS
subset298 has81.9% |delta-mu|>1mag; r>=22 validation is inadequate.

## Next global priorities (not started)

- Investigate population degeneracy and reference composition using the fixed
  split; report evolved/transition failures separately from overall scatter.
- Establish validation for low-precision/no-WISE objects that dominate the
  optical parent, before choosing scientific-product quality thresholds.
- Preserve v0 artifacts and version any follow-up. Do not automatically resume
  cluster searches, model-family searches or treat northern rows as predictions.

This supersedes the64-warm-member phase task as the project main line.
Internal uncalibrated field catalogs are authorized. Historical models remain frozen.


## Completed objective: Pal14 parameters and fixed120-spectrum observational coverage

Full review: docs/pro_review_68eb2f3.md; protocol: docs/giant_parameter_audit_protocol_v1.md.
Result: docs/giant_parameter_audit_result_v1.md.
- [x] Full review, bounded Goal and unchanged22 predictions.
- [x] Literature/DESI/Gaia/DECam, images and conditional MIST evidence.
- [x] Exact120 spectra/120 stars, directed DR11 and complete coverage census.
- [x] Scope/denominator corrections and evidence-based route decision.
- [x] Five actual checks, syntax checks and four inspected figures; final milestone.

Pal14 identity association is strong; temperature/gravity provenance conflict
remains unresolved. DESI member spectra exist in18/159 linked systems only.
Outside K window112 stars are5000–7000K;64 core grz DECam stars in10 systems
have zero overlap with either registered target color range. Four northern
warm color/luminosity overlaps are all metal-poor NGC2419, not DECam K anchors.
Current K absolute calibration remains evidence-insufficient; close this census.
No new scores,141-system expansion, changed window or model tuning.

## Deferred local evidence direction (superseded as main task)

Register the64 DECam warm members as resources for the existing5000–7000K
warm-evolved branch. Before any new distance fit, define independent phase
evidence, actual target support and system-level development/test roles; retain
historically unblinded systems as such. Do not silently broaden the K branch.
Preserve cold-v4, blue/metal-poor main-sequence and all prior RGB results.
Final milestone delivery uses scripts/sync.py push and endpoint hash verification.

## Completed objective: fixed BV21 multi-system external reference batch

Source: docs/pro_review_35009d2.md. Detailed protocol:
docs/kgiant_reference_batch_protocol_v1.md. Goal registered; no model retuning.

- [x] Read full review and freeze task boundaries.
- [x] Versioned162-system distances/methods and170-system membership linkage.
- [x] Prior-result latitude/support/quality/reference-scale addendum.
- [x] Fixed three-star image or independent-photometry check.
- [x] Member-first full DESI type audit, directed DR11 photometry, freeze coverage.
- [x] Fixed A/prior and same-star A/B scoring, per-system uncertainty and limits.
- [x] Validate, inspect figures, final report, checkpoint and three-endpoint sync.

Result: docs/kgiant_reference_batch_result_v1.md. Fixed parent complete;
one new Pal14 optical-only member plus three historical Terzan7 members,
22 configurations /4 stars /2 systems. Pal14 grz centers55.68/48.22kpc
versus73.579kpc reference. No new W1 pair; no field calibration claim.
Next evidence need: joint color/luminosity/phase/reference coverage and usable
bright photometry, not automatic new clusters or model tuning. Final milestone
is delivered through scripts/sync.py push with identical endpoint hashes.

## Completed objective: fixed six-object external K-giant check

Full review: docs/pro_review_a399c3e.md; preregistration:
docs/kgiant_external_protocol_v1.md. Preserve historical results.

- [x] Read full review, create detailed Goal, register six-object scope.
- [x] Correct190-object coverage and empirical interval interpretation.
- [x] Resolve literature identities or record unverified links; independent flags.
- [x] Allocated DR11 five-position match; three accepted stars,18 fixed mixtures.
- [x] Shared-scale sensitivities, per-star distributions and explicit failures.
- [x] Six focused tests, ten actual checks, four inspected figures and result report.
- [x] Final report, provenance and milestone prepared for three-endpoint delivery
  through scripts/sync.py push; verify endpoint hashes at delivery completion.

No classifier/bandwidth tuning, no expansion beyond Pal12 one + Terzan7 five.

## Completed objective: actual K-giant teacher audit and conditional distances

Source: docs/pro_review_1689ec2.md; detailed frozen scope and acceptance:
docs/kgiant_distance_protocol_v1.md. Preserve all previous components.

- [x] Read complete review; create detailed Goal; update AGENTS checkpoint,
  cold distance ranges and warm catastrophic-tail table.
- [x] Register finite teacher/independent-reference/conditional-mixture experiment.
- [x] Exact selected190 evidence, common teachers, errors/flags/coverage/parameter trends.
- [x] Independent member/phase/luminosity support census; scoped external decision.
- [x] All-qualified K teacher training; whole-field A/B/no-color distributions,
  paired selected evaluation, shared-g errors, SPECDIS width sensitivity.
- [x] Validate formulas/identity isolation/real summaries; inspect five main figures.
- [x] Registered Pal12 feasibility completed60678349:372 high-probability members,
  300 clean grz; zero current low-dust K references. No model scoring or relaxed cuts.
- [x] Final report, decision and provenance: docs/kgiant_distance_result_v1.md.
- [x] Final milestone delivered through scripts/sync.py push; verify identical
  local/origin/NERSC commit hashes at the end of delivery.

Current decision: retain teacher-scale conditional mixtures as research prototypes.
Selected common teachers39, median SP−SPEC modulus−.274mag; actual189 SPECDIS
median fractional error29.2%. Selected grz/grzW1 NMAD.511/.479mag (SPECDIS);
W1 score gain small, scatter improvement not robust across fields. No independent
absolute calibration, no field-giant distance product; raw coverage is not truth.

Next bounded evidence requirement: DECam K giants4200–5000K near FeH−1..−.5,
Mg<.5, with independent distance/phase evidence and usable bright photometry.
A different extinction regime or membership/phase proxy must be separately
registered, not quietly added to force Pal12 through this experiment. Keep the
multi-population project scope and all historical models frozen.

## Completed objective: controlled negative coverage, distances and matched-source CMDs

Full requirements: docs/pro_review_20261102.md; frozen protocol:
docs/giant_wide_protocol_v1.md; final report: docs/giant_wide_result_v1.md.

- [x] Recover endpoints, read full Pro reviews, save source and register protocol.
- [x] Correct denominator/score-gain/current-step wording; implement controlled fits.
- [x] Run allocated NERSC three-model whole-field train/cal/test experiment.
- [x] Aggregate same-star rates, paired field uncertainty and K calibration gaps.
- [x] Plot frozen phot-d versus Gaia-d / SPDist / SPECDIS with matched identities.
- [x] Inspect six figures and pass 13 focused tests plus 11 real-data checks.
- [x] Deliver report, result provenance and milestone to local/GitHub (`6bcf02f`).
- [x] NERSC authentication renewed; scientific distance results already complete.
- [x] Add three CMD figure groups using the exact cold/warm cached identities and masks.
- [x] Validate counts, inspect reference/model CMDs and deliver through three-endpoint sync.
  CMD job60670802 completed0:0 in17s; no new cuts or model fitting.

B-wide at same-model 1% calibration retains190/289 K giants versus B-K28/289;
actual dwarf FPR1010/98536. Bright r16–18 recall168/229 versus6/40 at r18–20.
Freeze the scoped DECam enrichment recipe; do not claim a high-purity catalog,
calibrated probabilities, or a single global threshold. End fixed model search.
Selected190:170 valid FeH (median−.85),39 SPDist/189 SPECDIS teacher matches;
34/39 and179/189 teacher Mg lie above the old lower-RGB luminosity range
(Mg<.5). Independent phase is unknown. No automatic lower-RGB extrapolation.

The above classifier-era next task has now been completed as the K-giant
teacher experiment at the top of this plan; consult its measured reference gap.
Do not repeat the completed FeH mechanism or widen fields without an evidence gap.

## Completed objective: observable DECam giant candidate application

Followed docs/pro_review_8e26f78.md and frozen giant_candidate_protocol_v1.md.
Report: docs/giant_candidate_result_v1.md. Existing 14 fields only, original
models unchanged; broad DECam reference N=205699, W1 N=180306, common5 N=159103.

- Completed original-model broad scoring, W1-only matched A/B, temperature/class/
  support/brightness/W2 splits, descriptive ROC and nested train-only thresholds.
- W1 B inside-box score>=.5 retains 244/289 K giants but admits 20104/98536
  broad dwarfs. Train-side 1%/.1% FPR targets retain 31/289 and 6/289 K giants;
  actual outer FPR 2.32%/.132%. Do not promote this classifier as a high-purity
  field catalog. Only seven additional K giants lack W2: coverage remains weakly
  validated, no r>=20 K-giant performance claim.
- Observed T/logg-conditioned FeH comparison: common5 grz gain +.490 per star
  on six informative fields, CI [.294,.750], all positive; limited predictive
  evidence, not physical abundance calibration or independent distance prior.
- DR11 north11011 exists; sky-north naming is not camera identity. Northern
  expansion deferred until adequate same-camera fields are available.
- Allocated fit 60635993 and corrected summary 60636273 completed 0:0. First
  summary 60636037 failed on Wilson plotting roundoff only; fixed error lengths,
  preserved fit outputs. 18 focused tests, aggregate checks and figure inspection.
  Code/reports/aggregate manifests/plots delivered via git; row scores/models stay
  NERSC. No further threshold/model search in this completed round.

Next milestone: a separately registered observable temperature/class coverage
scheme that addresses warm dwarfs, intermediate gravity and unknown/nonstellar
risks. Then align phase/FeH/luminosity references to the selected population.
Current lower-RGB relation is not a field-giant distance product.

## Completed objective: existing-field giant selection and abundance information

Full source: docs/pro_review_a7b5c5d.md; frozen scope:
docs/giant_information_protocol_v1.md; conclusions:
docs/giant_information_decision_v1.md. All bounded tasks completed, including
uniform-control metadata, existing-field census, native-camera/identity isolation,
class and hidden-FeH experiments, whole-field comparisons, figures and interpretation.

- Allocated jobs 60634820/60634824/60634834 completed 0:0 on 2026-11-01.
  14 fields: 9,390,518 clean photometric records; 319 K giants / 21,555 dwarfs.
- Same-star DECam WISE>=5: A/C giant recall 74.8/87.9%, dwarf leakage
  25.0/9.3%. Northern camera has no other native training field. No giant
  validation labels at r>=20; scores are not full-catalog class probabilities.
- Optical FeH information passes the bounded marginal-baseline comparison;
  extra WISE information and the high-S/N panel lack stable cross-field evidence.
  Do not double-use colors as an independent FeH prior in distance inference.
- Validation: 24 focused tests, nine real-result consistency checks, four plots
  inspected. Machine-readable results include code/source hashes. Original
  compute summary preserved under ignored remote data before tracking small outputs.
- Deliver code, reports, aggregate manifests and figures through the repository;
  source catalogs, row scores and fitted objects stay on NERSC. No new fields,
  quality-cut tuning or RGB refit is required to complete this goal.

Next scientific milestone: independent phase, abundance and luminosity evidence
for the actual, mostly warmer K-giant candidates at r~16–18; quantify unknown
classes and selection before constructing a field-star distance model. This is
a new calibration task, not an automatic continuation of diagnostic field expansion.

## Completed objective: local conditional color information

Followed the full Pro 4c203ca review and fixed preregistered protocol.
Results: docs/cluster_rgb_local_color_result_v1.md and
manifests/cluster_rgb_local_color_v1.json. Interior N=278/163/69/25;
shared-nuisance marginal ratio, gr/grz/no-color, reference/three atom-weight
priors and two reddening widths completed. B varies by at most ~0.4%;
no-color posterior exactly recovers the local uniform prior. At reference FeH,
NGC5466/4147 grz W68=.370/.473 versus prior .680 mag; unknown FeH weights
move NGC4147 center by .171 mag. M3 retains endpoint sensitivity.

Numerical endpoint: 32 fits, 12 bounded refinements, 30/32 pass. M3 grz
reference E=.005 and unknown E=.01 retain log-target Rhat=1.01086/1.01638;
flags remain in tables, manifest and figures. Adaptive brightness integration
replaces inadequate GH quadrature while retaining originals. 34 focused tests
pass; all four final figures inspected; final job 60598989 completed 0:0.

Decision: retain the conditional RGB prototype and close this information
experiment. Next scientific milestone is to specify an RGB target population
and establish abundance/phase evidence before its luminosity and observation-
selection model. Actual calibration evidence is required for a broader support
range. No further automatic field expansion, curve search or chain extension.

## Completed Objective: external scales and shared-member RGB distance

Detailed goal: docs/cluster_rgb_scales_protocol_v1.md; final results:
docs/cluster_rgb_scales_result_v1.md and manifests/cluster_rgb_scales_v1.json.
Fixed 422/250/93/42 members, frozen curves and nominal bins retained. Completed
primary-source constraint table, coherent RR/reddening/FeH scenarios, two-color
geometry, finite common/differential reference budgets, shared-member inference,
no-color support control and wrong-independent comparison. External evidence
leaves scale ambiguity, so no reference refit or new regression is adopted.

Numerical endpoint: all 10/20-member subsets pass; full M3/NGC4147 pass.
Full M53/NGC5466 distance parameters pass, but log-target Rhat=1.0107/1.0122
misses the registered threshold. Retain those flags and end the bounded
refinement at 48000 steps/chain. Shared NGC4147 W68=.184 versus .038 for the
wrong-independent calculation and .197 for no color; selection is informative.
29 focused tests pass; four scientific figures inspected; all final Slurm jobs
completed. Programs/docs/small results/figures synchronize; catalogs/chains stay
on NERSC. No active compute or further automatic model search is required.

Next task narrowed by Pro 4c203ca: first quantify local conditional-color
information; defer the full selection/stage likelihood and reference hierarchy.
The current output is a conditional prototype; existing distance products and
scientific quality cuts remain frozen.

## Completed Objective: independent NGC 4147 lower-RGB validation

Followed docs/cluster_rgb_ngc4147_protocol_v1.md and the complete Pro
c1f5c59 review. Registered primary robust monotone grz and all frozen
controls before extraction; locked 42 common DECam sources before scores.
All five Mg bins populated, 14 stars at Mg>=2, zero training overlap.
Slurm extraction/scoring jobs 60535204/60535316 completed successfully.
Primary center -.205 mag, NMAD .187, cover68=29/42 and cover95=37/42.
Color score gain over uniform prior +.371/star; paired z NMAD gain .022
has 95% interval [-.047,+.134]. The matched 48-cluster shared generator
allows the measured center and .330-mag faint/bright contrast, with broad
predictive ranges. Unknown-FeH weights shift center by .240 mag. Full
results and decision: docs/cluster_rgb_ngc4147_result_v1.md.

## Completed Objective: lower RGB scope, shape and prior controls

Followed docs/cluster_rgb_lower_protocol_v2.md and the saved full Pro review.
Training is restricted before fitting to 422 M3 + 250 M53 stars, with same
IDs and 48 nuisance realizations for gr/grz and both curve forms. Restricting
the domain eliminates quadratic reversals. Development top-1% residual trace
fraction 30.3% triggered the fixed mixture control without dropping members.
On the already-unblinded 93 NGC 5466 stars, grz NMAD is .125/.130/.110 mag
for lower quadratic/monotone/robust versus .231 for v1 and .583 prior-only.
The robust faint-to-bright median contrast remains .241 mag and 68% cover
is 96.8%. Internal full-generator coverage is near its nominal value;
cluster uncertainty and prior mismatch remain explicit. This is explanatory
validation, not another independent test or a released giant distance product.
All detailed requirements, metrics and provenance are in the protocol/report.

## Completed Objective: registered DECam conditional RGB experiment

Status: completed as a bounded model and once-only whole-cluster transfer
test. Followed the Pro review of `7256423` and the frozen protocol in
`docs/cluster_rgb_conditional_protocol_v1.md`; parameters and whole-cluster
identity are recorded in `configs/cluster_rgb_conditional_v1.json`.

1. Register NGC 5466 as a new whole-cluster DECam test before inspecting its
   Legacy photometry. Use its independent RR Lyrae distance and a common
   RRab-to-UVES metallicity scale. Keep its source IDs out of all development.
2. Audit NGC 7006 as a new development system: gr and grz upper RGB locus,
   local color residual, magnitude/radius/image-quality dependence, shared
   distance/dust sensitivity and actual overlap with M53. M3 lower and M53
   upper/lower remain other development stages; M3 upper edge diagnostic only.
3. Fit low-parameter forward gr and grz conditional RGB relations only on
   observed shared magnitude ranges. Propagate shared-band covariance and
   whole-cluster scale uncertainties. Keep existing per-band optical quality.
4. Freeze new model and fixed priors, then extract/score NGC 5466 with an
   allocated NERSC job. Compare bands on identical grz-clean stars and report
   gr-only added coverage. Evaluate known-abundance and three fixed unknown
   abundance mixture priors, by magnitude bin and with the registered metrics.
5. Write the physical result and limitations, run focused validation, update
   WORKLOG, commit milestone and synchronize tracked code/docs/small figures
   across local, GitHub and NERSC. Large catalogs remain on NERSC.

Measured outcome: NGC 5466 supplies 93 supported lower-RGB stars on the exact
gr/grz common set. Adding z improves distance-modulus NMAD from 0.314 to
0.231 mag (paired-bootstrap improvement 95% interval +0.009…+0.140 mag).
The grz median residual swings by 0.686 mag between the registered bright
and faint lower-RGB bins; its 68% interval spans a median 1.50 mag and covers
95.7% of point references. There is no registered grz upper-RGB support.
The model remains a conditional diagnostic and is not a field giant-distance
product. Unknown-abundance priors shift its median residual. A coherent
0.01 change in cluster E(B−V) changes the median residual by 0.152 mag in
the sensitivity experiment. See the result report, manifests and figures.

## Completed Objective: native-system, band-matched RGB audit

Status: completed as a bounded observational audit. Followed the Pro review of `beb15b7` with a bounded
four-cluster experiment. Keep the frozen pooled A/B fit, NGC 7006 test,
cold-v4/XD and blue forward-parallax results unchanged.

1. Complete: confirmed each member's DR11 `RELEASE` and natural camera system against
   sweep files and official Legacy documentation. Separate southern DECam
   from northern BASS/MzLS in all new comparisons. Review the existing
   `MW_TRANSMISSION` dereddening and quantify common cluster distance/dust
   uncertainty. Apply a fixed RGB passband conversion only with a reliable
   source; otherwise leave native systems separate.
2. Complete: re-read the full matched membership parent on allocated NERSC compute.
   Build a new `gr_clean` tier with exactly the existing per-band optical
   requirements on g and r, including their mask bits and BAILOUT, without
   any z condition. Preserve the grz-qualified frozen rows for same-star
   comparisons. Report by cluster and Gaia-CMD stage: gr and grz counts,
   same-row z-only failures, changed crossmatch row, luminosity/color/radius
   and image-quality distributions; inspect M3's bright upper RGB explicitly.
3. Complete: recomputed and plotted empirical loci from exact fitted stage cores: M3 lower,
   M53 upper plus lower, NGC 2419 upper. Show the NGC 2419 lower/red-HB
   overlap as a separate diagnostic. Distinguish within-bin 16–84% width
   from local-curve residuals and propagated photometric errors, including
   shared-band covariance.
4. Complete: compared M3 and M53 at the same M_g within their common DECam range using
   fixed interpolation. Audit residuals against magnitude, cluster radius
   and measured image-quality quantities. Treat modulus and dust errors as
   whole-cluster shifts. Inspect NGC 2419 within its own native system.
5. Complete: documented measured results, limits of four-cluster coverage and the minimum
   additional system/stage/metallicity cells needed for a conditional
   p(color | M_g, metallicity, RGB, system). Register a new whole-cluster
   test before any subsequent fit; NGC 7006 has already been used. Keep
   WISE as an acceptance diagnostic. Targeted tests passed; code, report,
   small manifests and the selected figure are in the milestone sync.

Measured outcome: M3 upper RGB has 97 clean gr vs 2 clean grz candidates,
but remains confined near `M_g≈+0.4…+0.9`; M3–M53 same-DECam lower loci
have `+0.0275 mag` median `(g-r)₀` difference at common `M_g`. NGC 2419
upper has a `0.090 mag` local gr residual NMAD with a strong radius trend;
only 25 quality PS1 counterparts pass the northern-system cross-check.
See `docs/cluster_rgb_native_system_v2.md` and two new manifests.

Next: the new experiment above registers NGC 5466 for its own whole-cluster
test and records NGC 7006's changed role. The old test remains frozen.

## Completed Objective: first pooled cluster RGB experiment

Status: completed as a bounded cluster audit and registered transfer
experiment. The empirical development sequences and once-only whole-cluster
test are documented in `docs/cluster_rgb_calibration_v1.md`; the tested
pooled A/B models are not adopted as a field-star distance product.

Follow the Pro review of `73ad728`. Existing cold-v4/XD, forward-parallax,
warm-giant models and all registered historical test identities stay frozen.
The new label is each cluster member's measured Legacy `g0` minus an
independent whole-system distance modulus, with shared zero-point error.

1. Correct the interpretation of the metal-poor forward model's residual
   scatter and predictive tails, and of the warm giant kernel width. Preserve
   all existing fitted numbers, decisions and products.
2. Recover the complete Vasiliev–Baumgardt M3 and NGC 2419 membership tables
   with their probabilities and Gaia CMD columns. Join every member to actual
   DR11 Legacy grz on allocated NERSC compute. Report identity uniqueness,
   `Pmember>0.9` core, lower-probability diagnostic layer, grz base/clean,
   dust, brightness, position/crowding and usable WISE bands. Spectroscopy is
   diagnostic, not a per-member eligibility condition.
3. Register broad Gaia-CMD phase regions before fitting Legacy sequences.
   Count RGB, HB/RC, AGB, main sequence and ambiguous members separately,
   include independent spectroscopic stage checks where available, and audit
   clean-photometry loss by magnitude, cluster radius, mask and fraction.
   No member selection by model distance or residual.
4. For credible RGB members, construct per-system `(g-r)0`–`M_g` and
   `(r-z)0`–`M_g` Legacy empirical sequences and width summaries. Propagate
   the external modulus and extinction as shared cluster uncertainties;
   contrast M3 low dust with NGC 2419's E(B−V)≈0.06. Compare existing frozen
   model outputs as diagnostics only. Make small inspectable figures/manifests.
5. Use measured RGB number, color/luminosity overlap and label quality to
   decide whether a minimal low-degree cross-system relation is identifiable.
   M3 has 422 clean lower-RGB and only 2 clean upper-RGB candidates; NGC 2419
   has 391 clean upper-RGB candidates and a lower region overlapping red HB.
   Their secure luminosity ranges barely overlap. M53 is preregistered as a
   development bridge and NGC 7006 as a *whole-system reserved test* before
   either system's Legacy RGB photometry is inspected. If a relation is
   identifiable, assess per-system center, scatter and tails. Test
   WISE on the same reliable unblended stars and report its acceptance rate.
   Do not claim photo-only metallicity or phase certainty from two clusters.
   M53 now supplies 156 clean upper and 253 clean lower candidates, bridging
   `M_g≈−0.19` to `+2.73`; NGC 7006 has 19 clean upper candidates reserved.
   The fixed quadratic A/B diagnostic, whole-cluster test and shared-scale
   sensitivity are registered in `docs/cluster_rgb_experiment_protocol_v1.md`.
   The development fit is frozen in `manifests/cluster_rgb_transfer_model_v1.json`:
   model A already has M3/NGC 2419 median offsets +0.688/−0.580 mag.
   It is a transfer diagnostic, not an adopted RGB distance calibration.
   Commit this model before scoring NGC 7006 once; use the holdout to
   quantify the failure or limited domain, not to retune the curve.
   The once-only NGC 7006 test is complete (19 clean upper-RGB stars,
   A median Δμ +0.166 mag, NMAD 0.323 mag, 5/19 |Δμ|>0.5). The small
   holdout and large development-system offsets do not support adopting
   either pooled quadratic. Preserve the cluster loci and report the
   shared distance/dust scale sensitivities; do not retune on NGC 7006.
6. Validate, document in reverse-chronological WORKLOG, commit milestone
   changes and sync code, docs, small manifests and selected plots across
   local, GitHub and NERSC; large catalogs stay on NERSC.

## Next recommended steps

- Add independent low-dust RGB calibrator systems spanning metallicity at
  *overlapping* luminosities, with separate whole-system tests registered
  before fitting. Give their external distance and dust-scale errors a
  shared-cluster treatment.
- Improve phase evidence for red HB/AGB overlap and quantify per-star image
  quality at the bright end. Preserve the existing clean-grz rule until a
  measured recovery layer is validated.
- Only after those systems exist, test a metallicity-marginalized RGB
  luminosity distribution and an explicit RGB/HB/AGB mixture for ordinary
  targets without spectra. Retain the cold-dwarf baseline as a separate
  conditional product.

## Completed Objective: Pro review of caeb218

Keep cold-v4/XD models, routes and earlier final-test identities frozen.
Complete a bounded correction and calibration round with these milestones:

1. Complete: separate general RVS dwarf/giant evidence, cold-dwarf hypothesis conflict,
   4200–5000 K blue-branch training eligibility and calibrated-abundance
   validity. Preserve raw Redrock QSO/galaxy type with a separate quality
   state; the MWS VAC carries `RR_SPECTYPE` and `RR_Z` but no Redrock `ZWARN`
   or `DELTACHI2`. Record CMD white-dwarf evidence independently from the
   spectral label, count conflicts and omit unresolved conflicts from the
   trusted training core. Version the candidate and joint catalogs and
   verify all frozen distance/route columns against earlier products.
2. Complete: review Gaia source 3601173023628559616 by identity, neighbors,
   photometry, image-quality/exposure metadata and available alternate
   measurements; decide its core eligibility without residual-based cuts.
   Extend the joint luminosity plot to include `M_g≈10.19` anchors.
3. Complete: build a targeted giant sample from qualified broad-temperature RVS class
   evidence and actual SpecDis v2.1 / SPDist v1.0 tables. Preserve each
   catalog's identity, quality, distance uncertainty, training correlation
   and applicability; derive Legacy `M_g` from DR11 `g0` and a distance
   distribution. Stratify cool/warm, `logg<1.8`, abundance-valid and
   RGB/RC-ambiguous cases. Audit overlap and label disagreements. The v3
   identity fix yields 2,217/2,044 valid clean SpecDis/SPDist labels;
   both-valid Legacy Mg labels differ by −0.207 mag median. Details:
   `docs/giant_vac_v3.md`.
4. Complete as a bounded, non-adopted model experiment: select independent
   cluster systems with actual
   qualified members and DR11 light; keep whole systems out of fitting.
   Fit and validate a first bounded photo-only giant luminosity relation
   only where label quality and external scale coverage support one.
   The registered grz-only warm evolved-star kernel-mixture test is complete
   (`docs/giant_photo_baseline_v1.md`): 588 reserved stars yield 0.464 mag
   NMAD against SPDist point labels, but five M3 stars show +0.367 mag
   median modulus shift against an independent RR Lyrae reference. Do not
   adopt this model as a giant distance product. A separate
   NGC 2419 RR Lyrae whole-system audit is complete: 13 valid SPDist giants
   have pooled median offset +0.007 mag, while three <5000 K giants have
   median −0.543 mag, so the cool branch needs further scale validation.
   The 4200–5000 K and cooler RGB samples are reported separately. A DESI-first ranking of
   untouched complete DR11 north/south 10° cells identified two southern
   development cells and one separated northern reserved cell. Their DR11
   joint samples have 225/59 conservative 4200–5000 K giants and 173/11
   clean low-dust giants in development/reserved roles. Only 42/2 retain
   valid SPDist labels, so a K-giant model is not fitted from this set;
   `docs/giant_ranked_cool_yield_v1.md` records the selection and label
   bottlenecks. The existing eleven fields supply another 42 SPDist labels
   at 4200–5000 K but do not repair the two-object reserved check. The
   northern reserved optical loss is dominated by bright fraction/mask
   failures, with rejected/retained median `g0` 15.53/18.28.
5. Complete as a bounded spectroscopy-conditioned experiment: combine the seven-field and four targeted-field main-sequence samples
   with source identity deduplication. On development-only data, compare a
   low-dimensional smooth color baseline with and without one continuous
   [Fe/H] term using a forward parallax likelihood for high, medium, weak
   and negative observations. Propagate optical, iron and intrinsic scatter;
   assess parameter/prior sensitivity and reserved-field parallax-space
   predictions. Keep this a feasibility experiment, not a new all-sky release.
   The one-iron model improves reserved parallax log density in five fields;
   β ranges from −0.679 to −0.654 mag/dex in leave-one-development-field-out
   fits. Its use for photo-only targets awaits a metallicity population prior.
6. Complete: validate focused code/data results, update reports and WORKLOG,
   commit coherent milestones and sync programs, manifests and selected
   figures across local, GitHub and NERSC. Large catalogs remain on NERSC
   compute.

## Next recommended science steps

- Keep cold-v4 conditional distances and XD non-adoption decision frozen.
  A global cold-dwarf catalog still needs class probabilities and a
  metallicity-population prior; the spectroscopic iron coefficient alone
  cannot be applied to stars without measured abundance.
- Before another giant fit, identify a low-extinction independent system
  with enough clean K giants and an external distance scale. Audit the
  bright-end fraction/mask losses and SPDist K quality there, using PS1
  only as a photometry cross-check where useful. Preserve RGB, RC and
  subgiant ambiguity explicitly; do not tune to the five M3 members.
- If a photo-only giant experiment is resumed, compare actual grz and
  usable WISE inputs on the same objects, preserve multimodal luminosity
  distributions, and register a new whole-system test before model choice.

## Completed Pro Follow-up Objective

The latest Pro review of `1acf946` is in a bounded joint-calibration round.
Keep cold-v4 models, routes, registered XD adoption gate and historical test
identities frozen. Correct the XD physical interpretation and Gaia point-
reference coverage wording; version the candidate export with existing class
evidence; build a same-star DESI–Gaia–Legacy feasibility sample in seven
registered fields and four DESI-selected DR11 fields. Decide from measured
overlap whether a blue metal-poor
main-sequence relation can be calibrated and identify K giant/cool RGB labels.
No new distance model or deep interval is adopted in this round.

## Current Round Milestones

1. Complete: revise XD result interpretation, label raw interval coverage relative to
   noisy Gaia point references, and correct blue inventory base versus clean,
   low-dust denominators. Keep the original v4 and XD decision records intact.
2. Complete: add per-candidate DESI RVS/Redrock evidence availability, source, quality,
   conservative class and conflict flag. Export versioned v2 FITS products on
   allocated NERSC compute, retaining v1 catalogs and photometric distances.
   Unknown spectra remain unknown. Verify schema and counts field by field.
3. Complete: on allocated compute, assemble a bounded same-star DESI–Gaia–Legacy table
   from `configs/joint_calibration_fields.json`. Start with unique,
   unambiguous DESI matches and report measured/clean grz, low dust,
   4200–5000 K calibrated continuous Fe/H and formal error, conservative
   `logg−sigma_logg>4.2` main-sequence core, transitional/evolved and CMD
   white-dwarf candidates. Retain raw/corrected parallax and weak/negative
   values; derive M_g only for quality high-S/N anchors. Reserve separate
   fields for subsequent validation before any model fitting.
4. Complete: report color, temperature, metallicity, brightness and sky coverage by
   class and parallax layer. Quantify whether the same-star metal-poor core
   supports zero point, color slope and metallicity dependence; otherwise
   state the specific missing overlap. Inventory reliable K giant/cool RGB
   labels and independent luminosity resources for the next science branch.
5. Complete: run focused validation, write concise scientific report and WORKLOG,
   commit milestone(s) and synchronize programs, docs, manifests and selected
   figures through local, GitHub and NERSC. Catalogs remain on NERSC.

Current compute checkpoint: v2 candidate jobs 60484208/209/210 completed
and allocated validation 60484704 confirms all 14 frozen identity/route/
distance columns match v1 for 395,629 objects. The seven-field joint study
60484207 contains 37,214 unique DESI matches, 224 clean low-dust high-S/N
conservative cool-main-sequence stars and only one `[Fe/H]<−1.5` anchor,
none blue of the frozen edge. DESI-first ranking 60484858 identified four
unprocessed DR11 fields with 8/8/6/4 low-dust high-lat metal-poor targets
at *raw* Gaia S/N≥20. Array 60485082 built those fields; dependent job
60485094 found 132,530 unique matches, including 18 high-S/N metal-poor
main-sequence core stars. Five lie blue of the v4 edge (4 development,
1 reserved). The clean metal-poor core has another 42 at S/N 10–20, 228
at S/N 0–10 and 3 negative corrected parallaxes. One blue high-S/N object
has discordant optical and Gaia/spectral colors. Targeted fields include
230 conservative cool giants, 103 clean low-dust, but zero direct high-S/N
geometric giant anchors. No new model is adopted.
The cold-v4 and registered XD decisions remain frozen.

## New Round Milestones

1. Complete: reconcile the prior review's interpretation and publish an explicit
   development/selection protocol and candidate-output schema.
2. Complete: export v4 per-candidate A/B/C choice, higher-tier fallback reasons, support
   ratios, infrared-conflict marker, cold-dwarf-hypothesis status and validated
   depth state without changing distances or deleting conflicts.
3. Complete: build a full-covariance heteroscedastic deconvolved Gaussian mixture
   `p(M_g, colors)` on exactly the v4 A/B/C training identities. Use 16/32/64
   components and propagate shared-band and Gaia label uncertainty.
4. Complete: compare configurations by held-out development sky blocks. On identical
   accepted objects, compare chosen candidate against frozen v4 in bias,
   NMAD, tails, probability quality, g/r perturbation response and error/color
   strata. The registered gate rejected XD K=32; no new final test follows.
   A separate color-stratified g/r response diagnostic confirms the same
   direction in both occupied color bins without altering that decision.
5. Complete: define the metal-poor blue branch from reliable Gaia/DESI labels: coverage,
   color-boundary failures, CMD position and giant/nonstar confusion. Keep it
   distinct from the frozen cold-v4 box. The current four-field inventory
   and label/anchor contract are in `docs/cold_v5_blue_branch.md`.
6. Complete: validate, document, commit and synchronize programs, small manifests and
   figures across local, GitHub and NERSC. Keep catalogs and model files on
   NERSC and use allocated CPUs for scans/training. Three candidate exports
   and single-table checks are complete; 81 tests pass. The final color
   response manifest and figure close the comparison record.

## Completed Previous Round Milestones

1. Complete: recompute common-acceptance crossover centers, paired differences,
   directly bootstrapped median differences and common-sample NMAD from the
   existing per-source arrays. Keep full-flow acceptance and NMAD visible.
2. Complete: correct the weak-parallax subgroup PIT for each observed-SNR truncation
   interval; simulate the same selected statistic to calibrate its center.
3. Complete: record each tier fallback reason and complete WISE quality evidence.
   Compare a conflict marker and a conservative hold policy on development
   dwarf, giant, metal-poor and unlabeled candidate samples. Assess boundary
   stability under reported measurement errors.
4. Complete: force A/B/C on identical supported stars in the three native fields;
   report Gaia residuals and within-star tier differences. Match same-tier
   complete inputs and photometric quality across fields; separate label and
   model-prediction contributions, with parallax/brightness strata.
5. Complete: measure fixed-tier PS1 g/r/z/grz substitutions and ±0.005/0.01/0.02 mag
   band responses on the same qualified stars, plus optional rerouting.
   Report center, scatter, tails, support-edge and color dependence.
6. Decision: retain v4 distance routing and add a diagnostic infrared support
   conflict/type-risk flag. A hard rejection loses 3.5%–4.1% of strict Gaia
   cold anchors and 13.4%–14.7% of quality-qualified DESI cold dwarfs in the
   two useful development fields. A future hard-hold or fitted correction
   needs separate calibration and independent final validation.
7. Complete: validate code/results, update reports/worklog, and sync committed
   programs, manifests and selected figures to local, GitHub and NERSC.

## Previous Diagnostic Round (through 88f7330)

The preceding Pro-review requirements are complete: the frozen model and route
were held fixed; extinction algebra, selection-aware weak-parallax PIT,
WISE20 wide-binary and DESI boundary checks, and the same-source 2×2
noise/template crossover are documented in `docs/pro_latest_round.md`.

Three preregistered independent native-transfer fields have been scored once.
South RA330 and RA20 medians are −0.0178 and −0.0520 mag; north RA130 is
+0.0687 mag. The contrast persists at corrected parallax ≥2 mas, after
outcome-blind source matching, in RUWE≤1.1 and ordinary tangential-speed
strata. Six preregistered sky-census fields repeat positive medians in
three informative positive-b regions; four opposite-sign Galactic/ecliptic
fields yield too few low-extinction anchors to isolate coordinates.

The bounded foreground-dust sensitivity job 60462368 is complete. Scaling
the catalog extinction correction to 75% leaves north-minus-south contrasts
within 0.003–0.004 mag of baseline; the difference persists even with no
correction. See `docs/cold_v4_dust_sensitivity.md`. This is explanatory use
of already inspected fields, not a fitted dust map.

The PS1 relative grz audit was registered before reading PS1 rows and is
complete. On the restricted PS1-quality samples, Legacy-minus-transformed-
PS1 g medians are +0.0089/+0.0046/−0.0039 mag in south RA330/south RA20/
north RA130. Same-source three-band substitution changes the frozen route's
residual centers, but the restricted color and footprint coverage plus
Legacy/PS1 calibration ancestry make this a sensitivity diagnostic. See
`docs/cold_v4_ps1_relative_audit.md`.

## Outstanding Issues and Validation Criteria

- A causal optical-system test needs an independent reference with a
  validated cool-star bandpass transformation or a matched cross-field
  training/calibration design. The existing PS1 comparison constrains
  relative measurement response on only its qualified subset.
- Preserve the v4 forests, color box, support and WISE20 policy. The current
  median distance remains conditional on the cold-dwarf hypothesis. Deep
  nominal intervals are still withheld because the independent deep test
  undercovers in multiple measured-r bins.
- If PS1 or a later independent source identifies a plausible cause, register
  new calibration and final sky regions before fitting a correction. Existing
  final regions stay explanatory and cannot validate that correction.
- Run targeted tests, verify frozen hashes and source identities, inspect
  figures, update documentation and sync committed programs, reports, small
  manifests and figures across local, GitHub and NERSC. Catalogs and models
  remain on NERSC.

## Milestones

1. Complete: freeze baseline commit, model checksums, original test predictions and
   nside=64 test cells. Preassign one external calibration and two external
   final-test fields before examining model residuals.
2. Complete: reconcile strict and recovery nonoptical conditions; require DESI quality
   and calibration domain in spectral residual bins. Record impact on counts.
3. Complete: decompose the recovered bright-star offset with matched strict controls,
   out-of-fit strict predictions and paired Legacy/PS1 photometry replacement.
4. Complete: run the three external fields with unchanged selection and first measure
   direct transfer of the frozen baseline models.
5. Complete: calibrate 68%/95% intervals on the preassigned external calibration field;
   score them once in the two final-test fields, including red-color bins.
6. Complete: run raw-flux noise injection at observed target-depth S/N and report
   acceptance, residual and interval coverage by layer and depth.
7. Complete: quantify target input coverage and pure-photometry cold-branch selection
   against independent Gaia/DESI labels. Plot, document and sync all results.
8. Complete: correct the paired PS1 statistics in the report, and rerun
   target coverage with a training threshold defined by the tenth *other*
   object (k=11 self-query; k=10 external query). Publish clearly named
   color-box recall, color-plus-support recall, and known-nonstar leakage.
9. Complete: before any source inspection, freeze `configs/next_fields.json`. Its
   RA 205–215/Dec −10–0 field is development calibration; RA 230–240/Dec
   5–15 and RA 50–60/Dec −30–−20 are untouched final tests. The previous
   north/south fields now count as development evidence for any new method.
   After the first final field yielded only 25 cold anchors due the fixed
   E(B−V) cut, register two additional high-latitude fields in
   `configs/supplemental_fields.json` before reading their source rows.
   Evaluate and report all four final fields regardless of their counts.
10. Complete: build a revised noise experiment on the identical anchor stars, identical
    target noise rows and one shared five-band realization for A/B/C. Draw
    noise from a grz mother pool including weak WISE detections; quantify
    source-template noise, all-tier acceptance, strict quality, Mg and final
    distance-modulus/distance residuals and interval coverage. Cluster repeat
    realizations by source for uncertainty.
11. Complete: fit bias correction and conditional 68/95% interval expansion using only
    application-visible Legacy/WISE colors, magnitude and photometric errors.
    Keep fit, calibration and final test identities disjoint. Report bias,
    NMAD, both coverage rates, low/high misses, interval width, count and
    spatial-block uncertainty by color and depth. Compare same-star A/B/C
    under a common training identity set before attributing band benefit. The
    original cold_baseline.py already supplies that common-fit comparison;
    retain its result while assessing new external-field performance.
12. Complete: audit dwarf, giant, nonstar and other/unknown labels across color,
    brightness and sky; state selection of each labeled sample. Evaluate
    class-conditional recall and leakage. Use cold-dwarf-hypothesis distances
    with type-risk and support flags until calibrated type probabilities are
    possible. Keep APOGEE auxiliary and recovery candidates separate.
13. Complete: commit and synchronize programs, manifests, reports and selected figures
    among local, GitHub and NERSC; keep catalogs and models on NERSC. Review
    final-field metrics and unresolved limits with the user.
14. Complete: export a bounded photometry-only candidate demonstration in
    an independent field, with frozen-model median distances and explicit
    support, optical quality, depth and unverified-type flags. No class
    probability or calibrated interval is assigned.
15. Complete: audit the fixed highest-available A/B/C routing rule together
    with color-box and support selection on all four registered final fields.
    Report the selected fraction and direct frozen-model distance performance,
    including Gaia-color diagnostics, before any claim about a selected catalog.
16. Complete: register cold_v4 expanded strict-anchor training, an independent
    route-calibration field and three new untouched 10° final fields before
    reading their source rows. Fit the tier-specific forests, add feature-
    matched support and calibrate the complete routing flow without a center
    correction. Evaluate every registered final field and keep the original
    c3637cb forests/results frozen. All three new final fields completed on
    NERSC; the fixed route selects 4,991/4,784/2,681 strict cold anchors
    and achieves final-modulus 95% coverage 96.0%/94.7%/95.0%.
17. Complete: pass the shared five-band flux-noise experiment through the
    complete cold_v4 color box, feature-matched support, tier fallback,
    forest and route-calibrated intervals. Report acceptance, strict quality,
    final distance-modulus coverage and source-cluster uncertainty by depth.
    The four r=18–22 bins have 95% final-modulus coverage
    92.5%/91.8%/92.4%/91.0%; the deepest bin's strict-quality fraction is
    32.3%, and W2 is selected in only 51/1,784 draws. The observed failure
    is a depth-calibration limit, not a reason to change frozen final tests.
18. Complete: without changing forests, report A/B/C × clean/strict/other
    image-quality and error/support strata for calibration, new final Gaia
    fields, shared noise and real photometric candidates. Include per-tier
    bias/NMAD/68%/95% coverage/tail misses/width, sky- or source-cluster
    uncertainty, and complete-route intersection with grz_clean. The real
    candidate/Gaia audit and new deep source-cluster tier diagnostics are
    published; sparse deep C is explicitly recorded.
19. Complete: applied the complete v4 route to deduplicated, quality-qualified
    Gaia/DESI labels in the new fields. Measure dwarf recall and giant/nonstar
    leakage by tier, clean state, fallback, color, magnitude, errors and sky;
    separately audited calibrated-domain metal-poor labels. Two final fields
    have DESI matches; RA0–10 has none. Defer type probabilities until label
    selection and class priors are supportable.
20. Complete: corrected simulated flux IVAR when template noise exceeds
    target noise, and corrected the report's description of borrowed masks.
    Compare only a few predeclared routing policies on identical five-band
    development observations, considering precision, coverage, width and
    acceptance. Development chose and hash-locked `grz_clean` plus WISE
    S/N>=20; tested it on separately registered fields.
21. Complete: assembled high-S/N templates and WISE-unconditioned target-noise
    environments from several fields; isolate fit/development, calibration
    and final-test identities and sky blocks. Calibrate final distance-modulus
    intervals by chosen tier and measurable noise/support using independent
    sources. RA35–45 calibration completed with one observation per source
    per target-noise depth. Superseded v1 grouping by injected target-noise r;
    v2 groups by measured r and deduplicates source identities in each bin.
    The one-time RA170–180 final test has 95% coverage 92.6%/92.9%/95.1%/92.3%
    and 68% coverage 62.6%–65.2% across measured r18–22. Deep v2 intervals
    remain diagnostic pending a new development/calibration/final sequence.
22. Complete for current scope: used isolated wide-binary/cluster reference systems for color- and
    brightness-dependent distance checks, then assess weak/negative Gaia
    parallaxes with a parallax-space forward model and documented selection.
    Examine metal-poor, binary, extinction and field dependence of bias.
    Initial final-field check has 456 clean-routed pairs and 201 Blanco 1
    members; the pair fainter-minus-brighter median is +0.046 mag.
23. Complete: publish the bounded application-range report, selected figures,
    small manifests and validation; update README/WORKLOG/PLAN, commit and
    sync local, public GitHub and NERSC. Keep catalogs/models on NERSC.

## Scope

Original field RA [0,10), Dec [-10,0) remains a locked baseline. Prior field
roles and source/model hashes are in configs/followup_fields.json; new roles
are in configs/next_fields.json. The strict optical and Gaia criteria remain
the comparison standard. Cold-v4 roles and fixed method are in
configs/cold_v4_fields.json. The full-footprint scan remains stopped.

## Next Recommended Objective

Keep frozen v4 as the conditional cold-dwarf distance baseline. Build a
targeted K-giant/cool-RGB class and luminosity sample from qualified DESI
spectra, nearby high-S/N Gaia giants, clusters and independently audited
spectroscopic-distance resources. Register development and final identities
before fitting or evaluating a new giant relation. Keep class and metallicity
uncertainty explicit for no-spectrum application targets.

For the metal-poor main-sequence extension, the targeted DR11 sample supplies
18 high-S/N anchors below `[Fe/H]=−1.5`, five blue of the old edge and only
one blue in reserved validation. Audit the discordant-color case and seek
more clean geometric anchors before fitting a blue color–luminosity relation.
Develop a forward-parallax likelihood for the 42 intermediate, 228 weak and
three negative-parallax clean metal-poor core objects; preserve the spectral
selection model and source identities. The XD comparison remains a research
candidate under its registered gate, with no change to v4 output.
