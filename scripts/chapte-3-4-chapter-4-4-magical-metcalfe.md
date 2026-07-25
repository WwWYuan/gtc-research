# Ch3.4 判别实验修复 + Ch4.4 最终统计量 shootout + 全实验方向总览

## Context

三个悬挂问题一次收口(本次会话范围 = **契约 + 实现 + smoke**,pilot/production 留人工 gate):

1. **Ch3.4 判别实验(Gaussian / t / grouped-t)存在硬伤**:缓存的 CvM `exchTest` 基准只用了 N=50 个 multiplier replicates(已验证:36,030 行缓存中最小 p=0.0098 > BH rank-1 界 0.05/15=0.0033),单对拒绝在数学上不可能——"0–1.2% 拒绝率"部分是 p 值分辨率伪影。且 chapter3 无正式实验契约、报告缺 3×3 混淆矩阵/假阳率表/MC-SE。
2. **Ch4 method 3 需要冻结最终统计量**:oracle 程序已证明信息量不缺(O1/O2 power=1.0)、损失在离散化+无向 χ² 标量化;Multi-Q FAIL(自适应 q 非杠杆);CF_LINEAR 探索性 PASS。策略:小型 shootout + 预注册裁决规则,**无论如何产出冻结的最终统计量**。
3. **需要一份按探索方向组织的英文总览**(结论精简,但每方向的核心数学表达式必须精确)。

**Multi-Q 决议**(已讨论):FAIL 是窄口径预注册判定("组合统计量相对最优单 q 无 ≥+0.10 实质增益"),不否定"q 重要"。q 作为预注册因子携带;"固定 q vs 小网格"作为带证据表的导师决策项,由 exp7 中的 T_max 候选直接产出实用级证据。

**最终论证链(用户目标)**:论文要立的 argument 是——"现有方法对 t vs grouped-t 的分辨力不强,需要更好的分辨方法",同时给出**现有方法有用的边界**。三件事分工:
1. **ch3.4(Workstream A)** → 单数据集三选判定的混淆矩阵证据:BIC 过拟合 t→GTC、修正后 CvM/exchEVTest 仍弱 ⇒ "现有工具弱"的直接证据。
2. **exp4 frontier(已有契约,后续独立 gate)** → power–consequence map:23 个 (ν1,ν2) 对 × ρ × N 的检测边界 + ES 实质性叠加,"missed-and-harmful" 类别即核心 limitation ⇒ "有用边界在哪里"。exp4 的前置条件(oracle sentinel 审阅)现已满足,处于可激活状态,但不在本次范围。
3. **exp7(Workstream B)** → "更好的方法"本身。

**Workstream A 与 exp4 的对齐**(经逐条核对 experiment4_frontier_contract.md):exp4 §6.2 已预注册修正版 CvM 协议(exchTest N=999、p=(1+exc)/(N+1)、15 对 BH、数据集判定 any(p_BH≤.05)、head-to-head panel 限定),并明言旧 N=50 结果"不是功效证据,不得回收";§6.4 已废除固定 1.96、要求 d=6 Gaussian 参考模拟校准;§6.5 规定 BIC 不做全网格功效竞争者、仅 sentinel 描述。**A1 契约直接引用这些规格作为共享 spec**(同一协议两处引用,不另立口径),ch3.4 的独有 deliverable 是 40-scenario 网格上的三选混淆矩阵与论文章节呈现。

## 已验证的关键事实与坑(写进契约的 provenance notes)

- copula 1.1.6:`exchTest(x, N=1000, ...)`, `exchEVTest(x, N=1000, estimator=c("CFG","Pickands"), ...)` 签名已确认。
- **坑 1**:committed 的 `make_scenarios()` 只建 8 个 scenario,pilot RDS 实为 40 个(未提交的扩展网格生成)。基准重算安全(用 RDS 内存储的 scenario spec + 原 seed 公式 `(260826 + n*1009 + scen*9176 + rep*37) %% intmax` 复现数据集),契约记录此 provenance 缺口,不悄悄"修复"。
- **坑 2**:`exchEVTest(CFG)` 实测 ~34s/pair @ N_mult=999, n=1000 → 全 pilot 36,000 对检验 ≈130h 不可行 → 预注册子集协议(见 A1)。
- **坑 3**:冻结基线的 0.076 worst-case size 在 **d=9** 网格上;(2,8) power cells 与 CF_LINEAR 均为 d=6 → exp7 必须新推 d=6 pivotal thresholds。
- **坑 4**:新结果写**新文件** `ch3_exch_benchmarks_v2.rds`,绝不动 `ch3_cvm_exchangeability.rds`(内含 30 行杂散 cvm_N=10)。
- **坑 5**:CF/T_EC 的 between-pair 形式依赖 partition/orientation;探索性 PASS 的 scope 是固定序 S0=(1,1,1,2,2,2) → 契约声明 scope 限制 + orientation-max 次级变体。
- `oracle_ceilings.csv` 中 0.511/0.788 是 **q=.80** 的 O3 行(q=.60 为 0.274/0.467),引用须标注。
- family RDS 零假设条件比 r0≈0.495–0.507 → 产品化 CF 用解析 r0=1/2。
- T_EC 原型实测 0.021s/pair @ n=1000,可行。`experiment7` 命名无冲突。

## Workstream A — Chapter 3 判别实验论文级化

### A0. 实验网格(混淆矩阵的 scenario 与 N 的精确定义)

沿用 pilot 已冻结的网格(已从 `ch3_pilot_results.rds` 逐项核实):

- **Scenario = 4 种 scale 模式 × 10 种 DGP 配置 = 40 个**,d=6,每 scenario 每 N 有 R=20 个数据集:
  - scale:`equi_0.7`(等相关 ρ=0.7)、`equi_-0.15`(等相关 ρ=−0.15)、`ar1_0.75`(AR(1) ρ=0.75)、`signed_factor`(带符号因子 α=0.5)
  - DGP:Gaussian;t(ν=3)、t(ν=8)、t(ν=15);GTC(ν=(2,8)) × 3 种 partition {balanced_3v3=(1,1,1,2,2,2), one_vs_five=(1,2,2,2,2,2), two_vs_four=(1,1,2,2,2,2)};GTC(ν=(8,15)) × 同 3 种 partition
- **N ∈ {200, 500, 1000}**(共 40×3×20 = 2,400 个数据集,与旧缓存 seed 配对)。
- **混淆矩阵口径**:3×3 矩阵 P(decide F′ | truth F),F∈{Gaussian, t, GTC}。报告两级:(i) 按 (scale 模式, N) 分面(每格 truth-行由该 scale 下的对应 DGP 汇集:Gaussian 行 R=20,t 行 3×20=60,GTC 行 6×20=120);(ii) 跨 scale 汇总按 N。所有率带 MC-SE=√(p̂(1−p̂)/R_row)。

### A1. 新契约 `scripts/chapter3/ch3_discrimination_contract.md`

模板:experiment3_contract.md / oracle_ceiling_contract.md。内容:

- **三 gate 形式化假设**(Gate 1/2 的协议直接引用 exp4 契约共享 spec,不另立口径):
  - Gate 1 tail-type:H0 = 尾部与拟合 Gaussian copula 相容;检验 = Gaussian-null 残差筛,cutoff 按 exp4 §6.4:max-over-u 统计量从 d=6 Gaussian 参考模拟按 (scale,N) 校准 95 分位(废除固定 1.96);BIC(t vs Gaussian) 作 sensitivity。
  - Gate 2 heterogeneity:H0 = 所有 15 个 pairwise copula 坐标可交换 C_ij(u,v)=C_ij(v,u);主检验按 exp4 §6.2:`exchTest`(GNQ 的 NS_N,CvM 型)**N_mult=999/对**,p=(1+exceedances)/(N_mult+1),数据集内 15 对 BH,数据集判定 any(adj-p<0.05);第二基准 = `exchEVTest`(Kojadinovic–Yan S_N^A,CFG 主 / Pickands 次),同 BH 协议。契约明记 exp4 的警句:旧 exchTest(N=50) 结果不是功效证据,不得回收。
  - Gate 3:BIC 三选确认(记录一致性,不裁决;呼应 exp4 §6.5——BIC 不做功效竞争者)。
- **exchEVTest 预注册子集协议**(算力约束):N_mult=249(p 分辨率 1/250=0.004,满足 BH rank-1 界)、仅 n=1000、每 scenario 前 5 个 rep → 200 数据集 × 15 对 = 3,000 对检验,4 workers ≈2h。exchTest 全量(2,400 数据集 × 15 对,N_mult=999)≈1.0–1.4h(4 workers)。
- **预注册决策规则**:无尾→Gaussian;有尾且可交换→t;有尾且不可交换→GTC。
- **预推效应预测**(跑前写死,双向承诺):修复后 GTC(2,8) between-pair 拒绝率若纯属分辨率伪影应升至 5–15%;若仍在 floor → 结论"CvM 功效受限而非分辨率受限"。exchEVTest 预测 10–25% @ n=1000。Gaussian/t 数据集的对级拒绝 ≈ BH floor ≤5%。
- **Kill**:修复后两基准的 GTC between-pair 拒绝率均 ≤ floor+2·MC-SE → 停止基准迭代,记录 heterogeneity gate 功效限制(不做 solution-before-diagnosis)。
- Stages:smoke(本次)→ pilot 重跑(人工 gate,证据=smoke timing 外推 2× 内)→ production(仅当决策边界在 R=20 下不清)。

### A2–A5. 实现与 smoke

- **新 runner** `scripts/chapter3/run_ch3_exch_benchmarks.R`:CLI `smoke|pilot`,复用 `simulate_scenario()`(generate_ch3_smoke_data.R:121)+ 原 seed 公式(generate_ch3_latex_assets.R:577),`mclapply` 4 workers,每 5 数据集 checkpoint,写 `ch3_exch_benchmarks_v2.rds`(长表,键含 test/N_mult/estimator)。
- **表生成器更新** `generate_ch3_latex_assets.R`:`fmt_rate_se()` 全表套用;新增 `table_decision_confusion_N{200,500,1000}.tex`(A0 口径)、`table_decision_fp.tex`(P(GTC|Gaussian)、P(GTC|t) 按 N)、`table_exch_benchmark_comparison.tex`(N_mult=50 vs 999 对照);CvM 段改读 v2 缓存,smoke-only 时优雅降级。
- **报告接线** `ch3_tail_diagnostics_report.tex`:Methods(形式化定义、校准协议、MC-SE 约定,替换 "N=50" 句)/ Results(\input 新表)/ Decision rule & limitations / 复现附录(含 provenance note)。正文数字待 pilot 后填。
- **smoke(本次跑)**:12 数据集({Gaussian, t3, GTC2-8bal}×{equi_0.7, ar1_0.75}×n∈{500,1000}),≈5 min(4 workers)。验证:最小可达 p<0.001、BH 机制、缓存 schema、timing。

## Workstream B — Experiment 7 最终统计量 shootout

### B0. CF_LINEAR 是什么(SPEC.md 原始定义 + 例子)

对每对 (i,j):A_ij、B_ij 为深度 q 的两个折叠方向区域计数,M_ij=A_ij+B_ij。零假设(可交换)下 A_ij|M_ij ~ Binomial(M_ij, r0),r0=1/2。donor 家族(canonical grouped-t)的 H1 条件比 r1_donor,ij = P(落 A 区 | 落 A∪B) 由 MC 算出,**模板 = 自然参数方向**:

    θ_donor,ij = logit(r1_donor,ij) − logit(r0)
    CF_LINEAR  = Σ_{i<j} θ_donor,ij · (A_ij − M_ij/2)

即:donor 告诉每对"A 应偏向哪边、偏多强",统计量是**带符号线性对比**(vs 基线 T_chi2=Σz² 丢方向)。举例(示意):(2,8) balanced、等相关下 15 对只有 3 种 pair-type——within-低ν(3 对)、within-高ν(3 对)、between(9 对);donor MC 若给出 between 的 r1≈0.55、within≈0.50,则 θ_between≈logit(.55)−logit(.5)≈0.20、θ_within≈0——CF_LINEAR 就近似"9 个 between 对的有向超额计数之和"。donor 幅度整体缩放不影响(经验校准后只有方向和相对权重起作用)。

**产品化改动**(探索版 → 可部署版):探索版的 θ 取自 oracle 档案里另一 ρ 家族的 H1 计数概率;产品版改为**预计算模板库**——从 canonical donor DGP(grouped-t (2,8) balanced,等相关 donor ρ∈{.3,.7})直接双变量 MC(L=2×10⁶/pair-type)算 r1,评估目标 ρ 用另一 ρ 的模板(复现已验证的 leave-one-rho-out 几何,donor/target θ 夹角 cos≈0.98、9/9 between 符号一致);r0=1/2 解析。模板库 = 3 pair-type 数 × donor ρ × q,存 `results/exp7_templates.csv`,与 family RDS 的 count_p1 对账。**不用任何目标数据的 H1 信息**。

### B1. 候选集(按用户要求扩充;全部预注册、共种子配对、全部有资格被冻结)

| # | 统计量 | 定义 | q 因子 | 角色/预测 |
|---|---|---|---|---|
| 1 | `T_chi2_C02` | Σ_{i<j} Z_ij², Z_ij=log((A+½)/(B+½))/se | .60, .80 | 冻结基线;q=.80 预计 ρ=.3 中等提升 |
| 2 | `T_max` | max_{q∈Q} T_chi2(q),**Q={.60,.75,.80,.85,.90}**,**联合** pivotal 校准 | 网格 | Multi-Q 的实用版;预测相对最优单 q 无 ≥+0.10 增益(oracle 证据)——**直接产出"固定 q vs 网格"导师证据表**。**稀疏计数守卫(预注册)**:校准阶段若某 q 在该 N 下中位 M_ij<5,则该 q 按规则从该 N 的 T_max 剔除并记录(镜像 Multi-Q 排除 q=.95 的资格规则;q=.85/.90 在 N=500 有触发风险)。单 q 诊断 T_chi2(.85)/T_chi2(.90) 顺带报告 |
| 3 | `CF_LINEAR_prod` | Σ θ_donor,ij (A_ij − M_ij/2)(B0) | .60, .80 | 主力;若模板迁移存活 ≈0.32/0.52 (ρ=.3), 0.85/0.99 (ρ=.7);塌回基线则记录产品化失败,不回调 |
| 4 | `CF_LR_prod` | Σ [A log(r_cf/½)+(M−A)log((1−r_cf)/½)], r_cf=logistic(θ_donor)·式(SPEC) | .60 | **= O3_q 的可部署形式**(见下);预测介于 CF_LINEAR 与 O3 之间 |
| 5 | `T_EC,q` | N·Σ_between ∫_{D_q}{Ĉ(u,v)−Ĉ(v,u)}²dĈ, D_q=[0,1−q]²∪[q,1]² | .60, .80 | 攻离散化损失;预测落在基线与 q=.80 O3 锚点 (0.511/0.788) 之间 |
| 6 | `T_Λ` | Σ_between Σ_{b∈{1.5,2,3}} {Λ̂(b,1/b)−Λ̂(1/b,b)}²,Λ̂(x,y)=(N/k)Ĉ(kx/N,ky/N) | k 代替 q | 文献程序的渐近尾路线(Koike Δ_Λ);预测 N≤1000 下劣于基线(综述判断),入选目的是**记录该路线在论文 N 下是否被支配** |

**T_Λ 设计已对照 Koike–Kato–Hofert 原文修正**(综述 §5.6,eq. delta-lambda):(a) Δ_Λ 反对称(Δ(1/b)=−Δ(b),Δ(1)=0),故 b-网格只取 **b∈{1.5,2,3}**(b=1 恒为零、倒数对冗余,原拟 {1/3,1/2,1,2,3} 作废);(b) 原论文 L=100、k=15,000 是 N=10⁶ 的设定,不可搬用;其真实数据(N≈1250,与论文尺度同量级)用实用规则 **k=0.2N** → 本设计 k=⌈0.2N⌉ 为主(N=500/1000 → k=100/200;b=3 时最深坐标 k/(3N)≈0.067 仍有 ~33–67 个有效点),k=⌈√N⌉ 作预注册敏感性变体;(c) bootstrap/重采样若用到必须重排名(Bücher–Dette 教训)——本实验用 pivotal 校准,不涉及。

**关于用户三问的回答(已并入上表)**:T_Λ(b) 和 T_max **合理且便宜**,都纳入——T_max 还顺带解决导师决策项的证据;**O3_q 不能直接用**(它用 oracle 的真 DGP 单元概率 p1/p0,部署时不可知),它的可部署等价物就是 CF_LR(把 donor 的自然参数移位嫁接到目标 null 上的 count-LR),故以 `CF_LR_prod` 入选。

### B2. 校准与裁决(明确数字)

- **Pivotal 阈值(已按 oracle report 修正为最近 t null)**:canonical null = **pseudo-true 普通 t copula**,d=6,参数取自 `final/oracle_pseudotrue_parameters.csv` 的 O2_tau 行——**(ν=3.9369, 等相关 ρ=0.3)** 与 **(ν=4.3502, 等相关 ρ=0.7)**,即 (2,8) grouped-t 在 tau-固定 scale 下的最近 ordinary-t 逼近(替换旧 exp1 的 ν=5 约定;这是对检测最保守、最难的 null)。每个 (ρ, N∈{500,1000}) 组合模拟 **M=2,000** 个 null 数据集(共 4 组);每候选统计量的阈值 = 其 2,000 个 null 分数的 type-8 经验 95 分位(每 (统计量,q,ρ,N) 一个阈值;T_max 在同一批 draws 上对存活 q 取 max 后再取 95 分位=联合校准)。部署语境:实践中 ν̂/ρ̂ 由数据估计后从拟合 null 取阈值(=composite-null bootstrap 路径);pseudo-true pivotal 是 pilot 阶段的受控近似,契约中说明。
- **Size 验证网格**:4 个 null 家族 {Gaussian, t(ν=2), t(ν=5), t(ν=15)} × 5 种 scale {equi ρ=.3, equi ρ=.7, equi ρ=.9, AR1(0.75), signed_factor} = **20 cells**,每 cell × N∈{500,1000} 各 **R=1,000** 个数据集(共 40,000);worst-case size = 40 个 (cell,N) 组合的最大拒绝率(nominal .05 的 MC-SE≈0.007)。
- **Power**:4 个 strict cells = GTC(2,8) balanced_3v3 × {ρ=.3,.7} × {N=500,1000},每 cell **R=1,000**,全候选同数据集配对。
- **裁决规则(必出冻结统计量)**:① worst-case size ≤0.10 者存活;② 存活者按 4 cells 的 **max-min power** 排序;③ 相对基线采纳需 ≥2/4 cells paired gain ≥+0.10 且 10,000 次确定性 paired bootstrap 95% CI 下界>0、无 cell CI 下界<−0.05;④ 否则最终统计量=基线+记录局限。Tie-break:更少调参组件(基线 0 < T_max/T_EC 1 < CF 2)。
- Composite-null 参数 bootstrap(重排名)= gold-standard 升级路径,仅当获胜者 pivotal worst-case size ∈ (0.10,0.12] 时在 pilot→production gate 触发。
- **与 exp4 的兼容**:采纳 exp4 §3 的双运行点惯例——primary = pseudo-true pivotal 点(如上);获胜者另报 grid-safe 5% 点(校准 cells 的最大 95 分位)供 oracle 同级比较。exp7 的 q 网格与输出 schema 保持与 `exp4_qprofile_raw.csv` 兼容(Q ⊃ exp4 网格的 {.60–.85} 部分,另加 .90),未来 exp4 frontier 跑批可直接复用统计量实现;契约注明 exp7 接替原 exp6 的"signal-side redesign"槽位(exp4 §7 stop rule 所指)。

### B3. 实现与 smoke

- `R/gtc_screening_lib.R` 仅增量:`gtc_T_EC()`、`gtc_T_lambda()`、`gtc_T_max()`、`gtc_cf_linear_prod()`、`gtc_cf_lr_prod()`(复用 `folded_pair_counts()`/`gtc_pairwise()`)。
- `run_exp7_make_templates.R`(模板 MC + count_p1 对账);`run_exp7_final_statistic.R`(CLI `smoke|calibrate|size|power|full`,镜像 run_exp3 结构,输出 `results/exp7_{null_reference,size_pivotal,power,paired_gain,timing}.csv`);`tests/test_exp7_stats.R`(T_EC 手算微例、可交换样本近零、orientation 符号、CF≡run_crossfit_directional.R:193-208 一致性、T_max 单调性)。
- **每个 test 的纯计算时间记录(用户要求,两个 workstream 通用)**:runner 内对每次统计量求值单独 `system.time` 计时,**只计"给定一个数据集算出统计量"的时间**(不含数据模拟、不含校准/验证开销);产出每 (统计量, N) 的平均与中位秒/数据集——exp7 写入 `results/exp7_timing.csv` + `table_exp7_timing.tex`;ch3 对 exchTest(N_mult=999)与 exchEVTest(CFG/Pickands, N_mult=249)记录秒/对与秒/数据集(15 对),写入 v2 缓存的 timing 列 + `table_ch3_test_timing.tex`。smoke 即产出首版,pilot 定稿。
- **smoke(本次跑)**:单测 → 模板对账 → `smoke` 模式(R=25/假设,2 cells (2,8)×ρ∈{.3,.7}×N=500,M_cal=200,6 统计量,≈3–6 min)。验证:分数有限、校准自检 |size−α|≤3·binomial SE、timing。Pilot(人工 gate)预估 40–60 min(4 workers,6 候选)。
- Ledger:v4 task.md 新 "Experiment 7" 节 + THESIS_STATE.md Experiment Log 行。

## Workstream C — RESEARCH_OVERVIEW.md(仓库根,英文)

5 个方向(删除 simulation/estimation groundwork;literature 提到第 2 位)。**结论精简(≤3 行),但每方向核心数学表达式精确书写**:

1. **Family discrimination (ch3.4)** — 核心量:BIC=−2ℓ+p·logN;χ_ij(u), χ̄_ij(u);GNQ 统计量 NS_N=N∫{Ĉ(u)−Ĉ^⊤(u)}²dĈ。结论:BIC 分 Gaussian 干净、GTC 过拟合 t;CvM 基准 "0–1.2%" 系 N_mult=50 分辨率伪影,修复中。
2. **Literature program(tail asymmetry review)** — 三种不等价目标:坐标可交换 C=C^⊤(KY/GNQ)、径向对称 C=C^S(Kato α(u)=log{p_U/p_L})、尾 copula 不对称 Δ_Λ(b)=Λ(b,1/b)−Λ(1/b,b)(Koike)。结论:无单一文献方法覆盖全部三 gate;Method 3 是固定阈值 count 型矩检验,非经验尾 copula 检验。
3. **Structure recovery M1/M2/M3** — 核心量:ζ_q 不对称比、d*(i,j) 对称化 log-ratio 距离 + 层次聚类。结论:M2(consensus)ARI≈0.5–0.8 最佳;M3 中位 ARI≈0.15–0.24,负结果成立。
4. **Screening repositioning + statistic design** — 本方向按用户要求分点写探索过程(其余方向仍 ≤3 行):
   - **两个构件是什么、现在的作用**:`C02` = **对级原语**——ρ-感知计数区域(正 ρ 用 folded、负 ρ 用 NWSE 三角,即 V07)上的方差调整 log-ratio z 分数 Z_ij = log((A_ij+½)/(B_ij+½))/ŝ_ij,ŝ_ij = {1/(A+½)+1/(B+½)}^{1/2}(即 V04);它同时是 Method-3 聚类的距离原料。`T_chi2` = **数据集级标量化** T_chi2 = Σ_{i<j} Z_ij²,配 pivotal 95% 阈值出二元判定。当前作用:冻结的可部署基线,exp7 全部候选与之配对比较。
   - **Scalarization 探索(exp1–3, 5 试过的聚合)**:T_sum_C01(size 0.453,废)、T_sum_C02(0.141,废)、T_chi2_C02(0.076,唯一 size 合格)、T_zsum bootstrap 学生化(无决定性增益,~200× 成本)、exp3 shootout:T_top1/4/8/16(输,信号非极稀疏)、T_rowsum(唯一 AUC 微升 +0.013 但 power 仍短)、T_wchi2(微负)、T_mahal(明显更差)。
   - **为何冻结 (C02, T_chi2)**:它是唯一 size 合格的聚合,且没有任何聚合变体带来实质增益 ⇒ **聚合层面被排除为瓶颈**,短板判定为信号侧(计数表示)——这正是转向 oracle ceiling 程序的依据。power 短缺量化:0.200/0.576/0.872(alt_reference ρ=.7,N=200/500/1000)。
5. **Oracle ceiling program** — 核心量:O1/O2-tau LR、O3(q) count pseudo-LR 及其 occupancy/directional 分解、T_MQ=−log min_q p_q、CF_LINEAR=Σθ_donor(A−M/2)。结论:信息饱和(power 1.000);损失在离散化+无向标量化;Multi-Q 无实质增益;CF_LINEAR 探索性 PASS(低 ρ +0.222/+0.295)。

每条头条数字标注文件出处;THESIS_STATE.md 加一行指针。

## 执行顺序

1. 写两份契约(预测先于任何运行)。
3. 实现 ch3 runner → 后台 smoke → 验证分辨率/timing/缓存。
4. 实现 exp7 lib 增量 + 单测 + 模板脚本 → 单测与模板对账。
5. 实现 exp7 runner → 后台 smoke → 验证校准自检与 timing。
6. 更新 generate_ch3_latex_assets.R 新表 + tex 接线(placeholder)。
7. 两侧 ledger 记录 smoke 结果与 pilot 预估,**停在人工 gate**。

## 验证

- 单测全过;两个 smoke 缓存/CSV schema 正确;实测 timing 在外推 2× 内。
- ch3 smoke:新 p 值可低于 0.001,BH 后拒绝在机制上可能。
- exp7 smoke:6 候选分数有限、校准自检过、CF 模板与 count_p1 对账一致;稀疏计数守卫对 q=.85/.90 @ N=500 给出明确判定。
- **每个 test 产出纯计算时间记录**(秒/数据集,按 N 分列,不含验证开销)——smoke 即有首版 `exp7_timing.csv` 与 ch3 timing 列。
- 所有新表率列带 MC-SE;两契约含预推效应预测与 kill 条件(对应 watchpoints)。

## 明确不在本次范围(人工 gate 后另行)

- ch3 pilot 重跑(exchTest ≈1–1.4h + exchEVTest 子集 ≈2h)与报告正文数字填充。
- exp7 pilot(≈40–60 min)与最终裁决、统计量冻结、论文措辞。
- **exp4 frontier 跑批**(69,000 数据集 + ES/VaR 后果轴)——论证链第 2 环"有用边界+后果地图",契约已存在、前置条件(oracle sentinel 审阅)已满足,待本次两个 smoke 通过后作为独立 gate 提请激活。
- "固定 q vs 网格"最终选择——由 T_max 的 pilot 证据表交导师讨论,不由本实验单方裁决。
