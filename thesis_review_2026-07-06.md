# Thesis Review — Grouped t-Copula（2026-07-06）

审阅材料：`Grouped_t_copula_writing/main.pdf`（2026-07-02 编译，86 页，含 LaTeX 源）、`scripts/chapter3/ch3_tail_diagnostics_report.pdf`（2026-07-02）、`scripts/chapter4/v4_GTCScreening/formal_test_goal.md`（+ feasibility_report.md、task.md、两份 experiment contract）、`THESIS_STATE.md`（2026-07-04）。

---

## 材料完成状态分类（影响后续所有优先级判断）

| 材料 | 状态 | 依据 |
| --- | --- | --- |
| main.pdf Ch1 Introduction | **已成稿（草稿级）** | 论证完整，但含 1 张占位图（`place-holder.png`，`fig:enter-label`）、路线图与实际章节不符、多处 NOTE 待补引用 |
| main.pdf Ch2 Theory | **半成稿** | 主线在，但有多个空小节（Gaussian/t 的 Simulation、t 的 Ellipticity/Symmetry/Kendall's tau/TDC 性质条目为空或断句）、§2.5 只有一行提纲、2 处书页截图代替证明、多个占位图 |
| main.pdf Ch3 Estimation | **半成稿** | §3.1–3.3 基本成稿；§3.2.5 作者自注"research note"；§3.4 作者自注"下周重写、拆分到 Ch2/3/4"；§3.4.2 结果在 Excel、正文无表 |
| main.pdf Ch4 Group selection | **半成稿** | 三个方法+例子成稿，但大量复制粘贴重复段落；§4.6 Evaluation 基本是空壳（占位图、一句话小节、内容与标题错位） |
| main.pdf Ch5 Simulation and Experiments | **空**（仅 chapter 标题，2 行） | 源文件确认 |
| main.pdf Ch6 Conclusion | **空**（仅标题 + 写作备注） | 源文件确认 |
| ch3_tail_diagnostics_report.pdf | **独立草稿，未整合进正文**；实验为 pilot（d=6, 20 reps），结论可用但设计与正文 d=9 不一致 | 报告自述 + 与 main.pdf 比对 |
| formal_test_goal.md（Ch4 Method 3 → screening） | **仅规范/计划，无正式结果**。G0（NWSE 单元测试）已 PASS（2026-07-06）；G1（size）、G2（power）、G3（报告）未完成；smoke test 结果只在 oracle threshold 下成立 | task.md gates + feasibility_report |
| THESIS_STATE.md claim-evidence matrix | **最新（2026-07-04），质量高**，是本次审阅 Task 3 的基准 | — |

**此处存疑，需要你确认**：Exp 1/2 目前"正在运行"的具体进度我无法从文件看出（results/ 目录有文件但无 Exp1/Exp2 的 summary 输出被 gate 记录）。以下所有涉及 screening test 的判断均按"G1/G2 未达成、结果不确定"处理。

---

# 任务零：Chapter 5 是否加入 Real Data Experiment —— 范围决策分析

## 0.1 需要新增的工作类型与工时估算

前提：目标是"完整初稿"，2 个月 ≈ 8.5–9 周 × 30h ≈ **255–270 小时总产能**。

| 工作类型 | 内容 | 乐观 | 保守 | 说明 |
| --- | --- | --- | --- | --- |
| 数据获取与清洗 | 选 d≈9 个金融序列（行业指数/个股），对齐、缺失处理、平稳性检查 | 8h | 20h | 若数据已到手且干净，取下限；数据源许可/质量问题是主要不确定性 |
| 边缘分布处理 | 决定 pseudo-obs 方案：纯 rank（快）vs GARCH 过滤残差再 rank（学术上更标准） | 4h | 18h | GARCH 路线单独 +10–14h（模型选择、诊断、写作） |
| 模型拟合与方法运行 | 跑 Gaussian/t/grouped-t 拟合、Method 1/2/3、screening test；管线已存在，大部分可复用 | 6h | 15h | 复用度高是本项目的优势；风险在拟合不收敛/维度问题 |
| 结果解读与讨论 | **难点**：真实数据无 ground truth S，ARI 不可用；评估范式要换成 AIC/BIC 对比 + expert grouping 对照 + VaR/ES backtest | 10h | 20h | 这是最容易失控的部分；"结果不好看"时的解释成本高 |
| 写作 | Ch5 新增一节 + Ch1/Ch6 相应改动 | 8h | 12h | — |
| **合计** | | **36h** | **85h** | 即 1.2–3 周产能 |

## 0.2 对 2 个月目标的风险评估

后文任务三估算的**必做工作量约 185–205h**（结构修正 + bug 修复 + 证据补全 + Exp1/2 + Ch5 模拟部分 + Ch6 + 打磨）。对照 255–270h 产能：

- **不做 real data**：剩余缓冲约 50–70h（≈2 周）。考虑到"每天产出不确定"+ 导师反馈回路，这个缓冲是合理的，不算奢侈。
- **做完整 real data（保守 85h）**：缓冲归零甚至为负。任何一个环节超时（最可能：Exp1/2 结果不理想需要返工、真实数据解读）都会直接击穿 deadline。
- **做轻量版（30–40h）**：单一数据集、纯 rank 边缘、expert grouping vs 数据驱动 grouping 的 AIC/BIC + VaR/ES 对比，不做 GARCH、不做滚动窗口。缓冲剩 ≈20–30h，紧但可行——**仅当校准周显示你的实际速度不低于计划**。

另外两个非工时的结构性风险：(1) 真实数据可能"什么都测不出来"（screening 不显著、分组不稳定），此时它对论文是减分项还是"honest negative result"取决于叙事，需要额外讨论成本；(2) Ch1 目前承诺的是 "test and evaluate the new method **on simulated data**"，而 Ch5 的文件名却叫 "Simulaiton and real life example"——论文对此本来就自相矛盾，无论做不做都要改一处（见任务二 bug 清单）。

## 0.3 决策时间点建议

**最晚决策点：第 3 周末（Day 18–21，约 7 月 25 日前后）**，理由：

1. Ch5 的实验设计必须在第 4 周初冻结（任务三时间线中 Ch5 写作占 W4–W5）。real data 会改变 Ch5 的章节结构、评估指标和 Ch6 的结论框架；过了这个点再加入，等于重写 Ch5 大纲。
2. real data 的风险是**日历时间型**而不是工时型（数据申请、清洗中发现的意外），必须留 ≥4 周日历余量才能吸收，从 W4 启动刚好。
3. 到第 3 周末你恰好拥有做决策所需的两个信息：校准周实测的个人速度，以及 Exp1（size calibration）的初步结果——如果 screening test 本身还没走通，就更没有理由把它推向真实数据。

**我的建议（可反驳）**：默认**不做**完整版；若第 3 周末进度领先计划 ≥15h 且下述信息全部确认，做轻量版。论文的核心贡献是模拟验证下的方法学（题目也是 "A Data-driven Approach to Group Construction"），real data 是加分项不是必需品——除非你的导师另有要求。

## 0.4 我还需要你补充的信息（不补充则无法给出更准的估计）

1. **数据是否已到手**？来源、许可、维度 d、样本长度 N（关键：screening test 在 N<1000 时不达标，日频 4 年 ≈1000 点，这直接决定 real data 能不能支撑 screening 叙事）。
2. **边缘处理方案是否已定**（rank-only vs GARCH 过滤）？这是 ±14h 的差异。
3. **导师立场**：real data 是硬性要求、明确加分项、还是无所谓？
4. **评估标准是否想清楚**：无 ground truth 时你打算用什么说服读者（AIC/BIC？expert grouping 对照？VaR/ES backtest？）
5. 是否有以前项目可复用的数据管道（`Script/` 里我没有看到现成的真实数据脚本，若有请指出）。

---

# 任务一：整体结构审稿

## 1.1 现状结构的主要问题（按严重程度排序）

**P1 — 路线图与内容错位（Ch1 ↔ Ch2/Ch3）。**
Ch1 §1.1 说 "Section 3 focuses on the details of the grouped-t copula"，但 grouped-t 的定义、构造、性质、AR 理论全部在 **Ch2 §2.4**；Ch3 实际是 Estimation。Ch3 的 label 还叫 `chapter: Gourped-t Copula`（拼写错 + 语义错），导致全文至少两处交叉引用指向错误章节（详见任务二）。读者按 Ch1 的地图找不到内容。

**P2 — "Gaussian vs t vs grouped-t 比较"内容三处分裂且互相重复。**
同一比较表（Kendall's tau / TDC / AR）出现在：Ch2 §2.5（空壳提纲）、Ch3 §3.4 Table 3.1、ch3_tail_diagnostics_report Table 1。§3.4 的作者自注已经给出了正确的拆分方案（理论→Ch2，估计/检验→Ch3，AR 诊断→Ch4），但尚未执行。这是当前最大的一块"已知未做"结构手术。

**P3 — Ch5/Ch6 为空，而实验结果全部挤在 Ch4 的 Example 里。**
Ch4 目前同时承担"方法定义"和"方法评估"（Example 1–4 都是完整实验），导致：(a) Ch4 长达 33 页而 Ch5 为 0 页；(b) 三方法的横向比较（§4.6.1）只有一句话，因为逐方法的纵向叙述已经把弹药用完；(c) THESIS_STATE 中多条 load-bearing claim 悬在 Ch4 的 example 里，没有一个"结果章"为它们背书。

**P4 — screening test（v4 重定位）在论文中完全没有落点。**
这是 Method 3 负结果之后整条研究线的实际走向（formal_test_goal.md 已冻结规范），但 main.pdf 里没有任何小节承接。ch3 报告第 3 节明确说它应放在 "after method 3 in the Chapter 4"。不解决这一点，Ch4 的 Critical Discussion 就是断头路，Ch5 也无从写起。

**P5 — Ch4 §4.6 Evaluation 是空壳且内容错位。**
§4.6.1 一句话；§4.6.2 两张占位图 + 使用了与全文不同的设计（ν=(2,2,5,5,10,10,30), d=7）；§4.6.3 标题是 "Sensitivity of B" 但正文讲的是 confusion table 和 VaR/ES；§4.6.4 只有一句含混的时间比较；§4.6.5 是笔记。评估内容应大部分迁往 Ch5。

**P6 — 重复内容。**
Fig "AR ζ vs ν" 同图在 Ch2 与 Ch4 各出现一次（且 label 重名，见 bug 清单）；NVM 表示在 Ch2 §2.3.4 与被注释掉的旧文重复；Ch4 内部约 8 处段落逐字重复（复制粘贴残留）。

**P7 — 前置材料缺失。**
Preface/Summary 被注释掉；\listoffigures 关闭；附录以 ".0.1 Chi-squared distribution" 形式出现在 TOC（appendix 文件缺 \chapter 层级，编号损坏）。

## 1.2 建议的目标结构（章节树 + 每节论证作用）

不动大骨架（6 章框架是对的），核心手术是：**§3.4 拆分、Ch4 卸载实验到 Ch5、给 screening 一个家**。

```
Ch1 Introduction
 ├ 1.1 动机：尾部风险与 copula 模型风险            [建立"选错 copula 代价可量化"]
 ├ 1.2 gap：grouped-t 的分组构造是未解问题          [从文献四类方法引出数据驱动路线]
 ├ 1.3 贡献（明确编号 C1–C4，见下）                [给读者验收清单]
 └ 1.4 路线图（与实际章节一致）                    [修复 P1]

Ch2 Theory: From Gaussian to Grouped-t Copulas
 ├ 2.1–2.3 copula 基础、依赖度量、Gaussian/t        [现状保留，补空洞]
 ├ 2.4 Grouped-t：定义、构造、性质、AR ζ_q 理论      [现状保留；AR 的 MC 特征化是 C1 的证据]
 └ 2.5 三 copula 理论比较（表：tau/TDC/ζ_q）         [吸收 ch3 报告 §1；本章结论句：
      "grouped-t 在理论上可经尾部不对称性识别" → 引出 Ch3 的统计问题]

Ch3 Estimation and Finite-sample Statistics
 ├ 3.1 已知 S 时的参数估计（4 种 MLE 策略）          [方法工具箱]
 ├ 3.2 模拟研究（init、group-wise vs 2-step、N 阈值、ν∈[2,15]）
 │                                                [确立"估计噪声地板"，是 Ch4 Method 1 失败的伏笔]
 ├ 3.3 Bootstrap 改进 ν̂                            [Method 1/2 的第二个前置]
 └ 3.4 有限样本下的模型区分（重写，吸收 ch3 报告 §2）
      ├ 3.4.1 Gaussian vs t：BIC/LRT 可行（含边界问题 caveat）
      ├ 3.4.2 t vs grouped-t：似然类准则失效（报告 Fig1–3、Tab4–5）
      ├ 3.4.3 尾部信号与 Gaussian 残差筛（报告 §2.3–2.4）
      └ 3.4.4 CvM 交换性检验不灵敏（报告 §2.5）+ 运行时间表
      [本章结论句："通用工具到 t 为止；分组结构需要结构感知的方法" → Ch4 的 WHY]

Ch4 Group Construction Methods
 ├ 4.1 问题形式化（K, S, ν 三层）+ 聚类工具箱        [现状保留，去重]
 ├ 4.2 评估指标（ARI, MAE）                        [现状保留]
 ├ 4.3 Method 1（ν̂ 聚类，baseline [Bri+18]）        [方法 + 单一示例（可保留 N=200 例）]
 ├ 4.4 Method 2（consensus matrix）                 [同上]
 ├ 4.5 Method 3（AR 距离）                          [方法 + 单一示例 + Critical Discussion]
 ├ 4.6 三方法对照小结（定性 + 指针到 Ch5）           [从现 §4.6 收缩成 2–3 页]
 └ 4.7 从结构恢复到筛查检验（NEW）                   [落点 P4：formal_test_goal 的 H0/H1、
      统计量、校准方案；叙事="负结果的精确刻画（ν 衰减）→ 重定位"]

Ch5 Simulation Studies and Experiments
 ├ 5.1 实验总设计（设计矩阵：Σ 场景 × ν 场景 × N）    [统一此前散落的 setting]
 ├ 5.2 结构恢复：Method 1/2/3 跨设计横向比较          [吸收 Ch4 Example 的重复实验部分 +
      §4.6 该有的 B 敏感性/时间复杂度；M2 的 ARI 数值表在这里首次完整给出]
 ├ 5.3 筛查检验：size（Exp1）与 power（Exp2）+ CvM head-to-head
 │                                                [依赖 G1/G2 结果；scope caveat 表]
 ├ 5.4 [可选] 真实数据示例                          [任务零的决策落点]
 └ 5.5 稳健性与失败模式（Σ 依赖、高 ν 衰减、runtime） [诚实边界]

Ch6 Conclusion and Discussion
 ├ 6.1 按 C1–C4 逐条对账（每条贡献 → 指向证据）      [与 THESIS_STATE matrix 同构]
 ├ 6.2 限制（单一 (ν,Σ) 设计、oracle threshold、ν≥8 无信号）
 └ 6.3 展望（Bayesian model choice [LS12] 对照、df_profile_bic hybrid、真实数据）
```

建议的贡献编号（供 Ch1/Ch6 使用）：**C1** AR ζ_q 的系统性有限样本特征化（q、N、ρ、ν 的作用）；**C2** 已知结构下估计策略的实用指南（2-step vs group-wise、bootstrap、ν∈[2,15]）；**C3** 两个原创分组构造方法（M2 最优、M3 负结果的精确刻画）；**C4** 廉价 screening test（若 Exp1/2 达标）。

## 1.3 为什么这样调整比现状好

1. **每章只回答一个问题**：Ch2"是什么/理论上可识别吗"、Ch3"给定结构能估多准 + 通用工具够不够"、Ch4"怎么构造结构"、Ch5"效果如何"。现状里 Ch3 §3.4 和 Ch4 Example 各自混合了两个问题。
2. **负结果获得叙事价值**：现状中 Method 3 的失败停在 "further exploration" 列表；新 §4.7 把它变成"发现 → 精确刻画（ν 衰减）→ 重定位"的完整论证链，这正是 formal_test_goal 已经写好的内容，几乎零新研究成本。
3. **Ch5 有了不依赖新实验的原料**：5.1–5.2 的大部分内容是搬运+重组 Ch4 现有 Example 与 ch3 报告，先能把章立起来；5.3 等 Exp1/2。
4. **对账机制**：Ch6 按贡献编号对账，与 THESIS_STATE 的 matrix 一一对应，防止 claim 超出证据（你自己定的 writing rule）。

**不建议做的**：把 Ch4 的 Example 全部搬空到 Ch5。逐方法保留一个 walk-through 例子对读者理解算法是必要的；只搬"重复 20 样本的评估型实验"与"跨方法比较"。

---

# 任务二：Bug 清单 + 逻辑主线 + 故事线

## 2A. Bug 清单（只列问题，不给改法）

标注：**[数学] [逻辑] [事实] [语言] [LaTeX]**；⚠ = 高优先级（影响正确性或会被答辩委员会抓住）。定位用源文件行号（`mainmatter/*.tex`），比 PDF 页码稳定。

### Chapter 1（introduction.tex）

| 位置 | 类别 | 描述 | 为什么是问题 |
| --- | --- | --- | --- |
| L97 | [LaTeX] | 四联图 figure 无 `\caption`，`\label{fig: explanation of copulas}` 挂在 figure 环境尾部 | 无 caption 时 label 绑定错误计数器，正文 `Figure~\ref{...}` 编号错乱 |
| L108–113 ⚠ | [LaTeX] | 占位图 `place-holder.png`，label 是默认的 `fig:enter-label`，caption "Example is vine copula and grouped aggregation" | 成稿中不可出现；且该图承担"vine vs grouped"论证却不存在 |
| L115 / Ch2 L544 | [事实] | 正文称 grouped-t 多自由度推广"introduced in 2009"，引用键为 luo**2010**t | 年份与引文不一致（LS10 正式发表 2010；若指 preprint 需注明） |
| L119–128 | [逻辑] | "Predetermined by assuming each variable is a unique group" 被归入 *predetermined* 类，但它就是 multiple-dof t copula（后文 Ch2 L561 又称其为 grouped-t 的特例） | 分类学自相矛盾：同一对象在 Ch1 是"分组方法之一"，在 Ch2 是"模型特例"；两个 itemize 也应是一个列表 |
| L132 | [语言/事实] | "wrongly choosing a two-dimensional t or Gaussian copula … by 15.2% for Gaussian margins and by 28.2% for t margins" | 错配对象（copula）与百分比条件（margins）的对应关系表述不清；需对照 LS10 确认 15.2/28.2 分别对应什么 misspecification |
| L152–155 ⚠ | [逻辑] | 路线图："Section 3 focuses on the details of the grouped-t copula"，并全用 "Section" 指代 chapter | 与实际结构不符（grouped-t 细节在 Ch2 §2.4，Ch3 是 Estimation）；见任务一 P1 |
| L147–150 vs 文件名 | [逻辑] | 目标声明 "test … on **simulated data**"，而 Ch5 文件名/label 为 "Simulaiton and real life example" | 论文对是否含真实数据自相矛盾；任务零决策后必须统一（顺带：文件名 "Simulaiton" 拼写错误） |

### Chapter 2（chapter2-Theory.tex）

| 位置 | 类别 | 描述 | 为什么是问题 |
| --- | --- | --- | --- |
| L10–16 | [数学] | copula 定义性质 3 写作 $C(1,…,u_i,…,1)\sim\mathcal U[0,1]$；性质 1 用 $\forall i\in(1,d)$ | 分布函数取值不能"服从均匀分布"，应为 $=u_i$；索引集写成开区间。这是全文第一个定义，出错格外扎眼 |
| L29 | [数学] | "d increasing marginal distributions" 保证 copula 唯一 | 唯一性需要**连续**边缘，不是"增" |
| L50 | [语言] | 段落以 "There are" 戛然而止 | 未完成句直接留在正文 |
| L57 | [语言/数学] | "with finite variations" | 应为 finite variances |
| L89 | [事实] ⚠ | "If $\rho_\tau$ nears 1 or −1, we could expect the **linear** relationship between x and y are very strong" | 错误：Kendall's tau 高只意味着共单调，不意味线性；与两行后 comonotonic 论述自相矛盾 |
| L96–100 | [数学] ⚠ | Spearman's rho 公式：用同一对独立副本 $(\tilde X_1,\tilde X_2)$ 定义 $\rho_S=3(P(\cdot>0)-P(\cdot<0))$ | 按此写法它等于 $3\rho_\tau$。正确定义需要第二个变量来自**另一个独立**副本（$X_1-\tilde X_1$ 与 $X_2 - \hat X_2$，$\hat X_2\perp\tilde X_1$）。需核对 MFE15 |
| L145–186 | [数学/语言] | 球形/椭圆定义群：正交阵记号 U 与 copula 的 U 冲突；"$S\in\mathbb R^{d*k}$" 应为 A；"Matrix A controls the correlation structure sphere" 病句 | 记号冲突与错字使核心定义不可靠 |
| L185 ⚠ | [数学] | "If $\Sigma$ is positive semi-definite, that is $\vert\Sigma\vert\geq0$" | 行列式非负 ≠ 半正定（反例：diag(−1,−1)）。同样的错误在 L640 再次出现 |
| L209–213 ⚠ | [事实/规范] | Kendall's tau 与椭圆分布的命题+证明用**书页截图**插入（figure，无 caption）；L855 同样用 LS10 表格截图 | 版权 + 学术规范问题；且截图内容无法被交叉引用 |
| L275 ⚠ | [数学] | Gaussian 特征生成元 "$\psi(t)=e^{-1/2}$" | 应为 $\psi(t)=e^{-t/2}$；作者 NOTE 已自我怀疑但未改 |
| L293–304 | [逻辑] | Kendall tau 定理证明：$\mathbf Y\sim N_2(0,2P)$ 与下一句 $\mathbf Y\sim E_2(\mathbf 0,P,\tilde\psi)$ 尺度不一致；最后一步直接引用未陈述的 orthant probability 公式 | 证明跳步（作者 NOTE 承认）；对硕士论文，这条链需要写全或引用编号命题 |
| L305–321 | [LaTeX] | 两张 `place-holder.png`，caption "How does it changes with rho?" | 占位图 + 病句 caption |
| L366–395 | [数学] | t 密度与 t copula 密度中维度符号 p/d 混用（$(\nu\pi)^{p/2}$、$-(\nu+p)/2$ 但维度是 d）；L369 公式后逗号悬挂 | 记号不一致贯穿两页，易被认定抄写自不同来源未消化 |
| L374 ⚠ | [数学] | "Cov(X) = ν/(ν−2)Σ when ν>2; when 1<ν≤2, Cov=∞. **When 1<ν, the covariance matrix does not exist**" | 最后一句与前两句直接矛盾（应为 ν≤2 或 ν≤1 视表述）；被注释掉的旧文 L997 还有第三个版本 "when ν≥3"。三个版本互相矛盾 |
| L397 ⚠ | [数学] | "If $\mu\to\infty$, $C^t_{\nu,\Sigma}\overset d= C^{Ga}_\Sigma$" | 应为 $\nu\to\infty$（L1029 旧文同错）。这是 t→Gaussian 极限，是论文反复使用的事实，符号错了不可接受 |
| L400–406 | [语言] | "more concentrated in the middle, and the outer space"；"higher maximum number in the tails"；"property session" | 影响理解的病句群 |
| L439–441 | [LaTeX] | caption 引用未定义的 `fig: bivariate t copula contour`；`\label{fig: t definition}` 放在 `\end{figure}` 之后 | 引用错位：正文 `plot\ref{fig: t definition}` 指向错误对象 |
| L443–461 ⚠ | [完成度] | t copula Properties：Ellipticity 一句未完成（"T distribution is elliptical since it"），Symmetry/Kendall's tau/TDC 条目为空 | 半成品直接暴露在正文 |
| L464–496 | [数学] | 条件分布推导：中间一步 $f(q\mid X_1)\propto q^{(\nu+1)/2}\exp\{\cdot\}$ 幂次与下一行 $((\nu+x_1^2)q)^{(\nu+1)/2-1}$ 不一致（差 $q^{-1}$） | 推导内部不自洽（结论 $\chi^2_{\nu+1}$ 是对的，但过程会被逐行检查） |
| L494 ⚠ | [数学] | t copula TDC 最终式 $\lambda=2t_{\nu+1}\big(+\sqrt{(\nu+1)(1-\rho)/(1+\rho)}\big)$ 缺负号 | 与标准结果、与 Ch3 Table 3.1（有负号）、与 ch3 报告 Table 1 均矛盾；按此式 λ>1 |
| L349, L508 | [完成度] | Gaussian 与 t 的 Simulation 小节均为空 | TOC 中有条目，正文为空 |
| L516–533 | [逻辑/完成度] | §2.3.4 NVM：重复 t 构造后引入分块 $\Sigma$ 便中断；作者注 "add to next chapter in the beginning" | 悬空小节，且与 §2.4 的 NVM 论述重复 |
| L548–560 | [数学] | grouped-t 构造：$W_k=G_{\nu_k}^{-1}(U)$ 而 "$G_{\nu_k}\sim IG(\cdot)$"（分布函数不能 ∼ 分布）；W 向量末元素写作 $W_d$ 应为 $W_m$；copula 定义式混用 $x_1$ 与 $X_{n_1}$ | 论文核心对象的定义式存在记号滥用，后续 ν 向量的"逐变量 vs 逐组"歧义由此而生 |
| L573 ⚠⚠ | [数学] | "$\text{Cov}(X_i,X_j)=E(\mathbf W)\Sigma=\frac{\nu}{\nu-2}\Sigma$" 用于 **grouped-t** | 错误：跨组时 $W_i\neq W_j$，$\text{Cov}(X_i,X_j)=E(\sqrt{W_iW_j})\Sigma_{ij}$，一般**不等于** $\frac{\nu}{\nu-2}\Sigma_{ij}$（而且式中 ν 是哪个组的都没说明）。这是从 t 分布复制粘贴导致的实质性数学错误 |
| L585–599 ⚠ | [数学] | grouped-t 分布函数/密度：$y_i(u_i,s)=t_{\nu_i}^{-1}(u_i)/w_i(s)$，$w_i(s)=G_{\nu_i}^{-1}(s)$，密度分母 $\prod f_{t_{\nu_i}}(u_i)$ | 两处需对照 LS10 核实：(a) 构造是 $X_i=\sqrt{W_i}Z_i$，故应除以 $\sqrt{w_i(s)}$——平方根疑似丢失（连带 $\prod[w_i(s)]^{-1}$ 疑似应为 $^{-1/2}$）；(b) 边缘密度的自变量应为 $t_{\nu_i}^{-1}(u_i)$ 而非 $u_i$。同样的自变量错误传染到 Ch3 的对数似然展开式 |
| L601 | [LaTeX/逻辑] | "(2.14) becomes the same as standard t copula with dof ν (**2.15**)"，但 2.15 是 grouped-t 密度式自身 | 引用指错方程，句子失义 |
| L605–611 | [数学] | 群边缘分布推导：积分变量写成 $du_1\dots du_d$（应只积 $\overline{\mathbf U}$）；边缘化冒出"常数 C"；"$\Sigma^*$ is not the **major component**" | 应为 principal submatrix；密度边缘化不产生任意常数；索引 $[U_j,\dots,U_{j+n_i}]$ 长度差 1 |
| L633, L640 | [数学] | "$\sqrt{\mathbf W^1}\cdot\mathcal N(0,\cdot)=\mathcal N(0,\mathbf W^1\Sigma_{11})$ is again multivariate-t"；"$\mathbf X^i\sim t_{d}(\cdot)$" | 尺度混合的正态不能写成等号右边仍是 N；下标应为 $n_i$ 不是 d；PSD 论证再次使用 $\vert\Sigma\vert\geq0$ |
| L646 ⚠ | [LaTeX] | 正文引用 `fig:t-copula_density` 的子图 (b)(d)，但该 figure 整体在 `\begin{comment}` 块内（L1083–1155） | 编译后为 "Figure ??"——请在 PDF 中确认；这可能就是 THESIS_STATE 记录的 broken ref 之一 |
| L813 / L826–841 | [数学] | $P_A$ 用 $q\leq0.5$ 定义，$\zeta_q$ 用 $q\geq0.5$ 定义，靠径向对称隐式换元但从未说明；NW/SE 比率写作 $P(C)/P(D)$ 而区域 C、D **从未定义**（图中只标了 A、B） | 关键诊断量的定义链条有洞；读者无法从文中复原 $\zeta^{NW}$ |
| L848–850 | [数学] | $\eta_{q'}^{SW,\rho}=\eta_q^{-\rho}$：上标 SW 应为 SE，两侧下标 q′/q 不一致 | 对称关系式抄错 |
| L861 | [语言] | "achieved when $C^{\rho=0.7}_{\nu_1=2,\nu_2=6}$ ($\rho\in(0.5,0.7,0.9)$), $\zeta_{0.99}=1.536$" | 括号内条件与主句冲突（ρ 到底固定还是遍历），读者无法判断实验设置 |
| L889 | [语言/规范] | "I think this is because less points falls into…"；L932 "let along"；L867 "quatile" | 第一人称口语 + 拼写错误集中在此节 |
| L935–938 | [完成度] | §2.5 正文只有 "Heatmap, inverse mdf plot ..." | 空壳小节（任务一 P2 的落点） |

### Chapter 3（chapter3-Estimation1.tex）

| 位置 | 类别 | 描述 | 为什么是问题 |
| --- | --- | --- | --- |
| L2 ⚠ | [LaTeX] | `\label{chapter: Gourped-t Copula}` 拼写错误且语义与章名（Estimation and statistics）不符 | Ch4 L1251 用 `\ref{chapter: Grouped-t copula}` 引用它——字符串不匹配 → PDF 中 "Chapter ??"（THESIS_STATE 已记录）；而且即便匹配，语义上想引的其实是 Ch2 §2.4 |
| L103–110 ⚠ | [数学] | "logistic likelihood"（应为 log-likelihood）；展开式第二行以 $u_i^{(j)}$ 直接代入 t 边缘密度（应为 $t_{\nu_i}^{-1}(u_i^{(j)})$，继承 Ch2 密度式的错误）；末项 $\ln[\Gamma(\frac12\nu_i)/\Gamma(\frac12)(\nu_i+1)]$ 疑似 $\Gamma(\frac{\nu_i+1}2)$ 被打散 | 论文的核心似然函数写错，后续所有 MLE 叙述都挂在这上面 |
| L119–162 | [逻辑] ⚠ | MLE 相合/渐近正态定理按 iid 参数模型陈述，随后直接用于 **pseudo-observations** | rank 变换后的伪观测不独立、边缘被估计，标准 MLE 渐近论不直接适用（Genest et al. 1995 的半参数修正）；至少需一句 caveat，否则"可构造置信区间"的推论过强 |
| L165 | [语言] | "Despite the computation is resource consuming, the estimated $\hat\Sigma$ can violate PSD" | 两个不相干的缺点被一个转折连词硬接，因果混乱 |
| L181 ⚠ | [事实] | "The variance of $\hat\rho$ **increases** as the sample size increases" | 方向反了（应为 decreases）；这是对 LS10 模拟结论的转述错误 |
| L183 | [LaTeX/逻辑] | "As discussed in Section~\ref{bivariate asymmetry}, the approximation becomes less reliable…" | 指向的是 AR 小节，而 Kendall-tau 近似可靠性的讨论在 §2.4.2 Kendall's tau 部分；引用错节 |
| L217 vs L219 | [逻辑] | 同一小节内：group-wise MLE "requires N ≥ 500 to ensure convergence" vs "under 200 … unstable or simply don't converge" | 两个阈值无法同时为准；后文 §3.2.3 又给出 500/1000/1500 三个阈值，需统一口径 |
| L240–249 ⚠ | [数学] | Algorithm 1（2-stage MLE）step 4：目标函数写作 $\sum\log c^{gt}_{\hat\nu_0,\hat\Sigma}(U_i)$ | 下标用固定的 $\hat\nu_0$——按此式目标函数不依赖优化变量 ν，argmax 无意义；"conjunction matrix"、"positive-definitive" 用词错误 |
| L255 | [事实] | "dgnvmix() … proved to be faster and more accurate than **integral()**" | R 中无 `integral()`（应为 `integrate()`），且"proved"过强 |
| L327 | [逻辑] | "PRB does not become 0 as the sample size increases … are inevitable" | 与 L119 陈述的 MLE 相合性定理表面矛盾；需要解释是有限迭代/边界截断/伪观测哪一个来源，否则读者认为二者必有一错 |
| L349 | [语言/逻辑] | "**Joint-MLE** has overall smaller MSE than group-wise MLE" 但该图比较的是 group-wise vs **2-step** | 术语滑动（2-step 的第二步=joint，但正文四策略里 Joint 另有所指），全章需统一 |
| L392 vs L219 | [逻辑] | "dof4=15 时 group-wise 更优" vs 前文引文献"group-wise 总体 MSE 更大" | 不算矛盾但需要一句 reconciliation（大 ν 是例外情形），现在是裸放 |
| L430–436 | [逻辑] | "N=500 is a useful lower bound for ν≤10" / "threshold around N=500 for joint-MLE and N=1000 for group-wise" / "N should be at least 1000 or 1500" | 三个 N 阈值在两段内并存，最终建议列表（L491–497）又是另一组；读者无法提取单一可执行规则 |
| L445 | [事实] | "In the package nvmix, all estimated dofs above 30 are recorded as 30" | 需核对 nvmix 文档/源码（是默认上界还是你设置的 bound）；若是自设应写明 |
| L657 ⚠ | [逻辑/证据] | "B=200 is sufficient for **N=200** stable estimation in this setting (B=100 sufficient for N=500)" | Experiment 2 只在 N=500 下做了 B 演化；N=200 的 B 充分性没有任何已展示的实验支持（THESIS_STATE 里该 claim 同样引用了这条）。要么补实验要么降级表述 |
| L673 | [完成度] | §3.4 开头作者自注 "to be revised next week…"（蓝字）+ L698 行尾孤立字符 "ø" | 成稿不可保留；ø 是排版事故 |
| L704–716 ⚠ | [逻辑] | Table 3.1 caption 声称每格含"解析式、R 计算方式、一个实现值"三项，但每格只有一项 | caption 描述与表格内容不符（ch3 报告 Table 1 原样继承了这个 caption bug） |
| L734–743 | [逻辑] ⚠ | LRT "null: sample is Gaussian vs alternative: t" 直接用标准 p 值 | Gaussian 是 t 的 ν→∞ 边界情形，LRT 正则条件不满足（ch3 报告 §2.2 已正确写出这个 caveat，主文没有）；结论"95% confidence"过强 |
| L759 ⚠⚠ | [完成度] | "The numerical results are in Excel document, please check. I still haven't find a good way to present it." | 正文中的占位自白；§3.4.2 的全部结论（4 条）目前无表无图支撑 |
| L763 | [逻辑/语言] | "Failed to reject any fitting since $\nu_1\leq8$"（前句却说 ν1=1,3,5 能拒绝） | "since ν1≤8" 应为 "when ν1≥8" 之类；现句自相矛盾 |
| L764 | [逻辑] | "The exchangeability test does not work here." 无任何解释 | 缺 WHY；ch3 报告 §2.5 有机制解释（全域统计量 vs 尾部信号），应移植（另见报告部分：其校准分辨率问题） |

### Chapter 4（chapter4-group-selection.tex）

| 位置 | 类别 | 描述 | 为什么是问题 |
| --- | --- | --- | --- |
| 全章 ⚠ | [LaTeX] | 逐字重复段落 ≥8 处：L653–655、L868–871、L887–896（表格行重复）、L999–1015（consensus 定义连公式重复两遍）、L1123–1126、L1203–1214、L1259–1262、L1546–1563（实验设置重复三遍） | 复制粘贴残留；Table `tab:method1_kstar` 里 min.AIC/min.BIC 行出现两次，读者会以为是不同结果 |
| L8, L14–17 | [数学] | ν 向量组数记号 K（Ch4）vs m（Ch2/Ch3）；"mapping $f: S -> G$"；"$G=\mathbf 1$" | 全文组数符号不统一；映射记号不合法 |
| L39, L242 ⚠ | [事实] | "common unsupervised clustering method like k-means, **KNN**"；"$O(nd+kn)$ for **kNN** with specific number of group k" | KNN 是监督方法，这里两处都应为 k-means；时间复杂度那句同时把聚类对象搞混（聚的是 d=9 个变量，不是 N 个样本，故 $O(N^2)$ 的说法对象错误） |
| L34 vs L45 | [语言] | 两段几乎相同的本章路线图 | 重复 |
| L73, L309 | [规范] | 图 caption："Generated by Nano banana."、"Generated by Gemini Nano Banana." | AI 生成插图需确认 TU Delft 政策与致谢方式；caption 里的产品名口语化 |
| L91, L107, L151 | [LaTeX] | 小节标题用 `\textcolor{white}{...}` 隐藏 | TOC/PDF 中出现空白标题条目（TOC 里已可见） |
| L291 | [数学] | "$\frac1N WCSS^K = I_{BH}^K$ when clusters have same size" | 被聚类对象是 d 个变量，等式里的 N 指什么未定义；按定义均分时应除以簇数相关量，请重推 |
| L346 | [LaTeX] | "(see Figure~1.7)" 硬编码图号 | 章号变动后必错；现在就已指向不存在的图 |
| L350 | [证据] | "silhouette score, pure likelihood, ICL … neither of them gives good result" | 三个方法、无实验、无引用地被排除；"neither"用于三者也错 |
| L513 ⚠ | [事实] | "Method 2 and 3 are **originals**" | consensus clustering 是成熟技术（Monti et al. 2003）；原创性应限定为"将 consensus 思想用于 grouped-t 的 ν 结构恢复"，否则答辩风险 |
| L537 ⚠ | [LaTeX] | `\ref{chapter:estimation}` —— 该 label 不存在（Ch3 label 是 `chapter: Gourped-t Copula`） | PDF 中 "?? "；与 L1251 是同族问题 |
| L566 | [数学] | Algorithm 1 Step 3 用 $D^*$ 表示 ν̂ 的相异度矩阵；Method 3 又用 $d^*$/$D^*$ 表示对称化 AR 距离 | 同一符号两义 |
| L617 vs L637 | [逻辑] | Example 1 结论把 [3.5,7.5] 收缩带归因于 "log-likelihood becomes increasingly flat for ν ≥ 15" | 收缩带覆盖的是 ν∈{5,8,15}，flat 区间的表述（≥15）与所解释的现象（≥5 就混了）不匹配 |
| L875–899 ⚠ | [逻辑] | Table 4.1：本样本中 KneePoint.sumWCSS 的 ARI=0.625 **高于** min.AIC 的 0.288，而正文全节论证 min.AIC 更好 | 不是矛盾（结论基于 20 样本分布），但单样本反例摆在结论前面却无一句话处理，审稿人必问 |
| L907 | [逻辑] | "AIC and BIC are the same trend so here we only test AIC" | 与 Method 3 结论"AIC 失效、建议 BIC"（L1622）冲突：如果早期承认二者同趋势而丢弃 BIC，后文推荐 BIC 就失去实验基础。BIC 在 Method 1/2/3 下都没被真正测过 |
| L1017–1027 | [逻辑/WHY] | consensus 相似度 → 距离的转换用"行剖面欧氏距离"，而非标准的 $1-f_{ij}$ | 设计选择无理由、无对照（标准做法一行就能比较）；见故事线 WHY 清单 |
| Algorithm 2 L1084 | [逻辑] | Step 5 "Cut $\mathcal T$ at $K^*$"，但 Method 2 流程中没有单一树 $\mathcal T$（每个 k 单独二次聚类得 $S^{(k)}$） | 从 Algorithm 1 复制后未改；算法按字面不可执行 |
| L1067 | [规范] | 算法注释中残留中文 TODO "% 在 Step 2 后和 Step 5 前补充" | 提交前须清理（不影响编译但影响仓库/源码审查） |
| L1191–1194 ⚠ | [证据] | "the ARI distribution improves relative to Method 1" —— Method 2 的 ARI **数值**（中位数/区间）从未在正文出现；"≈0.5–0.8"只在 §4.5 讨论里顺带提到 | 论文最强的方法没有可引用的数字结论；THESIS_STATE 相应行的证据也停在"图" |
| L1289–1298 ⚠ | [数学] | $d_{ij}=\vert\zeta_{ij}-1\vert$ 的局限条目 4 说"不满足三角不等式"，举的例子却是 ν-单调性（$d_{ij}<d_{ik}$）| 三角不等式与序保持是两回事；条目 3 "不对称"也未解释为何（$\zeta_{ji}=1/\zeta_{ij}$） |
| L1441–1471 ⚠⚠ | [数学] | 对称化 $d^*_{ij}=\frac12(\vert\ln\hat\zeta_{ij}\vert+\vert\ln\hat\zeta_{ji}\vert)$：按定义 $\hat\zeta_{ji}=(B_{ij}+a)/(A_{ij}+a)=1/\hat\zeta_{ij}$（把 i、j 互换恰好交换 A、B 计数），于是 $\vert\ln\hat\zeta_{ji}\vert\equiv\vert\ln\hat\zeta_{ij}\vert$，**对称化恒等于原量，是空操作** | 若成立：panel (a) 声称的"方向不对称"只能是 MC 噪声或你的 ζ̂ 实现与文中定义不一致（例如 A/B 区域没有按 i↔j 严格互换）。请对照代码与理论格点核查——这是 Method 3 叙述链上的一个实质数学问题 |
| L1480 | [数学] | "For any 3 values i,j,z in [2,15], $d_{ij}+d_{jz}\geq d_{iz}$ **doesn't hold**" | 全称否定过强（应为 may fail / 存在反例）；紧接的"Ward 危险、用 complete/average"结论对，但论据表述错 |
| L1541 vs L1553 ⚠ | [逻辑] | 小节标题 "Example4: … when **N=200**, B=200"，正文设置为 **N=1500** | 标题与内容直接矛盾 |
| L1570 vs L1538 | [逻辑] | Example 4 首段说第一次聚类用 average linkage，算法说明处说 "complete or average" ，THESIS_STATE 记录 "complete/average" | 最终用了哪个？结果对 linkage 敏感（你自己的 §4.5 improvement 列表里就有"换 linkage"），必须落实 |
| L1509 vs L1617 vs L1645 ⚠⚠ | [逻辑] | 候选范围 $k\in\{2,…,7\}$（setup），正文说 "min.AIC has chosen **K\*=8** for 3 times"，图 caption 说 "For k=1,…,7. The K* chosen by min.AIC is **7**" | 三处互相矛盾（8 根本不在候选集里）；THESIS_STATE 记录的也是 K\*=8。到底候选集是什么、选中值是什么，直接影响"AIC 退化"这个关键论点的表述 |
| L1619 ⚠ | [数学] | "the increase of group number significantly improve likelihood, while only **d+1** parameters increased" | K 增加 1 只增加 **1** 个自由度参数（p(k)=k+d(d−1)/2，你自己在 §4.1.2 写的）；d+1 无从谈起 |
| L1652 | [语言] | "in the 20 **Bootstrapped** samples … For only 1 time that the recovery is 100% right" | 是 20 个独立样本不是 bootstrap 样本；语法错误 |
| L1702–1709 | [逻辑] | 标题 "Near-zero co-clustering for intermediate-ν pairs"，正文数字是 0.20–0.60 | "near-zero" 与数据不符；且组内 (0.2–0.6) 与跨组 (0.2–0.45) 区间重叠才是要点，标题误导 |
| §4.6 全节 ⚠ | [完成度] | 4.6.1 一句话；4.6.2 两张占位图 + 用 d=7 的另一套设计得出"Euclidean 优于 Canberra"的结论（与 Brin 推荐相反，无 head-to-head 证据）；4.6.3 标题 B 敏感性、内容是 confusion table/VaR/ES；4.6.4 "Method2 (N=200.) is more time-consuming than Method3 (N=1500)" 无数据；4.6.5 是笔记 | 章末评估空壳（任务一 P5）；其中"反 Brin 结论无证据"是 THESIS_STATE 文献行里已记录的缺口 |
| L1808 | [逻辑] | "if we look at the dendrogram done when **N=1300**" | 全文从未出现 N=1300 的实验（被注释的旧文里是 N=1100）；幽灵数字 |

### ch3_tail_diagnostics_report.pdf（作为 Ch3 结尾比较的参照稿）

| 位置 | 类别 | 描述 | 为什么是问题 |
| --- | --- | --- | --- |
| 标题/§1.1 | [语言] | "Coeffecient" 拼写；报告内部编号（其 §1=论文 Ch2）迁移时需全部重映射 | 整合成本项 |
| Table 1 | [逻辑] | caption 继承主文 Table 3.1 的"每格三项"描述，但每格一项 | 同主文 bug，迁移时勿带入 |
| §2.1 ⚠ | [逻辑] | pilot 用 **d=6**、20 reps，而论文所有 Ch4 实验用 d=9 | 整合进 Ch3 时必须显式说明设计差异及其影响（BIC 参数惩罚、pair 数 15 vs 36），否则跨章数字不可比 |
| §2.4 | [数学] | 残差筛用 $\max_u R_\chi(u)$ 与固定 cutoff 1.96 比较 | 对 u 取 max 后再用单点正态临界值，selection effect 未校准——Gaussian 数据 7.5% 超阈（Table 8）> 名义 5% 正是症状；报告自称 provisional，整合时要么校准要么明确降级为启发式 |
| §2.5 ⚠ | [数学/逻辑] | exchTest 校准仅 **N=50 个模拟副本** → 最小可得 p ≈ 1/51≈0.0196；再经 BH 校正（15–36 个 pair）后 adjusted p ≤0.05 几乎机械地不可能 | **"CvM 拒绝率近零"可能部分是校准分辨率+多重校正的 artifact，而非检验不灵敏的纯证据**。这直接影响论文"CvM 不行 → 需要 AR"的关键论证，以及 Exp2 的 head-to-head 设计（那里必须用足够大的校准副本数） |
| Table 5 | [逻辑] | ν=15 行 "BIC selects t = 0"、"Selects Gaussian 21.7%、GTC 78.3%" 与文字解读（ν=8 vs ν=3 的功效讨论）之间跳跃 | 行文把 power/type-II 的 trade-off 一笔带过，数字与叙述需重新对齐后再入正文 |
| Appendix Table 11 | [逻辑] | Gaussian DGP 拟合 t 模型给出 ES 1.547 > 真值 1.430（高估方向）未被讨论；portfolio 定义（等权？维度？边缘？）未说明 | 迁入论文附录时需补实验定义，否则数字不可复现 |

### formal_test_goal.md / v4（作为计划文档）

| 位置 | 类别 | 描述 | 为什么是问题 |
| --- | --- | --- | --- |
| §1 vs §7 vs feasibility ⚠⚠ | [逻辑] | 规范书写明 "Target regime **n ≈ 200**"、功效要求 "β ≥ 0.90 **at n = 200**"；但 feasibility 冒烟结果显示 n=200 时最优统计量的 worst error = **0.37**（oracle 阈值下），目标只在 **N ≥ 1000** 达成 | 规范与已有证据直接冲突：按现规范，Exp2 大概率"失败"。需要在跑正式实验前决定：把规范的 n 改成 1000–2000（有证据支撑），还是保留 n=200 并把预期结果定位为"刻画不可行域"。这是**此处存疑、需要你确认**的最高优先级事项 |
| §6 | [逻辑] | 校准路线 A/B 二选一未定（task.md G1 待定），且 route B 的 pivotality 只是假设 | 时间线上 Exp1 的产出必须包含这个决定，否则 Exp2 无法冻结统计量 |
| 状态 | [完成度] | G0 PASS；G1/G2/G3 未达成 | 论文中所有 screening 相关 claim 目前**一条都不能写成陈述句**（详见任务三审计） |

## 2B. 逻辑主线（Logic Line）重建

论文的因果链应当是（→ = "因此需要"）：

1. **尾部风险管理需要能刻画尾部依赖的 copula**（Ch1：Gaussian 低估 ES 的文献数字）→
2. **grouped-t 允许组间不同尾厚，但组结构 S 是潜变量**（Ch1/Ch2）→
3. **理论上 grouped-t 可识别：它破坏尾部交换性，ζ_q 是三种度量中唯一"看得见"分组的**（Ch2 §2.4–2.5）→
4. **统计上，给定 S 时 ν 可估但噪声大：方差主导、大 ν 似然平坦、bootstrap+median 缓解**（Ch3 §3.1–3.3）——这一步同时给出了两个后续要用的"物理常数"：ν∈[2,15] 的可估域，与大 ν 不可分性 →
5. **通用模型选择工具（AIC/BIC/LRT/CvM）能分开 Gaussian vs t，分不开 t vs grouped-t**（Ch3 §3.4 + ch3 报告）→ 所以需要结构感知的方法 →
6. **Method 1（直接聚 ν̂）失败源于第 4 步的估计噪声；Method 2 转而聚"在扰动下稳定的东西"（成对共聚关系），成为最优；Method 3 绕开估计直接用 AR，但信号随 ν 单调衰减（ν≥8 消失）**（Ch4）→
7. **因此完整恢复 S 在中高 ν 区间是 N/ν 受限的根本困难；把 AR 信号重定位为二元筛查检验（H0: 尾指数同质）是信息量与成本匹配的正确产品形态**（→ 新 §4.7 + Ch5 Exp1/2）→
8. **收束：实践管线 = 筛查（AR test）→ 恢复（Method 2）→ 再估计（2-step MLE），各环节的适用域来自第 4–7 步**（Ch6）。

**当前断裂点**：

| # | 断点 | 现状 |
| --- | --- | --- |
| L1 | 3→4 的承接句缺失：为什么讲完理论要先讲估计？（因为估计噪声是 Method 1/2 的噪声地板） | Ch3 开头只说"从统计侧研究估计"，没有向前指 |
| L2 | 第 5 步整体悬空：主文 §3.4.2 结果在 Excel，"exchangeability test does not work" 无解释；完整证据在未整合的 ch3 报告里 | 链条中最关键的"WHY 需要 Ch4"目前无证据支撑 |
| L3 | 6→7 完全缺失：ν 衰减的定量刻画（within/between gap ≈0.32→0 随 ν）只存在于 `ar_distance_research_log.md`，重定位只存在于 v4 目录 | main.pdf 停在 §4.5 的"further exploration"清单，读者看到的是烂尾而非转向 |
| L4 | 4→6 的常数未被引用：Ch4 讨论大 ν 失败时没有回指 Ch3 的 ν∈[2,15]/平坦似然结论（只在 Example 1 提了一次 flat likelihood 且区间写错） | 跨章互证是免费的说服力，现在没用上 |
| L5 | 全部方法只在单一 (ν,Σ)（equicorr 0.7）设计上评估，而 Ch2 理论明确说 ζ 强依赖 ρ；Σ 稳健性证据存在（ch3 报告 4 种 Σ；v4 理论格点 §8）但都不在主文 | "结论的适用域"这个链条末端缺环 |

## 2C. Storyline（Finding → Limitation → Experiment → Design → WHY）

| 章节 | Finding | Limitation | Experiment | Design 关键选择 | WHY 状态 |
| --- | --- | --- | --- | --- | --- |
| Ch2 AR | ζ_{0.5} 对 ν 差单调、ζ_{0.99} 敏感但不稳 | 需要 N/d≈1000 才稳定；ρ<0 时 NaN | 10M MC 网格（q×ν×N） | 用 MC 而非解析（无闭式） | ✅ WHY 基本讲清（q 的信噪权衡） |
| Ch3 估计 | 2-step 小样本更准，N≥500 后差距消失 | 单一 (ν,Σ) 设计；大 ν 恒高估 | §3.2 网格模拟 | df.init 用 group-wise 结果 | ✅ 讲清（初值牵引机制） |
| Ch3 bootstrap | 中位数统计量最可靠；B≈100–200 足够 | 不消除内在 bias | Exp1/Exp2 | 中位数 vs 均值 vs BC | ⚠ B 结论对 N=200 无实验（bug 清单 L657） |
| Ch3 §3.4 | BIC 分得开 Gaussian，分不开 t/GTC | 结果在 Excel；LRT 边界问题未提 | （报告中的 d=6 pilot） | 顺序 LRT + BIC gap | ❌ 主文无证据、无 WHY；报告有但未整合 |
| Ch4 M1 | 只有 ν=2 组分得出来 | 估计噪声传导 | Example 1/2 | Euclidean+Ward | ❌ **为何弃 Brin 的 Canberra+Ward 无证据**（§4.6.2 占位图）；为何 min.AIC 的单样本反例未处理 |
| Ch4 M2 | 共聚频率比 ν̂ 数值稳定，ARI 最优 | 计算贵；单一设计 | Example 3（20 样本） | 行剖面欧氏距离；两阶段聚类 | ❌ **为何不用标准 1−f_ij 距离**；为何二阶段用 Ward（一阶段的理由不自动迁移）；原创性定位缺 Monti 引用 |
| Ch4 M3 | 低 ν 组可恢复；整体 ARI≈0.24 | 信号随 ν 衰减；K 选择退化 | Example 4（N=1500） | q=0.5、d*、complete/average、k∈{2..7} | ⚠ q=0.5 有 WHY；**d* 对称化疑似空操作（数学 bug）**；k 候选集为何排除 8、9 无解释；N=1500 的选取只有一句"for the stability of AR"（应回指 Ch2 的 N/d≈1000 规则并说明 d=9 时 pair-level N 的含义） |
| Ch4→v4 转向 | AR 作筛查在 N≥1000 可行、碾压相关性基线 | oracle 阈值；仅低 ν 场景 | smoke（R=100 网格） | H0=尾指数同质而非径向对称 | ⚠ WHY 写得极好但**只在 repo 文档里**，论文中整条转向不存在（断点 L3）；spec 的 n=200 与证据矛盾（bug 清单） |

**"只说做了什么、没说为什么"的重灾区（按优先级）**：

1. **距离/linkage 的每一次选择**：M1/M2 的 Euclidean+Ward（vs Brin 的 Canberra+Ward）、M2 的行剖面距离（vs 1−f）、M3 一阶段 complete vs average 未定。这是三个方法的 Design 核心，目前全部裸奔。
2. **d\* 对称化**：不仅 WHY 缺失，数学上疑似恒等变换（见 bug 清单 ⚠⚠ 项）。
3. **exchangeability test 失败的机制**：主文一句话带过；报告的机制解释 + 校准分辨率 artifact 都应写进去，因为它是"转向 AR"的直接理由。
4. **B=200、R=20、k∈{2..7}、N=1500、d=6 vs d=9** 等实验常数：几乎都没有一句话理由。逐个补一句即可，成本低、收益高。
5. **为何聚类路线而非 Bayesian model choice**（LS12）：THESIS_STATE 已标记，Ch4 或 Ch6 需一段。

---

# 任务三：整合 To-Do List + 时间线

## 3.1 Claim-Evidence Matrix 审计（对照 THESIS_STATE.md）

**证据不足的 claim：**

| Claim（matrix 行） | 问题 |
| --- | --- |
| "B=200 sufficient at N=200" | Exp2 只在 N=500 演示 B 演化；N=200 无实验。补跑或降级为 "B=200 (N=500 校准外推)" |
| "AIC/BIC/LR … t vs grouped-t 更难"（§3.4 行） | 主文证据 = Excel；matrix 自己标了 In progress，但它是 Ch4 的 WHY，属于**必须**在初稿里闭合的行 |
| Method 2 "improves stability and ARI" | 证据是图，无数值；且单一 Σ、无 BIC 对照、原创性表述过强（Monti 2003） |
| §4.6.2 "Euclidean 优于 Canberra" | 占位图 + d=7 幽灵设计，实为无证据 claim（matrix 文献行已标记"not yet a head-to-head"） |
| Ch1 "propose … efficiently / balance flexibility and generalization" | 收束性 claim 无 Ch5/Ch6 落点（两章为空）；runtime 证据只在报告里 |

**证据存在但未在正文引用的：**

- ch3 报告全部内容（BIC 混淆矩阵、tail residual、CvM、runtime、VaR/ES 附录）——对应 matrix 的 §3.4 行和 Ch1 模型风险行的"本论文自有证据"缺口。
- `ar_distance_research_log.md` 的 ν-衰减定量结果（within/between gap 0.32→0）——它把 M3 的 Limitation 从"观察"升级为"机制"，是 §4.7 转向的证据核心。
- v4 理论格点的 Σ 稳健性事实（equal-ν pair 的 D≈0 对所有 ρ）——支撑 screening 的 scale-robust 论述。
- G0 单元测试 PASS——支撑"实现与理论格点一致"，写进 Exp 报告即可。

**因 Method 3 / screening 未完成而暂时不能成立的 claim（一条都不要提前写成陈述句）：**

1. "该检验在 α≤0.10 下控制 size"（依赖 Exp1/G1）；
2. "在 n=200 时 power ≥ 0.90"（按 feasibility 大概率**不成立**，见任务二 spec 冲突项）；
3. "优于 CvM exchangeability test"（现在只有相关性 proxy 基线；head-to-head 在 Exp2/G3）；
4. "null-calibrated 阈值下误差 ≤0.10"（smoke 只有 oracle 阈值）。

## 3.2 整合 To-Do List

难度：低/中/高；工时为区间估计（小时）。类别：结构 / bug / 证据 / 实验 / 写作。

| # | 任务 | 类别 | 依赖 | 难度 | 工时 |
| --- | --- | --- | --- | --- | --- |
| T1 | 全文 LaTeX 修复：broken labels（`chapter:estimation`、`chapter: Grouped-t copula`）、重名 label（fig:AR v1v2）、comment 块内 label、硬编码 "Figure 1.7"、白色标题、附录层级 | bug | 无 | 低 | 5–7 |
| T2 | Ch4 重复段落/表格行去重（≥8 处） | bug | 无 | 低 | 2–3 |
| T3 | Ch2 数学修正：copula 定义、ψ(t)、TDC 负号、Cov(grouped-t)、PSD/行列式、ρS 公式、gtc 密度式（√w 与 t⁻¹(u) 两点对照 LS10 核实）、C/D 区域定义 | bug | 无 | 中 | 10–14 |
| T4 | Ch3 数学/表述修正：似然展开式、Algorithm 1 目标函数、N 阈值口径统一、LRT 边界 caveat、pseudo-obs 渐近论 caveat | bug | 无 | 中 | 6–8 |
| T5 | Ch4 一致性修正：K*=7/8 与候选集矛盾、Example 4 标题 N、linkage 落实、KNN→k-means、d+1→1、"near-zero" 段 | bug | 查原始输出 | 中 | 4–6 |
| T6 | **d\* 对称化空操作查证**：对照 `AR3` 理论格点与实现代码，确认 ζ̂_ji 是否恒为 1/ζ̂_ij；据结果改写 §4.5 相应论述 | bug/证据 | 代码在手 | 中 | 3–5 |
| T7 | 结构手术 A：§3.4 按作者自注拆分（理论→Ch2 §2.5，估计→Ch3，管线→Ch4），同步修 Ch1 路线图与 Ch3 label | 结构 | T1 | 中 | 6–8 |
| T8 | 结构手术 B：整合 ch3 报告进 Ch3 §3.4（重画/搬图、d=6 caveat、CvM 校准分辨率问题注记、§3.4.2 Excel→正文表） | 结构/证据 | T7 | 高 | 12–16 |
| T9 | 新增 §4.7 "从结构恢复到筛查"：ν-衰减证据（research log）+ formal_test_goal 的 H0/统计量/校准（方法学部分不依赖 Exp 结果） | 结构/写作 | T7 | 高 | 8–12 |
| T10 | §4.6 收缩重写：三方法对照表（定性）+ 指针至 Ch5；删除/迁移错位内容 | 结构 | T7 | 中 | 5–7 |
| T11 | **决定 spec 的 n**：n=200（保留，预期负结果叙事）vs n=1000–2000（改规范）；更新 formal_test_goal / contracts | 实验决策 | feasibility 已有 | 低 | 1–2（决策+改文档） |
| T12 | Exp1（size calibration）完成 + G1 记录：校准路线 A/B 择一、全 H0 网格 worst size | 实验 | T11；**正在运行** | 中 | 6–10（人时，不含机时） |
| T13 | Exp2（power + 统计量冻结 + **真 CvM head-to-head**，校准副本数须 ≥999） | 实验 | T12 | 高 | 10–15 |
| T14 | Method 2 ARI 数值汇总表（median/IQR，从现有 20 样本输出直接汇总） | 证据 | 原始 rds/csv 在手 | 低 | 2–3 |
| T15 | B 充分性：补 N=200 的 B 演化小实验，或降级正文表述 | 证据 | 无 | 低 | 1（降级）/4–6（补跑） |
| T16 | 占位图全部替换（Ch1 vine 图、Ch2 Kendall tau ×2、§4.6.2 ×2）+ 截图证明改为正式陈述/引用 + AI 生成图政策确认 | bug/写作 | 部分依赖 T10 | 中 | 6–9 |
| T17 | Ch2 补洞：t 性质四条目、两个 Simulation 小节（或明确删除并在文中说明）、§2.3.4 NVM 收尾 | 写作 | T3 | 中 | 6–10 |
| T18 | Ch5 写作：5.1 设计矩阵 + 5.2 结构恢复比较（搬运重组为主） | 写作 | T7/T8/T10/T14 | 高 | 18–24 |
| T19 | Ch5 写作：5.3 screening 结果 + 5.5 稳健性/失败模式 | 写作 | T12/T13 | 高 | 10–14 |
| T20 | Ch6 写作 + Ch1 贡献编号/路线图对齐 + abstract/preface/summary | 写作 | T18/T19 | 中 | 10–14 |
| T21 | 全文语言润色 pass（病句清单 + 口语register + 拼写） | 写作 | 各章定稿后 | 中 | 12–16 |
| T22 | 终检：notation 表统一（m/K、D*、p/d）、引用完整性、对照 THESIS_STATE 逐 claim 验收 | 写作 | 全部 | 中 | 5–7 |
| T23 | [可选] Real data 轻量版（任务零） | 实验/写作 | 第 3 周末决策 | 高 | 30–40 |
| T24 | [可砍] Σ 稳健性 d=9 重跑（否则用报告 d=6 证据 + caveat） | 实验 | T18 | 中 | 6–8 |
| T25 | [可砍] Bayesian model choice 对照段（LS12，仅文字） | 写作 | T20 | 低 | 2 |

核心路径合计（T1–T22，不含可选）：**约 165–225h**，中值 ≈195h。产能 255–270h ⇒ 缓冲 45–75h。

**阻塞关系摘要**：T7（结构冻结）阻塞所有重写作（T8/T9/T10/T18）；T11→T12→T13→T19 是 screening 链，其中 T12/T13 有机时等待，应尽早启动、与写作并行；T1–T6（bug 修复）无依赖，可随时填充碎片时间。**可并行**：bug 修复 ⊥ 实验 ⊥ 结构决策。**可延后/砍**：T23、T24、T25、T15 的补跑版、Ch2 Simulation 小节（可删代补）。

## 3.3 校准阶段：最前面 3 个工作日（Pilot Run，共 ≈15h）

目的：在承诺 8 周计划前，测出三个未知速率 + 拿到两个决策输入。

| 天 | 内容（对应 to-do） | 验证什么 |
| --- | --- | --- |
| D1（5h） | T1 + T2：修全部 broken ref/重复段落，编译出干净 PDF；顺手记录每小时完成量 | **机械修复速率**（bug 清单共 ~70 条，据此外推 T3–T5 的真实工时）；同时确认 comment 块内 label、附录层级等我"存疑"项在 PDF 中的实际表现 |
| D2（5h） | T8 的最小切片：只把报告 §2.2（BIC 混淆矩阵 + LRT caveat）整合进 §3.4.1，含一图一表的搬运重画 | **整合写作速率**（"已有材料→正文"是后续 T8/T9/T18 的主要工作形态，这是最大的一类工时，必须实测）|
| D3（5h） | T11 决策（n 的取值）+ 检查 Exp1 运行状态、按 G1 要求核对输出格式 + 写 §4.7 的桥段草稿（"负结果→重定位"两段） | **实验回路延迟**（Exp1 一轮要多久、结果格式能否直接进论文）；spec-证据冲突是否解决；顺带产出 T9 的种子文本 |
| 3 天结束 | 回来找我对账：三个速率 vs 我假设的（机械修复 ≈10 条/h；整合写作 ≈1.5–2h/页；实验一轮 ≤2 天） | 据实测调整 3.4 的周计划与 real data 决策倾向 |

## 3.4 周计划（**待校准后确认的草案** —— D3 之后所有周次都要按实测速率重排）

按 30h/周。若某周实际 <25h，优先牺牲当周的"并行流"而不是主线。

| 周 | 主线（顺序原因） | 并行流 | 里程碑 |
| --- | --- | --- | --- |
| W1（含 pilot 3 天） | Pilot（15h）→ T3 启动（Ch2 数学修正 10h） | Exp1 在跑（T12 监控 ≤2h） | 干净编译；n 决策落定 |
| W2 | T3 收尾 + T4 + T7（结构手术 A：§3.4 拆分 + 路线图）——先拆分再整合，避免在旧结构上白写 | T5/T6（Ch4 修正 + d* 查证）；Exp1 收尾 → G1 | §3.4 拆分完成；Exp1 出 size 结果 |
| W3 | T8（报告整合进 Ch3，16h 大头） | T13 启动（Exp2 机时早开）；T14、T15 | **周末：real data 决策点**（任务零）；Ch3 定稿级 |
| W4 | T9（§4.7）+ T10（§4.6 收缩）→ Ch4 定稿级 | T13 继续；T16 换图启动；[若 real data=是：数据获取启动] | Ch4 闭环（含转向叙事） |
| W5 | T18（Ch5 §5.1–5.2，搬运重组 24h 上限） | T13 收尾 → G2/G3 | Ch5 骨架 + 结构恢复部分成稿 |
| W6 | T19（Ch5 §5.3/5.5，写入 Exp1/2 结果） | T24 若做；[real data 分析] | Ch5 成稿 |
| W7 | T20（Ch6 + Ch1 对齐 + frontmatter） | T21 启动（已定稿章先润色） | 全章齐 → **完整初稿 v0** |
| W8 | T21 收尾 + T22（终检对账） + 缓冲（≈15h 未分配） | T25 | 初稿 v1 交导师 |

**顺序的理由**：(1) 结构（T7）必须先于一切重写，否则 T8/T18 的产出会被二次搬家；(2) screening 实验链（T11–T13）延迟主要是机时和返工回路，所以决策放 D3、机时从 W2–W3 就开始，让它与写作重叠而不是串行；(3) Ch5 放 W5–W6 而不是更早，因为它的两大输入（Ch3/Ch4 定稿形态 + Exp 结果）都在 W4 末才齐；(4) 润色（T21）跟在各章定稿后滚动做，避免润色被结构变动作废。

**如果时间紧张的砍单顺序**：T23（real data）→ T24（Σ 重跑，改用 d=6 证据+caveat）→ T15 补跑版（改降级表述）→ T25 → Ch2 两个 Simulation 小节（删除并注明）→ 最后才动 W8 缓冲。**任何情况下不可砍**：T8（否则第 5 步逻辑断裂）、T9（否则 Method 3 烂尾）、T12（否则 screening 无 size 保证，相关 claim 全部只能删除）。

**主要风险与触发器**：
- Exp1 显示 route B（pivotal shortcut）不成立 → Exp2 改用 route A（逐数据集校准），T13 工时 +50%；触发：G1 记录后立即评估。
- Exp2 在冻结的 n 下 power 不达标 → 叙事改为"可行域刻画"（结果仍可写，Ch5 §5.3 改标题不改结构）；触发：G2。
- 你的整合写作实测速率 < 假设的 60% → 砍 T23/T24 并把 W8 缓冲提前吃进 W5；触发：D2 实测。

---

*本文档只做诊断与计划，未改动任何正文。执行任何一项前建议先 git commit 当前状态。*
