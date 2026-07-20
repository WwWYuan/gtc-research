# Adaptive Multi-Q O3：现有 raw scores 的探索性上界分析

## 实验目标

本次小范围实验回答两个问题：

1. `q = .60, .75, .80` 的 O3 count pseudo-LR 是否提供互补的 dataset-level
   拒绝证据；
2. 在为 q 选择支付联合 null-calibration 代价之后，Adaptive Multi-Q O3
   是否比三个单独的 O3(q) 提高 oracle power。

这是利用已经计算完成的候选统计量进行的 **exploratory upper-bound
analysis**。q 集合受到已有结果启发，且本次仍复用了既有 H1 replicates，因此结果不是
confirmatory power。O3 本身还使用了 oracle group/DGP count probabilities，不能直接解释为
practical screening test。

## 数据来源与范围

所有输入来自 `../final/`；本次没有生成新的 pseudo-observations，也没有重新拟合模型。

- Primary：`oracle_raw_scores.csv` 中 strict-QC 的 4 个 cells：
  `(nu1,nu2)=(2,8)`, `rho in {.3,.7}`, `N in {500,1000}`。
- Sensitivity：`oracle_sensitivity_raw_scores.csv` 中 relaxed-QC 的 4 个 cells：
  `(5,8),rho=.7` 和 `(8,15),rho=.3`，各自 `N in {500,1000}`。
- 每个 cell 使用 3,000 个 `H0_tau_calibration`、1,000 个独立
  `H0_tau_validation` 和 1,000 个 H1；三个 q 在 replicate/seed 层完全配对。
- `H0_O1_*` 不进入本分析；`q=.95` 的排除理由单列于下节。
- `(5,8),rho=.3` 与 `(8,15),rho=.7` 没有既有 O3 raw scores，因此不在本次
  8-cell 分析中。

输入覆盖、唯一键、有限性、三-q 配对与文件 MD5 记录在
`o3_multq_input_audit.csv` 和 `o3_multq_source_manifest.csv`。24 个单-q
threshold/size/power 已逐项重算并与原 `oracle_ceilings*.csv` 完全一致，见
`o3_multq_single_q_crosscheck.csv`。

## 为什么 q=.95 没有加入 Multi-Q

这是有意排除，不是 raw scores 缺失。理由有两个：

1. 本次任务预先指定的候选集合就是 `q={.60,.75,.80}`；在看到结果后把 `.95`
   加入，会改变这次 exploratory analysis 的合同。
2. `.95` 没有作为共同的正式候选通过原 runner 的 eligibility gate。Primary 的 4 个
   cells 中只有 `(2,8),rho=.7,N=500` 被标为 `formal_secondary`；其余 3 个
   `threshold_stable=FALSE`，仍是 `diagnostic_extreme`。Sensitivity 中两个
   `(5,8),rho=.7` cells 是 formal，但两个 `(8,15),rho=.3` cells 的 sparse-bin
   rate 分别约为 79.3% 和 10.5%，仍是 diagnostic。

因此，把 `.95` 加入共同的 primary maximum 会混入未通过自身 gate 的候选，并引入
cell-specific 或 post-hoc q 选择。四-q 版本若需要，只能另报为 post-hoc sensitivity，
不能替代本次三-q primary 结论。完整 8-cell eligibility audit 已加入
`oracle_ceiling_report.Rmd` 的 Multi-Q 章节。

## 联合统计量与验证规则

不同 q 的 raw pseudo-LR 尺度不可直接取最大值。对每个 cell 和 q，先用该 cell 的
`H0_tau_calibration` 构造上尾经验 p 值

\[
p_q(s)=\frac{1+\#\{S^{cal}_q\ge s\}}{M_0+1},
\qquad
T_{MQ}=-\log\min_{q\in\{.60,.75,.80\}}p_q.
\]

Calibration draws 使用 leave-one-out ranks。`T_MQ` 的 95% calibration quantile
固定后，才应用于独立 H0 validation 和 H1。这样 q 选择的 multiplicity 已由三个 q 的
joint null distribution 支付。

- Size 合格：独立 validation 的 exact 95% binomial interval 包含 0.05 或完全低于
  0.05；即 interval 下界不高于 0.05。
- Threshold stability：两半 calibration 得到的临界值相对差异不超过 15%。
- Power difference：相同 H1 replicate 上的 paired difference；95% CI 使用
  10,000 次 bootstrap。
- `best single envelope` 的 bootstrap 在每次 resample 中重新选择 single-q 最大
  power，避免把观察到的最佳 q 当作预先固定。
- Fresh-seed gate：全部 primary size/stability 合格；至少两个 primary cells 相对
  best single-q 点增益不小于 0.10 且 CI 下界大于 0；同时没有 primary cell 的 CI
  下界低于 -0.05。

## 主要结果

### Primary strict-QC cells

| Cell | Multi-Q size (95% CI) | Multi-Q power | Best single q / power | Multi-Q − best single (95% paired CI) |
| --- | ---: | ---: | ---: | ---: |
| `(2,8), rho=.3, N=500` | 0.046 [0.034, 0.061] | 0.483 | `.80` / 0.511 | -0.028 [-0.054, -0.002] |
| `(2,8), rho=.3, N=1000` | 0.049 [0.036, 0.064] | 0.769 | `.80` / 0.788 | -0.019 [-0.043, 0.005] |
| `(2,8), rho=.7, N=500` | 0.037 [0.026, 0.051] | 0.865 | `.75` / 0.832 | +0.033 [0.012, 0.047] |
| `(2,8), rho=.7, N=1000` | 0.050 [0.037, 0.065] | 0.989 | `.60` / 0.976 | +0.013 [0.005, 0.019] |

四个 primary validation sizes 全部合格；split-half threshold 相对差异最大约
4.0%，全部通过 15% stability gate。Multi-Q 在两个 `rho=.7` cells 对 best
single-q 有小而显著的增益，但在 `rho=.3` cells 不及 q=.80。没有任何 primary
cell 达到预设的 +0.10 material-gain 标准。

Multi-Q 相对 q=.60 的改善可以很大，例如 `rho=.3,N=500/1000` 分别为 +0.209
和 +0.302；但这主要是追上 q=.80，而不是超过单-q 信息上界。因此仅与冻结的
q=.60 比较会夸大 adaptive 设计的价值。

### Sensitivity relaxed-QC cells

| Cell | Multi-Q size | Multi-Q power | Best single q / power | Multi-Q − best single (95% paired CI) |
| --- | ---: | ---: | ---: | ---: |
| `(5,8), rho=.7, N=500` | 0.038 | 0.131 | `.80` / 0.145 | -0.014 [-0.036, -0.003] |
| `(5,8), rho=.7, N=1000` | 0.049 | 0.264 | `.60` / 0.214 | +0.050 [0.025, 0.062] |
| `(8,15), rho=.3, N=500` | 0.043 | 0.053 | `.75` / 0.070 | -0.017 [-0.032, -0.003] |
| `(8,15), rho=.3, N=1000` | 0.047 | 0.071 | `.80` / 0.100 | -0.029 [-0.045, -0.014] |

Sensitivity cells 的 size/stability 也合格，但它们依赖 relaxed numerical QC，不能进入
primary gate。唯一较大的 +0.050 增益出现在 `(5,8),rho=.7,N=1000`，不足以改变
主结论。

## q 是否包含互补信息

存在 **operational complementarity**，但强度不足以在支付 multiplicity 后稳定超过
best single q：

- Primary null 下 q-score 的 Spearman correlation 范围约为 0.22–0.83，H1 下约为
  0.13–0.87，三个深度并非完全重复。
- `rho=.3` 的 adaptive rejections 主要由 q=.80 提供（约 56% 和 54%）；这里
  q=.80 已经接近 cellwise optimum，联合选择反而损失 power。
- `rho=.7` 的贡献更分散：q=.60 与 q=.80 各约贡献 34%–38%，因此 Multi-Q 能得到
  小幅 paired gain，但最大仅 +0.033。

所以三个 q 确实命中不同 replicates，但互补命中带来的收益大致被联合临界值的惩罚抵消。

## 决策

最终 gate 为：

`FAIL_NO_MATERIAL_GAIN_OVER_BEST_SINGLE_Q`

- Primary validation size：PASS。
- Primary threshold stability：PASS。
- 相对 best single-q 显著增益的 primary cells：2/4。
- 达到 +0.10 material gain 的 primary cells：0/4。
- Fresh-seed confirmatory gate：FAIL。

因此目前 **不建议为了 q 选择立即启动 fresh-seed adaptive Multi-Q O3 实验，也不必急着
构造 practical `T_max,chi2`**。在现有 strict cells 中，主要限制不是从
`.60/.75/.80` 中选择 q；结合既有 O2-to-O3 information gap，这一结果支持
count-region representation 是更主要的瓶颈。

该表述只适用于目前可用的 4 个 strict `(2,8)` cells。它不能单独证明所有 q、所有
count regions 或缺失的 `(5,8),rho=.3`、`(8,15),rho=.7` cells 都不存在增益。

## 图表

| 文件 | 分析问题 | 图形 | 支持的结论 |
| --- | --- | --- | --- |
| `fig_multq_primary_sensitivity_overview.png` | Primary 与 sensitivity 的 size/power 如何直接比较？ | 双面板点区间图 | 两层 size 均合格，但 sensitivity power 明显较弱 |
| `fig_multq_validation_size.png` | 联合校准是否控制独立 H0 size？ | 分面点区间图 | 所有现有 cells 的 interval 包含或低于 0.05 |
| `fig_multq_power.png` | Multi-Q 与三个单-q 的绝对 power 如何比较？ | 分面点区间图 | adaptive 在不同 rho 下的表现不同 |
| `fig_multq_paired_gain.png` | adaptive 是否超过各 comparator 和 best single envelope？ | paired difference 区间图 | 无 primary cell 达到 +0.10 gate |
| `fig_q_contribution.png` | 每个 cell 主要由哪个 q 提供信号？ | 100% stacked bar | low-rho 由 q=.80 主导；high-rho 更均衡 |

## 复现

从项目根目录运行：

```sh
Rscript scripts/chapter4/v4_GTCScreening/oracle_azure_results_20260713/multi-Q/analyze_multq_o3.R
```

本机 R 4.5.2 的完整重跑约 5 秒。脚本固定 `analysis_seed=20260717`，只重写本目录下的
CSV/PNG 分析产物，不修改原始 oracle raw scores。

主要机器可读输出：

- `o3_multq_gate_summary.csv`：总 gate 与 claim boundary；
- `o3_multq_decision_cells.csv`：逐-cell size、power、best single envelope 与决定；
- `o3_multq_primary_sensitivity_summary.csv`：用于直接比较两层 evidence 的紧凑
  size/power 汇总；
- `o3_multq_cell_summary.csv`：Multi-Q 和三个单-q 的完整 operating characteristics；
- `o3_multq_paired_power.csv`：逐 q paired differences 与 discordant counts；
- `o3_multq_q_contribution.csv`：逐 q 信号贡献；
- `o3_multq_correlations.csv`：H0/H1 q-score correlations；
- `o3_multq_rejection_overlap.csv`：三个单-q rejection overlap；
- `o3_multq_calibration_qc.csv`：联合临界值、split-half stability 与 calibration rate；
- `o3_multq_input_audit.csv`、`o3_multq_source_manifest.csv`、
  `o3_multq_single_q_crosscheck.csv`：输入和复现审计。
