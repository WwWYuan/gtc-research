# Research Overview — grouped-t copula structure detection

Direction-organized map of everything explored so far (not chronological). Audience: a reader
with graduate-level knowledge of copulas and applied probability. Each direction states the
core mathematical objects precisely, then the conclusion in at most three lines.
Last updated 2026-07-22.

Setting: data are i.i.d. pseudo-observations from a d-dimensional grouped-t copula — a
t-copula whose coordinates carry group-specific degrees of freedom
`nu = (nu_{g(1)}, ..., nu_{g(d)})` with latent partition `g`; the recurring reference design
is d = 6, balanced partition S0 = (1,1,1,2,2,2), (nu1, nu2) = (2, 8).

## 1. Family discrimination (Chapter 3.4): Gaussian vs t vs grouped-t

**Core quantities.** Model selection: `BIC = -2*loglik + p*log(N)`. Finite-level tail
diagnostics: co-exceedance `chi_ij(u) = P(U_i > u | U_j > u)` and the residual-dependence
version `bar_chi_ij(u)`, with a Gaussian-null standardized residual `R_chi,ij(u)`.
Exchangeability benchmark (Genest–Nešlehová–Quessy):
`NS_N = N * integral over [0,1]^2 of {C_hat(u,v) - C_hat(v,u)}^2 dC_hat`,
implemented by `copula::exchTest`, per pair + Benjamini–Hochberg across the 15 pairs.

**Conclusion.** BIC separates Gaussian from heavy-tailed cleanly (100% at all N) but
grouped-t overfits ordinary-t data (picked 78–97% under t truth by N = 1000), so likelihood
alone cannot defend the grouped-t label; the exchangeability gate is load-bearing. The old
"0–1.2% CvM rejection" is partly a p-value-resolution artifact (N_mult = 50 ⇒ min p ≈ 0.0098
> BH rank-1 bound 0.0033) — corrected reruns are pre-registered in
`scripts/chapter3/ch3_discrimination_contract.md`.
[Provenance: `scripts/chapter3/data/ch3_pilot_results.rds`, `data/table_*.tex`,
`ch3_tail_diagnostics_report.tex`.]

## 2. Literature program: what "tail asymmetry" can and cannot test

**Core quantities.** Three non-equivalent targets. (i) Coordinate exchangeability
`C(u,v) = C(v,u)` — Kojadinovic–Yan Pickands-symmetry CvM `S_N^A` (`copula::exchEVTest`) and
GNQ `NS_N`. (ii) Radial symmetry `C = C^S` — Kato–Yoshiba–Eguchi
`alpha(u) = log{p_U(u)/p_L(u)}` with corner probabilities `p_L(u) = C(u,u)`,
`p_U(u) = 2u - 1 + C(1-u, 1-u)`. (iii) Tail-copula non-exchangeability — Koike–Kato–Hofert
oriented profile `Delta_Lambda(b) = Lambda(b, 1/b) - Lambda(1/b, b)` on the tail copula
`Lambda(x,y) = lim_{t->0} C(tx, ty)/t`.

**Conclusion.** No single reviewed method covers the three-gate need: Gaussian sits on the
degenerate `Lambda ≡ 0` boundary, Gaussian and ordinary-t are both exchangeable, and radial
symmetry separates none of the three families. The thesis screen (Method 3) is a
fixed-threshold count-moment test, not an empirical-tail-copula test; `Delta_Lambda(b)` is its
closest asymptotic analogue but noisier at thesis-scale N.
[Provenance: `literature/tail asymmetry review/tail_asymmetry_review_first_version.tex`.]

## 3. Structure recovery (Chapter 4, Methods 1–3): clustering the partition

**Core quantities.** Luo–Shevchenko tail asymmetry ratio `zeta_q` per pair (a diagnostic of
df heterogeneity), symmetrized log-ratio dissimilarity
`d*(i,j) = (1/2){|log zeta_hat_ij| + |log zeta_hat_ji|}`, hierarchical clustering, K by
WCSS-knee/AIC/BIC; Method 2 replaces the raw distance by a bootstrap consensus matrix.

**Conclusion.** Method 2 (consensus clustering) is the best performer (ARI ≈ 0.5–0.8 at
N = 200, B = 200); Method 3 (direct AR distance) is a defensible negative result — median
ARI ≈ 0.15–0.24 at N = 1500, recovering only the low-nu group. This motivated repositioning
Method 3 from structure recovery to binary screening (direction 4).
[Provenance: `THESIS_STATE.md` claim rows; `scripts/chapter4/ar_distance_research_log.md`.]

## 4. Screening repositioning + statistic design (v4_GTCScreening, Exps 1–3, 5)

*(Expanded: this direction documents the exploration path, per the author's request.)*

**The two frozen building blocks and their current roles.**
- `C02` — the **pair-level primitive**: on rho-aware directional count regions at depth
  q = 0.6 (folded regions for positively associated pairs, NWSE triangles for negative —
  variant V07), the variance-adjusted log-ratio z-score
  `z_ij = log((A_ij + 1/2)/(B_ij + 1/2)) / s_hat_ij`,
  `s_hat_ij = {1/(A_ij + 1/2) + 1/(B_ij + 1/2)}^{1/2}` (variant V04). The same primitive is
  the raw material of the Method-3 clustering distance.
- `T_chi2` — the **dataset-level scalarization** `T_chi2 = sum_{i<j} z_ij^2`, operated at a
  pivotal empirical 95th-percentile null threshold; the pair (C02, T_chi2) is the frozen
  deployable screen and the paired comparator for every Experiment-7 candidate.

**Scalarization exploration (what was tried, and its outcome).**
`T_sum_C01` (worst-case size 0.453) and `T_sum_C02` (0.141) — size-invalid, discarded;
`T_chi2_C02` (0.076) — the only size-valid aggregation; `T_zsum` (bootstrap-studentized) — no
decisive gain at ~200× cost; Exp-3 shootout: `T_top1/4/8/16` lose (signal not ultra-sparse),
`T_rowsum` the only AUC improver (+0.013) but power still short, `T_wchi2` marginally
negative, `T_mahal` clearly worse (ΔAUC −0.08 to −0.14).

**Why (C02, T_chi2) was frozen.** It is the only size-valid aggregation and no aggregation
variant delivered material gain ⇒ **aggregation is ruled out as the binding constraint**; the
bottleneck is the signal side (count representation). Quantified shortfall: power
0.200/0.576/0.872 at N = 200/500/1000 (alt_reference, rho = 0.7) against the β ≥ 0.90 target.
This verdict is what launched the oracle program (direction 5).
[Provenance: `scripts/chapter4/v4_GTCScreening/task.md` (gates G1–G3),
`results/exp1_size_pivotal.csv`, `exp2_power.csv`, `exp3_*.csv`.]

## 5. Oracle ceiling program (information-theoretic diagnosis + the way forward)

**Core quantities.** Oracle layers on 40,000 seed-paired datasets: `O1` fixed-scale full-data
LR; `O2_tau` common-Kendall-tau-scale LR (primary ceiling); `O3(q)` count pseudo-LR from the
directional-cell probabilities, exactly decomposable into occupancy (M vs C) and conditional
directional (A vs B) branches; adaptive `T_MQ = -log min_{q in {.60,.75,.80}} p_q` (jointly
calibrated); cross-fitted directional statistic
`CF_LINEAR = sum_{i<j} theta_donor,ij (A_ij - M_ij/2)`,
`theta_donor,ij = logit(r1_donor,ij) - logit(1/2)` with donor templates from an external-rho
grouped-t family.

**Conclusion.** Information is not the constraint (O1/O2 power = 1.000 [0.996, 1] at N = 500,
(2,8), both rho); the loss sits in discretization (q + A/B folding) and undirected chi-square
scalarization — directional information is 86.6–94.5% of count information. Multi-Q FAILED
its material-gain gate (0/4 cells ≥ +0.10 over best single q), while CF_LINEAR PASSED
exploratory gates (+0.222/+0.295 low-rho paired gain, median oracle-headroom recovery 1.038)
⇒ the frozen shortfall is statistic design, and directional weighting is the live lever —
now under pre-registered adjudication in `experiment7_final_statistic_contract.md`.
[Provenance: `oracle_azure_results_20260713/final/oracle_ceilings.csv`,
`o3-decomposition/`, `multi-Q/README.md`, `cross-fitted-directional-weighting/{SPEC.md,task.md}`.]

## Where this is heading (one paragraph)

The thesis argument under construction: existing tools (likelihood criteria, omnibus
exchangeability tests) discriminate ordinary-t from grouped-t poorly at practical N —
Chapter 3.4 supplies the corrected confusion-matrix evidence; the Exp-4 frontier contract
supplies the "where existing methods do work" power–consequence map; and Experiment 7
freezes the purpose-built screening statistic that closes the gap, with the oracle program
quantifying exactly how much of the information ceiling it recovers.
