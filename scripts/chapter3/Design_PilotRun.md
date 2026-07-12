## Pilot run 


**Research question:**  Which combination of tail gate + heterogeneity gate gives acceptable size/power? In distinguish grouped t-copula from t copula and Gaussian copula.

1. **Gaussian copula**: no tail dependence.
2. **ordinary t-copula**: tail dependence exists, but one common tail mechanism.
3. **grouped-t copula**: tail dependence exists and there is persistent heterogeneous tail/asymmetry structure across variable groups.


## Main Hypotheses

Your pilot should test these claims:

- **H1:** Gaussian null data should not produce high Tail dependence coefficient(TDC) or systematic exchangeability rejection.
- **H2:** ordinary t-copula null data may produce tail dependence, should not reject exchangeability. 
- **H3:** true grouped-t data should have obvious TDC and repeated exchangeability violations.
- **H4:** Likelihood Ratio test, AIC and BIC should have certain ability to select the original model. 
- **H5:** `bar-chi(u)` and `tail_gaussian_residual` should help separate real tail signal from Gaussian-looking tail noise.

## Pilot Experiment Design

Use a small but diagnostic grid first. Do not run the full production grid yet.

### Data-Generating Models

Run three model families:

| Family | Purpose |
|---|---|
| Gaussian copula | obvious null: no tail dependence, do not reject exchangeability |
| ordinary t-copula | hard null: tail dependence, and not reject exchangeability |
| grouped-t copula | Tail dependence and reject exchangeability | 

Note: exchangeability statistic value z should be recorded, and have the p value. Do not only record the conclusion. Because if the rejection is too intense, we might lower the 0.05 bar. 

Likelihood Ratio test, AIC and BIC are recorded and choice of best model is recorded.
Also record pairwise `chi(u)`, `bar-chi(u)`, and `tail_gaussian_residual`.


### Suggested Pilot Grid

Use something like this first:

| Parameter | Pilot Values |
|---|---|
| Dimension `d` | 6 |
| Sample size `n` | 200, 500, 1000 |
| Replications `R` | 20 |
| Candidate `K` | 1 to 6 |
| Correlation strength | low//high: -0.15,  0.7 |
| Correlation pattern | equicorrelation with rho= -0.15 or 0.7, AR^(1)(0.75), alternating signs 0.5 |
| ordinary t df | 3, 8, 15 |
| grouped-t df | `(2, 8)`, `(8, 15)` |
| true groups partition | (1,1,1,2,2,2), (1,2,2,2,2,2), (1,1,2,2,2,2) |

alternating signs 0.5 Sigma:
Use \(\Sigma_{\text{signed}} = (1-\alpha)I + \alpha ss^\top\), with \(\alpha = 0.5\) and \(s = (1,-1,-1,1,-1,1,-1,-1,1)\). Thus \(\Sigma_{ii}=1\), and for \(i \ne j\), \(\Sigma_{ij}=0.5\,s_i s_j\): same-sign pairs have correlation \(+0.5\), opposite-sign pairs have correlation \(-0.5\).

AR^(1)(0.75) Sigma:
Sigma[i, j] = 0.75^abs(i - j)

## Methods To Compare

For each simulated dataset, run the same detection stack:

1. **Model-based criteria**
   - Gaussian vs t vs GTC AIC.
   - Gaussian vs t vs GTC BIC.
   - Gaussian vs t vs GTC likelihood ratio test. 

2. **Tail existence / tail type**
   - Pairwise `chi(u)` on a grid of high thresholds `u`.
   - Pairwise `bar-chi(u)` on the same threshold grid.
   - `tail_gaussian_residual`: compare observed tail summaries with the same summaries under a fitted Gaussian copula null.

3. **Exchangeability / heterogeneity**
   - Pairwise exchangeability test.
   - Compare pairwise tail summaries by pair type: within-group vs between-group.

Methodological warning: if you select groups using AR/clustering and then run LR between t and GTC on the same data, ordinary LR p-values are not valid. This is post-selection inference. Also Gaussian vs t is a boundary-type problem, so standard chi-square LR asymptotics are shaky there too. For both, use parametric bootstrap if you want p-values you can defend.

## Primary Metrics

Use these as your pilot scoreboard.

| Metric | Meaning |
|---|---|
| `P(select GTC \| Gaussian)` | false positive overfitting under Gaussian null |
| `P(select GTC \| ordinary t)` | false positive overfitting under t null |
| `P(select GTC \| true GTC)` | power |
| `P(select t \| true GTC)` | missed grouped structure |
| `P(select Gaussian \| true GTC)` | missed grouped structure, missed tail dependence |
| `P(select Gaussian \| true t)` | missed tail dependence | 
| exchangeability rejection heatmap | where asymmetry signal appears |
| `chi(u)` / `bar-chi(u)` threshold curve | where tail dependence signal appears |
| `tail_gaussian_residual > c` rate | how often Gaussian tail null is rejected |


## Decision Rule To Calibrate

The pilot should help me choose thresholds for this practical pipeline:

1. **Tail screening**
   - If Gaussian is favored by BIC, `chi(u)` is weak, `bar-chi(u)` looks Gaussian-like, and `tail_gaussian_residual` is small, stop at Gaussian.
   - If t/GTC improves strongly over Gaussian, continue.

2. **Final choice**
   - No tail signal & exchangeable: Gaussian.
   - Tail signal & exchangeable: ordinary t-copula.
   - Tail signal & not-exchangeable: grouped-t copula.

That gives you a clean thesis argument: **GTC is not used merely because it fits better; it is used only when the data show persistent heterogeneous tail structure.**

## Results I Need

Separate results by Sigma pattern first. Then aggregate by `df` of t and gt, true partition, and `n` to see what drives failure. Record runtime as well.

1. **Model-selection summary**

2. **Model-gap plot**


3. **Tail-signal plots**
 

4. **Structure plots**
   - Exchangeability rejection heatmap or rejection-rate bar plot. Separate Sigma scenario. and for gtc, separate group imbalance first, then combine. 
   - Power/size curves versus `n` and group imbalance (in the future, might versus |nu_1 - nu_2|).



## Smoke Run First

I would start with this exact reduced pilot:

- `d = 6`
- `n = 500`
- `R = 5`
- Gaussian
- t with `nu = 3, 8`
- GTC with `nu = (2,8)`
- correlation: equicorrelation `rho = 0.7`, AR^(1)(0.75)
- candidate `K = 1:4`

I assume that the result: AIC BIC and likelihood test can successfully separate Gaussian from heavy-tail models, but not t from grouped-t.
Exchangeability and tail dependence are useful but not obvious enough to be a metric to diagnose.  
