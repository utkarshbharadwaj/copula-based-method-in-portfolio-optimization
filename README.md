# Copula-Based Portfolio Optimization: An Empirical Replication on the Indian Equity Market

[![Language](https://img.shields.io/badge/Language-R-blue.svg)](https://www.r-project.org/)
[![Methodology](https://img.shields.io/badge/Methodology-GARCH%20%7C%20EVT%20%7C%20Copulas-orange.svg)](https://en.wikipedia.org/wiki/Copula_(probability_theory))
[![Domain](https://img.shields.io/badge/Domain-Quantitative%20Finance-green.svg)]()

## Overview

This repository contains an empirical replication and extension of the methodology proposed by **Sahamkhadam, Stephan and Östermark (2018)**, published in the *International Journal of Forecasting* (Volume 34, Issue 3).

The project investigates the application of **Extreme Value Theory (EVT) and Copula Models to portfolio optimization**, with an empirical implementation using selected stocks from the Indian equity market.

Traditional portfolio optimization techniques often rely on assumptions about the joint distribution of asset returns, typically employing covariance-based risk measures and, in some implementations, Gaussian distributional assumptions. Such assumptions may inadequately capture the heavy tails, asymmetry and complex dependence structures frequently observed in financial returns.

This project implements a framework that combines:

- **GARCH models** to capture time-varying conditional volatility.
- **Extreme Value Theory (EVT)** to model the tail behaviour of standardized return innovations.
- **Copula models** to capture the dependence structure between multiple financial assets.
- **Monte Carlo simulation** to generate multivariate return scenarios.
- **Portfolio optimization techniques** to construct portfolios under different risk and return objectives.

The resulting framework is evaluated through a rolling-window out-of-sample backtesting procedure and compared against historical estimation and benchmark investment strategies.

The empirical application focuses on ten major Indian equities, with the NIFTY 50 index serving as a market benchmark.

---

## Research Objectives

The primary objective is to investigate whether explicitly modelling marginal tail behaviour and cross-asset dependence can improve the estimation of portfolio risk and the construction of investment portfolios.

The project addresses the following questions:

1. How effectively can GARCH models capture the conditional heteroskedasticity present in financial return series?
2. Does modelling the tails of standardized innovations using EVT provide a more flexible representation of extreme financial events?
3. How do different copula families capture dependence between financial assets?
4. How sensitive are portfolio allocations and their out-of-sample performance to the choice of marginal distribution and dependence structure?
5. How do different portfolio optimization objectives perform under alternative rebalancing frequencies?
6. Does the incorporation of more sophisticated distributional modelling translate into improved portfolio performance after accounting for transaction costs?

---

## Methodological Framework

The overall modelling procedure consists of five interconnected stages.

### 1. Financial Data and Return Construction

Daily adjusted closing prices are obtained for the selected equities and the NIFTY 50 index using Yahoo Finance.

The ten constituent stocks considered in the empirical implementation are:

| Company | Yahoo Finance Ticker |
|---|---|
| Reliance Industries | `RELIANCE.NS` |
| HDFC Bank | `HDFCBANK.NS` |
| ICICI Bank | `ICICIBANK.NS` |
| Infosys | `INFY.NS` |
| Tata Consultancy Services | `TCS.NS` |
| ITC | `ITC.NS` |
| Larsen & Toubro | `LT.NS` |
| State Bank of India | `SBIN.NS` |
| Hindustan Unilever | `HINDUNILVR.NS` |
| Bharti Airtel | `BHARTIARTL.NS` |

The NIFTY 50 index (`^NSEI`) is additionally downloaded for benchmarking.

The empirical implementation uses the date range configured in the source code:

- Starting date: 25 September 2007
- Ending date: 1 September 2026 (configured download boundary)

Daily logarithmic returns are calculated as:

\[
r_{i,t}=100\log\left(\frac{P_{i,t}}{P_{i,t-1}}\right),
\]

where \(P_{i,t}\) denotes the adjusted closing price of asset \(i\) at time \(t\).

The returns are expressed in percentage terms.

Observations with incomplete price information and non-positive prices are excluded. Rows corresponding to zero-return non-trading observations are also removed.

### 2. Modelling Conditional Volatility: GARCH

Financial returns commonly exhibit volatility clustering, where periods of high volatility tend to be followed by further periods of high volatility.

To account for this feature, conditional volatility is modelled using GARCH-type specifications.

The implementation considers two marginal specifications:

**A. GARCH(1,1) with Student-t innovations**

\[
r_{i,t}=\mu_i+\varepsilon_{i,t},
\]

\[
\varepsilon_{i,t}=\sigma_{i,t}z_{i,t},
\]

\[
\sigma_{i,t}^{2}
=
\omega_i+
\alpha_i\varepsilon_{i,t-1}^{2}
+
\beta_i\sigma_{i,t-1}^{2}.
\]

Here, the standardized innovations follow a Student-t distribution.

**B. ARMA(1,1)-GARCH(1,1) with Gaussian innovations**

This specification additionally models serial dependence in the conditional mean:

\[
r_{i,t}
=
\mu_i+
\phi_i(r_{i,t-1}-\mu_i)
+
\varepsilon_{i,t}
+
\theta_i\varepsilon_{i,t-1}.
\]

The conditional variance follows the same GARCH(1,1) recursion.

The standardized residuals obtained from these models are subsequently used to model the marginal distributions and dependence structure.

### 3. Extreme Value Theory and Semi-Parametric Marginal Distributions

A central motivation of this project is that financial returns frequently exhibit heavy tails, making Gaussian distributional assumptions potentially inadequate for modelling extreme market movements.

Extreme Value Theory provides a framework for modelling the behaviour of observations beyond sufficiently extreme thresholds.

The implementation employs a **semi-parametric marginal distribution**, combining:

- A Gaussian-kernel-based estimate for the central portion of the standardized residual distribution.
- Generalized Pareto Distribution (GPD) models for the upper and lower tails.

For a sufficiently high threshold \(u\), the GPD approximates the distribution of exceedances:

\[
F_u(y)
=
1-
\left(1+\xi\frac{y}{\beta}\right)^{-1/\xi},
\]

subject to the appropriate support restrictions.

Here:

- \(\xi\) is the shape parameter.
- \(\beta\) is the scale parameter.
- \(y\) represents an exceedance beyond the threshold.

Separate tail models are estimated for positive and negative extremes.

The implementation uses a tail fraction of 10% for both tails.

The resulting semi-parametric distributions are used to transform standardized residuals into approximately uniform random variables:

\[
U_{i,t}=F_i(z_{i,t}).
\]

These probability integral transforms form the input to the copula estimation procedure.

### 4. Modelling Dependence Through Copulas

While the marginal distributions describe the behaviour of individual assets, they do not fully characterize the joint distribution of portfolio returns.

Copulas provide a way to separate marginal behaviour from dependence structure.

According to Sklar's theorem, a multivariate joint distribution can be represented as:

\[
F(x_1,\ldots,x_d)
=
C\left(F_1(x_1),\ldots,F_d(x_d)\right),
\]

where:

- \(F_i\) denotes the marginal distribution of asset \(i\).
- \(C\) denotes the copula function.
- \(d\) is the number of assets.

Five copula families are investigated:

| Copula | Main characteristic |
|---|---|
| Gaussian | Models dependence through a correlation structure; no asymptotic tail dependence for non-degenerate correlations. |
| Student-t | Allows symmetric upper and lower tail dependence. |
| Clayton | Captures stronger lower-tail dependence. |
| Frank | Models symmetric dependence without asymptotic tail dependence. |
| Gumbel | Captures stronger upper-tail dependence. |

The copula parameters are estimated using the probability integral transforms of the standardized residuals.

The Gaussian and Student-t copulas use multivariate dependence parameterizations, while the Archimedean copulas use their respective scalar dependence parameters.

For the Student-t copula, the degrees of freedom are additionally estimated through profile maximum likelihood.

Model fit is assessed using log-likelihood and the Akaike Information Criterion (AIC).

### 5. Monte Carlo Simulation of Joint Returns

Once the marginal distributions and copula parameters have been estimated, multivariate random scenarios are generated.

The procedure is:

1. Generate dependent uniform random variables from the fitted copula.
2. Transform each uniform variable through the inverse of its corresponding marginal distribution.
3. Obtain simulated standardized innovations.
4. Reconstruct simulated returns using the conditional mean and volatility forecasts.

The simulated return for asset \(i\) is:

\[
r_{i,t}^{(s)}
=
\widehat{\mu}_{i,t}
+
\widehat{\sigma}_{i,t}z_{i,t}^{(s)},
\]

where \(s\) indexes the simulated scenario.

The implementation generates 10,000 simulated scenarios by default.

These scenarios provide an empirical representation of the joint return distribution and are used as inputs to the portfolio optimization procedures.

---

## Portfolio Optimization

Three portfolio allocation strategies are investigated.

### 1. Global Minimum Variance Portfolio (GMV)

The Global Minimum Variance portfolio minimizes portfolio variance:

\[
\min_{\mathbf w}
\quad
\mathbf w^\top\Sigma\mathbf w
\]

subject to:

\[
\sum_{i=1}^{d}w_i=1,
\qquad
w_i\geq 0.
\]

Here, \(\Sigma\) represents the covariance matrix of asset returns.

The objective is to construct a fully invested, long-only portfolio with minimum estimated variance.

### 2. Minimum Conditional Value-at-Risk (Min-CVaR)

Conditional Value-at-Risk (CVaR), also known as Expected Shortfall, measures the expected loss in the tail of a loss distribution.

For a confidence level \(\beta\), the Rockafellar-Uryasev formulation of CVaR is:

\[
\operatorname{CVaR}_{\beta}(L)
=
\min_{\alpha}
\left[
\alpha+
\frac{1}{1-\beta}
\mathbb E[(L-\alpha)^+]
\right].
\]

The optimization procedure minimizes portfolio CVaR:

\[
\min_{\mathbf w}
\quad
\operatorname{CVaR}_{\beta}(-\mathbf w^\top\mathbf R),
\]

subject to the fully invested and long-only constraints.

The confidence level is set to 90%.

The implementation uses a cutting-plane linear programming procedure to solve the optimization problem efficiently.

### 3. Maximum Sharpe Ratio Portfolio (CET)

The third strategy constructs a portfolio that maximizes the Sharpe ratio, assuming a zero risk-free rate.

The Sharpe ratio is:

\[
S(\mathbf w)
=
\frac{\mathbf w^\top\boldsymbol{\mu}}
{\sqrt{\mathbf w^\top\Sigma\mathbf w}},
\]

where \(\boldsymbol{\mu}\) denotes the vector of expected returns.

The optimization is implemented through a quadratic programming formulation, subject to the long-only and fully invested constraints.

If no asset has a positive estimated expected return, the implementation falls back to the Global Minimum Variance portfolio.

---

## Empirical Design and Backtesting

The performance of the different models is evaluated through a rolling-window out-of-sample backtesting framework.

### Rolling Estimation Window

The estimation window contains 1,260 daily observations, approximately five trading years.

At each estimation point:

1. Historical returns are used to estimate the marginal models.
2. The standardized residuals are used to estimate the marginal distributions and copula parameters.
3. Joint return scenarios are simulated.
4. Portfolio weights are obtained using the three optimization procedures.
5. The resulting allocations are evaluated using subsequent realized returns.

The default implementation refits the models every five trading days. This is configurable and differs from the daily-refitting specification indicated for the original paper.

### Model Comparisons

The backtesting framework compares:

- Historical estimation.
- ARMA-GARCH-EVT.
- GARCH-EVT.
- GARCH-Student-t.

Each of the three model specifications involving fitted marginal distributions is combined with the five copula families.

This results in 16 dependence and marginal-model configurations, including the historical benchmark.

Combining these with three optimization strategies and six rebalancing frequencies gives:

\[
16\times3\times6=288
\]

portfolio strategies.

### Rebalancing Frequencies

The following rebalancing frequencies are considered:

- Daily
- Weekly
- Monthly
- Quarterly
- Semi-annually
- Annually

This allows the investigation of how the frequency of portfolio reallocation influences performance and turnover.

### Benchmark Strategies

The optimized portfolios are additionally evaluated against:

1. An equally weighted portfolio (1/N).
2. The NIFTY 50 index.

### Performance Measures

The following measures are calculated:

| Measure | Description |
|---|---|
| Annualized Return | Annualized compounded portfolio return. |
| Standard Deviation | Dispersion of daily portfolio log returns. |
| 1st Percentile (P1) | Lower-tail return measure. |
| 99th Percentile (P99) | Upper-tail return measure. |
| Sharpe Ratio | Annualized risk-adjusted return. |
| Maximum Drawdown | Largest peak-to-trough decline in portfolio wealth. |
| Wealth | Terminal value of an initial investment of 100. |
| Turnover | Annualized portfolio trading activity. |
| Net Wealth | Terminal wealth after the specified transaction-cost adjustment. |

---

## Robustness Analysis

In addition to the principal backtesting framework, the repository includes a separate robustness analysis implemented in `robustness.R`.

The objective is to investigate whether the conclusions are sensitive to practical implementation choices.

Three dimensions are considered.

### 1. Execution Delays

The analysis examines the effect of delays between portfolio-weight estimation and trade execution.

Execution delays of zero, one and two trading days are considered.

This provides an assessment of how sensitive forecast-based allocations are to the timing of portfolio implementation.

### 2. Transaction Costs and Break-Even Costs

A transaction cost of 10 basis points per unit traded is considered in the main implementation.

The robustness analysis also calculates the break-even transaction cost at which the cumulative performance advantage of the forecast-based portfolio over its historical counterpart disappears.

This helps assess whether improvements in estimated portfolio performance remain economically meaningful after accounting for trading costs.

### 3. Sub-Period Analysis

The out-of-sample period is divided into four sub-periods:

- 2012–2015
- 2016–2019
- 2020–2022
- 2023–2026

The analysis compares historical and forecast-based CET portfolios across these periods, alongside a one-day execution-delay scenario and an equally weighted benchmark.

A stationary block bootstrap with 5,000 replications and a mean block length of ten trading days is additionally used to construct confidence intervals for differences in Sharpe ratios.

The robustness script uses an ARMA-GARCH forecast specification with a Gaussian copula and analytic covariance-based moments rather than the full Monte Carlo scenario-generation procedure. It should therefore be interpreted as a complementary robustness exercise, not an identical rerun of every main model.

---

## Repository Structure

```text
copula-based-method-in-portfolio-optimization/
│
├── copula_portfolio.R
│   └── Main implementation:
│       Data acquisition and preprocessing
│       GARCH estimation
│       EVT-based marginal modelling
│       Copula estimation
│       Monte Carlo simulation
│       Portfolio optimization
│       Rolling-window backtesting
│       Performance evaluation and report outputs
│
├── robustness.R
│   └── Robustness analysis:
│       Execution delays
│       Transaction costs
│       Break-even cost estimation
│       Sub-period analysis
│       Block bootstrap confidence intervals
│
├── data/
│   └── prices.csv
│
├── Report/
│   └── Research report and associated materials
│
├── output/
│   └── Generated tables, figures and results
│
└── cache/
    └── Cached estimation blocks for resuming interrupted runs
```

The `output/` and `cache/` directories are generated during execution if they do not already exist.

---

## Requirements and Dependencies

The project is implemented in **R**.

The following packages are required:

| Package | Purpose |
|---|---|
| `rugarch` | GARCH and ARMA-GARCH estimation |
| `spd` | Semi-parametric distributions and GPD tail modelling |
| `copula` | Copula estimation and simulation |
| `quantmod` | Financial data acquisition from Yahoo Finance |
| `quadprog` | Quadratic programming for portfolio optimization |
| `lpSolve` | Linear programming for minimum-CVaR optimization |
| `pcaPP` | Rank-based correlation estimation |
| `zoo` | Time-series utilities and missing-value handling |
| `parallel` | Parallel execution of estimation blocks |

Install the dependencies using:

```r
install.packages(c(
  "rugarch",
  "spd",
  "copula",
  "quantmod",
  "quadprog",
  "lpSolve",
  "pcaPP",
  "zoo"
))
```

---

## Running the Project

### 1. Clone the Repository

```bash
git clone https://github.com/utkarshbharadwaj/copula-based-method-in-portfolio-optimization.git

cd copula-based-method-in-portfolio-optimization
```

### 2. Install Dependencies

Open R or RStudio and install the packages listed above.

### 3. Execute the Main Analysis

From the repository's expected working directory, run:

```bash
Rscript copula_portfolio.R
```

The script automatically:

- Downloads adjusted closing prices from Yahoo Finance if `data/prices.csv` does not already exist.
- Constructs daily log returns.
- Estimates the marginal models.
- Fits the EVT-based marginal distributions and copulas.
- Generates simulated joint return scenarios.
- Solves the portfolio optimization problems.
- Executes the rolling-window backtest.
- Produces performance statistics, tables and figures.

**Note:** The script reuses `data/prices.csv` if it already exists. Delete or replace this file if you want to retrieve a fresh dataset.

### 4. Execute the Robustness Analysis

After the main analysis has completed, execute:

```bash
Rscript robustness.R
```

This produces the additional robustness tables and break-even transaction-cost estimate.

### 5. Configure Computational Parameters

Several computational settings can be modified using environment variables.

| Variable | Default | Description |
|---|---:|---|
| `NSIM` | 10,000 | Number of Monte Carlo scenarios. |
| `REFIT` | 5 | Number of trading days between model refits. |
| `CORES` | Available cores minus one | Number of parallel processing cores. |

For example, to run with 5,000 simulations and four computational cores:

```bash
NSIM=5000 CORES=4 Rscript copula_portfolio.R
```

On Windows, environment variables can alternatively be configured using `Sys.setenv()` before execution.

The random seed is set to 2026 in the default configuration to improve reproducibility.

Completed estimation blocks are saved in the cache directory, allowing interrupted computations to resume without repeating previously completed blocks.

---

## Outputs

The main script generates several outputs in the `output/` directory.

| Output | Description |
|---|---|
| `all_288_strategies.csv` | Performance statistics for all 288 strategy combinations. |
| `tab_desc.tex` | Descriptive statistics of daily asset returns. |
| `tab_garch.tex` | Estimated GARCH and ARMA-GARCH parameters. |
| `tab_evt.tex` | Estimated upper- and lower-tail GPD parameters. |
| `tab_copula.tex` | Copula parameter estimates, log-likelihoods and AIC values. |
| `tab_perf_GMV.tex` | Daily-rebalanced GMV portfolio performance. |
| `tab_perf_MinCVaR.tex` | Daily-rebalanced minimum-CVaR portfolio performance. |
| `tab_perf_CET.tex` | Daily-rebalanced CET portfolio performance. |
| `tab_reg_GMV.tex` | Regression analysis for GMV portfolios. |
| `tab_reg_MinCVaR.tex` | Regression analysis for minimum-CVaR portfolios. |
| `tab_reg_CET.tex` | Regression analysis for CET portfolios. |
| `fig_returns.pdf` | Daily return plots for the ten equities. |
| `fig_wealth_*.pdf` | Cumulative wealth comparisons across selected strategies. |

The robustness script additionally generates:

- `tab_delay.tex`: Execution-delay and transaction-cost analysis.
- `tab_sub.tex`: Sub-period performance comparisons.

The LaTeX tables are intended for incorporation into the accompanying research report.

---

## Limitations and Considerations

A few considerations are important when interpreting the results:

1. **Historical data:** The analysis relies on historical financial data obtained from Yahoo Finance. Data availability, adjustments and historical corrections can affect reproducibility.

2. **Model specification:** GARCH, EVT and copula specifications represent particular modelling choices. Alternative specifications may produce different estimates and portfolio allocations.

3. **Copula limitations:** The five copula families considered do not exhaust the range of possible multivariate dependence structures.

4. **Estimation uncertainty:** Parameter estimates and simulated scenarios are subject to statistical uncertainty, particularly when estimating extreme-tail behaviour.

5. **Transaction costs:** The transaction-cost adjustment is a simplified representation of trading expenses. Actual implementation may involve brokerage, market impact, taxes, liquidity constraints and other costs.

6. **Portfolio constraints:** The optimization procedures impose long-only and fully invested constraints. Short selling and leverage are not considered.

7. **Computational considerations:** The simulation-based rolling-window framework is computationally intensive. The default five-day refitting interval is a computational choice and should be distinguished from the daily-refitting specification in the original paper.

8. **Replication versus extension:** The implementation adapts the original methodology to a selected set of Indian equities and includes additional computational and robustness choices. It should therefore be viewed as an empirical replication with extensions, rather than an exact reproduction of every specification in the original study.

---

## References

Sahamkhadam, M., Stephan, A. and Östermark, R. (2018). Portfolio optimization based on GARCH-EVT-Copula forecasting models. *International Journal of Forecasting*, 34(3), 497-506.

The original paper provides the methodological foundation for the empirical framework implemented in this repository.

---

## Disclaimer

This repository is intended for academic and research purposes.

The results are based on historical market data and statistical modelling assumptions. They should not be interpreted as investment recommendations or guarantees of future financial performance.

---

## Author

**Utkarsh Bharadwaj**

Undergraduate student, Bachelor of Statistical Data Science  
Indian Statistical Institute

[GitHub Profile](https://github.com/utkarshbharadwaj)

[Project Repository](https://github.com/utkarshbharadwaj/copula-based-method-in-portfolio-optimization)
