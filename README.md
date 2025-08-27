
<!-- README.md is generated from README.Rmd. Please edit that file -->

# btvpvar1

> This README explains the Bayesian time‑varying parameter VAR with
> stochastic volatility (TVP‑VAR‑SV) and mixture‑innovation extensions
> used by the functions in this package (notably `prepare_from_df()` and
> `mbtvpvar()`), and provides fully reproducible examples.
>
> **Equations are typeset using LaTeX math ($$…$$) and are
> self‑contained.**

# 1. Overview

This implementation follows the time‑varying structural VAR of Primiceri
(2005) with stochastic volatility and the **mixture‑innovation**
extension of Koop, León‑González & Strachan (2009). In brief:

- The **reduced‑form VAR** coefficients, the **contemporaneous matrix**
  (via a lower‑triangular parameterization), and the
  **log‑volatilities** are all allowed to vary over time.
- **Mixture‑innovation random walks** allow coefficients/volatilities to
  be locally constant most of the time, with occasional **jumps**.
- Estimation is Bayesian via **Gibbs sampling** using the
  **Carter–Kohn** simulation smoother for Gaussian state‑space blocks
  and the **Kim–Shephard–Chib (KSC)** mixture approximation for
  stochastic volatility.
- Post‑estimation includes **IRFs**, **FEVDs** (Cholesky and
  Generalized), and **time‑varying FEVD** paths.

# 2. Model

Let $y_t \in \mathbb{R}^p$ be the vector of endogenous variables and
consider a VAR($L$) with time‑varying coefficients:

$$y_t = B_{0,t} + \sum_{\ell=1}^{L} B_{\ell,t} \, y_{t-\ell} + u_t,\qquad u_t \sim \mathcal{N}(0,\Sigma_t).$$

## 2.1 Structural shocks and identification

We adopt a recursive (lower‑triangular) identification with
time‑variation:

$$u_t \;=\; A_t^{-1} S_t \, \varepsilon_t,\qquad \varepsilon_t \sim \mathcal{N}(0,I_p),$$

where $A_t$ is unit lower‑triangular (ones on the diagonal) capturing
contemporaneous relations, and
$S_t=\mathrm{diag}\big(\exp(\tfrac{1}{2} h_{1t}),\ldots,\exp(\tfrac{1}{2} h_{pt})\big)$
carries stochastic volatilities. Hence the reduced‑form covariance is

$$\Sigma_t \;=\; A_t^{-1} S_t^2 A_t^{-\top}.$$

For estimation, stack the time‑varying regression parameters into

$$\beta_t = \mathrm{vec}\!\left([B_{0,t},B_{1,t},\ldots,B_{L,t}]\right)\in\mathbb{R}^m,\qquad
m = p + Lp^2.$$

With row‑by‑row stacking, the measurement equation can be written as a
**conditionally Gaussian** state‑space model:

$$y_t = Z_t \beta_t + \varepsilon^{(y)}_t,\qquad \varepsilon^{(y)}_t \sim \mathcal{N}(0,H_t),\qquad H_t \equiv \Sigma_t.$$

## 2.2 State evolution (random walks)

Following Primiceri (2005), each block follows a random walk:

$$\beta_t = \beta_{t-1} + \eta^{(\beta)}_t,\qquad \eta^{(\beta)}_t \sim \mathcal{N}(0,Q),$$

$$a_t = a_{t-1} + \eta^{(a)}_t,\qquad \eta^{(a)}_t \sim \mathcal{N}(0,S),$$

$$h_t = h_{t-1} + \eta^{(h)}_t,\qquad \eta^{(h)}_t \sim \mathcal{N}(0,W),$$

where $a_t$ stacks the sub‑diagonal elements of $A_t$ (dimension
$p(p-1)/2$), and $h_t=(h_{1t},\ldots,h_{pt})^\top$ are log‑volatilities.

## 2.3 Mixture‑innovation extension (KLS, 2009)

To **let the data decide when parameters move**, introduce Bernoulli
indicators controlling whether the innovation variance is **small
(“nearly static”)** or **large (“jump”)** at each $t$:

$$\eta^{(\beta)}_t \sim \mathcal{N}\!\Big(0,\; Q_{d^{(\beta)}_t}\Big), \quad 
Q_{d}=\begin{cases}
\underline{Q} & \text{if } d=0 \quad\text{(shrink to const.)}\\
\overline{Q}  & \text{if } d=1 \quad\text{(allow jump)}
\end{cases}, \qquad d^{(\beta)}_t \sim \mathrm{Bernoulli}(p_\beta).$$

Analogous indicators $d^{(a)}_t$ and $d^{(h)}_t$ can be used for $a_t$
and $h_t$. The simple version in this code uses **per‑date** indicators
for $\beta_t$ and $h_t$, producing long stretches of constancy
punctuated by shifts.

## 2.4 Stochastic volatility via KSC mixture

Let structural residuals be $\epsilon_t = A_t u_t$ so that components
are conditionally independent with variances $\exp(h_{jt})$. Using the
**KSC** approximation,

$$\log(\epsilon_{jt}^2) = h_{jt} + \xi_{jt}, \quad \xi_{jt} \;\approx\; \text{mixture of normals with 7 components}.$$

This yields a conditionally Gaussian measurement equation for $h_{jt}$
with known mixture‑specific offsets and variances, enabling efficient
**FFBS** sampling for $h_t$.

# 3. Bayesian estimation

## 3.1 Priors (default, weakly informative)

Let

$$\beta_0 \sim \mathcal{N}(b_0,B_0),\quad a_0 \sim \mathcal{N}(a_0,A_0),\quad h_0 \sim \mathcal{N}(h_0,H_0),$$
and inverse‑Wishart priors

$$Q \sim \mathcal{IW}(\nu_Q,\Lambda_Q),\qquad S \sim \mathcal{IW}(\nu_S,\Lambda_S),\qquad W \sim \mathcal{IW}(\nu_W,\Lambda_W).$$

Bernoulli probabilities $p_\beta,p_a,p_h$ can be updated by Beta
posteriors.

## 3.2 Block Gibbs sampler (Carter–Kohn + KSC)

At each iteration:

1.  **Draw $\beta_{1:T}$** from
    $$\beta_t = \beta_{t-1} + \eta^{(\beta)}_t,\qquad
    y_t = Z_t \beta_t + \varepsilon^{(y)}_t,\qquad \varepsilon^{(y)}_t \sim \mathcal{N}(0,H_t),$$

    using the **Carter–Kohn** simulation smoother (forward Kalman
    filter, backward simulation).

2.  **Draw** $(a_{1:T})$ using pseudo‑observations based on regression
    residuals and the lower‑triangular structure for $(A_t)$.

3.  **Draw** $(h_{1:T})$ by the KSC mixture: condition on mixture
    allocations $(\{s_{jt}\})$, form a Gaussian measurement equation for
    $(\{h_{jt}\})$, and run FFBS.

4.  **Update** $(Q,S,W)$\*\* from inverse‑Wishart posteriors and
    **(optionally)** update the mixture indicators/probabilities
    $(d_t^{(\cdot)},p_{\cdot})$.

> **Implementation notes.** The sampler uses numerically robust SPD
> projections on all covariance updates and enforces symmetry, which is
> crucial for stability in practice.

# 4. Impulse responses and FEVD

Let $(U_t = A_t^{-1} S_t)$ be the contemporaneous mapping from
structural to reduced‑form shocks, and define the companion matrix
$(\Phi_t)$ from VAR coefficients. With selection matrix $(J = [I_p, 0])$
the **orthogonalized IRF** to a unit shock in component $(j)$ at horizon
$(h)$ is

$$\mathrm{IRF}_t(h; j) \;=\; J \Phi_t^h J^\top U_t e_j,\qquad h=0,1,\ldots$$

The **FEVD** at horizon $(H)$ for response $(i)$ and shock $(j)$
(Cholesky‑orthogonalized) is

$$\mathrm{FEVD}^{\mathrm{chol}}_{i\leftarrow j}(H) \;=\; 
\frac{\sum_{h=0}^{H-1}\big(\,e_i^\top J \Phi_t^h J^\top U_t e_j\,\big)^2}
     {\sum_{h=0}^{H-1} e_i^\top J \Phi_t^h J^\top \Sigma_t J \Phi_t^{h\top} J^\top e_i }.$$

The **generalized** FEVD (order‑invariant) replaces $(U_t e_j)$ by
$(\Sigma_t e_j / \sqrt{\Sigma_{jj,t}})$:

$$\mathrm{GFEVD}_{i\leftarrow j}(H) \;=\;
\frac{\sum_{h=0}^{H-1}\big(\,e_i^\top J \Phi_t^h J^\top \Sigma_t e_j\,\big)^2 / \Sigma_{jj,t}}
     {\sum_{h=0}^{H-1} e_i^\top J \Phi_t^h J^\top \Sigma_t J \Phi_t^{h\top} J^\top e_i }.$$

# 5. Using the functions in this repository

## 5.1 Installation requirements

``` r
# Core dependencies (install if needed)
#install.packages(c(
#  "matrixStats","mvtnorm","MCMCpack","ggplot2","dplyr","tidyr",
#  "lubridate","zoo","xts","tibble","scales","Matrix"
#))
```

Ensure the functions `prepare_from_df()`, `mbtvpvar()`, and the plot
helpers are available in your R session (sourced or in your package).

## 5.2 Data preparation

`prepare_from_df()` accepts any `data.frame` with a date column and the
series to include. Frequency can be `"auto"` or one of
`"weekly","monthly","quarterly","annual","daily"`. Aggregation within
periods is controlled by `agg` (e.g., `"last"`, `"mean"`).

``` r
# Example schema
# df <- data.frame(Date = seq(as.Date("2000-01-01"), by = "month", length.out = 240),
#                  Inflation = rnorm(240, 0, 1),
#                  Unemployment = rnorm(240, 0, 1),
#                  Interest = rnorm(240, 0, 1))

D <- prepare_from_df(df, y_cols = c("Inflation","Unemployment","Interest"),
                     date_col = "Date", freq = "auto", agg = "last")
str(D)
```

## 5.3 Fit the TVP‑VAR‑SV with mixture innovations

``` r
set.seed(123)
fit <- mbtvpvar(
  df = df,
  y_cols = c("Inflation","Unemployment","Interest"),
  date_col = "Date",
  lags = 2,
  tau = 40,
  nrep = 2000,   # increase for real applications
  nburn = 1000,
  nthin = 2,
  impulses = "Interest",    # impulse variable(s)
  responses = c("Inflation","Unemployment","Interest"),
  H = 24,
  fevd_method = "cholesky", # or "generalized"
  fevd_H = 24,
  tv_fevd = TRUE, tv_fevd_step = 1
)
names(fit)
```

### Volatility

``` r
#library(ggplot2)
#p_vol <- plot_vol(fit$vol)
#p_vol
```

### IRFs

``` r
# Grid of IRFs across auto‑selected dates × impulses
#plot_irfs(fit$irfs)

# One figure per response (returns a named list of ggplots)
#plots_irf <- mbtvpvar_irf(fit$irfs, responses = #c("Inflation","Unemployment"))
#plots_irf$Inflation
```

### FEVDs

``` r
# Stacked FEVD across horizons
#plot_fevd(fit$fevd, responses = c("Inflation"))

# One figure per response
#plots_fevd <- mbtvpvar_fevd(fit$fevd, H = 24)
#plots_fevd$Unemployment

# Time‑varying FEVD paths at horizon H
#plots_fevdtv <- mbtvpvar_fevdtm(fit$fevd_tv, responses = c("Inflation"), #type = "stack")
#plots_fevdtv$Inflation
```

## 5.4 Fully reproducible simulation example

The following simulates a **monthly** VAR(2) with time‑varying
volatilities and a modest structural drift, then estimates it with
`mbtvpvar()`.

``` r
#set.seed(42)
#T <- 240; p <- 3; L <- 2

# True constant VAR matrices (stable)
#A1 <- matrix(c(0.4,0.0,0.0,
#               0.1,0.3,0.0,
#               0.0,0.1,0.2), p, p, byrow=TRUE)
#A2 <- matrix(c(-0.2,0.0,0.0,
#               0.0,-0.1,0.0,
#               0.0,0.0,-0.05), p, p, byrow=TRUE)

# Time‑varying structural vol (random walk on log‑sd)
#h <- matrix(0, p, T); h[,1] <- c(-1.2,-1.0,-1.5)
#for (t in 2:T) h[,t] <- h[,t-1] + rnorm(p, 0, 0.03)
#S <- apply(h, 2, function(v) diag(exp(0.5*v)))

# Contemporaneous (lower‑triangular) A_t with tiny drift
#a12 <- cumsum(c(0, rnorm(T-1,0,0.003))); a13 <- rep(0,T)
#a23 <- cumsum(c(0, rnorm(T-1,0,0.003)))
#A_t <- lapply(1:T, function(t) {
#  A <- diag(p)
#  A[2,1] <- a12[t]; A[3,1] <- a13[t]; A[3,2] <- a23[t]
#  A
#})

# Simulate data
#Y <- matrix(0, T, p)
#U <- function(t) solve(A_t[[t]]) %*% S[[t]]
#Eps <- matrix(rnorm(p*T), p, T)
#for (t in 3:T) {
#  beta <- A1 %*% Y[t-1,] + A2 %*% Y[t-2,]
#  Y[t,] <- beta + (U(t) %*% Eps[,t])
#}

#sim <- data.frame(
#  Date = seq(as.Date("2000-01-01"), by="month", length.out=T),
#  Inflation = Y[,1], Unemployment = Y[,2], Interest = Y[,3]
#)

# Fit
#fit_sim <- mbtvpvar(sim, #y_cols=c("Inflation","Unemployment","Interest"),
#                    date_col="Date", lags=2, tau=40,
#                    nrep=1000, nburn=500, nthin=1,
#                    H=24, fevd_method="generalized", fevd_H=24)
#
# Quick checks
#plot_vol(fit_sim$vol)
#plot_irfs(fit_sim$irfs)
#plot_fevd(fit_sim$fevd, H=24)
```

# 6. Practical guidance

- **Training window ($\tau$)**: should be long enough to initialize
  stable Kalman filtering. Defaults around 40–60 are common; increase
  with higher lag order.
- **Lag order**: use information criteria from a preliminary
  constant‑parameter VAR as a guide.
- **Iterations**: for empirical work, use substantially more than the
  toy settings above (e.g., 15k keep, 5k burn, thin as needed). Monitor
  convergence with trace plots and R‑hat‑like diagnostics.
- **Identification**: recursive Cholesky identification is baked in via
  the lower‑triangular $A_t$. For order‑invariant analysis, use
  **generalized IRFs/FEVDs**.
- **Numerical stability**: always check for missing values after
  aggregation; the code enforces symmetric positive‑definiteness on all
  covariance updates.

# 7. References (selected)

- Primiceri, G.E. (2005). *Time‑Varying Structural Vector
  Autoregressions and Monetary Policy*. **Review of Economic Studies**
  72(3): 821–852.
- Del Negro, M. & Primiceri, G.E. (2015). *Time‑Varying Structural
  Vector Autoregressions and Monetary Policy: A Corrigendum*. **The
  Review of Economic Studies**, Staff Report 619 (NY Fed).
- Koop, G., León‑González, R., & Strachan, R.W. (2009). *On the
  Evolution of the Monetary Policy Transmission Mechanism*. **Journal of
  Economic Dynamics & Control** 33(4): 997–1017.
- Carter, C.K. & Kohn, R. (1994). *On Gibbs Sampling for State Space
  Models*. **Biometrika** 81(3): 541–553.
- Kim, S., Shephard, N., & Chib, S. (1998). *Stochastic Volatility:
  Likelihood Inference and Comparison with ARCH Models*. **Review of
  Economic Studies** 65(3): 361–393.
- Pesaran, H.H. & Shin, Y. (1998). *Generalized Impulse Response
  Analysis in Linear Multivariate Models*. **Economics Letters** 58(1):
  17–29.

------------------------------------------------------------------------

## Appendix: Mapping to functions

- **`prepare_from_df()`**: parses/aggregates dates at
  weekly/monthly/quarterly/annual/daily frequency and returns $Y$ and
  decimal‑year indexes.
- **`mbtvpvar()`**: orchestrates the sampler for $\beta_t,a_t,h_t$,
  computes medians, IRFs/FEVDs, and time‑varying FEVD paths.
- **Plot helpers**: `plot_vol()`, `plot_irfs()`, `mbtvpvar_irf()`,
  `plot_fevd()`, `mbtvpvar_fevd()`, and `mbtvpvar_fevdtm()`.

> Tip: set `irf_dates = NULL` to auto‑select well‑spaced dates for
> snapshot IRFs/FEVDs; use `fevd_method = "generalized"` for
> order‑invariant decompositions.
