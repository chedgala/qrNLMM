# qrNLMM: Quantile Regression for Nonlinear Mixed-Effects Models

`qrNLMM` fits quantile regression (QR) models for nonlinear mixed-effects models (NLMEMs) using the asymmetric Laplace distribution (ALD) and the Stochastic Approximation of the EM (SAEM) algorithm (Galarza, Castro, Louzada, and Lachos, 2020). Starting with version 4.1, nonlinear expressions and their symbolic partial derivatives are compiled to RPN bytecode and evaluated inside a zero-dependency **pure-C99 SAEM-MCMC VM** with exact Metropolis-Hastings, parallel persistent chains (`n.chains`), simulated annealing, and multivariate $t_5$ importance-sampling log-likelihood (`Soybean`, `MaxIter = 500`, `M = 20`, `cp = 0.5` runs in **~3.9 s**; `predict(..., y = ..., MC = 1000)` in **~0.3 s**). It supports both a familiar **Pinheiro & Bates (`nlme`-style) formula interface** (including all 10 `stats::SS*` self-starting models) and the classic `exprNL` interface, along with full S3 methods (`print`, `summary`, `coef`, `fitted`, `residuals`, `plot`, `predict`, `logLik`, `AIC`, `BIC`, `extractAIC`, `nobs`) and cross-platform console progress bars.

## Installation

```r
# From CRAN
install.packages("qrNLMM")

# Development version from GitHub
# install.packages("remotes")
remotes::install_github("chedgala/qrNLMM")
```

## Two Ways to Specify Models

1. **Pinheiro & Bates (`nlme`-style) formula interface (new in 4.1):**
   `QRNLMM(model, data, fixed, random, groups, start, ...)` — supports covariates, factors, interactions, automatic `stats::getInitial()` starting values for bare `SS*` models, and `predict(fit, newdata = ...)`.
2. **Classic `exprNL` interface (fully backward compatible):**
   `QRNLMM(y, x, groups, initial, exprNL, covar = NA, ...)` — uses indexed notation `fixed[i]`, `random[j]`, and `covar[k]`.

---

## Tutorial 1: Soybean Growth Data (`Soybean`)

The bundled `Soybean` dataset records average leaf weight (`weight`) over time (`Time`, days after planting) for 48 plots (`Plot`) across two soybean varieties (`Variety`: `"F"` = Forrest, `"P"` = Plant Introduction #416937).

```r
library(qrNLMM)
data(Soybean)

group.plot(
  x = Soybean$Time,
  y = Soybean$weight,
  groups = Soybean$Plot,
  type = "l",
  col = "gray60",
  xlab = "Time (days)",
  ylab = "Mean leaf weight (g)",
  main = "Soybean growth profiles"
)
```

### 1.1 Logistic growth using `nlme`-style formula + `SSlogis`

For bare `stats::SS*` models with intercept-only `fixed`, starting values are computed automatically via `stats::getInitial()` when `start` is omitted:

```r
set.seed(123)
fit_ss <- QRNLMM(
  weight ~ SSlogis(Time, Asym, xmid, scal),
  data   = Soybean,
  fixed  = Asym + xmid + scal ~ 1,
  random = Asym + xmid + scal ~ 1 | Plot,
  p      = 0.5,
  MaxIter = 200,
  M = 20
)
```

### 1.2 Adding a categorical covariate (`Variety`) on a nonlinear parameter

Factors and interactions in `fixed` are expanded automatically via `model.matrix()` — no manual dummy coding or `covar[1]` indices required:

```r
set.seed(123)
fit_cov <- QRNLMM(
  weight ~ Asym / (1 + exp((xmid - Time) / scal)),
  data   = Soybean,
  fixed  = list(Asym ~ Variety, xmid + scal ~ 1),
  random = Asym + xmid + scal ~ 1 | Plot,
  start  = c(18, 3, 54, 8),
  p      = c(0.25, 0.50, 0.75),
  MaxIter = 200,
  M = 20
)
```

### 1.3 Equivalent classic `exprNL` interface

```r
y <- Soybean$weight
x <- Soybean$Time
covar <- as.numeric(Soybean$Variety) - 1

exprNL <- expression(
  (fixed[1] + fixed[4] * covar[1] + random[1]) /
    (1 + exp(((fixed[2] + random[2]) - x) / (fixed[3] + random[3])))
)
initial <- c(max(y), 0.6 * max(y), 0.73 * max(y), 3)

set.seed(123)
fit_classic <- QRNLMM(
  y, x, Soybean$Plot, initial, exprNL,
  covar = covar, p = c(0.25, 0.50, 0.75), MaxIter = 200, M = 20
)
```

---

## Tutorial 2: HIV Viral Load Study (`HIV`)

The bundled `HIV` dataset contains longitudinal log10 viral load (`lgviral`) over follow-up days (`day`) for 46 patients (`ind`) with CD4 cell counts (`cd4`), modeled via the bi-exponential viral decay curve from Lachos et al. (2013):

```r
data(HIV)
hiv <- transform(HIV, day100 = day / 100, cd4_100 = cd4 / 100)

# Pinheiro & Bates formula interface
set.seed(42)
hiv_fit <- QRNLMM(
  lgviral ~ log(exp(p1) * exp(-p2 * day100) + exp(p3) * exp(-p4 * day100)) / log(10),
  data   = hiv,
  fixed  = list(p1 + p2 + p3 ~ 1, p4 ~ cd4_100),
  random = p1 + p2 + p3 + p4 ~ 1 | ind,
  start  = c(12, 31, 6, -2, 0.6),
  p      = 0.5,
  MaxIter = 300,
  M = 20
)
```

Equivalent classic `exprNL` call:

```r
expr_hiv <- paste0(
  "log(exp(fixed[1]+random[1])*exp(-(fixed[2]+random[2])*x) + ",
  "exp(fixed[3]+random[3])*exp(-(fixed[4]+random[4]+fixed[5]*covar[1])*x))/log(10)"
)

set.seed(42)
hiv_classic <- QRNLMM(
  y = hiv$lgviral, x = hiv$day100, groups = hiv$ind,
  initial = c(12, 31, 6, -2, 0.6), exprNL = expr_hiv, covar = hiv$cd4_100,
  p = 0.5, MaxIter = 300, M = 20
)
```

---

## Tutorial 3: Predictions with `predict.QRNLMM()`

`predict()` handles three prediction scenarios:

```r
# 1. Fitted values for the original dataset
fitted_df <- predict(fit_cov)
head(fitted_df)

# 2. Population curves for new data (no response y provided)
new_df <- data.frame(
  Time = rep(seq(14, 84, by = 14), 2),
  Plot = rep(c("NewF", "NewP"), each = 6),
  Variety = factor(rep(c("F", "P"), each = 6), levels = levels(Soybean$Variety))
)
pop_pred <- predict(fit_cov, newdata = new_df)
head(pop_pred)

# 3. Individual curves for new subjects when response y is observed
#    (draws random effects via Metropolis-Hastings)
sub <- Soybean[Soybean$Plot %in% levels(Soybean$Plot)[1:2], ]
ind_pred <- predict(fit_cov, newdata = sub, y = sub$weight, MC = 500)
head(ind_pred)
```

*(For models fitted via the classic `exprNL` interface, pass `x`, `groups`, and `covar` explicitly instead of `newdata`.)*

---

## Tutorial 4: Model Selection (`logLik`, `AIC`, `BIC`, `extractAIC`, `nobs`)

```r
nobs(fit_ss)
logLik(fit_ss)
extractAIC(fit_ss)
AIC(fit_ss)
BIC(fit_ss)

# Compare single-quantile models side by side
set.seed(123)
m1 <- QRNLMM(weight ~ SSlogis(Time, Asym, xmid, scal), data = Soybean,
             fixed = Asym + xmid + scal ~ 1, random = Asym ~ 1 | Plot,
             MaxIter = 100, show.convergence = FALSE, verbose = FALSE)
m2 <- QRNLMM(weight ~ SSlogis(Time, Asym, xmid, scal), data = Soybean,
             fixed = Asym + xmid + scal ~ 1, random = Asym + xmid + scal ~ 1 | Plot,
             MaxIter = 100, show.convergence = FALSE, verbose = FALSE)
AIC(m1, m2)
BIC(m1, m2)

# Multi-quantile objects return named vectors / lists / matrices
AIC(fit_cov)
BIC(fit_cov)
extractAIC(fit_cov)
logLik(fit_cov)
```

---

## Supported `stats::SS*` Self-Starting Models

When using `QRNLMM.formula()`, all 10 standard `stats` self-starting functions are automatically expanded into closed-form expressions for `stats::deriv()`:

| Function | Parameters | Closed Form |
| --- | --- | --- |
| `SSlogis(input, Asym, xmid, scal)` | `Asym`, `xmid`, `scal` | `Asym / (1 + exp((xmid - input) / scal))` |
| `SSasymp(input, Asym, R0, lrc)` | `Asym`, `R0`, `lrc` | `Asym + (R0 - Asym) * exp(-exp(lrc) * input)` |
| `SSasympOff(input, Asym, lrc, c0)` | `Asym`, `lrc`, `c0` | `Asym * (1 - exp(-exp(lrc) * (input - c0)))` |
| `SSasympOrig(input, Asym, lrc)` | `Asym`, `lrc` | `Asym * (1 - exp(-exp(lrc) * input))` |
| `SSbiexp(input, A1, lrc1, A2, lrc2)` | `A1`, `lrc1`, `A2`, `lrc2` | `A1 * exp(-exp(lrc1) * input) + A2 * exp(-exp(lrc2) * input)` |
| `SSfol(Dose, input, lKe, lKa, lCl)` | `lKe`, `lKa`, `lCl` | `Dose * exp(lKe + lKa - lCl) * (exp(-exp(lKe) * input) - exp(-exp(lKa) * input)) / (exp(lKa) - exp(lKe))` |
| `SSfpl(input, A, B, xmid, scal)` | `A`, `B`, `xmid`, `scal` | `A + (B - A) / (1 + exp((xmid - input) / scal))` |
| `SSgompertz(x, Asym, b2, b3)` | `Asym`, `b2`, `b3` | `Asym * exp(-b2 * b3^x)` |
| `SSmicmen(input, Vm, K)` | `Vm`, `K` | `(Vm * input) / (K + input)` |
| `SSweibull(x, Asym, Drop, lrc, pwr)` | `Asym`, `Drop`, `lrc`, `pwr` | `Asym - Drop * exp(-exp(lrc) * x^pwr)` |

## Notes & Scope

- **Single grouping factor:** `QRNLMM()` supports one level of grouping (e.g., `| Plot`). Multi-level nested grouping (`| a/b`) is not supported.
- **Random intercepts per parameter:** In `QRNLMM.formula()`, each nonlinear parameter may include a random intercept (`~ 1 | group`) and fixed-effect covariates via `fixed`. Variance/correlation structures from `nlme` (`pdDiag()`, `corAR1()`, `weights = varPower()`) are not implemented; `Psi` is an unstructured positive definite covariance matrix with independent ALD errors.
- **Cross-platform console progress:** Starting with `qrNLMM 4.1`, progress bars use base `utils::txtProgressBar()` with zero external progress/GUI dependencies.
- **Initial values:** Nonlinear models are sensitive to starting values; if SAEM reports a singular Hessian in `beta`, try better `start` / `initial` values or scale predictors to order 1.

## Citation

If you use `qrNLMM` in your research, please cite:

> Galarza, C. E., Castro, L. M., Louzada, F., & Lachos, V. H. (2020). Quantile regression for nonlinear mixed effects models: a likelihood based perspective. *Statistical Papers*, 61, 1281–1307. <https://doi.org/10.1007/s00362-018-0988-y>
