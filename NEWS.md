# qrNLMM 4.1

## New Features
- Added a Pinheiro & Bates (`nlme::nlme`-style) S3 formula interface
  `QRNLMM.formula(model, data, fixed, random, groups, start, subset, na.action, ...)`
  that translates nonlinear formulas, parameter-level covariates (including
  factors and interactions via `model.matrix()`), and all 10 `stats::SS*`
  self-starting models (`SSlogis`, `SSasymp`, `SSasympOff`, `SSasympOrig`,
  `SSbiexp`, `SSfol`, `SSfpl`, `SSgompertz`, `SSmicmen`, `SSweibull`) into
  `exprNL`, with automatic `stats::getInitial()` starting values when
  applicable, while keeping `QRNLMM.default(..., exprNL)` 100% backward
  compatible.
- Added `newdata` support to `predict.QRNLMM()` for models fitted via
  `QRNLMM.formula()` (preserving factor levels via stored `xlev`).
- Generalized `countall()` and `countall2()` via regex to remove the previous
  10-parameter cap.
- Added S3 methods `print()`, `summary()`, `coef()`, `fitted()`, `residuals()`, `plot()` (`which = "convergence"` or `"quantiles"`), `logLik()`, `AIC()`, `BIC()`, `extractAIC()`, and `nobs()` for `"QRNLMM"` objects (supporting single-quantile fits, multi-quantile fits, and multi-model comparisons via `AIC(m1, m2)` and `BIC(m1, m2)`).
- Added a `testthat` (edition 3) test suite (147 passing assertions) covering input validation, C99 bytecode VM parity across all 10 `stats::SS*` models and 18 mathematical functions, S3 UX and information-criterion methods, log-space likelihood stability, and all three `predict.QRNLMM()` scenarios.

## Bug Fixes & Numerical Improvements
- **Fixed spurious `SE = 1` fallback on ill-conditioned empirical information matrices:** Replaced `sqrt(diag(tryCatch(solve(tcrossprod(V)), error = function(e) diag(npar))))` in `QSAEM_NL()` with `.compute_se_from_scores()` using column-equilibrated SVD on the score matrix `V` (avoiding squaring the condition number when random-effect variance components are small, as on `Soybean` at `p = 0.10, 0.25, 0.50`). When the score matrix is genuinely rank-deficient or singular, standard errors now return `NA_real_` with a warning instead of fabricating `1`, and multi-quantile CI plotting (`QRNLMM()` and `plot.QRNLMM(..., which = "quantiles")`) safely handles `NA` standard errors.
- **Fixed score scaling & draw-level gradient evaluation + SAEM-MCMC & $t_5$ `logveroIS()` in pure C99:** Removed a spurious factor of `2*` in `GG1_mean` (which halved fixed-effect SEs and caused 2× Newton-Raphson overshoot), added `compile_grad_bytecode()` to evaluate exact symbolic partial derivatives $\nabla_\beta \mu(x_{ij}, \beta, b_i^{(m)})$ at each MCMC draw inside C99 (falling back gracefully to `stats::deriv()` when needed), upgraded the MCMC kernel to record rejections with persistent warm-start parallel chains (`n.chains`, defaulting to `max(1, min(5, ceiling(50 / n)))`), prior-independence + adaptive RW (frozen after Phase 1), simulated annealing floor ($\alpha = 0.95$), phase-aware early stopping, updated default `cp = 0.5`, and moved `logveroIS()` into C99 with a multivariate Student-$t_5$ proposal (`MIS = 2000`). In a 30-replicate logistic NLMM simulation study, fixed-effect 95% CI coverage jumped from 57–70% to **87–97%**, `scal` RMSE dropped 27%, and $\Psi_{33}$ bias was cut in half.
- **Pure-C99 RPN bytecode VM & SAEM engine (~360x faster than v4.0, zero new dependencies):** Added `R/bytecode.R`, `src/init.c`, and `src/qrnlmm_saem.c` to compile `exprNL` expressions into Reverse Polish Notation (RPN) bytecode and execute the entire Metropolis-Hastings sampler, SAEM E-step, and individual-level `predict.QRNLMM(..., y = ...)` inside registered native C99 routines with zero R callbacks (automatically falling back to branchless pure R for unsupported constructs). Replaced `ifelse()` check-loss calls with `r * (p - (r < 0))` in the R fallback and `logveroIS()`, hoisted `MElim(q) %*% kronecker(invD, invD)` and vectorized `do.call(dd, ...)` gradients per outer iteration, and dropped the unused `lqr` import. On `Soybean` (`n = 48`, `N = 412`, `MaxIter = 150`, `M = 20`), runtime dropped from ~6.2 min (v4.0) → 6.8 s (pure-R vectorized) → **1.03 s (C99 bytecode VM)**; covariate models run in **1.29 s**, 3 quantiles (`c(0.25, 0.5, 0.75)`) in **3.11 s**, and `predict(..., y = ..., MC = 1000)` across all 48 plots in **0.86 s**.
- Fixed a crash when a user supplied an initial `sigma` value (`sigmae` was
  never assigned in either the single- or multi-quantile branch).
- Fixed a silent bug in `predict.QRNLMM()` where multi-quantile population
  predictions without covariates (`nc == 0, nquant > 1, is.null(y)`) overwrote
  column 1 instead of column `k`, leaving columns `2..K` as `NA`.
- Fixed `predict.QRNLMM()` failing on character `groups` identifiers (replaced
  `as.numeric(groups)` with `factor(groups, levels = unique(groups))`), handled
  `q == 1` matrix coercion for `weights`, and passed `cov1 = NULL` when
  `nc == 0`.
- Replaced the external `progress` package dependency with base
  `utils::txtProgressBar(..., style = 3)` in `QSAEM_NL()` and
  `predict.QRNLMM()`, and clean console quantile headers in `QRNLMM()` (also
  fixing the `pb2$tick(k - 1)` overflow bug for 4 or more quantiles).
- Centralized input validation in `R/validate.R`: fixed broken `NA` checks on
  `x`, fixed `is.na(covar) == FALSE` length > 1 errors on matrix covariates in
  R >= 4.2, enforced strict `(0, 1)` bounds on `p` (preventing division by zero
  at `p = 0` or `p = 1`), and validated `Psi` for symmetry, positive definiteness
  (via eigenvalues), and scalar input when `q == 1`.
- Rewrote `logveroIS()` in log-space using the log-sum-exp trick to prevent
  `-Inf` log-likelihood/AIC/BIC underflow on large clusters and speed up
  evaluation.
- Guarded near-zero residuals (`chi < 1e-8`) in `QSAEM_NL()` instead of
  `1e-100`, initialized `cov1 <- NULL` safely when `n.covar == 0`, and kept
  `SAEM_bi` as a matrix when `q == 1`.
- Fixed `group.plot()`, `group.lines()`, and `group.points()` group-size
  ordering to match `unique(groups)` order.
- Guarded `par()` changes inside plotting blocks only (avoiding blank
  `Rplots.pdf` when `show.convergence = FALSE`), used the requested `CI` level
  in the multi-quantile plot title, guarded `readline()` with `interactive()`,
  and fixed duplicate `return(resp)}` printout.

## Packaging & Hygiene
- Synced repository from outdated GitHub v2.2 to CRAN v4.0 base prior to v4.1.
- Added the paper DOI (`<doi:10.1007/s00362-018-0988-y>`) and fixed a typo in
  `DESCRIPTION`.
- Removed unused dependencies (`quantreg`, `psych`, `progress`), dead files
  (`box_reg.rds`, `MD5`, `build/`), and unused functions (`readkey()`,
  `sqrtm()`, `logveroMC()`, `countCharOccurrences()`).
- Added `.gitignore` and `.Rbuildignore`, and cleaned `man/QRNLMM.Rd` and
  `man/qrNLMM-package.Rd`.
