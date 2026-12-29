## R CMD check results

### Local (`R CMD check --as-cran`)
- Windows 11 x64 (build 26300), R 4.5.0 (2025-04-11 ucrt), `gcc 14.3.0` (Rtools45)
- `0 errors | 0 warnings | 3 notes` (local environment only: unable to verify clock, `pandoc` not installed for `NEWS.md`, `V8` not installed for HTML math check).
- Compiled-code checks, S3 registration, PDF manual, and `testthat` (**191 passing assertions**) all returned `OK`.

### Win-Builder (`R-devel`)
- `R Under development (unstable) (2026-12-27 r91164 ucrt)`, Windows Server 2022 x64 (build 20348), `gcc 14.3.0`
- Checked: `2026-12-29 15:54:27 UTC`
- Log: `https://win-builder.r-project.org/vc31f8MmW05m/00check.log`
- `0 errors | 0 warnings | 1 note`
- Note:
  ```
  Possibly misspelled words in DESCRIPTION:
    Galarza (15:58)
    Lachos (16:18)
    Louzada (16:5)
  ```
  These are author surnames from the cited methodological paper: Galarza, Castro, Louzada, and Lachos (2020) `<doi:10.1007/s00362-018-0988-y>`. All compiled-code checks (`line endings`, `pragmas`, `compilation flags`, `stripping debug symbols`, `compiled code`), tests, PDF manual, and HTML manual returned `OK`.

## Reverse dependencies
- There are `0` CRAN reverse dependencies for `qrNLMM` (`tools::package_dependencies("qrNLMM", reverse = TRUE)`).

## Summary of changes in 4.1
- Added a zero-dependency pure-C99 RPN bytecode compiler/VM (`R/bytecode.R`, `src/init.c`, `src/qrnlmm_saem.c`) with exact MH (recording rejections), persistent warm-start parallel chains (`n.chains`, default `max(1, min(5, ceiling(50 / n)))`), prior-independence + adaptive RW mixture (frozen after Phase 1), simulated annealing floor ($\alpha = 0.95$), phase-aware early stopping, updated default `cp = 0.5`, and heavy-tailed multivariate $t_5$ `logveroIS()` (`MIS = 2000`).
- Fixed the spurious `2*` factor in `GG1_mean` and added `compile_grad_bytecode()` to evaluate exact symbolic partial derivatives at each MCMC draw $b_i^{(m)}$ inside C99 (raising 95% CI coverage on logistic NLMM simulations from 57–70% to **90–97%**).
- Added Pinheiro & Bates (`nlme`-style) formula interface `QRNLMM.formula()` supporting all 10 `stats::SS*` self-starting models and `predict(..., newdata = ...)`.
- Added S3 methods `print()`, `summary()`, `coef()`, `fitted()`, `residuals()`, `plot()`, `logLik()`, `AIC()`, `BIC()`, `extractAIC()`, and `nobs()`.
- Replaced `progress` with base `utils::txtProgressBar(..., style = 3)`, removed unused `progress`, `quantreg`, `psych`, and `lqr` imports, fixed `sigma -> sigmae`, `countall()`, `group.plot` ordering, added `Authors@R`, DOI, `NEWS.md`, `README.md`, and `testthat` (edition 3, 191 passing assertions).
