## R CMD check results

### Local (`R CMD check --as-cran`)
- Windows 11 x64 (build 26300), R 4.5.0 (2025-04-11 ucrt), `gcc 14.3.0` (Rtools45)
- `0 errors | 0 warnings | 3 notes` (local environment only: unable to verify clock, `pandoc` not installed for `NEWS.md`, `V8` not installed for HTML math check).
- Compiled code checks (`line endings`, `pragmas`, `compilation flags`, `compiled code`), S3 registration, PDF manual, and `testthat` (147 passing assertions) all returned `OK`.

### Win-Builder (`R-devel`)
- `R Under development (unstable) (2026-12-27 r91164 ucrt)`, Windows Server 2022 x64 (build 20348), `gcc 14.3.0`
- Checked: `2026-12-29 14:22:13 UTC`
- Log: `https://win-builder.r-project.org/YKoJ25ZteSEv/00check.log`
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
- Added a zero-dependency pure-C99 RPN bytecode compiler/VM and SAEM engine (`R/bytecode.R`, `src/init.c`, `src/qrnlmm_saem.c`) using registered `.Call` routines (`R_forceSymbols(dll, TRUE)`), reducing `Soybean` `SSlogis` (`MaxIter = 150`, `M = 20`) runtime from ~6.2 min (v4.0) to **1.03 s** (3 quantiles in **3.11 s**; `predict(..., y = ..., MC = 1000)` across 48 plots in **0.86 s**).
- Added Pinheiro & Bates (`nlme`-style) formula interface `QRNLMM.formula()` supporting all 10 `stats::SS*` self-starting models (`SSasymp`, `SSasympOff`, `SSasympOrig`, `SSbiexp`, `SSfol`, `SSfpl`, `SSgompertz`, `SSlogis`, `SSmicmen`, `SSweibull`) with automatic `stats::getInitial()` starting values and custom nonlinear formulas, while keeping `QRNLMM.default()` fully backward compatible.
- Extended `predict.QRNLMM()` with `newdata` support (preserving factor `xlev`), fixed the bug overwriting column 1 of covariate matrix `x`, and fixed character `groups` handling.
- Added S3 methods `print()`, `summary()`, `coef()`, `fitted()`, `residuals()`, `plot()` (`which = "convergence"` / `"quantiles"`), `logLik()`, `AIC()`, `BIC()`, `extractAIC()`, and `nobs()` for `"QRNLMM"` objects.
- Replaced `progress` bar usage with base `utils::txtProgressBar(..., style = 3)` and removed unused `progress`, `quantreg`, `psych`, and `lqr` imports.
- Fixed the `sigma` -> `sigmae` crash, generalized `countall()`/`countall2()` beyond 9 parameters, rewrote `logveroIS()` with log-sum-exp, added a `chi < 1e-8` numerical guard in `QSAEM_NL()`, and fixed `group.plot`/`group.lines`/`group.points` ordering.
- Added `Authors@R`, paper DOI (`<doi:10.1007/s00362-018-0988-y>`), `NEWS.md`, `README.md`, and a `testthat` (edition 3) test suite (147 passing assertions).
