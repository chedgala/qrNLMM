## R CMD check results

### Win-Builder (`R-devel`)
- `R Under development (unstable) (2026-12-27 r91164 ucrt)`, Windows Server 2022 x64 (build 20348)
- `0 errors | 0 warnings | 1 note`
- Note:
  ```
  Possibly misspelled words in DESCRIPTION:
    Galarza (15:58)
    Lachos (16:18)
    Louzada (16:5)
  ```
  These are author surnames from the cited methodological paper: Galarza, Lachos, and Louzada (2018) `<doi:10.1007/s00362-018-0988-y>`.

### Local (`R CMD check --as-cran`)
- Windows 11 x64 (build 26300), R 4.5.0 (2025-04-11 ucrt)
- `0 errors | 0 warnings | 2 notes` (local environment only: `pandoc` not installed for `NEWS.md`, `V8` not installed for HTML math check; none appear on Win-Builder).

## Reverse dependencies
- There are `0` CRAN reverse dependencies for `qrNLMM` (`tools::package_dependencies("qrNLMM", reverse = TRUE)`).

## Summary of changes in 4.1
- Added Pinheiro & Bates (`nlme`-style) S3 formula interface `QRNLMM.formula()` supporting all 10 `stats::SS*` self-starting models (`SSasymp`, `SSasympOff`, `SSasympOrig`, `SSbiexp`, `SSfol`, `SSfpl`, `SSgompertz`, `SSlogis`, `SSmicmen`, `SSweibull`) via `stats::getInitial()`, custom formulas, and `predict.QRNLMM(..., newdata = ...)` with factor level (`xlev`) preservation, keeping `QRNLMM.default()` fully backward compatible.
- Added S3 methods `logLik()`, `AIC()`, `BIC()`, `extractAIC()`, and `nobs()` for `"QRNLMM"` objects.
- Replaced `progress` progress bars with cross-platform console `utils::txtProgressBar(..., style = 3)` and removed unused `progress`, `quantreg`, and `psych` dependencies.
- Fixed `sigma` vs `sigmae` crash, `predict.QRNLMM()` column-1 overwrite bug and character `groups` handling, generalized `countall()`/`countall2()`, fixed `group.plot()`/`group.lines()`/`group.points()` ordering, rewrote `logveroIS()` with the log-sum-exp trick, added a `chi < 1e-8` numerical guard, and added thorough input validation (`R/validate.R`).
- Migrated `DESCRIPTION` to `Authors@R`, added the paper DOI `<doi:10.1007/s00362-018-0988-y>`, added `NEWS.md` and `README.md`, updated `man/*.Rd` manuals, and added a `testthat` (edition 3) test suite (92 passing assertions).
