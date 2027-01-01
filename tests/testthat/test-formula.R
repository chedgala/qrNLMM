test_that("all 10 stats::SS* expansions match stats::SS* numerically", {
  x <- c(0.5, 1.0, 2.0)
  cases <- list(
    list(expr = quote(SSlogis(x, Asym, xmid, scal)),
         env = list(x = x, Asym = 18, xmid = 1.2, scal = 0.4),
         ref = stats::SSlogis(x, 18, 1.2, 0.4)),
    list(expr = quote(SSasymp(x, Asym, R0, lrc)),
         env = list(x = x, Asym = 10, R0 = 2, lrc = -0.5),
         ref = stats::SSasymp(x, 10, 2, -0.5)),
    list(expr = quote(SSasympOff(x, Asym, lrc, c0)),
         env = list(x = x, Asym = 10, lrc = -0.3, c0 = 0.2),
         ref = stats::SSasympOff(x, 10, -0.3, 0.2)),
    list(expr = quote(SSasympOrig(x, Asym, lrc)),
         env = list(x = x, Asym = 10, lrc = -0.4),
         ref = stats::SSasympOrig(x, 10, -0.4)),
    list(expr = quote(SSbiexp(x, A1, lrc1, A2, lrc2)),
         env = list(x = x, A1 = 5, lrc1 = -0.2, A2 = 3, lrc2 = -1.1),
         ref = stats::SSbiexp(x, 5, -0.2, 3, -1.1)),
    list(expr = quote(SSfol(Dose, x, lKe, lKa, lCl)),
         env = list(Dose = c(4, 4, 4), x = x, lKe = -1.5, lKa = 0.2, lCl = -2.0),
         ref = stats::SSfol(c(4, 4, 4), x, -1.5, 0.2, -2.0)),
    list(expr = quote(SSfpl(x, A, B, xmid, scal)),
         env = list(x = x, A = 1, B = 10, xmid = 1.1, scal = 0.35),
         ref = stats::SSfpl(x, 1, 10, 1.1, 0.35)),
    list(expr = quote(SSgompertz(x, Asym, b2, b3)),
         env = list(x = x, Asym = 10, b2 = 1.5, b3 = 0.5),
         ref = stats::SSgompertz(x, 10, 1.5, 0.5)),
    list(expr = quote(SSmicmen(x, Vm, K)),
         env = list(x = x, Vm = 12, K = 0.8),
         ref = stats::SSmicmen(x, 12, 0.8)),
    list(expr = quote(SSweibull(x, Asym, Drop, lrc, pwr)),
         env = list(x = x, Asym = 10, Drop = 7, lrc = -0.5, pwr = 1.2),
         ref = stats::SSweibull(x, 10, 7, -0.5, 1.2))
  )

  for (cs in cases) {
    exp_res <- qrNLMM:::expand_ss_calls(cs$expr)
    got <- eval(exp_res$expr, envir = cs$env)
    expect_equal(as.numeric(got), as.numeric(cs$ref), tolerance = 1e-12)
  }
})

test_that("countall handles > 10 parameters", {
  s <- paste0("fixed[1]+fixed[12]+random[1]+random[11]+covar[1]+covar[13]")
  expect_equal(qrNLMM:::countall(s), c(2L, 2L, 2L))
  s2 <- paste0("fixed[1]+fixed[12]+random[1]+random[11]+covar[,1]+covar[,13]")
  expect_equal(qrNLMM:::countall2(s2), c(2L, 2L, 2L))
})

test_that("QRNLMM.formula matches QRNLMM.default and supports covariates, SSlogis, and newdata", {
  set.seed(606)
  n <- 6; nj <- 4
  id <- factor(rep(paste0("S", seq_len(n)), each = nj), levels = paste0("S", seq_len(n)))
  x <- rep(seq(0, 1.5, length.out = nj), times = n)
  grp <- factor(rep(c("A", "B"), each = (n * nj) / 2))
  b <- rnorm(n, 0, 0.2)
  y <- (2 + 0.5 * (grp == "B") + b[as.integer(id)]) * exp(-0.5 * x) + rnorm(n * nj, 0, 0.15)
  df <- data.frame(y = y, x = x, id = id, grp = grp)

  # 1. Explicit nonlinear formula vs default
  expr_def <- expression((fixed[1] + random[1]) * exp(-fixed[2] * x))
  set.seed(7)
  m_def <- QRNLMM(df$y, df$x, df$id, c(2, 0.5), expr_def,
                  Psi = 0.1, MaxIter = 2, M = 3, show.convergence = FALSE, verbose = FALSE)

  set.seed(7)
  m_fml <- QRNLMM(y ~ a * exp(-b * x), data = df,
                  fixed = a + b ~ 1, random = a ~ 1 | id,
                  start = c(b = 0.5, a = 2), # test named reordering
                  Psi = 0.1, MaxIter = 2, M = 3, show.convergence = FALSE, verbose = FALSE)
  expect_s3_class(m_fml, "QRNLMM")
  expect_equal(m_fml$res$beta, m_def$res$beta, tolerance = 1e-10)
  expect_equal(rownames(m_fml$res$table), c("a", "b"))
  expect_equal(rownames(m_fml$res$Psi), "a")

  # Named model= and formula= dispatch, random = ~ 1 | id, groups arg
  set.seed(7)
  m_named <- QRNLMM(model = y ~ a * exp(-b * x), data = df,
                    fixed = a + b ~ 1, random = a ~ 1, groups = "id",
                    start = c(2, 0.5), Psi = 0.1, MaxIter = 2, M = 3,
                    show.convergence = FALSE, verbose = FALSE)
  expect_equal(m_named$res$beta, m_def$res$beta, tolerance = 1e-10)

  # 2. Factor covariate on nonlinear parameter vs manual exprNL + covar
  expr_cov <- expression((fixed[1] + fixed[2] * covar[1] + random[1]) * exp(-fixed[3] * x))
  cov_mat <- as.numeric(df$grp == "B")
  set.seed(8)
  mc_def <- QRNLMM(df$y, df$x, df$id, c(2, 0.5, 0.5), expr_cov, covar = cov_mat,
                   Psi = 0.1, MaxIter = 2, M = 3, show.convergence = FALSE, verbose = FALSE)
  set.seed(8)
  mc_fml <- QRNLMM(y ~ a * exp(-b * x), data = df,
                   fixed = list(a ~ grp, b ~ 1), random = a ~ 1 | id,
                   start = c(2, 0.5, 0.5), Psi = 0.1, MaxIter = 2, M = 3,
                   show.convergence = FALSE, verbose = FALSE)
  expect_equal(mc_fml$res$beta, mc_def$res$beta, tolerance = 1e-10)
  expect_equal(rownames(mc_fml$res$table), c("a.(Intercept)", "a.grpB", "b"))

  # Unsorted interleaved rows match sorted rows
  df_int <- df[order(df$x, df$id), ]
  set.seed(8)
  mc_unsorted <- QRNLMM(y ~ a * exp(-b * x), data = df_int,
                        fixed = list(a ~ grp, b ~ 1), random = a ~ 1 | id,
                        start = c(2, 0.5, 0.5), Psi = 0.1, MaxIter = 2, M = 3,
                        show.convergence = FALSE, verbose = FALSE)
  expect_equal(mc_unsorted$res$beta, mc_fml$res$beta, tolerance = 1e-10)

  # predict(..., newdata) with single factor level (verifies xlev preservation)
  nd <- data.frame(x = c(0.2, 0.8), id = c("New1", "New1"), grp = factor(c("B", "B")))
  capture.output(pr <- predict(mc_fml, newdata = nd))
  expect_equal(dim(pr), c(2L, 1L))
  expect_true(all(is.finite(as.matrix(pr))))

  # Multi-quantile formula fit preserves length(mm) == length(p) and S3 methods
  pdf_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(pdf_file)
  on.exit({
    grDevices::dev.off()
    unlink(pdf_file)
  }, add = TRUE)

  set.seed(9)
  mm_fml <- QRNLMM(y ~ a * exp(-b * x), data = df,
                   fixed = list(a ~ grp, b ~ 1), random = a ~ 1 | id,
                   start = c(2, 0.5, 0.5), Psi = 0.1, p = c(0.25, 0.75),
                   MaxIter = 2, M = 3, show.convergence = FALSE, verbose = FALSE)
  expect_equal(length(mm_fml), 2L)
  expect_equal(names(AIC(mm_fml)), c("p=0.25", "p=0.75"))
  capture.output(pr_mm <- predict(mm_fml, newdata = nd))
  expect_equal(dim(pr_mm), c(2L, 2L))
  expect_true(all(is.finite(as.matrix(pr_mm))))

  # 3. Bare SSlogis with start = NULL (automatic stats::getInitial)
  t_ss <- rep(c(1, 2, 3, 4, 5), times = 4)
  id_ss <- factor(rep(paste0("G", 1:4), each = 5))
  set.seed(707)
  y_ss <- stats::SSlogis(t_ss, 10, 3, 0.7) + rnorm(length(t_ss), 0, 0.2)
  df_ss <- data.frame(y = y_ss, t = t_ss, id = id_ss)
  set.seed(10)
  m_ss <- suppressWarnings(
    QRNLMM(y ~ SSlogis(t, Asym, xmid, scal), data = df_ss,
           fixed = Asym + xmid + scal ~ 1, random = Asym ~ 1 | id,
           Psi = 0.1, MaxIter = 2, M = 3, show.convergence = FALSE, verbose = FALSE)
  )
  expect_s3_class(m_ss, "QRNLMM")
  expect_equal(rownames(m_ss$res$table), c("Asym", "xmid", "scal"))
  expect_true(all(is.finite(m_ss$res$beta)))
})

test_that("QRNLMM.formula rejects invalid specifications clearly", {
  df <- data.frame(y = c(2, 1.5, 1, 2.1, 1.4, 0.9), x = c(0, 1, 2, 0, 1, 2),
                   id = factor(c("A", "A", "A", "B", "B", "B")),
                   sub = factor(c(1, 1, 1, 2, 2, 2)))
  expect_error(
    QRNLMM(y ~ a * exp(-b * x), data = df, fixed = a + b ~ 1, random = a ~ 1 | id),
    "start"
  )
  expect_error(
    QRNLMM(y ~ a * exp(-b * x), data = df, fixed = a + b ~ 1,
           random = a ~ 1 | id / sub, start = c(2, 0.5)),
    "single grouping"
  )
  expect_error(
    QRNLMM(y ~ a * exp(-b * x), data = df, fixed = a + b ~ 1,
           random = a ~ x | id, start = c(2, 0.5)),
    "random intercepts"
  )
  expect_error(
    QRNLMM(y ~ a * exp(-b * x), data = df, fixed = a + b ~ 1,
           random = c ~ 1 | id, start = c(2, 0.5)),
    "not declared in 'fixed'"
  )
})
