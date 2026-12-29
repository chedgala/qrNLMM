test_that("logLik, AIC, BIC, extractAIC, nobs work and no tcltk/progress are loaded", {
  set.seed(101)
  n <- 6; nj <- 4
  id <- factor(rep(seq_len(n), each = nj))
  x <- rep(seq(0, 1.5, length.out = nj), times = n)
  b <- rnorm(n, 0, 0.2)
  y <- (2 + b[as.integer(id)]) * exp(-0.5 * x) + rnorm(n * nj, 0, 0.15)
  sub <- data.frame(y = y, x = x, id = id)

  expr1 <- expression((fixed[1] + random[1]) * exp(-fixed[2] * x))
  expr2 <- expression((fixed[1] + random[1]) * exp(-(fixed[2] + random[2]) * x))

  set.seed(1)
  m1 <- QRNLMM(sub$y, sub$x, sub$id, c(2, 0.5), expr1,
               MaxIter = 2, M = 3, show.convergence = FALSE, verbose = FALSE)
  set.seed(2)
  m2 <- QRNLMM(sub$y, sub$x, sub$id, c(2, 0.5), expr2,
               Psi = diag(c(0.1, 0.05)),
               MaxIter = 2, M = 3, show.convergence = FALSE, verbose = FALSE)

  expect_false("tcltk" %in% loadedNamespaces())
  expect_false("progress" %in% loadedNamespaces())

  expect_equal(nobs(m1), nrow(sub))
  ll1 <- logLik(m1)
  expect_s3_class(ll1, "logLik")
  expect_equal(attr(ll1, "df"), 4)
  expect_equal(attr(ll1, "nobs"), nrow(sub))
  expect_equal(AIC(m1), as.numeric(m1$res$AIC), tolerance = 1e-8)
  expect_equal(BIC(m1), as.numeric(m1$res$BIC), tolerance = 1e-8)

  ea1 <- extractAIC(m1)
  expect_equal(names(ea1), c("edf", "AIC"))
  expect_equal(unname(ea1["edf"]), 4)
  expect_equal(unname(ea1["AIC"]), as.numeric(m1$res$AIC), tolerance = 1e-8)

  aic_tbl <- AIC(m1, m2)
  expect_s3_class(aic_tbl, "data.frame")
  expect_equal(aic_tbl$df, c(4, 6))
  bic_tbl <- BIC(m1, m2)
  expect_s3_class(bic_tbl, "data.frame")
  expect_equal(bic_tbl$df, c(4, 6))

  # Multi-quantile (including 4 quantiles to verify no progress bar overflow)
  pdf_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(pdf_file)
  on.exit({
    grDevices::dev.off()
    unlink(pdf_file)
  }, add = TRUE)

  set.seed(3)
  mm <- QRNLMM(sub$y, sub$x, sub$id, c(2, 0.5), expr1,
               p = c(0.2, 0.4, 0.6, 0.8),
               MaxIter = 2, M = 3, show.convergence = FALSE, verbose = FALSE)
  expect_false("tcltk" %in% loadedNamespaces())
  expect_false("progress" %in% loadedNamespaces())
  expect_equal(length(mm), 4L)
  expect_equal(nobs(mm), nrow(sub))
  expect_equal(names(AIC(mm)), c("p=0.2", "p=0.4", "p=0.6", "p=0.8"))
  expect_equal(names(BIC(mm)), c("p=0.2", "p=0.4", "p=0.6", "p=0.8"))
  expect_equal(dim(extractAIC(mm)), c(4L, 2L))
  expect_equal(length(logLik(mm)), 4L)
  expect_error(AIC(m1, mm), "multi-quantile")
  expect_error(BIC(m1, mm), "multi-quantile")
})

test_that("logveroIS stays finite on large clusters (log-sum-exp stability)", {
  set.seed(303)
  nj <- 300L
  x <- seq(0, 10, length.out = nj)
  nlmod <- function(x, fixed, random, covar = NA) (fixed[1] + random[1]) * exp(-fixed[2] * x)
  y <- nlmod(x, c(5, 0.1), 0) + rnorm(nj, 0, 0.5)
  ll <- qrNLMM:::logveroIS(
    beta = c(5, 0.1), sigmae = 0.5, D = matrix(0.2, 1, 1),
    y = y, x = x, covar = NA, nj = nj,
    bi = matrix(0, 1, 1), bibi = array(0.2, dim = c(1, 1, 1)),
    MIS = 100, n = 1, d = 2, q = 1, p = 0.5, n.covar = 0, nlmodel = nlmod
  )
  expect_true(is.finite(ll))
  expect_lt(ll, 0)
})
