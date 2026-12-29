make_soy_sub <- function(n_plots = 6) {
  data(Soybean, package = "qrNLMM")
  keep <- unique(Soybean$Plot)[seq_len(n_plots)]
  sub <- Soybean[Soybean$Plot %in% keep, ]
  sub$Plot <- droplevels(sub$Plot)
  sub
}

test_that("validate_qrnlmm_inputs checks Psi, sigma, beta, covar, p, and NAs", {
  sub <- make_soy_sub()
  exprNL <- expression((fixed[1] + random[1]) /
                       (1 + exp(((fixed[2] + random[2]) - x) / (fixed[3] + random[3]))))
  exprNL_cov <- expression((fixed[1] + fixed[4] * covar[1] + random[1]) /
                           (1 + exp(((fixed[2] + random[2]) - x) / (fixed[3] + random[3]))))
  init <- c(max(sub$weight), 0.6 * max(sub$weight), 0.73 * max(sub$weight))
  init_cov <- c(init, 3)
  cov_vec <- as.numeric(sub$Variety) - 1

  # Valid Psi 3x3
  v <- qrNLMM:::validate_qrnlmm_inputs(
    sub$weight, sub$Time, sub$Plot, init, exprNL,
    Psi = diag(c(2, 1, 0.5))
  )
  expect_true(is.matrix(v$Psi))
  expect_equal(dim(v$Psi), c(3L, 3L))

  # Valid scalar Psi for q == 1
  expr1 <- expression((fixed[1] + random[1]) * exp(-fixed[2] * x))
  v1 <- qrNLMM:::validate_qrnlmm_inputs(
    sub$weight, sub$Time, sub$Plot, c(10, 0.05), expr1, Psi = 0.5
  )
  expect_equal(dim(v1$Psi), c(1L, 1L))

  # Non-symmetric and negative-definite Psi rejected
  expect_error(
    qrNLMM:::validate_qrnlmm_inputs(
      sub$weight, sub$Time, sub$Plot, init, exprNL,
      Psi = matrix(c(1, 0.5, 0, 0.1, 1, 0, 0, 0, 1), 3, 3)
    ),
    "symmetric"
  )
  expr2 <- expression((fixed[1] + random[1]) * exp(-(fixed[2] + random[2]) * x))
  neg_def <- matrix(c(-2, 0, 0, -1), 2, 2)
  expect_gt(det(neg_def), 0)
  expect_error(
    qrNLMM:::validate_qrnlmm_inputs(
      sub$weight, sub$Time, sub$Plot, c(10, 0.05), expr2, Psi = neg_def
    ),
    "positive definite"
  )

  # Matrix/vector covar validated cleanly (no R >= 4.2 length > 1 error)
  vc <- qrNLMM:::validate_qrnlmm_inputs(
    sub$weight, sub$Time, sub$Plot, init_cov, exprNL_cov, covar = cov_vec
  )
  expect_equal(ncol(vc$covar), 1L)
  expect_error(
    qrNLMM:::validate_qrnlmm_inputs(
      sub$weight, sub$Time, sub$Plot, init_cov, exprNL_cov, covar = cov_vec[-1]
    ),
    "rows"
  )
  cov_na <- cov_vec; cov_na[2] <- NA
  expect_error(
    qrNLMM:::validate_qrnlmm_inputs(
      sub$weight, sub$Time, sub$Plot, init_cov, exprNL_cov, covar = cov_na
    ),
    "NA"
  )

  # Strict (0, 1) bounds for p
  expect_error(
    qrNLMM:::validate_qrnlmm_inputs(sub$weight, sub$Time, sub$Plot, init, exprNL, p = 0),
    "p must"
  )
  expect_error(
    qrNLMM:::validate_qrnlmm_inputs(sub$weight, sub$Time, sub$Plot, init, exprNL, p = 1),
    "p must"
  )
  expect_error(
    qrNLMM:::validate_qrnlmm_inputs(sub$weight, sub$Time, sub$Plot, init, exprNL, p = c(0.25, 1)),
    "p vector"
  )

  # NA checks on y, x, groups
  y_na <- sub$weight; y_na[1] <- NA
  x_na <- sub$Time; x_na[2] <- NA
  g_na <- sub$Plot; g_na[3] <- NA
  expect_error(qrNLMM:::validate_qrnlmm_inputs(y_na, sub$Time, sub$Plot, init, exprNL), "NA")
  expect_error(qrNLMM:::validate_qrnlmm_inputs(sub$weight, x_na, sub$Plot, init, exprNL), "NA")
  expect_error(qrNLMM:::validate_qrnlmm_inputs(sub$weight, sub$Time, g_na, init, exprNL), "NA")
})

test_that("QRNLMM handles user-supplied sigma without crashing (regression)", {
  set.seed(404)
  n <- 6; nj <- 4
  id <- factor(rep(seq_len(n), each = nj))
  x <- rep(seq(0, 1.5, length.out = nj), times = n)
  b <- rnorm(n, 0, 0.2)
  y <- (2 + b[as.integer(id)]) * exp(-0.5 * x) + rnorm(n * nj, 0, 0.15)
  exprNL <- expression((fixed[1] + random[1]) * exp(-fixed[2] * x))
  init <- c(2, 0.5)

  set.seed(11)
  m_sig <- QRNLMM(y, x, id, init, exprNL,
                  sigma = 0.2, MaxIter = 2, M = 3,
                  show.convergence = FALSE, verbose = FALSE)
  expect_s3_class(m_sig, "QRNLMM")
  expect_true(all(is.finite(m_sig$res$beta)))
  expect_true(is.finite(m_sig$res$sigma))

  # Both beta and sigma supplied
  set.seed(12)
  m_bs <- QRNLMM(y, x, id, init, exprNL,
                 beta = init, sigma = 0.2, Psi = 0.1,
                 MaxIter = 2, M = 3, show.convergence = FALSE, verbose = FALSE)
  expect_s3_class(m_bs, "QRNLMM")
  expect_equal(dim(m_bs$res$Psi), c(1L, 1L))
  expect_true(all(is.finite(m_bs$res$beta)))
})
