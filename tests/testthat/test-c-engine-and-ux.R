test_that("Bytecode VM matches R evaluation across all 10 SS* models and covariates", {
  cat_list <- qrNLMM:::ss_catalog()
  x <- seq(0.5, 5.0, length.out = 8)
  covar <- cbind(rep(2.0, 8), seq(0, 1, length.out = 8))

  for (nm in names(cat_list)) {
    spec <- cat_list[[nm]]
    expanded <- spec$expr
    vars <- all.vars(expanded)
    pnames <- setdiff(vars, c(spec$input, "Dose"))
    d <- length(pnames)
    q <- min(2L, d)
    extra <- intersect(vars, "Dose")
    nc <- length(extra)

    ast_map <- list()
    ast_map[[spec$input]] <- as.name("x")
    if (nc == 1L) ast_map[["Dose"]] <- str2lang("covar[1]")
    for (i in seq_len(d)) {
      if (i <= q) {
        ast_map[[pnames[i]]] <- str2lang(paste0("(fixed[", i, "]+random[", i, "])"))
      } else {
        ast_map[[pnames[i]]] <- str2lang(paste0("fixed[", i, "]"))
      }
    }
    expr_chr <- paste(deparse(qrNLMM:::substitute_ast(expanded, ast_map), width.cutoff = 500L), collapse = " ")

    # Pick domain-safe positive parameter values
    fixed <- switch(nm,
      SSlogis     = c(20, 3, 1.2),
      SSasymp     = c(20, 2, -0.5),
      SSasympOff  = c(20, -0.5, 0.2),
      SSasympOrig = c(20, -0.5),
      SSbiexp     = c(10, -0.5, 5, -1.2),
      SSfol       = c(-1.5, 0.2, -1.0),
      SSfpl       = c(1, 20, 3, 1.2),
      SSgompertz  = c(20, 1.5, 0.6),
      SSmicmen    = c(15, 2),
      SSweibull   = c(20, 15, -0.5, 1.2)
    )
    random <- rep(0.05, q)

    bc <- qrNLMM:::compile_exprNL_bytecode(expr_chr, d = d, q = q, nc = nc)
    expect_false(is.null(bc), info = nm)

    cov_c <- if (nc > 0L) matrix(covar[, seq_len(nc), drop = FALSE], nrow = 8, ncol = nc) else numeric(0L)
    c_val <- .Call(qrNLMM:::C_qrnlmm_eval_bc, as.double(x), as.double(fixed), as.double(random),
                   cov_c, as.integer(nc), bc$ops, bc$args, bc$consts)

    expr_r <- if (nc > 0L) gsub("covar\\[", "covar[,", expr_chr) else expr_chr
    r_fn <- eval(parse(text = paste0("function(x, fixed, random, covar = NA) { ", expr_r, " }")))
    r_val <- if (nc > 0L) r_fn(x, fixed, random, cov_c) else r_fn(x, fixed, random)

    expect_equal(c_val, as.numeric(r_val), tolerance = 1e-12, info = nm)
  }
})

test_that("Bytecode VM matches R across all supported math functions", {
  x <- c(0.15, 0.3, 0.5, 0.7)
  fixed <- c(1.2, 2.5)
  random <- c(0.1)
  exprs <- c(
    "exp(fixed[1] * x + random[1])",
    "log(fixed[2] + x) + log(fixed[2] + x, 2)",
    "sinh(x) + cosh(x) + sqrt(fixed[1] + x)",
    "pnorm(x) + dnorm(fixed[1] * x)",
    "asin(x) + acos(x) + atan(fixed[2] * x)",
    "lgamma(fixed[2] + x) + digamma(fixed[2] + x) + trigamma(fixed[2] + x)",
    "psigamma(fixed[2] + x) + psigamma(fixed[2] + x, 2)",
    "sin(x) + cos(x) + tan(x) + gamma(fixed[2] + x)",
    "-fixed[1] + (+fixed[2]) * (x ^ 1.5)"
  )
  for (ex in exprs) {
    bc <- qrNLMM:::compile_exprNL_bytecode(ex, d = 2L, q = 1L, nc = 0L)
    expect_false(is.null(bc), info = ex)
    c_val <- .Call(qrNLMM:::C_qrnlmm_eval_bc, as.double(x), as.double(fixed), as.double(random),
                   numeric(0L), 0L, bc$ops, bc$args, bc$consts)
    r_fn <- eval(parse(text = paste0("function(x, fixed, random) { ", ex, " }")))
    expect_equal(c_val, as.numeric(r_fn(x, fixed, random)), tolerance = 1e-12, info = ex)
  }
})

test_that("QRNLMM S3 UX methods and C-accelerated predict work cleanly", {
  data(Soybean, package = "qrNLMM")
  set.seed(123)
  m1 <- QRNLMM(
    weight ~ SSlogis(Time, Asym, xmid, scal),
    data = Soybean,
    fixed = Asym + xmid + scal ~ 1,
    random = Asym + xmid + scal ~ 1 | Plot,
    p = 0.5, MaxIter = 15, M = 10,
    show.convergence = FALSE, verbose = FALSE
  )

  expect_output(print(m1), "Quantile Regression for Nonlinear Mixed-Effects Model")
  sm <- summary(m1)
  expect_s3_class(sm, "summary.QRNLMM")
  expect_output(print(sm), "Random effects Variance-Covariance Matrix")

  cf <- coef(m1)
  expect_length(cf, 3L)
  expect_equal(names(cf), c("Asym", "xmid", "scal"))
  expect_equal(length(fitted(m1)), nrow(Soybean))
  expect_equal(length(residuals(m1)), nrow(Soybean))

  # Individual-level prediction via C bytecode MHbi3
  sub_p <- Soybean[Soybean$Plot %in% levels(Soybean$Plot)[1:2], ]
  capture.output(
    pred_ind <- predict(m1, x = sub_p$Time, groups = sub_p$Plot, y = sub_p$weight, MC = 100)
  )
  expect_equal(dim(pred_ind), c(nrow(sub_p), 1L))
  expect_true(all(is.finite(pred_ind[[1]])))

  pdf_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(pdf_file)
  on.exit({
    if (grDevices::dev.cur() > 1L) grDevices::dev.off()
    unlink(pdf_file)
  }, add = TRUE)

  set.seed(456)
  mm <- QRNLMM(
    weight ~ SSlogis(Time, Asym, xmid, scal),
    data = Soybean,
    fixed = Asym + xmid + scal ~ 1,
    random = Asym + xmid + scal ~ 1 | Plot,
    p = c(0.25, 0.5, 0.75), MaxIter = 5, M = 8,
    show.convergence = FALSE, verbose = FALSE
  )
  expect_output(print(mm), "Quantiles: 0.25, 0.50, 0.75")
  expect_output(print(summary(mm)), "Quantile p = 0.75")
  expect_equal(dim(coef(mm)), c(3L, 3L))
  expect_equal(dim(fitted(mm)), c(nrow(Soybean), 3L))
  expect_equal(dim(residuals(mm)), c(nrow(Soybean), 3L))
  expect_invisible(plot(m1, which = "convergence"))
  expect_invisible(plot(mm, which = "quantiles"))
  expect_invisible(plot(mm, which = "convergence"))
})
