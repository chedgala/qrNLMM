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

test_that("Gradient bytecode matches stats::deriv across all 10 SS* models and n.chains works", {
  cat_list <- qrNLMM:::ss_catalog()
  x <- seq(0.5, 5.0, length.out = 6)
  covar <- matrix(2.0, nrow = 6, ncol = 1)

  for (nm in names(cat_list)) {
    spec <- cat_list[[nm]]
    expanded <- spec$expr
    vars <- all.vars(expanded)
    pnames <- setdiff(vars, c(spec$input, "Dose"))
    d <- length(pnames)
    q <- min(2L, d)
    nc <- length(intersect(vars, "Dose"))

    ast_map <- list()
    ast_map[[spec$input]] <- as.name("x")
    if (nc == 1L) ast_map[["Dose"]] <- str2lang("covar[1]")
    for (i in seq_len(d)) {
      ast_map[[pnames[i]]] <- str2lang(
        if (i <= q) paste0("(fixed[", i, "]+random[", i, "])") else paste0("fixed[", i, "]")
      )
    }
    expr_chr <- paste(deparse(qrNLMM:::substitute_ast(expanded, ast_map), width.cutoff = 500L), collapse = " ")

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

    gbc <- qrNLMM:::compile_grad_bytecode(expr_chr, d = d, q = q, nc = nc)
    expect_false(is.null(gbc), info = nm)

    # Compare against stats::deriv evaluated at random = 0.05
    exprFX <- gsub("\\]|\\[", "", expr_chr)
    p1 <- paste0("\"fixed", seq_len(d), "\"", collapse = ",")
    p2 <- paste0("fixed", seq_len(d), collapse = ",")
    pA <- if (nc > 0L) "covar1" else ""
    p4 <- if (nc == 0L) paste("x", p2, sep = ",") else paste("x", p2, pA, sep = ",")
    p5 <- paste0("random", seq_len(q), collapse = ",")
    dd <- eval(parse(text = paste0("deriv(~", exprFX, ",c(", p1, "),function(", p4, ",", p5, "){})")))
    args_call <- c(list(x), as.list(fixed), if (nc > 0L) list(covar[, 1]) else list(), as.list(random))
    g_ref <- attr(do.call(dd, args_call), "gradient")

    cov_c <- if (nc > 0L) covar else numeric(0L)
    for (r in seq_len(d)) {
      os <- gbc$op_starts[r] + 1L
      oe <- gbc$op_starts[r + 1L]
      cs <- gbc$const_starts[r] + 1L
      ce <- gbc$const_starts[r + 1L]
      c_sub <- if (ce >= cs) gbc$consts[cs:ce] else numeric(0L)
      g_c <- .Call(qrNLMM:::C_qrnlmm_eval_bc, as.double(x), as.double(fixed), as.double(random),
                   cov_c, as.integer(nc), gbc$ops[os:oe], gbc$args[os:oe], c_sub)
      expect_equal(g_c, as.numeric(g_ref[, r]), tolerance = 1e-11, info = paste(nm, "d=", r))
    }
  }

  data(Soybean, package = "qrNLMM")
  expect_error(
    QRNLMM(weight ~ SSlogis(Time, Asym, xmid, scal), data = Soybean,
           fixed = Asym + xmid + scal ~ 1, random = Asym + xmid + scal ~ 1 | Plot,
           n.chains = 0, show.convergence = FALSE, verbose = FALSE),
    "n.chains"
  )
  set.seed(11)
  fit2 <- QRNLMM(weight ~ SSlogis(Time, Asym, xmid, scal), data = Soybean,
                 fixed = Asym + xmid + scal ~ 1, random = Asym + xmid + scal ~ 1 | Plot,
                 MaxIter = 20, M = 10, n.chains = 3,
                 show.convergence = FALSE, verbose = FALSE)
  expect_equal(fit2$res$n.chains, 3L)
  expect_true(is.finite(fit2$res$loglik))
})

test_that("Column-equilibrated SVD SE computation handles scaling, Soybean p=0.50, and singular fits", {
  se_fn <- qrNLMM:::.compute_se_from_scores

  # 1. Exact parity with solve(crossprod(V)) on a well-conditioned matrix
  set.seed(42)
  V_ok <- matrix(rnorm(60 * 4), nrow = 60, ncol = 4)
  ref_se <- sqrt(diag(solve(crossprod(V_ok))))
  expect_equal(se_fn(V_ok), ref_se, tolerance = 1e-12)

  # 2. Badly scaled columns where crossprod(V) is computationally singular
  scales <- c(1, 1, 1e4, 1e9)
  V_bad <- sweep(V_ok, 2L, scales, "*")
  expect_error(solve(crossprod(V_bad)))
  expect_equal(se_fn(V_bad), ref_se / scales, tolerance = 1e-10)

  # 3. Genuinely singular / invalid matrices return NA_real_ (never 1)
  expect_true(all(is.na(se_fn(V_ok[1:3, , drop = FALSE]))))
  V_zero <- V_ok; V_zero[, 2L] <- 0
  expect_true(all(is.na(se_fn(V_zero))))
  V_col <- cbind(V_ok[, 1:3], 2 * V_ok[, 1L])
  expect_true(all(is.na(se_fn(V_col))))
  V_inf <- V_ok; V_inf[1L, 1L] <- Inf
  expect_true(all(is.na(se_fn(V_inf))))

  # 4. Soybean p = 0.50 (both unadjusted and with Variety covariate) yields real SEs, not 1
  data(Soybean, package = "qrNLMM")
  set.seed(123)
  fit_sb <- QRNLMM(
    weight ~ SSlogis(Time, Asym, xmid, scal),
    data = Soybean,
    fixed = Asym + xmid + scal ~ 1,
    random = Asym + xmid + scal ~ 1 | Plot,
    p = 0.50, MaxIter = 120, M = 10,
    show.convergence = FALSE, verbose = FALSE
  )
  expect_true(all(is.finite(fit_sb$res$SE) & fit_sb$res$SE > 0))
  expect_false(any(fit_sb$res$SE == 1))
  expect_true(all(fit_sb$res$SE[1:3] > 0.05 & fit_sb$res$SE[1:3] < 5.0))

  set.seed(123)
  fit_cov <- QRNLMM(
    weight ~ Asym / (1 + exp((xmid - Time) / scal)),
    data = Soybean,
    fixed = list(Asym ~ Variety, xmid + scal ~ 1),
    random = Asym + xmid + scal ~ 1 | Plot,
    start = c(18, 3, 54, 8),
    p = 0.50, MaxIter = 120, M = 10,
    show.convergence = FALSE, verbose = FALSE
  )
  expect_true(all(is.finite(fit_cov$res$SE) & fit_cov$res$SE > 0))
  expect_false(any(fit_cov$res$SE == 1))

  # 5. Rank-deficient fit (n = 4 < npar = 10) warns and returns NA SEs cleanly
  sub4 <- Soybean[Soybean$Plot %in% levels(Soybean$Plot)[1:4], ]
  sub4$Plot <- droplevels(sub4$Plot)
  expect_warning(
    fit_sing <- QRNLMM(
      weight ~ SSlogis(Time, Asym, xmid, scal),
      data = sub4,
      fixed = Asym + xmid + scal ~ 1,
      random = Asym + xmid + scal ~ 1 | Plot,
      p = 0.50, MaxIter = 5, M = 5,
      show.convergence = FALSE, verbose = FALSE
    ),
    "standard errors"
  )
  expect_true(all(is.na(fit_sing$res$SE)))
  expect_output(print(fit_sing), "Quantile Regression")
  expect_output(print(summary(fit_sing)), "NA")

  pdf_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(pdf_file)
  on.exit({
    if (grDevices::dev.cur() > 1L) grDevices::dev.off()
    unlink(pdf_file)
  }, add = TRUE)
  suppressWarnings(expect_warning(
    mm_sing <- QRNLMM(
      weight ~ SSlogis(Time, Asym, xmid, scal),
      data = sub4,
      fixed = Asym + xmid + scal ~ 1,
      random = Asym + xmid + scal ~ 1 | Plot,
      p = c(0.25, 0.50, 0.75), MaxIter = 5, M = 5,
      show.convergence = FALSE, verbose = FALSE
    ),
    "standard errors"
  ))
  expect_true(all(is.na(mm_sing[[1]]$res$SE)))
  expect_invisible(plot(mm_sing, which = "quantiles"))
})
