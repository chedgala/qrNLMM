QRNLMM <- function(y, ...) {
  if (missing(y)) {
    mc <- match.call()
    if (!is.null(mc$model)) {
      mc[[1L]] <- QRNLMM.formula
      return(eval(mc, parent.frame()))
    }
    if (!is.null(mc$formula)) {
      names(mc)[names(mc) == "formula"] <- "model"
      mc[[1L]] <- QRNLMM.formula
      return(eval(mc, parent.frame()))
    }
  }
  UseMethod("QRNLMM")
}

QRNLMM.default <- function(y, x, groups, initial, exprNL, covar = NA, p = 0.5,
                           precision = 0.0001, MaxIter = 500, M = 20, cp = 0.5,
                           beta = NA, sigma = NA, Psi = NA,
                           show.convergence = TRUE, CI = 95,
                           verbose = TRUE, n.chains = NULL, ...) {
  val <- validate_qrnlmm_inputs(
    y = y, x = x, groups = groups, initial = initial, exprNL = exprNL,
    covar = covar, p = p, precision = precision, MaxIter = MaxIter, M = M,
    cp = cp, beta = beta, sigma = sigma, Psi = Psi,
    show.convergence = show.convergence, CI = CI, verbose = verbose,
    n.chains = n.chains
  )

  y <- val$y
  x <- val$x
  nj <- val$nj
  initial <- val$initial
  exprNL0 <- val$expr_chr
  covar <- val$covar
  p <- val$p
  d <- val$d
  q <- val$q
  nc <- val$nc
  beta_init <- val$beta
  sigma_init <- val$sigma
  Psi_init <- val$Psi

  n_obs <- length(y)
  ndiag <- (q * (1L + q)) %/% 2L
  npar <- d + 1L + ndiag
  namesz <- paste0("b", seq_len(q))

  # Build nonlinear model evaluators
  inter <- paste0("function(x,fixed,random,covar=NA){resp = ", exprNL0, ";return(resp)}")
  nlmodel0 <- nlmodel <- eval(parse(text = inter))
  if (nc > 0L) {
    expr_cov <- gsub("covar\\[", "covar\\[,", exprNL0)
    inter <- paste0("function(x,fixed,random,covar){covar=as.matrix(covar);resp = ",
                    expr_cov, ";return(resp)}")
    nlmodel <- eval(parse(text = inter))
  }

  # Helper for computing fitted values
  compute_fitted <- function(beta_hat, weights_hat) {
    fv <- rep(NA_real_, n_obs)
    w_mat <- matrix(weights_hat, nrow = length(nj), ncol = q)
    for (j in seq_along(nj)) {
      pos <- (sum(nj[1:j - 1]) + 1L):(sum(nj[1:j]))
      rand <- w_mat[j, ]
      if (nc == 0L) {
        fv[pos] <- nlmodel(x = x[pos], fixed = beta_hat, random = rand)
      } else {
        fv[pos] <- nlmodel(x = x[pos], fixed = beta_hat, random = rand,
                           covar = covar[pos, , drop = FALSE])
      }
    }
    fv
  }

  # Helper for printing summary output
  print_summary <- function(out, pk) {
    cat("\n")
    cat("---------------------------------------------------\n")
    cat("Quantile Regression for Nonlinear Mixed Model\n")
    cat("---------------------------------------------------\n\n")
    cat("Quantile =", pk, "\n")
    cat("Subjects =", length(nj), ";", "Observations =", n_obs,
        ifelse(all(nj == nj[1L]), "; Balanced =", ""),
        ifelse(all(nj == nj[1L]), nj[1L], ""))
    cat("\n\n")
    cat("- Nonlinear function \n\n")
    cat("nlmodel = \n")
    cat(inter, "\n\n")
    cat("-----------\n")
    cat("Estimates\n")
    cat("-----------\n\n")
    cat("- Fixed effects \n\n")
    print(round(out$res$table, 5))
    cat("\n")
    cat("sigma =", round(out$res$sigmae, 5), "\n\n")
    cat("Random effects \n\n")
    cat("i) Weights \n")
    print(head(round(out$res$weights, 5)))
    cat("\n")
    cat("ii) Variance-Covariance Matrix \n")
    print(round(out$res$D, 5))
    cat("\n")
    cat("------------------------\n")
    cat("Model selection criteria\n")
    cat("------------------------\n\n")
    critFin <- round(t(as.matrix(c(out$res$loglik, out$res$AIC, out$res$BIC, out$res$HQ))), digits = 3)
    dimnames(critFin) <- list(c("Value"), c("Loglik", "AIC", "BIC", "HQ"))
    print(critFin)
    cat("\n")
    cat("-------\n")
    cat("Details\n")
    cat("-------\n\n")
    cat("Convergence reached? =", (out$res$iter < MaxIter), "\n")
    cat("Iterations =", out$res$iter, "/", MaxIter, "\n")
    cat("Criteria =", round(out$res$criterio, 5), "\n")
    cat("MC sample =", M, "\n")
    cat("Cut point =", cp, "\n")
    cat("Processing time =", out$res$time, units(out$res$time), "\n\n")
  }

  # Initialize beta, sigmae, Psi (fixes undefined sigmae when user supplies sigma)
  p0 <- p[1L]
  if (is.null(beta_init) && is.null(sigma_init)) {
    OPT <- optim(par = initial, fn = minbeta, y = y, x = x, covar = covar,
                 p = p0, q = q, nlmodel = nlmodel)
    beta_use <- OPT$par
    sigmae_use <- (1 / n_obs) * OPT$value
  } else if (is.null(beta_init) && !is.null(sigma_init)) {
    OPT <- optim(par = initial, fn = minbeta, y = y, x = x, covar = covar,
                 p = p0, q = q, nlmodel = nlmodel)
    beta_use <- OPT$par
    sigmae_use <- sigma_init
  } else if (!is.null(beta_init) && is.null(sigma_init)) {
    OPT <- optim(par = beta_init, fn = minbeta, y = y, x = x, covar = covar,
                 p = p0, q = q, nlmodel = nlmodel)
    beta_use <- beta_init
    sigmae_use <- (1 / n_obs) * OPT$value
  } else {
    beta_use <- beta_init
    sigmae_use <- sigma_init
  }
  Psi_use <- if (is.null(Psi_init)) diag(q) else Psi_init

  if (length(p) == 1L) {
    out <- QSAEM_NL(
      y = y, x = x, nj = nj, initial = initial, exprNL = exprNL0,
      covar = covar, p = p, precision = precision, M = M, pc = cp,
      MaxIter = MaxIter, beta = beta_use, sigmae = sigmae_use, D = Psi_use,
      nlmodel = nlmodel0, d = d, q = q, n.chains = val$n.chains, verbose = verbose
    )
    dimnames(out$res$D) <- list(namesz, namesz)

    if (verbose) {
      print_summary(out, p)
    }

    if (isTRUE(show.convergence)) {
      cpl <- cp * MaxIter
      labels <- vector("list", npar)
      for (i in seq_len(d)) labels[[i]] <- bquote(beta[.(i)])
      labels[[d + 1L]] <- bquote(sigma)
      for (i in seq_len(ndiag)) labels[[i + d + 1L]] <- bquote(psi[.(i)])

      local({
        op <- par(mar = c(4, 4.5, 1, 0.5),
                  mfrow = c(ifelse(npar %% 3L == 0L, npar %/% 3L, (npar %/% 3L) + 1L), 3L))
        on.exit(par(op), add = TRUE)
        for (i in seq_len(npar)) {
          plot.ts(out$conv$teta[i, ], xlab = "Iteration", ylab = labels[[i]])
          abline(v = cpl, lty = 2)
        }
      })
    }

    fitted.values <- compute_fitted(out$res$beta, out$res$weights)

    res <- list(
      p = p,
      iter = out$res$iter,
      criteria = out$res$criterio,
      nlmodel = nlmodel,
      beta = out$res$beta,
      weights = out$res$weights,
      sigma = out$res$sigmae,
      Psi = out$res$D,
      SE = out$res$EP,
      table = out$res$table,
      loglik = out$res$loglik,
      AIC = out$res$AIC,
      BIC = out$res$BIC,
      HQ = out$res$HQ,
      fitted.values = fitted.values,
      residuals = fitted.values - y,
      time = out$res$time,
      nobs = n_obs,
      npar = npar,
      nsubj = length(nj),
      MaxIter = MaxIter,
      M = M,
      cp = cp,
      n.chains = out$res$n.chains
    )

    obj.out <- list(conv = out$conv, res = res)
    class(obj.out) <- "QRNLMM"
    return(obj.out)
  }

  # Multiple quantiles
  obj.out <- vector("list", length(p))
  if (verbose) {
    cat(sprintf("Running QRNLMM for %d quantiles: %s\n",
                length(p), paste(format(p), collapse = ", ")))
  }

  for (k in seq_along(p)) {
    pk <- p[k]
    if (verbose) {
      cat(sprintf("\n[%d/%d - %d%%] Quantile p = %s\n",
                  k, length(p), round((k - 1L) / length(p) * 100), format(pk)))
    }

    out <- QSAEM_NL(
      y = y, x = x, nj = nj, initial = initial, exprNL = exprNL0,
      covar = covar, p = pk, precision = precision, M = M, pc = cp,
      MaxIter = MaxIter, beta = beta_use, sigmae = sigmae_use, D = Psi_use,
      nlmodel = nlmodel0, d = d, q = q, n.chains = val$n.chains, verbose = verbose
    )
    dimnames(out$res$D) <- list(namesz, namesz)

    if (verbose) {
      print_summary(out, pk)
    }

    fitted.values <- compute_fitted(out$res$beta, out$res$weights)

    res <- list(
      p = pk,
      iter = out$res$iter,
      criteria = out$res$criterio,
      nlmodel = nlmodel,
      beta = out$res$beta,
      weights = out$res$weights,
      sigma = out$res$sigmae,
      Psi = out$res$D,
      SE = out$res$EP,
      table = out$res$table,
      loglik = out$res$loglik,
      AIC = out$res$AIC,
      BIC = out$res$BIC,
      HQ = out$res$HQ,
      fitted.values = fitted.values,
      residuals = fitted.values - y,
      time = out$res$time,
      nobs = n_obs,
      npar = npar,
      nsubj = length(nj),
      MaxIter = MaxIter,
      M = M,
      cp = cp,
      n.chains = out$res$n.chains
    )

    obj.out[[k]] <- list(conv = out$conv, res = res)

    # Warm-start next quantile
    beta_use <- as.numeric(out$res$beta)
    sigmae_use <- as.numeric(out$res$sigmae)
    Psi_use <- out$res$D
  }

  if (verbose) {
    cat(sprintf("\nCompleted %d/%d quantiles (100%% done).\n", length(p), length(p)))
  }

  betas <- eps <- matrix(NA_real_, length(p), d + 1L)
  for (i in seq_along(p)) {
    betas[i, ] <- c(as.numeric(obj.out[[i]]$res$beta), as.numeric(obj.out[[i]]$res$sigma))
    eps[i, ] <- obj.out[[i]]$res$SE[seq_len(d + 1L)]
  }

  z_crit <- qnorm(1 - ((1 - (CI / 100)) / 2))
  LIMSUP <- t(betas + z_crit * eps)
  LIMINF <- t(betas - z_crit * eps)
  labels <- vector("list", d + 1L)
  for (i in seq_len(d)) labels[[i]] <- bquote(beta[.(i)])
  labels[[d + 1L]] <- bquote(sigma)

  local({
    op <- par(mar = c(4, 4.5, 1, 0.5),
              mfrow = c(ifelse((d + 1L) %% 2L == 0L, (d + 1L) %/% 2L, ((d + 1L) %/% 2L) + 1L), 2L),
              oma = c(0, 0, 2, 0))
    on.exit(par(op), add = TRUE)

    for (i in seq_len(d + 1L)) {
      ok <- is.finite(eps[, i]) & is.finite(betas[, i])
      y_vals <- c(betas[is.finite(betas[, i]), i],
                  if (any(ok)) c(LIMSUP[i, ok], LIMINF[i, ok]))
      ymin <- if (length(y_vals) > 0L) min(y_vals) else 0
      ymax <- if (length(y_vals) > 0L) max(y_vals) else 1
      pad <- if (any(ok)) 2 * mean(eps[ok, i]) else 0.1 * max(1e-6, ymax - ymin)

      if (sum(ok) >= 4L) {
        smoothingSplineU <- smooth.spline(p[ok], betas[ok, i] + z_crit * eps[ok, i], spar = 0.1)
        smoothingSplineL <- smooth.spline(p[ok], betas[ok, i] - z_crit * eps[ok, i], spar = 0.1)
        y_lo <- min(ymin, smoothingSplineL$y) - pad
        y_hi <- max(ymax, smoothingSplineU$y) + pad
        plot(p, betas[, i], type = "n", xaxt = "n", xlab = "quantiles", lwd = 2,
             ylim = c(y_lo, y_hi), ylab = labels[[i]])
        axis(side = 1, at = p)
        polygon(c(smoothingSplineL$x, rev(smoothingSplineU$x)),
                c(smoothingSplineU$y, rev(smoothingSplineL$y)),
                col = "gray50", border = NA)
        lines(p, betas[, i], type = "l", lwd = 1)
        lines(smoothingSplineU, lwd = 1)
        lines(smoothingSplineL, lwd = 1)
      } else {
        plot(p, betas[, i],
             ylim = c(ymin - pad, ymax + pad),
             xaxt = "n", type = "n", xlab = "quantiles", ylab = labels[[i]])
        axis(side = 1, at = p)
        if (sum(ok) >= 2L) {
          polygon(c(p[ok], rev(p[ok])), c(LIMSUP[i, ok], rev(LIMINF[i, ok])), col = "gray50", border = NA)
          lines(p[ok], LIMSUP[i, ok])
          lines(p[ok], LIMINF[i, ok])
        }
        lines(p, betas[, i])
      }
    }
    title(paste0("Point estimates and ", CI, "% CI for model parameters"), outer = TRUE)
  })

  if (isTRUE(show.convergence)) {
    cpl <- cp * MaxIter
    conv_labels <- vector("list", npar)
    for (i in seq_len(d)) conv_labels[[i]] <- bquote(beta[.(i)])
    conv_labels[[d + 1L]] <- bquote(sigma)
    for (i in seq_len(ndiag)) conv_labels[[i + d + 1L]] <- bquote(psi[.(i)])

    for (k in seq_along(p)) {
      if (interactive()) {
        cat("\n-------------------------------\n")
        cat("Press [ENTER] to see next plot:")
        readline()
      }
      local({
        op <- par(mar = c(4, 4.5, 1, 0.5),
                  mfrow = c(ifelse(npar %% 3L == 0L, npar %/% 3L, (npar %/% 3L) + 1L), 3L),
                  oma = c(0, 0, 2, 0))
        on.exit(par(op), add = TRUE)

        for (i in seq_len(npar)) {
          plot.ts(obj.out[[k]]$conv$teta[i, ], xlab = "Iteration", ylab = conv_labels[[i]])
          abline(v = cpl, lty = 2)
        }
        title(paste("Convergence plots for quantile", p[k]), outer = TRUE)
      })
    }
  }

  class(obj.out) <- "QRNLMM"
  return(obj.out)
}
