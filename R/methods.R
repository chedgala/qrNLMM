##########################################################################################
# S3 METHODS FOR CLASS "QRNLMM"
##########################################################################################

is_multi_qrnlmm <- function(object) {
  inherits(object, "QRNLMM") &&
    is.null(object$res) &&
    length(object) >= 1L &&
    is.list(object[[1L]]) &&
    is.list(object[[1L]]$res)
}

get_qrnlmm_df <- function(res) {
  if (!is.null(res$npar)) {
    return(as.numeric(res$npar))
  }
  d <- length(res$beta)
  q <- if (!is.null(res$Psi)) nrow(as.matrix(res$Psi)) else 0L
  as.numeric(d + 1L + (q * (q + 1L)) %/% 2L)
}

get_qrnlmm_nobs <- function(res) {
  if (!is.null(res$nobs)) {
    return(as.integer(res$nobs))
  }
  if (!is.null(res$fitted.values)) {
    return(as.integer(length(res$fitted.values)))
  }
  if (!is.null(res$loglik) && !is.null(res$AIC) && !is.null(res$BIC)) {
    df <- get_qrnlmm_df(res)
    if (df > 0) {
      return(as.integer(round(exp((res$BIC + 2 * res$loglik) / df))))
    }
  }
  NA_integer_
}

get_qrnlmm_nsubj <- function(res) {
  if (!is.null(res$nsubj)) return(as.integer(res$nsubj))
  if (!is.null(res$weights)) return(nrow(as.matrix(res$weights)))
  NA_integer_
}

get_qrnlmm_qlabels <- function(object) {
  ps <- vapply(seq_along(object), function(k) {
    pk <- object[[k]]$res$p
    if (is.null(pk)) as.character(k) else format(pk)
  }, character(1L))
  paste0("p=", ps)
}

nobs.QRNLMM <- function(object, ...) {
  if (is_multi_qrnlmm(object)) {
    return(get_qrnlmm_nobs(object[[1L]]$res))
  }
  get_qrnlmm_nobs(object$res)
}

logLik.QRNLMM <- function(object, ...) {
  if (is_multi_qrnlmm(object)) {
    out <- lapply(object, function(m) {
      structure(
        as.numeric(m$res$loglik),
        df = get_qrnlmm_df(m$res),
        nobs = get_qrnlmm_nobs(m$res),
        class = "logLik"
      )
    })
    names(out) <- get_qrnlmm_qlabels(object)
    return(out)
  }

  structure(
    as.numeric(object$res$loglik),
    df = get_qrnlmm_df(object$res),
    nobs = get_qrnlmm_nobs(object$res),
    class = "logLik"
  )
}

extractAIC.QRNLMM <- function(fit, scale = 0, k = 2, ...) {
  if (is_multi_qrnlmm(fit)) {
    mat <- t(vapply(fit, function(m) {
      df <- get_qrnlmm_df(m$res)
      c(edf = df, AIC = -2 * as.numeric(m$res$loglik) + k * df)
    }, numeric(2L)))
    rownames(mat) <- get_qrnlmm_qlabels(fit)
    colnames(mat) <- c("edf", "AIC")
    return(mat)
  }

  df <- get_qrnlmm_df(fit$res)
  c(edf = df, AIC = -2 * as.numeric(fit$res$loglik) + k * df)
}

AIC.QRNLMM <- function(object, ..., k = 2) {
  dots <- list(...)
  if (length(dots) == 0L) {
    if (is_multi_qrnlmm(object)) {
      vals <- vapply(object, function(m) {
        -2 * as.numeric(m$res$loglik) + k * get_qrnlmm_df(m$res)
      }, numeric(1L))
      names(vals) <- get_qrnlmm_qlabels(object)
      return(vals)
    }
    return(-2 * as.numeric(object$res$loglik) + k * get_qrnlmm_df(object$res))
  }

  objects <- c(list(object), dots)
  if (any(vapply(objects, is_multi_qrnlmm, logical(1L)))) {
    stop("Cannot compare multi-quantile 'QRNLMM' objects directly. Extract a single quantile fit first.")
  }

  lls <- lapply(objects, logLik)
  vals <- vapply(lls, function(ll) {
    -2 * as.numeric(ll) + k * attr(ll, "df")
  }, numeric(1L))
  dfs <- vapply(lls, function(ll) as.numeric(attr(ll, "df")), numeric(1L))

  Call <- match.call()
  Call$k <- NULL
  res_df <- data.frame(df = dfs, AIC = vals)
  row.names(res_df) <- make.unique(as.character(Call[-1L]))
  res_df
}

BIC.QRNLMM <- function(object, ...) {
  dots <- list(...)
  if (length(dots) == 0L) {
    if (is_multi_qrnlmm(object)) {
      vals <- vapply(object, function(m) {
        df <- get_qrnlmm_df(m$res)
        n <- get_qrnlmm_nobs(m$res)
        -2 * as.numeric(m$res$loglik) + log(n) * df
      }, numeric(1L))
      names(vals) <- get_qrnlmm_qlabels(object)
      return(vals)
    }
    df <- get_qrnlmm_df(object$res)
    n <- get_qrnlmm_nobs(object$res)
    return(-2 * as.numeric(object$res$loglik) + log(n) * df)
  }

  objects <- c(list(object), dots)
  if (any(vapply(objects, is_multi_qrnlmm, logical(1L)))) {
    stop("Cannot compare multi-quantile 'QRNLMM' objects directly. Extract a single quantile fit first.")
  }

  lls <- lapply(objects, logLik)
  vals <- vapply(lls, function(ll) {
    -2 * as.numeric(ll) + log(attr(ll, "nobs")) * attr(ll, "df")
  }, numeric(1L))
  dfs <- vapply(lls, function(ll) as.numeric(attr(ll, "df")), numeric(1L))

  Call <- match.call()
  res_df <- data.frame(df = dfs, BIC = vals)
  row.names(res_df) <- make.unique(as.character(Call[-1L]))
  res_df
}

coef.QRNLMM <- function(object, ...) {
  if (is_multi_qrnlmm(object)) {
    qlabels <- get_qrnlmm_qlabels(object)
    bnames <- rownames(object[[1L]]$res$table)
    if (is.null(bnames)) bnames <- paste("beta", seq_along(object[[1L]]$res$beta))
    mat <- vapply(object, function(m) as.numeric(m$res$beta), numeric(length(object[[1L]]$res$beta)))
    if (!is.matrix(mat)) mat <- matrix(mat, nrow = 1L)
    rownames(mat) <- bnames
    colnames(mat) <- qlabels
    return(mat)
  }
  b <- as.numeric(object$res$beta)
  bnames <- rownames(object$res$table)
  if (is.null(bnames)) bnames <- paste("beta", seq_along(b))
  names(b) <- bnames
  b
}

fitted.QRNLMM <- function(object, ...) {
  if (is_multi_qrnlmm(object)) {
    df <- as.data.frame(lapply(object, function(m) as.numeric(m$res$fitted.values)))
    colnames(df) <- get_qrnlmm_qlabels(object)
    return(df)
  }
  as.numeric(object$res$fitted.values)
}

residuals.QRNLMM <- function(object, ...) {
  if (is_multi_qrnlmm(object)) {
    df <- as.data.frame(lapply(object, function(m) as.numeric(m$res$residuals)))
    colnames(df) <- get_qrnlmm_qlabels(object)
    return(df)
  }
  as.numeric(object$res$residuals)
}

print.QRNLMM <- function(x, digits = 5, ...) {
  cat("Quantile Regression for Nonlinear Mixed-Effects Model (QRNLMM)\n")
  if (is_multi_qrnlmm(x)) {
    ps <- vapply(x, function(m) m$res$p, numeric(1L))
    r1 <- x[[1L]]$res
    cat(sprintf("Quantiles: %s | Subjects: %d | Observations: %d\n\n",
                paste(format(ps), collapse = ", "), get_qrnlmm_nsubj(r1), get_qrnlmm_nobs(r1)))
    cat("Fixed effects:\n")
    print(round(coef.QRNLMM(x), digits))
    cat("\nCriteria:\n")
    tbl <- data.frame(
      sigma = vapply(x, function(m) round(m$res$sigma, digits), numeric(1L)),
      Loglik = vapply(x, function(m) round(m$res$loglik, 3), numeric(1L)),
      AIC = vapply(x, function(m) round(m$res$AIC, 3), numeric(1L)),
      BIC = vapply(x, function(m) round(m$res$BIC, 3), numeric(1L)),
      iter = vapply(x, function(m) as.integer(m$res$iter), integer(1L))
    )
    rownames(tbl) <- get_qrnlmm_qlabels(x)
    print(tbl)
  } else {
    r <- x$res
    cat(sprintf("Quantile: %s | Subjects: %d | Observations: %d\n",
                format(r$p), get_qrnlmm_nsubj(r), get_qrnlmm_nobs(r)))
    cat(sprintf("Iterations: %d | sigma: %s | Loglik: %.3f | AIC: %.3f | BIC: %.3f\n\n",
                r$iter, format(round(r$sigma, digits)), r$loglik, r$AIC, r$BIC))
    cat("Fixed effects:\n")
    print(round(coef.QRNLMM(x), digits))
  }
  invisible(x)
}

summary.QRNLMM <- function(object, ...) {
  out <- list(
    multi = is_multi_qrnlmm(object),
    call = if (is_multi_qrnlmm(object)) attr(object, "call") else object$call,
    object = object
  )
  class(out) <- "summary.QRNLMM"
  out
}

print.summary.QRNLMM <- function(x, digits = 5, ...) {
  obj <- x$object
  cat("---------------------------------------------------\n")
  cat("Quantile Regression for Nonlinear Mixed Model\n")
  cat("---------------------------------------------------\n")
  if (!is.null(x$call)) {
    cat("Call:\n")
    print(x$call)
    cat("\n")
  }
  items <- if (x$multi) obj else list(obj)
  for (k in seq_along(items)) {
    r <- items[[k]]$res
    if (x$multi) cat(sprintf("=== Quantile p = %s ===\n", format(r$p)))
    else cat(sprintf("Quantile = %s\n", format(r$p)))
    cat(sprintf("Subjects = %d ; Observations = %d\n\n",
                get_qrnlmm_nsubj(r), get_qrnlmm_nobs(r)))
    cat("Fixed effects:\n")
    print(round(r$table, digits))
    cat(sprintf("\nsigma = %s\n\n", format(round(r$sigma, digits))))
    cat("Random effects Variance-Covariance Matrix:\n")
    print(round(r$Psi, digits))
    cat("\nModel selection criteria:\n")
    crit <- round(matrix(c(r$loglik, r$AIC, r$BIC, r$HQ), nrow = 1L,
                         dimnames = list("Value", c("Loglik", "AIC", "BIC", "HQ"))), 3)
    print(crit)
    conv_txt <- if (!is.null(r$MaxIter)) sprintf("%d / %d (converged: %s)", r$iter, r$MaxIter, r$iter < r$MaxIter) else as.character(r$iter)
    cat(sprintf("\nIterations = %s | Criteria = %s | Time = %.3f %s\n\n",
                conv_txt, format(round(r$criteria, digits)),
                as.numeric(r$time), units(r$time)))
  }
  invisible(x)
}

plot.QRNLMM <- function(x, which = c("convergence", "quantiles"), CI = 95, ...) {
  which <- match.arg(which)
  multi <- is_multi_qrnlmm(x)

  if (which == "quantiles") {
    if (!multi || length(x) < 2L) {
      stop("Quantile profile plots require a multi-quantile 'QRNLMM' object (length >= 2).")
    }
    ps <- vapply(x, function(m) as.numeric(m$res$p), numeric(1L))
    d <- length(x[[1L]]$res$beta)
    betas <- eps <- matrix(NA_real_, length(ps), d + 1L)
    for (i in seq_along(ps)) {
      betas[i, ] <- c(as.numeric(x[[i]]$res$beta), as.numeric(x[[i]]$res$sigma))
      eps[i, ] <- x[[i]]$res$SE[seq_len(d + 1L)]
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
          smoothingSplineU <- smooth.spline(ps[ok], betas[ok, i] + z_crit * eps[ok, i], spar = 0.1)
          smoothingSplineL <- smooth.spline(ps[ok], betas[ok, i] - z_crit * eps[ok, i], spar = 0.1)
          y_lo <- min(ymin, smoothingSplineL$y) - pad
          y_hi <- max(ymax, smoothingSplineU$y) + pad
          plot(ps, betas[, i], type = "n", xaxt = "n", xlab = "quantiles", lwd = 2,
               ylim = c(y_lo, y_hi), ylab = labels[[i]])
          axis(side = 1, at = ps)
          polygon(c(smoothingSplineL$x, rev(smoothingSplineU$x)),
                  c(smoothingSplineU$y, rev(smoothingSplineL$y)),
                  col = "gray50", border = NA)
          lines(ps, betas[, i], type = "l", lwd = 1)
          lines(smoothingSplineU, lwd = 1)
          lines(smoothingSplineL, lwd = 1)
        } else {
          plot(ps, betas[, i],
               ylim = c(ymin - pad, ymax + pad),
               xaxt = "n", type = "n", xlab = "quantiles", ylab = labels[[i]])
          axis(side = 1, at = ps)
          if (sum(ok) >= 2L) {
            polygon(c(ps[ok], rev(ps[ok])), c(LIMSUP[i, ok], rev(LIMINF[i, ok])), col = "gray50", border = NA)
            lines(ps[ok], LIMSUP[i, ok])
            lines(ps[ok], LIMINF[i, ok])
          }
          lines(ps, betas[, i])
        }
      }
      title(paste0("Point estimates and ", CI, "% CI for model parameters"), outer = TRUE)
    })
    return(invisible(x))
  }

  # Convergence trace plots
  items <- if (multi) x else list(x)
  for (k in seq_along(items)) {
    it <- items[[k]]
    r <- it$res
    d <- length(r$beta)
    q <- nrow(as.matrix(r$Psi))
    ndiag <- (q * (q + 1L)) %/% 2L
    npar <- d + 1L + ndiag
    cp_val <- if (!is.null(r$cp)) r$cp else 0.25
    mi_val <- if (!is.null(r$MaxIter)) r$MaxIter else ncol(it$conv$teta)
    cpl <- cp_val * mi_val

    conv_labels <- vector("list", npar)
    for (i in seq_len(d)) conv_labels[[i]] <- bquote(beta[.(i)])
    conv_labels[[d + 1L]] <- bquote(sigma)
    for (i in seq_len(ndiag)) conv_labels[[i + d + 1L]] <- bquote(psi[.(i)])

    if (multi && k > 1L && interactive()) {
      cat("\n-------------------------------\n")
      cat("Press [ENTER] to see next plot:")
      readline()
    }
    local({
      op <- par(mar = c(4, 4.5, 1, 0.5),
                mfrow = c(ifelse(npar %% 3L == 0L, npar %/% 3L, (npar %/% 3L) + 1L), 3L),
                oma = if (multi) c(0, 0, 2, 0) else c(0, 0, 0, 0))
      on.exit(par(op), add = TRUE)

      for (i in seq_len(npar)) {
        plot.ts(it$conv$teta[i, ], xlab = "Iteration", ylab = conv_labels[[i]])
        abline(v = cpl, lty = 2)
      }
      if (multi) {
        title(paste("Convergence plots for quantile", r$p), outer = TRUE)
      }
    })
  }
  invisible(x)
}
