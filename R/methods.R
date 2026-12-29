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
