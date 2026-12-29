predict.QRNLMM <- function(object, x = NULL, groups = NULL, covar = NULL,
                           y = NULL, MC = 1000, newdata = NULL, ...) {
  thin <- 5L

  if (!inherits(object, "QRNLMM")) {
    stop("The object must be an object of class 'QRNLMM'.")
  }

  # Optional newdata interface for models fitted via QRNLMM.formula()
  if (!is.null(newdata)) {
    if (!is.data.frame(newdata)) {
      stop("'newdata' must be a data.frame.")
    }
    finfo <- if (is_multi_qrnlmm(object)) {
      attr(object, "formula_info")
    } else {
      object$formula_info
    }
    if (is.null(finfo)) {
      stop("'newdata' is supported only for models fitted via QRNLMM.formula(). Otherwise supply 'x', 'groups', and (if applicable) 'covar'.")
    }
    x <- newdata[[finfo$x_var]]
    if (is.null(groups)) {
      groups <- newdata[[finfo$group_var]]
    }
    cov_built <- build_covar_from_newdata(newdata, finfo)
    covar <- if (is.matrix(cov_built)) cov_built else NULL
    if (is.null(y) && !is.null(x) && !is.null(groups)) {
      # proceed to Scenario 2
    }
  }

  # Scenario 1: No newdata -> return fitted values for original dataset
  if (is.null(newdata) && is.null(x) && is.null(groups) && is.null(covar) && is.null(y)) {
    message("NOTE: No newdata provided. Returning fitted values for original dataset.")

    if (is.null(object$res$beta)) {
      nquant <- length(object)
      p <- as.numeric(vapply(object, function(m) m$res$p, numeric(1L)))
      new.values <- as.data.frame(
        matrix(unlist(lapply(object, function(m) m$res$fitted.values)),
               ncol = nquant, byrow = FALSE)
      )
      colnames(new.values) <- p
    } else {
      new.values <- data.frame(new.values = object$res$fitted.values)
      colnames(new.values) <- object$res$p
    }
    return(new.values)
  }

  # Scenarios 2 & 3: newdata provided
  if (is.null(x) || is.null(groups)) {
    stop("At least both 'x' and 'groups' must be provided.")
  }
  if (anyNA(x)) stop("There are NA values in x.")
  if (anyNA(groups)) stop("There are NA values in groups.")
  if (nrow(as.matrix(x)) != length(groups)) {
    stop("groups does not match the provided data in x. (nrow(x) != length(groups))")
  }

  if (is.null(object$res$beta)) {
    obj <- object[[1L]]
    p <- as.numeric(vapply(object, function(m) m$res$p, numeric(1L)))
    finfo_bc <- attr(object, "formula_info")
  } else {
    obj <- object
    p <- obj$res$p
    finfo_bc <- object$formula_info
  }

  dqnc <- countall2(
    gsub(" ", "", paste0(deparse(obj$res$nlmodel), collapse = ""), fixed = TRUE)
  )
  d <- dqnc[1L]
  q <- dqnc[2L]
  nc <- dqnc[3L]
  bc <- extract_nlmodel_bc(obj$res$nlmodel, d = d, q = q, nc = nc, formula_info = finfo_bc)

  if (nc > 0L) {
    if (is.null(covar)) stop("Covariates must be provided for the fitted model.")
    if (anyNA(covar)) stop("There are NA values in covar.")
    if (nrow(as.matrix(covar)) != length(groups)) {
      stop("'groups' does not match the provided data in 'covar'. (nrow(covar) != length(groups))")
    }
    covar <- as.matrix(covar)
  }

  if (is.null(y)) {
    message("NOTE: response 'y' not provided. Population curves will be computed.")
  } else {
    if (nrow(as.matrix(y)) != length(groups)) {
      stop("Response 'y' does not match the provided data in 'groups'. (length(y) != length(groups))")
    }
    message("NOTE: response 'y' provided. Individual curves will be computed.")
  }

  # Preserve arbitrary (including character) group identifiers cleanly
  groups_fac <- factor(groups, levels = unique(groups))
  g_levels <- levels(groups_fac)
  n_groups <- length(g_levels)
  nj <- as.numeric(table(groups_fac))
  n_obs <- length(groups_fac)
  n_orig <- nrow(as.matrix(obj$res$weights))
  nquant <- length(p)

  new.values <- matrix(NA_real_, nrow = n_obs, ncol = nquant)

  pb <- txtProgressBar(min = 0, max = n_groups * nquant, initial = 0, style = 3)
  on.exit(if (!is.null(pb)) close(pb), add = TRUE)
  step <- 0L

  for (j in seq_len(n_groups)) {
    pos <- which(groups_fac == g_levels[j])
    cov_j <- if (nc > 0L) covar[pos, , drop = FALSE] else NULL

    for (k in seq_len(nquant)) {
      fit_k <- if (nquant == 1L) object else object[[k]]
      w_mat <- matrix(fit_k$res$weights, nrow = n_orig, ncol = q)
      Psi_k <- matrix(fit_k$res$Psi, nrow = q, ncol = q)

      if (is.null(y)) {
        rand_k <- apply(w_mat, 2, quantile, probs = p[k])
      } else {
        chutebi0 <- rep(0, q)
        chutebibi0 <- if (nquant == 1L) Psi_k else Psi_k / n_orig
        bmetro <- matrix(
          MHbi3(j = j, M = MC,
                y1 = y[pos], x1 = x[pos], cov1 = cov_j,
                bi = chutebi0, bibi = chutebibi0,
                d = d, q = q, p = p[k], nj = nj,
                beta = fit_k$res$beta,
                sigmae = fit_k$res$sigma,
                D = Psi_k,
                nlmodel = obj$res$nlmodel,
                bc = bc),
          nrow = q, ncol = MC
        )
        rand_k <- apply(bmetro[, seq(1L, MC, by = thin), drop = FALSE], 1, mean)
      }

      if (nc == 0L) {
        new.values[pos, k] <- obj$res$nlmodel(
          x = x[pos], fixed = fit_k$res$beta, random = rand_k
        )
      } else {
        new.values[pos, k] <- obj$res$nlmodel(
          x = x[pos], fixed = fit_k$res$beta, random = rand_k, covar = cov_j
        )
      }

      step <- step + 1L
      setTxtProgressBar(pb, step)
    }
  }

  close(pb)
  pb <- NULL

  new.values <- as.data.frame(new.values)
  colnames(new.values) <- p
  return(new.values)
}
