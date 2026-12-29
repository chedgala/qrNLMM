####################################################################
# AUXILIARY FUNCTIONS FOR QRNLMM
####################################################################

minbeta <- function(y, x, fixed, covar, p, q, nlmodel) {
  dif <- y - nlmodel(x, fixed, rep(0, q), covar)
  sum(p * dif[dif > 0]) - sum((1 - p) * dif[dif < 0])
}

####################################################################
# b_i | y_i DENSITY (proportional)
####################################################################

densbiv <- function(j, bi, beta, sigmae, D, p, y1, x1, cov1, q = q, nj = nj, nlmodel = nlmodel) {
  bi <- matrix(bi, nrow = q, ncol = 1L)
  dprod <- 1
  for (k in seq_len(nj[j])) {
    mu_k <- if (is.null(cov1)) {
      nlmodel(x1[k], beta, bi)
    } else {
      nlmodel(x1[k], beta, bi, cov1[k, ])
    }
    dprod <- dprod * dALD(y = y1[k], mu = mu_k, sigma = sigmae, p = p)
  }
  as.numeric(dprod * dmvnorm(x = as.numeric(bi), mean = rep(0, q), sigma = as.matrix(D)))
}

densbiv3 <- function(j, bi, beta, sigmae, D, p, y1, x1, cov1, q = q, nj = nj, nlmodel = nlmodel) {
  bi <- matrix(bi, nrow = q, ncol = 1L)
  dprod <- 1
  for (k in seq_len(nj[j])) {
    mu_k <- if (is.null(cov1)) {
      nlmodel(x1[k], beta, bi)
    } else {
      nlmodel(x1[k], beta, bi, cov1[k, , drop = FALSE])
    }
    dprod <- dprod * dALD(y = y1[k], mu = mu_k, sigma = sigmae, p = p)
  }
  as.numeric(dprod * dmvnorm(x = as.numeric(bi), mean = rep(0, q), sigma = as.matrix(D)))
}

.chol_psd <- function(V, jitter = 1e-10) {
  V <- as.matrix(V)
  q <- nrow(V)
  if (q == 1L) {
    val <- as.numeric(V[1L, 1L])
    if (!is.finite(val) || val < jitter) val <- jitter
    return(matrix(sqrt(val), nrow = 1L, ncol = 1L))
  }
  V <- 0.5 * (V + t(V))
  R <- tryCatch(chol(V), error = function(e) NULL)
  if (!is.null(R)) return(R)
  R <- tryCatch(chol(V + diag(jitter, q)), error = function(e) NULL)
  if (!is.null(R)) return(R)
  ev <- eigen(V, symmetric = TRUE)
  vals <- pmax(ev$values, jitter)
  V_pd <- ev$vectors %*% (vals * t(ev$vectors))
  V_pd <- 0.5 * (V_pd + t(V_pd))
  chol(V_pd)
}

####################################################################
# METROPOLIS-HASTINGS SAMPLERS FOR b_i | y_i (Log-space, symmetric)
####################################################################

.mh_nlmm_core <- function(M, y1, x1, cov1, bi, bibi, q, p,
                          beta, sigmae, D, nlmodel, invD = NULL, bc = NULL) {
  E_bi <- as.double(bi)
  bibi_m <- matrix(as.double(bibi), nrow = q, ncol = q)
  if (is.null(invD)) {
    invD <- chol2inv(.chol_psd(as.matrix(D), jitter = 1e-10))
  } else {
    invD <- matrix(as.double(invD), nrow = q, ncol = q)
  }
  has_cov <- !is.null(cov1)
  y_num <- as.double(y1)
  x_num <- as.double(x1)

  if (!is.null(bc)) {
    if (has_cov) {
      cov_mat <- as.matrix(cov1)
      storage.mode(cov_mat) <- "double"
      nc_int <- as.integer(ncol(cov_mat))
    } else {
      cov_mat <- numeric(0L)
      nc_int <- 0L
    }
    return(.Call(
      C_qrnlmm_mhbi,
      as.integer(M), y_num, x_num, cov_mat, nc_int,
      E_bi, bibi_m, as.double(beta), invD,
      as.double(sigmae), as.double(p),
      bc$ops, bc$args, bc$consts
    ))
  }

  V_bi <- bibi_m - tcrossprod(E_bi)
  V_bi <- 0.5 * (V_bi + t(V_bi))
  L_V <- .chol_psd(V_bi, jitter = 1e-10)
  inv_sig <- 1 / as.numeric(sigmae)

  log_target <- function(b) {
    mu_vec <- if (has_cov) {
      nlmodel(x_num, beta, b, cov1)
    } else {
      nlmodel(x_num, beta, b)
    }
    mu_vec <- as.numeric(mu_vec)
    if (length(mu_vec) != length(y_num) || any(!is.finite(mu_vec))) return(-Inf)
    r <- (y_num - mu_vec) * inv_sig
    ll_ald <- -sum(r * (p - (r < 0)))
    ll_prior <- -0.5 * sum(b * as.numeric(invD %*% b))
    val <- ll_ald + ll_prior
    if (!is.finite(val)) -Inf else val
  }

  GEN <- matrix(NA_real_, nrow = q, ncol = M)
  cur <- E_bi + as.numeric(rnorm(q) %*% L_V)
  log_cur <- log_target(cur)
  accepted <- 0L
  attempts <- 0L
  max_attempts <- max(10000L, 500L * as.integer(M))

  while (accepted < M && attempts < max_attempts) {
    attempts <- attempts + 1L
    cand <- cur + as.numeric(rnorm(q) %*% L_V)
    log_cand <- log_target(cand)
    log_alpha <- log_cand - log_cur

    if (is.nan(log_alpha)) {
      accept <- runif(1L) < 0.0001
    } else {
      accept <- (log_alpha >= 0) || (log(runif(1L)) < log_alpha)
    }

    if (accept) {
      cur <- cand
      log_cur <- log_cand
      accepted <- accepted + 1L
      GEN[, accepted] <- cur
    }
  }

  if (accepted < M) {
    GEN[, (accepted + 1L):M] <- cur
  }
  GEN
}

MHbi3 <- function(j, M, y1, x1, cov1, bi, bibi, d, q, p, nj,
                  beta = beta, sigmae = sigmae, D = D,
                  nlmodel = nlmodel, invD = NULL, bc = NULL) {
  .mh_nlmm_core(M = M, y1 = y1, x1 = x1, cov1 = cov1, bi = bi, bibi = bibi,
                q = q, p = p, beta = beta, sigmae = sigmae, D = D,
                nlmodel = nlmodel, invD = invD, bc = bc)
}

MHbi2 <- function(j, M, y1, x1, cov1, bi, bibi, d, q, p, nj,
                  beta = beta, sigmae = sigmae, D = D,
                  nlmodel = nlmodel, invD = NULL, bc = NULL) {
  .mh_nlmm_core(M = M, y1 = y1, x1 = x1, cov1 = cov1, bi = bi, bibi = bibi,
                q = q, p = p, beta = beta, sigmae = sigmae, D = D,
                nlmodel = nlmodel, invD = invD, bc = bc)
}

####################################################################
# ELIMINATION MATRIX (Transforms vec(A) into vech(A))
####################################################################

MElim <- function(q) {
  Dtest <- matrix(data = 0, ncol = q, nrow = q)
  Dtest[upper.tri(Dtest, diag = TRUE)] <- 1
  vDtest <- as.vector(Dtest)
  Elim <- matrix(data = 0, nrow = (q * (1L + q)) %/% 2L, ncol = q^2)
  count <- 1L
  for (i in seq_len(q^2)) {
    if (vDtest[i] == 1) {
      Elim[count, i] <- 1
      count <- count + 1L
    }
  }
  Elim
}

####################################################################
# ESTIMATED MARGINAL LOG-LIKELIHOOD (Log-space Importance Sampling)
####################################################################

logveroIS <- function(beta, sigmae, D, y, x, covar, nj, bi, bibi, MIS = 2000L,
                      n, d, q, p, n.covar, nlmodel = nlmodel, bc = NULL, df_t = 5.0) {
  D_m <- 0.5 * (as.matrix(D) + t(as.matrix(D)))
  storage.mode(D_m) <- "double"
  nj_int <- as.integer(nj)
  ends <- cumsum(nj_int)
  starts_0 <- as.integer(c(0L, ends[-n]))

  if (!is.null(bc)) {
    invD <- chol2inv(.chol_psd(D_m, jitter = 1e-10))
    storage.mode(invD) <- "double"
    bi_c <- t(matrix(as.double(bi), nrow = n, ncol = q))
    if (length(dim(bibi)) == 3L && all(dim(bibi) == c(n, q, q))) {
      bb_c <- aperm(bibi, c(2L, 3L, 1L))
    } else {
      bb_c <- array(as.double(bibi), dim = c(q, q, n))
    }
    storage.mode(bb_c) <- "double"
    cov_c <- if (n.covar > 0L) {
      cm <- as.matrix(covar); storage.mode(cm) <- "double"; cm
    } else {
      numeric(0L)
    }
    return(.Call(
      C_qrnlmm_logvero_is,
      as.double(y), as.double(x), cov_c, as.integer(n.covar),
      starts_0, nj_int,
      as.double(beta), as.double(sigmae), D_m, invD,
      bi_c, bb_c, as.double(p), as.integer(MIS), as.double(df_t),
      list(bc$ops, bc$args, bc$consts)
    ))
  }

  logvero <- 0
  bi <- matrix(data = bi, nrow = n, ncol = q)
  log_c <- log(p * (1 - p) / sigmae)
  bibi_arr <- if (length(dim(bibi)) == 4L) {
    array(bibi, dim = c(n, q, q))
  } else if (length(dim(bibi)) == 3L) {
    bibi
  } else {
    array(bibi, dim = c(n, q, q))
  }

  for (j in seq_len(n)) {
    idx <- (sum(nj[1:j - 1]) + 1L):(sum(nj[1:j]))
    y1 <- y[idx]
    x1 <- matrix(as.double(x[idx]), ncol = 1L)
    cov1 <- if (n.covar > 0L) matrix(as.double(covar[idx, ]), ncol = n.covar) else NULL

    bibij <- matrix(bibi_arr[j, , ], nrow = q, ncol = q)
    E_bi <- bi[j, ]
    V_bi <- bibij - E_bi %*% t(E_bi)
    V_bi <- 0.5 * (V_bi + t(V_bi))
    L_V <- .chol_psd(V_bi, jitter = 1e-10)
    V_bi_pd <- crossprod(L_V)
    Bgen <- rmvnorm(n = MIS, mean = E_bi, sigma = V_bi_pd)

    log_den <- vapply(seq_len(MIS), function(l) {
      mu_l <- if (n.covar > 0L) {
        as.numeric(nlmodel(x1, beta, Bgen[l, ], cov1))
      } else {
        as.numeric(nlmodel(x1, beta, Bgen[l, ]))
      }
      r_scaled <- (y1 - mu_l) / sigmae
      nj[j] * log_c - sum(r_scaled * (p - (r_scaled < 0)))
    }, numeric(1L))

    log_prior <- dmvnorm(x = Bgen, mean = rep(0, q), sigma = D_m, log = TRUE)
    log_prop <- dmvnorm(x = Bgen, mean = E_bi, sigma = V_bi_pd, log = TRUE)
    log_w <- log_den + log_prior - log_prop
    m_max <- max(log_w)
    logvero <- logvero + m_max + log(mean(exp(log_w - m_max)))
  }
  logvero
}

####################################################################
# EXPRESSION PARSING HELPERS
####################################################################

countCharOccurrences2 <- function(char, s) {
  ll <- nchar(char)
  s2 <- gsub(char, "", s, fixed = TRUE)
  (nchar(s) - nchar(s2)) / ll
}

count_indexed_var <- function(var_name, s, with_comma = FALSE) {
  pat <- if (with_comma) {
    paste0("\\b", var_name, "\\[,([0-9]+)\\]")
  } else {
    paste0("\\b", var_name, "\\[([0-9]+)\\]")
  }
  matches <- regmatches(s, gregexpr(pat, s, perl = TRUE))[[1L]]
  if (length(matches) == 0L) return(0L)
  idx <- as.integer(sub(pat, "\\1", matches, perl = TRUE))
  length(unique(idx))
}

countall <- function(s) {
  s_chr <- paste(as.character(s), collapse = " ")
  c(
    count_indexed_var("fixed", s_chr, FALSE),
    count_indexed_var("random", s_chr, FALSE),
    count_indexed_var("covar", s_chr, FALSE)
  )
}

countall2 <- function(s) {
  s_chr <- paste(as.character(s), collapse = " ")
  c(
    count_indexed_var("fixed", s_chr, FALSE),
    count_indexed_var("random", s_chr, FALSE),
    count_indexed_var("covar", s_chr, TRUE)
  )
}

validate_str <- function(prueba) {
  prueba <- gsub("\n", "   ", prueba)
  prueba <- gsub("[[:punct:]]", "   ", gsub("[|[[:digit:]|]]", "    ", prueba))
  prueba <- gsub("\\d", "   ", prueba)
  prueba <- paste("  ", prueba, "  ", sep = "")
  functions <- c(
    " fixed ", " random ", " covar ", " exp ", " x ", " log ", " sinh ",
    " cosh ", " sqrt ", " pnorm ", " dnorm ", " asin ", " acos ", " atan ",
    " lgamma ", " digamma ", " trigamma ", " psigamma ", " sin ", " cos ",
    " tan ", " gamma "
  )
  for (fn in functions) {
    prueba <- gsub(fn, "  ", prueba)
  }
  prueba <- gsub("[[:blank:]]", " ", prueba)
  gsub("^ *|(?<= ) | *$", "", prueba, perl = TRUE)
}

####################################################################
# GROUPED PROFILE PLOTTING FUNCTIONS
####################################################################

build_group_matrices <- function(x, y, groups) {
  if (length(y) != length(groups)) {
    stop("groups does not match the provided data. (length(y) != length(groups))")
  }
  if (length(x) != length(groups)) {
    stop("groups does not match the provided data. (length(x) != length(groups))")
  }
  if (length(y) != length(x)) {
    stop("the provided data does not match. (length(y) != length(x))")
  }

  u_groups <- unique(groups)
  nj <- vapply(u_groups, function(g) sum(groups == g), integer(1L))
  Xmatrix <- Ymatrix <- matrix(data = NA, nrow = length(u_groups), ncol = max(nj))

  for (j in seq_along(u_groups)) {
    idx <- which(groups == u_groups[j])
    Xmatrix[j, seq_len(nj[j])] <- x[idx]
    Ymatrix[j, seq_len(nj[j])] <- y[idx]
  }
  list(X = t(Xmatrix), Y = t(Ymatrix))
}

group.plot <- function(x, y, groups, ...) {
  gm <- build_group_matrices(x, y, groups)
  matplot(x = gm$X, y = gm$Y, ...)
}

group.lines <- function(x, y, groups, ...) {
  gm <- build_group_matrices(x, y, groups)
  matlines(x = gm$X, y = gm$Y, ...)
}

group.points <- function(x, y, groups, ...) {
  gm <- build_group_matrices(x, y, groups)
  matpoints(x = gm$X, y = gm$Y, ...)
}
