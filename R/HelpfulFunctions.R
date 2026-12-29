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

####################################################################
# METROPOLIS-HASTINGS SAMPLERS FOR b_i | y_i
####################################################################

MHbi3 <- function(j, M, y1, x1, cov1, bi, bibi, d, q, p, nj,
                  beta = beta, sigmae = sigmae, D = D, nlmodel = nlmodel) {
  E_bi <- as.numeric(bi)
  V_bi <- as.matrix(bibi) - E_bi %*% t(E_bi)
  V_bi <- (V_bi + t(V_bi)) / 2
  GEN <- matrix(NA_real_, nrow = q, ncol = (M + 1L))
  count <- 1L
  GEN[, 1L] <- rmvnorm(n = 1L, mean = E_bi, sigma = V_bi)

  while (count <= M) {
    cand <- rmvnorm(n = 1L, mean = as.vector(GEN[, count]), sigma = V_bi)
    c1 <- densbiv3(j = j, bi = cand, beta = beta, sigmae = sigmae, D = D, p = p,
                   y1 = y1, x1 = x1, cov1 = cov1, q = q, nj = nj, nlmodel = nlmodel) *
      dmvnorm(x = GEN[, count], mean = as.vector(cand), sigma = V_bi)
    c2 <- densbiv3(j = j, bi = GEN[, count], beta = beta, sigmae = sigmae, D = D, p = p,
                   y1 = y1, x1 = x1, cov1 = cov1, q = q, nj = nj, nlmodel = nlmodel) *
      dmvnorm(x = as.vector(cand), mean = as.vector(GEN[, count]), sigma = V_bi)
    alfa <- c1 / c2

    if (is.nan(alfa)) alfa <- 0.0001
    if (runif(1L) < min(alfa, 1)) {
      count <- count + 1L
      GEN[, count] <- cand
    }
  }
  GEN[, 2L:(M + 1L), drop = FALSE]
}

MHbi2 <- function(j, M, y1, x1, cov1, bi, bibi, d, q, p, nj,
                  beta = beta, sigmae = sigmae, D = D, nlmodel = nlmodel) {
  E_bi <- as.numeric(bi)
  V_bi <- as.matrix(bibi) - E_bi %*% t(E_bi)
  V_bi <- (V_bi + t(V_bi)) / 2
  GEN <- matrix(NA_real_, nrow = q, ncol = (M + 1L))
  count <- 1L
  GEN[, 1L] <- rmvnorm(n = 1L, mean = E_bi, sigma = V_bi)

  while (count <= M) {
    cand <- rmvnorm(n = 1L, mean = as.vector(GEN[, count]), sigma = V_bi)
    c1 <- densbiv(j = j, bi = cand, beta = beta, sigmae = sigmae, D = D, p = p,
                  y1 = y1, x1 = x1, cov1 = cov1, q = q, nj = nj, nlmodel = nlmodel) *
      dmvnorm(x = GEN[, count], mean = as.vector(cand), sigma = V_bi)
    c2 <- densbiv(j = j, bi = GEN[, count], beta = beta, sigmae = sigmae, D = D, p = p,
                  y1 = y1, x1 = x1, cov1 = cov1, q = q, nj = nj, nlmodel = nlmodel) *
      dmvnorm(x = as.vector(cand), mean = as.vector(GEN[, count]), sigma = V_bi)
    alfa <- c1 / c2

    if (is.nan(alfa)) alfa <- 0.0001
    if (runif(1L) < min(alfa, 1)) {
      count <- count + 1L
      GEN[, count] <- cand
    }
  }
  GEN[, 2L:(M + 1L), drop = FALSE]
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

logveroIS <- function(beta, sigmae, D, y, x, covar, nj, bi, bibi, MIS,
                      n, d, q, p, n.covar, nlmodel = nlmodel) {
  logvero <- 0
  bi <- matrix(data = bi, nrow = n, ncol = q)
  D <- as.matrix(D)
  log_c <- log(p * (1 - p) / sigmae)

  # Normalize bibi to shape (1, n, q, q) or (n, q, q)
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
    x1 <- matrix(x[idx], ncol = 1L)
    cov1 <- if (n.covar > 0L) matrix(covar[idx, ], ncol = n.covar) else NULL

    bibij <- matrix(bibi_arr[j, , ], nrow = q, ncol = q)
    E_bi <- bi[j, ]
    V_bi <- bibij - E_bi %*% t(E_bi)
    V_bi <- (V_bi + t(V_bi)) / 2
    Bgen <- rmvnorm(n = MIS, mean = E_bi, sigma = V_bi)

    log_den <- vapply(seq_len(MIS), function(l) {
      mu_l <- if (n.covar > 0L) {
        as.numeric(nlmodel(x1, beta, Bgen[l, ], cov1))
      } else {
        as.numeric(nlmodel(x1, beta, Bgen[l, ]))
      }
      r_scaled <- (y1 - mu_l) / sigmae
      nj[j] * log_c - sum(ifelse(r_scaled < 0, (p - 1) * r_scaled, p * r_scaled))
    }, numeric(1L))

    log_prior <- dmvnorm(x = Bgen, mean = rep(0, q), sigma = D, log = TRUE)
    log_prop <- dmvnorm(x = Bgen, mean = E_bi, sigma = V_bi, log = TRUE)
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
