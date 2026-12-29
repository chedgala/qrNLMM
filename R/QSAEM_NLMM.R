QSAEM_NL <- function(y, x, nj, initial, exprNL, covar = NA, p = 0.5,
                     precision = 0.0001, M = 20, pc = 0.25, MaxIter = 500,
                     beta, sigmae, D, nlmodel, d, q, verbose = TRUE) {
  start.time <- Sys.time()

  n <- length(nj)
  N <- sum(nj)
  n.covar <- if (all(is.na(covar))) 0L else ncol(as.matrix(covar))
  if (n.covar > 0L) covar <- as.matrix(covar)

  delta1 <- 0.001
  delta2 <- precision

  # Asymmetry parameters
  vp <- (1 - 2 * p) / (p * (1 - p))
  tp <- sqrt(2 / (p * (1 - p)))

  MDel <- MElim(q)
  ndiag <- (q * (1L + q)) %/% 2L
  npar <- d + 1L + ndiag

  # Build symbolic gradient function
  exprFX <- gsub("\\]|\\[", "", as.character(exprNL))
  paste1 <- paste0("\"fixed", seq_len(d), "\"", collapse = ",")
  paste2 <- paste0("fixed", seq_len(d), collapse = ",")
  pasteA <- if (n.covar > 0L) paste0("covar", seq_len(n.covar), collapse = ",") else ""
  paste4 <- if (n.covar == 0L) {
    paste("x", paste2, sep = ",")
  } else {
    paste("x", paste2, pasteA, sep = ",")
  }
  paste5 <- paste0("random", seq_len(q), collapse = ",")
  paste6 <- paste0("deriv( ~ ", exprFX, ",c(", paste1, "),function(", paste4, ",", paste5, "){})")
  dd <- eval(parse(text = paste6))

  critval <- 1L
  count <- 0L
  D <- as.matrix(D)
  teta <- c(beta, sigmae, D[upper.tri(D, diag = TRUE)])
  tetam <- matrix(data = NA_real_, nrow = npar, ncol = MaxIter)
  EPV <- matrix(0, nrow = npar, ncol = MaxIter)

  if (pc == 1) {
    seqq <- rep(1, pc * MaxIter)
  } else {
    seqq <- c(rep(1, pc * MaxIter), (1 / ((((pc * MaxIter) + 1):MaxIter) - (pc * MaxIter))))
    seqq <- c(rep(1, MaxIter - length(seqq)), seqq)
  }

  SAEM_bb <- array(data = 0, dim = c(MaxIter + 1L, n, q, q))
  SAEM_bi <- array(data = 0, dim = c(MaxIter + 1L, n, q))
  SAEM_VGi <- array(data = 0, dim = c(MaxIter + 1L, n, npar))
  SAEM_sig <- array(data = 0, dim = c(MaxIter + 1L, n))
  SAEM_Hbeta <- array(data = 0, dim = c(MaxIter + 1L, n, d, d))

  for (j in seq_len(n)) {
    SAEM_bb[count + 1L, j, , ] <- diag(q)
  }

  pb <- NULL
  if (isTRUE(verbose)) {
    cat(sprintf("QRNLMM via SAEM (p = %s, MaxIter = %d)\n", format(p), MaxIter))
    pb <- txtProgressBar(min = 0, max = MaxIter, initial = 0, style = 3)
    on.exit(if (!is.null(pb)) close(pb), add = TRUE)
  }

  x <- as.matrix(x)

  while (critval < 3L) {
    count <- count + 1L

    sumb1 <- matrix(data = 0, nrow = d, ncol = 1L)
    sumb2 <- matrix(data = 0, nrow = d, ncol = d)
    sumD <- matrix(data = 0, nrow = q, ncol = q)
    sumsig <- 0
    IE <- 0

    for (j in seq_len(n)) {
      idx <- (sum(nj[1:j - 1]) + 1L):(sum(nj[1:j]))
      y1 <- y[idx]
      x1 <- matrix(x[idx, ], ncol = 1L)
      cov1 <- if (n.covar > 0L) matrix(covar[idx, ], ncol = n.covar) else NULL
      v1s <- matrix(data = 1, nrow = nj[j], ncol = 1L)

      ##########################################################################
      # E-STEP
      ##########################################################################

      ui <- matrix(0, nrow = nj[j], ncol = 1L)
      Dui <- matrix(0, nrow = nj[j], ncol = nj[j])
      VGi <- matrix(data = 0, nrow = npar, ncol = M)
      Msig <- numeric(M)
      Mbb <- array(NA_real_, dim = c(q, q, M))
      Hbeta <- array(NA_real_, dim = c(d, d, M))

      bmetro <- matrix(
        MHbi2(j = j, M = M, y1 = y1, x1 = x1, cov1 = cov1,
              bi = as.matrix(SAEM_bi[count, j, ]),
              bibi = matrix(SAEM_bb[count, j, , ], nrow = q, ncol = q),
              d = d, q = q, p = p, nj = nj,
              beta = beta, sigmae = sigmae, D = D,
              nlmodel = nlmodel),
        nrow = q, ncol = M
      )

      paste_b <- paste0("beta[", seq_len(d), "]", collapse = ",")
      paste_c <- if (n.covar == 0L) "" else paste0(",", paste0("cov1[,", seq_len(n.covar), "]", collapse = ","))
      paste_g <- paste0("attr(dd(x1,", paste_b, paste_c, ",", paste(rep(0, q), collapse = ","), "),\"gradient\")")
      grad <- eval(parse(text = paste_g))

      psi <- (tp^2) / (4 * sigmae)
      invD <- solve(D)
      kronD <- kronecker(X = invD, Y = invD)

      for (l in seq_len(M)) {
        bl <- bmetro[, l]
        mu_vec <- if (n.covar > 0L) {
          nlmodel(x1, beta, bl, cov1)
        } else {
          nlmodel(x1, beta, bl)
        }
        mu_vec <- as.numeric(mu_vec)

        for (k in seq_len(nj[j])) {
          chi <- ((y1[k] - mu_vec[k])^2) / (sigmae * tp^2)
          if (chi < 1e-8) chi <- 1e-8

          ui[k] <- Egig(lambda = 0.5, chi = chi, psi = psi, func = "x")
          Dui[k, k] <- Egig(lambda = 0.5, chi = chi, psi = psi, func = "1/x")
        }

        Msig[l] <- as.numeric(
          t(y1) %*% Dui %*% y1 - 2 * vp * t(y1) %*% v1s + ((tp^4) / 4) * t(ui) %*% v1s -
            2 * t(y1) %*% Dui %*% mu_vec +
            2 * vp * t(v1s) %*% mu_vec +
            t(mu_vec) %*% Dui %*% mu_vec
        )

        Mbb[, , l] <- bl %*% t(bl)

        GG1 <- -(1 / (sigmae * tp^2)) * t(grad) %*% (2 * vp * v1s + 2 * Dui %*% mu_vec - 2 * Dui %*% y1)
        GG2 <- -(3 / 2) * nj[j] * (1 / sigmae) + (1 / (2 * (tp^2) * (sigmae^2))) * Msig[l]
        GG3 <- (1 / 2) * MDel %*% kronD %*% as.vector(Mbb[, , l] - D)
        VGi[, l] <- rbind(GG1, GG2, GG3)

        Hbeta[, , l] <- -(1 / (sigmae * tp^2)) * t(grad) %*% Dui %*% grad
      }

      E_bi <- apply(bmetro, 1, mean)
      E_bb <- apply(Mbb, c(1, 2), mean)
      E_sig <- mean(Msig)
      E_VGi <- apply(VGi, 1, mean)
      E_Hbeta <- apply(Hbeta, c(1, 2), mean)

      SAEM_bb[count + 1L, j, , ] <- SAEM_bb[count, j, , ] + seqq[count] * (E_bb - SAEM_bb[count, j, , ])
      SAEM_sig[count + 1L, j] <- SAEM_sig[count, j] + seqq[count] * (E_sig - SAEM_sig[count, j])
      SAEM_bi[count + 1L, j, ] <- SAEM_bi[count, j, ] + seqq[count] * (E_bi - SAEM_bi[count, j, ])
      SAEM_VGi[count + 1L, j, ] <- SAEM_VGi[count, j, ] + seqq[count] * (E_VGi - SAEM_VGi[count, j, ])
      SAEM_Hbeta[count + 1L, j, , ] <- SAEM_Hbeta[count, j, , ] + seqq[count] * (E_Hbeta - SAEM_Hbeta[count, j, , ])

      ##########################################################################
      # M-STEP
      ##########################################################################

      sumsig <- sumsig + SAEM_sig[count + 1L, j]
      sumD <- sumD + matrix(SAEM_bb[count + 1L, j, , ], nrow = q, ncol = q)
      sumb1 <- sumb1 + SAEM_VGi[count + 1L, j, seq_len(d)]
      sumb2 <- sumb2 + matrix(SAEM_Hbeta[count + 1L, j, , ], nrow = d, ncol = d)
      IE <- IE + SAEM_VGi[count + 1L, j, ] %*% t(SAEM_VGi[count + 1L, j, ])
    }

    ssumb2 <- tryCatch(
      solve(-sumb2),
      error = function(e) {
        stop("Error trying to compute an inverse of a matrix involved in beta. Frequently, for nonlinear models this happens when the initial values are not suitable.")
      }
    )

    beta <- as.numeric(beta + ssumb2 %*% sumb1)
    D <- (sumD / n)
    D <- (D + t(D)) / 2
    sigmae <- as.numeric(sumsig / (3 * N * tp^2))
    EP <- sqrt(diag(tryCatch(solve(IE), error = function(e) diag(npar))))
    EPV[, count] <- EP

    param <- teta
    teta <- c(beta, sigmae, D[upper.tri(D, diag = TRUE)])
    criterio <- abs(teta - param) / (abs(param) + delta1)

    if (max(criterio) < delta2) {
      critval <- critval + 1L
    } else {
      critval <- 0L
    }

    tetam[, count] <- teta
    if (!is.null(pb)) setTxtProgressBar(pb, count)

    if (count == MaxIter) critval <- 10L
  }

  bi_final <- matrix(SAEM_bi[count + 1L, , ], nrow = n, ncol = q)
  loglik <- logveroIS(
    beta = beta, sigmae = sigmae, D = D, y = y, x = x, covar = covar,
    nj = nj, bi = bi_final, bibi = SAEM_bb[count + 1L, , , , drop = FALSE],
    MIS = 500, n = n, d = d, q = q, p = p, n.covar = n.covar, nlmodel = nlmodel
  )

  AIC <- -2 * loglik + 2 * npar
  BIC <- -2 * loglik + log(N) * npar
  HQ <- -2 * loglik + 2 * log(log(N)) * npar
  table <- data.frame(
    beta, EP[seq_len(d)], beta / EP[seq_len(d)],
    2 * pnorm(abs(beta / EP[seq_len(d)]), lower.tail = FALSE)
  )
  rownames(table) <- paste("beta", seq_len(d))
  colnames(table) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")

  end.time <- Sys.time()
  time.taken <- end.time - start.time

  res <- list(
    quantile = p, nlmodel = nlmodel, iter = count,
    criterio = max(criterio), beta = beta,
    weights = bi_final,
    sigmae = sigmae, D = D, EP = EP,
    table = table,
    loglik = loglik, AIC = AIC, BIC = BIC, HQ = HQ,
    time = time.taken
  )
  conv <- list(teta = tetam[, seq_len(count), drop = FALSE],
               EPV = EPV[, seq_len(count), drop = FALSE])
  obj.out <- list(conv = conv, res = res)

  if (!is.null(pb)) {
    setTxtProgressBar(pb, MaxIter)
    close(pb)
    pb <- NULL
    if (count == MaxIter) {
      cat(sprintf("MaxIter reached (%d/%d) - 100%% done\n", count, MaxIter))
    } else {
      cat(sprintf("Convergence reached at iteration %d/%d - 100%% done\n", count, MaxIter))
    }
  }

  class(obj.out) <- "QSAEM_NL"
  return(obj.out)
}
