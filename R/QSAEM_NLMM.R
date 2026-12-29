####################################################################
# QUANTILE REGRESSION FOR NONLINEAR MIXED MODEL (C99 Bytecode VM)
####################################################################

QSAEM_NL <- function(y, x, nj, initial, exprNL, covar = NA, p = 0.5,
                     precision = 0.0001, M = 20, pc = 0.25, MaxIter = 500,
                     beta, sigmae, D, nlmodel, d, q, verbose = TRUE) {
  start.time <- Sys.time()

  n <- length(nj)
  N <- sum(nj)
  y <- as.double(y)
  x <- as.matrix(x)
  x_vec <- as.double(x[, 1L])
  n.covar <- if (all(is.na(covar))) 0L else ncol(as.matrix(covar))
  if (n.covar > 0L) {
    covar <- as.matrix(covar)
    storage.mode(covar) <- "double"
    covar_c <- covar
  } else {
    covar_c <- numeric(0L)
  }

  delta1 <- 0.001
  delta2 <- precision

  # Asymmetry parameters
  vp <- (1 - 2 * p) / (p * (1 - p))
  tp <- sqrt(2 / (p * (1 - p)))
  tp2 <- tp^2
  tp4_4 <- (tp^4) / 4

  MDel <- MElim(q)
  storage.mode(MDel) <- "double"
  ndiag <- (q * (1L + q)) %/% 2L
  npar <- d + 1L + ndiag

  # Compile nonlinear expression to RPN bytecode for pure-C evaluation (NULL falls back to R)
  bc <- compile_exprNL_bytecode(as.character(exprNL), d = d, q = q, nc = n.covar)
  use_c <- !is.null(bc)

  # Build symbolic gradient function once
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

  # Precompute argument lists for single vectorized gradient call per iteration
  cov_all_args <- if (n.covar > 0L) {
    lapply(seq_len(n.covar), function(cc) covar[, cc])
  } else {
    list()
  }
  zero_r_args <- rep(list(0), q)

  # Zero-based subject offsets for C engine
  ends <- cumsum(as.integer(nj))
  starts_0 <- as.integer(c(0L, ends[-n]))
  nj_int <- as.integer(nj)

  I_q <- diag(q)
  if (use_c) {
    SAEM_bi_c <- matrix(0, nrow = q, ncol = n)
    SAEM_bb_c <- array(0, dim = c(q, q, n))
    for (j in seq_len(n)) SAEM_bb_c[, , j] <- I_q
    SAEM_VGi_c <- matrix(0, nrow = npar, ncol = n)
    SAEM_sig_c <- numeric(n)
    SAEM_Hbeta_c <- array(0, dim = c(d, d, n))
  } else {
    starts_1 <- c(1L, ends[-n] + 1L)
    idx_list <- vector("list", n)
    y_list <- vector("list", n)
    x_list <- vector("list", n)
    cov_list <- vector("list", n)
    SAEM_bi <- matrix(0, nrow = n, ncol = q)
    SAEM_bb <- array(0, dim = c(n, q, q))
    SAEM_VGi <- matrix(0, nrow = n, ncol = npar)
    SAEM_sig <- numeric(n)
    SAEM_Hbeta <- array(0, dim = c(n, d, d))
    for (j in seq_len(n)) {
      idx <- starts_1[j]:ends[j]
      idx_list[[j]] <- idx
      y_list[[j]] <- y[idx]
      x_list[[j]] <- x_vec[idx]
      cov_list[[j]] <- if (n.covar > 0L) covar[idx, , drop = FALSE] else NULL
      SAEM_bb[j, , ] <- I_q
    }
  }

  critval <- 1L
  count <- 0L
  D <- as.matrix(D)
  storage.mode(D) <- "double"
  beta <- as.double(beta)
  sigmae <- as.double(sigmae)
  p <- as.double(p)
  M <- as.integer(M)
  nc_int <- as.integer(n.covar)

  teta <- c(beta, sigmae, D[upper.tri(D, diag = TRUE)])
  tetam <- matrix(data = NA_real_, nrow = npar, ncol = MaxIter)
  EPV <- matrix(0, nrow = npar, ncol = MaxIter)

  if (pc == 1) {
    seqq <- rep(1, pc * MaxIter)
  } else {
    seqq <- c(rep(1, pc * MaxIter), (1 / ((((pc * MaxIter) + 1):MaxIter) - (pc * MaxIter))))
    seqq <- c(rep(1, MaxIter - length(seqq)), seqq)
  }

  pb <- NULL
  if (isTRUE(verbose)) {
    cat(sprintf("QRNLMM via SAEM (p = %s, MaxIter = %d)\n", format(p), MaxIter))
    pb <- txtProgressBar(min = 0, max = MaxIter, initial = 0, style = 3)
    on.exit(if (!is.null(pb)) close(pb), add = TRUE)
  }

  while (critval < 3L) {
    count <- count + 1L
    gamma_k <- as.double(seqq[count])
    one_m_g <- 1 - gamma_k

    # Hoist matrix inverses, scalar constants, and vectorized gradient call
    D <- 0.5 * (D + t(D))
    invD <- chol2inv(.chol_psd(D, jitter = 1e-10))
    storage.mode(invD) <- "double"
    MKronD <- 0.5 * (MDel %*% kronecker(invD, invD))
    storage.mode(MKronD) <- "double"

    grad_raw <- attr(do.call(dd, c(list(x_vec), as.list(beta), cov_all_args, zero_r_args)), "gradient")
    if (is.matrix(grad_raw) && nrow(grad_raw) == N) {
      grad_all <- grad_raw
    } else {
      grad_all <- matrix(as.numeric(grad_raw), nrow = N, ncol = d, byrow = (length(grad_raw) == d))
    }
    storage.mode(grad_all) <- "double"

    if (use_c) {
      step <- .Call(
        C_qrnlmm_saem_iter,
        y, x_vec, covar_c, nc_int,
        grad_all, starts_0, nj_int,
        beta, sigmae, D, invD, MKronD,
        p, M, gamma_k,
        bc$ops, bc$args, bc$consts,
        SAEM_bi_c, SAEM_bb_c, SAEM_VGi_c, SAEM_sig_c, SAEM_Hbeta_c
      )
      SAEM_bi_c <- step$bi
      SAEM_bb_c <- step$bb
      SAEM_VGi_c <- step$VGi
      SAEM_sig_c <- step$sig
      SAEM_Hbeta_c <- step$Hbeta
      sumsig <- step$sumsig
      sumD <- step$sumD
      sumb1 <- step$sumb1
      sumb2 <- step$sumb2
      IE <- tcrossprod(SAEM_VGi_c)
    } else {
      psi <- tp2 / (4 * sigmae)
      inv_psi <- 1 / psi
      inv_sig_tp2 <- 1 / (sigmae * tp2)
      inv_2tp2_sig2 <- 1 / (2 * tp2 * (sigmae^2))

      sumD <- matrix(0, nrow = q, ncol = q)
      sumsig <- 0
      sumb1 <- numeric(d)
      sumb2 <- matrix(0, nrow = d, ncol = d)

      for (j in seq_len(n)) {
        nj_j <- nj[j]
        idx <- idx_list[[j]]
        y1 <- y_list[[j]]
        x1 <- x_list[[j]]
        cov1 <- if (n.covar > 0L) cov_list[[j]] else NULL
        grad <- grad_all[idx, , drop = FALSE]

        bmetro <- MHbi2(
          j = j, M = M, y1 = y1, x1 = x1, cov1 = cov1,
          bi = SAEM_bi[j, ],
          bibi = matrix(SAEM_bb[j, , ], nrow = q, ncol = q),
          d = d, q = q, p = p, nj = nj,
          beta = beta, sigmae = sigmae, D = D,
          nlmodel = nlmodel, invD = invD
        )

        mu_mat <- matrix(NA_real_, nrow = nj_j, ncol = M)
        if (n.covar > 0L) {
          for (l in seq_len(M)) {
            mu_mat[, l] <- as.numeric(nlmodel(x1, beta, bmetro[, l], cov1))
          }
        } else {
          for (l in seq_len(M)) {
            mu_mat[, l] <- as.numeric(nlmodel(x1, beta, bmetro[, l]))
          }
        }

        res_mat <- y1 - mu_mat
        chi_mat <- pmax((res_mat^2) * inv_sig_tp2, 1e-8)

        ui_mat <- sqrt(chi_mat * inv_psi) + inv_psi
        dui_mat <- sqrt(psi / chi_mat)

        Msig_vec <- colSums(dui_mat * (res_mat^2) - 2 * vp * res_mat + tp4_4 * ui_mat)
        E_sig <- mean(Msig_vec)
        E_bi <- rowMeans(bmetro)
        E_bb <- tcrossprod(bmetro) / M
        E_dui <- rowMeans(dui_mat)

        GG1_mean <- -inv_sig_tp2 * as.numeric(crossprod(grad, 2 * vp - 2 * rowMeans(dui_mat * res_mat)))
        GG2_mean <- -1.5 * nj_j / sigmae + inv_2tp2_sig2 * E_sig
        GG3_mean <- as.numeric(MKronD %*% as.vector(E_bb - D))
        E_VGi <- c(GG1_mean, GG2_mean, GG3_mean)
        E_Hbeta <- -inv_sig_tp2 * crossprod(grad, grad * E_dui)

        bb_j <- one_m_g * matrix(SAEM_bb[j, , ], nrow = q, ncol = q) + gamma_k * E_bb
        sig_j <- one_m_g * SAEM_sig[j] + gamma_k * E_sig
        bi_j <- one_m_g * SAEM_bi[j, ] + gamma_k * E_bi
        VGi_j <- one_m_g * SAEM_VGi[j, ] + gamma_k * E_VGi
        Hb_j <- one_m_g * matrix(SAEM_Hbeta[j, , ], nrow = d, ncol = d) + gamma_k * E_Hbeta

        SAEM_bb[j, , ] <- bb_j
        SAEM_sig[j] <- sig_j
        SAEM_bi[j, ] <- bi_j
        SAEM_VGi[j, ] <- VGi_j
        SAEM_Hbeta[j, , ] <- Hb_j

        sumsig <- sumsig + sig_j
        sumD <- sumD + bb_j
        sumb1 <- sumb1 + VGi_j[seq_len(d)]
        sumb2 <- sumb2 + Hb_j
      }
      IE <- crossprod(SAEM_VGi)
    }

    ssumb2 <- tryCatch(
      solve(-sumb2),
      error = function(e) {
        stop("Error trying to compute an inverse of a matrix involved in beta. Frequently, for nonlinear models this happens when the initial values are not suitable.")
      }
    )

    beta <- as.double(beta + ssumb2 %*% sumb1)
    D <- sumD / n
    D <- 0.5 * (D + t(D))
    sigmae <- as.double(sumsig / (3 * N * tp2))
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

  if (use_c) {
    bi_final <- t(SAEM_bi_c)
    bb_final <- aperm(SAEM_bb_c, c(3L, 1L, 2L))
  } else {
    bi_final <- SAEM_bi
    bb_final <- SAEM_bb
  }

  loglik <- logveroIS(
    beta = beta, sigmae = sigmae, D = D, y = y, x = x, covar = covar,
    nj = nj, bi = bi_final, bibi = bb_final,
    MIS = 500, n = n, d = d, q = q, p = p, n.covar = n.covar,
    nlmodel = nlmodel, bc = bc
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
