##########################################################################################
# INPUT VALIDATION HELPERS FOR QRNLMM
##########################################################################################

is_missing_init <- function(val) {
  is.null(val) || (length(val) == 1L && is.na(val))
}

validate_qrnlmm_inputs <- function(y, x, groups, initial, exprNL, covar = NA,
                                   p = 0.5, precision = 0.0001, MaxIter = 500,
                                   M = 20, cp = 0.5, beta = NA, sigma = NA,
                                   Psi = NA, show.convergence = TRUE, CI = 95,
                                   verbose = TRUE, n.chains = NULL) {
  if (!is.character(exprNL) && !is.expression(exprNL)) {
    stop("exprNL must be of class expression or character.")
  }
  expr_chr <- as.character(exprNL)
  if (length(expr_chr) != 1L || is.na(expr_chr) || !nzchar(trimws(expr_chr))) {
    stop("exprNL must be a single non-empty character string or expression.")
  }

  resexp <- validate_str(expr_chr)
  if (nchar(resexp) > 0L) {
    cat("\nSome defined variables or math expressions were not recognized:\n\n")
    cat(resexp, "\n\n")
    cat("* For the NL function only 'x', 'covar', 'fixed' and 'random' can be defined.\n\n")
    cat("* For differentiation, deriv() recognizes +, -, *, / and ^, and the single-variable functions exp, log, sin, cos, tan, sinh, cosh, sqrt, pnorm, dnorm, asin, acos, atan, gamma, lgamma, digamma and trigamma, as well as psigamma.\n")
    stop(paste0("Expression(s) \"", resexp, "\" not recognized. See details above."))
  }

  dqnc <- countall(expr_chr)
  d <- dqnc[1L]
  q <- dqnc[2L]
  nc <- dqnc[3L]
  if (d < 1L) stop("exprNL must declare at least one fixed effect (e.g., fixed[1]).")
  if (q < 1L) stop("exprNL must declare at least one random effect (e.g., random[1]).")

  # Required data present
  if (length(x) == 0L || length(y) == 0L || length(groups) == 0L || length(initial) == 0L) {
    stop("All required arguments (y, x, groups, initial, exprNL) must be provided.")
  }

  # Missing values
  if (anyNA(y)) stop("There are NA values in y.")
  if (anyNA(x)) stop("There are NA values in x.")
  if (anyNA(groups)) stop("There are NA values in groups.")
  if (anyNA(initial)) stop("There are NA values in initial.")

  # Dimensions & types
  y_mat <- as.matrix(y)
  if (ncol(y_mat) != 1L) stop("y must have just one column.")
  y_vec <- as.numeric(y_mat[, 1L])
  if (!is.numeric(y_vec) || any(!is.finite(y_vec))) {
    stop("y must contain finite numeric values.")
  }

  x_mat <- as.matrix(x)
  if (ncol(x_mat) != 1L) stop("x must have just one column.")
  x_vec <- as.numeric(x_mat[, 1L])
  if (!is.numeric(x_vec) || any(!is.finite(x_vec))) {
    stop("x must contain finite numeric values.")
  }

  n_obs <- length(y_vec)
  if (length(groups) != n_obs) {
    stop("groups does not match the provided data. (length(y) != length(groups))")
  }
  if (length(x_vec) != n_obs) {
    stop("x variable does not have the same number of rows as y.")
  }

  if (!is.numeric(initial) || any(!is.finite(initial))) {
    stop("The vector of initial parameters must contain finite numeric values.")
  }
  if (length(initial) != d) {
    stop("The vector of initial parameters must have dimension equal to the number of fixed effects declared in exprNL.")
  }

  # Covariates validation (safe for matrices/data.frames in R >= 4.2)
  covar_out <- NA
  if (is_missing_init(covar)) {
    if (nc > 0L) {
      stop("Covariates declared in exprNL must be supplied via 'covar'.")
    }
  } else {
    if (anyNA(covar)) stop("There are NA values in covar.")
    covar_mat <- as.matrix(covar)
    if (!is.numeric(covar_mat) || any(!is.finite(covar_mat))) {
      stop("covar must contain finite numeric values.")
    }
    if (nrow(covar_mat) != n_obs) {
      stop("covar variable does not have the same number of rows as y.")
    }
    if (nc != ncol(covar_mat)) {
      stop("The number of declared covariates in exprNL must coincide with the number of columns of covar.")
    }
    covar_out <- covar_mat
  }

  # Quantiles and control parameters
  if (!is.numeric(p) || length(p) == 0L || anyNA(p) || any(!is.finite(p))) {
    stop("p must contain finite numeric values in (0,1).")
  }
  if (length(p) == 1L) {
    if (p <= 0 || p >= 1) stop("p must be a real number in (0,1).")
  } else {
    if (any(p <= 0 | p >= 1)) stop("p vector must contain real values in (0,1).")
  }

  if (!is.numeric(precision) || length(precision) != 1L || is.na(precision) ||
      !is.finite(precision) || precision <= 0) {
    stop("precision must be a positive finite number.")
  }
  if (!is.numeric(MaxIter) || length(MaxIter) != 1L || is.na(MaxIter) ||
      !is.finite(MaxIter) || MaxIter <= 0 || (MaxIter %% 1 != 0)) {
    stop("MaxIter must be a positive integer value.")
  }
  if (!is.numeric(M) || length(M) != 1L || is.na(M) ||
      !is.finite(M) || M <= 0 || (M %% 1 != 0)) {
    stop("M must be a positive integer value.")
  }
  if (!is.numeric(cp) || length(cp) != 1L || is.na(cp) ||
      !is.finite(cp) || cp < 0 || cp > 1) {
    stop("cp must be a real number in [0,1].")
  }
  if (!is.logical(show.convergence) || length(show.convergence) != 1L || is.na(show.convergence)) {
    stop("show.convergence must be TRUE or FALSE.")
  }
  if (!is.logical(verbose) || length(verbose) != 1L || is.na(verbose)) {
    stop("verbose must be TRUE or FALSE.")
  }
  n_chains_out <- NULL
  if (!is.null(n.chains)) {
    if (!is.numeric(n.chains) || length(n.chains) != 1L || is.na(n.chains) ||
        !is.finite(n.chains) || n.chains < 1 || (n.chains %% 1 != 0)) {
      stop("n.chains must be NULL or a positive integer.")
    }
    n_chains_out <- as.integer(n.chains)
  }
  if (!is.numeric(CI) || length(CI) != 1L || is.na(CI) ||
      !is.finite(CI) || CI <= 0 || CI >= 100) {
    stop("CI must be a real number in (0,100).")
  }

  # Optional initial parameter overrides
  beta_out <- NULL
  if (!is_missing_init(beta)) {
    if (!is.numeric(beta) || anyNA(beta) || any(!is.finite(beta))) {
      stop("beta must contain finite numeric values with no NAs.")
    }
    if (length(beta) != d) {
      stop("beta must have dimension equal to the number of fixed effects declared in exprNL.")
    }
    beta_out <- as.numeric(beta)
  }

  sigma_out <- NULL
  if (!is_missing_init(sigma)) {
    if (!is.numeric(sigma) || length(sigma) != 1L || is.na(sigma) ||
        !is.finite(sigma) || sigma <= 0) {
      stop("sigma must be a positive finite real number.")
    }
    sigma_out <- as.numeric(sigma)
  }

  Psi_out <- NULL
  if (!is_missing_init(Psi)) {
    Psi_mat <- as.matrix(Psi)
    if (!is.numeric(Psi_mat) || anyNA(Psi_mat) || any(!is.finite(Psi_mat))) {
      stop("Psi must contain finite numeric values with no NAs.")
    }
    if (ncol(Psi_mat) != q || nrow(Psi_mat) != q) {
      stop("Psi must be a square matrix of dimensions equal to the number of random effects declared in exprNL.")
    }
    if (!isSymmetric(Psi_mat, tol = 1e-8)) {
      stop("Psi must be a square symmetric real positive definite matrix.")
    }
    Psi_mat <- (Psi_mat + t(Psi_mat)) / 2
    eig_vals <- eigen(Psi_mat, symmetric = TRUE, only.values = TRUE)$values
    if (any(eig_vals <= 0)) {
      stop("Psi must be a square symmetric real positive definite matrix.")
    }
    Psi_out <- Psi_mat
  }

  groups_fac <- factor(groups, levels = unique(groups))
  nj <- as.numeric(table(groups_fac))
  if (length(nj) == 0L || sum(nj) != n_obs) {
    stop("nj does not match the provided data. (length(y) != sum(nj))")
  }

  list(
    y = y_vec,
    x = x_vec,
    groups = groups_fac,
    nj = nj,
    initial = as.numeric(initial),
    expr_chr = expr_chr,
    covar = covar_out,
    p = if (length(p) == 1L) p else sort(unique(p)),
    d = d,
    q = q,
    nc = nc,
    beta = beta_out,
    sigma = sigma_out,
    Psi = Psi_out,
    n.chains = n_chains_out
  )
}
