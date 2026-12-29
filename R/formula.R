##########################################################################################
# PINHEIRO & BATES (nlme-STYLE) FORMULA INTERFACE FOR QRNLMM
##########################################################################################

ss_catalog <- function() {
  list(
    SSlogis = list(
      input = "input",
      expr = quote(Asym / (1 + exp((xmid - input) / scal)))
    ),
    SSasymp = list(
      input = "input",
      expr = quote(Asym + (R0 - Asym) * exp(-exp(lrc) * input))
    ),
    SSasympOff = list(
      input = "input",
      expr = quote(Asym * (1 - exp(-exp(lrc) * (input - c0))))
    ),
    SSasympOrig = list(
      input = "input",
      expr = quote(Asym * (1 - exp(-exp(lrc) * input)))
    ),
    SSbiexp = list(
      input = "input",
      expr = quote(A1 * exp(-exp(lrc1) * input) + A2 * exp(-exp(lrc2) * input))
    ),
    SSfol = list(
      input = "input",
      expr = quote(Dose * exp(lKe + lKa - lCl) *
                     (exp(-exp(lKe) * input) - exp(-exp(lKa) * input)) /
                     (exp(lKa) - exp(lKe)))
    ),
    SSfpl = list(
      input = "input",
      expr = quote(A + (B - A) / (1 + exp((xmid - input) / scal)))
    ),
    SSgompertz = list(
      input = "x",
      expr = quote(Asym * exp(-b2 * (b3^x)))
    ),
    SSmicmen = list(
      input = "input",
      expr = quote((Vm * input) / (K + input))
    ),
    SSweibull = list(
      input = "x",
      expr = quote(Asym - Drop * exp(-exp(lrc) * (x^pwr)))
    )
  )
}

deparse_single_nl <- function(expr) {
  paste(deparse(expr, width.cutoff = 500L), collapse = " ")
}

expand_ss_calls <- function(expr) {
  cat_list <- ss_catalog()
  if (!is.call(expr)) {
    return(list(expr = expr, ss_name = NULL, ss_input_vars = character(0L)))
  }

  fn_sym <- expr[[1L]]
  fn_name <- if (is.symbol(fn_sym)) as.character(fn_sym) else ""

  # Recursively expand arguments first
  new_args <- as.list(expr)[-1L]
  for (i in seq_along(new_args)) {
    sub_res <- expand_ss_calls(new_args[[i]])
    new_args[[i]] <- sub_res$expr
  }
  expr_expanded <- as.call(c(list(fn_sym), new_args))

  if (fn_name %in% names(cat_list)) {
    spec <- cat_list[[fn_name]]
    ss_fun <- get(fn_name, envir = asNamespace("stats"))
    mc <- match.call(ss_fun, expr_expanded)
    arg_list <- as.list(mc)[-1L]
    expanded <- do.call(substitute, list(spec$expr, arg_list))
    input_expr <- arg_list[[spec$input]]
    input_vars <- if (!is.null(input_expr)) all.vars(input_expr) else character(0L)
    return(list(expr = expanded, ss_name = fn_name, ss_input_vars = input_vars))
  }

  list(expr = expr_expanded, ss_name = NULL, ss_input_vars = character(0L))
}

split_plus_names <- function(expr) {
  if (is.symbol(expr)) {
    return(as.character(expr))
  }
  if (is.call(expr) && identical(expr[[1L]], as.name("+"))) {
    return(c(split_plus_names(expr[[2L]]), split_plus_names(expr[[3L]])))
  }
  stop(sprintf("Expected parameter name(s) separated by '+', got '%s'.",
               deparse_single_nl(expr)))
}

parse_fixed_specs <- function(fixed) {
  if (inherits(fixed, "formula")) {
    fixed_list <- list(fixed)
  } else if (is.list(fixed) && length(fixed) > 0L) {
    fixed_list <- fixed
  } else {
    stop("'fixed' must be a two-sided formula (e.g., Asym + xmid + scal ~ 1) or a list of two-sided formulas.")
  }

  specs <- list()
  for (fm in fixed_list) {
    if (!inherits(fm, "formula") || length(fm) != 3L) {
      stop("Each entry in 'fixed' must be a two-sided formula (e.g., Asym ~ Variety or xmid + scal ~ 1).")
    }
    pars <- split_plus_names(fm[[2L]])
    rhs_fm <- as.formula(paste("~", deparse_single_nl(fm[[3L]])), env = environment(fm))
    for (p_name in pars) {
      if (p_name %in% names(specs)) {
        stop(sprintf("Parameter '%s' is specified more than once in 'fixed'.", p_name))
      }
      specs[[p_name]] <- rhs_fm
    }
  }
  specs
}

check_random_rhs_intercept <- function(rhs_expr) {
  rhs_chr <- gsub("\\s+", "", deparse_single_nl(rhs_expr))
  if (!(rhs_chr %in% c("1", "(1)"))) {
    stop("Only random intercepts (~ 1 | group) are supported per nonlinear parameter in QRNLMM.")
  }
}

parse_random_specs <- function(random, param_names, has_groups_arg) {
  if (inherits(random, "formula")) {
    rand_list <- list(random)
  } else if (is.list(random) && length(random) > 0L) {
    rand_list <- random
  } else {
    stop("'random' must be a formula (e.g., Asym + xmid ~ 1 | Plot or ~ 1 | Plot) or a list of formulas.")
  }

  re_params <- character(0L)
  group_expr <- NULL
  group_key <- NULL

  for (fm in rand_list) {
    if (!inherits(fm, "formula")) {
      stop("Each entry in 'random' must be a formula.")
    }

    if (length(fm) == 2L) {
      # One-sided shorthand: ~ 1 | group (all nonlinear parameters)
      rhs <- fm[[2L]]
      if (is.call(rhs) && identical(rhs[[1L]], as.name("|"))) {
        check_random_rhs_intercept(rhs[[2L]])
        g_cur <- rhs[[3L]]
      } else if (is.call(rhs) && identical(rhs[[1L]], as.name("||"))) {
        stop("Operator '||' is not supported in 'random'. Use '|'.")
      } else {
        check_random_rhs_intercept(rhs)
        g_cur <- NULL
      }
      pars <- param_names
    } else if (length(fm) == 3L) {
      pars <- split_plus_names(fm[[2L]])
      rhs <- fm[[3L]]
      if (is.call(rhs) && identical(rhs[[1L]], as.name("|"))) {
        check_random_rhs_intercept(rhs[[2L]])
        g_cur <- rhs[[3L]]
      } else if (is.call(rhs) && identical(rhs[[1L]], as.name("||"))) {
        stop("Operator '||' is not supported in 'random'. Use '|'.")
      } else {
        check_random_rhs_intercept(rhs)
        g_cur <- NULL
      }
    } else {
      stop("Invalid formula in 'random'.")
    }

    if (!is.null(g_cur)) {
      g_vars <- all.vars(g_cur)
      if ((is.call(g_cur) && identical(g_cur[[1L]], as.name("/"))) || length(g_vars) != 1L) {
        stop("Only a single grouping factor (e.g., | Plot) is supported in QRNLMM; nested grouping (| a/b) is not supported.")
      }
      g_chr <- deparse_single_nl(g_cur)
      if (is.null(group_key)) {
        group_key <- g_chr
        group_expr <- g_cur
      } else if (!identical(group_key, g_chr)) {
        stop("All entries in 'random' must share the same single grouping factor.")
      }
    }

    re_params <- c(re_params, pars)
  }

  re_params <- unique(re_params)
  bad_pars <- setdiff(re_params, param_names)
  if (length(bad_pars) > 0L) {
    stop(sprintf("Random parameter(s) not declared in 'fixed': %s.",
                 paste(bad_pars, collapse = ", ")))
  }
  if (length(re_params) == 0L) {
    stop("At least one random effect must be specified in 'random'.")
  }
  if (!is.null(group_expr) && has_groups_arg) {
    stop("Grouping factor is already specified in 'random'; do not also supply 'groups'.")
  }
  if (is.null(group_expr) && !has_groups_arg) {
    stop("Please specify a grouping factor via '| group' in 'random' or via the 'groups' argument.")
  }

  list(re_params = re_params, group_expr = group_expr)
}

substitute_ast <- function(expr, map) {
  if (is.symbol(expr)) {
    nm <- as.character(expr)
    if (nm %in% names(map)) {
      return(map[[nm]])
    }
    return(expr)
  }
  if (is.call(expr)) {
    fn <- expr[[1L]]
    args <- lapply(as.list(expr)[-1L], substitute_ast, map = map)
    return(as.call(c(list(fn), args)))
  }
  expr
}

build_covar_from_newdata <- function(newdata, finfo) {
  if (length(finfo$covar_specs) == 0L) {
    return(NA)
  }
  mm_cache <- list()
  for (par in names(finfo$fixed_terms)) {
    ft <- finfo$fixed_terms[[par]]
    if (length(all.vars(ft)) > 0L) {
      mf_p <- model.frame(ft, data = newdata, xlev = finfo$fixed_xlev[[par]], na.action = stats::na.pass)
      mm_cache[[par]] <- model.matrix(ft, mf_p)
    }
  }
  cols <- lapply(finfo$covar_specs, function(sp) {
    if (sp$kind == "model_var") {
      as.numeric(newdata[[sp$var]])
    } else {
      as.numeric(mm_cache[[sp$param]][, sp$col])
    }
  })
  mat <- do.call(cbind, cols)
  colnames(mat) <- vapply(finfo$covar_specs, function(sp) {
    if (sp$kind == "model_var") sp$var else paste0(sp$param, ".", sp$col)
  }, character(1L))
  mat
}

QRNLMM.formula <- function(model, data = NULL, fixed, random, groups = NULL,
                           start = NULL, subset, na.action = stats::na.omit, ...) {
  call <- match.call()
  if (!inherits(model, "formula") || length(model) != 3L) {
    stop("'model' must be a two-sided nonlinear formula (e.g., weight ~ Asym / (1 + exp((xmid - Time) / scal))).")
  }
  if (missing(fixed)) {
    stop("'fixed' must be supplied (e.g., fixed = Asym + xmid + scal ~ 1).")
  }
  if (missing(random)) {
    stop("'random' must be supplied (e.g., random = Asym + xmid + scal ~ 1 | Plot).")
  }

  f_env <- environment(model)
  if (is.null(f_env)) f_env <- parent.frame()

  groups_expr <- substitute(groups)
  has_groups_arg <- !missing(groups) && !is.null(groups_expr)

  fixed_specs <- parse_fixed_specs(fixed)
  param_names <- names(fixed_specs)
  rand_parsed <- parse_random_specs(random, param_names, has_groups_arg)
  re_params <- rand_parsed$re_params

  # Expand any stats::SS* self-starting calls to deriv()-compatible closed forms
  exp_res <- expand_ss_calls(model[[3L]])
  expanded_rhs <- exp_res$expr

  # Identify primary predictor x and any extra model variables (e.g., Dose in SSfol)
  rhs_vars <- all.vars(expanded_rhs)
  missing_pars <- setdiff(param_names, rhs_vars)
  if (length(missing_pars) > 0L) {
    stop(sprintf("Parameter(s) declared in 'fixed' do not appear in 'model': %s.",
                 paste(missing_pars, collapse = ", ")))
  }
  model_data_vars <- setdiff(rhs_vars, param_names)
  if (length(model_data_vars) == 0L) {
    stop("'model' must include at least one predictor variable (e.g., Time or x).")
  }
  if (length(exp_res$ss_input_vars) == 1L && exp_res$ss_input_vars %in% model_data_vars) {
    x_var <- exp_res$ss_input_vars
  } else {
    x_var <- model_data_vars[1L]
  }
  extra_model_vars <- setdiff(model_data_vars, x_var)

  # Resolve grouping expression / vector
  mf_env <- new.env(parent = f_env)
  if (!is.null(rand_parsed$group_expr)) {
    group_col_expr <- rand_parsed$group_expr
  } else {
    if (is.symbol(groups_expr) && is.data.frame(data) &&
        as.character(groups_expr) %in% names(data)) {
      group_col_expr <- groups_expr
    } else {
      g_val <- eval(groups_expr, parent.frame())
      if (inherits(g_val, "formula") && length(g_val) == 2L) {
        group_col_expr <- g_val[[2L]]
      } else if (is.character(g_val) && length(g_val) == 1L) {
        if (is.data.frame(data) && g_val %in% names(data)) {
          group_col_expr <- as.name(g_val)
        } else if (exists(g_val, envir = parent.frame(), inherits = TRUE)) {
          group_col_expr <- as.name(g_val)
        } else {
          stop(sprintf("Grouping column '%s' was not found in 'data' or the calling environment.", g_val))
        }
      } else {
        mf_env[[".qrnlmm_groups_tmp"]] <- g_val
        group_col_expr <- as.name(".qrnlmm_groups_tmp")
      }
    }
  }

  # Unified model.frame so subset and na.action apply jointly across all variables
  resp_expr <- model[[2L]]
  fixed_rhs_vars <- unique(unlist(lapply(fixed_specs, all.vars)))
  all_mf_vars <- unique(c(model_data_vars, fixed_rhs_vars, deparse_single_nl(group_col_expr)))
  comb_formula <- as.formula(
    paste(deparse_single_nl(resp_expr), "~", paste(all_mf_vars, collapse = " + ")),
    env = mf_env
  )

  mf_args <- list(formula = comb_formula, na.action = na.action)
  if (!is.null(data)) mf_args$data <- data
  if (!missing(subset)) mf_args$subset <- substitute(subset)
  mf <- eval(as.call(c(list(quote(stats::model.frame)), mf_args)), envir = parent.frame())

  y_vec <- as.numeric(model.response(mf))
  group_label <- deparse_single_nl(group_col_expr)
  groups_vec <- if (group_label %in% names(mf)) {
    mf[[group_label]]
  } else {
    eval(group_col_expr, envir = mf, enclos = mf_env)
  }
  if (length(groups_vec) != length(y_vec)) {
    stop("groups does not match the provided data. (length(y) != length(groups))")
  }
  if (anyNA(groups_vec)) stop("There are NA values in groups.")

  # Preserve first-appearance order and sort rows contiguously per group
  groups_fac <- factor(groups_vec, levels = unique(groups_vec))
  if (is.unsorted(as.integer(groups_fac))) {
    ord <- order(groups_fac)
    mf <- mf[ord, , drop = FALSE]
    y_vec <- y_vec[ord]
    groups_fac <- groups_fac[ord]
  }

  x_vec <- as.numeric(mf[[x_var]])

  # Build covar matrix, parameter index map, fixed/random names, and xlev metadata
  covar_cols <- list()
  covar_specs <- list()
  add_covar_col <- function(vec, spec, key) {
    existing <- attr(covar_cols, "keys")
    if (!is.null(existing) && key %in% existing) {
      return(match(key, existing))
    }
    idx <- length(covar_cols) + 1L
    covar_cols[[idx]] <<- as.numeric(vec)
    covar_specs[[idx]] <<- spec
    attr(covar_cols, "keys") <<- c(existing, key)
    idx
  }

  ast_map <- list()
  ast_map[[x_var]] <- as.name("x")
  for (mv in extra_model_vars) {
    c_idx <- add_covar_col(mf[[mv]], list(kind = "model_var", var = mv), paste0("var:", mv))
    ast_map[[mv]] <- str2lang(paste0("covar[", c_idx, "]"))
  }

  fixed_idx <- 0L
  fixed_names <- character(0L)
  random_names <- re_params
  fixed_terms <- list()
  fixed_xlev <- list()

  for (par in param_names) {
    ft <- terms(fixed_specs[[par]], data = mf)
    mf_p <- model.frame(ft, data = mf)
    mm <- model.matrix(ft, mf_p)
    fixed_terms[[par]] <- ft
    fixed_xlev[[par]] <- .getXlevels(ft, mf_p)

    mm_cn <- colnames(mm)
    intercept_only <- identical(mm_cn, "(Intercept)")
    parts <- character(0L)

    for (j in seq_along(mm_cn)) {
      fixed_idx <- fixed_idx + 1L
      cn <- mm_cn[j]
      if (cn == "(Intercept)") {
        fixed_names <- c(fixed_names, if (intercept_only) par else paste0(par, ".(Intercept)"))
        parts <- c(parts, paste0("fixed[", fixed_idx, "]"))
      } else {
        fixed_names <- c(fixed_names, paste0(par, ".", cn))
        c_key <- paste0("mm:", par, ":", cn)
        c_idx <- add_covar_col(mm[, j], list(kind = "mm_col", param = par, col = cn), c_key)
        parts <- c(parts, paste0("fixed[", fixed_idx, "]*covar[", c_idx, "]"))
      }
    }

    r_pos <- match(par, re_params)
    if (!is.na(r_pos)) {
      parts <- c(parts, paste0("random[", r_pos, "]"))
    }
    ast_map[[par]] <- str2lang(paste0("(", paste(parts, collapse = "+"), ")"))
  }

  exprNL_ast <- substitute_ast(expanded_rhs, ast_map)
  exprNL_chr <- deparse_single_nl(exprNL_ast)

  covar_mat <- if (length(covar_cols) == 0L) {
    NA
  } else {
    mat <- do.call(cbind, covar_cols)
    colnames(mat) <- vapply(covar_specs, function(sp) {
      if (sp$kind == "model_var") sp$var else paste0(sp$param, ".", sp$col)
    }, character(1L))
    mat
  }

  # Resolve starting values
  n_fixed <- length(fixed_names)
  if (is.null(start)) {
    if (!is.null(exp_res$ss_name) && n_fixed == length(param_names)) {
      init_try <- tryCatch(
        getInitial(model, data = mf),
        error = function(e) NULL
      )
      if (is.null(init_try) || any(!is.finite(init_try))) {
        stop("Could not compute automatic starting values via stats::getInitial(); please supply 'start'.")
      }
      if (!is.null(names(init_try)) && all(param_names %in% names(init_try))) {
        initial_vec <- as.numeric(init_try[param_names])
      } else if (length(init_try) == n_fixed) {
        initial_vec <- as.numeric(init_try)
      } else {
        stop("Automatic starting values did not match model parameters; please supply 'start'.")
      }
    } else {
      stop("Please provide starting values via 'start' (automatic 'getInitial()' is available only for bare SS* models with intercept-only 'fixed').")
    }
  } else {
    if (!is.numeric(start) || anyNA(start) || any(!is.finite(start))) {
      stop("'start' must contain finite numeric values with no NAs.")
    }
    if (length(start) != n_fixed) {
      stop(sprintf("'start' must have length %d matching fixed-effect parameters (%s).",
                   n_fixed, paste(fixed_names, collapse = ", ")))
    }
    if (!is.null(names(start)) && all(nzchar(names(start)))) {
      if (all(fixed_names %in% names(start))) {
        initial_vec <- as.numeric(start[fixed_names])
      } else if (n_fixed == length(param_names) && all(param_names %in% names(start))) {
        initial_vec <- as.numeric(start[param_names])
      } else {
        stop(sprintf("Names of 'start' must match: %s.", paste(fixed_names, collapse = ", ")))
      }
    } else {
      initial_vec <- as.numeric(start)
    }
  }

  out <- QRNLMM.default(
    y = y_vec, x = x_vec, groups = groups_fac,
    initial = initial_vec, exprNL = exprNL_chr,
    covar = covar_mat, ...
  )

  # Apply informative parameter and random-effect names
  if (is_multi_qrnlmm(out)) {
    for (k in seq_along(out)) {
      rownames(out[[k]]$res$table) <- fixed_names
      dimnames(out[[k]]$res$Psi) <- list(random_names, random_names)
    }
  } else {
    rownames(out$res$table) <- fixed_names
    dimnames(out$res$Psi) <- list(random_names, random_names)
  }

  finfo <- list(
    x_var = x_var,
    extra_model_vars = extra_model_vars,
    group_var = group_label,
    fixed_terms = fixed_terms,
    fixed_xlev = fixed_xlev,
    covar_specs = covar_specs,
    param_names = param_names,
    fixed_names = fixed_names,
    random_names = random_names,
    exprNL_chr = exprNL_chr
  )

  if (is_multi_qrnlmm(out)) {
    attr(out, "call") <- call
    attr(out, "model") <- model
    attr(out, "formula_info") <- finfo
  } else {
    out$call <- call
    out$model <- model
    out$formula_info <- finfo
  }
  out
}
