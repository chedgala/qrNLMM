####################################################################
# RPN BYTECODE COMPILER FOR NONLINEAR EXPRESSIONS (exprNL)
####################################################################

compile_exprNL_bytecode <- function(expr_chr, d, q, nc = 0L) {
  if (!is.character(expr_chr) || length(expr_chr) != 1L || !nzchar(trimws(expr_chr))) {
    return(NULL)
  }

  ast <- tryCatch(str2lang(expr_chr), error = function(e) NULL)
  if (is.null(ast)) return(NULL)

  ops <- integer(0L)
  args <- integer(0L)
  consts <- numeric(0L)
  ok <- TRUE
  stack_cur <- 0L
  stack_max <- 0L

  emit <- function(op, arg = 0L, pop = 0L, push = 0L) {
    if (!ok) return(invisible(NULL))
    ops <<- c(ops, as.integer(op))
    args <<- c(args, as.integer(arg))
    stack_cur <<- stack_cur - as.integer(pop) + as.integer(push)
    if (stack_cur < 0L || stack_cur > 256L) {
      ok <<- FALSE
      return(invisible(NULL))
    }
    if (stack_cur > stack_max) stack_max <<- stack_cur
    invisible(NULL)
  }

  add_const <- function(val) {
    val <- as.numeric(val)
    if (length(val) != 1L || !is.finite(val)) {
      ok <<- FALSE
      return(0L)
    }
    consts <<- c(consts, val)
    length(consts) - 1L
  }

  unary_map <- c(
    exp      = 20L,
    log      = 21L,
    sinh     = 23L,
    cosh     = 24L,
    sqrt     = 25L,
    pnorm    = 26L,
    dnorm    = 27L,
    asin     = 28L,
    acos     = 29L,
    atan     = 30L,
    lgamma   = 31L,
    digamma  = 32L,
    trigamma = 33L,
    psigamma = 34L,
    sin      = 36L,
    cos      = 37L,
    tan      = 38L,
    gamma    = 39L
  )

  binary_map <- c(
    "+" = 10L,
    "-" = 11L,
    "*" = 12L,
    "/" = 13L,
    "^" = 14L
  )

  compile_node <- function(node) {
    if (!ok) return(invisible(NULL))

    if (is.numeric(node) && length(node) == 1L) {
      c_idx <- add_const(node)
      emit(1L, c_idx, pop = 0L, push = 1L)
      return(invisible(NULL))
    }

    if (is.symbol(node)) {
      nm <- as.character(node)
      if (nm == "x") {
        emit(2L, 0L, pop = 0L, push = 1L)
        return(invisible(NULL))
      }
      if (nm == "pi") {
        c_idx <- add_const(pi)
        emit(1L, c_idx, pop = 0L, push = 1L)
        return(invisible(NULL))
      }
      ok <<- FALSE
      return(invisible(NULL))
    }

    if (is.call(node)) {
      fn_sym <- node[[1L]]
      if (!is.symbol(fn_sym)) {
        ok <<- FALSE
        return(invisible(NULL))
      }
      fn <- as.character(fn_sym)
      n_args <- length(node) - 1L

      if (fn == "(" && n_args == 1L) {
        compile_node(node[[2L]])
        return(invisible(NULL))
      }

      if (fn == "[") {
        if (!is.symbol(node[[2L]])) {
          ok <<- FALSE
          return(invisible(NULL))
        }
        vname <- as.character(node[[2L]])
        if (vname == "fixed" && n_args == 2L && is.numeric(node[[3L]]) && length(node[[3L]]) == 1L) {
          idx <- as.integer(node[[3L]])
          if (is.na(idx) || idx < 1L || idx > d) {
            ok <<- FALSE
            return(invisible(NULL))
          }
          emit(3L, idx - 1L, pop = 0L, push = 1L)
          return(invisible(NULL))
        }
        if (vname == "random" && n_args == 2L && is.numeric(node[[3L]]) && length(node[[3L]]) == 1L) {
          idx <- as.integer(node[[3L]])
          if (is.na(idx) || idx < 1L || idx > q) {
            ok <<- FALSE
            return(invisible(NULL))
          }
          emit(4L, idx - 1L, pop = 0L, push = 1L)
          return(invisible(NULL))
        }
        if (vname == "covar") {
          idx_node <- NULL
          if (n_args == 2L) {
            idx_node <- node[[3L]]
          } else if (n_args == 3L && identical(as.character(node[[3L]]), "")) {
            idx_node <- node[[4L]]
          }
          if (!is.null(idx_node) && is.numeric(idx_node) && length(idx_node) == 1L) {
            idx <- as.integer(idx_node)
            if (is.na(idx) || idx < 1L || idx > nc) {
              ok <<- FALSE
              return(invisible(NULL))
            }
            emit(5L, idx - 1L, pop = 0L, push = 1L)
            return(invisible(NULL))
          }
        }
        ok <<- FALSE
        return(invisible(NULL))
      }

      if (n_args == 1L && fn == "+") {
        compile_node(node[[2L]])
        return(invisible(NULL))
      }
      if (n_args == 1L && fn == "-") {
        compile_node(node[[2L]])
        emit(15L, 0L, pop = 1L, push = 1L)
        return(invisible(NULL))
      }

      if (n_args == 2L && fn %in% names(binary_map)) {
        compile_node(node[[2L]])
        compile_node(node[[3L]])
        emit(binary_map[[fn]], 0L, pop = 2L, push = 1L)
        return(invisible(NULL))
      }

      if (n_args == 1L && fn %in% names(unary_map)) {
        compile_node(node[[2L]])
        emit(unary_map[[fn]], 0L, pop = 1L, push = 1L)
        return(invisible(NULL))
      }

      if (n_args == 2L && fn == "log") {
        compile_node(node[[2L]])
        compile_node(node[[3L]])
        emit(22L, 0L, pop = 2L, push = 1L)
        return(invisible(NULL))
      }

      if (n_args == 2L && fn == "psigamma") {
        compile_node(node[[2L]])
        compile_node(node[[3L]])
        emit(35L, 0L, pop = 2L, push = 1L)
        return(invisible(NULL))
      }
    }

    ok <<- FALSE
    invisible(NULL)
  }

  compile_node(ast)
  if (!ok || length(ops) == 0L || stack_cur != 1L) {
    return(NULL)
  }

  list(
    ops = as.integer(ops),
    args = as.integer(args),
    consts = as.double(consts),
    stack_max = as.integer(stack_max)
  )
}

extract_nlmodel_bc <- function(nlmodel, d, q, nc, formula_info = NULL) {
  if (!is.null(formula_info) && !is.null(formula_info$exprNL_chr)) {
    return(compile_exprNL_bytecode(formula_info$exprNL_chr, d = d, q = q, nc = nc))
  }
  if (!is.function(nlmodel)) return(NULL)
  bd <- body(nlmodel)
  if (!is.call(bd) || !identical(bd[[1L]], as.name("{"))) return(NULL)
  stmts <- as.list(bd)[-1L]
  for (st in stmts) {
    if (is.call(st) && (identical(st[[1L]], as.name("=")) || identical(st[[1L]], as.name("<-"))) &&
        is.symbol(st[[2L]]) && identical(as.character(st[[2L]]), "resp")) {
      expr_chr <- paste(deparse(st[[3L]], width.cutoff = 500L), collapse = " ")
      return(compile_exprNL_bytecode(expr_chr, d = d, q = q, nc = nc))
    }
  }
  NULL
}
