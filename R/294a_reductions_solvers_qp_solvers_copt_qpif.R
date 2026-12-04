## COPT QP solver interface for QP and MIQP problems via the coptr package
##
## Uses QpSolver.apply() for sign-correct A_eq/b_eq/F_ineq/g_ineq data.
## Dual sign: negate res$row_dual (matching COPT's dual convention).


# -- COPT_QP_Solver class --------------------------------------------

#' @keywords internal
COPT_QP_Solver <- new_class("COPT_QP_Solver", parent = QpSolver,
  package = "CVXR",
  constructor = function() {
    if (FALSE) new_object(S7_object())  ## S7 static-check guard
    .fast_new(COPT_QP_Solver, S7_object(),
      .cache = new.env(parent = emptyenv()),
      MIP_CAPABLE = TRUE,
      BOUNDED_VARIABLES = TRUE,
      PSD_TRIANGLE_KIND = NA_character_,
      PSD_SQRT2_SCALING = NA,
      SUPPORTED_CONSTRAINTS = list(Zero, NonNeg),
      REQUIRES_CONSTR = FALSE
    )
  }
)

method(solver_name, COPT_QP_Solver) <- function(x) COPT_SOLVER


# -- reduction_apply -------------------------------------------------
## Delegates to QpSolver$reduction_apply and forwards variable initial values
## for MIP warm starts.

method(reduction_apply, COPT_QP_Solver) <- function(x, problem, ...) {
  result <- method(reduction_apply, QpSolver)(x, problem, ...)
  result[[1L]][["init_value"]] <- stack_vals(problem@variables, NA_real_)
  result
}


# -- solve_via_data --------------------------------------------------

method(solve_via_data, COPT_QP_Solver) <- function(x, data, warm_start = FALSE,
                                                   verbose = FALSE,
                                                   solver_opts = list(), ...) {
  .require_solver_package(COPT_SOLVER)

  dots <- list(...)
  solver_cache <- dots[["solver_cache"]]

  q_vec <- as.numeric(data[["q"]])
  nvars <- length(q_vec)

  A_eq   <- data[["A_eq"]]
  b_eq   <- data[["b_eq"]]
  F_ineq <- data[["F_ineq"]]
  g_ineq <- data[["g_ineq"]]
  len_eq   <- nrow(A_eq)
  len_ineq <- nrow(F_ineq)
  n_constrs <- len_eq + len_ineq

  bool_idx <- data[[SD_BOOL_IDX]] %||% integer(0)
  int_idx  <- data[[SD_INT_IDX]] %||% integer(0)
  is_mip   <- length(bool_idx) > 0L || length(int_idx) > 0L

  vars <- .copt_build_scalar_vars(
    nvars, 0L, data[[LOWER_BOUNDS]], data[[UPPER_BOUNDS]],
    bool_idx, int_idx
  )

  Q_mat <- if (!is.null(data[[SD_P]]) && Matrix::nnzero(data[[SD_P]]) > 0L) {
    .copt_symmetrize(data[[SD_P]] / 2)
  } else {
    NULL
  }
  obj <- coptr::copt.objective(obj = q_vec, sense = "min", Q = Q_mat)

  constrs <- list()
  if (n_constrs > 0L) {
    constrs[[1L]] <- coptr::copt.constraint.linear(
      A = .copt_as_dgc(rbind(A_eq, F_ineq)),
      rhs = c(b_eq, g_ineq),
      sense = c(rep("=", len_eq), rep("<", len_ineq))
    )
  }

  model <- coptr::copt.model(
    variables = vars,
    objectives = obj,
    constraints = constrs
  )
  control <- .copt_build_control(verbose, solver_opts)
  start <- .copt_build_start(
    warm_start, is_mip, nvars, nvars, n_constrs, data, solver_cache
  )
  fit <- .copt_solve(model, control, start, solver_opts, solver_cache = solver_cache)

  list(
    fit    = fit,
    len_eq = len_eq,
    is_mip = is_mip
  )
}


# -- reduction_invert ------------------------------------------------

method(reduction_invert, COPT_QP_Solver) <- function(x, solution,
                                                     inverse_data, ...) {
  res <- solution$fit$result
  attr_list <- .copt_extract_attr(res)
  status <- .copt_map_status(res)

  if (!(status %in% SOLUTION_PRESENT) || is.null(res$x)) {
    return(failure_solution(status, attr_list))
  }

  opt_val <- res$objective_value + inverse_data[[SD_OFFSET]]
  primal_vars <- list()
  primal_vars[[as.character(inverse_data[[SOLVER_VAR_ID]])]] <- res$x

  if (!isTRUE(solution$is_mip) && !is.null(res$row_dual)) {
    y <- -as.numeric(res$row_dual)
    len_eq <- solution$len_eq

    eq_dual <- if (len_eq > 0L) {
      get_dual_values(
        y[seq_len(len_eq)],
        extract_dual_value,
        inverse_data[[SOLVER_EQ_CONSTR]]
      )
    } else {
      list()
    }

    ineq_dual <- if (len_eq < length(y)) {
      get_dual_values(
        y[(len_eq + 1L):length(y)],
        extract_dual_value,
        inverse_data[[SOLVER_NEQ_CONSTR]]
      )
    } else {
      list()
    }

    dual_vars <- c(eq_dual, ineq_dual)
  } else {
    dual_vars <- list()
  }

  Solution(status, opt_val, primal_vars, dual_vars, attr_list)
}

method(print, COPT_QP_Solver) <- function(x, ...) {
  cat("COPT_QP_Solver()\n")
  invisible(x)
}
