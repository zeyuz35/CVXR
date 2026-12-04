## COPT conic solver interface via the coptr package
##
## Handles LP, QP, SOCP, ExpCone, SDP/LMI, MI-LP, MI-QP, and MI-SOCP.
## Uses the standard ConicSolver pipeline (ConeMatrixStuffing ->
## format_constraints -> ConicSolver.reduction_apply).
##
## Key design:
## - Zero + NonNeg -> copt.constraint.linear() with sense "=" / "<"
## - SOC -> auxiliary slack variables [A_soc | I_soc] [x; s] = b_soc
##          plus copt.constraint.soc("quad", idx)
## - ExpCone -> auxiliary slack variables [A_exp | I_exp] [x; s] = b_exp
##              plus copt.constraint.expcone(idx, type = "primal")
##              with EXP_CONE_ORDER = c(2L, 1L, 0L)
## - PSD -> copt.constraint.lmi() (LMI duals read from components$lmi)
## - QP -> copt.objective(Q = symmpart(P / 2)) (COPT uses x' Q x directly)
## - MIP -> vtype "B"/"I"/"C" via mi_supported_constraints = {Zero, NonNeg, SOC}


# -- COPT status map -------------------------------------------------
## Maps coptr's Status.label() strings to CVXR status constants.

COPT_STATUS_MAP <- list(
  "OPTIMAL"          = OPTIMAL,
  "INFEASIBLE"       = INFEASIBLE,
  "UNBOUNDED"        = UNBOUNDED,
  "INF_OR_UNB"       = INFEASIBLE_OR_UNBOUNDED,
  "IMPRECISE"        = OPTIMAL_INACCURATE,
  "NODELIMIT"        = USER_LIMIT,
  "TIMEOUT"          = USER_LIMIT,
  "ITERLIMIT"        = USER_LIMIT,
  "INTERRUPTED"      = USER_LIMIT,
  "NUMERICAL"        = SOLVER_ERROR,
  "UNSTARTED"        = SOLVER_ERROR,
  "UNFINISHED"       = SOLVER_ERROR,
  "LOCAL_OPTIMAL"    = OPTIMAL,
  "LOCAL_INFEASIBLE" = INFEASIBLE
)

COPT_INTERFACE_ARGS <- c("save_file", "reoptimize")


# -- Shared COPT helpers (used by COPT_Conic_Solver & COPT_QP_Solver) ------

## Coerce any Matrix / sparseMatrix to dgCMatrix (supported by coptr::copt.CSC).
.copt_as_dgc <- function(M) {
  if (inherits(M, "dgCMatrix")) return(M)
  methods::as(methods::as(M, "generalMatrix"), "CsparseMatrix")
}

.copt_zero_mat <- function(nrow, ncol) {
  Matrix::sparseMatrix(
    i = integer(0), j = integer(0), x = numeric(0),
    dims = c(nrow, ncol)
  )
}

## Symmetrize dense or sparse matrices into a class accepted by coptr
## (base matrix, dgCMatrix, or dsCMatrix -- never dsyMatrix / dgeMatrix).
.copt_symmetrize <- function(M) {
  if (is.matrix(M)) {
    return((M + t(M)) / 2)
  }
  S <- Matrix::symmpart(M)
  if (inherits(S, c("dsCMatrix", "dgCMatrix"))) {
    return(S)
  }
  if (inherits(S, "Matrix")) {
    return(methods::as(methods::as(S, "generalMatrix"), "CsparseMatrix"))
  }
  as.matrix(S)
}

## Build a coptr::copt.control() object from verbose flag and solver_opts.
.copt_build_control <- function(verbose, solver_opts) {
  ctrl_args <- list(LogToConsole = if (verbose) 1L else 0L)
  for (opt_name in setdiff(names(solver_opts), COPT_INTERFACE_ARGS)) {
    ctrl_args[[opt_name]] <- solver_opts[[opt_name]]
  }
  do.call(coptr::copt.control, ctrl_args)
}

## Build scalar variable bounds and types for COPT models.
.copt_build_scalar_vars <- function(n_orig, n_aux, lb_orig, ub_orig,
                                    bool_idx, int_idx, soc_dims = integer(0)) {
  n_total <- n_orig + n_aux
  lb <- c(as.numeric(lb_orig %||% rep(-Inf, n_orig)), rep(-Inf, n_aux))
  ub <- c(as.numeric(ub_orig %||% rep(Inf, n_orig)), rep(Inf, n_aux))

  ## SOC head variables (t >= ||x||_2) must be nonnegative
  if (length(soc_dims) > 0L) {
    head_offsets <- cumsum(c(0L, utils::head(soc_dims, -1L)))
    lb[n_orig + head_offsets + 1L] <- 0
  }

  vtype <- rep("C", n_total)
  if (length(bool_idx) > 0L) {
    vtype[bool_idx] <- "B"
    lb[bool_idx] <- pmax(lb[bool_idx], 0)
    ub[bool_idx] <- pmin(ub[bool_idx], 1)
  }
  if (length(int_idx) > 0L) {
    vtype[int_idx] <- "I"
  }

  coptr::copt.variable.scalar(count = n_total, lb = lb, ub = ub, vtype = vtype)
}

## Validate and select a warm-start payload honoring coptr::Start.normalize().
.copt_build_start <- function(warm_start, is_mip, n_orig, n_total,
                              m_linear, data, solver_cache) {
  if (!isTRUE(warm_start)) return(NULL)

  valid_mip_x <- function(v, len) {
    is.numeric(v) && length(v) == len &&
      !any(is.nan(v) | is.infinite(v)) && any(!is.na(v))
  }
  valid_num <- function(v, len) {
    is.numeric(v) && length(v) == len && all(is.finite(v))
  }

  cached <- if (!is.null(solver_cache) && exists(COPT_SOLVER, envir = solver_cache)) {
    get(COPT_SOLVER, envir = solver_cache)
  } else {
    NULL
  }

  if (is_mip) {
    if (!is.null(cached) && inherits(cached, "copt") &&
        valid_mip_x(cached$result$x, n_total)) {
      return(cached)
    }
    if (!is.null(data[["init_value"]])) {
      x0 <- as.numeric(data[["init_value"]][seq_len(n_orig)])
      if (valid_mip_x(x0, n_orig)) {
        return(list(x = c(x0, rep(NA_real_, n_total - n_orig))))
      }
    }
    return(NULL)
  }

  if (!is.null(cached) && inherits(cached, "copt")) {
    r <- cached$result
    if (valid_num(r$x, n_total) && valid_num(r$reduced_cost, n_total) &&
        valid_num(r$slack, m_linear) && valid_num(r$row_dual, m_linear)) {
      return(cached)
    }
  }
  NULL
}

## Export optional model file, invoke coptr::copt(), optionally reoptimize,
## and cache clean copt fit objects for future warm starts.
.copt_solve <- function(model, control, start, solver_opts, solver_cache = NULL) {
  save_file <- solver_opts[["save_file"]]
  if (!is.null(save_file) && !isFALSE(save_file)) {
    coptr::copt.write(model, save_file, control = control)
  }
  fit <- coptr::copt(model, control = control, start = start)
  if (identical(fit$result$status, "INF_OR_UNB") &&
      isTRUE(solver_opts[["reoptimize"]])) {
    ctrl_args <- utils::modifyList(as.list(control), list(Presolve = 0L))
    ctrl2 <- do.call(coptr::copt.control, ctrl_args)
    fit <- coptr::copt(model, control = ctrl2, start = NULL)
  }
  if (!is.null(solver_cache) && !is.null(fit$result$x)) {
    assign(COPT_SOLVER, fit, envir = solver_cache)
  }
  fit
}

## Extract solve timing, iteration count, and extra stats from coptr result.
.copt_extract_attr <- function(res) {
  meta <- res$metadata %||% list()
  attr_list <- list()
  attr_list[[RK_SOLVE_TIME]] <- res$runtime %||% NA_real_
  attr_list[[RK_NUM_ITERS]] <- as.integer(
    (meta$simplex_iterations %||% 0L) + (meta$barrier_iterations %||% 0L)
  )
  attr_list[[RK_EXTRA_STATS]] <- res
  attr_list
}

## Map status and apply USER_LIMIT demotion rule when no primal is present.
.copt_map_status <- function(res) {
  status <- .status_from_map(COPT_STATUS_MAP, res$status)
  if (identical(status, USER_LIMIT) && is.null(res$x)) {
    status <- INFEASIBLE_INACCURATE
  }
  status
}


# -- COPT_Conic_Solver class -----------------------------------------

#' @keywords internal
COPT_Conic_Solver <- new_class("COPT_Conic_Solver", parent = ConicSolver,
  package = "CVXR",
  constructor = function() {
    if (FALSE) new_object(S7_object())  ## S7 static-check guard
    .fast_new(COPT_Conic_Solver, S7_object(),
      .cache = new.env(parent = emptyenv()),
      MIP_CAPABLE = TRUE,
      BOUNDED_VARIABLES = TRUE,
      PSD_TRIANGLE_KIND = NA_character_,
      PSD_SQRT2_SCALING = NA,
      SUPPORTED_CONSTRAINTS = list(Zero, NonNeg, SOC, PSD, ExpCone),
      EXP_CONE_ORDER = c(2L, 1L, 0L),
      REQUIRES_CONSTR = FALSE
    )
  }
)

method(solver_name, COPT_Conic_Solver) <- function(x) COPT_SOLVER

method(supports_quad_obj, COPT_Conic_Solver) <- function(x) TRUE

method(mi_supported_constraints, COPT_Conic_Solver) <- function(x) {
  list(Zero, NonNeg, SOC)
}


# -- reduction_apply -------------------------------------------------
## Delegates to ConicSolver$reduction_apply and forwards variable initial
## values for MIP warm starts.

method(reduction_apply, COPT_Conic_Solver) <- function(x, problem, ...) {
  result <- method(reduction_apply, ConicSolver)(x, problem, ...)
  xv <- problem@x
  result[[1L]][[SD_BOOL_IDX]] <- xv@.boolean_idx
  result[[1L]][[SD_INT_IDX]] <- xv@.integer_idx
  result[[2L]][["is_mip"]] <- length(xv@.boolean_idx) > 0L ||
    length(xv@.integer_idx) > 0L
  result[[1L]][["init_value"]] <- stack_vals(problem@variables, NA_real_)
  result
}


# -- solve_via_data helpers ------------------------------------------

## Build a copt.constraint.lmi from one d x d block of A and b (s_psd = b - A x >= 0).
.copt_build_lmi <- function(A_psd, b_psd, d) {
  F0 <- .copt_symmetrize(matrix(b_psd, nrow = d, ncol = d))
  A_dgc <- .copt_as_dgc(A_psd)
  nz_cols <- which(diff(A_dgc@p) > 0L)
  terms <- vector("list", length(nz_cols))
  for (k in seq_along(nz_cols)) {
    j <- nz_cols[[k]]
    p1 <- A_dgc@p[j] + 1L
    p2 <- A_dgc@p[j + 1L]
    idx0 <- A_dgc@i[p1:p2]
    F_j_raw <- Matrix::sparseMatrix(
      i = (idx0 %% d) + 1L,
      j = (idx0 %/% d) + 1L,
      x = -A_dgc@x[p1:p2],
      dims = c(d, d)
    )
    terms[[k]] <- coptr::copt.term.lmi(
      var = as.integer(j),
      coef = .copt_symmetrize(F_j_raw)
    )
  }
  coptr::copt.constraint.lmi(F0 = F0, terms = terms)
}


# -- solve_via_data --------------------------------------------------

method(solve_via_data, COPT_Conic_Solver) <- function(x, data, warm_start = FALSE,
                                                      verbose = FALSE,
                                                      solver_opts = list(), ...) {
  .require_solver_package(COPT_SOLVER)

  dots <- list(...)
  solver_cache <- dots[["solver_cache"]]

  A <- data[[SD_A]]
  b <- data[[SD_B]]
  c_vec <- as.numeric(data[[SD_C]])
  dims <- data[[SD_DIMS]]
  n_orig <- length(c_vec)

  ## Canonical row layout from ConeMatrixStuffing + format_constraints:
  ## [Zero] [NonNeg] [SOC] [PSD] [ExpCone]
  zero_dim   <- as.integer(dims@zero)
  nonneg_dim <- as.integer(dims@nonneg)
  linear_dim <- zero_dim + nonneg_dim
  soc_dims   <- as.integer(dims@soc)
  soc_total  <- if (length(soc_dims) > 0L) sum(soc_dims) else 0L
  psd_dims   <- as.integer(dims@psd)
  psd_total  <- if (length(psd_dims) > 0L) sum(psd_dims * psd_dims) else 0L
  exp_count  <- as.integer(dims@exp)
  exp_total  <- 3L * exp_count

  n_aux <- soc_total + exp_total
  n_total <- n_orig + n_aux

  bool_idx <- data[[SD_BOOL_IDX]] %||% integer(0)
  int_idx  <- data[[SD_INT_IDX]] %||% integer(0)
  is_mip   <- length(bool_idx) > 0L || length(int_idx) > 0L

  vars <- .copt_build_scalar_vars(
    n_orig, n_aux, data[[LOWER_BOUNDS]], data[[UPPER_BOUNDS]],
    bool_idx, int_idx, soc_dims = soc_dims
  )

  ## Quadratic objective: P for 0.5 x'Px + c'x -> Q = P/2 for COPT's x'Qx + c'x.
  Q_mat <- NULL
  if (!is.null(data[[SD_P]]) && Matrix::nnzero(data[[SD_P]]) > 0L) {
    Q_half <- .copt_symmetrize(data[[SD_P]] / 2)
    Q_mat <- if (n_aux > 0L) {
      .copt_as_dgc(Matrix::bdiag(Q_half, .copt_zero_mat(n_aux, n_aux)))
    } else {
      Q_half
    }
  }
  obj <- coptr::copt.objective(
    obj = c(c_vec, numeric(n_aux)),
    sense = "min",
    Q = Q_mat
  )

  ## Linear constraint block: Zero (=) + NonNeg (<) + SOC/ExpCone slack links (=)
  rows_idx <- c(
    seq_len(linear_dim),
    if (soc_total > 0L) (linear_dim + 1L):(linear_dim + soc_total),
    if (exp_total > 0L) {
      (linear_dim + soc_total + psd_total + 1L):(linear_dim + soc_total + psd_total + exp_total)
    }
  )
  m_linear <- length(rows_idx)
  constrs <- list()
  if (m_linear > 0L) {
    A_comb <- A[rows_idx, , drop = FALSE]
    if (n_aux > 0L) {
      A_slack <- if (linear_dim > 0L) {
        rbind(.copt_zero_mat(linear_dim, n_aux), Matrix::Diagonal(n_aux))
      } else {
        Matrix::Diagonal(n_aux)
      }
      A_comb <- cbind(A_comb, A_slack)
    }
    constrs[[1L]] <- coptr::copt.constraint.linear(
      A = .copt_as_dgc(A_comb),
      rhs = b[rows_idx],
      sense = c(rep("=", zero_dim), rep("<", nonneg_dim), rep("=", n_aux))
    )
  }

  ## SOC constraints over slack variables
  if (length(soc_dims) > 0L) {
    soc_off <- 0L
    for (k in soc_dims) {
      idx <- (n_orig + soc_off + 1L):(n_orig + soc_off + k)
      constrs[[length(constrs) + 1L]] <- coptr::copt.constraint.soc(
        type = "quad", index = idx
      )
      soc_off <- soc_off + k
    }
  }

  ## LMI constraints (PSD cones)
  if (length(psd_dims) > 0L) {
    psd_off <- linear_dim + soc_total
    for (d in psd_dims) {
      n2 <- d * d
      psd_rows <- (psd_off + 1L):(psd_off + n2)
      constrs[[length(constrs) + 1L]] <- .copt_build_lmi(
        A[psd_rows, , drop = FALSE], b[psd_rows], d
      )
      psd_off <- psd_off + n2
    }
  }

  ## ExpCone constraints over slack variables (already in COPT order via EXP_CONE_ORDER)
  if (exp_count > 0L) {
    for (e in seq_len(exp_count)) {
      idx <- (n_orig + soc_total + (e - 1L) * 3L + 1L):(n_orig + soc_total + e * 3L)
      constrs[[length(constrs) + 1L]] <- coptr::copt.constraint.expcone(
        index = idx, type = "primal"
      )
    }
  }

  model <- coptr::copt.model(
    variables = vars,
    objectives = obj,
    constraints = constrs
  )
  control <- .copt_build_control(verbose, solver_opts)
  start <- .copt_build_start(
    warm_start, is_mip, n_orig, n_total, m_linear, data, solver_cache
  )
  fit <- .copt_solve(model, control, start, solver_opts, solver_cache = solver_cache)

  list(
    fit        = fit,
    n_orig     = n_orig,
    zero_dim   = zero_dim,
    nonneg_dim = nonneg_dim,
    soc_total  = soc_total,
    psd_dims   = psd_dims,
    exp_count  = exp_count
  )
}


# -- reduction_invert ------------------------------------------------

method(reduction_invert, COPT_Conic_Solver) <- function(x, solution,
                                                        inverse_data, ...) {
  res <- solution$fit$result
  attr_list <- .copt_extract_attr(res)
  status <- .copt_map_status(res)

  if (!(status %in% SOLUTION_PRESENT) || is.null(res$x)) {
    return(failure_solution(status, attr_list))
  }

  opt_val <- res$objective_value + inverse_data[[SD_OFFSET]]
  primal_vars <- list()
  primal_vars[[as.character(inverse_data[[SOLVER_VAR_ID]])]] <-
    res$x[seq_len(solution$n_orig)]

  if (isTRUE(inverse_data[["is_mip"]])) {
    return(Solution(status, opt_val, primal_vars, list(), attr_list))
  }

  neg_row_dual <- if (!is.null(res$row_dual)) -as.numeric(res$row_dual) else numeric(0)
  zero_dim   <- solution$zero_dim
  nonneg_dim <- solution$nonneg_dim
  linear_dim <- zero_dim + nonneg_dim
  soc_total  <- solution$soc_total
  exp_count  <- solution$exp_count
  exp_total  <- 3L * exp_count

  eq_dual <- if (zero_dim > 0L && length(neg_row_dual) >= zero_dim) {
    get_dual_values(
      neg_row_dual[seq_len(zero_dim)],
      extract_dual_value,
      inverse_data[[SOLVER_EQ_CONSTR]]
    )
  } else {
    list()
  }

  nonneg_duals <- if (nonneg_dim > 0L && length(neg_row_dual) >= linear_dim) {
    neg_row_dual[(zero_dim + 1L):linear_dim]
  } else {
    numeric(0)
  }

  soc_duals <- if (soc_total > 0L && length(neg_row_dual) >= linear_dim + soc_total) {
    neg_row_dual[(linear_dim + 1L):(linear_dim + soc_total)]
  } else {
    numeric(0)
  }

  psd_duals <- if (length(solution$psd_dims) > 0L && !is.null(res$components$lmi)) {
    unlist(
      lapply(res$components$lmi, function(entry) as.numeric(entry$dual)),
      use.names = FALSE
    )
  } else {
    numeric(0)
  }

  exp_duals <- if (exp_total > 0L &&
                   length(neg_row_dual) >= linear_dim + soc_total + exp_total) {
    raw_exp <- neg_row_dual[
      (linear_dim + soc_total + 1L):(linear_dim + soc_total + exp_total)
    ]
    raw_exp[expcone_permutor(exp_count, x@EXP_CONE_ORDER)]
  } else {
    numeric(0)
  }

  full_ineq_vec <- c(nonneg_duals, soc_duals, psd_duals, exp_duals)
  ineq_dual <- if (length(full_ineq_vec) > 0L &&
                   length(inverse_data[[SOLVER_NEQ_CONSTR]]) > 0L) {
    get_dual_values(
      full_ineq_vec,
      extract_dual_value,
      inverse_data[[SOLVER_NEQ_CONSTR]]
    )
  } else {
    list()
  }

  Solution(status, opt_val, primal_vars, c(eq_dual, ineq_dual), attr_list)
}

method(print, COPT_Conic_Solver) <- function(x, ...) {
  cat("COPT_Conic_Solver()\n")
  invisible(x)
}
