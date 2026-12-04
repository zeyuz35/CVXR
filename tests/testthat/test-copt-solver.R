## Tests for COPT solver integration via coptr
## All tests skip cleanly when coptr is not available.

require_solver("COPT")

# -- Constants & availability ----------------------------------------

test_that("COPT_SOLVER constant is exported and COPT is installed", {
  expect_equal(CVXR::COPT_SOLVER, "COPT")
  expect_true("COPT" %in% installed_solvers())
})


# -- Standard LP tests (lp_0 through lp_4 + bounds) ------------------

test_that("COPT lp_0: norm1 with equality", {
  h <- sth_lp_0()
  val <- psolve(h$prob, solver = "COPT")
  expect_equal(val, h$expect_obj, tolerance = 1e-5)
  x_var <- variables(h$prob)[[1L]]
  expect_equal(as.numeric(value(x_var)), h$expect_x, tolerance = 1e-4)
})

test_that("COPT lp_1: LP with dual values", {
  h <- sth_lp_1()
  val <- psolve(h$prob, solver = "COPT")
  expect_equal(val, h$expect_obj, tolerance = 1e-5)
  x_var <- variables(h$prob)[[1L]]
  expect_equal(as.numeric(value(x_var)), h$expect_x, tolerance = 1e-4)
  for (i in seq_along(h$con_duals)) {
    expect_equal(as.numeric(dual_value(h$prob@constraints[[i]])),
                 h$con_duals[[i]], tolerance = 1e-4)
  }
})

test_that("COPT lp_2: LP with equality and dual values", {
  h <- sth_lp_2()
  val <- psolve(h$prob, solver = "COPT")
  expect_equal(val, h$expect_obj, tolerance = 1e-5)
  x_var <- variables(h$prob)[[1L]]
  expect_equal(as.numeric(value(x_var)), h$expect_x, tolerance = 1e-4)
  for (i in seq_along(h$con_duals)) {
    expect_equal(as.numeric(dual_value(h$prob@constraints[[i]])),
                 h$con_duals[[i]], tolerance = 1e-4)
  }
})

test_that("COPT lp_3: unbounded LP", {
  h <- sth_lp_3()
  val <- psolve(h$prob, solver = "COPT")
  expect_true(status(h$prob) %in% c("unbounded", "unbounded_inaccurate",
                                    "infeasible_or_unbounded"))
  expect_true(is.infinite(val) && val < 0)
})

test_that("COPT lp_4: infeasible LP", {
  h <- sth_lp_4()
  val <- psolve(h$prob, solver = "COPT")
  expect_true(status(h$prob) %in% c("infeasible", "infeasible_inaccurate"))
  expect_true(is.infinite(val) && val > 0)
})

test_that("COPT LP with variable bounds and zero linear constraint rows", {
  x <- Variable(2, bounds = list(c(2, -1), c(5, 3)))
  prob <- Problem(Minimize(3 * x[1] - 2 * x[2]))
  val <- psolve(prob, solver = "COPT")
  expect_equal(status(prob), "optimal")
  expect_equal(val, 0.0, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), c(2, 3), tolerance = 1e-4)
})


# -- QP tests (QP path & Conic path) ---------------------------------

test_that("COPT QP via QP path (use_quad_obj = TRUE) and duals", {
  x <- Variable(2)
  c1 <- (x[1] + x[2] == 1)
  c2 <- (x[1] >= 0)
  c3 <- (x[2] >= 0)
  prob <- Problem(Minimize(sum_squares(x) + x[1]), list(c1, c2, c3))

  chain <- CVXR:::resolve_and_build_chain(prob, solver = "COPT")
  expect_s3_class(chain@solver, "CVXR::COPT_QP_Solver")

  val <- psolve(prob, solver = "COPT")
  expect_equal(val, 0.875, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), c(0.25, 0.75), tolerance = 1e-4)
  expect_equal(as.numeric(dual_value(c1)), -1.5, tolerance = 1e-4)
  expect_equal(as.numeric(dual_value(c2)), 0.0, tolerance = 1e-4)
  expect_equal(as.numeric(dual_value(c3)), 0.0, tolerance = 1e-4)
})

test_that("COPT QP via Conic path (use_quad_obj = FALSE) matches QP path", {
  x <- Variable(2)
  c1 <- (x[1] + x[2] == 1)
  c2 <- (x >= 0)
  prob <- Problem(Minimize(sum_squares(x) + x[1]), list(c1, c2))

  chain <- CVXR:::resolve_and_build_chain(
    prob, solver = "COPT", opts = solver_opts(use_quad_obj = FALSE)
  )
  expect_s3_class(chain@solver, "CVXR::COPT_Conic_Solver")

  val <- psolve(prob, solver = "COPT", use_quad_obj = FALSE)
  expect_equal(val, 0.875, tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), c(0.25, 0.75), tolerance = 1e-4)
  expect_equal(as.numeric(dual_value(c1)), -1.5, tolerance = 1e-4)
})


# -- SOCP tests ------------------------------------------------------

test_that("COPT SOCP with multiple cones and dual verification", {
  x <- Variable(2)
  t <- Variable(1)
  c1 <- (x == c(3, 4))
  c2 <- (cvxr_norm(x, 2) <= t)
  prob <- Problem(Minimize(t), list(c1, c2))
  val <- psolve(prob, solver = "COPT")
  expect_equal(val, 5.0, tolerance = 1e-5)
  expect_equal(as.numeric(value(t)), 5.0, tolerance = 1e-4)

  ## Dual of c1 is -(3/5, 4/5) or +(3/5, 4/5) depending on x==c(3,4)
  ## Compare against Clarabel for exact CVXR sign parity
  prob_cl <- Problem(Minimize(t), list(x == c(3, 4), cvxr_norm(x, 2) <= t))
  psolve(prob_cl, solver = "CLARABEL")
  expect_equal(as.numeric(dual_value(c1)),
               as.numeric(dual_value(prob_cl@constraints[[1L]])),
               tolerance = 1e-4)
  expect_equal(as.numeric(dual_value(c2)[[1L]]),
               as.numeric(dual_value(prob_cl@constraints[[2L]])[[1L]]),
               tolerance = 1e-4)
})

test_that("COPT handles quadratic objective combined with SOC constraints", {
  x <- Variable(2)
  prob <- Problem(
    Minimize(sum_squares(x - c(2, 2))),
    list(cvxr_norm(x, 2) <= 1)
  )
  val <- psolve(prob, solver = "COPT")
  expected_x <- c(1 / sqrt(2), 1 / sqrt(2))
  expect_equal(as.numeric(value(x)), expected_x, tolerance = 1e-4)
  expect_equal(val, sum((expected_x - 2)^2), tolerance = 1e-5)
})


# -- ExpCone & DGP tests ---------------------------------------------

test_that("COPT ExpCone via entr() and duals match Clarabel", {
  x <- Variable(2)
  c1 <- (x[1] + x[2] == 1)
  prob <- Problem(Maximize(entr(x[1]) + entr(x[2])), list(c1))
  val <- psolve(prob, solver = "COPT")
  expect_equal(val, log(2), tolerance = 1e-5)
  expect_equal(as.numeric(value(x)), c(0.5, 0.5), tolerance = 1e-4)

  ## Explicit ExpCone constraint to verify 3-element dual un-permutation
  u <- Variable(3)
  c_x <- (u[1] == 1)
  c_y <- (u[2] == 1)
  c_exp <- ExpCone(u[1], u[2], u[3])
  p_copt <- Problem(Minimize(u[3]), list(c_x, c_y, c_exp))
  v_copt <- psolve(p_copt, solver = "COPT")

  u2 <- Variable(3)
  p_cl <- Problem(Minimize(u2[3]),
                  list(u2[1] == 1, u2[2] == 1, ExpCone(u2[1], u2[2], u2[3])))
  v_cl <- psolve(p_cl, solver = "CLARABEL")

  expect_equal(v_copt, v_cl, tolerance = 1e-5)
  expect_equal(as.numeric(dual_value(c_exp)[[1L]]),
               as.numeric(dual_value(p_cl@constraints[[3L]])[[1L]]),
               tolerance = 1e-3)
})

test_that("COPT solves DGP problem (gp = TRUE)", {
  x <- Variable(pos = TRUE)
  y <- Variable(pos = TRUE)
  z <- Variable(pos = TRUE)
  prob <- Problem(Minimize(x * y * z), list(x * y >= 2, y * z >= 3, x * z >= 6))
  val <- psolve(prob, solver = "COPT", gp = TRUE)
  expect_equal(status(prob), "optimal")
  expect_equal(val, 6.0, tolerance = 1e-4)
})


# -- SDP / LMI tests -------------------------------------------------

test_that("COPT SDP via lambda_max and PSD dual verification", {
  X <- Variable(shape = c(2, 2), symmetric = TRUE)
  c_eq1 <- (X[1, 1] == 1)
  c_eq2 <- (X[2, 2] == 2)
  c_ineq <- (X[1, 2] >= 0.5)
  prob <- Problem(Minimize(lambda_max(X)), list(c_eq1, c_eq2, c_ineq))
  val <- psolve(prob, solver = "COPT")
  expected <- 1.5 + sqrt(2) / 2
  expect_equal(val, expected, tolerance = 1e-4)

  ## Check PSD dual matrix directly against Clarabel
  Y <- Variable(shape = c(2, 2), symmetric = TRUE)
  c_psd <- PSD(Y - matrix(c(2, 1, 1, 2), 2, 2))
  p_psd <- Problem(Minimize(matrix_trace(Y)), list(c_psd))
  v_psd <- psolve(p_psd, solver = "COPT")

  Y2 <- Variable(shape = c(2, 2), symmetric = TRUE)
  p_cl <- Problem(Minimize(matrix_trace(Y2)),
                  list(PSD(Y2 - matrix(c(2, 1, 1, 2), 2, 2))))
  v_cl <- psolve(p_cl, solver = "CLARABEL")
  expect_equal(v_psd, v_cl, tolerance = 1e-4)
  expect_equal(dual_value(c_psd), dual_value(p_cl@constraints[[1L]]),
               tolerance = 1e-4)
})

test_that("COPT combined LMI + linear + SOC + ExpCone duals match Clarabel", {
  t <- Variable(1)
  x <- Variable(2)
  u <- Variable(3)
  c_lin1 <- (x == c(3, 4))
  c_soc  <- (cvxr_norm(x, 2) <= t)
  c_lmi  <- PSD(t * diag(2) - matrix(c(2, 1, 1, 2), 2, 2))
  c_lin2 <- (u[1] == 1)
  c_lin3 <- (u[2] == 1)
  c_exp  <- ExpCone(u[1], u[2], u[3])
  prob <- Problem(
    Minimize(2 * t + u[3]),
    list(c_lin1, c_soc, c_lmi, c_lin2, c_lin3, c_exp)
  )
  val <- psolve(prob, solver = "COPT")

  t2 <- Variable(1)
  x2 <- Variable(2)
  u2 <- Variable(3)
  p_cl <- Problem(
    Minimize(2 * t2 + u2[3]),
    list(x2 == c(3, 4),
         cvxr_norm(x2, 2) <= t2,
         PSD(t2 * diag(2) - matrix(c(2, 1, 1, 2), 2, 2)),
         u2[1] == 1,
         u2[2] == 1,
         ExpCone(u2[1], u2[2], u2[3]))
  )
  val_cl <- psolve(p_cl, solver = "CLARABEL")

  expect_equal(val, val_cl, tolerance = 1e-4)
  expect_equal(as.numeric(dual_value(c_lin1)),
               as.numeric(dual_value(p_cl@constraints[[1L]])),
               tolerance = 1e-3)
  expect_equal(as.numeric(dual_value(c_soc)[[1L]]),
               as.numeric(dual_value(p_cl@constraints[[2L]])[[1L]]),
               tolerance = 1e-3)
  expect_equal(dual_value(c_lmi),
               dual_value(p_cl@constraints[[3L]]),
               tolerance = 1e-3)
  expect_equal(as.numeric(dual_value(c_exp)[[1L]]),
               as.numeric(dual_value(p_cl@constraints[[6L]])[[1L]]),
               tolerance = 1e-3)
})


# -- Mixed-integer tests ---------------------------------------------

test_that("COPT solves MILP, MIQP, and MISOCP", {
  ## MILP
  b <- Variable(2, boolean = TRUE)
  p_milp <- Problem(Maximize(3 * b[1] + 2 * b[2]), list(sum_entries(b) <= 1))
  expect_equal(psolve(p_milp, solver = "COPT"), 3.0, tolerance = 1e-5)
  expect_equal(as.numeric(value(b)), c(1, 0), tolerance = 1e-4)

  ## MIQP
  z <- Variable(1, integer = TRUE)
  p_miqp <- Problem(Minimize(square(z - 1.6)))
  expect_equal(psolve(p_miqp, solver = "COPT"), 0.16, tolerance = 1e-5)
  expect_equal(as.numeric(value(z)), 2, tolerance = 1e-4)

  ## MISOCP
  x <- Variable(1, integer = TRUE)
  s <- Variable(1)
  p_misocp <- Problem(Minimize(s), list(x >= 1.5, cvxr_norm(vstack(x, 1), 2) <= s))
  expect_equal(psolve(p_misocp, solver = "COPT"), sqrt(5), tolerance = 1e-4)
  expect_equal(as.numeric(value(x)), 2, tolerance = 1e-4)
})

test_that("COPT rejects MI-SDP and MI-ExpCone with SolverError", {
  X <- Variable(shape = c(2, 2), symmetric = TRUE)
  z <- Variable(1, integer = TRUE)
  p_misdp <- Problem(Minimize(matrix_trace(X) + z),
                     list(PSD(X - diag(2)), z >= 0))
  expect_error(psolve(p_misdp, solver = "COPT"), class = "SolverError")

  b <- Variable(1, boolean = TRUE)
  y <- Variable(1)
  p_miexp <- Problem(Minimize(y + b), list(exp(y) <= 2, b >= 0))
  expect_error(psolve(p_miexp, solver = "COPT"), class = "SolverError")
})


# -- Warm starts -----------------------------------------------------

test_that("COPT warm_start = TRUE works across LP, QP, SOCP, LMI, and MIP", {
  ## Cold warm_start = TRUE with unset value(x) must not error
  x <- Variable(2)
  p_lp <- Problem(Minimize(x[1] + 2 * x[2]), list(x >= 1))
  expect_equal(psolve(p_lp, solver = "COPT", warm_start = TRUE), 3.0, tolerance = 1e-5)
  expect_equal(psolve(p_lp, solver = "COPT", warm_start = TRUE), 3.0, tolerance = 1e-5)

  ## QP warm start (COPT_QP_Solver)
  y <- Variable(2)
  p_qp <- Problem(Minimize(sum_squares(y - c(2, 3))), list(sum_entries(y) <= 4))
  v1 <- psolve(p_qp, solver = "COPT", warm_start = TRUE)
  v2 <- psolve(p_qp, solver = "COPT", warm_start = TRUE)
  expect_equal(v1, v2, tolerance = 1e-6)

  ## SOCP warm start
  u <- Variable(2)
  p_socp <- Problem(Minimize(u[1] + u[2]), list(cvxr_norm(u, 2) <= 1))
  expect_equal(psolve(p_socp, solver = "COPT", warm_start = TRUE), -sqrt(2), tolerance = 1e-5)
  expect_equal(psolve(p_socp, solver = "COPT", warm_start = TRUE), -sqrt(2), tolerance = 1e-5)

  ## LMI warm start
  M <- Variable(shape = c(2, 2), symmetric = TRUE)
  p_lmi <- Problem(Minimize(lambda_max(M)), list(M[1, 1] == 1, M[2, 2] == 2))
  expect_equal(psolve(p_lmi, solver = "COPT", warm_start = TRUE), 2.0, tolerance = 1e-4)
  expect_equal(psolve(p_lmi, solver = "COPT", warm_start = TRUE), 2.0, tolerance = 1e-4)

  ## MIP user-seeded partial warm start and cached MIP warm start
  b1 <- Variable(1, boolean = TRUE)
  b2 <- Variable(1, boolean = TRUE)
  value(b1) <- 1
  p_mip <- Problem(Maximize(3 * b1 + 2 * b2), list(b1 + b2 <= 1))
  expect_equal(psolve(p_mip, solver = "COPT", warm_start = TRUE), 3.0, tolerance = 1e-5)
  expect_equal(psolve(p_mip, solver = "COPT", warm_start = TRUE), 3.0, tolerance = 1e-5)
})


# -- Options, save_file, reoptimize, and solver_stats ----------------

test_that("COPT save_file, reoptimize, MemLimit, standard params, and solver_stats work", {
  x <- Variable(2)
  prob <- Problem(Minimize(x[1] + 2 * x[2]), list(x >= 1))

  for (ext in c(".lp", ".mps", ".cbf")) {
    tf <- tempfile(fileext = ext)
    on.exit(unlink(tf), add = TRUE)
    val <- psolve(prob, solver = "COPT", save_file = tf, MemLimit = 4.0,
                  feastol = 1e-7, reltol = 1e-7, abstol = 1e-7, num_iter = 200L)
    expect_equal(val, 3.0, tolerance = 1e-5)
    expect_true(file.exists(tf) && file.size(tf) > 0)
  }

  stats <- solver_stats(prob)
  expect_equal(stats@solver_name, "COPT")
  expect_true(is.numeric(stats@solve_time) && is.finite(stats@solve_time))
  expect_true(is.integer(stats@num_iters) && !is.na(stats@num_iters))

  ## reoptimize = TRUE on INF_OR_UNB model
  y <- Variable(2)
  p_inf_unb <- Problem(Minimize(y[1] - y[2]), list(y[1] - y[2] >= 1, y[1] - y[2] <= 0))
  val_r <- psolve(p_inf_unb, solver = "COPT", reoptimize = TRUE)
  expect_true(is.infinite(val_r))
})
