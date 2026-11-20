p <- 3; q <- 2; n <- 6; alpha <- 0.5
S <- make_S(n, p, q)

test_that("est_I is stationary", {
  fit <- est_I(n, p, q, alpha, S)
  E <- matrix(c(1, .3, .3, 0), 2) * 1e-3
  expect_lt(fit$loss, elf_I(fit$Sigma + E, S, alpha, p, q))
  expect_lt(fit$loss, elf_I(fit$Sigma - E, S, alpha, p, q))
})

test_that("gradient estimators converge and decrease the loss", {
  for (f in list(est_CS, est_AR, est_UN)) {
    fit <- f(n, p, q, alpha, S)
    expect_true(fit$converged)
    expect_lt(fit$loss, fit$each_iter$loss_list[1])
    expect_true(all(eigen(fit$Sigma, only.values = TRUE)$values > 0))
  }
  fit <- est_UN(n, p, q, alpha, S)
  expect_equal(fit$psi[1, 1], 1)
})

test_that("gradient estimators reach the optimum in rho", {
  fit <- est_CS(n, p, q, alpha, S)
  r <- optimize(function(r) elf_CS(fit$Sigma, S, r, alpha, p, q), c(-1 / (p - 1), 1))$minimum
  expect_lt(abs(fit$rho - r), 1e-3)
  fit <- est_AR(n, p, q, alpha, S)
  r <- optimize(function(r) elf_AR(fit$Sigma, S, r, alpha, p, q), c(-1, 1))$minimum
  expect_lt(abs(fit$rho - r), 1e-3)
})

test_that("flip-flop rho updates are optimal for the current Sigma", {
  iS <- solve(S + alpha * diag(p * q))
  fit <- sepELF:::est_CS_cor(n, p, q, alpha, S)
  r <- optimize(function(r) sepELF:::ridge_loss(fit$Sigma, m_cs(p, r), iS, p, q), c(-1 / (p - 1), 1))$minimum
  expect_lt(abs(fit$rho - r), 1e-3)
  fit <- sepELF:::est_AR_cor(n, p, q, alpha, S)
  r <- optimize(function(r) sepELF:::ridge_loss(fit$Sigma, m_ar(p, r), iS, p, q), c(-1, 1))$minimum
  expect_lt(abs(fit$rho - r), 1e-3)
  expect_true(sepELF:::est_UN_cor(n, p, q, alpha, S)$converged)
})

test_that("closed-form CS rho handles a == 0 and stays in range", {
  expect_equal(sepELF:::rho_CS_closed_form(0, 4, 5), 0)
  for (a in c(-50, -1, 1, 50)) {
    r <- sepELF:::rho_CS_closed_form(a, 4, 5)
    expect_true(r > -1 / 3 && r < 1)
    expect_equal(-3 * a * r^2 + (2 * a + 60) * r + a, 0)
  }
})

test_that("max_iter stops the iterations with a warning", {
  expect_warning(fit <- est_CS(n, p, q, alpha, S, max_iter = 2), "did not converge")
  expect_false(fit$converged)
  expect_false(fit$line_search_failed)
})

test_that("inputs are validated", {
  expect_error(est_CS(n, p, q + 1, alpha, S), "p\\*q")
  expect_error(est_CS(n, p, q, -1, S), "non-negative")
  expect_error(est_CS(n, 2.5, q, alpha, S), "whole numbers")
  S_asym <- S; S_asym[1, 2] <- S_asym[1, 2] + 1
  expect_error(est_CS(n, p, q, alpha, S_asym), "symmetric")
  expect_error(est_CS(n, p, q, alpha, S, inv_s_alpha = diag(2)), "inv_s_alpha")
})

test_that("starting values are validated", {
  expect_error(est_CS(n, p, q, alpha, S, rho_init = 1.5), "rho_init")
  expect_error(est_CS(n, p, q, alpha, S, rho_init = -0.5), "rho_init")
  expect_no_error(est_AR(n, p, q, alpha, S, rho_init = -0.6))
  expect_error(est_AR(n, p, q, alpha, S, rho_init = 1), "rho_init")
  expect_error(est_CS(n, p, q, alpha, S, Sigma_init = diag(q + 1)), "Sigma_init")
  expect_error(est_CS(n, p, q, alpha, S, Sigma_init = -diag(q)), "positive definite")
  expect_error(est_UN(n, p, q, alpha, S, psi_init = matrix(1, p, p)), "positive definite")
  h <- h_functions(p, q)[["p*q*x"]]
  expect_error(est_CS_alpha(n, p, q, S, h, rho_init = 2), "rho_init")
  expect_error(est_UN_alpha(n, p, q, S, h, psi_init = diag(p + 1)), "psi_init")
  expect_error(est_CS_alpha(n, p, q, S, h, alpha_interval = c(1, 0)), "alpha_interval")
})

test_that("a singular S with alpha = 0 gives a clear error", {
  S_sing <- make_S(4, p, q)   # n < p * q
  expect_error(est_CS(4, p, q, 0, S_sing), "not positive definite")
  expect_error(est_I(4, p, q, 0, S_sing), "not positive definite")
  h <- h_functions(p, q)[["p*q*x"]]
  expect_error(est_CS_alpha(4, p, q, S_sing, h, alpha_init = 0), "not positive definite")
  fit <- est_CS_alpha(4, p, q, S_sing, h)   # default interval starts at 0
  expect_true(fit$converged && fit$alpha > 0)
})

test_that("niter counts iterations and the paths include the start", {
  expect_warning(fit <- est_CS(n, p, q, alpha, S, max_iter = 5), "did not converge")
  expect_equal(fit$niter, 5)
  expect_length(fit$each_iter$loss_list, 6)
  expect_length(fit$each_iter$Sigma_list, 6)
  expect_warning(fit <- est_UN(n, p, q, alpha, S, max_iter = 3), "did not converge")
  expect_equal(fit$niter, 3)
  expect_length(fit$each_iter$psi_list, 4)
})

test_that("backtrack_pd reports a failed line search", {
  X <- diag(2)
  ok <- sepELF:::backtrack_pd(X, diag(2), 1, function(M) sum((M - 0.5 * diag(2))^2))
  expect_false(ok$failed)
  expect_gt(ok$change, 0)
  # The loss increases along -d_mat, so no step is accepted.
  bad <- sepELF:::backtrack_pd(X, -diag(2), 1, function(M) sum(M^2))
  expect_true(bad$failed)
  expect_equal(bad$X, X)
  expect_equal(bad$change, 0)
})

test_that("a failed line search is only convergence if the gradient is small", {
  up <- function(M) sum(M^2)
  stuck <- sepELF:::block_step(diag(2), -diag(2), 8, up, tol = 1e-5)
  expect_true(stuck$stuck)
  expect_false(stuck$done)
  expect_equal(stuck$step, 8)
  flat <- sepELF:::block_step(diag(2), -1e-8 * diag(2), 8, up, tol = 1e-5)
  expect_false(flat$stuck)
  expect_true(flat$done)
  fit <- est_CS(n, p, q, alpha, S)
  expect_false(fit$line_search_failed)
})

test_that("est_I returns a positive semi-definite Sigma", {
  for (a in c(0.05, 1, 20)) {
    fit <- est_I(4, p, q, a, make_S(4, p, q))
    expect_true(min(eigen(fit$Sigma, symmetric = TRUE, only.values = TRUE)$values) > -1e-10)
  }
})

test_that("alpha estimators report the inner fit and warn once", {
  h <- h_functions(p, q)[["p*q*x"]]
  fit <- est_CS_alpha(n, p, q, S, h)
  expect_true(fit$inner_converged)
  expect_length(fit$each_iter$alpha_list, fit$niter + 1)
  expect_equal(tail(fit$each_iter$alpha_list, 1), fit$alpha)
  expect_equal(tail(fit$each_iter$elf_list, 1), fit$elf)
  # An inner fit that cannot converge gives one warning, not one per iteration.
  w <- character()
  fit <- withCallingHandlers(
    sepELF:::est_alpha_loop(S,
      est_fun = function(alpha, Sigma, rho, inv) {
        f <- est_CS(n, p, q, alpha, S, Sigma_init = Sigma, rho_init = rho,
                    max_iter = 1, inv_s_alpha = inv)
        list(Sigma = f$Sigma, par = f$rho, converged = f$converged)
      },
      loss_fun = function(alpha, Sigma, rho, inv) elf_CS(Sigma, S, rho, alpha, p, q, inv),
      h = h, alpha = 1, Sigma = diag(q), par = 0.5, alpha_interval = c(0, 100),
      tol = 1e-6, max_iter = 3, fun_name = "est_CS_alpha"),
    warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_false(fit$inner_converged)
  expect_equal(sum(grepl("for fixed alpha", w)), 1)
  expect_false(any(grepl("est_CS\\(\\)", w)))
})

test_that("alpha estimators run and return unique names", {
  h <- h_functions(p, q)[["p*q*x"]]
  for (f in list(est_UN_alpha, est_CS_alpha, est_AR_alpha)) {
    fit <- f(n, p, q, S, h)
    expect_true(fit$converged)
    expect_false(anyDuplicated(names(fit)) > 0)
    expect_true(fit$alpha > 0 && fit$alpha < 100)
  }
})

test_that("est_UN and est_UN_cor use the same output names and normalisation", {
  for (f in list(est_UN, sepELF:::est_UN_cor)) {
    fit <- f(n, p, q, alpha, S)
    expect_true(fit$converged)
    expect_equal(fit$psi[1, 1], 1)
    expect_true(all(c("psi", "psi_init", "each_iter") %in% names(fit)))
    expect_false(any(c("Psi", "Psi_init", "each_itr") %in% names(fit)))
    expect_named(fit$each_iter, c("psi_list", "Sigma_list", "loss_list"))
  }
  for (f in list(est_CS, est_AR, sepELF:::est_CS_cor, sepELF:::est_AR_cor)) {
    expect_named(f(n, p, q, alpha, S)$each_iter, c("rho_list", "Sigma_list", "loss_list"))
  }
})

test_that("normalising in est_UN_cor does not change the fitted covariance", {
  fit <- sepELF:::est_UN_cor(n, p, q, alpha, S)
  iS <- solve(S + alpha * diag(p * q))
  # Unnormalised flip-flop fixed point
  psi <- diag(p); Sigma <- diag(q)
  for (i in 1:200) {
    psi <- solve(sepELF:::partial_tr(kronecker(diag(p), Sigma) %*% iS, q) / q)
    Sigma <- solve(sepELF:::block_tr(kronecker(psi, diag(q)) %*% iS, q) / p)
  }
  expect_equal(kronecker(fit$psi, fit$Sigma), kronecker(psi, Sigma), tolerance = 1e-5)
})

test_that("a supplied inverse gives the same fit", {
  iS <- solve(S + alpha * diag(p * q))
  expect_equal(est_CS(n, p, q, alpha, S, inv_s_alpha = iS)$Sigma, est_CS(n, p, q, alpha, S)$Sigma,
               tolerance = 1e-6)
  expect_equal(sepELF:::est_UN_cor(n, p, q, alpha, S, inv_s_alpha = iS)$psi, sepELF:::est_UN_cor(n, p, q, alpha, S)$psi,
               tolerance = 1e-6)
})

test_that("verbose reports progress as messages in English", {
  S_slow <- make_S(8, 4, 3)
  suppressMessages(expect_message(est_CS(8, 4, 3, 0.01, S_slow, verbose = TRUE),
                                  "est_CS: alpha = 0.01, iteration 100"))
  suppressMessages(expect_message(est_UN(8, 4, 3, 0.01, S_slow, verbose = TRUE),
                                  "est_UN: alpha = 0.01, iteration 100"))
  expect_silent(est_CS(n, p, q, alpha, S))
  expect_error(est_CS(n, p, q, alpha, S, print = TRUE), "unused argument")
})

test_that("gradient and flip-flop estimators agree at alpha = 0", {
  # Without the ridge, elf_*() and ridge_loss() are the same loss, so the two
  # families must find the same minimizer. They differ for alpha > 0.
  S_full <- make_S(30, p, q)   # n > p * q, so S is non-singular
  for (pair in list(list(est_CS, sepELF:::est_CS_cor), list(est_AR, sepELF:::est_AR_cor))) {
    grad <- pair[[1]](30, p, q, 0, S_full)
    flip <- pair[[2]](30, p, q, 0, S_full)
    expect_equal(grad$rho, flip$rho, tolerance = 1e-4)
    expect_equal(grad$Sigma, flip$Sigma, tolerance = 1e-4)
    expect_equal(grad$loss, flip$loss, tolerance = 1e-6)
  }
  grad <- est_UN(30, p, q, 0, S_full)
  flip <- sepELF:::est_UN_cor(30, p, q, 0, S_full)
  expect_equal(kronecker(grad$psi, grad$Sigma), kronecker(flip$psi, flip$Sigma), tolerance = 1e-4)
  # With a ridge the flip-flop fit absorbs alpha into Sigma.
  grad <- est_CS(30, p, q, 1, S_full)
  flip <- sepELF:::est_CS_cor(30, p, q, 1, S_full)
  expect_gt(sum(diag(flip$Sigma)), sum(diag(grad$Sigma)) + 1)
})
