#' Joint estimation of the separable covariance and the ridge parameter
#'
#' Alternate between estimating `Sigma` and `rho`/`psi` for fixed `alpha`
#' (with [est_UN()], [est_CS()] or [est_AR()]) and choosing `alpha` in
#' `alpha_interval` to minimize the loss plus the penalty `h(alpha)`, until
#' the penalized loss changes by less than `tol`.
#'
#' `S` is eigendecomposed once, so `(S + alpha I)^{-1}` is obtained for
#' every candidate `alpha` without a new matrix inversion.
#'
#' @inheritParams est_grad
#' @param h Penalty function of `alpha`, e.g. from [h_functions()].
#' If `S` is singular (`n <= p * q`), the loss is infinite at `alpha = 0`,
#' so `alpha_init` must be positive; the lower end of `alpha_interval` may
#' still be 0.
#'
#' Warnings from the inner fits are not repeated on every outer iteration.
#' Instead `inner_converged` reports whether the last inner fit converged,
#' and a single warning is given if it did not.
#'
#' @param alpha_init Starting value for `alpha` (default 1).
#' @param alpha_interval Search interval for `alpha`: two numbers
#'   `0 <= lower < upper`.
#' @param tol Convergence threshold on the change in the penalized loss.
#' @param max_iter Maximum number of outer iterations.
#' @return A list with `alpha`, `Sigma`, `rho` or `psi`, the penalized
#'   loss `elf`, the number of outer iterations `niter`, `converged`,
#'   `inner_converged` and the path of the outer iterations in `each_iter`
#'   (`alpha_list` and `elf_list`, each with `niter + 1` entries, the first
#'   being the starting value).
#' @examples
#' set.seed(1)
#' p <- 3; q <- 2; n <- 20
#' X <- matrix(rnorm(n * p * q), n)
#' S <- crossprod(scale(X, scale = FALSE)) / n
#' h <- h_functions(p, q)[["p*q*x"]]
#' fit <- est_CS_alpha(n, p, q, S, h)
#' fit$alpha
#' fit$rho
#' @name est_alpha
NULL

# Shared body of the est_*_alpha() functions. `est_fun(alpha, Sigma, par, inv)`
# fits for fixed alpha and returns list(Sigma, par, converged); `loss_fun(alpha,
# Sigma, par, inv)` evaluates the unpenalized loss. `inv` is (S + alpha I)^{-1}.
est_alpha_loop <- function(S, est_fun, loss_fun, h, alpha, Sigma, par,
                           alpha_interval, tol, max_iter, fun_name) {
  if (!is.function(h)) stop("`h` must be a function of `alpha`.", call. = FALSE)
  if (!is.numeric(alpha_interval) || length(alpha_interval) != 2 || anyNA(alpha_interval) ||
      alpha_interval[1] < 0 || alpha_interval[1] >= alpha_interval[2]) {
    stop("`alpha_interval` must be two numbers with 0 <= lower < upper.", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1 || is.na(alpha) || alpha < 0) {
    stop("`alpha_init` must be a single non-negative number.", call. = FALSE)
  }
  eig <- eigen(S, symmetric = TRUE)
  # S is positive semi-definite, so negative eigenvalues are rounding noise.
  # Clamping them keeps S + alpha I positive definite for every alpha > 0.
  eig$values <- pmax(eig$values, 0)
  opt_fun <- function(alpha, Sigma, par) {
    loss_fun(alpha, Sigma, par, ridge_inverse(eig, alpha)) + h(alpha)
  }
  opt_val <- opt_fun(alpha, Sigma, par)
  alpha_list <- alpha
  elf_list <- opt_val
  converged <- FALSE
  inner_converged <- NA
  iter <- 0
  while(!converged && iter < max_iter) {
    iter <- iter + 1
    # Fix alpha. Non-convergence warnings of the inner fit are collected in
    # `inner_converged` rather than repeated on every outer iteration.
    fit <- withCallingHandlers(
      est_fun(alpha, Sigma, par, ridge_inverse(eig, alpha)),
      sepELF_not_converged = function(w) invokeRestart("muffleWarning"))
    inner_converged <- fit$converged

    # Fix Sigma and rho/psi
    alpha_new <- optimize(
      opt_fun, interval = alpha_interval, Sigma = fit$Sigma, par = fit$par
    )$minimum

    opt_new <- opt_fun(alpha_new, fit$Sigma, fit$par)
    converged <- (abs(opt_val - opt_new) < tol)

    alpha <- alpha_new
    Sigma <- fit$Sigma
    par <- fit$par
    opt_val <- opt_new
    alpha_list <- c(alpha_list, alpha)
    elf_list <- c(elf_list, opt_val)
  }
  if (!converged) warn_not_converged(fun_name, max_iter)
  if (isFALSE(inner_converged)) {
    warning(fun_name, "(): the last fit of Sigma and rho/psi for fixed alpha ",
            "did not converge.", call. = FALSE)
  }
  return(list(alpha = alpha, Sigma = Sigma, par = par, elf = opt_val,
              niter = iter, converged = converged,
              inner_converged = inner_converged,
              each_iter = list(alpha_list = alpha_list, elf_list = elf_list)))
}

#' @rdname est_alpha
#' @export
est_UN_alpha <- function(n, p, q, S, h, alpha_init = NULL, Sigma_init = NULL, psi_init = NULL,
                         verbose = FALSE, alpha_interval = c(0, 100), tol = 1e-6, max_iter = 1000) {
  check_inputs(p, q, NULL, S)
  if(is.null(Sigma_init)) Sigma_init <- diag(q)
  if(is.null(psi_init)) psi_init <- diag(p)
  check_init_matrix(Sigma_init, q, "Sigma_init")
  check_init_matrix(psi_init, p, "psi_init")
  if(is.null(alpha_init)) alpha_init <- 1

  res <- est_alpha_loop(S,
    est_fun = function(alpha, Sigma, psi, inv) {
      fit <- est_UN(n, p, q, alpha, S, Sigma_init = Sigma, psi_init = psi, verbose = verbose,
                    inv_s_alpha = inv)
      list(Sigma = fit$Sigma, par = fit$psi, converged = fit$converged)
    },
    loss_fun = function(alpha, Sigma, psi, inv) elf_UN(Sigma, S, psi, alpha, p, q, inv),
    h = h, alpha = alpha_init, Sigma = Sigma_init, par = psi_init,
    alpha_interval = alpha_interval, tol = tol, max_iter = max_iter,
    fun_name = "est_UN_alpha")

  return(list(alpha = res$alpha,
    Sigma = res$Sigma,
    psi = res$par,
    elf = res$elf,
    niter = res$niter,
    converged = res$converged,
    inner_converged = res$inner_converged,
    each_iter = res$each_iter))
}

#' @rdname est_alpha
#' @export
est_CS_alpha <- function(n, p, q, S, h, alpha_init = NULL, Sigma_init = NULL, rho_init = NULL,
                         verbose = FALSE, alpha_interval = c(0, 100), tol = 1e-6, max_iter = 1000) {
  check_inputs(p, q, NULL, S)
  if(is.null(Sigma_init)) Sigma_init <- diag(q)
  if(is.null(rho_init)) rho_init <- 0.5
  check_init_matrix(Sigma_init, q, "Sigma_init")
  check_rho_init(rho_init, -1/(p-1), 1)
  if(is.null(alpha_init)) alpha_init <- 1

  res <- est_alpha_loop(S,
    est_fun = function(alpha, Sigma, rho, inv) {
      fit <- est_CS(n, p, q, alpha, S, Sigma_init = Sigma, rho_init = rho, verbose = verbose,
                    inv_s_alpha = inv)
      list(Sigma = fit$Sigma, par = fit$rho, converged = fit$converged)
    },
    loss_fun = function(alpha, Sigma, rho, inv) elf_CS(Sigma, S, rho, alpha, p, q, inv),
    h = h, alpha = alpha_init, Sigma = Sigma_init, par = rho_init,
    alpha_interval = alpha_interval, tol = tol, max_iter = max_iter,
    fun_name = "est_CS_alpha")

  return(list(alpha = res$alpha,
    Sigma = res$Sigma,
    rho = res$par,
    elf = res$elf,
    niter = res$niter,
    converged = res$converged,
    inner_converged = res$inner_converged,
    each_iter = res$each_iter))
}

#' @rdname est_alpha
#' @export
est_AR_alpha <- function(n, p, q, S, h, alpha_init = NULL, Sigma_init = NULL, rho_init = NULL,
                         verbose = FALSE, alpha_interval = c(0, 100), tol = 1e-6, max_iter = 1000) {
  check_inputs(p, q, NULL, S)
  if(is.null(Sigma_init)) Sigma_init <- diag(q)
  if(is.null(rho_init)) rho_init <- 0.5
  check_init_matrix(Sigma_init, q, "Sigma_init")
  check_rho_init(rho_init, -1, 1)
  if(is.null(alpha_init)) alpha_init <- 1

  res <- est_alpha_loop(S,
    est_fun = function(alpha, Sigma, rho, inv) {
      fit <- est_AR(n, p, q, alpha, S, Sigma_init = Sigma, rho_init = rho, verbose = verbose,
                    inv_s_alpha = inv)
      list(Sigma = fit$Sigma, par = fit$rho, converged = fit$converged)
    },
    loss_fun = function(alpha, Sigma, rho, inv) elf_AR(Sigma, S, rho, alpha, p, q, inv),
    h = h, alpha = alpha_init, Sigma = Sigma_init, par = rho_init,
    alpha_interval = alpha_interval, tol = tol, max_iter = max_iter,
    fun_name = "est_AR_alpha")

  return(list(alpha = res$alpha,
    Sigma = res$Sigma,
    rho = res$par,
    elf = res$elf,
    niter = res$niter,
    converged = res$converged,
    inner_converged = res$inner_converged,
    each_iter = res$each_iter))
}
