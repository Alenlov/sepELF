#' Separable covariance estimators by gradient descent
#'
#' Minimize the regularized entropy loss (see [elf]) over
#' \eqn{\Psi \otimes \Sigma}, with \eqn{\Psi} identity (`est_I()`, closed
#' form), compound symmetry (`est_CS()`), AR(1) (`est_AR()`) or
#' unstructured (`est_UN()`). `est_av()` is the simple block-average
#' estimator: the average of the `p` diagonal `q x q` blocks of `S`.
#'
#' `est_CS()` and `est_AR()` alternate a line search in `rho` with a
#' backtracking gradient step in `Sigma` that keeps `Sigma` positive
#' definite. `est_UN()` alternates backtracking steps in `psi` and `Sigma`,
#' and finally normalizes so that `psi[1, 1] == 1`.
#'
#' The gradients are computed with sparse matrices (package Matrix), so
#' memory grows as \eqn{p^2 q^2} rather than \eqn{p^4 q^4}.
#'
#' @param n Sample size. Not used in the computations; it is stored in
#'   the output.
#' @param p,q Dimensions of `psi` and `Sigma`.
#' @param alpha Ridge parameter.
#' @param S The `pq x pq` sample covariance matrix.
#' @param Sigma_init Starting value for `Sigma` (default identity).
#' @param rho_init Starting value for `rho` (default 0.5).
#' @param psi_init Starting value for `psi` (default identity).
#' @param verbose If `TRUE`, report progress with [message()] every 100
#'   iterations. Ignored by `est_I()` and `est_av()`, as are `Sigma_init`
#'   and `rho_init`; they are accepted so that all estimators can be
#'   called in the same way.
#' @param tol Convergence threshold on the size of the update of each
#'   parameter.
#' @param max_iter Maximum number of iterations; a warning is given if it
#'   is reached.
#' @param inv_s_alpha Optional precomputed inverse of `S + alpha I`.
#' @return A list with the inputs, the estimates (`Sigma` and `rho` or
#'   `psi`), the number of iterations performed `niter`, the final `loss`
#'   and, for iterative estimators, `converged`, `line_search_failed` and
#'   the path of the iterates in `each_iter` (`rho_list` or `psi_list`,
#'   `Sigma_list`, `loss_list`; each has `niter + 1` entries, the first
#'   being the starting value). `line_search_failed` is `TRUE` if the
#'   iterations stopped because no step could decrease the loss although
#'   the gradient was not small; `converged` is then `FALSE` and a warning
#'   is given.
#' @examples
#' set.seed(1)
#' p <- 3; q <- 2; n <- 20
#' X <- matrix(rnorm(n * p * q), n)
#' S <- crossprod(scale(X, scale = FALSE)) / n
#' fit <- est_CS(n, p, q, alpha = 0.5, S = S)
#' fit$rho
#' fit$Sigma
#' @name est_grad
NULL

#' @rdname est_grad
#' @export
est_I <- function(n, p, q, alpha, S, Sigma_init = NULL, rho_init = NULL, verbose = FALSE,
                  inv_s_alpha = NULL) {
  check_inputs(p, q, alpha, S, inv_s_alpha)
  if (is.null(inv_s_alpha)) inv_s_alpha <- s_alpha_inverse(S, alpha)
  results <- list(n = n,
    p = p,
    q = q,
    alpha = alpha,
    S = S,
    Sigma_init = Sigma_init,
    rho_init = rho_init)
  Sigma <- p * solve( block_tr( inv_s_alpha, q)) - alpha*diag(q)
  results$Sigma <- Sigma
  results$rho <- NULL
  results$niter <- 1
  results$loss <- elf_I(Sigma, S, alpha, p, q, inv_s_alpha)
  return(results)
}

#' @rdname est_grad
#' @export
est_av <- function(n, p, q, alpha, S, Sigma_init = NULL, rho_init = NULL, verbose = FALSE,
                   inv_s_alpha = NULL) {
  check_inputs(p, q, alpha, S, inv_s_alpha)
  results <- list(n = n,
    p = p,
    q = q,
    alpha = alpha,
    S = S,
    Sigma_init = Sigma_init,
    rho_init = rho_init)
  Sigma <- block_tr(S, q)/p
  results$Sigma <- Sigma
  results$rho <- NULL
  results$niter <- 1
  results$loss <- elf_I(Sigma, S, alpha, p, q, inv_s_alpha)
  return(results)
}

# Backtracking gradient step X - step * d_mat, halving `step` until the
# candidate is positive definite and decreases loss_fn. If the step falls
# below 1e-10 the current X is kept and `failed` is TRUE. `change` is the
# Frobenius norm of the update (0 on failure).
backtrack_pd <- function(X, d_mat, step, loss_fn) {
  current_loss <- loss_fn(X)
  repeat {
    cand <- X - step * d_mat
    cand_eig_vals <- eigen(cand, only.values = TRUE)$values
    if (!is.complex(cand_eig_vals) && min(cand_eig_vals) > 0 &&
        current_loss > loss_fn(cand)) {
      return(list(X = cand, step = step, failed = FALSE,
                  change = norm(step * d_mat, "F")))
    }
    step <- step/2
    if (step < 1e-10) {
      return(list(X = X, step = step, failed = TRUE, change = 0))
    }
  }
}

# One backtracking update of a matrix block (Sigma or psi) inside the
# estimators. A failed line search with a gradient below `tol` means the block
# is already at its optimum; with a larger gradient the block is `stuck`. After
# a failure the step size is reset, since it would otherwise stay near 1e-10.
block_step <- function(X, d_mat, step, loss_fn, tol, init_step = 8) {
  res <- backtrack_pd(X, d_mat, 2 * step, loss_fn)
  stuck <- res$failed && norm(d_mat, "F") >= tol
  list(X = res$X,
       step = if (res$failed) init_step else res$step,
       change = res$change,
       stuck = stuck,
       done = res$change < tol && !stuck)
}

# Gradients of the regularized entropy loss with respect to vec(psi) and
# vec(Sigma), as 1 x p^2 and 1 x q^2 row vectors, where
# D = (S + alpha I)^{-1} - (psi %x% Sigma + alpha I)^{-1} and IKI is make_IKI(p, q).
# Evaluated left to right so that only sparse or 1 x p^2 q^2 objects are formed.
grad_psi <- function(D, IKI, Sigma, p) {
  return(as.numeric(vecp(D) %*% IKI %*% kronecker(Diagonal(p*p), sp(vec(Sigma)))))
}

grad_sigma <- function(D, IKI, psi, q) {
  return(as.numeric(vecp(D) %*% IKI %*% kronecker(sp(vec(psi)), Diagonal(q*q))))
}

# Shared body of est_CS() and est_AR(): psi = psi_fun(p, rho) with
# derivative d_psi_fun(p, rho) and rho restricted to (min_rho, max_rho).
est_rho_grad <- function(n, p, q, alpha, S, Sigma_init, rho_init, verbose,
                         tol, max_iter, inv_s_alpha, loss_fun, psi_fun, d_psi_fun,
                         min_rho, max_rho, fun_name) {
  check_inputs(p, q, alpha, S, inv_s_alpha)
  if(is.null(Sigma_init)) {
    Sigma_init <- diag(q)
  }
  if(is.null(rho_init)) {
    rho_init <- 0.5
  }
  check_init_matrix(Sigma_init, q, "Sigma_init")
  check_rho_init(rho_init, min_rho, max_rho)
  results <- list(n = n,
    p = p,
    q = q,
    alpha = alpha,
    S = S,
    Sigma_init = Sigma_init,
    rho_init = rho_init)
  IKI <- make_IKI(p, q)
  if (is.null(inv_s_alpha)) inv_s_alpha <- s_alpha_inverse(S, alpha)
  loss <- function(Sigma, rho) loss_fun(Sigma, S, rho, alpha, p, q, inv_s_alpha)
  optimize_fun_rho <- function(step, rho, Sigma, d_rho) {
    loss(Sigma, rho + step*d_rho)
  }
  rho <- rho_init
  rho_list <- c(rho)
  Sigma <- Sigma_init
  psi <- psi_fun(p, rho)
  converged <- FALSE
  stalled <- FALSE
  Sigma_list <- list(Sigma)
  loss_list <- c(loss(Sigma, rho))
  indx <- 1
  sigma_step <- 8
  while (!converged && !stalled && indx <= max_iter) {
    indx <- indx + 1
    # Calc gradients
    D <- inv_s_alpha - solve(kronecker(psi, Sigma) + alpha * diag(p*q))
    deriv_rho <- sum(grad_psi(D, IKI, Sigma, p) * vec(d_psi_fun(p, rho)))

    if (deriv_rho != 0) {
      o_rho <- optimize(optimize_fun_rho,
        c(0, max(c((min_rho - rho)/(-deriv_rho),
        (max_rho - rho)/(-deriv_rho)))),
        rho = rho, Sigma = Sigma, d_rho = -deriv_rho)
      rho_change <- o_rho$minimum * deriv_rho
    } else {
      rho_change <- 0
    }
    rho <- rho - rho_change
    rho_list <- c(rho_list, rho)
    psi <- psi_fun(p, rho)

    rho_done <- abs(rho_change) < tol

    D <- inv_s_alpha - solve(kronecker(psi, Sigma) + alpha * diag(p*q))
    d_sigma_mat <- matrix(grad_sigma(D, IKI, psi, q), nrow = q)

    sigma_res <- block_step(Sigma, d_sigma_mat, sigma_step,
                            function(X) loss(X, rho), tol)
    Sigma <- sigma_res$X
    sigma_step <- sigma_res$step

    Sigma_list[[indx]] <- Sigma

    loss_list <- c(loss_list, loss(Sigma, rho))
    if (verbose && (indx - 1) %% 100 == 0) {
      message(sprintf(
        "%s: alpha = %g, iteration %d, step size %.3g, loss change %.3g, Sigma change %.3g, rho change %.3g",
        fun_name, alpha, indx - 1, sigma_step, abs(loss_list[indx] - loss_list[indx-1]),
        sigma_res$change, abs(rho_change)))
    }

    converged <- sigma_res$done && rho_done
    # Sigma cannot be improved and rho has stopped moving: nothing will change.
    stalled <- sigma_res$stuck && rho_done
  }
  if (stalled) {
    warn_line_search(fun_name)
  } else if (!converged) {
    warn_not_converged(fun_name, max_iter)
  }

  results$Sigma <- Sigma
  results$rho <- rho
  results$niter <- indx - 1
  results$loss <- loss(Sigma, rho)
  results$converged <- converged
  results$line_search_failed <- stalled

  results$each_iter <- list(rho_list = rho_list, Sigma_list = Sigma_list, loss_list = loss_list)

  return(results)
}

#' @rdname est_grad
#' @export
est_CS <- function(n, p, q, alpha, S, Sigma_init = NULL, rho_init = NULL, verbose = FALSE,
                   tol = 1e-5, max_iter = 10000, inv_s_alpha = NULL) {
  est_rho_grad(n, p, q, alpha, S, Sigma_init, rho_init, verbose, tol, max_iter, inv_s_alpha,
               loss_fun = elf_CS, psi_fun = m_cs,
               d_psi_fun = function(p, rho) onesv(p) %*% t(onesv(p)) - diag(p),
               min_rho = -1/(p-1), max_rho = 1, fun_name = "est_CS")
}

#' @rdname est_grad
#' @export
est_AR <- function(n, p, q, alpha, S, Sigma_init = NULL, rho_init = NULL, verbose = FALSE,
                   tol = 1e-5, max_iter = 10000, inv_s_alpha = NULL) {
  est_rho_grad(n, p, q, alpha, S, Sigma_init, rho_init, verbose, tol, max_iter, inv_s_alpha,
               loss_fun = elf_AR, psi_fun = m_ar, d_psi_fun = m_d_ar,
               min_rho = -1, max_rho = 1, fun_name = "est_AR")
}

#' @rdname est_grad
#' @export
est_UN <- function(n, p, q, alpha, S, Sigma_init = NULL, psi_init = NULL, verbose = FALSE,
                   tol = 1e-5, max_iter = 10000, inv_s_alpha = NULL) {
  check_inputs(p, q, alpha, S, inv_s_alpha)
  if(is.null(Sigma_init)) {
    Sigma_init <- diag(q)
  }
  if(is.null(psi_init)) {
    psi_init <- diag(p)
  }
  check_init_matrix(Sigma_init, q, "Sigma_init")
  check_init_matrix(psi_init, p, "psi_init")
  results <- list(n = n,
    p = p,
    q = q,
    alpha = alpha,
    S = S,
    Sigma_init = Sigma_init,
    psi_init = psi_init)
  IKI <- make_IKI(p, q)
  if (is.null(inv_s_alpha)) inv_s_alpha <- s_alpha_inverse(S, alpha)
  loss <- function(Sigma, psi) elf_UN(Sigma, S, psi, alpha, p, q, inv_s_alpha)
  psi <- psi_init
  psi_list <- list(psi)
  Sigma <- Sigma_init

  converged <- FALSE
  stalled <- FALSE
  Sigma_list <- list(Sigma)
  loss_list <- c(loss(Sigma, psi))
  indx <- 1
  sigma_step <- 8
  psi_step <- 8
  while (!converged && !stalled && indx <= max_iter) {
    indx <- indx + 1
    # Calc gradients
    D <- inv_s_alpha - solve(kronecker(psi, Sigma) + alpha * diag(p*q))
    d_psi_mat <- matrix(grad_psi(D, IKI, Sigma, p), nrow = p)

    psi_res <- block_step(psi, d_psi_mat, psi_step,
                          function(X) loss(Sigma, X), tol)
    psi <- psi_res$X
    psi_step <- psi_res$step

    psi_list[[indx]] <- psi

    D <- inv_s_alpha - solve(kronecker(psi, Sigma) + alpha * diag(p*q))
    d_sigma_mat <- matrix(grad_sigma(D, IKI, psi, q), nrow = q)

    sigma_res <- block_step(Sigma, d_sigma_mat, sigma_step,
                            function(X) loss(X, psi), tol)
    Sigma <- sigma_res$X
    sigma_step <- sigma_res$step

    Sigma_list[[indx]] <- Sigma

    loss_list <- c(loss_list, loss(Sigma, psi))
    if (verbose && (indx - 1) %% 100 == 0) {
      message(sprintf(
        "est_UN: alpha = %g, iteration %d, step size %.3g, loss change %.3g, Sigma change %.3g, psi change %.3g",
        alpha, indx - 1, sigma_step, abs(loss_list[indx] - loss_list[indx-1]),
        sigma_res$change, psi_res$change))
    }

    converged <- sigma_res$done && psi_res$done
    # A block cannot be improved and neither block is moving: nothing will change.
    stalled <- (psi_res$stuck || sigma_res$stuck) &&
      psi_res$change < tol && sigma_res$change < tol
  }
  if (stalled) {
    warn_line_search("est_UN")
  } else if (!converged) {
    warn_not_converged("est_UN", max_iter)
  }

  # Identifiability: scale so that psi[1,1] == 1
  Sigma <- Sigma * psi[1,1]
  psi <- psi / psi[1,1]

  results$Sigma <- Sigma
  results$psi <- psi
  results$niter <- indx - 1
  results$loss <- loss(Sigma, psi)
  results$converged <- converged
  results$line_search_failed <- stalled

  results$each_iter <- list(psi_list = psi_list, Sigma_list = Sigma_list, loss_list = loss_list)

  return(results)
}
