# Separable covariance estimators by flip-flop updates (internal, not exported)
#
# These minimize ridge_loss(), the entropy loss of psi %x% Sigma with respect
# to S + alpha I, by alternating exact updates of each factor. Because the
# model side carries no ridge term, psi %x% Sigma fits the ridge-inflated
# S + alpha I rather than the covariance itself: as alpha grows, alpha is
# absorbed into Sigma and rho shrinks towards 0. The approach does not work
# as an estimator and is kept for reference only; use est_CS(), est_AR() and
# est_UN() instead. At alpha = 0 the two families minimize the same loss.
#
# est_UN_cor() uses an unstructured psi (normalized so that psi[1, 1] == 1
# after every update), est_CS_cor() a compound symmetry psi (closed-form rho
# update) and est_AR_cor() an AR(1) psi (rho update by root finding).
#
# Arguments are as in est_CS() / est_UN(), except that `verbose` is unused,
# `tol` is the threshold on the Frobenius norm of the change in Sigma (and
# psi) and `tol_rho` the threshold on the change in rho. The return value has
# the same layout as for the gradient estimators.

est_UN_cor <- function(n, p, q, alpha, S, Sigma_init = NULL,
                       psi_init = NULL, verbose = FALSE,
                       tol = 1e-5, max_iter = 10000, inv_s_alpha = NULL) {
  check_inputs(p, q, alpha, S)
  if(is.null(Sigma_init)) {
    Sigma <- diag(q)
  } else {
    Sigma <- Sigma_init
  }
  if(is.null(psi_init)) {
    psi <- diag(p)
  } else {
    psi <- psi_init
  }

  results <- list(n = n,
                  p = p,
                  q = q,
                  alpha = alpha,
                  S = S,
                  Sigma_init = Sigma_init,
                  psi_init = psi_init)

  if (is.null(inv_s_alpha)) inv_s_alpha <- s_alpha_inverse(S, alpha)

  psi_list <- list(psi)
  Sigma_list <- list(Sigma)
  loss_list <- c(ridge_loss(Sigma, psi, inv_s_alpha, p, q))

  iter <- 1

  converged <- FALSE

  while(!converged && iter <= max_iter) {
    psi_new_inv <- 1/q * partial_tr(kronecker(diag(p), Sigma) %*% inv_s_alpha, q)
    psi_new <- solve(psi_new_inv)

    Sigma_new_inv <- 1/p * block_tr(kronecker(psi_new, diag(q)) %*% inv_s_alpha, q)
    Sigma_new <- solve(Sigma_new_inv)

    # Identifiability: scale so that psi[1,1] == 1
    Sigma_new <- Sigma_new * psi_new[1,1]
    psi_new <- psi_new / psi_new[1,1]

    iter <- iter + 1

    psi_done <- norm(psi - psi_new, "F") < tol
    Sigma_done <- norm(Sigma - Sigma_new, "F") < tol

    converged <- psi_done && Sigma_done

    psi <- psi_new
    Sigma <- Sigma_new

    psi_list[[iter]] <- psi
    Sigma_list[[iter]] <- Sigma
    loss_list <- c(loss_list, ridge_loss(Sigma, psi, inv_s_alpha, p, q))
  }
  if (!converged) warn_not_converged("est_UN_cor", max_iter)

  results$Sigma <- Sigma
  results$psi <- psi
  results$loss <- ridge_loss(Sigma, psi, inv_s_alpha, p, q)
  results$niter <- iter - 1
  results$converged <- converged

  results$each_iter <- list(psi_list = psi_list,
                            Sigma_list = Sigma_list,
                            loss_list = loss_list)

  return(results)
}

# Minimizer in rho of a*rho - q*log|CS(rho)| on (-1/(p-1), 1), i.e. the
# root with the opposite sign to `a` of
# -(p-1)*a*rho^2 + ((p-2)*a + p*q*(p-1))*rho + a = 0.
# Written as -2a / (B + sqrt(B^2 + 4(p-1)a^2)), which equals the usual
# quadratic formula but stays finite (rho = 0) when a == 0.
rho_CS_closed_form <- function(a, p, q) {
  B <- (p-2)*a + p*q*(p-1)
  return(-2*a / (B + sqrt(B^2 + 4*(p-1)*a^2)))
}

est_CS_cor <- function(n, p, q, alpha, S, Sigma_init = NULL,
                       rho_init = NULL, verbose = FALSE,
                       tol = 1e-5, tol_rho = 1e-8, max_iter = 10000,
                       inv_s_alpha = NULL) {
  check_inputs(p, q, alpha, S)
  if(is.null(Sigma_init)) {
    Sigma <- diag(q)
  } else {
    Sigma <- Sigma_init
  }
  if(is.null(rho_init)) {
    rho <- 0.5
  } else {
    rho <- rho_init
  }

  results <- list(n = n,
                  p = p,
                  q = q,
                  alpha = alpha,
                  S = S,
                  Sigma_init = Sigma_init,
                  rho_init = rho_init)

  if (is.null(inv_s_alpha)) inv_s_alpha <- s_alpha_inverse(S, alpha)

  rho_list <- c(rho)
  Sigma_list <- list(Sigma)
  loss_list <- c(ridge_loss(Sigma, m_cs(p, rho), inv_s_alpha, p, q))

  iter <- 1

  converged <- FALSE

  while(!converged && iter <= max_iter) {
    a <- tr(kronecker(onesv(p) %*% t(onesv(p)) - diag(p), Sigma) %*% inv_s_alpha)
    rho_new <- rho_CS_closed_form(a, p, q)

    Sigma_new_inv <- 1/p * block_tr(kronecker(m_cs(p, rho_new), diag(q)) %*% inv_s_alpha, q)
    Sigma_new <- solve(Sigma_new_inv)

    iter <- iter + 1

    rho_done <- abs(rho - rho_new) < tol_rho
    Sigma_done <- norm(Sigma - Sigma_new, "F") < tol

    converged <- rho_done && Sigma_done

    rho <- rho_new
    Sigma <- Sigma_new

    rho_list <- c(rho_list, rho)
    Sigma_list[[iter]] <- Sigma
    loss_list <- c(loss_list, ridge_loss(Sigma, m_cs(p, rho), inv_s_alpha, p, q))
  }
  if (!converged) warn_not_converged("est_CS_cor", max_iter)

  results$Sigma <- Sigma
  results$rho <- rho
  results$loss <- ridge_loss(Sigma, m_cs(p, rho), inv_s_alpha, p, q)
  results$niter <- iter - 1
  results$converged <- converged

  results$each_iter <- list(rho_list = rho_list,
                            Sigma_list = Sigma_list,
                            loss_list = loss_list)

  return(results)
}

# Stationarity condition in rho for the AR(1) flip-flop update, multiplied
# by (1 - rho^2).
rho_AR_fun <- function(rho, Sigma, inv_s_alpha, p, q) {
  F_mat <- m_d_ar(p, rho)
  return((1 - rho^2) * tr(kronecker(F_mat, Sigma) %*% inv_s_alpha) + 2*rho*q*(p-1))
}

est_AR_cor <- function(n, p, q, alpha, S, Sigma_init = NULL,
                       rho_init = NULL, verbose = FALSE,
                       tol = 1e-5, tol_rho = 1e-8, max_iter = 10000,
                       inv_s_alpha = NULL) {
  check_inputs(p, q, alpha, S)
  if(is.null(Sigma_init)) {
    Sigma <- diag(q)
  } else {
    Sigma <- Sigma_init
  }
  if(is.null(rho_init)) {
    rho <- 0.5
  } else {
    rho <- rho_init
  }

  results <- list(n = n,
                  p = p,
                  q = q,
                  alpha = alpha,
                  S = S,
                  Sigma_init = Sigma_init,
                  rho_init = rho_init)

  if (is.null(inv_s_alpha)) inv_s_alpha <- s_alpha_inverse(S, alpha)

  rho_list <- c(rho)

  rho_tol <- 1e-10

  Sigma_list <- list(Sigma)

  loss_list <- c(ridge_loss(Sigma, m_ar(p, rho), inv_s_alpha, p, q))

  iter <- 1

  converged <- FALSE

  while(!converged && iter <= max_iter) {
    rho_new <- uniroot(f = rho_AR_fun, interval = c(-1+rho_tol,1-rho_tol), Sigma=Sigma, inv_s_alpha=inv_s_alpha, p=p, q=q, tol = rho_tol)$root

    Sigma_new_inv <- 1/p * block_tr(kronecker(m_ar(p, rho_new), diag(q)) %*% inv_s_alpha, q)
    Sigma_new <- solve(Sigma_new_inv)

    iter <- iter + 1

    rho_done <- abs(rho - rho_new) < tol_rho
    Sigma_done <- norm(Sigma - Sigma_new, "F") < tol

    converged <- rho_done && Sigma_done

    rho <- rho_new
    Sigma <- Sigma_new

    rho_list <- c(rho_list, rho)
    Sigma_list[[iter]] <- Sigma
    loss_list <- c(loss_list, ridge_loss(Sigma, m_ar(p, rho), inv_s_alpha, p, q))
  }
  if (!converged) warn_not_converged("est_AR_cor", max_iter)

  results$Sigma <- Sigma
  results$rho <- rho
  results$loss <- ridge_loss(Sigma, m_ar(p, rho), inv_s_alpha, p, q)
  results$niter <- iter - 1
  results$converged <- converged

  results$each_iter <- list(rho_list = rho_list,
                            Sigma_list = Sigma_list,
                            loss_list = loss_list)

  return(results)
}
