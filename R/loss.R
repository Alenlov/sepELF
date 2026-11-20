#' Regularized entropy loss functions
#'
#' Entropy loss between the ridge-regularized sample covariance
#' `S + alpha I` and the regularized structured estimate
#' `psi %x% Sigma + alpha I`:
#' \deqn{tr(S_\alpha^{-1} M) - \log|S_\alpha^{-1} M| - pq,}
#' with \eqn{M = \Psi \otimes \Sigma + \alpha I}. `elf_I()`, `elf_CS()`,
#' `elf_AR()` and `elf_UN()` use an identity, compound symmetry, AR(1)
#' and unstructured `psi`, respectively.
#'
#' @param Sigma A `q x q` covariance matrix.
#' @param S The `pq x pq` sample covariance matrix.
#' @param rho Correlation parameter of `psi`.
#' @param psi A `p x p` matrix.
#' @param alpha Ridge parameter.
#' @param p,q Dimensions of `psi` and `Sigma`.
#' @param inv_s_alpha Optional precomputed inverse of `S + alpha I`. Supplying
#'   it avoids a matrix inversion on every call.
#' @return The loss value.
#' @name elf
NULL

#' @rdname elf
#' @export
elf_I <- function(Sigma, S, alpha, p, q, inv_s_alpha = NULL) {
  elf_UN(Sigma, S, diag(p), alpha, p, q, inv_s_alpha)
}

#' @rdname elf
#' @export
elf_CS <- function(Sigma, S, rho, alpha, p, q, inv_s_alpha = NULL) {
  elf_UN(Sigma, S, m_cs(p, rho), alpha, p, q, inv_s_alpha)
}

#' @rdname elf
#' @export
elf_AR <- function(Sigma, S, rho, alpha, p, q, inv_s_alpha = NULL) {
  elf_UN(Sigma, S, m_ar(p, rho), alpha, p, q, inv_s_alpha)
}

#' @rdname elf
#' @export
elf_UN <- function(Sigma, S, psi, alpha, p, q, inv_s_alpha = NULL) {
  if (is.null(inv_s_alpha)) inv_s_alpha <- s_alpha_inverse(S, alpha)
  mat2 <- kronecker(psi, Sigma) + alpha * diag(p*q)
  return(entropy_loss(inv_s_alpha, mat2))
}

# Entropy loss of psi %x% Sigma with respect to the ridge-regularized sample
# covariance: tr(inv_s_alpha M) - log|inv_s_alpha M| - pq with
# M = psi %x% Sigma. Minimized by the internal flip-flop estimators
# est_UN_cor(), est_CS_cor() and est_AR_cor(). Not exported.
ridge_loss <- function(Sigma, psi, inv_s_alpha, p , q) {
  mat2 <- kronecker(psi, Sigma)
  return(entropy_loss(inv_s_alpha, mat2))
}

# Derivative of elf_I() with respect to alpha (internal).
deriv_alpha <- function(S, Sigma, alpha, p, q) {
  s_alpha_inv <- solve(S + alpha * diag(p*q))
  sigma_mat <- kronecker(diag(p),Sigma) + alpha*diag(p*q)
  part1 <- 2 * sum(diag(s_alpha_inv))
  part2 <- sum(diag( s_alpha_inv %*% s_alpha_inv %*%  sigma_mat))
  part3 <- sum(diag(solve(sigma_mat)))
  return(part1 - part2 - part3)
}
