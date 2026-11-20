#' @importFrom stats optimize uniroot
#' @importFrom Matrix sparseMatrix Diagonal
#' @importFrom methods as
NULL

# Column vectorisation, returned as a (mn x 1) matrix.
vec <- function(A) {
  dim(A) <- c(dim(A)[1]*dim(A)[2], 1)
  return(A)
}

# Transposed vectorisation, returned as a (1 x mn) matrix.
vecp <- function(A) {
  dim(A) <- c(1,dim(A)[1]*dim(A)[2])
  return(A)
}

tr <- function(A) {
  return(sum(diag(A)))
}

onesv <- function(n) {
  return(matrix(data = 1, nrow = n, ncol = 1))
}

# log|A| computed without forming det(A), which over/underflows for large p*q.
logdet <- function(A) {
  return(as.numeric(determinant(A, logarithm = TRUE)$modulus))
}

# Sparse (CsparseMatrix) version of a base matrix.
sp <- function(A) {
  return(as(A, "CsparseMatrix"))
}

# (S + alpha I)^{-1}, with log|(S + alpha I)^{-1}| stored in attr "logdet" so
# that loss evaluations need no further factorisation.
s_alpha_inverse <- function(S, alpha) {
  s_alpha <- S + alpha * diag(nrow(S))
  R <- tryCatch(chol(s_alpha), error = function(e) NULL)
  if (is.null(R)) stop_not_pd()
  inv <- chol2inv(R)
  attr(inv, "logdet") <- -2 * sum(log(diag(R)))
  return(inv)
}

# (S + alpha I)^{-1} from a precomputed eigen(S): U diag(1/(lambda + alpha)) U'.
# Used when the same S is inverted for many values of alpha.
ridge_inverse <- function(eig, alpha) {
  d <- eig$values + alpha
  if (min(d) <= 0) stop_not_pd()
  inv <- eig$vectors %*% (t(eig$vectors) / d)
  attr(inv, "logdet") <- -sum(log(d))
  return(inv)
}

# Entropy loss tr(inv M) - log|inv M| - pq, using the cached log|inv| if present.
entropy_loss <- function(inv, M) {
  logdet_inv <- attr(inv, "logdet")
  if (is.null(logdet_inv)) logdet_inv <- logdet(inv)
  return(sum(inv * t(M)) - logdet_inv - logdet(M) - nrow(M))
}

# Partial trace of a block matrix (internal). For an (m p) x (n p) matrix A
# built from p x p blocks, returns the m x n matrix whose (i, j) element is
# the trace of block (i, j).
partial_tr <- function(A, p) {
  m <- nrow(A)/p
  n <- ncol(A)/p
  mat1 <- kronecker(Diagonal(m), sp(vecp(diag(p))))
  mat2 <- kronecker(sp(A), Diagonal(p))
  mat3 <- kronecker(Diagonal(n), sp(vec(diag(p))))
  return( as.matrix(mat1 %*% mat2 %*% mat3) )
}

# Block trace of a block matrix (internal). For a (p m) x (p n) matrix A built
# from m x n blocks (n defaults to m), returns the sum of its diagonal blocks.
block_tr <- function(A,m,n=NULL) {
  if(is.null(n)) n <- m
  p <- nrow(A)/m

  mat1 <- kronecker(sp(vecp(diag(p))), Diagonal(m))
  mat2 <- kronecker(Diagonal(p), sp(A))
  mat3 <- kronecker(sp(vec(diag(p))), Diagonal(n))
  return( as.matrix(mat1 %*% mat2 %*% mat3) )
}

#' Structured correlation matrices
#'
#' `m_cs()` builds a `p x p` compound symmetry matrix and `m_ar()` an AR(1)
#' correlation matrix.
#'
#' @param p Dimension.
#' @param rho Correlation parameter.
#' @return A `p x p` matrix.
#' @name structures
NULL

#' @rdname structures
#' @export
m_cs <- function(p, rho) {
  return(diag(p)*(1-rho) + onesv(p) %*% t(onesv(p)) * rho)
}

#' @rdname structures
#' @export
m_ar <- function(p, rho) {
  exponent <- abs(matrix((1:p-1), nrow = p, ncol = p, byrow = TRUE) - (1:p-1))
  return(rho^exponent)
}

# Elementwise derivative of m_ar() with respect to rho (internal).
m_d_ar <- function(p, rho) {
  exponent <- abs(matrix((1:p-1), nrow = p, ncol = p, byrow = TRUE) - (1:p-1))
  F <- rho^(exponent-1)*exponent # Fixes issue of NaN on diagonal if rho = 0
  diag(F) <- 0
  return(F)
}

# Sparse commutation matrix K_{m,n}: m_com(m, n) %*% vec(X) == vec(t(X)) for
# X m x n. Element (i, j) of X sits at i + (j-1)m in vec(X) and at
# j + (i-1)n in vec(t(X)).
m_com <- function(m, n) {
  i <- rep(1:m, times = n)
  j <- rep(1:n, each = m)
  return(sparseMatrix(i = j + (i-1)*n, j = i + (j-1)*m, x = 1,
                      dims = c(m*n, m*n)))
}

# Sparse I_p %x% K_{q,p} %x% I_q, which maps vec(A) %x% vec(B) to
# vec(A %x% B) for A p x p and B q x q. Has p^2 q^2 non-zeros.
make_IKI <- function(p, q) {
  return(kronecker(Diagonal(p), kronecker(m_com(q,p), Diagonal(q))))
}

stop_not_pd <- function() {
  stop("`S + alpha * I` is not positive definite. If `S` is singular ",
       "(n <= p * q), use `alpha > 0`.", call. = FALSE)
}

is_count <- function(x) {
  is.numeric(x) && length(x) == 1 && is.finite(x) && x >= 1 && x == round(x)
}

# Argument checks shared by all estimators. `alpha` and `inv_s_alpha` are
# skipped when NULL.
check_inputs <- function(p, q, alpha, S, inv_s_alpha = NULL) {
  if (!is_count(p) || !is_count(q)) {
    stop("`p` and `q` must be positive whole numbers.", call. = FALSE)
  }
  if (!is.matrix(S) || !is.numeric(S) || nrow(S) != p*q || ncol(S) != p*q) {
    stop("`S` must be a numeric (p*q) x (p*q) matrix.", call. = FALSE)
  }
  if (anyNA(S) || !isSymmetric(S, tol = 1e-8, check.attributes = FALSE)) {
    stop("`S` must be symmetric and must not contain missing values.", call. = FALSE)
  }
  if (!is.null(alpha) && (!is.numeric(alpha) || length(alpha) != 1 || is.na(alpha) || alpha < 0)) {
    stop("`alpha` must be a single non-negative number.", call. = FALSE)
  }
  if (!is.null(inv_s_alpha) &&
      (!is.matrix(inv_s_alpha) || !is.numeric(inv_s_alpha) || any(dim(inv_s_alpha) != p*q))) {
    stop("`inv_s_alpha` must be a numeric (p*q) x (p*q) matrix.", call. = FALSE)
  }
  invisible(TRUE)
}

# A starting value for Sigma or psi: d x d, symmetric and positive definite.
check_init_matrix <- function(X, d, name) {
  if (!is.matrix(X) || !is.numeric(X) || any(dim(X) != d) || anyNA(X)) {
    stop("`", name, "` must be a numeric ", d, " x ", d, " matrix.", call. = FALSE)
  }
  if (!isSymmetric(X, tol = 1e-8, check.attributes = FALSE) ||
      min(eigen(X, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
    stop("`", name, "` must be symmetric and positive definite.", call. = FALSE)
  }
  invisible(TRUE)
}

# A starting value for rho, strictly inside (min_rho, max_rho).
check_rho_init <- function(rho, min_rho, max_rho) {
  if (!is.numeric(rho) || length(rho) != 1 || is.na(rho) || rho <= min_rho || rho >= max_rho) {
    stop("`rho_init` must be a single number strictly between ",
         format(min_rho, digits = 4), " and ", format(max_rho, digits = 4), ".", call. = FALSE)
  }
  invisible(TRUE)
}

# Both warnings carry the class "sepELF_not_converged" so that the est_*_alpha()
# functions can collect them instead of repeating them on every outer iteration.
warn_not_converged <- function(fun, max_iter) {
  warning(warningCondition(
    paste0(fun, "() did not converge within max_iter = ", max_iter, " iterations."),
    class = "sepELF_not_converged", call = NULL))
}

warn_line_search <- function(fun) {
  warning(warningCondition(
    paste0(fun, "() did not converge: the line search could not decrease the loss."),
    class = "sepELF_not_converged", call = NULL))
}
