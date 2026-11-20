make_S <- function(n, p, q, seed = 1) {
  set.seed(seed)
  X <- matrix(rnorm(n * p * q), n)
  crossprod(scale(X, scale = FALSE)) / n
}
