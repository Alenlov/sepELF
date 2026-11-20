test_that("block_tr and partial_tr match explicit loops", {
  p <- 3; q <- 4
  set.seed(1)
  A <- matrix(rnorm((p * q)^2), p * q)
  bt <- Reduce(`+`, lapply(1:p, function(i) A[(i - 1) * q + 1:q, (i - 1) * q + 1:q]))
  pt <- outer(1:p, 1:p, Vectorize(function(i, j) sum(diag(A[(i - 1) * q + 1:q, (j - 1) * q + 1:q]))))
  expect_equal(sepELF:::block_tr(A, q), bt)
  expect_equal(sepELF:::partial_tr(A, q), pt)
})

test_that("m_com is the (sparse) commutation matrix", {
  X <- matrix(rnorm(12), 3, 4)
  K <- sepELF:::m_com(3, 4)
  expect_s4_class(K, "sparseMatrix")
  expect_equal(as.numeric(K %*% sepELF:::vec(X)), as.numeric(t(X)))
})

test_that("make_IKI maps vec(A) %x% vec(B) to vec(A %x% B)", {
  A <- matrix(rnorm(9), 3); B <- matrix(rnorm(4), 2)
  IKI <- sepELF:::make_IKI(3, 2)
  expect_equal(as.numeric(IKI %*% kronecker(sepELF:::vec(A), sepELF:::vec(B))),
               as.numeric(kronecker(A, B)))
})

test_that("sparse gradients match finite differences", {
  p <- 3; q <- 2; alpha <- 0.4; S <- make_S(6, p, q); h <- 1e-6
  Sigma <- matrix(c(2, .3, .3, 1), 2); psi <- m_ar(p, 0.4)
  D <- solve(S + alpha * diag(p * q)) - solve(kronecker(psi, Sigma) + alpha * diag(p * q))
  E <- matrix(0, q, q); E[1, 2] <- E[2, 1] <- 1
  g <- matrix(sepELF:::grad_sigma(D, sepELF:::make_IKI(p, q), psi, q), q)
  fd <- (elf_UN(Sigma + h * E, S, psi, alpha, p, q) - elf_UN(Sigma - h * E, S, psi, alpha, p, q)) / (2 * h)
  expect_equal(sum(g * E), fd, tolerance = 1e-6)
  E <- matrix(0, p, p); E[1, 3] <- E[3, 1] <- 1
  g <- matrix(sepELF:::grad_psi(D, sepELF:::make_IKI(p, q), Sigma, p), p)
  fd <- (elf_UN(Sigma, S, psi + h * E, alpha, p, q) - elf_UN(Sigma, S, psi - h * E, alpha, p, q)) / (2 * h)
  expect_equal(sum(g * E), fd, tolerance = 1e-6)
})

test_that("cached inverses give the same loss", {
  p <- 3; q <- 2; S <- make_S(4, p, q); Sigma <- diag(q); alpha <- 0.3
  ref <- {M <- solve(S + alpha * diag(p * q)) %*% (kronecker(m_cs(p, .2), Sigma) + alpha * diag(p * q))
          sum(diag(M)) - log(det(M)) - p * q}
  expect_equal(elf_CS(Sigma, S, .2, alpha, p, q), ref)
  expect_equal(elf_CS(Sigma, S, .2, alpha, p, q, solve(S + alpha * diag(p * q))), ref)
  inv <- sepELF:::ridge_inverse(eigen(S, symmetric = TRUE), alpha)
  expect_equal(unname(inv[, ]), solve(S + alpha * diag(p * q)))
  expect_equal(attr(inv, "logdet"), -log(det(S + alpha * diag(p * q))))
  expect_equal(elf_CS(Sigma, S, .2, alpha, p, q, inv), ref)
})

test_that("structured matrices are correct", {
  expect_equal(m_cs(3, 0.2), matrix(c(1, .2, .2, .2, 1, .2, .2, .2, 1), 3))
  expect_equal(m_ar(3, 0.5), matrix(c(1, .5, .25, .5, 1, .5, .25, .5, 1), 3))
  h <- 1e-6
  expect_equal(sepELF:::m_d_ar(4, 0.3), (m_ar(4, 0.3 + h) - m_ar(4, 0.3 - h)) / (2 * h), tolerance = 1e-6)
  expect_false(any(is.nan(sepELF:::m_d_ar(4, 0))))
})

test_that("elf variants agree with elf_UN and vanish at the truth", {
  p <- 3; q <- 2
  Sigma <- matrix(c(2, .5, .5, 1), 2)
  S <- kronecker(m_cs(p, 0.4), Sigma)
  expect_equal(elf_CS(Sigma, S, 0.4, 0.3, p, q), 0)
  expect_equal(elf_AR(Sigma, S, 0.4, 0.3, p, q), elf_UN(Sigma, S, m_ar(p, 0.4), 0.3, p, q))
  expect_equal(elf_I(Sigma, S, 0.3, p, q), elf_UN(Sigma, S, diag(p), 0.3, p, q))
})

test_that("deriv_alpha matches a finite difference of elf_I", {
  p <- 3; q <- 2; S <- make_S(10, p, q); Sigma <- diag(q); h <- 1e-6
  fd <- (elf_I(Sigma, S, 0.5 + h, p, q) - elf_I(Sigma, S, 0.5 - h, p, q)) / (2 * h)
  expect_equal(sepELF:::deriv_alpha(S, Sigma, 0.5, p, q), fd, tolerance = 1e-5)
})

test_that("penalties use the supplied dimensions", {
  h <- h_functions(4, 5)
  expect_length(h, 14)
  expect_equal(h[["p*q*x"]](2), 40)
})
