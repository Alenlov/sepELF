# sepELF

<!-- badges: start -->
[![R-CMD-check](https://github.com/Alenlov/sepELF/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/Alenlov/sepELF/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Ridge-regularized estimation of separable (Kronecker-structured) covariance
matrices `Psi %x% Sigma` under the entropy loss.

## Install

```r
pak::pkg_install("Alenlov/sepELF")
```

## Estimators

| Structure of Psi | Estimator for fixed alpha | Joint alpha selection |
|---|---|---|
| Identity | `est_I()` (closed form), `est_av()` | |
| Compound symmetry | `est_CS()` | `est_CS_alpha()` |
| AR(1) | `est_AR()` | `est_AR_alpha()` |
| Unstructured | `est_UN()` | `est_UN_alpha()` |

All estimators use the call `est_X(n, p, q, alpha, S, ...)`. Iterative
estimators also accept `tol`, `max_iter` and an optional precomputed
`inv_s_alpha = solve(S + alpha I)`. They return `converged` and the iteration
path in `each_iter` (`rho_list` or `psi_list`, `Sigma_list`, `loss_list`).
Unstructured estimators return `psi`, normalised so that `psi[1, 1] == 1`.

```r
library(sepELF)
set.seed(1)
p <- 4; q <- 5; n <- 10
X <- MASS::mvrnorm(n, rep(0, p * q), kronecker(m_cs(p, 0.5), diag(q)))
S <- crossprod(scale(X, scale = FALSE)) / n

fit <- est_CS(n, p, q, alpha = 0.5, S = S)
fit$rho

h <- h_functions(p, q)[["p*q*x"]]
fit_a <- est_CS_alpha(n, p, q, S, h)
fit_a$alpha
```
