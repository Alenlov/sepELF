#' Penalty functions for the ridge parameter
#'
#' The candidate penalties `h(alpha)` used with [est_alpha]. Penalties that
#' depend on the dimensions use the `p` and `q` given here, rather than
#' global variables.
#'
#' @param p,q Dimensions of `Psi` and `Sigma`.
#' @return A named list of functions of one argument.
#' @examples
#' h <- h_functions(p = 4, q = 5)
#' names(h)
#' h[["p*log(x+1)"]](1)
#' @export
h_functions <- function(p, q) {
  force(p)
  force(q)
  list(
    "x" = function(x) return(x),
    "p*x" = function(x) return(p*x),
    "q*x" = function(x) return(q*x),
    "p*q*x" = function(x) return(p*q*x),
    "log(x+1)" = function(x) return(log(x+1)),
    "p*log(x+1)" = function(x) return(p*log(x+1)),
    "q*log(x+1)" = function(x) return(q*log(x+1)),
    "p*q*log(x+1)" = function(x) return(p*q*log(x+1)),
    "x^2" = function(x) return(x^2),
    "p*x^2" = function(x) return(p*x^2),
    "q*x^2" = function(x) return(q*x^2),
    "p*q*x^2" = function(x) return(p*q*x^2),
    "x - 2*log(x+1)" = function(x) return(x - 2*log(x+1)),
    "exp(x)" = function(x) return(exp(x))
  )
}
