#' @title Regularized CP Decomposition for BFM
#' @description Performs regularized CP decomposition adapted for BFM with adaptive L1/L2 regularization
#' based on Beta error estimation and alternating optimization for convergence.
#'
#' @param X_tilde A centered numeric observation matrix.
#' @param m An integer specifying the number of factors.
#' @param max_iter An integer specifying the maximum number of iterations (default = 20).
#' @param tol A numeric value specifying the convergence tolerance (default = 1e-6).
#'
#' @return A list with the following components:
#' \describe{
#'   \item{Ahat}{Estimated loading matrix with L1 regularization.}
#'   \item{Fhat}{Estimated factor matrix with L2 regularization.}
#'   \item{lambda1}{Adaptive L1 regularization coefficient for sparsity.}
#'   \item{lambda2}{Adaptive L2 regularization coefficient for smoothness.}
#'   \item{iter}{Number of iterations completed.}
#'   \item{converged}{Logical indicator of convergence status.}
#' }
#'
#' @examples
#' set.seed(123)
#' data <- matrix(rnorm(500), nrow = 100, ncol = 5)
#' X_tilde <- scale(data)
#' RCP(X_tilde = X_tilde, m = 3)
#'
#' @export
RCP <- function(X_tilde, m, max_iter = 20, tol = 1e-6) {
  n <- nrow(X_tilde)
  p <- ncol(X_tilde)

  S <- (t(X_tilde) %*% X_tilde)/(n-1)
  eig_res <- eigen(S)
  V_m <- eig_res$vectors[, 1:m]
  Lambda_m <- diag(eig_res$values[1:m])
  Ahat <- V_m %*% sqrt((n-1)*Lambda_m)
  Fhat <- X_tilde %*% Ahat %*% solve(t(Ahat) %*% Ahat)
  
  residuals_init <- X_tilde - Fhat %*% t(Ahat)
  mu_res <- mean(residuals_init)
  sigma2_res <- stats::var(as.vector(residuals_init))
  lambda1 <- sigma2_res  
  lambda2 <- mean(residuals_init^2) 

  iter <- 0
  conv <- FALSE
  while (!conv && iter < max_iter) {
    iter <- iter + 1
    A_prev <- Ahat
    F_prev <- Fhat
  
    obj_A <- function(A) {
      A_mat <- matrix(A, nrow = p, ncol = m)
      res <- matrixcalc::frobenius.norm(X_tilde - Fhat %*% t(A_mat))^2 + lambda1 * sum(abs(A_mat))
      return(res)
    }
    Ahat_vec <- stats::optim(as.vector(A_prev), obj_A, method = "L-BFGS-B")$par
    Ahat <- matrix(Ahat_vec, nrow = p, ncol = m)
  
    obj_F <- function(F) {
      F_mat <- matrix(F, nrow = n, ncol = m)
      res <- matrixcalc::frobenius.norm(X_tilde - F_mat %*% t(Ahat))^2 + lambda2 * sum(F_mat^2)
      return(res)
    }
    Fhat_vec <- stats::optim(as.vector(F_prev), obj_F, method = "L-BFGS-B")$par
    Fhat <- matrix(Fhat_vec, nrow = n, ncol = m)
 
    delta <- matrixcalc::frobenius.norm(Ahat - A_prev) + matrixcalc::frobenius.norm(Fhat - F_prev)
    if (delta < tol) conv <- TRUE
  }
  
  return(list(
    Ahat = Ahat,
    Fhat = Fhat,
    lambda1 = lambda1,
    lambda2 = lambda2,
    iter = iter,
    converged = conv
  ))
}