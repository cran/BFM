#' @title Gaussian Process Dynamic CP Decomposition for BFM
#' @description Performs Gaussian process dynamic CP decomposition adapted for BFM 
#' with Beta error constrained kernel function and iterative optimization.
#'
#' @param X_tilde A centered numeric observation matrix.
#' @param m An integer specifying the number of factors.
#' @param max_iter An integer specifying the maximum number of iterations (default = 20).
#' @param tol A numeric value specifying the convergence tolerance (default = 1e-6).
#'
#' @return A list with the following components:
#' \describe{
#'   \item{Ahat}{Estimated loading matrix with Beta residual correction.}
#'   \item{Fhat}{Estimated dynamic factor matrix with Gaussian process smoothing.}
#'   \item{iter}{Number of iterations completed.}
#'   \item{converged}{Logical indicator of convergence status.}
#' }
#'
#' @examples
#' set.seed(123)
#' data <- matrix(rnorm(500), nrow = 100, ncol = 5)
#' X_tilde <- scale(data)
#' GCP(X_tilde = X_tilde, m = 3)
#'
#' @export
GCP <- function(X_tilde, m, max_iter = 20, tol = 1e-6) {
  n <- nrow(X_tilde)
  p <- ncol(X_tilde)
  
  S <- (t(X_tilde) %*% X_tilde)/(n-1)
  eig_res <- eigen(S)
  V_m <- eig_res$vectors[, 1:m]
  Lambda_m <- diag(eig_res$values[1:m])
  Ahat <- V_m %*% sqrt((n-1)*Lambda_m)
  Fhat <- X_tilde %*% Ahat %*% solve(t(Ahat) %*% Ahat)
  
  beta_kernel <- function(x, y, sigma_beta = sqrt(2*3/((2+3)^2*(2+3+1))), l = 1) {
    sigma_beta^2 * exp(-(x - y)^2 / (2*l^2))  
  }
  
  iter <- 0
  conv <- FALSE
  while (!conv && iter < max_iter) {
    iter <- iter + 1
    A_prev <- Ahat
    F_prev <- Fhat
    
    for (j in 1:m) {
      K <- outer(1:n, 1:n, beta_kernel) + diag(1e-6, n) 
      K_inv <- solve(K)
      
      F_j <- t(Ahat[, j]) %*% t(X_tilde)
      Fhat[, j] <- K %*% K_inv %*% t(F_j)
    }
   
    residuals <- X_tilde - Fhat %*% t(Ahat)
    mu_res <- mean(residuals)
    sigma2_res <- stats::var(as.vector(residuals))
    alpha_hat <- mu_res * (mu_res*(1-mu_res)/sigma2_res - 1)
    alpha_hat <- ifelse(alpha_hat <=0, 2, alpha_hat)
    beta_hat <- (1-mu_res) * (mu_res*(1-mu_res)/sigma2_res - 1)
    beta_hat <- ifelse(beta_hat <=0, 3, beta_hat)
    correction_factor <- sqrt(alpha_hat*beta_hat/((alpha_hat+beta_hat)^2*(alpha_hat+beta_hat+1))) / sqrt(sigma2_res)
    A_hat <- A_prev * correction_factor
    
    delta <- matrixcalc::frobenius.norm(Ahat - A_prev) + matrixcalc::frobenius.norm(Fhat - F_prev)
    if (delta < tol) conv <- TRUE
  }
  
  return(list(
    Ahat = Ahat,
    Fhat = Fhat,
    iter = iter,
    converged = conv
  ))
}