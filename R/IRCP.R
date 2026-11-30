#' @title Estimate Loadings and Factors
#' @description Iteratively estimates the loading matrix A and factor matrix
#' for a centered observation matrix using iterative correction and convergence criteria.
#'
#' @param X_tilde A centered numeric observation matrix.
#' @param m An integer specifying the number of factors.
#' @param max_iter An integer specifying the maximum number of iterations (default = 50).
#' @param tol A numeric value specifying the convergence tolerance (default = 1e-6).
#' @importFrom MASS ginv
#' @importFrom stats var
#' 
#' @return A list with the following components:
#' \describe{
#'   \item{Ahat}{Estimated loading matrix.}
#'   \item{Fhat}{Estimated factor matrix.}
#'   \item{beta_params}{Estimated alpha and beta parameters from Beta distribution fit.}
#'   \item{residuals}{Residual matrix from the factor model estimation.}
#'   \item{iter}{Number of iterations completed.}
#'   \item{converged}{Logical indicator of convergence status.}
#' }
#'
#' @examples
#' X_tilde <- scale(matrix(rnorm(500), nrow = 100, ncol = 5))
#' IRCP(X_tilde = X_tilde, m = 3)
#'
#' @export
IRCP <- function(X_tilde, m, max_iter = 50, tol = 1e-6) {
  n <- nrow(X_tilde)
  p <- ncol(X_tilde)
  
  # Sample covariance and eigen decomposition
  S <- (t(X_tilde) %*% X_tilde) / (n - 1)
  eig_res <- eigen(S)
  eig_vals <- eig_res$values
  eig_vecs <- eig_res$vectors
  
  # Initial estimates
  V_m <- eig_vecs[, 1:m, drop = FALSE]
  Lambda_m <- diag(eig_vals[1:m])
  Ahat <- V_m %*% sqrt((n - 1) * Lambda_m)
  Fhat <- X_tilde %*% Ahat %*% MASS::ginv(t(Ahat) %*% Ahat)
  
  # Iterative correction
  iter <- 0
  conv <- FALSE
  beta_params <- list()
  
  while (!conv && iter < max_iter) {
    iter <- iter + 1
    A_prev <- Ahat
    F_prev <- Fhat
    
    # Calculate residuals
    residuals <- X_tilde - Fhat %*% t(Ahat)
    
    # Fit Beta parameters
    mu_res <- mean(residuals)
    sigma2_res <- stats::var(as.vector(residuals))
    sigma2_res <- ifelse(sigma2_res < 1e-8, 1e-8, sigma2_res)
    
    denom <- mu_res * (1 - mu_res) / sigma2_res - 1
    denom <- max(denom, 1e-4)
    
    alpha_hat <- mu_res * denom
    beta_hat <- (1 - mu_res) * denom
    
    alpha_hat <- ifelse(alpha_hat <= 0, 2, alpha_hat)
    beta_hat <- ifelse(beta_hat <= 0, 3, beta_hat)
    beta_params[[iter]] <- c(alpha = alpha_hat, beta = beta_hat)
    
    # Calculate correction factor
    var_beta <- (alpha_hat * beta_hat) / 
      ((alpha_hat + beta_hat)^2 * (alpha_hat + beta_hat + 1))
    
    sigma_beta <- sqrt(var_beta)
    sigma_resid <- sqrt(sigma2_res)
    
    correction_factor <- sigma_beta / sigma_resid
    
    # Correct A and F
    Ahat <- A_prev * correction_factor
    Fhat <- X_tilde %*% Ahat %*% MASS::ginv(t(Ahat) %*% Ahat)
    
    # Check convergence
    delta_A <- matrixcalc::frobenius.norm(Ahat - A_prev)
    delta_F <- matrixcalc::frobenius.norm(Fhat - F_prev)
    if (is.na(delta_A) || is.na(delta_F) || 
        is.infinite(delta_A) || is.infinite(delta_F)) {
      warning("Algorithm diverged at iteration ", iter,  ". delta_A = ", delta_A, ", delta_F = ", delta_F)
      break  
    }
    if (delta_A < tol && delta_F < tol) {
      conv <- TRUE
    }
  }
  
  if (!conv) {
    warning("Iteration did not converge within max_iter.")
  }
  
  return(list(
    Ahat = Ahat,
    Fhat = Fhat,
    beta_params = beta_params[[iter]],
    residuals = residuals,
    iter = iter,
    converged = conv
  ))
}